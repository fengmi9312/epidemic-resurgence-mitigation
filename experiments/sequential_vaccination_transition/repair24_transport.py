"""Pinned local path, record and tar helpers for the isolated Sequential repair."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import tarfile

ROOT = Path(__file__).resolve().parents[2]
REMOTE = '/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
TARGET = 't6s009077@bscc-t6'
OUTPUT = 'outputs/sequential_vaccination_transition/v2_restart'
LOG = 'logs/sequential_vaccination_transition/v2_restart'
STAGES = ('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
FIELDS = 'JobID,JobIDRaw,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes,TotalCPU,CPUTimeRAW,ReqMem,MaxRSS'
ACTIVE = {'PENDING', 'RUNNING', 'CONFIGURING', 'COMPLETING', 'SUSPENDED', 'RESIZING', 'REQUEUED', 'REQUEUE_FED', 'REQUEUE_HOLD'}
MAX_ARCHIVE_INPUT_BYTES = 32 * 1024 ** 3
MAX_ARCHIVE_BYTES = 64 * 1024 ** 3


def local(path):
    path = Path(os.path.abspath(ROOT / path))
    if not path.is_relative_to(ROOT) or path.relative_to(ROOT).parts[:1] in [(p,) for p in ('AnalysisData', 'AnalysisDataTmp', 'ExperimentalData', 'ExperimentalDataTmp', '.git', '.codex', '.agents')]:
        raise ValueError('local path escapes writable project ownership')
    for part in (path, *path.parents):
        if part.is_symlink() or (part.exists() and getattr(part.stat(), 'st_file_attributes', 0) & 1024):
            raise ValueError('local symbolic links/reparse points are not allowed')
        if part == ROOT:
            break
    return path


def file_record(path):
    path = local(path)
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    return {'path': path.relative_to(ROOT).as_posix(), 'sha256': digest, 'bytes': path.stat().st_size}


def read_json(path):
    return json.loads(local(path).read_text(encoding='utf-8'))


def wsl_path(path):
    posix = local(path).as_posix()
    if not re.match(r'^[A-Za-z]:/', posix):
        raise ValueError('client synchronization requires the existing Windows/WSL setup')
    return '/mnt/' + posix[0].lower() + posix[2:]


def extract_selected(archive_path, names):
    """Read only exact regular members; existing files must have equal bytes."""
    if len(set(names)) != len(names):
        raise ValueError('duplicate selected archive names')
    with tarfile.open(local(archive_path), 'r:') as archive:
        members = archive.getmembers()
        if len(members) != len(names) or {member.name for member in members} != set(names):
            raise ValueError('archive does not contain exactly the selected files')
        if sum(member.size for member in members) > MAX_ARCHIVE_INPUT_BYTES:
            raise ValueError('archive members exceed explicit uncompressed byte allowance')
        for member in members:
            canonical = PurePosixPath(member.name)
            if canonical.is_absolute() or '..' in canonical.parts or str(canonical) != member.name or not member.isfile() or member.sparse is not None:
                raise ValueError('archive traversal, link or nonregular member')
            destination = local(member.name)
            if destination.exists() and (not destination.is_file() or destination.stat().st_size != member.size):
                raise ValueError('existing local file differs from selected archive member')
        copied, reused = 0, 0
        for member in members:
            destination = local(member.name)
            with archive.extractfile(member) as source:
                if destination.exists():
                    digest = hashlib.file_digest(source, 'sha256').hexdigest()
                    if file_record(destination)['sha256'] != digest:
                        raise ValueError('existing local file differs from selected archive bytes')
                    reused += 1
                    continue
                local(destination.parent).mkdir(parents=True, exist_ok=True)
                temporary = local(destination.with_name(destination.name + '.sync.part'))
                count = 0
                with temporary.open('xb') as stream:
                    while block := source.read(1024 * 1024):
                        if stream.write(block) != len(block):
                            raise OSError('incomplete local archive extraction')
                        count += len(block)
                    stream.flush()
                    os.fsync(stream.fileno())
                if count != member.size:
                    raise ValueError('archive member size changed while extracting')
                local(temporary)
                local(destination)
                if os.name == 'nt':
                    os.rename(temporary, destination)
                else:
                    os.link(temporary, destination)
                    local(temporary).unlink()
                copied += 1
        return {'selected_files': len(names), 'copied_files': copied, 'identical_files_reused': reused}

