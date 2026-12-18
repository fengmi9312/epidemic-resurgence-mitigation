"""One client wake: inspect the restart, then synchronize accepted final results."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import subprocess
import sys
import tarfile
import time

ROOT = Path(__file__).resolve().parents[2]
REMOTE = '/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
TARGET = 't6s009077@bscc-t6'
OUTPUT = 'outputs/sequential_vaccination_transition/v2_restart'
LOG = 'logs/sequential_vaccination_transition/v2_restart'
MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart.manifest.json'
STAGES = ('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
FIELDS = 'JobID,JobIDRaw,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes,TotalCPU,CPUTimeRAW,ReqMem,MaxRSS'
ACTIVE = {'PENDING', 'RUNNING', 'CONFIGURING', 'COMPLETING', 'SUSPENDED', 'RESIZING', 'REQUEUED', 'REQUEUE_FED', 'REQUEUE_HOLD'}
MAX_ARCHIVE_INPUT_BYTES = 32 * 1024 ** 3
MAX_ARCHIVE_BYTES = 64 * 1024 ** 3

# This script executes only after every scheduler task and the final gate pass.
# It reads exactly the finite result/log allowlist and creates only its own tar.
REMOTE_ARCHIVE_SCRIPT = r'''
import hashlib, json, os, pathlib, pwd, resource, signal, subprocess, sys
root = pathlib.Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
output = 'outputs/sequential_vaccination_transition/v2_restart'
log = 'logs/sequential_vaccination_transition/v2_restart'
owner, jobs = sys.argv[1], json.loads(sys.argv[2])
if pwd.getpwuid(os.getuid()).pw_name != 't6s009077' or not owner.replace('_', '').replace('T', '').isdigit():
    raise ValueError('invalid archive owner or target user')
def checked(path):
    path = pathlib.Path(path)
    resolved = pathlib.Path(subprocess.run(['realpath', '-m', str(path)], check=True, capture_output=True, text=True, timeout=10).stdout.strip())
    if resolved != path or not (resolved == root or resolved.is_relative_to(root)):
        raise ValueError('archive path escaped authorized root or followed a link')
    return path
checked(root)
os.chdir(root)
def timed_out(signum, frame):
    raise TimeoutError('bounded archive creation exceeded two hours')
signal.signal(signal.SIGALRM, timed_out)
signal.alarm(7200)
for kind, ceiling in ((resource.RLIMIT_CPU, 3600), (resource.RLIMIT_AS, 4*1024**3), (resource.RLIMIT_FSIZE, 64*1024**3)):
    soft, hard = resource.getrlimit(kind)
    ceiling = min([ceiling] + [value for value in (soft, hard) if value != resource.RLIM_INFINITY])
    resource.setrlimit(kind, (ceiling, ceiling))
names = [output + '/' + name for name in ('input_manifest.json', 'preflight.json', 'cells_validation.json', 'aggregate.json', 'validation.json', 'summary.csv.gz')]
for chunk in range(36):
    prefix = output + '/chunks/chunk_%02d/' % chunk
    names += [prefix + name for name in ('chunk.json', 'frozen_B.json.gz', 'B/validation.json', 'C/validation.json')]
    names += [prefix + 'rows/row_%03d.json.gz' % i for i in range(101)]
names.append(log + '/submission_claim.json')
if [job['stage'] for job in jobs] != ['preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate'] or any(not job['id'].isdigit() for job in jobs):
    raise ValueError('invalid archive job inventory')
for job in jobs:
    for suffix in ('out', 'err'):
        names += [log + '/slurm/compute_' + job['id'] + '_%d.' % i + suffix for i in range(36)] if job['stage'] == 'compute' else [log + '/slurm/' + job['stage'] + '_' + job['id'] + '.' + suffix]
if len(names) != 3867 or len(set(names)) != len(names):
    raise ValueError('archive inventory must contain exactly 3867 files')
size, source_sizes = 0, {}
for name in names:
    path = checked(root / name)
    if path.is_symlink() or not path.is_file():
        raise ValueError('archive source must be a regular file')
    source_sizes[name] = path.stat().st_size
    size += source_sizes[name]
if size > 32*1024**3:
    raise ValueError('selected archive inputs exceed the explicit 32 GiB allowance')
print(json.dumps({'phase': 'archive_inventory', 'member_count': len(names), 'uncompressed_bytes': size}), flush=True)
directory = checked(root / log / 'sync' / owner)
missing, parent = [], directory
while not parent.exists():
    missing.append(parent)
    parent = parent.parent
for path in reversed(missing):
    checked(path).mkdir(exist_ok=True)
destination = checked(directory / 'accepted_subset.tar')
temporary = checked(directory / 'accepted_subset.tar.part')
if destination.exists():
    raise FileExistsError('archive already exists; do not replace or retry this owner')
import tarfile
with temporary.open('xb') as raw:
    with tarfile.open(fileobj=raw, mode='w|', format=tarfile.PAX_FORMAT) as archive:
        for name in names:
            path = root / name
            if path.resolve() != path or path.is_symlink() or not path.is_file():
                raise ValueError('archive source changed after its path check')
            info = archive.gettarinfo(str(path), arcname=name)
            if not info.isfile() or info.size != source_sizes[name]:
                raise ValueError('archive source type or size changed after inventory')
            with path.open('rb') as stream:
                archive.addfile(info, stream)
    raw.flush()
    os.fsync(raw.fileno())
if temporary.stat().st_size > 64*1024**3:
    raise ValueError('plain archive exceeds explicit 64 GiB allowance')
checked(temporary)
checked(destination)
os.link(temporary, destination)
checked(temporary).unlink()
print(json.dumps({'phase': 'archive_complete', 'path': destination.relative_to(root).as_posix(),
                  'bytes': destination.stat().st_size, 'member_count': len(names), 'uncompressed_bytes': size,
                  'member_paths_sha256': hashlib.sha256(json.dumps(names, separators=(',', ':')).encode()).hexdigest()}), flush=True)
'''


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


def checked_record(item):
    if file_record(item['path']) != item:
        raise ValueError(f"copied artifact differs from its accepted hash: {item['path']}")
    return read_json(item['path']) if item['path'].endswith('.json') else None


def accounting_status(submission, raw):
    jobs = submission['jobs']
    if submission.get('status') != 'released' or submission.get('version') != 'v2_restart' or [j['stage'] for j in jobs] != list(STAGES):
        raise ValueError('a complete released restart submission is required')
    ids = [job['id'] for job in jobs]
    if len(set(ids)) != 5 or any(not re.fullmatch(r'[0-9]+', identifier) for identifier in ids):
        raise ValueError('five distinct numeric job IDs required')
    for index, job in enumerate(jobs):
        if job['depends_on'] != (ids[index-1] if index else None):
            raise ValueError('submission dependency chain differs')
    records, pending_ranges, pending_ids = {}, [], set()
    for line in raw.splitlines():
        row = line.rstrip('|').split('|')
        if len(row) != len(FIELDS.split(',')):
            # Empty trailing MaxRSS is evidence of unavailable accounting.
            row = line.split('|')
            if len(row) == len(FIELDS.split(',')) + 1:
                row = row[:-1]
        if len(row) != len(FIELDS.split(',')):
            raise ValueError('unrecognized accounting output')
        if '[' in row[0] or ']' in row[0]:
            if len(row[0]) > len(ids[1]) + 120:
                raise ValueError('merged array expression exceeds the bounded 36-task inventory')
            grouped = re.fullmatch(r'(\d+)_\[(\d{1,2}(?:-\d{1,2})?(?:,\d{1,2}(?:-\d{1,2})?)*)(?:%(\d{1,2}))?\]', row[0])
            if not grouped or grouped[1] != ids[1] or row[1] != ids[1] or row[2] != 'PENDING' or row[3] != '0:0':
                raise ValueError('invalid or non-pending merged array accounting')
            if grouped[3] is not None and not 1 <= int(grouped[3]) <= 36:
                raise ValueError('invalid merged array throttle')
            logical_ids = []
            for part in grouped[2].split(','):
                bounds = [int(value) for value in part.split('-')]
                lower, upper = bounds[0], bounds[-1]
                if not 0 <= lower <= upper < 36:
                    raise ValueError('merged array indices outside 0..35')
                logical_ids.extend(f'{ids[1]}_{index}' for index in range(lower, upper + 1))
            if len(set(logical_ids)) != len(logical_ids) or set(logical_ids) & (pending_ids | records.keys()):
                raise ValueError('duplicate or overlapping merged array accounting')
            pending_ids.update(logical_ids)
            pending_ranges.append({'raw_record': dict(zip(FIELDS.split(','), row)), 'logical_task_ids': logical_ids,
                                   'physical_job_ids': None, 'cost_scope': 'merged pending row only; never per-task allocation accounting'})
            continue
        if '.' in row[0]:
            continue
        if row[0] in records or row[0] in pending_ids:
            raise ValueError('duplicate allocation accounting')
        records[row[0]] = dict(zip(FIELDS.split(','), row))
    expected = {ids[0], *ids[2:], *(f'{ids[1]}_{i}' for i in range(36))}
    if set(records) - expected - {ids[1]}:
        raise ValueError('unexpected array/task accounting')
    failed = {key: value for key, value in records.items() if value['State'] not in ACTIVE and (value['State'] != 'COMPLETED' or value['ExitCode'] != '0:0')}
    status = 'terminal_failure' if failed else 'waiting' if pending_ranges or any(value['State'] in ACTIVE for value in records.values()) else 'accounting_incomplete' if not expected <= records.keys() else 'completed'
    observed = (records.keys() & expected) | pending_ids
    return {'status': status, 'required_task_count': 40, 'observed_logical_task_count': len(observed), 'missing': sorted(expected - observed),
            'failed': failed, 'allocations': records, 'pending_ranges': pending_ranges,
            'cost_note': 'Raw values retained, including empty/unavailable fields; count actual allocations once, excluding array parent, steps and merged pending ranges. Completion requires individual terminal task records.'}


def output_files():
    names = ['input_manifest.json', 'preflight.json', 'cells_validation.json', 'aggregate.json', 'validation.json', 'summary.csv.gz']
    for chunk in range(36):
        prefix = f'chunks/chunk_{chunk:02d}/'
        names += [prefix + value for value in ('chunk.json', 'frozen_B.json.gz', 'B/validation.json', 'C/validation.json')]
        names += [prefix + f'rows/row_{i:03d}.json.gz' for i in range(101)]
    return names


def log_files(submission):
    names = ['submission_claim.json']
    for job in submission['jobs']:
        for suffix in ('out', 'err'):
            names += [f"slurm/compute_{job['id']}_{i}.{suffix}" for i in range(36)] if job['stage'] == 'compute' else [f"slurm/{job['stage']}_{job['id']}.{suffix}"]
    return names


def wsl_path(path):
    posix = local(path).as_posix()
    if not re.match(r'^[A-Za-z]:/', posix):
        raise ValueError('client synchronization requires the existing Windows/WSL setup')
    return '/mnt/' + posix[0].lower() + posix[2:]


def selected_files(submission):
    return [OUTPUT + '/' + name for name in output_files()] + [LOG + '/' + name for name in log_files(submission)]


def archive_args(submission, owner):
    jobs = [{'stage': job['stage'], 'id': job['id']} for job in submission['jobs']]
    # ParaCloud joins remote argv through a shell. Preserve the complete Python
    # program and JSON as quoted tokens in one remote command string.
    command = ['timeout', '--signal=TERM', '--kill-after=30s', '7200s', REMOTE + '/.conda-env/bin/python', '-B', '-c',
               REMOTE_ARCHIVE_SCRIPT, owner, json.dumps(jobs, separators=(',', ':'))]
    return ['ssh', TARGET, '--', shlex.join(command)]


def transfer_args(archive_record, destination):
    """Use only options implemented by the installed ParaCloud client."""
    destination = local(destination)
    if destination.exists():
        raise FileExistsError('archive download must not overwrite an existing file')
    name = archive_record['path']
    path = PurePosixPath(name)
    if path.is_absolute() or '..' in path.parts or str(path) != name or not name.startswith(LOG + '/sync/') or path.name != 'accepted_subset.tar':
        raise ValueError('remote archive path is outside its synchronization owner')
    return ['rsync', '-z', f'{TARGET}:{REMOTE}/{name}', wsl_path(destination)]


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


def verify_subset(submission, remote_validation):
    validation = read_json(OUTPUT + '/validation.json')
    if validation != remote_validation or validation.get('manifest_sha256') != submission['manifest_sha256']:
        raise ValueError('remote/local final validation identity mismatch')
    for name in ('preflight', 'cells_validation', 'aggregate', 'validation'):
        gate = read_json(f'{OUTPUT}/{name}.json')
        if gate.get('status') not in ('valid', 'valid_with_warnings') or gate.get('error_count') != 0 or gate.get('errors') != [] or gate.get('manifest_sha256') != submission['manifest_sha256']:
            raise ValueError('a copied hard gate failed')
    aggregate = checked_record(validation['aggregate'])
    cells = checked_record(aggregate['cells_validation'])
    checked_record(validation['summary'])
    if read_json(OUTPUT + '/input_manifest.json') != read_json(MANIFEST) or file_record(MANIFEST)['sha256'] != submission['manifest_sha256']:
        raise ValueError('local scientific manifest differs from accepted run')
    if len(cells['chunks']) != 36:
        raise ValueError('accepted chunk inventory incomplete')
    for index, item in enumerate(cells['chunks']):
        chunk = checked_record(item['record'])
        if chunk['binding']['chunk_index'] != index or chunk['binding']['manifest_sha256'] != submission['manifest_sha256'] or len(chunk['final_rows']) != 101:
            raise ValueError('copied chunk identity/coverage mismatch')
        for record in [chunk['B_freeze'], chunk['B_validation'], chunk['C_validation'], *chunk['final_rows']]:
            checked_record(record)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', required=True)
    parser.add_argument('--stderr-explanation', default='')
    args = parser.parse_args()
    submission = read_json(args.receipt)
    accounting_status(submission, '')  # Validate identities before any client call.
    owner = local(LOG + '/sync/' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S') + f'_{os.getpid()}')
    owner.mkdir(parents=True, exist_ok=False)
    scratch = local(owner / 'tmp')
    scratch.mkdir()
    env = {**os.environ, 'TMP': str(scratch), 'TEMP': str(scratch), 'TMPDIR': str(scratch), 'PYTHONDONTWRITEBYTECODE': '1', 'PYTHONNOUSERSITE': '1'}
    for name in ('XDG_CACHE_HOME', 'XDG_CONFIG_HOME', 'XDG_DATA_HOME', 'MPLCONFIGDIR'):
        target = local(owner / name.lower())
        target.mkdir()
        env[name] = str(target)
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[name] = '1'
    evidence = {'started_at_utc': datetime.now(timezone.utc).isoformat(), 'submission': file_record(args.receipt), 'commands': [], 'status': 'inspecting',
                'copy_scope': 'accepted final-result subset; detailed search epochs and independent audit histories remain on server; not a full raw-result download'}
    def run(arguments, timeout=90):
        started = time.monotonic()
        captured = {'argv': arguments, 'returncode': None}
        evidence['commands'].append(captured)
        try:
            result = subprocess.run(arguments, cwd=ROOT, env=env, text=True, encoding='utf-8', errors='replace', capture_output=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired as error:
            captured.update(outcome='timeout_no_automatic_retry', stdout=str(error.stdout or ''), stderr=str(error.stderr or ''))
            raise
        finally:
            captured['elapsed_seconds'] = time.monotonic()-started
        captured.update(stdout=result.stdout, stderr=result.stderr, returncode=result.returncode)
        if result.returncode:
            raise RuntimeError('command failed; restore authentication manually if needed; no automatic retry')
        return result.stdout
    def papp(arguments, timeout=90):
        return run(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', *arguments], timeout)
    try:
        raw = papp(['ssh', TARGET, '--', 'sacct', '-n', '-P', '-j', ','.join(job['id'] for job in submission['jobs']), '-o', FIELDS])
        evidence['accounting_raw'] = raw
        evidence['accounting'] = accounting_status(submission, raw)
        evidence['status'] = evidence['accounting']['status']
        if evidence['status'] != 'completed':
            return evidence
        validation_path = REMOTE + '/' + OUTPUT + '/validation.json'
        remote_validation_text = papp(['ssh', TARGET, '--', 'cat', '--', validation_path])
        remote_validation = json.loads(remote_validation_text)
        if remote_validation.get('status') not in ('valid', 'valid_with_warnings') or remote_validation.get('error_count') != 0 or remote_validation.get('errors') != [] or remote_validation.get('manifest_sha256') != submission['manifest_sha256']:
            raise ValueError('remote final gate is not accepted')
        # Final rows and stage records carry accepted hashes. The few unpinned
        # top-level records and scheduler logs receive a bounded explicit hash
        # inventory, without traversing the large remote scientific tree.
        unpinned = [OUTPUT + '/' + name for name in ('input_manifest.json', 'preflight.json', 'validation.json')]
        unpinned += [LOG + '/' + name for name in log_files(submission)]
        hashes = papp(['ssh', TARGET, '--', 'sha256sum', '--', *[REMOTE + '/' + name for name in unpinned]])
        remote_hashes = {}
        for line in hashes.splitlines():
            match = re.fullmatch(r'([0-9a-f]{64})  (.+)', line)
            if not match or not match[2].startswith(REMOTE + '/'):
                raise ValueError('invalid remote selected-file hash inventory')
            relative = match[2][len(REMOTE)+1:]
            if relative in remote_hashes:
                raise ValueError('duplicate selected-file hash')
            remote_hashes[relative] = match[1]
        if set(remote_hashes) != set(unpinned):
            raise ValueError('remote selected-file hash coverage incomplete')
        evidence['selected_file_remote_sha256'] = remote_hashes
        names = selected_files(submission)
        allowlist = local(owner / 'selected_files.txt')
        with allowlist.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write('\n'.join(names) + '\n')
        archive_output = papp(archive_args(submission, owner.name), 7300)
        messages = [json.loads(line) for line in archive_output.splitlines() if line.strip()]
        if len(messages) != 2 or messages[0].get('phase') != 'archive_inventory' or messages[1].get('phase') != 'archive_complete':
            raise ValueError('archive inventory or completion receipt is missing')
        archive_record = messages[1]
        expected_path = LOG + '/sync/' + owner.name + '/accepted_subset.tar'
        expected_names_digest = hashlib.sha256(json.dumps(names, separators=(',', ':')).encode()).hexdigest()
        if (archive_record['path'] != expected_path or archive_record['member_count'] != len(names)
            or archive_record['member_paths_sha256'] != expected_names_digest
            or type(archive_record['bytes']) is not int or not 0 < archive_record['bytes'] <= MAX_ARCHIVE_BYTES
            or type(archive_record['uncompressed_bytes']) is not int or not 0 <= archive_record['uncompressed_bytes'] <= MAX_ARCHIVE_INPUT_BYTES
            or messages[0]['member_count'] != len(names) or messages[0]['uncompressed_bytes'] != archive_record['uncompressed_bytes']):
            raise ValueError('archive receipt differs from exact bounded transfer scope')
        evidence['archive'] = archive_record
        destination = local(owner / 'accepted_subset.tar')
        arguments = transfer_args(archive_record, destination)
        papp([arguments[0], '--dry-run', *arguments[1:]], 600)
        # Preview does not grant overwrite permission; recheck immediately before pull.
        papp(transfer_args(archive_record, destination), 7200)
        downloaded = file_record(destination)
        if downloaded['bytes'] != archive_record['bytes']:
            raise ValueError('downloaded archive byte count differs from the remote tar')
        evidence['downloaded_archive'] = downloaded
        evidence['transport_validation'] = 'archive byte count and exact regular members; accepted individual file hashes establish result integrity; local archive SHA256 is a receipt only'
        evidence['extraction'] = extract_selected(destination, names)
        verify_subset(submission, remote_validation)
        for path, digest in remote_hashes.items():
            if file_record(path)['sha256'] != digest:
                raise ValueError('existing/copied local file differs from remote accepted bytes: ' + path)
        evidence['copied_files'] = [file_record(OUTPUT + '/' + name) for name in output_files()]
        evidence['scheduler_logs'] = [file_record(LOG + '/' + name) for name in log_files(submission) if name.startswith('slurm/')]
        nonempty = [item for item in evidence['scheduler_logs'] if item['path'].endswith('.err') and item['bytes']]
        if nonempty and not args.stderr_explanation.strip():
            evidence.update(status='needs_stderr_review', nonempty_stderr=nonempty)
            return evidence
        evidence['stderr_explanation'] = args.stderr_explanation
        python = str(local('.conda-env/python.exe'))
        run([python, '-B', '-m', 'experiments.sequential_vaccination_transition.simple_run', '--stage', 'validate-aggregate', '--check-only', '--manifest-sha256', submission['manifest_sha256']], 7200)
        plot = [python, '-B', '-m', 'analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart']
        run([*plot, '--check-only'], 1800)
        plot_receipt = local('analysis_pipeline/logs/sequential_vaccination_transition/v2_restart/plot_receipt.json')
        if plot_receipt.exists():
            prior = read_json(plot_receipt)
            if prior.get('status') != 'complete' or prior['manifest_sha256'] != submission['manifest_sha256'] or prior['figure_count'] != 36 or len(prior['artifacts']) != 36 or len({item['path'] for item in prior['artifacts']}) != 36:
                raise ValueError('existing figure receipt differs')
            checked_record(prior['validation'])
            checked_record(prior['summary'])
            for item in prior['artifacts']:
                checked_record({key: item[key] for key in ('path', 'sha256', 'bytes')})
        else:
            run(plot, 7200)
        evidence.update(status='complete', plot_receipt=file_record(plot_receipt))
        return evidence
    except Exception as error:
        evidence.update(status='stopped', error=str(error))
        raise
    finally:
        evidence['finished_at_utc'] = datetime.now(timezone.utc).isoformat()
        with local(owner / 'receipt.json').open('x', encoding='utf-8') as stream:
            json.dump(evidence, stream, indent=2)
            stream.write('\n')
        print(json.dumps({'status': evidence['status'], 'receipt': str(owner / 'receipt.json')}))


if __name__ == '__main__':
    main()
