"""Copy the 34 independently successful restart combinations for a partial preview.

This is deliberately not a replacement for the mixed 36-combination acceptance
chain.  It copies the 33 successful original chunks and the accepted chunk-24
repair into a new, read-only local snapshot while chunks 0 and 12 continue in
their separate repair owner.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import shlex
import subprocess
import tarfile
import time

from . import partial_sync as p1
from . import simple_sync as sync


VERSION = 'v2_restart_partial_p2'
OUTPUT = f'outputs/sequential_vaccination_transition/{VERSION}'
LOG = f'logs/sequential_vaccination_transition/{VERSION}'
SNAPSHOT = LOG + '/snapshot.json'
BASE_VERSION = 'v2_restart'
BASE_OUTPUT = f'outputs/sequential_vaccination_transition/{BASE_VERSION}'
BASE_LOG = f'logs/sequential_vaccination_transition/{BASE_VERSION}'
BASE_MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart.manifest.json'
BASE_MANIFEST_SHA256 = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'
BASE_RECEIPT = BASE_LOG + '/submissions/submission_20261102T084528Z_174527_released.json'
BASE_RECEIPT_SHA256 = '1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9'
REPAIR_VERSION = 'v2_restart_repair24_r1'
REPAIR_OUTPUT = f'outputs/sequential_vaccination_transition/{REPAIR_VERSION}'
REPAIR_LOG = f'logs/sequential_vaccination_transition/{REPAIR_VERSION}'
REPAIR_MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart_repair24_r1.manifest.json'
REPAIR_MANIFEST_SHA256 = '58d3343934fb5f6dbda279bbae6979e0290f5c96f0588647935f752ea19a4c59'
REPAIR_RECEIPT = REPAIR_LOG + '/submissions/submission_20261103T132257Z_118254.json'
REPAIR_RECEIPT_SHA256 = 'b99e8dbfd7919349a4d8a6daef2b8188681a708b702daadb366fa4a15defa051'
ACCOUNTING_RECEIPT = 'logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/sync/20261104T020534_12892/receipt.json'
ACCOUNTING_RECEIPT_SHA256 = '4c3ee1391ac73a86d45a3a636de9ebd457a46a0261d42cdc0bd4872becb2b7aa'
ORIGINAL_CHUNKS = tuple(i for i in range(36) if i not in (0, 12, 24))
SELECTED_CHUNKS = tuple(sorted((*ORIGINAL_CHUNKS, 24)))


# The only remote write is this new owner's plain tar archive. Scientific
# outputs and job logs are read only, and every source path is fixed below.
REMOTE_ARCHIVE = r'''
import hashlib,json,os,pathlib,pwd,resource,signal,subprocess,sys,tarfile
root=pathlib.Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
base_out='outputs/sequential_vaccination_transition/v2_restart'
base_log='logs/sequential_vaccination_transition/v2_restart'
repair_out='outputs/sequential_vaccination_transition/v2_restart_repair24_r1'
repair_log='logs/sequential_vaccination_transition/v2_restart_repair24_r1'
preview_log='logs/sequential_vaccination_transition/v2_restart_partial_p2'
owner=sys.argv[1]
original=[i for i in range(36) if i not in (0,12,24)]
if pwd.getpwuid(os.getuid()).pw_name!='t6s009077' or not owner.replace('_','').replace('T','').isdigit(): raise ValueError('owner identity')
def checked(path):
    path=pathlib.Path(path)
    actual=pathlib.Path(subprocess.run(['realpath','-m',str(path)],check=True,capture_output=True,text=True,timeout=10).stdout.strip())
    if actual!=path or not (actual==root or actual.is_relative_to(root)): raise ValueError('path boundary/link')
    return path
checked(root); os.chdir(root)
def expired(*args): raise TimeoutError('partial archive exceeded two hours')
signal.signal(signal.SIGALRM,expired); signal.alarm(7200)
for kind,ceiling in ((resource.RLIMIT_CPU,3600),(resource.RLIMIT_AS,4*1024**3),(resource.RLIMIT_FSIZE,64*1024**3)):
    soft,hard=resource.getrlimit(kind)
    ceiling=min([ceiling]+[x for x in (soft,hard) if x!=resource.RLIM_INFINITY])
    resource.setrlimit(kind,(ceiling,ceiling))
names=[base_out+'/input_manifest.json',base_out+'/preflight.json',base_log+'/submission_claim.json']
names += [base_log+'/slurm/preflight_38504770.'+s for s in ('out','err')]
names += [base_out+'/chunks/chunk_%02d/failed.json'%i for i in (0,12,24)]
names += [repair_out+'/input_manifest.json',repair_out+'/preflight.json',repair_log+'/submission_claim.json']
names += [repair_log+'/slurm/preflight_38540141.'+s for s in ('out','err')]
names += [repair_log+'/slurm/compute_38540142.'+s for s in ('out','err')]
for i in original:
    prefix=base_out+'/chunks/chunk_%02d/'%i
    names += [prefix+n for n in ('chunk.json','frozen_B.json.gz','B/validation.json','C/validation.json')]
    names += [prefix+'rows/row_%03d.json.gz'%r for r in range(101)]
    names += [base_log+'/slurm/compute_38504771_%d.'%i+s for s in ('out','err')]
repair=repair_out+'/chunks/chunk_24/'
names += [repair+n for n in ('chunk.json','adoption.json','C/validation.json')]
names += [repair+'rows/row_%03d.json.gz'%r for r in range(101)]
base24=base_out+'/chunks/chunk_24/'
names += [base24+'frozen_B.json.gz',base24+'B/validation.json']
if len(names)!=3652 or len(set(names))!=len(names): raise ValueError('fixed inventory')
sizes={}
for name in names:
    path=checked(root/name)
    if not path.is_file() or path.is_symlink(): raise ValueError('nonregular source '+name)
    sizes[name]=path.stat().st_size
total=sum(sizes.values())
if total>32*1024**3: raise ValueError('input allowance')
directory=checked(root/preview_log/owner)
missing=[]; parent=directory
while not parent.exists(): missing.append(parent); parent=parent.parent
for path in reversed(missing): checked(path).mkdir(exist_ok=True)
destination=checked(directory/'accepted_subset.tar'); temporary=checked(directory/'accepted_subset.tar.part')
if destination.exists(): raise FileExistsError('archive owner already used')
print(json.dumps({'phase':'archive_inventory','member_count':len(names),'uncompressed_bytes':total}),flush=True)
with temporary.open('xb') as raw:
    with tarfile.open(fileobj=raw,mode='w|',format=tarfile.PAX_FORMAT) as archive:
        for name in names:
            path=root/name
            if path.resolve()!=path or path.is_symlink() or not path.is_file(): raise ValueError('source changed')
            info=archive.gettarinfo(str(path),arcname=name)
            if not info.isfile() or info.size!=sizes[name]: raise ValueError('source size/type changed')
            with path.open('rb') as stream: archive.addfile(info,stream)
    raw.flush(); os.fsync(raw.fileno())
if temporary.stat().st_size>64*1024**3: raise ValueError('archive allowance')
checked(temporary); checked(destination); os.link(temporary,destination); checked(temporary).unlink()
with destination.open('rb') as stream: digest=hashlib.file_digest(stream,'sha256').hexdigest()
print(json.dumps({'phase':'archive_complete','path':destination.relative_to(root).as_posix(),'bytes':destination.stat().st_size,
 'sha256':digest,'member_count':len(names),'uncompressed_bytes':total,
 'member_paths_sha256':hashlib.sha256(json.dumps(names,separators=(',',':')).encode()).hexdigest()}),flush=True)
'''


def selected_files():
    names = [BASE_OUTPUT+'/input_manifest.json', BASE_OUTPUT+'/preflight.json', BASE_LOG+'/submission_claim.json']
    names += [BASE_LOG+'/slurm/preflight_38504770.'+suffix for suffix in ('out', 'err')]
    names += [BASE_OUTPUT+f'/chunks/chunk_{i:02d}/failed.json' for i in (0, 12, 24)]
    names += [REPAIR_OUTPUT+'/input_manifest.json', REPAIR_OUTPUT+'/preflight.json', REPAIR_LOG+'/submission_claim.json']
    names += [REPAIR_LOG+'/slurm/preflight_38540141.'+suffix for suffix in ('out', 'err')]
    names += [REPAIR_LOG+'/slurm/compute_38540142.'+suffix for suffix in ('out', 'err')]
    for chunk in ORIGINAL_CHUNKS:
        prefix = BASE_OUTPUT + f'/chunks/chunk_{chunk:02d}/'
        names += [prefix+n for n in ('chunk.json', 'frozen_B.json.gz', 'B/validation.json', 'C/validation.json')]
        names += [prefix+f'rows/row_{i:03d}.json.gz' for i in range(101)]
        names += [BASE_LOG+f'/slurm/compute_38504771_{chunk}.'+suffix for suffix in ('out', 'err')]
    prefix = REPAIR_OUTPUT + '/chunks/chunk_24/'
    names += [prefix+n for n in ('chunk.json', 'adoption.json', 'C/validation.json')]
    names += [prefix+f'rows/row_{i:03d}.json.gz' for i in range(101)]
    names += [BASE_OUTPUT+'/chunks/chunk_24/frozen_B.json.gz', BASE_OUTPUT+'/chunks/chunk_24/B/validation.json']
    if len(names) != 3652 or len(set(names)) != len(names):
        raise ValueError('fixed local inventory differs')
    return names


def mapped_path(source_path):
    path = PurePosixPath(source_path)
    if path.is_absolute() or '..' in path.parts or str(path) != source_path:
        raise ValueError('invalid source path')
    mappings = (
        (BASE_OUTPUT+'/', OUTPUT+'/sources/'+BASE_VERSION+'/'),
        (BASE_LOG+'/', LOG+'/source_logs/'+BASE_VERSION+'/'),
        (REPAIR_OUTPUT+'/', OUTPUT+'/sources/'+REPAIR_VERSION+'/'),
        (REPAIR_LOG+'/', LOG+'/source_logs/'+REPAIR_VERSION+'/'),
    )
    for prefix, replacement in mappings:
        if source_path.startswith(prefix):
            return sync.local(replacement + source_path[len(prefix):])
    raise ValueError('source path is outside fixed restart owners')


def read_json(path):
    path = sync.local(path)
    payload = path.read_bytes()
    return json.loads(gzip.decompress(payload) if path.suffix == '.gz' else payload)


def checked_record(record):
    path = mapped_path(record['path'])
    if sync.file_record(path) != {'path': path.relative_to(sync.ROOT).as_posix(), 'sha256': record['sha256'], 'bytes': record['bytes']}:
        raise ValueError('copied record hash or size mismatch')
    return read_json(path)


def _record(path, digest):
    value = sync.file_record(path)
    if value['sha256'] != digest:
        raise ValueError('pinned local record changed: '+path)
    return value


def _accounting_evidence():
    record = _record(ACCOUNTING_RECEIPT, ACCOUNTING_RECEIPT_SHA256)
    receipt = sync.read_json(ACCOUNTING_RECEIPT)
    allocations = receipt.get('accounting', {}).get('allocations', {})
    expected = {'38504770': 'base preflight', '38540141': 'repair preflight', '38540142': 'repair compute'}
    expected.update({f'38504771_{i}': f'original chunk {i}' for i in ORIGINAL_CHUNKS})
    for job, label in expected.items():
        row = allocations.get(job, {})
        if (row.get('State'), row.get('ExitCode')) != ('COMPLETED', '0:0'):
            raise ValueError(label+' lacks successful scheduler evidence')
    for i in (0, 12, 24):
        row = allocations.get(f'38504771_{i}', {})
        if (row.get('State'), row.get('ExitCode')) != ('FAILED', '1:0'):
            raise ValueError('original failure evidence changed')
    return record, {job: allocations[job] for job in expected}, {f'38504771_{i}': allocations[f'38504771_{i}'] for i in (0, 12, 24)}


def _expected_bindings(base_manifest, repair_manifest, source_hash):
    base = {'version': BASE_VERSION, 'config_sha256': base_manifest['config_record']['sha256'], 'manifest_sha256': BASE_MANIFEST_SHA256, 'source_identity_sha256': source_hash}
    repair = {'version': REPAIR_VERSION, 'config_sha256': repair_manifest['config_record']['sha256'], 'manifest_sha256': REPAIR_MANIFEST_SHA256, 'source_identity_sha256': source_hash}
    return base, repair


def _verify_chunk(chunk_index, source_version, base_manifest, repair_manifest, source_rows, source_hash):
    import numpy as np

    is_repair = source_version == REPAIR_VERSION
    output = REPAIR_OUTPUT if is_repair else BASE_OUTPUT
    prefix = output + f'/chunks/chunk_{chunk_index:02d}/'
    chunk = read_json(mapped_path(prefix+'chunk.json'))
    base_binding, repair_binding = _expected_bindings(base_manifest, repair_manifest, source_hash)
    binding = {**(repair_binding if is_repair else base_binding), 'chunk_index': chunk_index}
    p1.check_gate(chunk, binding)
    if len(chunk.get('final_rows', [])) != 101:
        raise ValueError('compact row inventory differs')
    if is_repair:
        adoption_record = chunk.get('adoption')
        if adoption_record is None or adoption_record['path'] != prefix+'adoption.json':
            raise ValueError('repair adoption record differs')
        adoption = checked_record(adoption_record)
        base24 = BASE_OUTPUT+'/chunks/chunk_24/'
        original_binding = {**base_binding, 'chunk_index': 24}
        expected_failure = sync.read_json(REPAIR_MANIFEST)['failed_record']
        if adoption.get('binding') != binding or adoption.get('original_binding') != original_binding or adoption.get('base_failure') != expected_failure or adoption.get('B_recomputed') is not False or adoption.get('failed_audit_candidates_used') is not False:
            raise ValueError('repair adoption contract differs')
        if adoption.get('B_freeze', {}).get('path') != base24+'frozen_B.json.gz' or adoption.get('B_validation', {}).get('path') != base24+'B/validation.json':
            raise ValueError('repair did not reuse original B')
        if chunk.get('B_freeze') != adoption['B_freeze'] or chunk.get('B_validation') != adoption['B_validation']:
            raise ValueError('repair changed adopted B')
        freeze = checked_record(adoption['B_freeze'])
        b_validation = checked_record(adoption['B_validation'])
        c_validation = checked_record(chunk['C_validation'])
        if chunk['C_validation']['path'] != prefix+'C/validation.json' or c_validation.get('binding') != binding or c_validation.get('adoption') != adoption_record or c_validation.get('stage') != 'C' or len(c_validation.get('epochs', [])) != 2 or c_validation.get('final_epoch') != c_validation['epochs'][-1] or len(c_validation.get('audit_rows', [])) != 101 or c_validation.get('candidate_adopted_by_audit') is not False:
            raise ValueError('repair compact C acceptance differs')
    else:
        if chunk['B_freeze']['path'] != prefix+'frozen_B.json.gz':
            raise ValueError('original freeze path differs')
        freeze = checked_record(chunk['B_freeze'])
        b_validation = checked_record(chunk['B_validation'])
        c_validation = checked_record(chunk['C_validation'])
        for stage, gate in (('B', b_validation), ('C', c_validation)):
            if chunk[stage+'_validation']['path'] != prefix+stage+'/validation.json' or gate.get('binding') != binding or gate.get('stage') != stage or len(gate.get('epochs', [])) != 5 or gate.get('final_epoch') != gate['epochs'][-1] or len(gate.get('audit_rows', [])) != 101 or gate.get('candidate_adopted_by_audit') is not False:
                raise ValueError('original compact stage acceptance differs')
    for gate in (b_validation, c_validation):
        p1.check_gate(gate, binding if gate is c_validation or not is_repair else {**base_binding, 'chunk_index': 24})
    fixed = np.asarray(freeze['coverage8'], dtype='<f8')
    freeze_binding = {**base_binding, 'chunk_index': chunk_index}
    if freeze.get('binding') != freeze_binding or freeze.get('B_validation') != chunk['B_validation'] or fixed.shape != (101, 101, 8) or not np.isfinite(fixed).all() or hashlib.sha256(fixed.tobytes()).hexdigest() != freeze.get('coverage_sha256'):
        raise ValueError('frozen B identity differs')
    statistics = {stage: {'warnings': Counter(), 'max_gap': 0.0, 'max_direct': 0.0, 'analytical': 0} for stage in ('B', 'C')}
    keys = set()
    adoption_record = chunk.get('adoption')
    for i, record in enumerate(chunk['final_rows']):
        if record['path'] != prefix+f'rows/row_{i:03d}.json.gz':
            raise ValueError('compact row path differs')
        row = checked_record(record)
        source = row['source']
        if row.get('binding') != binding or source != source_rows[(chunk_index, i)] or source['total_index'] != i or source['initial_intensity'] != i/100 or len(row.get('cells', [])) != 101:
            raise ValueError('compact row identity or coverage differs')
        if is_repair and row.get('adoption') != adoption_record:
            raise ValueError('repair compact row adoption differs')
        if row['B_audit_row'] != b_validation['audit_rows'][i] or row['C_audit_row'] != c_validation['audit_rows'][i]:
            raise ValueError('compact audit provenance differs')
        expected_b_row = BASE_OUTPUT+f'/chunks/chunk_{chunk_index:02d}/B/epoch_4/row_{i:03d}.json.gz'
        expected_c_row = prefix+('C/epoch_1/' if is_repair else 'C/epoch_4/')+f'row_{i:03d}.json.gz'
        if row['B_row']['path'] != expected_b_row or row['C_row']['path'] != expected_c_row:
            raise ValueError('compact result provenance differs')
        keys.add((source['profile'], source['r0'], source['objective']))
        for budget, cell in enumerate(row['cells']):
            if cell['budget_index'] != budget or cell['vaccine_budget'] != budget/100:
                raise ValueError('cell coordinate differs')
            for stage, method in (('B', 'vaccine_only'), ('C', 'sequential')):
                policy = cell[method]
                coverage = np.asarray(policy['coverage8'], dtype='<f8')
                screening = np.asarray(policy['screening4'], dtype=float)
                if coverage.shape != (8,) or screening.shape != (4,) or not np.isfinite(coverage).all() or not np.isfinite(screening).all() or coverage.tobytes() != fixed[i, budget].tobytes() or np.any(coverage < 0) or np.any(coverage > 1) or np.any(screening < 0) or np.any(screening > 1) or (stage == 'B' and np.any(screening != 0)):
                    raise ValueError('fixed B or feasible compact policy failed')
                if not all(math.isfinite(policy[k]) for k in ('objective_per_capita', 'vaccine_used', 'npi_total')) or policy['objective_per_capita'] < -1e-12 or not -1e-12 <= policy['vaccine_used'] <= budget/100+1e-10 or not -1e-12 <= policy['npi_total'] <= 1+1e-10:
                    raise ValueError('infeasible compact policy totals')
                audit = cell[stage+'_audit']
                p1.check_audit(audit)
                if cell[stage+'_kind'] not in ('analytical', 'numerical'):
                    raise ValueError('invalid compact cell kind')
                stat = statistics[stage]
                stat['warnings'].update(set(audit['warnings']))
                stat['max_gap'] = max(stat['max_gap'], audit['scaled_gap'])
                stat['max_direct'] = max(stat['max_direct'], audit['direct_reuse_scaled_gap'])
                stat['analytical'] += cell[stage+'_kind'] == 'analytical'
    if len(keys) != 1:
        raise ValueError('chunk contains multiple combinations')
    for stage, gate in (('B', b_validation), ('C', c_validation)):
        stat = statistics[stage]
        if dict(stat['warnings']) != gate['warning_counts'] or stat['max_gap'] != gate['max_scaled_gap'] or stat['max_direct'] != gate['max_direct_reuse_scaled_gap'] or stat['analytical'] != gate['analytical_cell_count'] or 10201-stat['analytical'] != gate['numerical_cell_count']:
            raise ValueError('compact audit summary differs')
    profile, r0, objective = next(iter(keys))
    return {'chunk_index': chunk_index, 'source_version': source_version, 'profile': profile, 'r0': r0, 'objective': objective}, statistics


def verify_snapshot(snapshot, allow_stderr_review=False):
    names = selected_files()
    allowed_status = {'verified_partial_preview', 'needs_stderr_review'} if allow_stderr_review else {'verified_partial_preview'}
    if snapshot.get('status') not in allowed_status or snapshot.get('selected_chunks') != list(SELECTED_CHUNKS) or snapshot.get('full_grid_validation') is not False or snapshot.get('detailed_history_downloaded') is not False:
        raise ValueError('snapshot identity or scope mismatch')
    pins = snapshot.get('source_pins', {})
    expected_pins = {
        'base_manifest': _record(BASE_MANIFEST, BASE_MANIFEST_SHA256),
        'base_submission': _record(BASE_RECEIPT, BASE_RECEIPT_SHA256),
        'repair_manifest': _record(REPAIR_MANIFEST, REPAIR_MANIFEST_SHA256),
        'repair_submission': _record(REPAIR_RECEIPT, REPAIR_RECEIPT_SHA256),
        'accounting_receipt': _record(ACCOUNTING_RECEIPT, ACCOUNTING_RECEIPT_SHA256),
    }
    if pins != expected_pins:
        raise ValueError('snapshot source pins differ')
    accounting_record, successes, failures = _accounting_evidence()
    if accounting_record != pins['accounting_receipt'] or snapshot.get('successful_scheduler_records') != successes or snapshot.get('retained_failed_scheduler_records') != failures:
        raise ValueError('snapshot scheduler evidence differs')
    copied = snapshot.get('copied_files', [])
    if len(copied) != len(names) or {x['source_path'] for x in copied} != set(names):
        raise ValueError('copied inventory differs')
    for item in copied:
        expected = {'source_path': item['source_path'], **sync.file_record(mapped_path(item['source_path']))}
        if item != expected:
            raise ValueError('copied file changed')
    base_manifest = read_json(mapped_path(BASE_OUTPUT+'/input_manifest.json'))
    repair_manifest = read_json(mapped_path(REPAIR_OUTPUT+'/input_manifest.json'))
    if base_manifest != sync.read_json(BASE_MANIFEST) or repair_manifest != sync.read_json(REPAIR_MANIFEST):
        raise ValueError('copied scientific manifest differs')
    prepared_path = sync.local(base_manifest['source_binding']['root']+'/prepared.json.gz')
    if sync.file_record(prepared_path)['sha256'] != base_manifest['source_binding']['pins']['prepared_sha256']:
        raise ValueError('accepted prepared sources changed')
    prepared = read_json(prepared_path)
    source_rows = {(r['chunk_index'], r['total_index']): r for r in prepared['rows']}
    if len(source_rows) != 3636 or len(prepared['rows']) != 3636:
        raise ValueError('accepted coordinate inventory differs')
    base_preflight = read_json(mapped_path(BASE_OUTPUT+'/preflight.json'))
    repair_preflight = read_json(mapped_path(REPAIR_OUTPUT+'/preflight.json'))
    if base_preflight.get('manifest_sha256') != BASE_MANIFEST_SHA256 or base_preflight.get('error_count') != 0 or base_preflight.get('row_count') != 3636 or base_preflight.get('cell_count') != 367236:
        raise ValueError('base preflight differs')
    if repair_preflight.get('manifest_sha256') != REPAIR_MANIFEST_SHA256 or repair_preflight.get('error_count') != 0 or repair_preflight.get('chunk_index') != 24 or repair_preflight.get('row_count') != 101 or repair_preflight.get('cell_count') != 10201 or repair_preflight.get('B_recomputed') is not False or repair_preflight.get('failed_audit_candidates_used') is not False:
        raise ValueError('repair preflight differs')
    source_hash = hashlib.sha256(json.dumps(base_preflight['source_identity'], sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()
    if repair_preflight.get('source_identity') != base_preflight['source_identity']:
        raise ValueError('repair source identity differs')
    combinations, warnings, maximum, direct = [], Counter(), 0.0, 0.0
    for chunk in SELECTED_CHUNKS:
        version = REPAIR_VERSION if chunk == 24 else BASE_VERSION
        combination, stats = _verify_chunk(chunk, version, base_manifest, repair_manifest, source_rows, source_hash)
        combinations.append(combination)
        for stat in stats.values():
            warnings.update(stat['warnings'])
            maximum = max(maximum, stat['max_gap'])
            direct = max(direct, stat['max_direct'])
    verification = {
        'row_count': 34*101, 'cell_count': 34*10201, 'combination_count': 34, 'combinations': combinations,
        'warning_counts': dict(warnings), 'max_scaled_gap': maximum, 'max_direct_reuse_scaled_gap': direct,
        'numerical_evaluation_failure_count': 0,
        'scope': 'Copied final-row hashes, compact audits, B/C receipts and fixed-B consistency for 33 original chunks plus repaired chunk 24; detailed search/audit-history replay and 36-combination validation remain pending.',
        'optimizer_invoked': False, 'numerical_replay_performed': False, 'visual_smoothing': False, 'global_optimality_certified': False,
    }
    return verification


def extract_selected(archive_path, names):
    with tarfile.open(sync.local(archive_path), 'r:') as archive:
        members = archive.getmembers()
        if len(members) != len(names) or {m.name for m in members} != set(names) or sum(m.size for m in members) > sync.MAX_ARCHIVE_INPUT_BYTES:
            raise ValueError('archive inventory or size differs')
        for member in members:
            if not member.isfile() or member.sparse is not None:
                raise ValueError('archive contains nonregular or sparse member')
            if mapped_path(member.name).exists():
                raise FileExistsError('partial preview preserves existing local files')
        copied = []
        for member in members:
            path = mapped_path(member.name)
            sync.local(path.parent).mkdir(parents=True, exist_ok=True)
            temporary = sync.local(path.with_name(path.name+'.sync.part'))
            with archive.extractfile(member) as source, temporary.open('xb') as target:
                count = 0
                while block := source.read(1024*1024):
                    if target.write(block) != len(block):
                        raise OSError('short write')
                    count += len(block)
                target.flush(); os.fsync(target.fileno())
            if count != member.size:
                raise ValueError('member size differs')
            sync.local(temporary); sync.local(path)
            if os.name == 'nt': os.rename(temporary, path)
            else: os.link(temporary, path); sync.local(temporary).unlink()
            copied.append({'source_path': member.name, **sync.file_record(path)})
        return copied


def _environment(owner):
    env = {**os.environ, 'PYTHONDONTWRITEBYTECODE': '1', 'PYTHONNOUSERSITE': '1'}
    for name in ('TMP', 'TEMP', 'TMPDIR', 'XDG_CACHE_HOME', 'XDG_CONFIG_HOME', 'XDG_DATA_HOME', 'MPLCONFIGDIR'):
        path = sync.local(owner/name.lower()); path.mkdir(); env[name] = str(path)
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[name] = '1'
    return env


def _resume_stderr(explanation):
    if not explanation.strip():
        raise ValueError('a nonempty stderr explanation is required')
    path = sync.local(SNAPSHOT)
    snapshot = sync.read_json(path)
    if snapshot.get('status') != 'needs_stderr_review' or not snapshot.get('nonempty_stderr'):
        raise ValueError('no stopped stderr review to resume')
    verify_snapshot(snapshot, allow_stderr_review=True)
    for record in snapshot['nonempty_stderr']:
        if sync.file_record(record['path']) != {k: record[k] for k in ('path', 'sha256', 'bytes')}:
            raise ValueError('reviewed stderr changed')
    snapshot['stderr_explanation'] = explanation
    snapshot['status'] = 'verified_partial_preview'
    snapshot['verification'] = verify_snapshot(snapshot)
    temporary = sync.local(path.with_name(path.name+'.review.part'))
    with temporary.open('x', encoding='utf-8') as stream:
        json.dump(snapshot, stream, indent=2, allow_nan=False); stream.write('\n')
    os.replace(temporary, path)
    print(json.dumps({'status': snapshot['status'], 'snapshot': str(path)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true')
    parser.add_argument('--resume-stderr-explanation')
    args = parser.parse_args()
    if args.resume_stderr_explanation is not None:
        _resume_stderr(args.resume_stderr_explanation); return
    if args.verify_only:
        snapshot = sync.read_json(SNAPSHOT)
        result = verify_snapshot(snapshot)
        if result != snapshot['verification']:
            raise ValueError('saved partial verification differs')
        print(json.dumps(result)); return
    if sync.local(OUTPUT).exists() or sync.local(SNAPSHOT).exists():
        raise FileExistsError('partial preview already exists; do not repeat transport')
    source_pins = {
        'base_manifest': _record(BASE_MANIFEST, BASE_MANIFEST_SHA256),
        'base_submission': _record(BASE_RECEIPT, BASE_RECEIPT_SHA256),
        'repair_manifest': _record(REPAIR_MANIFEST, REPAIR_MANIFEST_SHA256),
        'repair_submission': _record(REPAIR_RECEIPT, REPAIR_RECEIPT_SHA256),
        'accounting_receipt': _record(ACCOUNTING_RECEIPT, ACCOUNTING_RECEIPT_SHA256),
    }
    _, successes, failures = _accounting_evidence()
    owner = sync.local(LOG+'/'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')+f'_{os.getpid()}')
    owner.mkdir(parents=True, exist_ok=False)
    env = _environment(owner)
    evidence = {'started_at_utc': datetime.now(timezone.utc).isoformat(), 'status': 'inspecting', 'commands': [], 'source_pins': source_pins}
    def papp(arguments, timeout=90):
        entry = {'argv': arguments, 'returncode': None}; evidence['commands'].append(entry); started = time.monotonic()
        try:
            result = subprocess.run(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', *arguments], cwd=sync.ROOT, env=env, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=timeout)
            entry.update(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
            if result.returncode:
                raise RuntimeError('client command failed; no automatic retry')
            return result.stdout
        except subprocess.TimeoutExpired as error:
            entry.update(outcome='timeout_no_automatic_retry', stdout=str(error.stdout or ''), stderr=str(error.stderr or '')); raise
        finally:
            entry['elapsed_seconds'] = time.monotonic()-started
    try:
        names = selected_files()
        command = ['timeout', '--signal=TERM', '--kill-after=30s', '7200s', sync.REMOTE+'/.conda-env/bin/python', '-B', '-c', REMOTE_ARCHIVE, owner.name]
        messages = [json.loads(line) for line in papp(['ssh', sync.TARGET, '--', shlex.join(command)], 7300).splitlines() if line.strip()]
        expected_path = LOG+'/'+owner.name+'/accepted_subset.tar'
        expected_paths_hash = hashlib.sha256(json.dumps(names, separators=(',', ':')).encode()).hexdigest()
        if len(messages) != 2 or messages[0].get('phase') != 'archive_inventory' or messages[1].get('phase') != 'archive_complete':
            raise ValueError('archive receipts missing')
        archive = messages[1]
        if archive['path'] != expected_path or archive['member_count'] != len(names) or archive['member_paths_sha256'] != expected_paths_hash or not 0 < archive['bytes'] <= sync.MAX_ARCHIVE_BYTES or not 0 <= archive['uncompressed_bytes'] <= sync.MAX_ARCHIVE_INPUT_BYTES or messages[0]['member_count'] != len(names) or messages[0]['uncompressed_bytes'] != archive['uncompressed_bytes']:
            raise ValueError('archive receipt mismatch')
        evidence['archive'] = archive
        destination = sync.local(owner/'accepted_subset.tar')
        transfer = ['rsync', '-z', sync.TARGET+':'+sync.REMOTE+'/'+expected_path, sync.wsl_path(destination)]
        papp([transfer[0], '--dry-run', *transfer[1:]], 600)
        if destination.exists():
            raise FileExistsError('download target exists')
        papp(transfer, 7200)
        downloaded = sync.file_record(destination)
        if downloaded['bytes'] != archive['bytes'] or downloaded['sha256'] != archive['sha256']:
            raise ValueError('downloaded archive identity mismatch')
        evidence['downloaded_archive'] = downloaded
        copied = extract_selected(destination, names)
        snapshot = {
            'status': 'verified_partial_preview', 'created_at_utc': datetime.now(timezone.utc).isoformat(),
            'source_pins': source_pins, 'selected_chunks': list(SELECTED_CHUNKS),
            'source_mapping': {'original_chunks': list(ORIGINAL_CHUNKS), 'repair24_chunks': [24], 'pending_repair_chunks': [0, 12]},
            'successful_scheduler_records': successes, 'retained_failed_scheduler_records': failures,
            'copied_files': copied, 'full_grid_validation': False, 'detailed_history_downloaded': False,
            'transfer_receipt': (owner/'receipt.json').relative_to(sync.ROOT).as_posix(),
        }
        snapshot['verification'] = verify_snapshot(snapshot)
        nonempty = [r for r in copied if r['source_path'].endswith('.err') and r['bytes']]
        snapshot['nonempty_stderr'] = nonempty
        if nonempty:
            snapshot['status'] = 'needs_stderr_review'
        with sync.local(SNAPSHOT).open('x', encoding='utf-8') as stream:
            json.dump(snapshot, stream, indent=2, allow_nan=False); stream.write('\n')
        evidence.update(status=snapshot['status'], snapshot=sync.file_record(SNAPSHOT))
    except Exception as error:
        evidence.update(status='stopped', error=str(error)); raise
    finally:
        evidence['finished_at_utc'] = datetime.now(timezone.utc).isoformat()
        with sync.local(owner/'receipt.json').open('x', encoding='utf-8') as stream:
            json.dump(evidence, stream, indent=2); stream.write('\n')
        print(json.dumps({'status': evidence['status'], 'receipt': str(owner/'receipt.json')}))


if __name__ == '__main__':
    main()
