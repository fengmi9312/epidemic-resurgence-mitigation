"""Copy a fixed completed subset for an explicitly partial, unsmoothed preview."""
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

from . import simple_sync as sync

OUTPUT = 'outputs/sequential_vaccination_transition/v2_restart_partial_p1'
LOG = 'logs/sequential_vaccination_transition/v2_restart_partial_p1'
SNAPSHOT = LOG + '/snapshot.json'
RECEIPT_SHA256 = '1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9'
MANIFEST_SHA256 = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'

# The only remote write is an isolated plain tar. Scientific outputs are read only.
REMOTE_ARCHIVE = r'''
import hashlib,json,os,pathlib,pwd,resource,signal,subprocess,sys,tarfile
root=pathlib.Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
output='outputs/sequential_vaccination_transition/v2_restart'
log='logs/sequential_vaccination_transition/v2_restart'
owner,selected,ids=sys.argv[1],json.loads(sys.argv[2]),json.loads(sys.argv[3])
if pwd.getpwuid(os.getuid()).pw_name!='t6s009077' or not owner.replace('_','').replace('T','').isdigit(): raise ValueError('owner identity')
if not selected or selected!=sorted(set(selected)) or any(type(i) is not int or not 0<=i<36 for i in selected): raise ValueError('selected chunks')
if ids!=['38504770','38504771']: raise ValueError('job identities')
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
names=[output+'/input_manifest.json',output+'/preflight.json',log+'/submission_claim.json']
unpinned=list(names)
for suffix in ('out','err'):
    name=log+'/slurm/preflight_'+ids[0]+'.'+suffix
    names.append(name); unpinned.append(name)
for i in selected:
    prefix=output+'/chunks/chunk_%02d/'%i
    names += [prefix+n for n in ('chunk.json','frozen_B.json.gz','B/validation.json','C/validation.json')]
    names += [prefix+'rows/row_%03d.json.gz'%r for r in range(101)]
    unpinned.append(prefix+'chunk.json')
    for suffix in ('out','err'):
        name=log+'/slurm/compute_'+ids[1]+'_%d.'%i+suffix
        names.append(name); unpinned.append(name)
if len(names)!=5+107*len(selected) or len(set(names))!=len(names): raise ValueError('inventory')
sizes={}
for name in names:
    path=checked(root/name)
    if not path.is_file() or path.is_symlink(): raise ValueError('nonregular source')
    sizes[name]=path.stat().st_size
size=sum(sizes.values())
if size>32*1024**3: raise ValueError('input allowance')
hashes={}
for name in unpinned:
    with (root/name).open('rb') as stream: hashes[name]=hashlib.file_digest(stream,'sha256').hexdigest()
directory=checked(root/'logs/sequential_vaccination_transition/v2_restart_partial_p1'/owner)
missing=[]; parent=directory
while not parent.exists(): missing.append(parent); parent=parent.parent
for path in reversed(missing): checked(path).mkdir(exist_ok=True)
destination=checked(directory/'accepted_subset.tar'); temporary=checked(directory/'accepted_subset.tar.part')
if destination.exists(): raise FileExistsError('archive owner already used')
print(json.dumps({'phase':'archive_inventory','member_count':len(names),'uncompressed_bytes':size}),flush=True)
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
print(json.dumps({'phase':'archive_complete','path':destination.relative_to(root).as_posix(),'bytes':destination.stat().st_size,
 'member_count':len(names),'uncompressed_bytes':size,'member_paths_sha256':hashlib.sha256(json.dumps(names,separators=(',',':')).encode()).hexdigest(),
 'unpinned_sha256':hashes}),flush=True)
'''


def selected_files(selected):
    if not selected or selected != sorted(set(selected)) or any(type(i) is not int or not 0 <= i < 36 for i in selected):
        raise ValueError('nonempty sorted distinct chunk indices required')
    names = [sync.OUTPUT+'/input_manifest.json', sync.OUTPUT+'/preflight.json', sync.LOG+'/submission_claim.json']
    names += [sync.LOG+'/slurm/preflight_38504770.'+suffix for suffix in ('out', 'err')]
    for chunk in selected:
        prefix = sync.OUTPUT + f'/chunks/chunk_{chunk:02d}/'
        names += [prefix+n for n in ('chunk.json', 'frozen_B.json.gz', 'B/validation.json', 'C/validation.json')]
        names += [prefix+f'rows/row_{i:03d}.json.gz' for i in range(101)]
        names += [sync.LOG+f'/slurm/compute_38504771_{chunk}.'+suffix for suffix in ('out', 'err')]
    return names


def mapped_path(source_path):
    path = PurePosixPath(source_path)
    if path.is_absolute() or '..' in path.parts or str(path) != source_path:
        raise ValueError('invalid source path')
    if source_path.startswith(sync.OUTPUT+'/'):
        return sync.local(OUTPUT + source_path[len(sync.OUTPUT):])
    if source_path.startswith(sync.LOG+'/'):
        return sync.local(LOG+'/source_logs' + source_path[len(sync.LOG):])
    raise ValueError('source path is outside restart outputs/logs')


def read_json(path):
    path = sync.local(path)
    payload = path.read_bytes()
    return json.loads(gzip.decompress(payload) if path.suffix == '.gz' else payload)


def checked_record(record):
    path = mapped_path(record['path'])
    actual = sync.file_record(path)
    if actual['sha256'] != record['sha256'] or actual['bytes'] != record['bytes']:
        raise ValueError('copied record hash or size mismatch')
    return read_json(path)


def select_completed(submission, accounting):
    if accounting['missing'] or accounting['failed']:
        raise ValueError('missing or failed scheduler records require diagnosis')
    preflight = accounting['allocations'].get(submission['jobs'][0]['id'], {})
    if (preflight.get('State'), preflight.get('ExitCode')) != ('COMPLETED', '0:0'):
        raise ValueError('preflight not complete')
    array = submission['jobs'][1]['id']
    selected = [i for i in range(36) if (accounting['allocations'].get(f'{array}_{i}', {}).get('State'), accounting['allocations'].get(f'{array}_{i}', {}).get('ExitCode')) == ('COMPLETED', '0:0')]
    if not selected:
        raise ValueError('no completed combinations')
    return selected


def check_audit(audit):
    if audit.get('status') not in ('valid', 'valid_with_warnings') or type(audit.get('error_count')) is not int or audit['error_count'] != 0 or type(audit.get('numerical_evaluation_failure_count')) is not int or audit['numerical_evaluation_failure_count'] != 0:
        raise ValueError('compact audit has failures')
    if type(audit.get('expected_distinct_starts')) is not int or audit['expected_distinct_starts'] < 0 or audit.get('attempted_distinct_starts') != audit['expected_distinct_starts']:
        raise ValueError('compact audit start coverage failed')
    if not isinstance(audit.get('warnings'), list) or any(not isinstance(w, str) for w in audit['warnings']):
        raise ValueError('invalid audit warnings')
    for key in ('scaled_gap', 'direct_reuse_scaled_gap'):
        value = audit.get(key)
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1e-6:
            raise ValueError('compact audit gap failed')


def check_gate(gate, binding):
    if gate.get('binding') != binding or gate.get('status') not in ('valid', 'valid_with_warnings') or gate.get('error_count') != 0 or gate.get('errors') != [] or gate.get('row_count') != 101 or gate.get('cell_count') != 10201:
        raise ValueError('partial chunk/stage acceptance failed')
    if gate.get('global_optimality_certified') is not False or gate.get('visual_smoothing') is not False:
        raise ValueError('unsupported scientific guarantee')


def verify_snapshot(snapshot):
    """Verify downloaded final bytes and compact audits, without detailed-history replay."""
    import numpy as np

    selected = snapshot['selected_chunks']
    names = selected_files(selected)
    if snapshot.get('status') != 'verified_partial_preview' or snapshot.get('manifest_sha256') != MANIFEST_SHA256 or snapshot.get('full_grid_validation') is not False or snapshot.get('detailed_history_downloaded') is not False:
        raise ValueError('snapshot identity or scope mismatch')
    submission_record = snapshot['submission']
    if submission_record['sha256'] != RECEIPT_SHA256 or sync.file_record(submission_record['path']) != submission_record:
        raise ValueError('released submission changed')
    submission = sync.read_json(submission_record['path'])
    if select_completed(submission, snapshot['accounting']) != selected:
        raise ValueError('selected scope differs from scheduler completion evidence')
    copied = snapshot['copied_files']
    if len(copied) != len(names) or {x['source_path'] for x in copied} != set(names):
        raise ValueError('copied file inventory differs')
    for item in copied:
        expected = {'source_path': item['source_path'], **sync.file_record(mapped_path(item['source_path']))}
        if item != expected:
            raise ValueError('snapshot copied file changed')
    manifest = read_json(mapped_path(sync.OUTPUT+'/input_manifest.json'))
    if manifest != sync.read_json(sync.MANIFEST) or sync.file_record(sync.MANIFEST)['sha256'] != MANIFEST_SHA256:
        raise ValueError('input manifest differs')
    prepared_path = sync.local(manifest['source_binding']['root']+'/prepared.json.gz')
    if sync.file_record(prepared_path)['sha256'] != manifest['source_binding']['pins']['prepared_sha256']:
        raise ValueError('original prepared sources changed')
    prepared = read_json(prepared_path)
    source_rows = {(r['chunk_index'], r['total_index']):r for r in prepared['rows']}
    if len(source_rows) != 3636 or len(prepared['rows']) != 3636:
        raise ValueError('original source coordinate inventory differs')
    preflight = read_json(mapped_path(sync.OUTPUT+'/preflight.json'))
    if preflight.get('manifest_sha256') != MANIFEST_SHA256 or preflight.get('status') != 'valid' or preflight.get('error_count') != 0 or preflight.get('errors') != [] or preflight.get('row_count') != 3636 or preflight.get('cell_count') != 367236:
        raise ValueError('preflight evidence differs')
    source_hash = hashlib.sha256(json.dumps(preflight['source_identity'], sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()
    warning_counts, maximum, direct_maximum = Counter(), 0.0, 0.0
    combinations = []
    for index in selected:
        prefix = sync.OUTPUT+f'/chunks/chunk_{index:02d}/'
        chunk = read_json(mapped_path(prefix+'chunk.json'))
        binding = {'version':'v2_restart', 'config_sha256':manifest['config_record']['sha256'], 'manifest_sha256':MANIFEST_SHA256, 'source_identity_sha256':source_hash, 'chunk_index':index}
        check_gate(chunk, binding)
        if len(chunk['final_rows']) != 101 or chunk['B_freeze']['path'] != prefix+'frozen_B.json.gz':
            raise ValueError('chunk row/freeze inventory differs')
        freeze = checked_record(chunk['B_freeze'])
        fixed = np.asarray(freeze['coverage8'], dtype='<f8')
        if freeze['binding'] != binding or freeze['B_validation'] != chunk['B_validation'] or fixed.shape != (101,101,8) or not np.isfinite(fixed).all() or hashlib.sha256(fixed.tobytes()).hexdigest() != freeze['coverage_sha256']:
            raise ValueError('frozen B identity differs')
        stages, statistics = {}, {}
        for stage in ('B','C'):
            if chunk[stage+'_validation']['path'] != prefix+stage+'/validation.json':
                raise ValueError('stage receipt path differs')
            gate = checked_record(chunk[stage+'_validation'])
            check_gate(gate, binding)
            if gate['stage'] != stage or gate['B_freeze'] != (None if stage=='B' else chunk['B_freeze']) or len(gate['epochs']) != 5 or gate['final_epoch'] != gate['epochs'][-1] or len(gate['audit_rows']) != 101 or gate['candidate_adopted_by_audit'] is not False:
                raise ValueError('stage search/audit inventory differs')
            if [r['path'] for r in gate['epochs']] != [prefix+stage+f'/epoch_{e}.json' for e in range(5)]:
                raise ValueError('stage epoch paths differ')
            stages[stage] = gate
            statistics[stage] = {'warnings':Counter(),'max_gap':0.0,'max_direct':0.0,'analytical':0}
        keys = set()
        for i, record in enumerate(chunk['final_rows']):
            if record['path'] != prefix+f'rows/row_{i:03d}.json.gz':
                raise ValueError('final row path differs')
            row = checked_record(record)
            source = row['source']
            if row['binding'] != binding or source != source_rows[(index,i)] or source['total_index'] != i or source['initial_intensity'] != i/100 or len(row['cells']) != 101:
                raise ValueError('row identity/coverage differs')
            keys.add((source['profile'], source['r0'], source['objective']))
            for stage in ('B','C'):
                if row[stage+'_audit_row'] != stages[stage]['audit_rows'][i]:
                    raise ValueError('compact audit provenance differs')
                if row[stage+'_audit_row']['path'] != prefix+stage+f'/audit/row_{i:03d}.json.gz' or row[stage+'_row']['path'] != prefix+stage+f'/epoch_4/row_{i:03d}.json.gz':
                    raise ValueError('compact result provenance path differs')
            for b, cell in enumerate(row['cells']):
                if cell['budget_index'] != b or cell['vaccine_budget'] != b/100:
                    raise ValueError('cell coordinate differs')
                for stage, method in (('B','vaccine_only'),('C','sequential')):
                    policy = cell[method]
                    coverage = np.asarray(policy['coverage8'], dtype='<f8')
                    screening = np.asarray(policy['screening4'], dtype=float)
                    if coverage.shape != (8,) or screening.shape != (4,) or not np.isfinite(coverage).all() or not np.isfinite(screening).all() or coverage.tobytes() != fixed[i,b].tobytes() or np.any(coverage < 0) or np.any(coverage > 1) or np.any(screening < 0) or np.any(screening > 1) or (stage=='B' and np.any(screening != 0)):
                        raise ValueError('fixed B or feasible policy failed')
                    if not all(math.isfinite(policy[k]) for k in ('objective_per_capita','vaccine_used','npi_total')) or policy['objective_per_capita'] < -1e-12 or not -1e-12 <= policy['vaccine_used'] <= b/100+1e-10 or not -1e-12 <= policy['npi_total'] <= 1+1e-10:
                        raise ValueError('infeasible policy totals')
                    audit = cell[stage+'_audit']
                    check_audit(audit)
                    if cell[stage+'_kind'] not in ('analytical','numerical'):
                        raise ValueError('invalid cell kind')
                    stat = statistics[stage]
                    stat['warnings'].update(set(audit['warnings']))
                    stat['max_gap'] = max(stat['max_gap'],audit['scaled_gap'])
                    stat['max_direct'] = max(stat['max_direct'],audit['direct_reuse_scaled_gap'])
                    stat['analytical'] += cell[stage+'_kind']=='analytical'
        if len(keys)!=1:
            raise ValueError('chunk contains multiple combinations')
        combinations.append({'chunk_index':index,'profile':next(iter(keys))[0],'r0':next(iter(keys))[1],'objective':next(iter(keys))[2]})
        for stage, stat in statistics.items():
            gate = stages[stage]
            if dict(stat['warnings']) != gate['warning_counts'] or stat['max_gap'] != gate['max_scaled_gap'] or stat['max_direct'] != gate['max_direct_reuse_scaled_gap'] or stat['analytical'] != gate['analytical_cell_count'] or 10201-stat['analytical'] != gate['numerical_cell_count']:
                raise ValueError('stage compact audit summary differs')
            warning_counts.update(stat['warnings'])
            maximum=max(maximum,stat['max_gap']); direct_maximum=max(direct_maximum,stat['max_direct'])
    return {'row_count':len(selected)*101,'cell_count':len(selected)*10201,'combination_count':len(selected),'combinations':combinations,
            'warning_counts':dict(warning_counts),'max_scaled_gap':maximum,'max_direct_reuse_scaled_gap':direct_maximum,'numerical_evaluation_failure_count':0,
            'scope':'Copied final-row hashes, compact audits, B/C receipts and fixed-B consistency only; detailed search/audit-history replay and global validation remain pending.',
            'optimizer_invoked':False,'numerical_replay_performed':False,'visual_smoothing':False,'global_optimality_certified':False}


def extract_selected(archive_path, names):
    with tarfile.open(sync.local(archive_path),'r:') as archive:
        members=archive.getmembers()
        if len(members)!=len(names) or {m.name for m in members}!=set(names) or sum(m.size for m in members)>sync.MAX_ARCHIVE_INPUT_BYTES:
            raise ValueError('archive inventory/size differs')
        for member in members:
            if not member.isfile() or member.sparse is not None:
                raise ValueError('archive contains nonregular/sparse member')
            path=mapped_path(member.name)
            if path.exists():
                raise FileExistsError('partial preview preserves existing local files')
        copied=[]
        for member in members:
            path=mapped_path(member.name)
            sync.local(path.parent).mkdir(parents=True,exist_ok=True)
            temporary=sync.local(path.with_name(path.name+'.sync.part'))
            with archive.extractfile(member) as source, temporary.open('xb') as target:
                count=0
                while block:=source.read(1024*1024):
                    if target.write(block)!=len(block): raise OSError('short write')
                    count+=len(block)
                target.flush(); os.fsync(target.fileno())
            if count!=member.size: raise ValueError('member size differs')
            sync.local(temporary); sync.local(path)
            if os.name=='nt': os.rename(temporary,path)
            else: os.link(temporary,path); sync.local(temporary).unlink()
            copied.append({'source_path':member.name,**sync.file_record(path)})
        return copied


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt')
    parser.add_argument('--verify-only',action='store_true')
    args=parser.parse_args()
    if args.verify_only:
        snapshot=sync.read_json(SNAPSHOT)
        result=verify_snapshot(snapshot)
        if result!=snapshot['verification']: raise ValueError('saved partial verification differs')
        print(json.dumps(result)); return
    if not args.receipt: parser.error('--receipt is required for a new copy')
    submission_record=sync.file_record(args.receipt)
    if submission_record['sha256']!=RECEIPT_SHA256: raise ValueError('wrong released receipt')
    submission=sync.read_json(args.receipt)
    if submission['manifest_sha256']!=MANIFEST_SHA256: raise ValueError('wrong scientific identity')
    sync.accounting_status(submission,'')
    if sync.local(OUTPUT).exists() or sync.local(SNAPSHOT).exists(): raise FileExistsError('partial preview already exists; do not repeat transport')
    owner=sync.local(LOG+'/'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')+f'_{os.getpid()}')
    owner.mkdir(parents=True,exist_ok=False)
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','PYTHONNOUSERSITE':'1'}
    for name in ('TMP','TEMP','TMPDIR','XDG_CACHE_HOME','XDG_CONFIG_HOME','XDG_DATA_HOME','MPLCONFIGDIR'):
        path=sync.local(owner/name.lower()); path.mkdir(); env[name]=str(path)
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): env[name]='1'
    evidence={'started_at_utc':datetime.now(timezone.utc).isoformat(),'submission':submission_record,'status':'inspecting','commands':[]}
    def papp(arguments,timeout=90):
        entry={'argv':arguments,'returncode':None}; evidence['commands'].append(entry); started=time.monotonic()
        try:
            result=subprocess.run(['wsl.exe','--exec','/usr/local/bin/papp_cloud',*arguments],cwd=sync.ROOT,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=timeout)
            entry.update(returncode=result.returncode,stdout=result.stdout,stderr=result.stderr)
            if result.returncode: raise RuntimeError('client command failed; no automatic retry')
            return result.stdout
        except subprocess.TimeoutExpired as error:
            entry.update(outcome='timeout_no_automatic_retry',stdout=str(error.stdout or ''),stderr=str(error.stderr or '')); raise
        finally: entry['elapsed_seconds']=time.monotonic()-started
    try:
        raw=papp(['ssh',sync.TARGET,'--','sacct','-n','-P','-j',','.join(j['id'] for j in submission['jobs']),'-o',sync.FIELDS])
        accounting=sync.accounting_status(submission,raw)
        evidence.update(accounting_raw=raw,accounting=accounting)
        selected=select_completed(submission,accounting); names=selected_files(selected)
        evidence['selected_chunks']=selected
        command=['timeout','--signal=TERM','--kill-after=30s','7200s',sync.REMOTE+'/.conda-env/bin/python','-B','-c',REMOTE_ARCHIVE,owner.name,json.dumps(selected,separators=(',',':')),json.dumps(['38504770','38504771'],separators=(',',':'))]
        messages=[json.loads(line) for line in papp(['ssh',sync.TARGET,'--',shlex.join(command)],7300).splitlines() if line.strip()]
        expected_path=LOG+'/'+owner.name+'/accepted_subset.tar'
        expected_hash=hashlib.sha256(json.dumps(names,separators=(',',':')).encode()).hexdigest()
        if len(messages)!=2 or messages[0].get('phase')!='archive_inventory' or messages[1].get('phase')!='archive_complete': raise ValueError('archive receipts missing')
        record=messages[1]
        if record['path']!=expected_path or record['member_count']!=len(names) or record['member_paths_sha256']!=expected_hash or not 0<record['bytes']<=sync.MAX_ARCHIVE_BYTES or not 0<=record['uncompressed_bytes']<=sync.MAX_ARCHIVE_INPUT_BYTES or messages[0]['member_count']!=len(names) or messages[0]['uncompressed_bytes']!=record['uncompressed_bytes']: raise ValueError('archive receipt mismatch')
        unpinned={n for n in names if n.startswith(sync.LOG+'/') or n.endswith('/chunk.json') or n in (sync.OUTPUT+'/input_manifest.json',sync.OUTPUT+'/preflight.json')}
        if set(record['unpinned_sha256'])!=unpinned: raise ValueError('remote hash coverage mismatch')
        evidence['archive']=record
        destination=sync.local(owner/'accepted_subset.tar')
        transfer=['rsync','-z',sync.TARGET+':'+sync.REMOTE+'/'+expected_path,sync.wsl_path(destination)]
        papp([transfer[0],'--dry-run',*transfer[1:]],600)
        if destination.exists(): raise FileExistsError('download target exists')
        papp(transfer,7200)
        evidence['downloaded_archive']=sync.file_record(destination)
        if evidence['downloaded_archive']['bytes']!=record['bytes']: raise ValueError('archive bytes mismatch')
        copied=extract_selected(destination,names)
        for name,digest in record['unpinned_sha256'].items():
            if sync.file_record(mapped_path(name))['sha256']!=digest: raise ValueError('remote/local hash mismatch')
        snapshot={'status':'verified_partial_preview','created_at_utc':datetime.now(timezone.utc).isoformat(),'submission':submission_record,
                  'manifest_sha256':MANIFEST_SHA256,'selected_chunks':selected,'accounting':accounting,'copied_files':copied,
                  'full_grid_validation':False,'detailed_history_downloaded':False,'transfer_receipt':(owner/'receipt.json').relative_to(sync.ROOT).as_posix()}
        snapshot['verification']=verify_snapshot(snapshot)
        nonempty=[r for r in copied if r['source_path'].endswith('.err') and r['bytes']]
        snapshot['nonempty_stderr']=nonempty
        if nonempty:
            snapshot['status']='needs_stderr_review'
        with sync.local(SNAPSHOT).open('x',encoding='utf-8') as stream: json.dump(snapshot,stream,indent=2,allow_nan=False); stream.write('\n')
        evidence.update(status='needs_stderr_review' if nonempty else 'verified_partial_preview',snapshot=sync.file_record(SNAPSHOT))
    except Exception as error:
        evidence.update(status='stopped',error=str(error)); raise
    finally:
        evidence['finished_at_utc']=datetime.now(timezone.utc).isoformat()
        with sync.local(owner/'receipt.json').open('x',encoding='utf-8') as stream: json.dump(evidence,stream,indent=2); stream.write('\n')
        print(json.dumps({'status':evidence['status'],'receipt':str(owner/'receipt.json')}))


if __name__=='__main__':
    main()
