"""Submit one new held v4 chain using observed CPU headroom; preserve sequential."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import time

ROOT = Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
CONFIG = 'config/experiments/joint_vaccination_transition_v4_targeted.json'
MANIFEST = 'config/experiments/joint_vaccination_transition_v4_targeted.manifest.json'
SCRIPT = 'experiments/joint_vaccination_transition/slurm/targeted.sbatch'
LOG = 'logs/joint_vaccination_transition/v4_targeted'
OUTPUT = 'outputs/joint_vaccination_transition/v4_targeted'
STAGES = ('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
COMMANDS = []


def now():
    return datetime.now(timezone.utc).isoformat()


def command(*arguments):
    started = time.monotonic(); item = {'argv': list(arguments), 'started_at_utc': now()}
    try:
        result = subprocess.run(arguments, capture_output=True, text=True, timeout=45)
        item.update(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
        if len(result.stdout.encode()) + len(result.stderr.encode()) > 1024**2:
            raise RuntimeError('scheduler response exceeds finite evidence budget')
        if result.returncode:
            raise RuntimeError(f'command failed: {arguments[0]} exit {result.returncode}')
        return result.stdout.strip()
    except subprocess.TimeoutExpired as error:
        item.update(returncode=None, outcome='unknown_timeout_no_retry',
                    stdout=(error.stdout or b'').decode(errors='replace') if isinstance(error.stdout, bytes) else error.stdout or '',
                    stderr=(error.stderr or b'').decode(errors='replace') if isinstance(error.stderr, bytes) else error.stderr or '')
        raise RuntimeError(f'command timed out; outcome unknown, do not retry: {arguments[0]}') from error
    finally:
        item['elapsed_seconds'] = time.monotonic() - started
        if arguments[0] != 'realpath': COMMANDS.append(item)


def checked(path):
    path = Path(path)
    result = Path(command('realpath', '-m', str(path)))
    if result != path or not (result == ROOT or ROOT in result.parents):
        raise ValueError('remote path escapes root or follows a symbolic link')
    return result


def mkdir(path):
    path = checked(path); missing = []
    while not path.exists(): missing.append(path); path = path.parent
    for path in reversed(missing): checked(path).mkdir()


def save(path, record):
    mkdir(path.parent)
    temporary = checked(path.with_suffix('.tmp'))
    temporary.write_text(json.dumps(record, sort_keys=True, indent=2) + '\n', encoding='utf-8')
    checked(temporary).replace(checked(path))


def verify_manifest(expected):
    data = checked(ROOT / MANIFEST).read_bytes()
    if hashlib.sha256(data).hexdigest() != expected: raise ValueError('manifest raw identity differs')
    manifest = json.loads(data)
    records = [manifest['config_record'], *manifest['code_records']]
    if 'targets_record' in manifest: records.append(manifest['targets_record'])
    if 'regions_record' in manifest: records.append(manifest['regions_record'])
    if 'plan_record' in manifest: records.append(manifest['plan_record'])
    seen = {}
    for record in records:
        relative = PurePosixPath(record['path'])
        if relative.is_absolute() or '..' in relative.parts or str(relative) != record['path'] or '\\' in record['path']:
            raise ValueError('noncanonical manifest path')
        if record['path'] in seen:
            if seen[record['path']] != record: raise ValueError('conflicting duplicate manifest record')
            continue
        data = checked(ROOT / record['path']).read_bytes()
        if len(data) != record['bytes'] or hashlib.sha256(data).hexdigest() != record['sha256']:
            raise ValueError('deployed source mismatch: ' + record['path'])
        seen[record['path']] = record
    if not {CONFIG, SCRIPT, 'experiments/joint_vaccination_transition/slurm/targeted_submit.py', 'experiments/joint_vaccination_transition/targeted_run.py'} <= set(seen):
        raise ValueError('manifest omits required execution code')
    if manifest['config_record']['path'] != CONFIG: raise ValueError('wrong config identity')
    config = json.loads(checked(ROOT / CONFIG).read_text(encoding='utf-8'))
    target = config.get('targets_file')
    if target and target not in seen: raise ValueError('manifest omits selected region plan')
    if config.get('plan_record') and seen.get(config['plan_record']['path']) != config['plan_record']:
        raise ValueError('manifest omits or changes the selected region plan')
    return manifest, config


def seconds(value):
    match = re.fullmatch(r'(?:(\d+)-)?(\d+):(\d{2}):(\d{2})', value)
    if not match or int(match[3]) >= 60 or int(match[4]) >= 60: raise ValueError('invalid finite wall limit')
    return int(match[1] or 0)*86400 + int(match[2])*3600 + int(match[3])*60 + int(match[4])


def memory_mib(value):
    match = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGT]?)', value)
    if not match: raise ValueError('invalid memory value')
    return float(match[1]) * {'K': 1/1024, '': 1, 'M': 1, 'G': 1024, 'T': 1024**2}[match[2]]


def fields(line):
    return dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9_]*)=(\S+)', line))


def validate_scheduler(settings):
    if set(settings) != {'partition', 'array_tasks', 'array_concurrency', 'resources'} or settings['array_tasks'] != 13 or not 1 <= settings['array_concurrency'] <= 13:
        raise ValueError('v4 requires exactly13 grouped allocations and explicit concurrency')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', settings['partition']) or set(settings['resources']) != set(STAGES):
        raise ValueError('invalid stage resources or partition')
    for resource in settings['resources'].values():
        if set(resource) != {'cpus', 'memory_gib', 'hours'} or any(type(v) is not int for v in resource.values()) or not 1 <= resource['cpus'] <= 96 or not 1 <= resource['memory_gib'] <= 375 or not 1 <= resource['hours'] <= 120:
            raise ValueError('finite CPU/memory/wall request required')


def scheduler_capacity(settings):
    validate_scheduler(settings); partition = settings['partition']
    shapes = command('sinfo', '-N', '-h', '-p', partition, '-o', '%P|%a|%c|%m')
    nodes = [line.split('|') for line in shapes.splitlines()]
    nodes = [row for row in nodes if len(row)==4 and row[0].rstrip('*')==partition and row[1]=='up' and row[2].isdigit() and row[3].isdigit()]
    if not nodes: raise RuntimeError('requested partition has no UP node shape')
    node_cpus, node_memory = min(int(r[2]) for r in nodes), min(int(r[3]) for r in nodes)
    details = command('scontrol', 'show', 'partition', partition, '-o'); limits = fields(details)
    if limits.get('PartitionName') != partition or limits.get('State') != 'UP': raise RuntimeError('partition identity/state mismatch')
    for request in settings['resources'].values():
        if request['cpus'] > node_cpus or request['memory_gib']*1024 > node_memory: raise RuntimeError('stage exceeds node shape')
        memory_limit = limits.get('MaxMemPerCPU')
        if memory_limit not in (None, 'UNLIMITED') and request['memory_gib']*1024 > int(memory_limit)*request['cpus']: raise RuntimeError('stage exceeds MaxMemPerCPU')
        wall_limit = limits.get('MaxTime')
        if wall_limit is None or (wall_limit != 'UNLIMITED' and request['hours']*3600 > seconds(wall_limit)): raise RuntimeError('stage exceeds partition wall limit')
    assoc = command('sacctmgr', '-nP', 'show', 'assoc', 'where', 'user=t6s009077', 'format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs')
    rows = [line.rstrip('|').split('|') for line in assoc.splitlines()]
    rows = [r for r in rows if len(r)==6 and r[0]=='bscc-t6' and r[2]=='t6s009077' and r[3] in ('',partition)]
    rows = [r for r in rows if r[3]==partition] or rows
    if len(rows)!=1: raise RuntimeError('expected one applicable direct user association')
    row=rows[0]; tres=dict(part.split('=',1) for part in row[4].split(',') if '=' in part)
    if not tres.get('cpu','').isdigit() or not row[5].isdigit() or not re.fullmatch(r'[A-Za-z0-9_.-]+',row[1]): raise RuntimeError('finite direct CPU/submit limits missing')
    queue = command('squeue','-h','-r','-u','t6s009077','-o','%i')
    identifiers=queue.splitlines()
    if len(set(identifiers))!=len(identifiers) or any(not re.fullmatch(r'[0-9]+(?:_[0-9]+)?',v) for v in identifiers): raise RuntimeError('malformed expanded user queue')
    running = command('squeue','-h','-r','-u','t6s009077','-t','RUNNING,COMPLETING','-o','%C')
    if any(not v.isdigit() for v in running.splitlines()): raise RuntimeError('invalid user CPU snapshot')
    current_cpus=sum(int(v) for v in running.splitlines()); cap=int(tres['cpu']); submit=int(row[5])
    maximum=max(settings['resources']['compute']['cpus']*settings['array_concurrency'],max(r['cpus'] for r in settings['resources'].values()))
    if len(identifiers)+17 > submit or current_cpus+maximum > cap: raise RuntimeError('insufficient observed free CPU/submission headroom')
    return {'partition':partition,'account':row[1],'cpu_limit':cap,'max_submit':submit,'current_submitted':len(identifiers),'current_user_running_cpus':current_cpus,'node_cpus':node_cpus,'node_memory_mib':node_memory,'array_tasks':13,'max_active_chunks':settings['array_concurrency'],'partition_snapshot':shapes,'partition_details':details,'observed_user_assoc':assoc,'user_queue_snapshot':queue,'user_running_cpu_snapshot':running,'limit_scope':'observed direct user association; inherited limits unknown; actual scheduler acceptance required'}


def verify_acceptance(jobs, queue, details, capacity):
    accepted={}
    for line in queue.splitlines():
        row=line.split('|')
        if len(row)!=9 or row[0] in accepted: raise RuntimeError('malformed/duplicate acceptance row')
        accepted[row[0]]=row
    expected={f"{j['id']}_{i}" if j['stage']=='compute' else j['id'] for j in jobs for i in (range(13) if j['stage']=='compute' else [0])}
    if set(accepted)!=expected: raise RuntimeError('exact17-task acceptance coverage required')
    for job in jobs:
        allocations=[]
        ids=[f"{job['id']}_{i}" for i in range(13)] if job['stage']=='compute' else [job['id']]
        for identifier in ids:
            r=accepted[identifier]
            if r[1]!='PENDING' or r[6]!=str(ROOT) or not r[4].isdigit() or not job['cpus'] <= int(r[4]) <= capacity['node_cpus']: raise RuntimeError('accepted state/path/CPU mismatch')
            if not job['memory_gib']*1024 <= memory_mib(r[5]) <= capacity['node_memory_mib'] or seconds(r[7])!=job['time_hours']*3600 or r[8]!=capacity['partition']: raise RuntimeError('accepted memory/time/partition mismatch')
            if job['depends_on']:
                if not re.fullmatch(rf"afterok:{re.escape(job['depends_on'])}(?:_\*)?(?:\(unfulfilled\))?",r[3]): raise RuntimeError('accepted dependency mismatch')
            elif r[2]!='JobHeldUser' or r[3] not in ('','(null)','N/A'): raise RuntimeError('preflight hold missing')
            allocations.append({'id':identifier,'cpus':int(r[4]),'memory_mib':memory_mib(r[5]),'time_hours':job['time_hours'],'dependency':r[3]})
        seen=set(); throttle=False
        records=[fields(line) for line in details[job['id']].splitlines() if line.strip()]
        if not records: raise RuntimeError('missing scheduler job detail')
        for r in records:
            if r.get('WorkDir')!=str(ROOT) or r.get('Command')!=str(ROOT/SCRIPT) or r.get('Account')!=capacity['account'] or r.get('JobName')!=job['name'] or r.get('Partition')!=capacity['partition']: raise RuntimeError('scheduler execution identity mismatch')
            if r.get('JobState')!='PENDING' or r.get('NumNodes') not in ('1','1-1') or r.get('NumTasks')!='1': raise RuntimeError('scheduler allocation shape/state mismatch')
            if job['stage']=='compute':
                spec=r.get('ArrayTaskId',''); concurrency=r.get('ArrayTaskThrottle','')
                if r.get('ArrayJobId')!=job['id']: raise RuntimeError('array parent mismatch')
                if spec=='4294967294': spec=r.get('ArrayTaskStr','')
                spec,_,inline=spec.partition('%'); concurrency=inline or concurrency
                if concurrency:
                    if concurrency!=str(capacity['max_active_chunks']): raise RuntimeError('array throttle mismatch')
                    throttle=True
                if not re.fullmatch(r'\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*',spec): raise RuntimeError('array index parse failed')
                for part in spec.split(','):
                    bounds=[int(v) for v in part.split('-')]; lower,upper=bounds[0],bounds[-1]
                    if not 0 <= lower <= upper < 13: raise RuntimeError('array index outside0..12')
                    seen.update(range(lower,upper+1))
            elif r.get('JobId')!=job['id']: raise RuntimeError('serial identity mismatch')
            for key,value in (('StdOut',job['stdout']),('StdErr',job['stderr'])):
                options={value,value.replace('%j',job['id']),value.replace('%A',job['id'])}
                options|={value.replace('%A',job['id']).replace('%a',str(i)) for i in range(13)}
                if job['stage']=='compute' and r.get('JobId')==job['id']:
                    options.add(value.replace('%A',job['id']).replace('%a','4294967294'))
                if r.get(key) not in options: raise RuntimeError('scheduler log path mismatch')
            if job['stage']=='preflight' and r.get('Reason')!='JobHeldUser': raise RuntimeError('preflight no longer held')
        if job['stage']=='compute' and (seen!=set(range(13)) or not throttle): raise RuntimeError('array coverage/throttle missing')
        job['accepted_allocations']=allocations
    compute=next(j for j in jobs if j['stage']=='compute')
    peak=max(a['cpus'] for a in compute['accepted_allocations'])*capacity['max_active_chunks']
    if peak+capacity['current_user_running_cpus']>capacity['cpu_limit']: raise RuntimeError('actual accepted CPU exceeds observed headroom')


def submit_chain(config, digest, capacity, receipt_path, record):
    dependency=None
    try:
        for stage in STAGES:
            resource=config['scheduler']['resources'][stage]
            suffix='%A_%a' if stage=='compute' else '%j'
            stdout=checked(ROOT/LOG/'slurm'/f'{stage}_{suffix}.out'); stderr=checked(ROOT/LOG/'slurm'/f'{stage}_{suffix}.err')
            name='joint-v4-targeted-'+stage
            args=['sbatch','--parsable','--no-requeue',f'--job-name={name}',f"--partition={capacity['partition']}",f"--account={capacity['account']}",'--nodes=1','--ntasks=1',f"--cpus-per-task={resource['cpus']}",f"--mem={resource['memory_gib']}G",f"--time={resource['hours']}:00:00",f'--chdir={ROOT}',f'--output={stdout}',f'--error={stderr}',f"--export=ALL,JT_STAGE={stage},JT_WORKERS={resource['cpus']},JT_CONFIG={CONFIG},JT_MANIFEST={MANIFEST}"]
            if dependency: args += [f'--dependency=afterok:{dependency}','--kill-on-invalid-dep=yes']
            else: args.append('--hold')
            if stage=='compute': args.append(f"--array=0-12%{capacity['max_active_chunks']}")
            response=command(*args,str(ROOT/SCRIPT))
            matched=re.fullmatch(r'([0-9]+)(?:;[A-Za-z0-9_.-]+)?',response)
            if not matched: raise RuntimeError('sbatch response has no exact parsable ID; no retry')
            identifier=matched.group(1)
            record['jobs'].append({'stage':stage,'id':identifier,'name':name,'depends_on':dependency,'cpus':resource['cpus'],'memory_gib':resource['memory_gib'],'time_hours':resource['hours'],'stdout':str(stdout),'stderr':str(stderr)})
            dependency=identifier; record['commands']=COMMANDS.copy(); save(receipt_path,record)
        ids=','.join(j['id'] for j in record['jobs'])
        queue=command('squeue','-h','-r','-j',ids,'-o','%i|%T|%R|%E|%C|%m|%Z|%l|%P')
        details={j['id']:command('scontrol','show','job',j['id'],'-o') for j in record['jobs']}
        record.update(acceptance_snapshot=queue,acceptance_details=details)
        verify_acceptance(record['jobs'],queue,details,capacity)
        verify_manifest(digest)
        record.update(status='accepted_held',commands=COMMANDS.copy()); save(receipt_path,record)
        command('scontrol','release',record['jobs'][0]['id'])
        record.update(status='released',released_at_utc=now(),commands=COMMANDS.copy()); save(receipt_path,record)
    except Exception as error:
        record.update(status='stopped_no_retry',error=str(error),commands=COMMANDS.copy()); save(receipt_path,record)
        raise


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',default=CONFIG); parser.add_argument('--manifest',default=MANIFEST); parser.add_argument('--manifest-sha256',required=True)
    args=parser.parse_args()
    if args.config!=CONFIG or args.manifest!=MANIFEST or not re.fullmatch(r'[0-9a-f]{64}',args.manifest_sha256): parser.error('exact v4 config/manifest and SHA256 required')
    expected_python=Path(command('realpath','-m',str(ROOT/'.conda-env/bin/python')))
    if checked(ROOT)!=ROOT or Path.cwd().resolve()!=ROOT or command('id','-un')!='t6s009077' or ROOT not in expected_python.parents or Path(sys.executable).resolve()!=expected_python: raise RuntimeError('wrong project root/user/Python')
    manifest,config=verify_manifest(args.manifest_sha256)
    if config.get('version')!='v4_targeted': raise ValueError('wrong run version')
    if config.get('output_root')!=OUTPUT or config.get('log_root')!=LOG: raise ValueError('wrong v4 output/log owners')
    claim=checked(ROOT/LOG/'submission_claim.json')
    if claim.exists(): raise FileExistsError('new joint run already claimed; inspect existing receipt')
    capacity=scheduler_capacity(config['scheduler'])
    command('bash','-n',str(checked(ROOT/SCRIPT)))
    mkdir(ROOT/LOG/'slurm'); mkdir(ROOT/LOG/'submissions'); checked(ROOT/OUTPUT)
    path=checked(ROOT/LOG/'submissions'/('submission_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+str(os.getpid())+'.json'))
    resources=config['scheduler']['resources']; serial=[v for k,v in resources.items() if k!='compute']
    record={'study':'joint_vaccination_transition','version':'v4_targeted','status':'submitting','created_at_utc':now(),'config':CONFIG,'manifest':MANIFEST,'manifest_sha256':args.manifest_sha256,'output_root':OUTPUT,'log_root':LOG,'scheduler_capacity':capacity,'scheduler_task_count':17,'science_chunk_count':36,'chunk_assignment':'task i processes i,i+13,i+26 <36 serially, fresh process per chunk; first failure stops group','dependency_graph':'held preflight -> compute13 -> validate-cells -> aggregate -> validate-aggregate','jobs':[],'commands':COMMANDS.copy(),'automatic_retry':False,'automatic_cancel':False,'estimate':{'compute_expected_hours':None,'requested_compute_cpu_hours_limit':13*resources['compute']['cpus']*resources['compute']['hours'],'requested_total_cpu_hours_limit':13*resources['compute']['cpus']*resources['compute']['hours']+sum(v['cpus']*v['hours'] for v in serial),'allocated_node_hours_limit':13*resources['compute']['hours']+sum(v['hours'] for v in serial),'critical_path_requested_hours_limit_excluding_queue':resources['compute']['hours']+sum(v['hours'] for v in serial),'note':'Finite scheduler limits, not measured cost or expected runtime; unused CPU planning based on captured direct user association and user queue.'}}
    with checked(claim).open('x',encoding='utf-8') as stream: json.dump({'receipt':str(path),'manifest_sha256':args.manifest_sha256,'created_at_utc':record['created_at_utc']},stream); stream.write('\n')
    save(path,record); submit_chain(config,args.manifest_sha256,capacity,path,record)
    print(json.dumps({'receipt':str(path),'status':record['status'],'jobs':record['jobs']},indent=2)); return 0


if __name__=='__main__':
    raise SystemExit(main())
