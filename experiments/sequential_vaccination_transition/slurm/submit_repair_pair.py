"""Submit one held paired C repair chain while retaining all predecessor jobs."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys

from experiments.joint_vaccination_transition.slurm import targeted_submit as ops
from experiments.sequential_vaccination_transition import repair_pair_transport as transport

ROOT = ops.ROOT
VERSION = 'v2_restart_repair0_12_r1'
CONFIG = 'config/experiments/sequential_vaccination_transition_' + VERSION + '.json'
MANIFEST = 'config/experiments/sequential_vaccination_transition_' + VERSION + '.manifest.json'
LOG = 'logs/sequential_vaccination_transition/' + VERSION
OUTPUT = 'outputs/sequential_vaccination_transition/' + VERSION
SCRIPT = 'experiments/sequential_vaccination_transition/slurm/run_repair_pair.sbatch'
STAGES = ('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
BASE_PREFLIGHT = '38504770'
BASE_ARRAY = '38504771'
KNOWN_TASKS = {str(v) for v in (38504770, 38504771, 38504772, 38504773, 38504774, 38517402, 38517403, 38517404, 38517405, 38517406)} | {f'38504771_{i}' for i in range(36)} | {f'38517403_{i}' for i in range(13)} | {str(i) for i in range(38540141,38540146)}


def validate_scheduler(settings):
    if set(settings) != {'partition', 'resources'} or set(settings['resources']) != set(STAGES) or settings['partition'] != 'v6_384':
        raise ValueError('repair requires the five resource-stage requests and six allocations on v6_384')
    for resource in settings['resources'].values():
        if set(resource) != {'cpus', 'memory_gib', 'hours'} or any(type(v) is not int for v in resource.values()):
            raise ValueError('finite integer CPU/memory/wall requests required')
        if not 1 <= resource['cpus'] <= 32 or not 1 <= resource['memory_gib'] <= 120 or not 1 <= resource['hours'] <= 120:
            raise ValueError('repair resources exceed the authorized finite envelope')


def scheduler_capacity(settings):
    validate_scheduler(settings)
    partition = settings['partition']
    shapes = ops.command('sinfo', '-N', '-h', '-p', partition, '-o', '%P|%a|%c|%m')
    nodes = [line.split('|') for line in shapes.splitlines()]
    nodes = [r for r in nodes if len(r) == 4 and r[0].rstrip('*') == partition and r[1] == 'up' and r[2].isdigit() and r[3].isdigit()]
    if not nodes:
        raise RuntimeError('requested partition has no UP node shape')
    node_cpus, node_memory = min(int(r[2]) for r in nodes), min(int(r[3]) for r in nodes)
    details = ops.command('scontrol', 'show', 'partition', partition, '-o')
    limits = ops.fields(details)
    if limits.get('PartitionName') != partition or limits.get('State') != 'UP':
        raise RuntimeError('partition identity/state mismatch')
    for request in settings['resources'].values():
        if request['cpus'] > node_cpus or request['memory_gib'] * 1024 > node_memory:
            raise RuntimeError('stage exceeds node shape')
        memory_limit = limits.get('MaxMemPerCPU')
        if memory_limit not in (None, 'UNLIMITED') and request['memory_gib'] * 1024 > int(memory_limit) * request['cpus']:
            raise RuntimeError('stage exceeds MaxMemPerCPU')
        wall_limit = limits.get('MaxTime')
        if wall_limit is None or (wall_limit != 'UNLIMITED' and request['hours'] * 3600 > ops.seconds(wall_limit)):
            raise RuntimeError('stage exceeds partition wall limit')
    assoc = ops.command('sacctmgr', '-nP', 'show', 'assoc', 'where', 'user=t6s009077', 'format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs')
    rows = [line.rstrip('|').split('|') for line in assoc.splitlines()]
    rows = [r for r in rows if len(r) == 6 and r[0] == 'bscc-t6' and r[2] == 't6s009077' and r[3] in ('', partition)]
    rows = [r for r in rows if r[3] == partition] or rows
    if len(rows) != 1:
        raise RuntimeError('expected one applicable direct user association')
    row = rows[0]
    tres = dict(part.split('=', 1) for part in row[4].split(',') if '=' in part)
    if not tres.get('cpu', '').isdigit() or not row[5].isdigit() or not re.fullmatch(r'[A-Za-z0-9_.-]+', row[1]):
        raise RuntimeError('finite direct CPU/submit limits missing')
    queue = ops.command('squeue', '-h', '-r', '-u', 't6s009077', '-o', '%i')
    identifiers = queue.splitlines()
    if len(set(identifiers)) != len(identifiers) or not set(identifiers) <= KNOWN_TASKS:
        raise RuntimeError('unknown/duplicate active job outside the three frozen predecessor chains')
    running = ops.command('squeue', '-h', '-r', '-u', 't6s009077', '-t', 'RUNNING,COMPLETING', '-o', '%C')
    if any(not v.isdigit() for v in running.splitlines()):
        raise RuntimeError('invalid user CPU snapshot')
    current_cpus = sum(int(v) for v in running.splitlines())
    cap, submit = int(tres['cpu']), int(row[5])
    maximum = max(2*settings['resources']['compute']['cpus'], *(r['cpus'] for r in settings['resources'].values()))
    if len(identifiers) + 6 > submit or current_cpus + maximum > cap:
        raise RuntimeError('insufficient observed free CPU/submission headroom')
    return {'partition': partition, 'account': row[1], 'cpu_limit': cap, 'max_submit': submit, 'current_submitted': len(identifiers), 'current_user_running_cpus': current_cpus, 'node_cpus': node_cpus, 'node_memory_mib': node_memory, 'partition_snapshot': shapes, 'partition_details': details, 'observed_user_assoc': assoc, 'user_queue_snapshot': queue, 'user_running_cpu_snapshot': running, 'limit_scope': 'observed direct user association; inherited limits unknown; actual scheduler acceptance required'}


def original_status(snapshot):
    """All source jobs are terminal:33 original successes plus the accepted24 repair."""
    expected = {BASE_PREFLIGHT,*[f'{BASE_ARRAY}_{i}' for i in range(36)],'38540141','38540142'}
    rows = {}
    for line in snapshot.splitlines():
        row = line.rstrip('|').split('|')
        if len(row)!=3 or row[0] in rows or row[0] not in expected|{BASE_ARRAY}:
            raise RuntimeError('malformed or unexpected predecessor accounting')
        rows[row[0]]={'state':row[1],'exit_code':row[2]}
    if set(rows)-{BASE_ARRAY} != expected:
        raise RuntimeError('predecessor accounting coverage differs')
    for i in (0,12,24):
        if rows[f'{BASE_ARRAY}_{i}'] != {'state':'FAILED','exit_code':'1:0'}:
            raise RuntimeError('failed predecessor differs')
    successful = transport.successful_source_ids()
    if any(rows[j] != {'state':'COMPLETED','exit_code':'0:0'} for j in successful):
        raise RuntimeError('reused source is not individually successful')
    return {'rows':rows,'pending_dependencies':[],'completed_sources':sorted(successful)}

def inspect_original():
    raw = ops.command('sacct', '-nP', '-X', '-S', '2026-11-02T00:00:00', '-j', BASE_PREFLIGHT + ',' + BASE_ARRAY + ',38540141,38540142', '--format=JobID%40,State%30,ExitCode')
    return {'snapshot': raw, **original_status(raw)}


def dependency_ids(value):
    if value in ('', '(null)', 'N/A'):
        return set()
    result = []
    for group in value.split(','):
        parts = re.sub(r'\((?:unfulfilled|fulfilled)\)', '', group).split(':')
        if parts[0] != 'afterok' or len(parts) < 2 or any(not re.fullmatch(r'\d+(?:_\d+)?', v) for v in parts[1:]):
            raise RuntimeError('unexpected scheduler dependency expression')
        result.extend(parts[1:])
    if len(result) != len(set(result)):
        raise RuntimeError('duplicate scheduler dependency')
    return set(result)


def verify_dependencies(value, job, completed_sources):
    actual = dependency_ids(value)
    expected = set(job['dependency_ids'])
    if not actual <= expected or not expected - set(completed_sources) <= actual:
        raise RuntimeError('accepted dependency mismatch')


def verify_acceptance(jobs, queue, details, capacity, completed_sources):
    if [j['stage'] for j in jobs] != list(transport.JOB_STAGES) or len({j['id'] for j in jobs}) != 6 or [j.get('chunk') for j in jobs[1:3]] != [0,12]:
        raise RuntimeError('six distinct jobs with parallel chunks0/12 required')
    accepted = {}
    for line in queue.splitlines():
        row = line.split('|')
        if len(row) != 9 or row[0] in accepted:
            raise RuntimeError('malformed/duplicate acceptance row')
        accepted[row[0]] = row
    if set(accepted) != {j['id'] for j in jobs}:
        raise RuntimeError('exact6-task acceptance coverage required')
    accepted_cpus = {}
    for job in jobs:
        r = accepted[job['id']]
        if r[1] != 'PENDING' or r[6] != str(ROOT) or not r[4].isdigit() or not job['cpus'] <= int(r[4]) <= capacity['node_cpus']:
            raise RuntimeError('accepted state/path/CPU mismatch')
        if not job['memory_gib'] * 1024 <= ops.memory_mib(r[5]) <= capacity['node_memory_mib'] or ops.seconds(r[7]) != job['time_hours'] * 3600 or r[8] != capacity['partition']:
            raise RuntimeError('accepted memory/time/partition mismatch')
        verify_dependencies(r[3], job, completed_sources)
        records = [ops.fields(line) for line in details[job['id']].splitlines() if line.strip()]
        if len(records) != 1:
            raise RuntimeError('expected one serial job detail')
        detail = records[0]
        exact = {'JobId': job['id'], 'WorkDir': str(ROOT), 'Command': str(ROOT / SCRIPT), 'Account': capacity['account'], 'JobName': job['name'], 'Partition': capacity['partition'], 'JobState': 'PENDING', 'NumTasks': '1', 'Requeue': '0'}
        if any(detail.get(key) != value for key, value in exact.items()) or 'ArrayJobId' in detail or detail.get('NumNodes') not in ('1', '1-1'):
            raise RuntimeError('scheduler execution identity/shape mismatch')
        if not detail.get('UserId', '').startswith('t6s009077('):
            raise RuntimeError('scheduler owner mismatch')
        verify_dependencies(detail.get('Dependency', ''), job, completed_sources)
        cpus_per_task = re.search(r'(?:^|\s)CPUs/Task=(\d+)(?:\s|$)', details[job['id']])
        if detail.get('NumCPUs') != r[4] or cpus_per_task is None or cpus_per_task[1] != str(job['cpus']) or ops.seconds(detail.get('TimeLimit', '')) != job['time_hours'] * 3600:
            raise RuntimeError('scheduler resource detail disagrees')
        for key, value in (('StdOut', job['stdout']), ('StdErr', job['stderr'])):
            if detail.get(key) not in (value, value.replace('%j', job['id'])):
                raise RuntimeError('scheduler log path mismatch')
        if job['stage'] == 'preflight' and (r[2] not in ('JobHeldUser', '(JobHeldUser)') or detail.get('Reason') != 'JobHeldUser'):
            raise RuntimeError('preflight hold missing')
        accepted_cpus[job['id']] = int(r[4])
        job['accepted_allocations'] = [{'id': job['id'], 'cpus': int(r[4]), 'memory_mib': ops.memory_mib(r[5]), 'time_hours': job['time_hours'], 'dependency': r[3]}]
    peak = max(sum(accepted_cpus[j['id']] for j in jobs if j['stage']=='compute'), *(accepted_cpus[j['id']] for j in jobs if j['stage']!='compute'))
    if peak + capacity['current_user_running_cpus'] > capacity['cpu_limit']:
        raise RuntimeError('actual accepted CPU exceeds observed headroom')


def submission_policy_hashes(digest):
    manifest_bytes = ops.checked(ROOT / MANIFEST).read_bytes()
    if hashlib.sha256(manifest_bytes).hexdigest() != digest:
        raise RuntimeError('manifest changed before sbatch')
    supplement = 'docs/SequentialRepairPair.md'
    records = [r for r in json.loads(manifest_bytes)['dependency_records'] if r['path'] == supplement]
    if len(records) != 1:
        raise RuntimeError('repair policy supplement must be pinned exactly once')
    record = records[0]
    hashes = {}
    for path in ('docs/ServerSubmissionPolicy.md', supplement):
        data = ops.checked(ROOT / path).read_bytes()
        if not data.strip():
            raise RuntimeError('submission policy is empty')
        sha = hashlib.sha256(data).hexdigest()
        if path == supplement and (len(data) != record['bytes'] or sha != record['sha256']):
            raise RuntimeError('repair policy supplement identity changed')
        hashes[path] = sha
    return hashes


def submit_chain(config, digest, capacity, original, receipt_path, record):
    from experiments.sequential_vaccination_transition.repair_pair_run import verify_manifest
    try:
        for index,stage in enumerate(transport.JOB_STAGES):
            chunk = (0 if index==1 else 12) if stage=='compute' else None
            resource = config['scheduler']['resources'][stage]
            stdout = ops.checked(ROOT/LOG/'slurm'/f'{stage}_%j.out')
            stderr = ops.checked(ROOT/LOG/'slurm'/f'{stage}_%j.err')
            name = 'seq-repair-pair-r1-'+stage+(f'-{chunk}' if chunk is not None else '')
            ids = [j['id'] for j in record['jobs']]
            dependencies = transport.expected_dependencies(ids,index)
            exports = f"ALL,SEQUENTIAL_REPAIR_STAGE={stage},SEQUENTIAL_REPAIR_WORKERS={resource['cpus']},SEQUENTIAL_REPAIR_MANIFEST_SHA256={digest}"
            if chunk is not None: exports += f',SEQUENTIAL_REPAIR_CHUNK={chunk}'
            args = ['sbatch','--parsable','--no-requeue',f'--job-name={name}',f"--partition={capacity['partition']}",f"--account={capacity['account']}",'--nodes=1','--ntasks=1',f"--cpus-per-task={resource['cpus']}",f"--mem={resource['memory_gib']}G",f"--time={resource['hours']}:00:00",f'--chdir={ROOT}',f'--output={stdout}',f'--error={stderr}','--export='+exports]
            if dependencies: args += ['--dependency=afterok:'+':'.join(dependencies),'--kill-on-invalid-dep=yes']
            else: args.append('--hold')
            policies = submission_policy_hashes(digest)
            response = ops.command(*args,str(ROOT/SCRIPT))
            matched = re.fullmatch(r'([0-9]+)(?:;[A-Za-z0-9_.-]+)?',response)
            if not matched: raise RuntimeError('unparsable sbatch response; no retry')
            identifier = matched.group(1)
            if identifier in KNOWN_TASKS or identifier in ids: raise RuntimeError('unexpected reused scheduler job ID')
            record['jobs'].append({'stage':stage,'chunk':chunk,'id':identifier,'name':name,'dependency_ids':dependencies,'cpus':resource['cpus'],'memory_gib':resource['memory_gib'],'time_hours':resource['hours'],'stdout':str(stdout),'stderr':str(stderr),'submission_policy_sha256':policies})
            record['commands']=ops.COMMANDS.copy()
            ops.save(receipt_path,record)
        ids = ','.join(j['id'] for j in record['jobs'])
        queue = ops.command('squeue','-h','-r','-j',ids,'-o','%i|%T|%R|%E|%C|%m|%Z|%l|%P')
        details = {j['id']:ops.command('scontrol','show','job',j['id'],'-o') for j in record['jobs']}
        latest_original = inspect_original()
        record.update(acceptance_snapshot=queue,acceptance_details=details,original_acceptance_snapshot=latest_original)
        verify_acceptance(record['jobs'],queue,details,capacity,latest_original['completed_sources'])
        verify_manifest(config,digest,manifest_path=ROOT/MANIFEST)
        record.update(status='accepted_held',commands=ops.COMMANDS.copy())
        ops.save(receipt_path,record)
        ops.command('scontrol','release',record['jobs'][0]['id'])
        record.update(status='released',released_at_utc=ops.now(),commands=ops.COMMANDS.copy())
        ops.save(receipt_path,record)
    except Exception as error:
        record.update(status='stopped_no_retry',error=str(error),commands=ops.COMMANDS.copy())
        ops.save(receipt_path,record)
        raise

def main():
    from experiments.sequential_vaccination_transition.repair_pair_run import load_config, verify_manifest
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default=CONFIG)
    parser.add_argument('--manifest', default=MANIFEST)
    parser.add_argument('--manifest-sha256', required=True)
    args = parser.parse_args()
    if args.config != CONFIG or args.manifest != MANIFEST or not re.fullmatch(r'[0-9a-f]{64}', args.manifest_sha256):
        parser.error('exact repair_pair config/manifest and SHA256 required')
    expected_python = Path(ops.command('realpath', '-m', str(ROOT / '.conda-env/bin/python')))
    if ops.checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or ops.command('id', '-un') != 't6s009077' or ROOT not in expected_python.parents or Path(sys.executable).resolve() != expected_python:
        raise RuntimeError('wrong project root/user/Python')
    config = load_config(ROOT / CONFIG)
    verify_manifest(config, args.manifest_sha256, manifest_path=ROOT / MANIFEST)
    if config.get('version') != VERSION or config.get('output_root') != OUTPUT or config.get('log_root') != LOG:
        raise ValueError('wrong repair output/log owner')
    claim = ops.checked(ROOT / LOG / 'submission_claim.json')
    if claim.exists():
        raise FileExistsError('repair already claimed; inspect existing receipt, do not retry')
    original = inspect_original()
    capacity = scheduler_capacity(config['scheduler'])
    ops.command('bash', '-n', str(ops.checked(ROOT / SCRIPT)))
    ops.mkdir(ROOT / LOG / 'slurm')
    ops.mkdir(ROOT / LOG / 'submissions')
    ops.checked(ROOT / OUTPUT)
    path = ops.checked(ROOT / LOG / 'submissions' / ('submission_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + str(os.getpid()) + '.json'))
    resources = config['scheduler']['resources']
    record = {'study': 'sequential_vaccination_transition', 'version': VERSION, 'status': 'submitting', 'created_at_utc': ops.now(), 'config': CONFIG, 'manifest': MANIFEST, 'manifest_sha256': args.manifest_sha256, 'output_root': OUTPUT, 'log_root': LOG, 'scheduler_capacity': capacity, 'original_snapshot': original, 'scheduler_task_count': 6, 'science_chunk_count': 2, 'mixed_chunk_count': 36, 'repaired_chunks': [0,12], 'dependency_graph': 'held preflight -> parallel compute0/compute12 -> validate-cells -> aggregate -> validate-aggregate', 'jobs': [], 'commands': ops.COMMANDS.copy(), 'automatic_retry': False, 'automatic_cancel': False, 'estimate': {'compute_expected_hours': None, 'requested_total_cpu_hours_limit': sum(r['cpus'] * r['hours'] for r in resources.values()) + resources['compute']['cpus'] * resources['compute']['hours'], 'allocated_node_hours_limit': sum(r['hours'] for r in resources.values()) + resources['compute']['hours'], 'critical_path_requested_hours_limit_excluding_queue_and_originals': sum(r['hours'] for r in resources.values()), 'note': 'Finite scheduler limits, not measured cost or expected runtime. Original33, completed repair24 and new0/12 require scientific and accounting acceptance.'}}
    with ops.checked(claim).open('x', encoding='utf-8') as stream:
        json.dump({'receipt': str(path), 'manifest_sha256': args.manifest_sha256, 'created_at_utc': record['created_at_utc']}, stream)
        stream.write('\n')
    ops.save(path, record)
    submit_chain(config, args.manifest_sha256, capacity, original, path, record)
    print(json.dumps({'receipt': str(path), 'status': record['status'], 'jobs': record['jobs']}, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
