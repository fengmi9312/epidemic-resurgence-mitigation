"""Pure scheduler fixtures; no submission, shell or scientific computation."""
import copy
import subprocess
from pathlib import Path
import importlib.util

import pytest

SOURCE=Path(__file__).resolve().parents[2]/'experiments/joint_vaccination_transition/slurm/targeted_submit.py'
spec=importlib.util.spec_from_file_location('joint_targeted_submit_test',SOURCE)
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)


def test_command_timeout_preserves_partial_diagnostics(monkeypatch):
    def timed_out(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], 45, output=b'accepted maybe', stderr=b'partial warning')
    monkeypatch.setattr(mod.subprocess, 'run', timed_out)
    monkeypatch.setattr(mod, 'COMMANDS', [])
    with pytest.raises(RuntimeError, match='outcome unknown'):
        mod.command('sbatch', '--parsable')
    assert mod.COMMANDS[-1]['stdout'] == 'accepted maybe'
    assert mod.COMMANDS[-1]['stderr'] == 'partial warning'
    assert mod.COMMANDS[-1]['outcome'] == 'unknown_timeout_no_retry'


@pytest.mark.parametrize('inside', [True, False])
def test_project_python_resolved_identity(monkeypatch, tmp_path, inside):
    class ReachedManifest(Exception):
        pass
    monkeypatch.setattr(mod, 'ROOT', tmp_path)
    monkeypatch.chdir(tmp_path)
    executable = tmp_path / '.conda-env/bin/python3.13' if inside else tmp_path.parent / 'foreign/python'
    monkeypatch.setattr(mod.sys, 'executable', str(executable))
    monkeypatch.setattr(mod.sys, 'argv', ['targeted_submit', '--manifest-sha256', 'a'*64])
    monkeypatch.setattr(mod, 'checked', lambda path: path)
    monkeypatch.setattr(mod, 'command', lambda *args: str(executable) if args[0] == 'realpath' else 't6s009077')
    def stop_at_manifest(*args):
        raise ReachedManifest
    monkeypatch.setattr(mod, 'verify_manifest', stop_at_manifest)
    with pytest.raises(ReachedManifest if inside else RuntimeError):
        mod.main()


@pytest.mark.parametrize('response', ['123;cluster\n999', '123;', '123;bad cluster', '123 extra'])
def test_malformed_sbatch_response_never_releases(monkeypatch, response):
    config, jobs, queue, details, capacity = fixtures()
    calls = []
    def command(*args):
        calls.append(args)
        if args[0] == 'sbatch': return response
        raise AssertionError('malformed response must stop the chain')
    monkeypatch.setattr(mod, 'command', command)
    monkeypatch.setattr(mod, 'checked', lambda path: path)
    monkeypatch.setattr(mod, 'save', lambda *args: None)
    record = {'jobs': []}
    with pytest.raises(RuntimeError, match='exact parsable ID'):
        mod.submit_chain(config, 'a'*64, capacity, Path('unused'), record)
    assert len(calls) == 1 and record['status'] == 'stopped_no_retry'
    assert record['jobs'] == []


def settings():
    return {'partition':'v6_384','array_tasks':13,'array_concurrency':13,'resources':{stage:{'cpus':96 if stage=='compute' else 4,'memory_gib':360 if stage=='compute' else 16,'hours':120 if stage=='compute' else 2} for stage in mod.STAGES}}


def fixtures():
    config={'scheduler':settings()}; jobs=[]; previous=None
    for index,stage in enumerate(mod.STAGES):
        r=config['scheduler']['resources'][stage]; ident=str(100+index); suffix='%A_%a' if stage=='compute' else '%j'
        jobs.append({'stage':stage,'id':ident,'depends_on':previous,'name':'joint-v4-targeted-'+stage,'cpus':r['cpus'],'memory_gib':r['memory_gib'],'time_hours':r['hours'],'stdout':str(mod.ROOT/mod.LOG/'slurm'/f'{stage}_{suffix}.out'),'stderr':str(mod.ROOT/mod.LOG/'slurm'/f'{stage}_{suffix}.err')}); previous=ident
    capacity={'partition':'v6_384','account':'bscc-t6','node_cpus':96,'node_memory_mib':384000,'max_active_chunks':13,'cpu_limit':1920,'current_user_running_cpus':576}
    queue=[]; details={}
    for job in jobs:
        dep='afterok:'+job['depends_on']+'(unfulfilled)' if job['depends_on'] else '(null)'; reason='JobHeldUser' if job['stage']=='preflight' else 'Dependency'
        for index in range(13) if job['stage']=='compute' else [None]:
            ident=job['id']+'_'+str(index) if index is not None else job['id']
            queue.append('|'.join([ident,'PENDING',reason,dep,str(job['cpus']),str(job['memory_gib'])+'G',str(mod.ROOT),str(job['time_hours'])+':00:00','v6_384']))
        out=job['stdout'].replace('%A',job['id']).replace('%a','4294967294').replace('%j',job['id']); err=job['stderr'].replace('%A',job['id']).replace('%a','4294967294').replace('%j',job['id'])
        details[job['id']]=f"JobId={job['id']} JobName={job['name']} JobState=PENDING WorkDir={mod.ROOT} Command={mod.ROOT/mod.SCRIPT} Account=bscc-t6 Partition=v6_384 NumNodes=1-1 NumTasks=1 StdOut={out} StdErr={err} Reason={reason}"
        if job['stage']=='compute': details[job['id']]+=' ArrayJobId='+job['id']+' ArrayTaskId=0-12%13 ArrayTaskThrottle=13'
    return config,jobs,'\n'.join(queue),details,capacity


def test_complete17_task_identity_accepts():
    config,jobs,queue,details,cap=fixtures(); mod.verify_acceptance(jobs,queue,details,cap)
    assert sum(len(j['accepted_allocations']) for j in jobs)==17


@pytest.mark.parametrize('kind',['missing','dependency','memory','workdir','throttle','foreignlog','cpuheadroom'])
def test_reject_incomplete_or_changed_acceptance(kind):
    _,jobs,queue,details,cap=fixtures()
    if kind=='missing': queue='\n'.join(queue.splitlines()[1:])
    if kind=='dependency': queue=queue.replace('afterok:100','afterok:999')
    if kind=='memory': queue=queue.replace('|360G|','|359G|')
    if kind=='workdir': queue=queue.replace(str(mod.ROOT),'/tmp')
    if kind=='throttle': details['101']=details['101'].replace('0-12%13','0-12%12')
    if kind=='foreignlog': details['101']=details['101'].replace('compute_101_4294967294.out','other.out')
    if kind=='cpuheadroom': cap['current_user_running_cpus']=800
    with pytest.raises(RuntimeError): mod.verify_acceptance(jobs,queue,details,cap)


@pytest.mark.parametrize('failure',['sbatch_unknown','missing_acceptance','release_unknown',None])
def test_held_chain_never_releases_after_partial_or_bad_acceptance(monkeypatch,failure):
    config,jobs,queue,details,cap=fixtures(); calls=[]; saved=[]; count=0
    def command(*args):
        nonlocal count
        calls.append(args)
        if args[0]=='sbatch':
            count+=1
            if failure=='sbatch_unknown' and count==3: raise RuntimeError('unknown timeout')
            return str(99+count)
        if args[0]=='squeue': return '\n'.join(queue.splitlines()[1:]) if failure=='missing_acceptance' else queue
        if args[:3]==('scontrol','show','job'): return details[args[3]]
        if args[:2]==('scontrol','release'):
            if failure=='release_unknown': raise RuntimeError('release unknown')
            return ''
        raise AssertionError(args)
    monkeypatch.setattr(mod,'command',command); monkeypatch.setattr(mod,'checked',lambda p:p)
    monkeypatch.setattr(mod,'verify_manifest',lambda sha:({},{})); monkeypatch.setattr(mod,'save',lambda p,r:saved.append(copy.deepcopy(r)))
    record={'jobs':[]}; path=Path('unused.json')
    if failure:
        with pytest.raises(RuntimeError): mod.submit_chain(config,'a'*64,cap,path,record)
        assert record['status']=='stopped_no_retry'
    else:
        mod.submit_chain(config,'a'*64,cap,path,record); assert record['status']=='released'
    releases=[c for c in calls if c[:2]==('scontrol','release')]
    assert len(releases)==(1 if failure in (None,'release_unknown') else 0)
    assert '--hold' in calls[0] and all(c[0]!='scancel' for c in calls)
    assert sum(c[0]=='sbatch' for c in calls)==(3 if failure=='sbatch_unknown' else 5)


@pytest.mark.parametrize('change',['tasks','infinite_hours','memory','cpus'])
def test_invalid_requests(change):
    s=settings()
    if change=='tasks': s['array_tasks']=36
    else: s['resources']['compute'][{'infinite_hours':'hours','memory':'memory_gib','cpus':'cpus'}[change]]=0
    with pytest.raises(ValueError): mod.validate_scheduler(s)


def test_capacity_counts17_and_requested96_not36_chunks(monkeypatch):
    def command(*args):
        if args[0]=='squeue':
            assert '-u' in args and args[args.index('-u')+1]=='t6s009077' and '-A' not in args
        return {'sinfo':'v6_384*|up|96|384000','scontrol':'PartitionName=v6_384 State=UP MaxMemPerCPU=4096 MaxTime=UNLIMITED','sacctmgr':'bscc-t6|bscc-t6|t6s009077||cpu=1920|50|','squeue':'\n'.join('32' for i in range(18)) if '-t' in args else '\n'.join(str(i) for i in range(21))}[args[0]]
    monkeypatch.setattr(mod,'command',command)
    c=mod.scheduler_capacity(settings()); assert c['current_submitted']==21 and c['current_user_running_cpus']==576


def test_group_mapping_and_first_failure_shell_contract():
    groups=[list(range(i,36,13)) for i in range(13)]
    assert sorted(c for group in groups for c in group)==list(range(36)) and max(map(len,groups))==3
    script=(SOURCE.parent/'targeted.sbatch').read_text()
    assert 'set -euo pipefail' in script and 'chunk+=13' in script and 'scancel' not in script
