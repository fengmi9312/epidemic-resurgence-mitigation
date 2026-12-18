"""Bounded mocks for paired dependencies, three-source gates, and exact delivery."""
from copy import deepcopy
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition import repair_pair_transport as t
from experiments.sequential_vaccination_transition import repair_pair_sync as sync
from experiments.sequential_vaccination_transition import repair_pair_run as run
from experiments.sequential_vaccination_transition.slurm import submit_repair_pair as submit


def submission():
    ids=[str(9000+i) for i in range(6)]
    jobs=[{'stage':stage,'id':ids[i],'chunk':(0 if i==1 else 12) if i in (1,2) else None,'dependency_ids':t.expected_dependencies(ids,i)} for i,stage in enumerate(t.JOB_STAGES)]
    return {'status':'released','version':t.VERSION,'manifest_sha256':'a'*64,'jobs':jobs}


def accounting(sub, omit=(), failed=()):
    required=t.required_job_ids(sync.validate_submission(sub))
    all_ids=required|{f'38504771_{i}' for i in (0,12,24)}|{str(i) for i in range(38504772,38504775)}|{str(i) for i in range(38540143,38540146)}
    lines=[]
    for job in sorted(all_ids-set(omit)):
        historical=job in {f'38504771_{i}' for i in (0,12,24)}
        state='FAILED' if historical or job in failed else 'COMPLETED' if job in required else 'CANCELLED'
        values={'JobID':job,'JobIDRaw':job.replace('_','0'),'State':state,'ExitCode':'1:0' if state=='FAILED' else '0:0','ElapsedRaw':'3600','AllocCPUS':'32','NNodes':'1','TotalCPU':'00:30:00','CPUTimeRAW':'115200','Submit':'2026-11-04T00:00:00','Start':'2026-11-04T00:01:00','End':'2026-11-04T01:01:00','ReqMem':'120G','MaxRSS':''}
        lines.append('|'.join(values[k] for k in t.FIELDS.split(','))+'|')
    return '\n'.join(lines)


def source_snapshot():
    ids={'38504770','38540141','38540142',*(f'38504771_{i}' for i in range(36))}
    return '\n'.join(j+('|FAILED|1:0' if j in {'38504771_0','38504771_12','38504771_24'} else '|COMPLETED|0:0') for j in sorted(ids))


def ledger(sub):
    entries=[];chunks={}
    for i in range(36):
        version,digest=t.chunk_source(i,sub['manifest_sha256'])
        prefix=f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{i:02d}/'
        old=t.OUTPUT+f'/chunks/chunk_{i:02d}/'
        path=prefix+'chunk.json'
        entries.append({'chunk_index':i,'source_version':version,'source_manifest_sha256':digest,'record':{'path':path}})
        chunks[path]={'binding':{'chunk_index':i,'manifest_sha256':digest},'B_freeze':{'path':old+'frozen_B.json.gz'},'B_validation':{'path':old+'B/validation.json'},'C_validation':{'path':prefix+'C/validation.json'},'final_rows':[{'path':prefix+f'rows/row_{r:03d}.json.gz'} for r in range(101)]}
    return {'chunks':entries,'base_manifest_sha256':t.BASE_MANIFEST_SHA},chunks


def test_config_and_projection_preserve_science_limits():
    config=run.load_config()
    assert config['search']=={**run.base.load_config()['search'],'local_maxiter':800}
    assert config['chunk_indices']==[0,12] and config['repair_rounds']==2
    assert run.project_chunk(config,0)['base_failure_record']==config['base_failure_records']['0']
    assert run.project_chunk(config,12)['chunk_index']==12
    with pytest.raises(ValueError):run.project_chunk(config,24)


def test_three_owner_mapping_is_complete_disjoint():
    assert sorted(sum(t.MAPPING.values(),[]))==list(range(36))
    assert len(t.successful_source_ids())==36
    assert t.chunk_source(0,'a'*64)==(t.VERSION,'a'*64)
    assert t.chunk_source(12,'a'*64)==(t.VERSION,'a'*64)
    assert t.chunk_source(24,'a'*64)==(t.PRIOR_VERSION,t.PRIOR_MANIFEST_SHA)
    assert t.chunk_source(3,'a'*64)==('v2_restart',t.BASE_MANIFEST_SHA)


@pytest.mark.parametrize('fault',['missing','duplicate','wrong_chunk','serial_compute','only_one_compute_dependency','wrong_version','unreleased'])
def test_submission_rejects_incomplete_or_wrong_graph(fault):
    s=submission()
    if fault=='missing':s['jobs'].pop()
    elif fault=='duplicate':s['jobs'][2]['id']=s['jobs'][1]['id']
    elif fault=='wrong_chunk':s['jobs'][2]['chunk']=0
    elif fault=='serial_compute':s['jobs'][2]['dependency_ids']=['9001']
    elif fault=='only_one_compute_dependency':s['jobs'][3]['dependency_ids']=['9001']
    elif fault=='wrong_version':s['version']=t.PRIOR_VERSION
    else:s['status']='accepted_held'
    with pytest.raises(ValueError):sync.validate_submission(s)


def test_42_required_successes_exclude_all_failed_predecessors_and_cancelled_posts():
    s=submission();result=sync.accounting_status(s,accounting(s))
    assert result['status']=='completed' and result['required_task_count']==42
    assert len(result['historical_failed_originals'])==3 and not result['failed']
    assert sync.accounting_status(s,accounting(s,omit=('38540142',)))['status']=='accounting_incomplete'
    assert sync.accounting_status(s,accounting(s,failed=('9002',)))['status']=='terminal_failure'
    assert sync.accounting_status(s,accounting(s,omit=('38504771_12',)))['status']=='accounting_incomplete'


def test_exact_3889_ledger_retains_three_failures_and_all_B_from_original():
    s=submission();cells,chunks=ledger(s)
    names=sync.selected_files(s,cells,read=chunks.__getitem__)
    assert len(names)==len(set(names))==3889
    assert len(sync.log_files(s))==93
    assert sum('/rows/row_' in p for p in names)==3636
    assert all(t.OUTPUT+f'/chunks/chunk_{i:02d}/failed.json' in names for i in (0,12,24))
    assert all(t.OUTPUT+f'/chunks/chunk_{i:02d}/B/validation.json' in names for i in range(36))


@pytest.mark.parametrize('fault',['wrong24_owner','wrong0_owner','missing','wrong_B','foreign_row'])
def test_ledger_rejects_source_substitution(fault):
    s=submission();cells,chunks=ledger(s)
    if fault=='wrong24_owner':cells['chunks'][24]['source_version']=t.VERSION
    elif fault=='wrong0_owner':cells['chunks'][0]['source_version']='v2_restart'
    elif fault=='missing':cells['chunks'].pop()
    elif fault=='wrong_B':next(iter(chunks.values()))['B_validation']['path']='outputs/foreign/B.json'
    else:next(iter(chunks.values()))['final_rows'][0]['path']='outputs/foreign/row.json'
    with pytest.raises(ValueError):sync.selected_files(s,cells,read=chunks.__getitem__)


def test_original_status_requires_three_failures_and_prior24_success():
    result=submit.original_status(source_snapshot())
    assert len(result['completed_sources'])==36 and result['pending_dependencies']==[]
    for job in ('38504771_0','38504771_12','38504771_24'):
        with pytest.raises(RuntimeError):submit.original_status(source_snapshot().replace(job+'|FAILED|1:0',job+'|COMPLETED|0:0'))
    with pytest.raises(RuntimeError):submit.original_status(source_snapshot().replace('38540142|COMPLETED|0:0','38540142|FAILED|1:0'))


def test_source_gate_queries_only_39_prerequisites(monkeypatch):
    config={**run.load_config(),'manifest_sha256':'a'*64}
    sub=submission();path=run.ROOT/config['log_root']/'submissions/test.json'
    monkeypatch.setattr(run.base,'read_json',lambda p: sub if str(p)==str(path) else {'receipt':str(path)})
    monkeypatch.setattr(run,'record',lambda p:{'path':str(p)})
    expected=t.successful_source_ids()|{'9000','9001','9002'}
    calls=[]
    def query(args,**kwargs):
        calls.append(args)
        return SimpleNamespace(stdout='\n'.join(j+'|COMPLETED|0:0' for j in sorted(expected)),stderr='')
    monkeypatch.setattr(run.subprocess,'run',query)
    assert len(run.validate_source_jobs(config)['allocations'])==39
    assert set(calls[0][calls[0].index('-j')+1].split(','))==expected


def acceptance():
    jobs=submission()['jobs'];queue=[];details={}
    config=run.load_config()
    capacity={'partition':'v6_384','account':'bscc-t6','node_cpus':96,'node_memory_mib':384000,'current_user_running_cpus':0,'cpu_limit':1920}
    for job in jobs:
        stage=job['stage'];r=config['scheduler']['resources'][stage];j=job['id']
        job.update(name='seq-repair-pair-r1-'+stage+(f"-{job['chunk']}" if job['chunk'] is not None else ''),cpus=r['cpus'],memory_gib=r['memory_gib'],time_hours=r['hours'],stdout=str(submit.ROOT/submit.LOG/'slurm'/f'{stage}_%j.out'),stderr=str(submit.ROOT/submit.LOG/'slurm'/f'{stage}_%j.err'))
        dep='afterok:'+':'.join(job['dependency_ids']) if job['dependency_ids'] else '(null)'
        reason='JobHeldUser' if stage=='preflight' else 'Dependency'
        queue.append(f"{j}|PENDING|{reason}|{dep}|{r['cpus']}|{r['memory_gib']}G|{submit.ROOT}|{r['hours']}:00:00|v6_384")
        details[j]=f"JobId={j} UserId=t6s009077(21735) JobName={job['name']} Account=bscc-t6 Partition=v6_384 JobState=PENDING Reason={reason} Dependency={dep} Requeue=0 NumNodes=1 NumTasks=1 NumCPUs={r['cpus']} CPUs/Task={r['cpus']} TimeLimit={r['hours']}:00:00 WorkDir={submit.ROOT} Command={submit.ROOT/submit.SCRIPT} StdOut={job['stdout'].replace('%j',j)} StdErr={job['stderr'].replace('%j',j)}"
    return jobs,'\n'.join(queue),details,capacity


def test_acceptance_counts_both_parallel_cpu_allocations():
    jobs,queue,details,capacity=acceptance()
    submit.verify_acceptance(jobs,queue,details,capacity,[])
    capacity['cpu_limit']=63
    with pytest.raises(RuntimeError,match='CPU'):submit.verify_acceptance(jobs,queue,details,capacity,[])


@pytest.mark.parametrize('fault',['missing_second_dependency','wrong_chunk','requeue','log','hold'])
def test_acceptance_rejects_bad_scheduler_binding(fault):
    jobs,queue,details,capacity=acceptance()
    if fault=='missing_second_dependency':queue=queue.replace('afterok:9001:9002','afterok:9001')
    elif fault=='wrong_chunk':jobs[2]['chunk']=0
    elif fault=='requeue':details['9002']=details['9002'].replace('Requeue=0','Requeue=1')
    elif fault=='log':details['9002']=details['9002'].replace('compute_9002.out','wrong.out')
    else:queue=queue.replace('JobHeldUser','Priority')
    with pytest.raises(RuntimeError):submit.verify_acceptance(jobs,queue,details,capacity,[])


def test_submit_all_six_before_release_and_parallel_dependencies(monkeypatch,tmp_path):
    jobs,queue,details,capacity=acceptance();calls=[];saved=[];ids=iter(j['id'] for j in jobs)
    monkeypatch.setattr(submit.ops,'checked',lambda p:p)
    monkeypatch.setattr(submit.ops,'save',lambda p,r:saved.append(deepcopy(r)))
    monkeypatch.setattr(submit,'submission_policy_hashes',lambda d:{'policy':'b'*64})
    monkeypatch.setattr(submit,'inspect_original',lambda:submit.original_status(source_snapshot()))
    monkeypatch.setattr(run,'verify_manifest',lambda *a,**kw:None)
    def command(*args):
        calls.append(args)
        if args[0]=='sbatch':return next(ids)
        if args[0]=='squeue':return queue
        if args[:3]==('scontrol','show','job'):return details[args[3]]
        if args[:2]==('scontrol','release'):
            assert saved[-1]['status']=='accepted_held' and len(saved[-1]['jobs'])==6
            return ''
        raise AssertionError(args)
    monkeypatch.setattr(submit.ops,'command',command)
    record={'jobs':[]}
    submit.submit_chain(run.load_config(),'a'*64,capacity,{},tmp_path/'receipt.json',record)
    sent=[c for c in calls if c[0]=='sbatch']
    assert len(sent)==6 and '--hold' in sent[0]
    assert '--dependency=afterok:9000' in sent[1] and '--dependency=afterok:9000' in sent[2]
    assert '--dependency=afterok:9001:9002' in sent[3]
    assert any('SEQUENTIAL_REPAIR_CHUNK=0' in x for x in sent[1]) and any('SEQUENTIAL_REPAIR_CHUNK=12' in x for x in sent[2])
    assert record['status']=='released' and sum(c[:2]==('scontrol','release') for c in calls)==1


def test_partial_submit_failure_never_releases_or_retries(monkeypatch,tmp_path):
    monkeypatch.setattr(submit.ops,'checked',lambda p:p)
    monkeypatch.setattr(submit.ops,'save',lambda *a:None)
    monkeypatch.setattr(submit,'submission_policy_hashes',lambda d:{})
    calls=[]
    def command(*args):
        calls.append(args)
        if len(calls)==1:return '9000'
        raise RuntimeError('ambiguous submission')
    monkeypatch.setattr(submit.ops,'command',command)
    record={'jobs':[]}
    with pytest.raises(RuntimeError,match='ambiguous'):submit.submit_chain(run.load_config(),'a'*64,{'partition':'v6_384','account':'bscc-t6'},{},tmp_path/'r.json',record)
    assert len(calls)==2 and all(c[0]=='sbatch' for c in calls) and record['status']=='stopped_no_retry'


@pytest.mark.parametrize('wrong_owner',[False,True])
def test_plot_requires_three_owner_mapping(monkeypatch,wrong_owner):
    from analysis_pipeline.script_tmp import plot_sequential_vaccination_transition_repair_pair as plot
    s=submission();cells,chunks=ledger(s)
    for chunk in chunks.values():
        chunk['B_freeze']['sha256']='b'*64
    common={'status':'valid_with_warnings','error_count':0,'errors':[],'manifest_sha256':'a'*64,'row_count':3636,'cell_count':367236}
    summary={'path':'summary','sha256':'b'*64}
    validation={**common,'source_mapping':t.MAPPING,'combination_count':36,'numerical_evaluation_failure_count':0,'visual_smoothing':False,'global_optimality_certified':False,'aggregate':{},'summary':summary}
    gates={'preflight':{**common,'adoptions':{'0':{},'12':{}}},'cells_validation':{**common,**cells,'numerical_evaluation_failure_count':0},'aggregate':{**common,'cells_validation':{},'summary':summary},'validation':validation}
    if wrong_owner:cells['chunks'][24]['source_version']=t.VERSION
    monkeypatch.setattr(plot,'verify_manifest',lambda:({},'a'*64))
    monkeypatch.setattr(plot.original,'read_json',lambda path:{} if path.name=='input_manifest.json' else gates[path.stem])
    monkeypatch.setattr(plot.original,'check_record',lambda *a:None)
    monkeypatch.setattr(plot,'checked_record',lambda r:chunks.get(r.get('path')))
    if wrong_owner:
        with pytest.raises(ValueError,match='mapping'):plot.verify_receipts()
    else:
        assert plot.verify_receipts()==validation
