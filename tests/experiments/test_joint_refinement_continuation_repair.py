"""Offline checks for the one explicitly diagnosed, pre-science submission repair."""
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

fixture_spec = importlib.util.spec_from_file_location('c1_submission_fixtures', Path(__file__).with_name('test_joint_refinement_continuation_submission.py'))
fixture_module = importlib.util.module_from_spec(fixture_spec)
fixture_spec.loader.exec_module(fixture_module)
module, launcher = fixture_module.module, fixture_module.launcher


@pytest.fixture
def repair(launcher, monkeypatch):
    item=launcher; m=item.module
    path=Path(__file__).resolve().parents[2]/'logs/joint_vaccination_transition/v3_refinement/continuations/c1/repair_submission.py'
    spec=importlib.util.spec_from_file_location('c1_repair_test',path)
    r=importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
    r.base=m
    hashes={name:m.digest(item.attempt/name) for name in ('submit.py','operate.py','continuation.sbatch')}
    partial={'status':'submission_failed','config':m.CONFIG,'version':'v3_refinement','manifest_sha256':m.PIN,'replacement_indices':[9,15],
             'operation_hashes':hashes,'continuation_limits':{'requested_node_hours_limit':75,'requested_cpu_hours_limit':2128},
             'jobs':[{'stage':'archive','id':'38488991','depends_on':[]},{'stage':'compute','id':'38488992','depends_on':['38488991']}]}
    partial_path=item.attempt/'submissions/partial.json'; partial_path.parent.mkdir()
    partial_path.write_text(json.dumps(partial),encoding='utf-8')
    claim_path=item.attempt/'submission_claim.json'
    claim_path.write_text(json.dumps({'attempt':'c1','manifest_sha256':m.PIN,'receipt':str(partial_path),'operation_hashes':hashes}),encoding='utf-8')
    (item.attempt/'slurm').mkdir()
    r.PARTIAL_RECEIPT_PIN=hashlib.sha256(partial_path.read_bytes()).hexdigest()
    chunks=m.ROOT/m.LOG/'chunks'; chunks.mkdir()
    r.FAILED_RECEIPTS={}
    for index in (9,15):
        path=chunks/f'chunk_{index:02d}.json'; path.write_text(json.dumps({'chunk':index}),encoding='utf-8')
        r.FAILED_RECEIPTS[index]=m.digest(path)
    monkeypatch.setattr(m.sys,'argv',['repair_submission.py','--expected-manifest',m.PIN,'--expected-partial-sha256',r.PARTIAL_RECEIPT_PIN])
    item.records['38488991']=['38488991','FAILED','1:0','16','64Gn',str(m.ROOT),'133','1']
    item.records['38488992_[9,15]']=['38488992_[9,15]','CANCELLED','0:0','0','64Gn',str(m.ROOT),'0','1']
    original=m.command
    def command(*args):
        if args[0]=='squeue' and args[-1]=='%i|%T|%R|%E|%C|%m|%Z':
            item.commands.append(args)
            claim=json.loads((item.attempt/'repair_submission_claim.json').read_text())
            receipt=json.loads(Path(claim['receipt']).read_text())
            rows=[]
            for job in receipt['jobs']:
                ids=[job['id']+'_9',job['id']+'_15'] if job['stage']=='compute' else [job['id']]
                deps=[d for d in job['depends_on'] if not m.success(item.records.get(d))]
                dependency='afterok:'+':'.join(deps) if deps else '(null)'
                rows.extend(f"{identifier}|PENDING|Dependency|{dependency}|{max(job['cpus'],16)}|64G|{m.ROOT}" for identifier in ids)
            return '\n'.join(rows)
        return original(*args)
    monkeypatch.setattr(m,'command',command)
    return SimpleNamespace(r=r,item=item,claim=claim_path,partial=partial_path,claim_bytes=claim_path.read_bytes(),partial_bytes=partial_path.read_bytes())


def receipt(repair):
    claim=json.loads((repair.item.attempt/'repair_submission_claim.json').read_text())
    return json.loads(Path(claim['receipt']).read_text())


def test_repair_preserves_partial_and_omits_completed_controller_dependencies(repair):
    r=repair.r; item=repair.item
    assert r.main()==0
    result=receipt(repair)
    expected=['102_9','102_15','38483358_0','38483358_3','38483358_6']
    assert result['jobs'][2]['depends_on']==expected
    assert len(result['completed_prerequisites'])==31
    assert len(result['successful_compute_mapping'])==36
    assert result['successful_compute_mapping']['9']=='102_9'
    assert result['successful_compute_mapping']['15']=='102_15'
    assert repair.partial.read_bytes()==repair.partial_bytes
    assert (item.attempt/'partial_submission_archive/submission_claim.json').read_bytes()==repair.claim_bytes
    assert (item.attempt/'partial_submission_archive/submission_receipt.json').read_bytes()==repair.partial_bytes
    assert item.original_claim.read_bytes()==item.claim_bytes
    assert item.original_path.read_bytes()==item.original_bytes
    marker=json.loads((item.attempt/'accepted.json').read_text())
    updated=json.loads(repair.claim.read_text())
    assert marker['receipt']==updated['receipt'] and updated['receipt']!=str(repair.partial)
    assert marker['receipt_sha256']==item.module.digest(Path(updated['receipt']))
    assert result['previous_partial_submission']['job_costs'][0]['allocated_cpu_hours']==pytest.approx(133*16/3600)
    assert result['previous_partial_submission']['job_costs'][1]['allocated_cpu_hours']==0
    assert '38488992_[9,15]|CANCELLED' in result['previous_partial_submission']['accounting']
    assert not any(command[0]=='scancel' for command in item.commands)


@pytest.mark.parametrize('artifact',['archive.claim.json','compute_09.claim.json','evidence.json','accepted.json'])
def test_repair_blocks_any_scientific_stage_evidence(repair,artifact):
    (repair.item.attempt/artifact).write_text('{}',encoding='utf-8')
    with pytest.raises(RuntimeError,match='already exists'): repair.r.main()
    assert not repair.item.submitted
    assert repair.claim.read_bytes()==repair.claim_bytes


@pytest.mark.parametrize('bad',['archive_running','archive_wrong_exit','partial_cpu','partial_elapsed','another_original_failed'])
def test_repair_blocks_unsafe_scheduler_states(repair,bad):
    rows=repair.item.records
    if bad=='archive_running': rows['38488991'][1]='RUNNING'
    if bad=='archive_wrong_exit': rows['38488991'][2]='2:0'
    if bad=='partial_cpu': rows['38488992_[9,15]'][3]='32'
    if bad=='partial_elapsed': rows['38488992_[9,15]'][6]='1'
    if bad=='another_original_failed': rows['38483358_0'][1]='FAILED'
    with pytest.raises(RuntimeError): repair.r.main()
    assert not repair.item.submitted
    assert not (repair.item.attempt/'repair_submission_claim.json').exists()


def test_repair_duplicate_claim_stops_without_touching_previous_claim(repair):
    path=repair.item.attempt/'repair_submission_claim.json'; path.write_text('{"prior":true}',encoding='utf-8')
    with pytest.raises(RuntimeError,match='already claimed'): repair.r.main()
    assert path.read_text()=='{"prior":true}' and not repair.item.submitted
    assert repair.claim.read_bytes()==repair.claim_bytes


def test_repair_refreshes_original_completion_immediately_before_validator(repair,monkeypatch):
    m=repair.item.module; original=m.command
    def command(*args):
        if args[0]=='sbatch' and len(repair.item.submitted)==1:
            repair.item.records['38483358_0'][1]='COMPLETED'
        return original(*args)
    monkeypatch.setattr(m,'command',command)
    repair.r.main(); result=receipt(repair)
    assert result['jobs'][2]['depends_on']==['102_9','102_15','38483358_3','38483358_6']
    assert len(result['completed_prerequisites'])==32


def test_repair_partial_failure_keeps_old_pointer_and_never_accepts(repair,monkeypatch):
    m=repair.item.module; original=m.command
    def command(*args):
        if args[0]=='sbatch' and len(repair.item.submitted)==2: raise RuntimeError('validator unavailable')
        return original(*args)
    monkeypatch.setattr(m,'command',command)
    with pytest.raises(RuntimeError,match='validator unavailable'): repair.r.main()
    assert receipt(repair)['status']=='submission_failed'
    assert len(receipt(repair)['jobs'])==2
    assert repair.claim.read_bytes()==repair.claim_bytes
    assert not (repair.item.attempt/'accepted.json').exists()


@pytest.mark.parametrize('index',[9,15])
def test_repair_requires_unchanged_failed_scientific_receipts(repair,index):
    m=repair.item.module
    (m.ROOT/m.LOG/f'chunks/chunk_{index:02d}.json').write_text('{}',encoding='utf-8')
    with pytest.raises(RuntimeError,match='scientific receipt changed'): repair.r.main()
    assert not repair.item.submitted
    assert not (repair.item.attempt/'repair_submission_claim.json').exists()


def test_pending_partial_array_requires_exact_failed_archive_dependency(repair):
    r=repair.r
    _,states=r.accounting(list(r.base.ORIGINAL.values())+list(r.PARTIAL_IDS))
    queue={}
    for index in (9,15):
        identifier=f'38488992_{index}'
        states[identifier][1]='PENDING'
        queue[identifier]=[identifier,'PENDING','afterok:38488991(unfulfilled)','DependencyNeverSatisfied']
    r.require_partial_safe(json.loads(repair.partial.read_text()),states,queue)
    queue['38488992_9'][2]='afterok:99999'
    with pytest.raises(RuntimeError,match='failed archive prerequisite'):
        r.require_partial_safe(json.loads(repair.partial.read_text()),states,queue)


def test_new_original_failure_at_dependency_refresh_blocks_validator(repair,monkeypatch):
    m=repair.item.module; original=m.command
    def command(*args):
        if args[0]=='sbatch' and len(repair.item.submitted)==1:
            repair.item.records['38483358_0'][1]='FAILED'
        return original(*args)
    monkeypatch.setattr(m,'command',command)
    with pytest.raises(RuntimeError,match='Unexpected state'): repair.r.main()
    assert len(repair.item.submitted)==2
    assert repair.claim.read_bytes()==repair.claim_bytes
    assert not (repair.item.attempt/'accepted.json').exists()
