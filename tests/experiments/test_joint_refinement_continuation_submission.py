"""Bounded, offline tests for the explicitly scoped c1 operational submission."""
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def module():
    path = Path(__file__).resolve().parents[2] / 'logs/joint_vaccination_transition/v3_refinement/continuations/c1/submit.py'
    if not path.is_file():
        pytest.skip('one-time operational continuation is not distributed in this checkout')
    spec = importlib.util.spec_from_file_location('joint_c1_submit_test', path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


@pytest.fixture
def launcher(module, monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition.slurm import submit
    from experiments.joint_vaccination_transition import refinement_configuration, refinement_run
    monkeypatch.chdir(tmp_path)
    for item in (module, submit):
        monkeypatch.setattr(item, 'ROOT', tmp_path)
        monkeypatch.setattr(item, 'checked', lambda path: Path(path))
    monkeypatch.setattr(module.sys, 'executable', str(tmp_path / '.conda-env/bin/python'))
    monkeypatch.setattr(module.sys, 'argv', ['submit.py', '--expected-manifest', module.PIN])
    monkeypatch.setattr(refinement_configuration, 'build_manifest', lambda *args, **kwargs: {'sha256': module.PIN})
    monkeypatch.setattr(refinement_configuration, 'load_settings', lambda *args: object())
    monkeypatch.setattr(refinement_run, 'load_prepared', lambda *args: {})
    monkeypatch.setattr(module, 'scheduler_capacity', lambda *args: {'partition': 'test', 'account': 'test', 'cpu_limit': 1920, 'max_active_chunks': 20})
    attempt = tmp_path / module.ATTEMPT
    attempt.mkdir(parents=True)
    for name in ('submit.py', 'operate.py', 'continuation.sbatch'):
        (attempt / name).write_text('# test operation\n', encoding='utf-8')
    original = {'status': 'submitted', 'version': 'v3_refinement', 'manifest_sha256': module.PIN, 'config': module.CONFIG, 'jobs': []}
    previous = None
    for stage, identifier in module.ORIGINAL.items():
        original['jobs'].append({'stage': stage, 'id': identifier, 'depends_on': previous})
        previous = identifier
    original_path = tmp_path / module.LOG / 'submissions/original.json'
    original_path.parent.mkdir()
    original_path.write_text(json.dumps(original), encoding='utf-8')
    monkeypatch.setattr(module, 'ORIGINAL_RECEIPT_PIN', hashlib.sha256(original_path.read_bytes()).hexdigest())
    original_claim = tmp_path / module.LOG / 'submission_claim.json'
    original_claim.write_text(json.dumps({'receipt': str(original_path), 'manifest_sha256': module.PIN}), encoding='utf-8')
    records = {}
    for stage, identifier in module.ORIGINAL.items():
        if stage == 'compute':
            continue
        records[identifier] = [identifier, 'COMPLETED' if stage == 'preflight' else 'CANCELLED', '0:0', '24', '64Gn', str(tmp_path), '100', '1']
    for index in range(36):
        identifier = f"{module.ORIGINAL['compute']}_{index}"
        state = 'FAILED' if index in (9,15) else ('RUNNING' if index in (0,3,6) else 'COMPLETED')
        records[identifier] = [identifier, state, '1:0' if index in (9,15) else '0:0', '32', '64Gn', str(tmp_path), str(32955 if index == 9 else 100), '1']
    submitted, commands = [], []

    def command(*args):
        commands.append(args)
        if args[0] == 'id': return 't6s009077'
        if args[0] == 'bash': return ''
        if args[0] == 'sacct': return '\n'.join('|'.join(row) for row in records.values())
        if args[0] == 'squeue':
            if args[-1] == '%i|%T|%E|%R': return ''
            receipt = json.loads(Path(json.loads((attempt / 'submission_claim.json').read_text())['receipt']).read_text())
            rows = []
            for job in receipt['jobs']:
                identifiers = [job['id'] + '_9', job['id'] + '_15'] if job['stage'] == 'compute' else [job['id']]
                # Slurm can omit satisfied prerequisites; retain every unfinished one.
                deps = [d for d in job['depends_on'] if not module.success(records.get(d))]
                dependency = 'afterok:' + ':'.join(d + '(unfulfilled)' for d in deps) if deps else '(null)'
                for identifier in identifiers:
                    rows.append(f"{identifier}|PENDING|Dependency|{dependency}|{max(job['cpus'],16)}|64G|{tmp_path}")
            return '\n'.join(rows)
        if args[0] == 'sbatch':
            submitted.append(args)
            return str(100 + len(submitted))
        raise AssertionError(args)

    monkeypatch.setattr(module, 'command', command)
    if module.os.name == 'nt':
        # The Windows sandbox denies hard links. Exercise orchestration with an
        # exclusive-copy stand-in; production retains POSIX atomic link semantics.
        def exclusive_link(source, destination):
            if Path(destination).exists():
                raise FileExistsError(destination)
            marker = json.loads(Path(source).read_text())
            final_receipt = json.loads(Path(marker['receipt']).read_text())
            assert final_receipt['status'] == 'submitted'
            assert len(final_receipt['jobs']) == 5
            assert all(job['accepted_allocations'] for job in final_receipt['jobs'])
            with Path(destination).open('xb') as stream:
                stream.write(Path(source).read_bytes())
        monkeypatch.setattr(module.os, 'link', exclusive_link)
    return SimpleNamespace(module=module, attempt=attempt, submitted=submitted, commands=commands, records=records,
                           original_path=original_path, original_claim=original_claim, original_bytes=original_path.read_bytes(), claim_bytes=original_claim.read_bytes())


def test_c1_submits_exact_sparse_chain_and_publishes_marker_last(launcher):
    item = launcher; m = item.module
    assert m.main() == 0
    assert len(item.submitted) == 5
    assert '--array=9,15' in item.submitted[1]
    assert all(not any(a.startswith('--array') for a in args) for i,args in enumerate(item.submitted) if i != 1)
    assert '--dependency=afterok:101' in item.submitted[1]
    expected = ['102_9', '102_15'] + [f"{m.ORIGINAL['compute']}_{i}" for i in range(36) if i not in (9,15)]
    assert '--dependency=afterok:' + ':'.join(expected) in item.submitted[2]
    assert all('--kill-on-invalid-dep=yes' in args for args in item.submitted[1:])
    assert '--cpus-per-task=24' in item.submitted[2] and '--time=24:00:00' in item.submitted[2]
    claim = json.loads((item.attempt / 'submission_claim.json').read_text())
    receipt_path = Path(claim['receipt']); receipt = json.loads(receipt_path.read_text())
    marker = json.loads((item.attempt / 'accepted.json').read_text())
    assert receipt['status'] == 'submitted'
    assert marker['receipt_sha256'] == hashlib.sha256(receipt_path.read_bytes()).hexdigest()
    assert marker['operation_hashes'] == receipt['operation_hashes']
    assert receipt['successful_compute_mapping']['15'] == '102_15'
    assert receipt['successful_compute_mapping']['9'] == '102_9'
    assert len(receipt['successful_compute_mapping']) == 36
    assert receipt['replacement_indices'] == [9,15]
    assert [row['id'] for row in receipt['jobs'][1]['accepted_allocations']] == ['102_9','102_15']
    assert len(receipt['jobs'][2]['accepted_allocations'][0]['already_satisfied_dependencies']) == 31
    assert receipt['continuation_limits']['requested_node_hours_limit'] == 75
    assert receipt['continuation_limits']['requested_cpu_hours_limit'] == 2128
    assert receipt['continuation_limits']['accepted_cpu_hours_limit'] == 2160
    assert [row['job_id'] for row in receipt['original_failed_costs']] == ['38483358_9','38483358_15']
    assert receipt['original_failed_costs'][0]['elapsed_seconds'] == 32955
    assert item.original_path.read_bytes() == item.original_bytes and item.original_claim.read_bytes() == item.claim_bytes
    assert sum(args[0] == 'squeue' and args[-1].endswith('%Z') for args in item.commands) == 1
    assert not any(args[0] == 'scancel' for args in item.commands)


@pytest.mark.parametrize('bad', ['failed_other', 'preflight_failed', 'failed9_wrong_exit', 'failed9_running', 'failed15_wrong_exit', 'old_gate_running', 'old_receipt_changed'])
def test_c1_rejects_changed_original_state_before_any_submission(launcher, bad):
    item=launcher; m=item.module
    if bad == 'failed_other': item.records[m.ORIGINAL['compute'] + '_1'][1] = 'FAILED'
    if bad == 'preflight_failed': item.records[m.ORIGINAL['preflight']][1] = 'FAILED'
    if bad == 'failed9_wrong_exit': item.records[m.ORIGINAL['compute'] + '_9'][2] = '2:0'
    if bad == 'failed9_running': item.records[m.ORIGINAL['compute'] + '_9'][1] = 'RUNNING'
    if bad == 'failed15_wrong_exit': item.records[m.ORIGINAL['compute'] + '_15'][2] = '2:0'
    if bad == 'old_gate_running': item.records[m.ORIGINAL['aggregate']][1] = 'RUNNING'
    if bad == 'old_receipt_changed': item.original_path.write_text('{}', encoding='utf-8')
    with pytest.raises(RuntimeError): m.main()
    assert item.submitted == [] and not (item.attempt/'accepted.json').exists()
    assert not (item.attempt/'submission_claim.json').exists()


def test_c1_duplicate_claim_is_not_overwritten(launcher):
    path=launcher.attempt/'submission_claim.json'; path.write_text('{"prior":true}',encoding='utf-8')
    with pytest.raises(RuntimeError,match='already has'): launcher.module.main()
    assert path.read_text() == '{"prior":true}' and launcher.submitted == []


def test_c1_partial_submission_keeps_ids_but_never_publishes_marker(launcher, monkeypatch):
    item=launcher; m=item.module; original=m.command
    def fail(*args):
        if args[0]=='sbatch' and len(item.submitted)==2: raise RuntimeError('submission unavailable')
        return original(*args)
    monkeypatch.setattr(m,'command',fail)
    with pytest.raises(RuntimeError,match='submission unavailable'): m.main()
    claim=json.loads((item.attempt/'submission_claim.json').read_text())
    record=json.loads(Path(claim['receipt']).read_text())
    assert record['status']=='submission_failed' and [j['id'] for j in record['jobs']]==['101','102']
    assert not (item.attempt/'accepted.json').exists()
    assert not any(c[0]=='scancel' for c in item.commands)


def test_c1_acceptance_failure_keeps_all_ids_but_never_publishes_marker(launcher, monkeypatch):
    item=launcher; m=item.module
    def fail(*args): raise RuntimeError('acceptance failed')
    monkeypatch.setattr(m,'verify_acceptance',fail)
    with pytest.raises(RuntimeError,match='acceptance failed'): m.main()
    claim=json.loads((item.attempt/'submission_claim.json').read_text())
    record=json.loads(Path(claim['receipt']).read_text())
    assert record['status']=='submission_failed' and len(record['jobs'])==5
    assert not (item.attempt/'accepted.json').exists()


@pytest.mark.parametrize('actual', ['afterany:11_15', 'afterok:111_15', 'afterok:11_*', 'afterok:11_15:999', 'afterok:11_15?afterok:11_15'])
def test_dependency_parser_does_not_accept_wrong_scope(module,actual):
    with pytest.raises(RuntimeError): module.check_dependencies(['11_15'],'%s'%actual,{})


def test_dependency_parser_handles_mixed_satisfied_annotations(module):
    records={'10_0':['10_0','COMPLETED','0:0']}
    assert module.check_dependencies(['11_15','10_0','10_1'],'afterok:11_15(unfulfilled):10_0(fulfilled):10_1(unfulfilled)',records)==[]
    assert module.check_dependencies(['11_15','10_0','10_1'],'afterok:11_15(unfulfilled):10_1(unfulfilled)',records)==['10_0']
    with pytest.raises(RuntimeError,match='unsatisfied'):
        module.check_dependencies(['11_15','10_0','10_1'],'afterok:11_15(unfulfilled)',records)


def test_acceptance_rejects_unrequested_array_element(launcher):
    item=launcher; m=item.module
    jobs=[{'stage':'compute','id':'102','depends_on':[],'cpus':32,'memory_gib':64}]
    snapshot=f'102_14|PENDING|Dependency|(null)|32|64G|{m.ROOT}'
    with pytest.raises(RuntimeError,match='unrequested'): m.verify_acceptance(jobs,snapshot,{})


def test_acceptance_retains_fast_completed_archive_and_rounded_allocations(launcher):
    item=launcher; m=item.module
    jobs=[{'stage':'archive','id':'101','depends_on':[],'cpus':4,'memory_gib':64},
          {'stage':'compute','id':'102','depends_on':['101'],'cpus':32,'memory_gib':64}]
    records={'101':['101','COMPLETED','0:0','16','64Gn',str(m.ROOT),'5','1']}
    snapshot='\n'.join(f'102_{index}|RUNNING|node|(null)|32|64G|{m.ROOT}' for index in (9,15))
    m.verify_acceptance(jobs,snapshot,records)
    assert jobs[0]['accepted_allocations'][0]['state']=='COMPLETED'
    assert jobs[0]['accepted_allocations'][0]['cpus']==16


@pytest.mark.parametrize('missing',[9,15])
def test_acceptance_requires_both_replacement_elements(launcher,missing):
    item=launcher; m=item.module
    jobs=[{'stage':'compute','id':'102','depends_on':[],'cpus':32,'memory_gib':64}]
    index=15 if missing==9 else 9
    with pytest.raises(RuntimeError,match='No successful or live acceptance evidence'):
        m.verify_acceptance(jobs,f'102_{index}|RUNNING|node|(null)|32|64G|{m.ROOT}',{})


@pytest.mark.parametrize('index',[9,15])
def test_acceptance_checks_resources_on_each_replacement(launcher,index):
    item=launcher; m=item.module
    jobs=[{'stage':'compute','id':'102','depends_on':[],'cpus':32,'memory_gib':64}]
    snapshot='\n'.join(f'102_{i}|RUNNING|node|(null)|{16 if i==index else 32}|64G|{m.ROOT}' for i in (9,15))
    with pytest.raises(RuntimeError,match='resources differ'):
        m.verify_acceptance(jobs,snapshot,{})


def test_acceptance_marker_cannot_replace_an_existing_marker(launcher):
    item=launcher; m=item.module
    final=item.attempt/'accepted.json'; final.write_text('{"prior":true}',encoding='utf-8')
    receipt=item.attempt/'test_receipt.json'; receipt.write_text('{}',encoding='utf-8')
    with pytest.raises(FileExistsError): m.publish_acceptance(item.attempt,receipt,{})
    assert final.read_text()=='{"prior":true}'
