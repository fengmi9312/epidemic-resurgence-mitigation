"""Mock scheduler checks for the single new repair and immutable original chain."""
import copy
import hashlib
import json
import sys
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition.slurm import submit_repair24 as submit


def source_snapshot(pending=(0, 3, 12)):
    rows = [f'{submit.BASE_PREFLIGHT}|COMPLETED|0:0', f'{submit.BASE_ARRAY}|FAILED|1:0']
    for index in range(36):
        state, code = ('FAILED', '1:0') if index == 24 else (('RUNNING', '0:0') if index in pending else ('COMPLETED', '0:0'))
        rows.append(f'{submit.BASE_ARRAY}_{index}|{state}|{code}')
    return '\n'.join(rows)


def resources():
    return {stage: {'cpus': 32 if stage == 'compute' else (8 if stage == 'validate-cells' else 4), 'memory_gib': 120 if stage == 'compute' else (32 if stage == 'validate-cells' else 16), 'hours': 120 if stage == 'compute' else (12 if stage == 'validate-cells' else 2)} for stage in submit.STAGES}


def acceptance():
    capacity = {'partition': 'v6_384', 'account': 'bscc-t6', 'node_cpus': 96, 'node_memory_mib': 384000, 'current_user_running_cpus': 192, 'cpu_limit': 1920}
    jobs, queue, details = [], [], {}
    for index, stage in enumerate(submit.STAGES):
        identifier = str(1000 + index)
        previous = str(999 + index) if index else None
        deps = ([previous] if previous else []) + (['38504771_0', '38504771_3', '38504771_12'] if stage == 'validate-cells' else [])
        r = resources()[stage]
        job = {'stage': stage, 'id': identifier, 'name': 'seq-repair24-r1-' + stage, 'depends_on': previous, 'dependency_ids': deps, 'cpus': r['cpus'], 'memory_gib': r['memory_gib'], 'time_hours': r['hours'], 'stdout': str(submit.ROOT / submit.LOG / 'slurm' / f'{stage}_%j.out'), 'stderr': str(submit.ROOT / submit.LOG / 'slurm' / f'{stage}_%j.err')}
        dependency = ','.join('afterok:' + d + '(unfulfilled)' for d in deps) if deps else '(null)'
        reason = 'Dependency' if deps else '(JobHeldUser)'
        queue.append(f"{identifier}|PENDING|{reason}|{dependency}|{r['cpus']}|{r['memory_gib']}G|{submit.ROOT}|{r['hours']}:00:00|v6_384")
        details[identifier] = f"JobId={identifier} UserId=t6s009077(21735) JobName={job['name']} Account=bscc-t6 Partition=v6_384 JobState=PENDING Reason={reason.strip('()')} Dependency={dependency} Requeue=0 NumNodes=1-1 NumTasks=1 NumCPUs={r['cpus']} CPUs/Task={r['cpus']} TimeLimit={r['hours']}:00:00 WorkDir={submit.ROOT} Command={submit.ROOT / submit.SCRIPT} StdOut={job['stdout'].replace('%j',identifier)} StdErr={job['stderr'].replace('%j',identifier)}"
        jobs.append(job)
    return jobs, '\n'.join(queue), details, capacity


def test_original_failed24_and_running_counterparts_are_exact():
    original = submit.original_status(source_snapshot())
    assert original['pending_dependencies'] == ['38504771_0', '38504771_3', '38504771_12']
    assert len(original['completed_sources']) == 32
    completed = submit.original_status(source_snapshot(()))
    assert len(completed['completed_sources']) == 35 and completed['pending_dependencies'] == []


@pytest.mark.parametrize('before,after', [('38504771_24|FAILED|1:0', '38504771_24|COMPLETED|0:0'), ('38504771_24|FAILED|1:0', '38504771_24|FAILED|2:0'), ('38504771_4|COMPLETED|0:0', '38504771_4|RUNNING|0:0'), ('38504771_0|RUNNING|0:0', '38504771_0|FAILED|1:0'), ('38504770|COMPLETED|0:0', '38504770|FAILED|1:0')])
def test_unexpected_original_state_blocks(before, after):
    with pytest.raises(RuntimeError):
        submit.original_status(source_snapshot().replace(before, after))


def test_missing_or_duplicate_original_task_blocks():
    raw = source_snapshot()
    with pytest.raises(RuntimeError, match='cover'):
        submit.original_status('\n'.join(raw.splitlines()[:-1]))
    with pytest.raises(RuntimeError, match='duplicate'):
        submit.original_status(raw + '\n' + raw.splitlines()[-1])


def test_exact_serial_acceptance_with_original_dependencies():
    jobs, queue, details, capacity = acceptance()
    submit.verify_acceptance(jobs, queue, details, capacity, [])
    assert len(jobs) == 5 and all(len(job['accepted_allocations']) == 1 for job in jobs)


@pytest.mark.parametrize('kind', ['missing', 'original_dependency', 'new_dependency', 'unexpected_dependency', 'array', 'requeue', 'owner', 'log', 'cpu', 'memory', 'wall', 'hold'])
def test_wrong_acceptance_is_rejected(kind):
    jobs, queue, details, capacity = acceptance()
    if kind == 'missing': queue = '\n'.join(queue.splitlines()[:-1])
    elif kind == 'original_dependency': queue = queue.replace(',afterok:38504771_0(unfulfilled)', '')
    elif kind == 'new_dependency': queue = queue.replace('afterok:1001(unfulfilled),', '')
    elif kind == 'unexpected_dependency': queue = queue.replace('afterok:38504771_0', 'afterok:38504771_24')
    elif kind == 'array': details['1001'] += ' ArrayJobId=1001'
    elif kind == 'requeue': details['1001'] = details['1001'].replace('Requeue=0', 'Requeue=1')
    elif kind == 'owner': details['1001'] = details['1001'].replace('UserId=t6s009077', 'UserId=another')
    elif kind == 'log': details['1001'] = details['1001'].replace('compute_1001.out', 'another_1001.out')
    elif kind == 'cpu': details['1001'] = details['1001'].replace('CPUs/Task=32', 'CPUs/Task=1')
    elif kind == 'memory': queue = queue.replace('|120G|', '|1G|')
    elif kind == 'wall': queue = queue.replace('|120:00:00|', '|119:00:00|')
    elif kind == 'hold': queue = queue.replace('(JobHeldUser)', 'Priority')
    with pytest.raises(RuntimeError):
        submit.verify_acceptance(jobs, queue, details, capacity, [])


def test_completed_old_dependency_can_disappear_but_new_one_cannot():
    jobs, queue, details, capacity = acceptance()
    queue = queue.replace(',afterok:38504771_0(unfulfilled)', '')
    details['1002'] = details['1002'].replace(',afterok:38504771_0(unfulfilled)', '')
    submit.verify_acceptance(jobs, queue, details, capacity, ['38504771_0'])
    queue = queue.replace('afterok:1001(unfulfilled),', '')
    with pytest.raises(RuntimeError, match='dependency'):
        submit.verify_acceptance(jobs, queue, details, capacity, ['38504771_0'])


@pytest.mark.parametrize('value', ['afterany:1001', 'afterok:1001?afterok:38504771_0', 'afterok:1001:1001', 'afterok:38504771_*', 'afterok:1001(bogus)'])
def test_dependency_parser_rejects_wrong_or_ambiguous_gates(value):
    with pytest.raises(RuntimeError): submit.dependency_ids(value)


def test_finite_resources_and_exact_five_stage_settings():
    settings = {'partition': 'v6_384', 'resources': resources()}
    submit.validate_scheduler(settings)
    for key, value in [('cpus', 33), ('memory_gib', 121), ('hours', 0), ('hours', True)]:
        bad = copy.deepcopy(settings)
        bad['resources']['compute'][key] = value
        with pytest.raises(ValueError): submit.validate_scheduler(bad)


def test_scheduler_capacity_counts_five_and_observed_running_user_cpus(monkeypatch):
    replies = iter(['v6_384*|up|96|384000', 'PartitionName=v6_384 State=UP MaxTime=5-00:00:00 MaxMemPerCPU=4096', 'bscc-t6|bscc-t6|t6s009077||cpu=1920|50|', '38504771_0\n38517403_3', '32\n96'])
    monkeypatch.setattr(submit.ops, 'command', lambda *args: next(replies))
    capacity = submit.scheduler_capacity({'partition': 'v6_384', 'resources': resources()})
    assert capacity['current_submitted'] == 2 and capacity['current_user_running_cpus'] == 128


def test_submit_partial_failure_never_releases_or_retries(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, 'experiments.sequential_vaccination_transition.repair24_run', SimpleNamespace(verify_manifest=lambda *args, **kwargs: None))
    policy = tmp_path / 'policy.md'; policy.write_text('policy', encoding='utf-8')
    monkeypatch.setattr(submit, 'submission_policy_hashes', lambda digest: {'docs/ServerSubmissionPolicy.md': 'b' * 64, 'docs/SequentialRepair24.md': 'c' * 64})
    monkeypatch.setattr(submit.ops, 'checked', lambda path: policy if str(path).endswith('ServerSubmissionPolicy.md') else path)
    saved, calls = [], []
    monkeypatch.setattr(submit.ops, 'save', lambda path, record: saved.append(copy.deepcopy(record)))
    def command(*args):
        calls.append(args)
        if len(calls) == 1: return '1000'
        raise RuntimeError('unknown failed submit')
    monkeypatch.setattr(submit.ops, 'command', command)
    record = {'jobs': []}
    with pytest.raises(RuntimeError, match='unknown failed'):
        submit.submit_chain({'scheduler': {'resources': resources()}}, 'a' * 64, {'partition': 'v6_384', 'account': 'bscc-t6'}, {'pending_dependencies': ['38504771_0']}, tmp_path / 'receipt.json', record)
    assert len(calls) == 2 and all(call[0] == 'sbatch' for call in calls)
    assert '--hold' in calls[0] and '--dependency=afterok:1000' in calls[1]
    assert record['status'] == 'stopped_no_retry' and len(record['jobs']) == 1
    assert not any('release' in call or 'scancel' in call for call in calls)


def test_complete_chain_is_held_until_exact_acceptance_and_only_released_once(monkeypatch, tmp_path):
    checked_manifest = []
    monkeypatch.setitem(sys.modules, 'experiments.sequential_vaccination_transition.repair24_run', SimpleNamespace(verify_manifest=lambda *args, **kwargs: checked_manifest.append(args)))
    policy = tmp_path / 'policy.md'; policy.write_text('policy', encoding='utf-8')
    monkeypatch.setattr(submit, 'submission_policy_hashes', lambda digest: {'docs/ServerSubmissionPolicy.md': 'b' * 64, 'docs/SequentialRepair24.md': 'c' * 64})
    monkeypatch.setattr(submit.ops, 'checked', lambda path: policy if str(path).endswith('ServerSubmissionPolicy.md') else path)
    saved, calls = [], []
    monkeypatch.setattr(submit.ops, 'save', lambda path, record: saved.append(copy.deepcopy(record)))
    jobs, queue, details, capacity = acceptance()
    original = submit.original_status(source_snapshot())
    monkeypatch.setattr(submit, 'inspect_original', lambda: original)
    identifiers = iter(job['id'] for job in jobs)
    def command(*args):
        calls.append(args)
        if args[0] == 'sbatch': return next(identifiers)
        if args[0] == 'squeue': return queue
        if args[:3] == ('scontrol', 'show', 'job'): return details[args[3]]
        if args[:2] == ('scontrol', 'release'):
            assert saved[-1]['status'] == 'accepted_held' and len(checked_manifest) == 1
            return ''
        raise AssertionError(args)
    monkeypatch.setattr(submit.ops, 'command', command)
    record = {'jobs': []}
    submit.submit_chain({'scheduler': {'resources': resources()}}, 'a' * 64, capacity, original, tmp_path / 'receipt.json', record)
    submits = [call for call in calls if call[0] == 'sbatch']
    assert len(submits) == 5 and '--hold' in submits[0]
    assert '--dependency=afterok:1001:38504771_0:38504771_3:38504771_12' in submits[2]
    assert not any(any(arg.startswith('--array') for arg in call) for call in submits)
    assert record['status'] == 'released'
    assert len([call for call in calls if call[:2] == ('scontrol', 'release')]) == 1


def test_each_submission_reads_pinned_repair_policy(tmp_path, monkeypatch):
    monkeypatch.setattr(submit, 'ROOT', tmp_path)
    monkeypatch.setattr(submit.ops, 'checked', lambda path: path)
    (tmp_path / 'docs').mkdir()
    (tmp_path / 'docs/ServerSubmissionPolicy.md').write_bytes(b'base policy')
    supplement = tmp_path / 'docs/SequentialRepair24.md'
    supplement.write_bytes(b'repair policy')
    manifest = tmp_path / submit.MANIFEST
    manifest.parent.mkdir(parents=True)
    manifest.write_text(json.dumps({'dependency_records': [{'path': 'docs/SequentialRepair24.md', 'bytes': 13, 'sha256': hashlib.sha256(b'repair policy').hexdigest()}]}), encoding='utf-8')
    digest = hashlib.sha256(manifest.read_bytes()).hexdigest()
    assert len(submit.submission_policy_hashes(digest)) == 2
    supplement.write_bytes(b'changed repair policy')
    with pytest.raises(RuntimeError, match='identity changed'):
        submit.submission_policy_hashes(digest)
