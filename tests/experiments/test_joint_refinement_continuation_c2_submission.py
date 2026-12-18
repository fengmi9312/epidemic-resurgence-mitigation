"""Offline submission checks for the bounded c2 replacement of original chunks 0 and 6."""
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def module():
    path = Path(__file__).resolve().parents[2] / 'logs/joint_vaccination_transition/v3_refinement/continuations/c2/submit.py'
    if not path.is_file():
        pytest.skip('one-time operational continuation is not distributed in this checkout')
    spec = importlib.util.spec_from_file_location('joint_c2_submit_test', path)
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
    monkeypatch.setattr(refinement_configuration, 'build_manifest', lambda *args, **kwargs: {'sha256': module.PIN})
    monkeypatch.setattr(refinement_configuration, 'load_settings', lambda *args: object())
    monkeypatch.setattr(refinement_run, 'load_prepared', lambda *args: {})
    monkeypatch.setattr(module, 'scheduler_capacity', lambda *args: {'partition': 'test', 'account': 'test', 'cpu_limit': 1920, 'max_active_chunks': 20})
    monkeypatch.setattr(module, 'c1_lineage', lambda: {'status': 'verified', 'attempt': 'c1', 'receipt_sha256': 'f' * 64})

    attempt = tmp_path / module.ATTEMPT
    attempt.mkdir(parents=True)
    argv = ['submit.py', '--expected-manifest', module.PIN]
    for name, key in (('submit.py', 'submit'), ('operate.py', 'operate'), ('continuation.sbatch', 'sbatch')):
        path = attempt / name
        path.write_text(f'# test {name}\n', encoding='utf-8')
        argv += [f'--expected-{key}-sha256', module.digest(path)]
    monkeypatch.setattr(module.sys, 'argv', argv)
    original = {'status': 'submitted', 'version': 'v3_refinement', 'manifest_sha256': module.PIN, 'config': module.CONFIG, 'jobs': []}
    previous = None
    for stage, identifier in module.ORIGINAL.items():
        original['jobs'].append({'stage': stage, 'id': identifier, 'depends_on': previous})
        previous = identifier
    original_path = tmp_path / module.LOG / 'submissions/original.json'
    original_path.parent.mkdir()
    original_path.write_text(json.dumps(original), encoding='utf-8')
    monkeypatch.setattr(module, 'ORIGINAL_RECEIPT_PIN', module.digest(original_path))
    original_claim = tmp_path / module.LOG / 'submission_claim.json'
    original_claim.write_text(json.dumps({'receipt': str(original_path), 'manifest_sha256': module.PIN}), encoding='utf-8')
    failed_paths = {i: tmp_path / module.LOG / f'chunks/chunk_{i:02d}.json' for i in (0, 6)}
    checkpoints = {i: tmp_path / f'outputs/joint_vaccination_transition/v3_refinement/checkpoints/chunk_{i:02d}.json.gz' for i in (0, 6)}
    for path in (*failed_paths.values(), *checkpoints.values()):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b'preserved original failed evidence')
    monkeypatch.setattr(module, 'FAILED_RECEIPT_PINS', {i: module.digest(path) for i, path in failed_paths.items()})
    monkeypatch.setattr(module, 'CHECKPOINT_PINS', {i: module.digest(path) for i, path in checkpoints.items()})
    # Existing c1 records must remain untouched, including after partial failure.
    c1_root = attempt.parent / 'c1'
    c1_root.mkdir()
    for name in ('submission_claim.json', 'repair_submission_claim.json', 'accepted.json'):
        (c1_root / name).write_text(json.dumps({'immutable': name}), encoding='utf-8')
    protected = {path: path.read_bytes() for path in (original_path, original_claim, *failed_paths.values(), *checkpoints.values(), *c1_root.iterdir())}
    records, old_queue = {}, {}
    for stage, identifier in module.ORIGINAL.items():
        if stage == 'compute':
            continue
        completed = stage == 'preflight'
        records[identifier] = [identifier, 'COMPLETED' if completed else 'PENDING', '0:0', '24' if completed else '0', '64Gn', str(tmp_path), '25' if completed else '0', '1']
        if not completed:
            prerequisite = next(j['depends_on'] for j in original['jobs'] if j['id'] == identifier)
            old_queue[identifier] = [identifier, 'PENDING', f'afterok:{prerequisite}(unfulfilled)', 'DependencyNeverSatisfied']
    for index in range(36):
        identifier = f"{module.ORIGINAL['compute']}_{index}"
        failed = index in (0, 6, 9, 15)
        status = 'FAILED' if failed else ('RUNNING' if index == 3 else 'COMPLETED')
        elapsed = {0: 44345, 6: 45886, 9: 32955, 15: 24360}.get(index, 100)
        records[identifier] = [identifier, status, '1:0' if failed else '0:0', '32', '64Gn', str(tmp_path), str(elapsed), '1']
    records[module.C1_IDS[0]] = [module.C1_IDS[0], 'COMPLETED', '0:0', '16', '64Gn', str(tmp_path), '140', '1']
    for index in (9, 15):
        identifier = f'{module.C1_IDS[1]}_{index}'
        records[identifier] = [identifier, 'RUNNING', '0:0', '32', '64Gn', str(tmp_path), '1000', '1']
    for identifier in module.C1_IDS[2:]:
        records[identifier] = [identifier, 'CANCELLED', '0:0', '0', '64Gn', str(tmp_path), '0', '1']
    submitted, commands, publications = [], [], []

    def command(*args):
        commands.append(args)
        if args[0] == 'id':
            return 't6s009077'
        if args[0] == 'bash':
            return ''
        if args[0] == 'sacct':
            return '\n'.join('|'.join(row) for row in records.values())
        if args[0] == 'squeue':
            if args[-1] == '%i|%T|%E|%R':
                return '\n'.join('|'.join(row) for row in old_queue.values())
            receipt = read_submission(attempt)
            rows = []
            for job in receipt['jobs']:
                identifiers = [job['id'] + '_0', job['id'] + '_6'] if job['stage'] == 'compute' else [job['id']]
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
    actual_link = module.os.link

    def observed_link(source, destination):
        if Path(destination).exists():
            raise FileExistsError(destination)
        marker = json.loads(Path(source).read_text())
        receipt = json.loads(Path(marker['receipt']).read_text())
        assert receipt['status'] == 'submitted'
        assert len(receipt['jobs']) == 5 and all(job['accepted_allocations'] for job in receipt['jobs'])
        assert marker['receipt_sha256'] == module.digest(Path(marker['receipt']))
        publications.append(marker)
        if module.os.name == 'nt':
            # Windows sandbox denies links; publication semantics are exercised
            # with exclusive creation, while production uses atomic POSIX links.
            with Path(destination).open('xb') as stream:
                stream.write(Path(source).read_bytes())
        else:
            actual_link(source, destination)

    monkeypatch.setattr(module.os, 'link', observed_link)
    return SimpleNamespace(module=module, attempt=attempt, submitted=submitted, commands=commands, records=records, old_queue=old_queue,
                           original_path=original_path, original_claim=original_claim, failed_paths=failed_paths, checkpoints=checkpoints,
                           protected=protected, publications=publications, argv=argv)


def read_submission(attempt):
    claim = json.loads((attempt / 'submission_claim.json').read_text(encoding='utf-8'))
    return json.loads(Path(claim['receipt']).read_text(encoding='utf-8'))


def assert_preserved(item):
    assert all(path.read_bytes() == content for path, content in item.protected.items())
    assert not any(command[0] == 'scancel' for command in item.commands)


def test_complete_c2_chain_uses_live_dependencies_and_exact_mixed_mapping(launcher):
    item = launcher
    assert item.module.main() == 0
    result = read_submission(item.attempt)
    expected = ['102_0', '102_6', '38483358_3', '38489090_9', '38489090_15']
    assert [j['stage'] for j in result['jobs']] == ['archive', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate']
    assert [j['depends_on'] for j in result['jobs']] == [[], ['101'], expected, ['103'], ['104']]
    assert '--array=0,6' in item.submitted[1]
    assert all(not any(a.startswith('--array=') for a in args) for i, args in enumerate(item.submitted) if i != 1)
    assert all('--kill-on-invalid-dep=yes' in args for args in item.submitted[1:])
    assert '--dependency=afterok:' + ':'.join(expected) in item.submitted[2]
    assert len(result['completed_prerequisites']) == 31
    assert all(row[1:3] == ['COMPLETED', '0:0'] for row in result['completed_prerequisites'].values())
    mapping = result['successful_compute_mapping']
    assert len(mapping) == 36 and mapping['0'] == '102_0' and mapping['6'] == '102_6' and mapping['9'] == '38489090_9' and mapping['15'] == '38489090_15'
    assert all(mapping[str(i)] == f'38483358_{i}' for i in range(36) if i not in (0, 6, 9, 15))
    assert len(result['existing_compute_mapping']) == 34 and result['replacement_indices'] == [0, 6]
    assert result['continuation_limits']['requested_node_hours_limit'] == 75
    assert result['continuation_limits']['requested_cpu_hours_limit'] == 2128
    assert result['continuation_limits']['accepted_cpu_hours_limit'] == 2160
    assert result['original_failed_costs'][0]['allocated_cpu_hours'] == pytest.approx(44345 * 32 / 3600)
    assert result['original_failed_costs'][0]['allocated_node_hours'] == pytest.approx(44345 / 3600)
    assert [row['job_id'] for row in result['original_failed_costs']] == ['38483358_0', '38483358_6']
    assert result['original_failed_costs'][1]['allocated_cpu_hours'] == pytest.approx(45886 * 32 / 3600)
    assert result['failed_receipt_sha256'] == {str(i): item.module.digest(path) for i, path in item.failed_paths.items()}
    assert result['checkpoint_sha256'] == {str(i): item.module.digest(path) for i, path in item.checkpoints.items()}
    marker = json.loads((item.attempt / 'accepted.json').read_text())
    assert marker['attempt'] == 'c2' and marker['operation_hashes'] == result['operation_hashes']
    assert len(item.publications) == 1 and len(item.submitted) == 5
    assert sum(args[0] == 'squeue' and args[-1].endswith('%Z') for args in item.commands) == 1
    assert_preserved(item)


@pytest.mark.parametrize('identifier', ['38483358_3', '38489090_9'])
def test_completion_before_validator_is_recorded_and_omitted_from_controller_dependencies(launcher, monkeypatch, identifier):
    item = launcher; original = item.module.command
    def command(*args):
        if args[0] == 'sbatch' and len(item.submitted) == 1:
            item.records[identifier][1] = 'COMPLETED'
        return original(*args)
    monkeypatch.setattr(item.module, 'command', command)
    assert item.module.main() == 0
    result = read_submission(item.attempt)
    assert identifier not in result['jobs'][2]['depends_on']
    assert result['completed_prerequisites'][identifier][1:3] == ['COMPLETED', '0:0']
    assert len(result['completed_prerequisites']) == 32
    assert_preserved(item)


@pytest.mark.parametrize('identifier', ['38483358_1', '38483358_3', '38489090_9', '38489090_15'])
def test_new_compute_failure_before_claim_blocks_all_submission(launcher, identifier):
    item = launcher
    item.records[identifier][1:3] = ['FAILED', '1:0']
    with pytest.raises(RuntimeError):
        item.module.main()
    assert not item.submitted and not (item.attempt / 'submission_claim.json').exists()
    assert not (item.attempt / 'accepted.json').exists()
    assert_preserved(item)


@pytest.mark.parametrize('identifier', ['38483358_3', '38489090_15'])
def test_failure_during_submission_retains_partial_ids_without_acceptance(launcher, monkeypatch, identifier):
    item = launcher; original = item.module.command
    def command(*args):
        if args[0] == 'sbatch' and len(item.submitted) == 1:
            item.records[identifier][1:3] = ['FAILED', '1:0']
        return original(*args)
    monkeypatch.setattr(item.module, 'command', command)
    with pytest.raises(RuntimeError):
        item.module.main()
    result = read_submission(item.attempt)
    assert result['status'] == 'submission_failed'
    assert [j['id'] for j in result['jobs']] == ['101', '102']
    assert not (item.attempt / 'accepted.json').exists()
    assert_preserved(item)


def test_duplicate_c2_claim_is_never_replaced(launcher):
    path = launcher.attempt / 'submission_claim.json'
    path.write_text('{"existing":true}', encoding='utf-8')
    with pytest.raises(RuntimeError, match='already has'):
        launcher.module.main()
    assert path.read_text() == '{"existing":true}' and not launcher.submitted
    assert_preserved(launcher)


@pytest.mark.parametrize('name', ['submit.py', 'operate.py', 'continuation.sbatch'])
def test_reviewed_operation_hashes_are_required_before_claim(launcher, name):
    item = launcher
    (item.attempt / name).write_text('# changed after review', encoding='utf-8')
    with pytest.raises(RuntimeError, match='reviewed deployment'):
        item.module.main()
    assert not item.submitted and not (item.attempt / 'submission_claim.json').exists()


@pytest.mark.parametrize('kind, index', [('receipt', 0), ('receipt', 6), ('checkpoint', 0), ('checkpoint', 6), ('original', None)])
def test_diagnosed_evidence_and_original_submission_hashes_are_required(launcher, kind, index):
    item = launcher
    path = item.original_path if kind == 'original' else (item.failed_paths[index] if kind == 'receipt' else item.checkpoints[index])
    path.write_bytes(b'changed')
    with pytest.raises(RuntimeError):
        item.module.main()
    assert not item.submitted and not (item.attempt / 'submission_claim.json').exists()


def test_c1_lineage_rejection_blocks_submission(launcher, monkeypatch):
    def reject():
        raise RuntimeError('c1 immutable lineage differs')
    monkeypatch.setattr(launcher.module, 'c1_lineage', reject)
    with pytest.raises(RuntimeError, match='lineage'):
        launcher.module.main()
    assert not launcher.submitted and not (launcher.attempt / 'submission_claim.json').exists()
    assert_preserved(launcher)


@pytest.mark.parametrize('identifier, field, value', [
    ('38483357', 1, 'FAILED'), ('38483358_0', 1, 'RUNNING'), ('38483358_6', 1, 'RUNNING'), ('38483358_6', 2, '2:0'), ('38483358_9', 2, '2:0'), ('38483358_15', 2, '2:0'),
    ('38483359', 1, 'RUNNING'), ('38483360', 1, 'FAILED'), ('38483360', 3, '16'), ('38483361', 6, '1'),
    ('38489089', 1, 'FAILED'), ('38489091', 1, 'PENDING'),
    ('38489092', 3, '16'), ('38489093', 6, '1'), ('38489093', 2, '1:0'),
])
def test_historical_states_and_unexecuted_c1_cancellations_cannot_be_relabeled(launcher, identifier, field, value):
    launcher.records[identifier][field] = value
    with pytest.raises(RuntimeError):
        launcher.module.main()
    assert not launcher.submitted and not (launcher.attempt / 'submission_claim.json').exists()
    assert_preserved(launcher)


@pytest.mark.parametrize('dependency', ['afterok:999', 'afterany:38483358', '(null)', 'afterok:38483358?afterok:999'])
def test_original_pending_descendants_require_exact_failed_dependency(launcher, dependency):
    launcher.old_queue['38483359'][2] = dependency
    with pytest.raises(RuntimeError):
        launcher.module.main()
    assert not launcher.submitted and not (launcher.attempt / 'submission_claim.json').exists()


def test_original_array_wildcard_afterok_is_recognized(launcher):
    launcher.old_queue['38483359'][2] = 'afterok:38483358_*(unfulfilled)'
    assert launcher.module.main() == 0
    assert_preserved(launcher)


@pytest.mark.parametrize('name', ['archive.claim.json', 'compute_00.json', 'compute_06.claim.json', 'evidence.json', 'accepted.json'])
def test_existing_c2_stage_artifacts_block_submission(launcher, name):
    path = launcher.attempt / name
    path.write_text('{"existing":true}', encoding='utf-8')
    with pytest.raises(RuntimeError, match='Existing stage'):
        launcher.module.main()
    assert path.read_text() == '{"existing":true}' and not launcher.submitted


def test_shared_gate_is_not_overwritten_by_new_submission(launcher):
    gate = launcher.module.ROOT / 'outputs/joint_vaccination_transition/v3_refinement/cells_validation.json'
    gate.write_text('{"existing":true}', encoding='utf-8')
    with pytest.raises(RuntimeError, match='Existing stage'):
        launcher.module.main()
    assert gate.read_text() == '{"existing":true}' and not launcher.submitted


def test_sbatch_error_preserves_partial_receipt_and_claim(launcher, monkeypatch):
    item = launcher; original = item.module.command
    def command(*args):
        if args[0] == 'sbatch' and len(item.submitted) == 2:
            raise RuntimeError('validator submission refused')
        return original(*args)
    monkeypatch.setattr(item.module, 'command', command)
    with pytest.raises(RuntimeError, match='refused'):
        item.module.main()
    result = read_submission(item.attempt)
    assert result['status'] == 'submission_failed' and len(result['jobs']) == 2
    assert not (item.attempt / 'accepted.json').exists()
    assert_preserved(item)


def test_acceptance_error_never_publishes_marker(launcher, monkeypatch):
    item = launcher
    def reject(*args):
        raise RuntimeError('acceptance snapshot failed')
    monkeypatch.setattr(item.module, 'verify_acceptance', reject)
    with pytest.raises(RuntimeError, match='snapshot'):
        item.module.main()
    result = read_submission(item.attempt)
    assert result['status'] == 'submission_failed' and len(result['jobs']) == 5
    assert not item.publications and not (item.attempt / 'accepted.json').exists()
    assert_preserved(item)


@pytest.mark.parametrize('index', [0, 6])
@pytest.mark.parametrize('bad', ['missing_chunk', 'extra_chunk', 'missing_dependency', 'low_cpu', 'low_memory', 'wrong_workdir'])
def test_acceptance_does_not_accept_incomplete_or_weakened_compute(launcher, bad, index):
    item = launcher; m = item.module
    jobs = [{'stage': 'compute', 'id': '102', 'depends_on': ['101'], 'cpus': 32, 'memory_gib': 64}]
    row = [f'102_{index}', 'PENDING', 'Dependency', 'afterok:101', '32', '64G', str(m.ROOT)]
    companion = '|'.join([f'102_{6 if index == 0 else 0}', 'PENDING', 'Dependency', 'afterok:101', '32', '64G', str(m.ROOT)])
    if bad == 'missing_chunk':
        snapshot = companion
    else:
        if bad == 'extra_chunk': row[0] = '102_1'
        if bad == 'missing_dependency': row[3] = '(null)'
        if bad == 'low_cpu': row[4] = '16'
        if bad == 'low_memory': row[5] = '32G'
        if bad == 'wrong_workdir': row[6] = str(m.ROOT / 'outside-workdir')
        snapshot = companion + '\n' + '|'.join(row)
    with pytest.raises(RuntimeError):
        m.verify_acceptance(jobs, snapshot, {})


def test_visible_failed_c1_parent_is_not_ignored(launcher):
    identifier = launcher.module.C1_IDS[1]
    launcher.records[identifier] = [identifier, 'FAILED', '1:0', '32', '64Gn', str(launcher.module.ROOT), '100', '1']
    with pytest.raises(RuntimeError, match='parent failed'):
        launcher.module.main()
    assert not launcher.submitted


@pytest.mark.parametrize('parent', [None, ('RUNNING', '0:0'), ('COMPLETED', '0:0'), ('FAILED', '1:0'), ('RUNNING', '1:0')])
def test_c2_parent_when_visible_must_not_conflict_with_accepted_elements(launcher, parent):
    m = launcher.module
    jobs = [{'stage': 'compute', 'id': '102', 'depends_on': [], 'cpus': 32, 'memory_gib': 64}]
    snapshot = '\n'.join(f'102_{i}|RUNNING|node|(null)|32|64G|{m.ROOT}' for i in (0, 6))
    records = {} if parent is None else {'102': ['102', *parent, '32', '64Gn', str(m.ROOT), '10', '1']}
    if parent is not None and (parent[0] == 'FAILED' or parent[1] != '0:0'):
        with pytest.raises(RuntimeError, match='Visible c2 compute parent'):
            m.verify_acceptance(jobs, snapshot, records)
    else:
        m.verify_acceptance(jobs, snapshot, records)
        assert [row['id'] for row in jobs[0]['accepted_allocations']] == ['102_0', '102_6']
