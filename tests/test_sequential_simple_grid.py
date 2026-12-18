"""Software-only checks for the restart runner; all scientific calls are mocked."""
from dataclasses import asdict
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import simple_grid as grid


def accepted(policy=None, **extra):
    return {'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'warnings': ['finite_search_does_not_certify_global_optimality'],
            'numerical_evaluation_failure_count': 0, 'numerical_failures': [], 'global_optimality_certified': False, 'secondary_selection_applied': False,
            'policy': policy, **extra}


def policy(coverage=None, screening=None):
    return {'coverage8': [0.0] * 8 if coverage is None else list(coverage), 'screening4': [0.0] * 4 if screening is None else list(screening), 'objective_per_capita': 0.1}


@pytest.fixture
def mocked_run(monkeypatch, tmp_path):
    monkeypatch.setattr(grid, 'ROOT', tmp_path)
    monkeypatch.setattr(grid, 'SIDE', 3)
    config = {'version': 'v2_restart', 'seed': 7, 'search': asdict(grid.opt.SearchLimits()), 'config_sha256': '1' * 64, 'manifest_sha256': '2' * 64}
    descriptors = {(0, i): {'row_id': f'row{i}', 'chunk_index': 0, 'total_index': i, 'profile': 'v5', 'r0': 2.0} for i in range(3)}
    sources = SimpleNamespace(rows=descriptors, row_digests={f'row{i}': str(i) * 64 for i in range(3)}, manifest={'seed_row_digests': {}}, identity={'source_binding': {'accepted': True}})
    rows = {i: {'cells': [{'budget_index': b, 'vaccine_budget': b / 100, 'vaccine_only': policy(), 'sequential': policy()} for b in range(3)]} for i in range(3)}
    events = []
    monkeypatch.setattr(grid.src, 'load_row', lambda sources, source: rows[source['total_index']])
    monkeypatch.setattr(grid, 'source_context', lambda *args: (None, None))
    monkeypatch.setattr(grid.certificates, 'try_certificate', lambda *args: None)

    def solve(context, settings, source, cell, donors, stage, seed, limits, fixed=None):
        events.append((stage, 'solve', source['total_index'], cell['budget_index']))
        vaccination = [cell['vaccine_budget']] * 8 if fixed is None else fixed
        result = policy(vaccination, [0.0] * 4 if stage == 'B' else [0.2] * 4)
        return accepted(result, **grid.opt._identity(source, cell, stage, fixed), search_starts_expected=2, search_starts_attempted=2, final_strict_scaled_score=0.1)

    def local(context, settings, source, cell, initial, prior, view, phase, index, limits, fixed=None):
        events.append((initial['stage'], phase, source['total_index'], cell['budget_index']))
        return accepted(initial['policy'], **grid.opt._identity(source, cell, initial['stage'], fixed), phase=phase, round_index=index, scaled_improvement=0.0,
                        final_strict_scaled_score=0.1, epoch_sha256=grid.json_sha256(view),
                        expected_distinct_starts=2, attempted_distinct_starts=2)

    def rescue(context, settings, source, cell, initial, prior, view, seed, limits, fixed=None):
        result = local(context, settings, source, cell, initial, prior, view, 'rescue', 0, limits, fixed)
        result['seed'] = seed
        return result

    def audit(context, settings, source, cell, initial, prior, view, limits, fixed=None):
        events.append((initial['stage'], 'audit', source['total_index'], cell['budget_index']))
        return accepted(None, **grid.opt._identity(source, cell, initial['stage'], fixed), expected_distinct_starts=3, attempted_distinct_starts=3,
                        scaled_gap=0.0, direct_reuse_scaled_gap=0.0, candidate_adopted=False, history_candidates_expected=7, history_candidates_replayed=7,
                        initial_search_sha256=grid.json_sha256(initial), round_sha256=[grid.json_sha256(item) for item in prior], final_epoch=view,
                        final_epoch_sha256=grid.json_sha256(view), search_epoch_sha256=[item['epoch_sha256'] for item in prior], fresh_evaluator=True, final_strict_scaled_score=0.1)

    monkeypatch.setattr(grid.opt, 'solve_stage', solve)
    monkeypatch.setattr(grid.rounds, 'local_round', local)
    monkeypatch.setattr(grid.rounds, 'rescue_round', rescue)
    monkeypatch.setattr(grid.rounds, 'audit_final', audit)
    monkeypatch.setattr(grid, '_direct_gap', lambda context, settings, source, cell, *args: 2e-6 if source['total_index'] == 1 and cell['budget_index'] == 1 else 0.0)
    output = tmp_path / 'outputs/sequential_vaccination_transition/v2_restart'
    return config, sources, output, events


def test_complete_stage_order_fixed_B_rescue_and_hash_validation(mocked_run):
    config, sources, output, events = mocked_run
    record = grid.run_combination(config, sources, 0, output)
    checked = grid.verify_combination(config, sources, 0, output)
    assert checked['record'] == record
    assert checked['numerical_replay_performed'] is False
    assert max(i for i, e in enumerate(events) if e[0] == 'B') < min(i for i, e in enumerate(events) if e[0] == 'C')
    assert sum(e[1] == 'rescue' for e in events) == 10  # center and four orthogonal neighbors, B and C
    receipt = checked['receipt']
    assert len(receipt['final_rows']) == 3
    for row_record in receipt['final_rows']:
        row = grid.read_record(row_record)
        assert row['binding']['manifest_sha256'] == config['manifest_sha256']
        for cell in row['cells']:
            assert cell['vaccine_only']['coverage8'] == cell['sequential']['coverage8']
            assert cell['vaccine_only']['screening4'] == [0.0] * 4
            assert cell['B_audit']['warnings'] == ['finite_search_does_not_certify_global_optimality']


def test_failed_independent_B_audit_stops_C_and_retains_offending_result(mocked_run, monkeypatch):
    config, sources, output, events = mocked_run
    original = grid.rounds.audit_final

    def failed(*args, **kwargs):
        result = original(*args, **kwargs)
        result.update(status='failed', error_count=1, errors=['audit_gap'], scaled_gap=2e-6)
        return result

    monkeypatch.setattr(grid.rounds, 'audit_final', failed)
    with pytest.raises(grid.opt.StageExecutionError):
        grid.run_combination(config, sources, 0, output)
    assert not any(e[0] == 'C' for e in events)
    failure = json.loads((output / 'chunks/chunk_00/failed.json').read_text())
    row_failure = grid.read_record(failure['diagnostic']['failure'])
    assert row_failure['diagnostic']['offending_result']['errors'] == ['audit_gap']
    assert not (output / 'chunks/chunk_00/frozen_B.json.gz').exists()
    assert not (output / 'chunks/chunk_00/chunk.json').exists()


def test_source_or_manifest_change_rejects_saved_run(mocked_run):
    config, sources, output, _ = mocked_run
    grid.run_combination(config, sources, 0, output)
    with pytest.raises(ValueError, match='acceptance or coverage'):
        grid.verify_combination({**config, 'manifest_sha256': '3' * 64}, sources, 0, output)


def test_saved_detailed_row_corruption_is_not_hidden_by_compact_results(mocked_run):
    config, sources, output, _ = mocked_run
    record = grid.run_combination(config, sources, 0, output)
    receipt = grid.read_record(record)
    detailed = grid.read_record(grid.read_record(receipt['B_validation'])['epochs'][0])['rows'][0]
    (grid.ROOT / detailed['path']).write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='artifact hash'):
        grid.verify_combination(config, sources, 0, output)


def test_repeated_call_preserves_existing_results(mocked_run):
    config, sources, output, events = mocked_run
    record = grid.run_combination(config, sources, 0, output)
    original = (grid.ROOT / record['path']).read_bytes()
    original_events = list(events)
    assert grid.run_combination(config, sources, 0, output) == record
    assert events == original_events
    assert (grid.ROOT / record['path']).read_bytes() == original


def test_repeated_call_rejects_corrupted_complete_result(mocked_run):
    config, sources, output, events = mocked_run
    record = grid.run_combination(config, sources, 0, output)
    receipt = grid.read_record(record)
    original_events = list(events)
    (grid.ROOT / receipt['final_rows'][0]['path']).write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='artifact hash'):
        grid.run_combination(config, sources, 0, output)
    assert events == original_events


def test_partial_run_is_not_automatically_retried(mocked_run):
    config, sources, output, events = mocked_run
    grid.write_json(output / 'chunks/chunk_00/started.json', {'partial': True})
    with pytest.raises(FileExistsError, match='automatic retry'):
        grid.run_combination(config, sources, 0, output)
    assert events == []


def test_same_cell_stale_audit_history_is_rejected(mocked_run, monkeypatch):
    config, sources, output, _ = mocked_run
    grid.run_combination(config, sources, 0, output)
    original = grid.read_record

    def stale(record):
        value = original(record)
        if record['path'].endswith('/B/audit/row_000.json.gz'):
            value['cells'][0]['result']['initial_search_sha256'] = 'f' * 64
        return value

    monkeypatch.setattr(grid, 'read_record', stale)
    with pytest.raises(ValueError, match='exact final history'):
        grid.verify_combination(config, sources, 0, output)


def test_rescue_selection_must_explain_saved_rescue_rounds(mocked_run, monkeypatch):
    config, sources, output, _ = mocked_run
    grid.run_combination(config, sources, 0, output)
    original = grid.read_record

    def incomplete(record):
        value = original(record)
        if record['path'].endswith('/B/rescue_selection.json.gz'):
            value['selected'] = []
        return value

    monkeypatch.setattr(grid, 'read_record', incomplete)
    with pytest.raises(ValueError, match='omits or adds'):
        grid.verify_combination(config, sources, 0, output)


@pytest.mark.parametrize('mutation', [
    {'expected_distinct_starts': 4, 'attempted_distinct_starts': 3},
    {'numerical_evaluation_failure_count': 1},
    {'scaled_gap': 1.1e-6},
    {'direct_reuse_scaled_gap': float('nan')},
    {'candidate_adopted': True},
    {'global_optimality_certified': True},
])
def test_hard_gates_reject_missing_work_and_unsupported_claims(mutation):
    value = accepted(expected_distinct_starts=3, attempted_distinct_starts=3, scaled_gap=0.0, direct_reuse_scaled_gap=0.0, candidate_adopted=False)
    value.update(mutation)
    with pytest.raises(ValueError):
        grid.passed(value, audit=True)


def test_path_protection_and_version_isolation(mocked_run):
    config, sources, output, _ = mocked_run
    with pytest.raises(ValueError, match='protected'):
        grid.write_json(grid.ROOT / 'AnalysisData/forbidden.json', {})
    with pytest.raises(ValueError, match='escapes'):
        grid.write_json(grid.ROOT.parent / 'forbidden.json', {})
    with pytest.raises(ValueError, match='own version'):
        grid.run_combination({**config, 'version': 'v1'}, sources, 0, output)
    with pytest.raises(ValueError, match='exactly match'):
        grid.run_combination(config, sources, 0, output.parent / 'v1')


def test_nonfinite_publication_preserves_no_fake_result(mocked_run):
    _, _, output, _ = mocked_run
    path = output / 'invalid.json'
    with pytest.raises(ValueError):
        grid.write_json(path, {'score': float('nan')})
    assert not path.exists()
