"""New pair ownership and unchanged finite C repair, with mocked science only."""
from copy import deepcopy
from dataclasses import asdict
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import optimization as opt, rounds, simple_grid as g, repair24 as r, repair_pair as p



def _unchanged(fun, x0, **kwargs):
    fun(x0)
    return SimpleNamespace(x=np.asarray(x0).copy(), success=True, status=0, nit=1, nfev=1, message='mock local')



@pytest.fixture(params=(0,12))
def case(monkeypatch, request):
    state = SimpleNamespace(constant=False, fail=False)
    def init(ev, context, settings, source, budget, stage, fixed=None):
        ev.context, ev.settings, ev.source, ev.stage, ev.budget = context, settings, source, stage, budget
        ev.fixed = None if fixed is None else np.asarray(fixed).copy()
        ev.first, ev.upper, ev.population_weights = np.zeros(8), np.ones(12), np.full(8, .125)
        ev.objective_weights, ev.score_scale = np.ones(8), 8.
        ev.cache, ev.candidates, ev.trace, ev.failures, ev.calls = {}, [], [], [], 0
        ev.numerical_failures, ev.cache_clears = [], 0
    def terminal(context, settings, first, coverage, screening, *, strict):
        assert strict is True
        if state.fail and max(screening) > .95:
            raise RuntimeError('mock strict numerical failure')
        score = .3 if state.constant else float(np.mean(screening ** 2)+np.mean(coverage ** 2))
        return np.full(8, score), np.full(8, score), np.zeros(8)
    def record(ev, candidate=None):
        score, policy, method = candidate
        return {'coverage8': policy[:8].tolist(), 'screening4': policy[8:].tolist(), 'objective_per_capita': score, 'selected_method': method}
    monkeypatch.setattr(opt.StrictStageEvaluation, '__init__', init)
    monkeypatch.setattr(opt, 'joint_terminal', terminal)
    monkeypatch.setattr(opt.JointEvaluation, 'record', record)
    monkeypatch.setattr(opt, 'validate_method', lambda *a: {'maximum_replay_error': 0., 'maximum_equation_residual': 0.})
    monkeypatch.setattr(opt, '_structural_starts', lambda ev, incumbent, neighbors, seed: [incumbent, *neighbors])
    monkeypatch.setattr(opt, 'minimize', _unchanged)
    monkeypatch.setattr(opt, 'differential_evolution', lambda fun, bounds, **kw: SimpleNamespace(x=np.full(len(bounds), .2), success=False, nit=1, nfev=1, message='mock DE'))
    source = {'row_id': 'source', 'chunk_index': request.param, 'total_index': 50, 'first8': [0.]*8, 'objective': 'cumulative_infections', 'buffer_policy4': [.5]*4}
    fixed = np.full(8, .1)
    cell = {'budget_index': 50, 'vaccine_budget': .5, 'vaccine_only': {'coverage8': fixed.tolist(), 'screening4': [0.]*4}, 'sequential': {'coverage8': fixed.tolist(), 'screening4': [.7]*4}}
    old_limits = opt.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1)
    limits = opt.SearchLimits(**{**asdict(old_limits), 'local_maxiter': 800})
    initial = opt.solve_stage(None, None, source, cell, [], 'C', 10, old_limits, fixed)
    original = {'budget_index': 50, 'kind': 'numerical', 'initial': initial, 'rounds': [], 'policy': initial['policy']}
    return SimpleNamespace(source=source, cell=cell, fixed=fixed, old_limits=old_limits, limits=limits, original=original, state=state)



def view(case, policy=None, values=(.3, .4, .5, .6), name='epoch'):
    incumbent = opt.policy_vector(case.original['policy'] if policy is None else policy)
    def item(coordinate, policy):
        return {'coordinate': coordinate, 'policy': policy.tolist(), 'policy_sha256': opt.array_sha256(policy)}
    return {'stage': 'C', 'epoch_id': name, 'grid_sha256': 'a'*64, 'neighbor_scope': 'full_grid',
            'target': item([case.source['chunk_index'], 50, 50], incumbent), 'neighbors': [item([case.source['chunk_index'], i, b], np.r_[np.full(8, .9), np.full(4, x)]) for (i, b), x in zip(((49, 50), (51, 50), (50, 49), (50, 51)), values)]}



def repair(case, prior=(), epoch=None):
    epoch = view(case, prior[-1]['policy'] if prior else None) if epoch is None else epoch
    return r.repair_cell(None, None, case.source, case.cell, case.original, list(prior), epoch, case.old_limits, case.limits, case.fixed)



def audit(case, repairs, epoch=None):
    epoch = view(case, repairs[-1]['policy'], name='final') if epoch is None else epoch
    return r.audit_cell(None, None, case.source, case.cell, case.original, repairs, epoch, case.old_limits, case.limits, case.fixed)



def test_two_passes_keep_B_and_replay_all_candidates(case):
    original = deepcopy(case.original)
    first = repair(case)
    second = repair(case, [first])
    result = audit(case, [first, second])
    g.passed(result, audit=True)
    assert case.original == original
    assert first['search_limits']['local_maxiter'] == 800
    assert first['policy'] == original['policy']  # exact tie retains full record
    assert all(p[:8] == case.fixed.tolist() for p in first['starts'])
    assert result['candidate_adopted'] is False and result['fresh_evaluator'] is True
    assert result['history_candidates_expected'] == len(case.original['initial']['candidates'])+len(first['candidates'])+len(second['candidates'])
    ev = opt.StrictStageEvaluation(None, None, case.source, .5, 'C', case.fixed)
    r._verify_saved_audit(ev, case.source, case.cell, case.original, [first, second], view(case, second['policy'], name='final'), case.old_limits, case.limits, result)



def test_endpoint_aware_search_improves_without_adopting_audit_discovery(case, monkeypatch):
    # Only the old DE endpoint starts this mock improvement; old failed audits
    # are not arguments of repair_cell and cannot supply a candidate.
    def improve(fun, x0, **kwargs):
        end = np.full(4, .1) if np.array_equal(x0, np.full(4, .2)) else np.asarray(x0)
        fun(end)
        return SimpleNamespace(x=end, success=True, status=0, nit=1, nfev=1, message='mock endpoint repair')
    monkeypatch.setattr(opt, 'minimize', improve)
    first = repair(case)
    assert first['scaled_improvement'] > 0
    assert first['policy']['screening4'] == [.1]*4
    second = repair(case, [first])
    assert audit(case, [first, second])['error_count'] == 0



def test_failed_fresh_audit_keeps_search_unchanged(case, monkeypatch):
    first = repair(case)
    second = repair(case, [first])
    before = deepcopy([first, second])
    def discover(fun, x0, **kwargs):
        end = np.zeros(4)
        fun(end)
        return SimpleNamespace(x=end, success=True, status=0, nit=1, nfev=1, message='mock audit discovery')
    monkeypatch.setattr(opt, 'minimize', discover)
    result = audit(case, [first, second])
    assert result['status'] == 'failed' and result['scaled_gap'] > 1e-6
    assert result['candidate_adopted'] is False and [first, second] == before
    with pytest.raises(ValueError):
        g.passed(result, audit=True)



def test_no_third_pass_and_no_early_audit(case):
    first, = [repair(case)]
    with pytest.raises(opt.StageExecutionError, match='both complete'):
        audit(case, [first])
    second = repair(case, [first])
    with pytest.raises(opt.StageExecutionError, match='exhausted'):
        repair(case, [first, second])



def _accepted(policy, **extra):
    return {'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'warnings': ['finite_search_does_not_certify_global_optimality'],
            'numerical_evaluation_failure_count': 0, 'numerical_failures': [], 'global_optimality_certified': False, 'secondary_selection_applied': False, 'policy': policy, **extra}



@pytest.fixture(params=(0,12))
def files(tmp_path, monkeypatch, request):
    chunk = request.param
    monkeypatch.setattr(g, 'ROOT', tmp_path)
    monkeypatch.setattr(g, 'SIDE', 3)
    monkeypatch.setattr(g, 'source_context', lambda *a: (None, None))
    monkeypatch.setattr(p, 'source_context', lambda *a: (None, None))
    base = {'version': 'v2_restart', 'seed': 7, 'search': asdict(opt.SearchLimits()), 'config_sha256': '1'*64, 'manifest_sha256': '2'*64,
            'output_root': 'outputs/sequential_vaccination_transition/v2_restart'}
    cfg = {'version': p.VERSION, 'chunk_index': chunk, 'repair_rounds': 2, 'search': {**base['search'], 'local_maxiter': 800},
           'config_sha256': '3'*64, 'manifest_sha256': '4'*64, 'output_root': 'outputs/sequential_vaccination_transition/'+p.VERSION,
           'log_root': 'logs/sequential_vaccination_transition/'+p.VERSION}
    rows = {(chunk, i): {'row_id': f'r{i}', 'chunk_index': chunk, 'total_index': i, 'profile': 'v7', 'r0': 2.} for i in range(3)}
    sources = SimpleNamespace(rows=rows, row_digests={f'r{i}': str(i)*64 for i in range(3)}, manifest={'seed_row_digests': {}}, identity={'accepted': True})
    seed_policy = {'coverage8': [0.]*8, 'screening4': [0.]*4}
    source_cells = [{'budget_index': b, 'vaccine_budget': b/100, 'vaccine_only': deepcopy(seed_policy), 'sequential': deepcopy(seed_policy)} for b in range(3)]
    monkeypatch.setattr(g.src, 'load_row', lambda *a: {'cells': deepcopy(source_cells)})
    def certificate(context, settings, source, cell, stage, fixed=None):
        p = {'coverage8': [0.]*8, 'screening4': [0.]*4}
        return _accepted(p, **opt._identity(source, cell, stage, fixed), final_strict_scaled_score=.1)
    state = SimpleNamespace(fail_original_C=True, events=[])
    def cert_audit(context, settings, source, cell, cert, fixed=None):
        state.events.append(cert['stage'])
        if cert['stage'] == 'C' and state.fail_original_C:
            return {**cert, 'status': 'failed', 'error_count': 1, 'errors': ['mock original C failure']}
        return _accepted(cert['policy'], **opt._identity(source, cell, cert['stage'], fixed), final_strict_scaled_score=.1,
                         certificate_sha256=g.json_sha256(cert), fresh_certificate_proof=True, expected_distinct_starts=0, attempted_distinct_starts=0,
                         scaled_gap=0., direct_reuse_scaled_gap=0., candidate_adopted=False)
    monkeypatch.setattr(g.certificates, 'try_certificate', certificate)
    monkeypatch.setattr(g.certificates, 'validate_certificate', cert_audit)
    with pytest.raises(opt.StageExecutionError):
        g.run_combination(base, sources, chunk, base['output_root'])
    cfg['base_failure_record'] = r.pin(g.owned(base['output_root']) / f'chunks/chunk_{chunk:02d}/failed.json')
    state.fail_original_C = False
    original_files = {p: p.read_bytes() for p in g.owned(base['output_root']).rglob('*') if p.is_file()}
    return SimpleNamespace(chunk=chunk, config=cfg, base=base, sources=sources, state=state, original_files=original_files)



def test_adopt_compute_verify_preserve_original_bytes_and_B(files):
    adoption = p.adopt(files.config, files.base, files.sources)
    assert p.adopt(files.config, files.base, files.sources) == adoption
    files.state.events.clear()
    chunk = p.compute(files.config, files.base, files.sources)
    checked = p.verify_repair(files.config, files.base, files.sources)
    assert checked['record'] == chunk and checked['cell_count'] == 9
    assert files.state.events == ['C']*9  # B never recomputed or re-audited
    receipt = checked['receipt']
    assert receipt['B_validation']['path'].startswith(files.base['output_root'])
    assert len(receipt['final_rows']) == 3
    for path, raw in files.original_files.items():
        assert path.read_bytes() == raw
    assert p.compute(files.config, files.base, files.sources) == chunk
    assert files.state.events == ['C']*9



def test_partial_repair_is_not_automatically_resumed(files):
    p.adopt(files.config, files.base, files.sources)
    root = g.owned(files.config['output_root']) / f'chunks/chunk_{files.chunk:02d}'
    g.write_json(root / 'started.json', {'partial': True})
    with pytest.raises(FileExistsError, match='automatic retry'):
        p.compute(files.config, files.base, files.sources)



@pytest.mark.parametrize('key,value', [('repair_rounds', 3), ('chunk_index', 24), ('chunk_index', True), ('version', 'v2_restart_repair24_r1'), ('output_root', 'outputs/wrong'), ('log_root', 'logs/wrong')])
def test_config_scope_rejects_expansion(files, key, value):
    with pytest.raises(ValueError):
        p.adopt({**files.config, key: value}, files.base, files.sources)



def test_tolerance_must_match_original(files):
    cfg = deepcopy(files.config)
    cfg['search']['local_eps'] = 1e-8
    with pytest.raises(ValueError, match='only local_maxiter'):
        p.adopt(cfg, files.base, files.sources)



def test_source_history_corruption_rejected_before_repair(files):
    original_root = g.owned(files.base['output_root']) / f'chunks/chunk_{files.chunk:02d}'
    epoch = g.read_record(r.pin(original_root / 'C/epoch_4.json'))
    g.owned(epoch['rows'][0]['path']).write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='hash or byte'):
        p.adopt(files.config, files.base, files.sources)



def test_adoption_cannot_relabel_original_binding(files):
    base = {**files.base, 'manifest_sha256': 'f'*64}
    with pytest.raises(ValueError, match='failure lineage'):
        p.adopt(files.config, base, files.sources)



def test_new_audit_failure_preserves_evidence_without_chunk(files):
    p.adopt(files.config, files.base, files.sources)
    files.state.events.clear()
    files.state.fail_original_C = True
    with pytest.raises(opt.StageExecutionError):
        p.compute(files.config, files.base, files.sources)
    root = g.owned(files.config['output_root']) / f'chunks/chunk_{files.chunk:02d}'
    assert (root / 'failed.json').exists() and not (root / 'chunk.json').exists()
    assert (root / 'C/audit/row_000.failed.json.gz').exists()
    assert (root / 'C/epoch_1.json').exists()
    assert all(path.read_bytes() == raw for path, raw in files.original_files.items())

    assert files.state.events == ['C']  # one worker stops before dispatching another row



def test_saved_epoch_corruption_invalidates_completed_repair(files):
    p.adopt(files.config, files.base, files.sources)
    chunk = g.read_record(p.compute(files.config, files.base, files.sources))
    final_epoch = g.read_record(chunk['C_validation'])['final_epoch']
    g.owned(g.read_record(final_epoch)['rows'][0]['path']).write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='hash or byte'):
        p.verify_repair(files.config, files.base, files.sources)



def test_other_chunk_failure_pin_is_rejected(files):
    other = 12 if files.chunk == 0 else 0
    config = deepcopy(files.config)
    config['base_failure_record']['path'] = files.base['output_root']+f'/chunks/chunk_{other:02d}/failed.json'
    with pytest.raises(ValueError, match='failure pin'):
        p.adopt(config, files.base, files.sources)


def test_missing_source_row_is_rejected(files):
    del files.sources.rows[(files.chunk, 1)]
    with pytest.raises(ValueError, match='source coverage'):
        p.adopt(files.config, files.base, files.sources)


def test_pair_module_keeps_legacy_chunk_global_unchanged(files):
    assert r.CHUNK == 24
    p.adopt(files.config, files.base, files.sources)
    record = g.read_record(p.compute(files.config, files.base, files.sources))
    assert record['binding']['chunk_index'] == files.chunk
    assert record['C_validation']['path'].startswith(files.config['output_root']+f'/chunks/chunk_{files.chunk:02d}/')
    assert r.CHUNK == 24

