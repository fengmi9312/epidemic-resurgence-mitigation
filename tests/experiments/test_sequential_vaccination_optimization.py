"""Mock contracts for strict, isolated B/C search and independent audits."""
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import optimization as opt


@pytest.fixture
def model(monkeypatch):
    instances, terminal_calls = [], []
    def initialize(self, context, settings, source, budget, search):
        self.context, self.settings, self.source, self.budget = context, settings, source, budget
        self.first = np.zeros(8)
        self.upper, self.population_weights = np.ones(12), np.full(8, .125)
        self.objective_weights, self.score_scale = np.ones(8), 8.0
        self.cache, self.candidates, self.trace, self.failures, self.calls = {}, [], [], [], 0
        instances.append(self)
    state = SimpleNamespace(score=lambda v, n: float(np.sum(v * v) + np.sum(n * n)) / 12, failure=False)
    def terminal(context, settings, first, coverage, screening, *, strict=False):
        assert strict is True
        terminal_calls.append((coverage.copy(), screening.copy()))
        if state.failure and np.max(screening) > .9:
            raise RuntimeError("mock strict terminal failure")
        value = state.score(coverage, screening)
        return np.full(8, value), np.full(8, value), np.zeros(8)
    def record(self, candidate=None):
        score, policy, method = candidate
        actual = self.evaluate(policy, strict=True)[0]
        assert actual == score
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "objective_per_capita": actual, "selected_method": method}
    monkeypatch.setattr(opt.JointEvaluation, "__init__", initialize)
    monkeypatch.setattr(opt.JointEvaluation, "record", record)
    monkeypatch.setattr(opt, "joint_terminal", terminal)
    monkeypatch.setattr(opt, "validate_method", lambda *args: {"maximum_replay_error": 0.0, "maximum_equation_residual": 0.0})
    monkeypatch.setattr(opt, "vaccine_starts", lambda ev, rng: [np.zeros(8), np.full(8, .2)])
    def screening(ev, fixed, incumbent):
        ev.retain(np.r_[fixed, np.zeros(4)], "zero_transition")
        ev.retain(np.r_[fixed, np.full(4, .3)], "structural_ray")
    monkeypatch.setattr(opt, "screening_candidates", screening)
    monkeypatch.setattr(opt, "minimize", unchanged_local)
    monkeypatch.setattr(opt, "differential_evolution", lambda fun, bounds, **kw: SimpleNamespace(x=np.full(len(bounds), .1), success=False, nit=1, nfev=1, message="finite DE limit"))
    source = {"row_id": "test_i074", "chunk_index": 12, "total_index": 74, "first8": [0.0] * 8, "objective": "cumulative_infections", "buffer_policy4": [0.2] * 4}
    cell = {"budget_index": 50, "vaccine_budget": .5, "vaccine_only": {"coverage8": [.4] * 8, "screening4": [0.0] * 4},
            "sequential": {"coverage8": [.4] * 8, "screening4": [.4] * 4}}
    return SimpleNamespace(instances=instances, calls=terminal_calls, state=state, source=source, cell=cell, limits=opt.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1), fixed=np.full(8, .4))


def unchanged_local(fun, x0, **kwargs):
    fun(x0)
    return SimpleNamespace(x=np.asarray(x0).copy(), success=True, status=0, nit=1, nfev=1, message="mock local endpoint")


def solve(model, stage="C", neighbors=()):
    return opt.solve_stage(None, None, model.source, model.cell, list(neighbors), stage, 12, model.limits, fixed=model.fixed if stage == "C" else None)


def audit(model, result, neighbors=(), **kwargs):
    return opt.audit_stage(None, None, model.source, model.cell, result, list(neighbors), model.limits, fixed=model.fixed if result["stage"] == "C" else None, **kwargs)


def test_stages_are_strict_and_fixed_bytes_are_never_projected(model):
    model.fixed = np.full(8, np.nextafter(.5, 1.0))
    c = solve(model)
    assert c["error_count"] == 0 and c["independent_audit_performed"] is False
    assert all(opt.array_sha256(v) == opt.array_sha256(model.fixed) for v, _ in model.calls)
    assert all(opt.array_sha256(p["policy"][:8]) == opt.array_sha256(model.fixed) for p in c["candidates"])
    model.calls.clear()
    b = solve(model, "B")
    assert b["fixed_coverage_sha256"] is None
    assert all(np.all(n == 0) for _, n in model.calls)
    with pytest.raises(opt.StageExecutionError, match="stage must"):
        solve(model, "A")


def test_all_neighbors_are_repaired_and_no_exact_tie_changes_incumbent(model):
    model.state.score = lambda v, n: .25
    neighbors = [np.r_[np.full(8, .9), np.full(4, x)] for x in (.5, .6, .7, .8)]
    result = solve(model, neighbors=neighbors)
    assert result["policy"]["screening4"] == [.4] * 4
    assert result["search_starts_expected"] == result["search_starts_attempted"] == 8
    assert all(p[:8] == model.fixed.tolist() for p in result["search_starts"])
    checked = audit(model, result, neighbors)
    assert checked["error_count"] == 0
    assert checked["expected_distinct_starts"] == checked["attempted_distinct_starts"] == 6
    assert checked["history_candidates_expected"] == checked["history_candidates_replayed"]
    assert checked["candidate_adopted"] is False
    assert "one_or_more_optimizers_did_not_report_success" in checked["warnings"]


def test_DE_repeats_have_frozen_shared_seed_pool_and_separate_random_parts(model, monkeypatch):
    pools = []
    def de(fun, bounds, **kw):
        pools.append(kw["init"].copy())
        return SimpleNamespace(x=np.full(4, .01 if len(pools) == 1 else .9), success=True, nit=1, nfev=1, message="repeat")
    monkeypatch.setattr(opt, "differential_evolution", de)
    result = solve(model)
    assert np.array_equal(pools[0][:4], pools[1][:4])
    assert not np.array_equal(pools[0][4:], pools[1][4:])
    assert result["DE_repeats"][0]["seed"] != result["DE_repeats"][1]["seed"]
    assert result["DE_repeats"][0]["initial_population"] == pools[0].tolist()
    assert "independent_DE_repeat_disagreement" in result["warnings"]


def test_duplicate_history_does_not_occupy_multiple_DE_seed_slots(model):
    result = solve(model)
    # Structural, direct and local-endpoint copies remain in the auditable
    # history, but must not crowd distinct policies out of the DE seed prefix.
    zero_candidates = [c for c in result["candidates"] if c["policy"][8:] == [0.0] * 4]
    assert len(zero_candidates) >= 3
    pools = [np.asarray(r["initial_population"]) for r in result["DE_repeats"]]
    assert np.array_equal(pools[0][:4], pools[1][:4])
    for i in range(4):
        for j in range(i):
            assert np.max(np.abs(pools[0][i] - pools[0][j])) >= model.limits.distinct_start_tolerance
    assert audit(model, result)["error_count"] == 0


def test_independent_audit_is_fresh_and_all_history_is_explicitly_larger(model):
    result = solve(model)
    before = len(model.calls)
    checked = audit(model, result)
    assert len(model.instances) == 2 and len(model.calls) > before
    assert model.instances[0] is not model.instances[1] and not model.instances[0].cache
    full = audit(model, result, all_history=True)
    assert full["expected_distinct_starts"] > checked["expected_distinct_starts"]
    assert checked["history_replay"] == full["history_replay"]
    assert set(checked["timings"]) == {"setup_and_binding", "search_contract_reconstruction", "history_replay", "direct_reuse", "local_reoptimization", "final_policy_validation"}
    assert set(result["timings"]) == {"setup_and_baseline_replay", "structural_starts", "local_search", "DE_search_and_polish", "final_policy_validation"}


def test_audit_discovery_fails_without_adopting_policy(model, monkeypatch):
    model.state.score = lambda v, n: float(np.sum((n - .15) ** 2))
    result = solve(model)
    preserved = deepcopy(result)
    def improving(fun, x0, **kw):
        x = np.full(4, .15)
        fun(x)
        return SimpleNamespace(x=x, success=True, status=0, nit=1, nfev=1, message="audit improvement")
    monkeypatch.setattr(opt, "minimize", improving)
    checked = audit(model, result)
    assert checked["status"] == "failed" and checked["scaled_gap"] > 1e-6
    assert checked["candidate_adopted"] is False and result == preserved


@pytest.mark.parametrize("tamper", ["fixed", "coverage", "score", "history_stage", "warnings", "scope"])
def test_audit_rejects_identity_coverage_and_history_corruption(model, tamper):
    result = solve(model)
    if tamper == "fixed":
        result["fixed_coverage_sha256"] = "changed"
    elif tamper == "coverage":
        result["search_starts_attempted"] -= 1
    elif tamper == "score":
        result["candidates"][0]["strict_scaled_score"] += .1
    elif tamper == "warnings":
        result["warnings"] = ["finite_search_does_not_certify_global_optimality"]
    elif tamper == "scope":
        result["global_optimality_certified"] = True
    else:
        result["candidates"][0]["policy"][0] = 0.0
    with pytest.raises(opt.StageExecutionError):
        audit(model, result)


def test_numerical_failures_cannot_be_hidden_by_optimizer_penalty(model, monkeypatch):
    model.state.failure = True
    def local(fun, x0, **kw):
        fun(np.full(len(x0), .99))
        return unchanged_local(fun, x0, **kw)
    monkeypatch.setattr(opt, "minimize", local)
    result = solve(model)
    assert result["status"] == "failed" and result["numerical_evaluation_failure_count"] > 0
    assert "numerical_evaluation_failures" in result["errors"]
    with pytest.raises(opt.StageExecutionError, match="hard gates"):
        audit(model, result)


def test_invalid_limits_and_nonfinite_endpoints_fail_with_diagnostics(model, monkeypatch):
    with pytest.raises(ValueError):
        opt.SearchLimits(acceptance_scaled_tolerance=1e-4)
    with pytest.raises(ValueError):
        opt.SearchLimits(de_repeats=1)
    monkeypatch.setattr(opt, "minimize", lambda *args, **kw: SimpleNamespace(x=np.full(4, np.nan)))
    with pytest.raises(opt.StageExecutionError) as error:
        solve(model)
    assert error.value.diagnostic["candidates"]
    assert error.value.diagnostic["numerical_failures"][0]["policy"][8:] == [None] * 4
