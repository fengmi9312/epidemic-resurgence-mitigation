"""Finite-round lineage, stage isolation and final-audit contracts."""
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import optimization as opt
from experiments.sequential_vaccination_transition import rounds as rnd


@pytest.fixture
def case(monkeypatch):
    state = SimpleNamespace(de_value=.2, constant=False, fail=False)
    def init(ev, context, settings, source, budget, stage, fixed=None):
        ev.context, ev.settings, ev.source, ev.stage, ev.budget = context, settings, source, stage, budget
        ev.fixed = np.asarray(fixed).copy() if fixed is not None else None
        ev.first, ev.upper, ev.population_weights = np.zeros(8), np.ones(12), np.full(8, .125)
        ev.objective_weights, ev.score_scale = np.ones(8), 8.
        ev.cache, ev.candidates, ev.trace, ev.failures, ev.calls = {}, [], [], [], 0
        ev.numerical_failures, ev.cache_clears = [], 0
    def terminal(context, settings, first, coverage, screening, *, strict):
        assert strict is True
        if state.fail and max(screening) > .95:
            raise RuntimeError("strict evaluation failure")
        score = .3 if state.constant else float(np.mean(screening ** 2) + np.mean(coverage ** 2))
        return np.full(8, score), np.full(8, score), np.zeros(8)
    def record(ev, candidate=None):
        score, policy, label = candidate
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "objective_per_capita": score, "selected_method": label}
    monkeypatch.setattr(opt.StrictStageEvaluation, "__init__", init)
    monkeypatch.setattr(opt, "joint_terminal", terminal)
    monkeypatch.setattr(opt.JointEvaluation, "record", record)
    monkeypatch.setattr(opt, "validate_method", lambda *a: {"maximum_replay_error": 0., "maximum_equation_residual": 0.})
    monkeypatch.setattr(opt, "_structural_starts", lambda ev, incumbent, neighbors, seed: [incumbent, *neighbors])
    monkeypatch.setattr(opt, "minimize", unchanged)
    monkeypatch.setattr(opt, "differential_evolution", lambda fun, bounds, **kw: SimpleNamespace(x=np.full(len(bounds), state.de_value), success=False, nit=1, nfev=1, message="finite DE limit"))
    source = {"row_id": "source", "chunk_index": 12, "total_index": 50, "first8": [0.] * 8, "objective": "cumulative_infections", "buffer_policy4": [.5] * 4}
    fixed = np.full(8, .1)
    cell = {"budget_index": 50, "vaccine_budget": .5, "vaccine_only": {"coverage8": fixed.tolist(), "screening4": [0.] * 4}, "sequential": {"coverage8": fixed.tolist(), "screening4": [.7] * 4}}
    limits = opt.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1)
    neighbors = [np.r_[fixed, np.full(4, value)] for value in (.5, .6, .7, .8)]
    initial = opt.solve_stage(None, None, source, cell, neighbors, "C", 10, limits, fixed)
    return SimpleNamespace(source=source, cell=cell, fixed=fixed, limits=limits, initial=initial, state=state)


def unchanged(fun, x0, **kwargs):
    fun(x0)
    return SimpleNamespace(x=np.asarray(x0).copy(), success=True, status=0, nit=1, nfev=1, message="bounded local")


def epoch(case, policy=None, values=(.15, .3, .35, .4), name="epoch1"):
    policy = opt.policy_vector(case.initial["policy"]) if policy is None else opt.policy_vector(policy)
    i, b, chunk = case.source["total_index"], case.cell["budget_index"], case.source["chunk_index"]
    def entry(coordinate, p):
        return {"coordinate": coordinate, "policy": p.tolist(), "policy_sha256": opt.array_sha256(p)}
    coordinates = [(x, y) for x, y in ((i - 1, b), (i + 1, b), (i, b - 1), (i, b + 1)) if 0 <= x <= 100 and 0 <= y <= 100]
    return {"epoch_id": name, "grid_sha256": "a" * 64, "stage": "C", "neighbor_scope": "accepted_v2_or_frozen_patch",
            "target": entry([chunk, i, b], policy), "neighbors": [entry([chunk, x, y], np.r_[np.full(8, .9), np.full(4, value)]) for (x, y), value in zip(coordinates, values)]}


def local(case, prior=(), binding=None, phase="propagation", index=0):
    binding = epoch(case, prior[-1]["policy"] if prior else None) if binding is None else binding
    return rnd.local_round(None, None, case.source, case.cell, case.initial, list(prior), binding, phase, index, case.limits, case.fixed)


def rescue(case, prior=(), binding=None, seed=400):
    binding = epoch(case, prior[-1]["policy"] if prior else None) if binding is None else binding
    return rnd.rescue_round(None, None, case.source, case.cell, case.initial, list(prior), binding, seed, case.limits, case.fixed)


def audit(case, prior=(), binding=None, **kwargs):
    binding = epoch(case, prior[-1]["policy"] if prior else None, values=(.3, .4, .5, .6), name="final") if binding is None else binding
    return rnd.audit_final(None, None, case.source, case.cell, case.initial, list(prior), binding, case.limits, case.fixed, **kwargs)


def test_local_round_all_starts_stage_repair_monotone_and_original_untouched(case):
    original = deepcopy(case.initial)
    result = local(case)
    assert result["status"] == "valid_with_warnings"
    assert result["expected_distinct_starts"] == result["attempted_distinct_starts"] == 5
    assert result["final_strict_scaled_score"] < result["initial_strict_scaled_score"]
    assert result["policy"]["screening4"] == [.15] * 4
    assert all(p[:8] == case.fixed.tolist() for p in result["starts"])
    assert case.initial == original
    checked = audit(case, [result])
    assert checked["error_count"] == 0 and checked["scaled_gap"] == 0
    assert checked["history_candidates_replayed"] == checked["history_candidates_expected"]
    assert checked["full_grid_acceptance"] is False and checked["candidate_adopted"] is False
    assert checked["final_epoch_sha256"] != checked["search_epoch_sha256"][0]


def test_exact_round_tie_keeps_previous_policy(case):
    result = local(case, binding=epoch(case, values=(.2, .3, .4, .5)))
    assert result["scaled_improvement"] == 0
    assert result["policy"] == case.initial["policy"]


@pytest.mark.parametrize("damage", ["missing", "duplicate", "cross_chunk", "target", "hash", "bool_coordinate", "wrong_stage", "unknown_scope"])
def test_epoch_requires_exact_authenticated_orthogonal_neighbor_inventory(case, damage):
    value = epoch(case)
    if damage == "missing": value["neighbors"].pop()
    elif damage == "duplicate": value["neighbors"][1] = deepcopy(value["neighbors"][0])
    elif damage == "cross_chunk": value["neighbors"][0]["coordinate"][0] = 1
    elif damage == "target": value["target"]["coordinate"][1] = 49
    elif damage == "hash": value["neighbors"][0]["policy_sha256"] = "b" * 64
    elif damage == "bool_coordinate": value["neighbors"][0]["coordinate"][1] = True
    elif damage == "wrong_stage": value["stage"] = "B"
    else: value["neighbor_scope"] = "unknown"
    with pytest.raises(opt.StageExecutionError):
        local(case, binding=value)


def test_grid_boundary_accepts_exactly_its_three_in_grid_neighbors(case):
    case.source["total_index"] = 0
    case.initial = opt.solve_stage(None, None, case.source, case.cell, case.initial["search_neighbor_policies"], "C", 10, case.limits, case.fixed)
    binding = epoch(case)
    assert len(binding["neighbors"]) == 3
    record = local(case, binding=binding)
    assert record["expected_distinct_starts"] == 4
    assert audit(case, [record])["error_count"] == 0


def test_B_epoch_rejects_nonzero_raw_neighbor_NPI_instead_of_repairing_it(case):
    initial = opt.solve_stage(None, None, case.source, case.cell, [], "B", 10, case.limits)
    binding = epoch(case, initial["policy"])
    binding["stage"] = "B"
    with pytest.raises(opt.StageExecutionError, match="downstream NPI"):
        rnd.local_round(None, None, case.source, case.cell, initial, [], binding, "propagation", 0, case.limits)


def test_phase_counts_and_single_rescue_are_finite(case):
    records = [local(case)]
    records.append(local(case, records, phase="propagation", index=1))
    with pytest.raises(opt.StageExecutionError, match="limit"):
        local(case, records, phase="propagation", index=2)
    records.append(local(case, records, phase="polish", index=0))
    with pytest.raises(opt.StageExecutionError, match="backwards"):
        local(case, records, phase="propagation", index=2)
    records.append(rescue(case, records))
    with pytest.raises(opt.StageExecutionError, match="limit"):
        rescue(case, records)
    assert audit(case, records)["error_count"] == 0


def test_rescue_keeps_original_baseline_and_all_DE_endpoints(case):
    first = local(case)
    case.state.de_value = .1
    second = rescue(case, [first])
    assert second["search_result"]["baseline_policy"] == case.initial["baseline_policy"]
    assert second["rescue_candidate_adopted"] is True
    assert second["policy"]["screening4"] == [.1] * 4
    checked = audit(case, [first, second])
    assert checked["saved_DE_endpoint_count"] == 8
    assert checked["error_count"] == 0
    assert "one_or_more_optimizers_did_not_report_success" in checked["warnings"]


def test_rescue_does_not_replace_better_prior_incumbent(case):
    first = local(case, binding=epoch(case, values=(.05, .3, .4, .5)))
    second = rescue(case, [first], binding=epoch(case, first["policy"], values=(.3, .4, .5, .6)))
    assert second["rescue_candidate_adopted"] is False
    assert second["policy"] == first["policy"]
    assert second["scaled_improvement"] == 0
    second["rescue_candidate_adopted"] = True
    with pytest.raises(opt.StageExecutionError, match="adoption flag"):
        audit(case, [first, second])


@pytest.mark.parametrize("damage", ["trace", "candidates", "chain", "vaccine", "score", "warnings", "phase_index"])
def test_final_audit_reconstructs_round_evidence_and_rejects_corruption(case, damage):
    first = local(case)
    if damage == "trace":
        first["trace"].pop(); first["attempted_distinct_starts"] -= 1
    elif damage == "candidates": first["candidates"].pop()
    elif damage == "chain": first["initial_search_sha256"] = "d" * 64
    elif damage == "vaccine": first["policy"]["coverage8"][0] = .2
    elif damage == "score": first["initial_strict_scaled_score"] = float("nan")
    elif damage == "warnings": first["warnings"] = []
    else: first["round_index"] = 1
    with pytest.raises(opt.StageExecutionError):
        audit(case, [first])


def test_final_audit_discovery_fails_and_never_adopts(case, monkeypatch):
    first = local(case)
    original = deepcopy(first)
    def improve(fun, x0, **kwargs):
        p = np.zeros_like(x0); fun(p)
        return SimpleNamespace(x=p, success=True, status=0, nit=1, nfev=1, message="new audit improvement")
    monkeypatch.setattr(opt, "minimize", improve)
    checked = audit(case, [first])
    assert checked["status"] == "failed" and checked["scaled_gap"] > 1e-6
    assert checked["candidate_adopted"] is False and first == original


def test_initial_only_audit_requires_explicit_scope(case):
    with pytest.raises(opt.StageExecutionError, match="explicit"):
        audit(case)
    checked = audit(case, allow_initial_only=True)
    assert checked["error_count"] == 0 and checked["round_sha256"] == []


def test_numerical_failures_are_not_hidden_by_local_penalties(case, monkeypatch):
    case.state.fail = True
    def failing(fun, x0, **kwargs):
        fun(np.full(4, .99))
        return unchanged(fun, x0, **kwargs)
    monkeypatch.setattr(opt, "minimize", failing)
    first = local(case)
    assert first["status"] == "failed" and first["numerical_evaluation_failure_count"] > 0
    with pytest.raises(opt.StageExecutionError, match="failed round"):
        audit(case, [first])
