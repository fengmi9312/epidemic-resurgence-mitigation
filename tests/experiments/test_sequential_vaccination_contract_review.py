"""Independent adversarial checks for the formal sequential search/audit boundary."""
from copy import deepcopy
from dataclasses import asdict
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import optimization as opt


@pytest.fixture
def bounded_case(monkeypatch):
    """Exercise real orchestration with tiny deterministic terminal/solver stand-ins."""
    fixed = np.full(8, 0.25)
    source = {"row_id": "v6_cumulative_infections_r010_i075", "chunk_index": 12, "total_index": 75,
              "objective": "cumulative_infections", "buffer_policy4": [0.5] * 4}
    policy = {"coverage8": fixed.tolist(), "screening4": [0.6] * 4}
    cell = {"budget_index": 50, "vaccine_budget": 0.5, "vaccine_only": {"coverage8": fixed.tolist(), "screening4": [0.] * 4}, "sequential": policy}
    neighbors = [np.r_[np.full(8, 0.4), np.full(4, x)] for x in (0.7, 0.8, 0.9, 1.0)]
    limits = opt.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1)

    def init(ev, context, settings, source, budget, stage, fixed=None):
        ev.context, ev.settings, ev.source = context, settings, source
        ev.stage, ev.fixed, ev.first, ev.budget = stage, np.asarray(fixed).copy() if fixed is not None else None, np.zeros(8), budget
        ev.upper, ev.population_weights = np.ones(12), np.full(8, 0.125)
        ev.objective_weights, ev.score_scale = np.ones(8), 8.0
        ev.cache, ev.candidates, ev.trace, ev.failures = {}, [], [], []
        ev.numerical_failures, ev.cache_clears, ev.calls = [], 0, 0

    def terminal(context, settings, first, coverage, screening, *, strict):
        assert strict is True
        score = float(np.mean(np.asarray(screening) ** 2))
        return np.zeros(8), np.full(8, score), np.zeros(8)

    def record(ev, candidate=None):
        _, policy, label = candidate
        score = ev.evaluate(policy, strict=True)[0]
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "objective_per_capita": score, "selected_method": label}

    def local(fun, x0, **kwargs):
        fun(x0)
        return SimpleNamespace(x=np.asarray(x0).copy(), success=True, status=0, nit=1, nfev=1, message="bounded stand-in")

    monkeypatch.setattr(opt.StrictStageEvaluation, "__init__", init)
    monkeypatch.setattr(opt, "joint_terminal", terminal)
    monkeypatch.setattr(opt.JointEvaluation, "record", record)
    monkeypatch.setattr(opt, "validate_method", lambda *args: {"maximum_replay_error": 0.0, "maximum_equation_residual": 0.0})
    monkeypatch.setattr(opt, "_structural_starts", lambda ev, incumbent, neighbors, seed: [incumbent, *neighbors])
    monkeypatch.setattr(opt, "minimize", local)
    monkeypatch.setattr(opt, "differential_evolution", lambda fun, bounds, **kwargs: SimpleNamespace(x=np.full(len(bounds), 0.2), success=True, nit=1, nfev=1, message="bounded DE stand-in"))
    result = opt.solve_stage(None, None, source, cell, neighbors, "C", 1234, limits, fixed)
    assert result["status"] == "valid_with_warnings"
    return SimpleNamespace(source=source, cell=cell, fixed=fixed, neighbors=neighbors, limits=limits, result=result)


def audit(case, result):
    return opt.audit_stage(None, None, case.source, case.cell, result, case.neighbors, case.limits, case.fixed)


def assert_rejected(case, result):
    try:
        checked = audit(case, result)
    except opt.StageExecutionError:
        return
    assert checked["status"] == "failed" and checked["error_count"] > 0


def test_unmodified_search_passes_fresh_audit(bounded_case):
    checked = audit(bounded_case, bounded_case.result)
    assert checked["status"] == "valid_with_warnings"
    assert checked["fresh_evaluator"] is True and checked["candidate_adopted"] is False
    assert checked["history_candidates_replayed"] == len(bounded_case.result["candidates"])
    assert checked["expected_distinct_starts"] == checked["attempted_distinct_starts"]


@pytest.mark.parametrize("field", ["initial_strict_scaled_score", "final_strict_scaled_score"])
@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf")])
def test_nonfinite_saved_scores_cannot_bypass_replay_gate(bounded_case, field, value):
    tampered = deepcopy(bounded_case.result)
    tampered[field] = value
    assert_rejected(bounded_case, tampered)


def test_consistently_deleted_start_trace_and_counts_still_fail(bounded_case):
    tampered = deepcopy(bounded_case.result)
    omitted = tampered["search_starts"].pop()
    trace = next(t for t in tampered["solver_trace"] if t["phase"] == "search" and t["start_policy"] == omitted)
    tampered["solver_trace"].remove(trace)
    tampered["search_starts_expected"] -= 1
    tampered["search_starts_attempted"] -= 1
    assert_rejected(bounded_case, tampered)


def test_missing_saved_candidate_inventory_fails_even_if_other_counts_agree(bounded_case):
    tampered = deepcopy(bounded_case.result)
    tampered["candidates"] = []
    assert_rejected(bounded_case, tampered)


def test_DE_repeats_cannot_claim_the_same_random_seed(bounded_case):
    tampered = deepcopy(bounded_case.result)
    tampered["DE_repeats"][1]["seed"] = tampered["DE_repeats"][0]["seed"]
    assert_rejected(bounded_case, tampered)


def test_duplicate_candidate_labels_do_not_consume_DE_seed_slots(bounded_case):
    result = bounded_case.result
    expected = np.asarray([[value] * 4 for value in (0.6, 0.7, 0.8, 0.9)])
    for repeat in result["DE_repeats"]:
        assert np.array_equal(np.asarray(repeat["initial_population"])[:4], expected)
    candidates = result["candidates"]
    assert len(candidates) > len({tuple(item["policy"]) for item in candidates})
    assert audit(bounded_case, result)["history_candidates_replayed"] == len(candidates)


def test_audit_discovery_is_failure_without_policy_adoption(bounded_case, monkeypatch):
    before = deepcopy(bounded_case.result)
    monkeypatch.setattr(opt, "minimize", lambda fun, x0, **kwargs: SimpleNamespace(x=np.zeros_like(x0), success=True, status=0, nit=1, nfev=1, message="independent lower basin"))
    checked = audit(bounded_case, bounded_case.result)
    assert checked["status"] == "failed" and checked["scaled_gap"] > 1e-6
    assert checked["candidate_adopted"] is False
    assert bounded_case.result == before


def test_C_rejects_changed_frozen_B_bytes(bounded_case):
    tampered = deepcopy(bounded_case.result)
    tampered["policy"]["coverage8"][0] = np.nextafter(tampered["policy"]["coverage8"][0], 1.0)
    assert_rejected(bounded_case, tampered)


def test_C_repair_never_rescales_roundoff_at_vaccine_budget(bounded_case):
    fixed = np.full(8, np.nextafter(0.5, 1.0))
    ev = opt.StrictStageEvaluation(None, None, bounded_case.source, 0.5, "C", fixed)
    repaired = ev.repair(np.r_[np.zeros(8), np.full(4, 0.3)])
    assert ev.population_weights @ repaired[:8] > ev.budget
    assert ev.feasible(repaired)
    assert repaired[:8].tobytes() == fixed.tobytes()


def test_stage_B_rejects_any_downstream_NPI(bounded_case):
    ev = opt.StrictStageEvaluation(None, None, bounded_case.source, 0.5, "B")
    with pytest.raises(ValueError, match="downstream NPI"):
        ev.evaluate(np.r_[np.zeros(8), np.full(4, 1e-15)], strict=True)


def test_saved_search_warnings_cannot_be_removed(bounded_case):
    tampered = deepcopy(bounded_case.result)
    tampered["warnings"] = []
    assert_rejected(bounded_case, tampered)


@pytest.mark.parametrize("field", ["global_optimality_certified", "secondary_selection_applied", "independent_audit_performed"])
def test_search_cannot_claim_unperformed_certification(bounded_case, field):
    tampered = deepcopy(bounded_case.result)
    tampered[field] = True
    assert_rejected(bounded_case, tampered)


def test_unchanged_coordinates_do_not_authorize_changed_scientific_source(bounded_case):
    changed = deepcopy(bounded_case.source)
    changed["buffer_policy4"][0] += 0.01
    with pytest.raises(opt.StageExecutionError, match="source"):
        opt.audit_stage(None, None, changed, bounded_case.cell, bounded_case.result, bounded_case.neighbors, bounded_case.limits, bounded_case.fixed)


@pytest.mark.parametrize("prior", ["missing", "failed", "wrong_search_pin"])
def test_direct_history_worker_cannot_bypass_bounded_audit(monkeypatch, tmp_path, prior):
    from exploration_pipeline.prototypes import sequential_vaccination_transition_regression as run
    monkeypatch.setattr(run, "ROOT", tmp_path)
    owner = tmp_path / "exploration_pipeline/outputs/review_case/I074_B025"
    owner.mkdir(parents=True)
    fixed = [0.1] * 8
    fixed_sha = opt.array_sha256(fixed)
    case = {"name": owner.name, "initial_index": 74, "budget_index": 25, "pilot_B": {}, "fixed_coverage_sha256": fixed_sha}
    manifest = {"cases": [case], "config": "unused.json", "source_identity": {}, "search_limits": asdict(opt.SearchLimits())}
    manifest_path = owner.parent / "run_manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    search_path = owner / "search.json"
    search_path.write_text(json.dumps({"error_count": 0, "fixed_coverage_sha256": fixed_sha}), encoding="utf-8")
    search_sha = run.sha256(search_path)
    audit_path = owner / "audit.json"
    audit_sha = None
    if prior != "missing":
        prior_audit = {"status": "failed" if prior == "failed" else "valid_with_warnings", "error_count": 1 if prior == "failed" else 0,
                       "numerical_evaluation_failure_count": 0, "scaled_gap": 0.0, "expected_distinct_starts": 1, "attempted_distinct_starts": 1,
                       "search_record_sha256": "0" * 64, "fixed_coverage_sha256": fixed_sha}
        audit_path.write_text(json.dumps(prior_audit), encoding="utf-8")
        audit_sha = run.sha256(audit_path)
    b = {"error_count": 0, "status": "valid_with_warnings", "stage": "B", "source_coordinates": {"initial_index": 74, "budget_index": 25},
         "freeze_before_stage_C": True, "frozen_coverage_sha256": fixed_sha, "policy": {"coverage8": fixed, "screening4": [0.] * 4}}
    monkeypatch.setattr(run, "verify_code", lambda manifest: None)
    monkeypatch.setattr(run, "load_config", lambda path: {})
    monkeypatch.setattr(run, "load_sources", lambda config: SimpleNamespace(identity={}))
    monkeypatch.setattr(run, "load_case", lambda *args: {"source": {"profile": "v6", "r0": 2.0}, "cell": {"vaccine_budget": 0.25}, "neighbors": []})
    monkeypatch.setattr(run, "source_context", lambda *args: (None, None))
    monkeypatch.setattr(run, "read_pin", lambda record: deepcopy(b))
    monkeypatch.setattr(run, "validate_method", lambda *args: {})
    monkeypatch.setattr(run, "audit_stage", lambda *args, **kwargs: pytest.fail("history audit must not run without a passed, bound bounded audit"))
    result = run.worker(manifest_path, run.sha256(manifest_path), owner.name, "history_audit", search_sha, audit_sha)
    assert result == 1
    assert not (owner / "history_audit.json").exists()
    assert json.loads((owner / "history_audit.failure.json").read_text())["status"] == "failed"
