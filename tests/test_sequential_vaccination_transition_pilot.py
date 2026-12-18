"""Small contract checks for the isolated sequential A/B/C diagnostic."""
from types import SimpleNamespace

import numpy as np
import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_pilot as pilot


def evaluator(monkeypatch, mode="screening", fixed=None, score=None):
    ev = object.__new__(pilot.StrictStageEvaluation)
    ev.mode, ev.fixed = mode, np.full(8, 0.1) if fixed is None and mode == "screening" else fixed
    ev.upper, ev.population_weights, ev.budget = np.ones(12), np.full(8, 0.125), 0.5
    ev.cache, ev.candidates, ev.numerical_failures = {}, [], []
    ev.calls, ev.cache_clears = 0, 0
    ev.saved_candidate_records, ev.saved_solver_trace, ev.saved_audit_trace = [], [], []

    def evaluate(self, policy, *, strict=False):
        assert strict is True
        self.calls += 1
        policy = np.asarray(policy)
        if self.mode == "vaccine":
            assert np.all(policy[8:] == 0)
        else:
            assert np.array_equal(policy[:8], self.fixed)
        value = score(policy) if score else float(np.sum(self.variables(policy) ** 2))
        return value, np.zeros(8), np.zeros(8), np.zeros(8)

    def record(self, candidate=None):
        value, policy, method = candidate
        self.evaluate(policy, strict=True)
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "objective_per_capita": value, "selected_method": method}

    monkeypatch.setattr(pilot.JointEvaluation, "evaluate", evaluate)
    monkeypatch.setattr(pilot.JointEvaluation, "record", record)
    return ev


def fake_minimize(fun, x0, **kwargs):
    fun(x0)
    return SimpleNamespace(x=np.asarray(x0).copy(), success=True, status=0, nit=1, nfev=1, message="mock local endpoint")


def test_fixed_vaccine_bytes_never_projected_and_all_objectives_strict(monkeypatch):
    fixed = np.full(8, np.nextafter(0.5, 1.0))
    ev = evaluator(monkeypatch, fixed=fixed)
    repaired = ev.repair(np.r_[np.zeros(8), np.full(4, 0.3)])
    assert repaired[:8].tobytes() == fixed.tobytes()
    assert ev.population_weights @ repaired[:8] > ev.budget
    assert ev.feasible(repaired)
    ev.evaluate(repaired, strict=False)
    with pytest.raises(ValueError, match="alter frozen"):
        ev.evaluate(np.r_[np.zeros(8), np.zeros(4)])
    vaccine = evaluator(monkeypatch, mode="vaccine")
    with pytest.raises(ValueError, match="downstream NPI"):
        vaccine.evaluate(np.ones(12))


def test_all_starts_and_independent_audit_keep_exact_tie_incumbent(monkeypatch):
    ev = evaluator(monkeypatch, score=lambda policy: 0.25)
    monkeypatch.setattr(pilot, "minimize", fake_minimize)
    monkeypatch.setattr(pilot, "differential_evolution", lambda fun, bounds, **kwargs: SimpleNamespace(x=np.zeros(4), success=False, nit=1, nfev=1, message="finite limit"))
    incumbent = ev.expand(np.full(4, 0.4))
    neighbors = [ev.expand(np.full(4, value)) for value in (0.5, 0.6, 0.7, 0.8)]
    result = pilot.search_stage(ev, incumbent, neighbors, neighbors, 12, pilot.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1))
    assert result["search_starts_attempted"] == result["search_starts_expected"] == 5
    assert result["independent_audit"]["attempted_distinct_starts"] == result["independent_audit"]["expected_distinct_starts"] == 6
    assert result["policy"]["screening4"] == incumbent[8:].tolist()
    assert result["fixed_coverage_sha256"] == pilot.array_sha256(ev.fixed)
    assert result["error_count"] == 0
    assert "one_or_more_optimizers_did_not_report_success" in result["warnings"]


def test_DE_repeats_do_not_seed_each_other(monkeypatch):
    ev = evaluator(monkeypatch)
    monkeypatch.setattr(pilot, "minimize", fake_minimize)
    pools = []

    def de(fun, bounds, **kwargs):
        pools.append(kwargs["init"].copy())
        return SimpleNamespace(x=np.full(4, 0.1 if len(pools) == 1 else 0.9), success=True, nit=1, nfev=1, message="mock independent repeat")

    monkeypatch.setattr(pilot, "differential_evolution", de)
    incumbent = ev.expand(np.full(4, 0.4))
    neighbors = [ev.expand(np.full(4, value)) for value in (0.5, 0.6, 0.7, 0.8)]
    result = pilot.search_stage(ev, incumbent, neighbors, neighbors, 12, pilot.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1))
    assert len(pools) == 2
    assert np.array_equal(pools[0][:4], pools[1][:4])
    assert not np.array_equal(pools[0][4:], pools[1][4:])
    assert result["policy"]["screening4"] == [0.1] * 4
    assert "independent_DE_repeat_disagreement" in result["warnings"]


def test_new_audit_improvement_fails_without_silent_adoption(monkeypatch):
    ev = evaluator(monkeypatch)
    calls = 0

    def local(fun, x0, **kwargs):
        nonlocal calls
        calls += 1
        endpoint = np.asarray(x0) if calls <= 7 else np.zeros(4)
        return SimpleNamespace(x=endpoint, success=True, status=0, nit=1, nfev=1, message="mock audit discovery")

    monkeypatch.setattr(pilot, "minimize", local)
    monkeypatch.setattr(pilot, "differential_evolution", lambda fun, bounds, **kwargs: SimpleNamespace(x=np.full(4, 0.2), success=True, nit=1, nfev=1, message="mock repeat"))
    incumbent = ev.expand(np.full(4, 0.4))
    neighbors = [ev.expand(np.full(4, value)) for value in (0.5, 0.6, 0.7, 0.8)]
    result = pilot.search_stage(ev, incumbent, neighbors, neighbors, 12, pilot.SearchLimits(de_population=8, de_maxiter=1, local_maxiter=1))
    assert result["status"] == "failed"
    assert result["independent_audit"]["scaled_gap"] > 1e-6
    assert result["independent_audit"]["candidate_adopted"] is False
    assert result["policy"]["screening4"] == [0.2] * 4


def test_atomic_stage_B_record_is_exclusive_and_coverage_hash_stable(tmp_path):
    path = tmp_path / "stage_B.json"
    coverage = [0.1] * 8
    value = {"frozen_coverage_sha256": pilot.array_sha256(coverage), "coverage8": coverage}
    pilot.atomic_exclusive_json(path, value)
    original = path.read_bytes()
    with pytest.raises(FileExistsError):
        pilot.atomic_exclusive_json(path, {"coverage8": [0.2] * 8})
    assert path.read_bytes() == original
    assert pilot.array_sha256(coverage) == value["frozen_coverage_sha256"]
    assert not list(tmp_path.glob("*.tmp"))
