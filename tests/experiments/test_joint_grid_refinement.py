"""Contracts for propagation of final policies, distinct from image smoothing."""
from copy import deepcopy
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from experiments.joint_vaccination_transition import grid_refinement as module


class SimpleEvaluation:
    def __init__(self, context, settings, source, budget, search):
        self.budget = budget
        self.score_scale = 1.0
        self.cache, self.candidates, self.trace, self.failures = {}, [], [], []
        self.calls = 0

    def feasible(self, policy):
        return bool(np.all(np.asarray(policy) >= 0) and np.all(np.asarray(policy) <= 1) and np.mean(policy[:8]) <= self.budget + 1e-10)

    def repair(self, policy):
        p = np.clip(np.asarray(policy, dtype=float), 0, 1)
        if np.mean(p[:8]) > self.budget:
            p[:8] *= self.budget / np.mean(p[:8])
        return p

    def evaluate(self, policy, strict=False):
        assert self.feasible(policy)
        self.calls += 1
        return (1 - float(policy[8]), None, None, None)

    def retain(self, policy, method):
        p = self.repair(policy)
        score = self.evaluate(p)[0]
        self.candidates.append((score, p, method))
        return score

    def record(self, candidate):
        score, policy, method = candidate
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "objective_per_capita": score, "selected_method": method}


def source(i):
    return {"profile": "test", "r0": 2, "objective": "cumulative_infections", "total_index": i, "chunk_index": 0}


def cell(j, intensity=0.0, analytic=False):
    record = {"coverage8": [0.0] * 8, "screening4": [intensity] + [0.0] * 3, "objective_per_capita": 1 - intensity, "selected_method": "seed"}
    return {"budget_index": j, "vaccine_budget": j / 100, "chosen_method": "analytic_sufficient" if analytic else "joint_search", "joint": record,
            "vaccine_only": deepcopy(record), "sequential": deepcopy(record), "elapsed_seconds": 0.0, "cpu_seconds": 0.0, "evaluations": 0,
            "search_warnings": ["original_warning"], "solver_trace": [], "repeat_scaled_scores": [1.0, 1.1], "repeat_scaled_spread": 0.1}


@pytest.fixture
def simple(monkeypatch):
    monkeypatch.setattr(module, "JointEvaluation", SimpleEvaluation)
    return {"max_rounds": 12, "polish_rounds": 0, "rescue_rounds": 0, "local_starts": 0, "strong_max_cells": 0}


@pytest.mark.parametrize("corner", [(0, 0), (3, 4)])
def test_final_incumbent_propagates_in_both_axes_and_directions(simple, corner):
    sources = [source(i) for i in range(4)]
    grid = [[cell(j) for j in range(5)] for _ in sources]
    grid[corner[0]][corner[1]] = cell(corner[1], 0.9)
    before = deepcopy(grid)
    callbacks = []
    result, diagnostic = module.refine_grid(None, None, sources, grid, {}, simple, checkpoint_callback=lambda g, d: callbacks.append(len(d["rounds"])))
    assert grid == before
    assert all(c["joint"]["objective_per_capita"] == pytest.approx(0.1) for row in result for c in row)
    assert diagnostic["status"] == "neighbor_and_local_stable"
    assert diagnostic["final_audit"]["max_scaled_gap"] == 0
    assert diagnostic["rescue_triggered"] is False
    assert callbacks
    assert all(c["vaccine_only"] == before[i][j]["vaccine_only"] and c["search_warnings"] == ["original_warning"] for i, row in enumerate(result) for j, c in enumerate(row))


def test_uncorrected_neighbor_gaps_are_explicit(simple):
    grid = [[cell(40, 0.8)], [cell(40, 0.1)]]
    result, diagnostic = module.refine_grid(None, None, [source(82), source(83)], grid, {}, {**simple, "max_rounds": 0})
    assert diagnostic["status"] == "finite_round_limit_with_local_gaps"
    assert diagnostic["final_audit"]["max_scaled_gap"] == pytest.approx(0.7)
    assert diagnostic["final_audit"]["violating_count"] == 1
    assert "final_neighbor_dominance_remains" in diagnostic["warnings"]


def test_rescue_retunes_even_when_direct_neighbors_do_not_improve(simple, monkeypatch):
    calls = []
    def retune(ev, starts, **kwargs):
        calls.append(len(starts))
        for p in starts:
            better = p.copy()
            better[8] = .9
            ev.retain(better, "local")
            ev.trace.append({"mode": "joint", "success": True})
    monkeypatch.setattr(module, "local_search", retune)
    monkeypatch.setattr(module, "_de_search", lambda *a, **k: pytest.fail("rescue must not add DE calls"))
    grid = [[cell(40, .1)] for _ in range(3)]
    result, diagnostic = module.refine_grid(None, None, [source(i) for i in range(3)], grid, {}, {**simple, "max_rounds": 0, "local_starts": 5, "rescue_rounds": 2})
    assert diagnostic["pre_rescue_max_scaled_gap"] == 0
    assert diagnostic["pre_rescue_local_scaled_gap"] == pytest.approx(.8)
    assert diagnostic["rescue_triggered"] is True
    assert diagnostic["final_local_audit"]["max_scaled_gap"] == 0
    assert all(row[0]["joint"]["objective_per_capita"] == pytest.approx(.1) for row in result)
    assert all(r["stage"] == "unconditional_local_rescue" and r["local_search_enabled"] for r in diagnostic["rounds"])
    assert calls


def test_analytic_cells_are_not_reoptimized(simple):
    original = cell(90, analytic=True)
    result = module.refine_policy_cell(None, None, source(0), original, [((1, 0), cell(90, 0.99))], {}, simple, strong=True)
    assert result is original


def test_neighbor_repaired_to_current_vaccine_budget(simple):
    other = cell(60, 0.8)
    other["joint"]["coverage8"] = [0.6] * 8
    result = module.refine_policy_cell(None, None, source(0), cell(40), [((0, 1), other)], {}, simple)
    assert np.mean(result["joint"]["coverage8"]) == pytest.approx(0.4)
    assert result["joint"]["objective_per_capita"] == pytest.approx(0.2)


def test_strict_ranking_retains_better_incumbent(simple, monkeypatch):
    class LooseMisleading(SimpleEvaluation):
        def evaluate(self, policy, strict=False):
            score = super().evaluate(policy, strict)[0]
            if not strict and policy[8] < 0.5:
                score = -1.0
            return score, None, None, None
    monkeypatch.setattr(module, "JointEvaluation", LooseMisleading)
    original = cell(40, 0.8)
    result = module.refine_policy_cell(None, None, source(0), original, [((0, 1), cell(40, 0.2))], {}, simple)
    assert result["joint"] == original["joint"]


def test_replay_roundoff_does_not_raise_original_recorded_burden(simple):
    original = cell(40, .8)
    original["joint"]["objective_per_capita"] -= 1e-9
    nearby = cell(40, .8 + .5e-9)
    result = module.refine_policy_cell(None, None, source(0), original, [((0, 1), nearby)], {}, simple)
    assert result["joint"] == original["joint"]
    assert result["grid_refinement"]["total_scaled_improvement"] == 0
    assert result["grid_refinement"]["maximum_incumbent_strict_replay_scaled_error"] == pytest.approx(1e-9)


def test_strong_search_diagnostics_do_not_relabel_historical_restarts(simple, monkeypatch):
    from experiments.joint_vaccination_transition.refinement_run import check_refinement_diagnostics
    def strong(ev, seed, vaccines, rng, repeat, maxiter):
        ev.retain(np.r_[np.zeros(8), .9, 0, 0, 0], "new_global")
        ev.trace.append({"mode": "joint_de", "success": False, "iterations": maxiter})
        return .1
    monkeypatch.setattr(module, "_de_search", strong)
    monkeypatch.setattr(module, "vaccine_starts", lambda ev, rng: [np.zeros(8)])
    original = cell(40)
    result = module.refine_policy_cell(None, None, source(0), original, [], {"seed": 99}, simple, strong=True)
    assert result["repeat_scaled_scores"] == [1.0, 1.1]
    assert result["repeat_scaled_spread"] == 0.1
    assert result["grid_refinement"]["search_limit_count"] == 2
    assert result["grid_refinement"]["strong_repeat_scaled_scores"] == [.1, .1]
    result["grid_refinement"]["seed_objective_per_capita"] = original["joint"]["objective_per_capita"]
    check_refinement_diagnostics(result, 1.0, 1e-6)


def test_serial_and_parallel_checkerboard_have_identical_policies(simple, monkeypatch):
    monkeypatch.setattr(module, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(module, "source_context", lambda profile, r0: (None, None))
    grid = [[cell(j) for j in range(3)] for _ in range(3)]
    grid[2][2] = cell(2, .8)
    sources = [source(i) for i in range(3)]
    serial, _ = module.refine_grid(None, None, sources, grid, {}, simple)
    parallel, _ = module.refine_grid(None, None, sources, grid, {}, simple, workers=2)
    assert [[c["joint"] for c in row] for row in serial] == [[c["joint"] for c in row] for row in parallel]


def test_resume_keeps_accumulated_diagnostics(simple):
    sources = [source(0), source(1)]
    grid = [[cell(40, .8)], [cell(40)]]
    first, _ = module.refine_grid(None, None, sources, grid, {}, simple)
    first[1][0]["grid_refinement"]["seed_objective_per_capita"] = 1.0
    second, _ = module.refine_grid(None, None, sources, first, {}, simple)
    old = first[1][0]["grid_refinement"]
    new = second[1][0]["grid_refinement"]
    assert new["total_scaled_improvement"] == old["total_scaled_improvement"]
    assert new["visits"] > old["visits"]
    assert new["seed_objective_per_capita"] == 1.0


def test_strong_search_anchors_cover_separated_regions_before_filling_neighbors():
    options = {**module.DEFAULT_REFINEMENT, "strong_max_cells": 3, "strong_min_separation": 3}
    candidates = [{"row_index": i, "budget_column": j, "scaled_gap": gap, "policy_jump": jump} for i, j, gap, jump in [(3, 3, .01, .9), (3, 4, .009, 1.), (4, 4, .008, 1.), (10, 10, .0, .8), (30, 30, .0, .7)]]
    assert module.select_strong_coordinates(candidates, options) == [(3, 3), (10, 10), (30, 30)]
    options["strong_max_cells"] = 5
    assert module.select_strong_coordinates(candidates, options) == [(3, 3), (10, 10), (30, 30), (3, 4), (4, 4)]


@pytest.mark.parametrize("destination, donor, budget, improvement", [(83, 82, 40, .0013377), (83, 84, 43, .0027335)])
def test_saved_scientific_misses_improve_by_final_neighbor_replay(destination, donor, budget, improvement):
    from experiments.joint_vaccination_transition.engine import source_context
    from experiments.joint_vaccination_transition.configuration import load_settings
    from experiments.joint_vaccination_transition.refinement_run import check_refinement_diagnostics
    root = Path(__file__).resolve().parents[2]
    base = root / "outputs/joint_vaccination_transition/v1_recovery1"
    prepared_path = base / "prepared.json.gz"
    if not prepared_path.exists():
        pytest.skip("saved diagnostic grid is not included in this checkout")
    with gzip.open(prepared_path, "rt", encoding="utf-8") as stream:
        sources = {r["total_index"]: r for r in json.load(stream)["rows"] if r["profile"] == "v6" and r["r0"] == 5 and r["objective"] == "cumulative_infections"}
    def saved(i):
        s = sources[i]
        with gzip.open(base / "rows" / f"chunk_{s['chunk_index']:02d}" / (s["row_id"] + ".json.gz"), "rt", encoding="utf-8") as stream:
            return json.load(stream)["cells"][budget]
    settings, context = source_context("v6", 5.)
    study = load_settings(root / "config/experiments/joint_vaccination_transition_v1_recovery1.json")
    original, adjacent = saved(destination), saved(donor)
    result = module.refine_policy_cell(context, settings, sources[destination], original, [((donor, budget), adjacent)], study.search, {"local_starts": 0})
    assert original["joint"]["objective_per_capita"] - result["joint"]["objective_per_capita"] >= improvement
    assert result["joint"]["coverage8"] == adjacent["joint"]["coverage8"]
    assert result["joint"]["screening4"] == adjacent["joint"]["screening4"]
    result["grid_refinement"]["seed_objective_per_capita"] = original["joint"]["objective_per_capita"]
    check_refinement_diagnostics(result, float(sum(context.objective_weights[sources[destination]["objective"]])), study.search["agreement_scaled_tolerance"])


def test_worse_direct_neighbor_is_still_retuned_and_audit_does_not_mutate(simple, monkeypatch):
    seen = []
    def retune(ev, starts, **kwargs):
        seen.extend(float(p[8]) for p in starts)
        for p in starts:
            if p[8] < .5:
                candidate = p.copy()
                candidate[8] = .95
                ev.retain(candidate, "retuned_worse_seed")
            ev.trace.append({"mode": "joint", "success": True})
    monkeypatch.setattr(module, "local_search", retune)
    grid = [[cell(40, .8)], [cell(40, .2)]]
    before = deepcopy(grid)
    options = {**simple, "local_starts": 5}
    audit = module.audit_grid_local_search(None, None, [source(0), source(1)], grid, {}, options)
    assert grid == before
    assert audit["coverage_count"] == 2
    assert audit["skipped_sufficient_count"] == 0
    assert audit["cells"][0]["scaled_gap"] == pytest.approx(.15)
    assert audit["local_optimization"] is True
    changed = module.refine_policy_cell(None, None, source(0), grid[0][0], [((1,0), grid[1][0])], {}, options)
    assert .2 in seen
    assert changed["joint"]["objective_per_capita"] == pytest.approx(.05)


def test_local_audit_skips_only_analytical_cells_and_requires_all_starts(simple):
    with pytest.raises(ValueError, match="five possible starts"):
        module.audit_grid_local_search(None, None, [source(0)], [[cell(90, analytic=True)]], {}, simple)
    audit = module.audit_grid_local_search(None, None, [source(0)], [[cell(90, analytic=True)]], {}, {**simple, "local_starts": 5})
    assert audit["coverage_count"] == 0 and audit["skipped_sufficient_count"] == 1


def test_full_grid_strong_budget_covers_every_suspicious_cell():
    suspicious = [{"row_index": i, "budget_column": j, "scaled_gap": 0., "policy_jump": .8} for i in range(35) for j in range(35)]
    chosen = module.select_strong_coordinates(suspicious, module.DEFAULT_REFINEMENT)
    assert len(chosen) == len(suspicious)
    assert set(chosen) == {(c["row_index"], c["budget_column"]) for c in suspicious}


@pytest.mark.parametrize("i,b,minimum_gain_pp", [(68,31,.15),(85,29,.15)])
def test_remaining_scientific_patch_improves_even_with_worse_direct_neighbors(i,b,minimum_gain_pp):
    from experiments.joint_vaccination_transition.engine import source_context
    root = Path(__file__).resolve().parents[2]
    base = root / "outputs/joint_vaccination_transition/v2_refinement"
    if not (base / "prepared.json.gz").exists():
        pytest.skip("saved diagnostic grid is not included in this checkout")
    with gzip.open(base / "prepared.json.gz", "rt", encoding="utf-8") as stream:
        sources = {r["total_index"]:r for r in json.load(stream)["rows"] if r["profile"]=="v6" and r["r0"]==5 and r["objective"]=="cumulative_infections"}
    def saved(a,c):
        s=sources[a]
        with gzip.open(base / "rows" / f"chunk_{s['chunk_index']:02d}" / (s["row_id"]+".json.gz"),"rt",encoding="utf-8") as stream:
            return json.load(stream)["cells"][c]
    settings,context=source_context("v6",5.)
    search=json.loads((root/"config/experiments/joint_vaccination_transition_v2_refinement.json").read_text(encoding="utf-8"))["search"]
    own=saved(i,b)
    neighbors=[((a,c),saved(a,c)) for a,c in ((i-1,b),(i+1,b),(i,b-1),(i,b+1))]
    refined=module.refine_policy_cell(context,settings,sources[i],own,neighbors,search,{"local_starts":5})
    assert refined["grid_refinement"]["maximum_neighbor_gap_seen"] >= 0
    assert 100*(own["joint"]["objective_per_capita"]-refined["joint"]["objective_per_capita"]) > minimum_gain_pp
