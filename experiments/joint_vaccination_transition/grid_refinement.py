"""Propagate final joint policies on both grid axes without smoothing results.

The checkerboard phases have no edges within a phase, so worker completion order
cannot affect a phase. Every later phase sees its predecessors' final policies.
Direct-neighbor and unconditional local-search audits are finite certificates,
never global optimality; allocation smoothness is not an objective.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import time

import numpy as np

from .engine import JointEvaluation, _de_search, local_search, policy_vector, source_context, vaccine_starts


DEFAULT_REFINEMENT = {
    "max_rounds": 12, "polish_rounds": 8, "rescue_rounds": 128, "scaled_tolerance": 1e-8,
    "local_starts": 5, "local_maxiter": 300,
    "jump_trigger": 0.2, "strong_max_cells": 10201, "strong_maxiter": 320,
    "strong_repeats": 2, "strong_min_separation": 1,
    "acceptance_scaled_tolerance": 1e-6,
}
_WORKER = None


def _options(refinement):
    result = {**DEFAULT_REFINEMENT, **refinement}
    if set(result) != set(DEFAULT_REFINEMENT):
        raise ValueError("unknown grid-refinement parameter")
    for key in ("max_rounds", "polish_rounds", "rescue_rounds", "local_starts", "local_maxiter", "strong_max_cells", "strong_maxiter", "strong_repeats", "strong_min_separation"):
        if not isinstance(result[key], int) or result[key] < 0:
            raise ValueError(f"{key} must be a nonnegative integer")
    for key in ("scaled_tolerance", "jump_trigger", "acceptance_scaled_tolerance"):
        if not np.isfinite(result[key]) or result[key] < 0:
            raise ValueError(f"{key} must be nonnegative and finite")
    return result


def _validate_grid(sources, grid):
    if not sources or len(sources) != len(grid) or not grid[0]:
        raise ValueError("sources and a nonempty rectangular grid are required")
    budgets = [cell["budget_index"] for cell in grid[0]]
    totals = [source["total_index"] for source in sources]
    if any(b <= a for a, b in zip(budgets, budgets[1:])) or any(b <= a for a, b in zip(totals, totals[1:])):
        raise ValueError("grid coordinates must be strictly increasing")
    for source, row in zip(sources, grid, strict=True):
        if [cell["budget_index"] for cell in row] != budgets:
            raise ValueError("rows must have identical budget coordinates")
        if any(source[key] != sources[0][key] for key in ("profile", "r0", "objective")):
            raise ValueError("one grid must have one profile, R0 and objective")


def neighbor_coordinates(i, j, rows, columns):
    return [(a, b) for a, b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)) if 0 <= a < rows and 0 <= b < columns]


def _strict_candidates(ev):
    return [(ev.evaluate(policy, strict=True)[0], policy, method) for _, policy, method in ev.candidates]


def _candidate_job(context, settings, source, incumbent, budget, neighbors, search, options, strong=False, allow_local=True, audit=False, audit_local=False):
    start, cpu = time.perf_counter(), time.process_time()
    search = {**search, "local_maxiter": options["local_maxiter"]}
    ev = JointEvaluation(context, settings, source, budget, search)
    old = policy_vector(incumbent)
    if not ev.feasible(old):
        raise ValueError("saved incumbent is infeasible")
    old_score = ev.evaluate(old, strict=True)[0]
    ev.retain(old, "grid_incumbent")
    jump, repairs, best_neighbor, neighbor_score = 0.0, 0, None, old_score
    for coordinates, policy in neighbors:
        policy = np.asarray(policy, dtype=float)
        repaired = ev.repair(policy)
        repairs += bool(np.any(policy != repaired))
        jump = max(jump, float(np.max(np.abs(repaired - old))))
        score = ev.evaluate(repaired, strict=True)[0]
        ev.retain(repaired, "final_neighbor")
        if score < neighbor_score:
            neighbor_score, best_neighbor = score, coordinates
    gap = max(0.0, old_score - neighbor_score)
    if audit and not audit_local:
        result = {"scaled_gap": gap, "policy_jump": jump, "best_neighbor_coordinates": best_neighbor, "comparisons": len(neighbors), "repaired_neighbors": repairs, "evaluations": ev.calls}
        ev.cache.clear()
        return result
    expected_local_starts = 0
    if (allow_local or audit_local) and options["local_starts"]:
        # Retune the incumbent and every distinct neighbor even when direct
        # transfer is worse. Raw candidate ranking cannot decide basin quality.
        starts = [p for _, p, _ in ev.candidates]
        unique = []
        for policy in starts:
            repaired = ev.repair(policy)
            if not any(np.max(np.abs(repaired - prior)) < 1e-6 for prior in unique):
                unique.append(repaired)
        expected_local_starts = len(unique)
        local_search(ev, starts, mode="screening" if budget == 0 else "joint", fixed_coverage=np.zeros(8), count=options["local_starts"])
    if audit_local:
        best_score = min(score for score, _, _ in _strict_candidates(ev))
        result = {"scaled_gap": max(0.0, old_score - best_score), "policy_jump": jump,
                  "best_neighbor_coordinates": best_neighbor, "comparisons": len(neighbors),
                  "repaired_neighbors": repairs, "evaluations": ev.calls,
                  "local_starts_attempted": len(ev.trace), "local_expected_starts": expected_local_starts, "evaluation_failure_count": len(ev.failures),
                  "local_unsuccessful_count": sum(not t["success"] for t in ev.trace)}
        ev.cache.clear()
        return result
    repeat_scores = []
    if strong:
        seed = search["seed"] + source["chunk_index"] * 1000000 + source["total_index"] * 1000 + int(round(budget * 100)) + 99173
        rng = np.random.default_rng(seed)
        vaccines = vaccine_starts(ev, rng)
        seed_candidates = list(ev.candidates)
        for repeat in range(options["strong_repeats"]):
            repeat_scores.append(_de_search(ev, seed_candidates, vaccines, rng, repeat, options["strong_maxiter"]))
        starts = [p for _, p, _ in sorted(_strict_candidates(ev), key=lambda item: item[0])]
        if options["local_starts"]:
            local_search(ev, starts, mode="screening" if budget == 0 else "joint", fixed_coverage=np.zeros(8), count=options["local_starts"])
    best = min(_strict_candidates(ev), key=lambda item: item[0])
    # Preserve the incumbent, including its original bytes, for exact ties.
    chosen = ev.record(best) if best[0] < old_score else incumbent
    if chosen["objective_per_capita"] >= incumbent["objective_per_capita"]:
        chosen = incumbent
    # Serialized seed values may differ slightly from strict replay near Rt=1.
    # Never degrade either the replayed score or the original recorded burden;
    # the accounting must telescope from recorded seed to recorded final value.
    gain = (incumbent["objective_per_capita"] - chosen["objective_per_capita"]) / ev.score_scale
    result = {"joint": chosen, "scaled_improvement": max(0.0, gain), "neighbor_gap_before": gap, "policy_jump": jump, "repaired_neighbors": repairs,
              "incumbent_strict_replay_scaled_error": abs(old_score - incumbent["objective_per_capita"] / ev.score_scale),
              "elapsed_seconds": time.perf_counter() - start, "cpu_seconds": time.process_time() - cpu, "evaluations": ev.calls,
              "trace": ev.trace, "failures": sorted(set(ev.failures)), "failure_count": len(ev.failures), "strong_repeat_scaled_scores": repeat_scores, "strong": strong,
              "agreement_scaled_tolerance": search.get("agreement_scaled_tolerance", 1e-6)}
    ev.cache.clear()
    return result


def _apply_result(cell, result):
    updated = dict(cell)
    updated["joint"] = result["joint"]
    for key in ("elapsed_seconds", "cpu_seconds", "evaluations"):
        updated[key] = cell[key] + result[key]
    old = cell.get("grid_refinement", {})
    diagnostics = {**old, "visits": old.get("visits", 0) + 1, "improving_visits": old.get("improving_visits", 0) + int(result["scaled_improvement"] > 0),
                   "total_scaled_improvement": old.get("total_scaled_improvement", 0.0) + result["scaled_improvement"],
                   "maximum_neighbor_gap_seen": max(old.get("maximum_neighbor_gap_seen", 0.0), result["neighbor_gap_before"]),
                   "maximum_policy_jump_seen": max(old.get("maximum_policy_jump_seen", 0.0), result["policy_jump"]),
                   "maximum_incumbent_strict_replay_scaled_error": max(old.get("maximum_incumbent_strict_replay_scaled_error", 0.0), result["incumbent_strict_replay_scaled_error"]),
                   "strong_search_calls": old.get("strong_search_calls", 0) + int(result["strong"]),
                   "strong_repeat_scaled_scores": old.get("strong_repeat_scaled_scores", []) + result["strong_repeat_scaled_scores"],
                   "evaluation_failure_count": old.get("evaluation_failure_count", 0) + result["failure_count"],
                   "evaluation_failure_messages": sorted(set(old.get("evaluation_failure_messages", []) + result["failures"])),
                   "solver_trace": old.get("solver_trace", []) + result["trace"], "global_optimality_certified": False}
    diagnostics["strong_search_runs"] = old.get("strong_search_runs", []) + ([{"repeat_scaled_scores": result["strong_repeat_scaled_scores"], "repeat_scaled_spread": float(np.ptp(result["strong_repeat_scaled_scores"])) if result["strong_repeat_scaled_scores"] else 0.0}] if result["strong"] else [])
    diagnostics["strong_repeat_scaled_spread"] = max((run["repeat_scaled_spread"] for run in diagnostics["strong_search_runs"]), default=0.0)
    diagnostics["search_limit_count"] = sum(t["mode"] == "joint_de" and not t["success"] for t in diagnostics["solver_trace"])
    diagnostics["local_unsuccessful_count"] = sum(t["mode"] != "joint_de" and not t["success"] for t in diagnostics["solver_trace"])
    diagnostics["warnings"] = []
    for condition, message in ((diagnostics["search_limit_count"] > 0, "grid_refinement_DE_search_limit"),
                               (diagnostics["local_unsuccessful_count"] > 0, "grid_refinement_local_search_unsuccessful"),
                               (diagnostics["strong_repeat_scaled_spread"] > result["agreement_scaled_tolerance"], "grid_refinement_independent_repeat_disagreement"),
                               (diagnostics["evaluation_failure_count"] > 0, "grid_refinement_numerical_evaluation_failure")):
        if condition:
            diagnostics["warnings"].append(message)
    updated["grid_refinement"] = diagnostics
    # Original restart scores and warnings retain their historical meaning.
    return updated


def refine_policy_cell(context, settings, source, cell, neighbors, search, refinement, *, strong=False, allow_local=True):
    """Bounded single-cell entry point, useful for scientific replay tests."""
    if cell["chosen_method"] == "analytic_sufficient":
        return cell
    options = _options(refinement)
    candidates = [(list(coordinates), policy_vector(other["joint"])) for coordinates, other in neighbors]
    result = _candidate_job(context, settings, source, cell["joint"], cell["vaccine_budget"], candidates, search, options, strong, allow_local)
    return _apply_result(cell, result)


def _worker_initialize(profile, r0, search, options):
    global _WORKER
    settings, context = source_context(profile, r0)
    _WORKER = context, settings, search, options


def _worker_job(task):
    context, settings, search, options = _WORKER
    source, incumbent, budget, neighbors, strong, local, audit, audit_local = task
    return _candidate_job(context, settings, source, incumbent, budget, neighbors, search, options, strong, local, audit, audit_local)


def _tasks(sources, grid, coordinates, *, strong=False, local=True, audit=False, audit_local=False):
    for i, j in coordinates:
        cell = grid[i][j]
        neighbors = [(list((a, b)), policy_vector(grid[a][b]["joint"])) for a, b in neighbor_coordinates(i, j, len(grid), len(grid[0]))]
        yield sources[i], cell["joint"], cell["vaccine_budget"], neighbors, strong, local, audit, audit_local


def _map_jobs(context, settings, search, options, tasks, pool, chunksize=8):
    if pool is not None:
        return pool.map(_worker_job, tasks, chunksize=chunksize)
    return (_candidate_job(context, settings, t[0], t[1], t[2], t[3], search, options, t[4], t[5], t[6], t[7]) for t in tasks)


def _audit(context, settings, sources, grid, search, options, pool, *, local=False):
    coordinates = [(i, j) for i, row in enumerate(grid) for j, cell in enumerate(row) if cell["chosen_method"] != "analytic_sufficient"]
    cells = []
    jobs = _map_jobs(context, settings, search, options, _tasks(sources, grid, coordinates, audit=True, audit_local=local), pool)
    for (i, j), result in zip(coordinates, jobs, strict=True):
        cells.append({"row_index": i, "budget_column": j, "total_index": sources[i]["total_index"], "budget_index": grid[i][j]["budget_index"], **result})
    return {"cells": cells, "max_scaled_gap": max((x["scaled_gap"] for x in cells), default=0.0),
            "violating_count": sum(x["scaled_gap"] > options["scaled_tolerance"] for x in cells),
            "comparison_count": sum(x["comparisons"] for x in cells), "scaled_tolerance": options["scaled_tolerance"],
            "coverage_count": len(cells), "skipped_sufficient_count": sum(len(row) for row in grid) - len(cells),
            "local_optimization": local, "evaluation_failure_count": sum(x.get("evaluation_failure_count", 0) for x in cells),
            "global_optimality_certified": False}


def audit_grid_neighbors(context, settings, sources, cells_grid, search, refinement, workers=1):
    """Fresh strict replay of every final four-neighbor candidate, no mutation."""
    _validate_grid(sources, cells_grid)
    options = _options(refinement)
    manager = ProcessPoolExecutor(max_workers=workers, initializer=_worker_initialize, initargs=(sources[0]["profile"], sources[0]["r0"], search, options)) if workers > 1 else nullcontext(None)
    with manager as pool:
        return _audit(context, settings, sources, cells_grid, search, options, pool)



def audit_grid_local_search(context, settings, sources, cells_grid, search, refinement, workers=1):
    """Independently retune every incumbent/four-neighbor start without mutation."""
    _validate_grid(sources, cells_grid)
    options = _options(refinement)
    if options["local_starts"] < 5:
        raise ValueError("local-search acceptance requires all five possible starts")
    manager = ProcessPoolExecutor(max_workers=workers, initializer=_worker_initialize, initargs=(sources[0]["profile"], sources[0]["r0"], search, options)) if workers > 1 else nullcontext(None)
    with manager as pool:
        return _audit(context, settings, sources, cells_grid, search, options, pool, local=True)


def _propagate(context, settings, sources, grid, search, options, pool, limit, stage, diagnostics, checkpoint_callback, allow_local=True):
    for round_index in range(limit):
        improvements = []
        for color in ((0, 1) if round_index % 2 == 0 else (1, 0)):
            coordinates = [(i, j) for i, row in enumerate(grid) for j, cell in enumerate(row) if (i + j) % 2 == color and cell["chosen_method"] != "analytic_sufficient"]
            # Same-color cells are never adjacent: assigning a completed result
            # cannot change a later task in this phase, even with lazy iteration.
            jobs = _map_jobs(context, settings, search, options, _tasks(sources, grid, coordinates, local=allow_local), pool)
            for (i, j), result in zip(coordinates, jobs, strict=True):
                grid[i][j] = _apply_result(grid[i][j], result)
                improvements.append(result["scaled_improvement"])
        entry = {"stage": stage, "round": round_index + 1, "local_search_enabled": allow_local, "improved_cells": sum(x > options["scaled_tolerance"] for x in improvements), "maximum_scaled_improvement": max(improvements, default=0.0)}
        diagnostics["rounds"].append(entry)
        if checkpoint_callback is not None:
            checkpoint_callback(grid, diagnostics)
        if entry["maximum_scaled_improvement"] <= options["scaled_tolerance"]:
            break


def _retain_lower_budget_policies(context, settings, sources, grid, search, options):
    """A cheaper-budget policy is feasible at every larger budget in its row."""
    replacements = 0
    for i, row in enumerate(grid):
        for j in range(1, len(row)):
            cell, previous = row[j], row[j - 1]
            if cell["chosen_method"] == "analytic_sufficient" or previous["joint"]["objective_per_capita"] >= cell["joint"]["objective_per_capita"]:
                continue
            candidate = [(list((i, j - 1)), policy_vector(previous["joint"]))]
            result = _candidate_job(context, settings, sources[i], cell["joint"], cell["vaccine_budget"], candidate, search, options, allow_local=False)
            row[j] = _apply_result(cell, result)
            replacements += int(result["scaled_improvement"] > 0)
    return replacements


def select_strong_coordinates(suspicious, options):
    """Spread a finite search budget over gaps and distinct allocation edges."""
    ranked = sorted(suspicious, key=lambda c: (-c["scaled_gap"] if c["scaled_gap"] > options["scaled_tolerance"] else 0.0, -c["policy_jump"], c["row_index"], c["budget_column"]))
    candidates = [(c["row_index"], c["budget_column"]) for c in ranked]
    selected = []
    if not options["strong_repeats"] or not options["strong_max_cells"]:
        return selected
    for point in candidates:
        if all(max(abs(point[0] - prior[0]), abs(point[1] - prior[1])) >= options["strong_min_separation"] for prior in selected):
            selected.append(point)
            if len(selected) == options["strong_max_cells"]:
                return selected
    # Fill unused capacity only after every separated alternative is considered.
    for point in candidates:
        if point not in selected:
            selected.append(point)
            if len(selected) == options["strong_max_cells"]:
                break
    return selected


def refine_grid(context, settings, sources, cells_grid, search, refinement, workers=1, checkpoint_callback=None):
    """Refine one rectangular final-policy grid; input records stay unchanged."""
    _validate_grid(sources, cells_grid)
    if workers < 1:
        raise ValueError("workers must be positive")
    options = _options(refinement)
    grid = [list(row) for row in cells_grid]
    started = time.perf_counter()
    diagnostics = {"rounds": [], "refinement": options, "workers": workers, "global_optimality_certified": False, "secondary_selection_applied": False}
    manager = ProcessPoolExecutor(max_workers=workers, initializer=_worker_initialize, initargs=(sources[0]["profile"], sources[0]["r0"], search, options)) if workers > 1 else nullcontext(None)
    with manager as pool:
        _propagate(context, settings, sources, grid, search, options, pool, options["max_rounds"], "propagation", diagnostics, checkpoint_callback)
        initial_audit = _audit(context, settings, sources, grid, search, options, pool)
        diagnostics["after_propagation_max_scaled_gap"] = initial_audit["max_scaled_gap"]
        suspicious = [c for c in initial_audit["cells"] if c["scaled_gap"] > options["scaled_tolerance"] or c["policy_jump"] >= options["jump_trigger"]]
        selected = select_strong_coordinates(suspicious, options)
        diagnostics["strong_search_coordinates"] = [{"row_index": i, "budget_column": j, "total_index": sources[i]["total_index"], "budget_index": grid[i][j]["budget_index"]} for i, j in selected]
        diagnostics["suspicious_cell_count"] = len(suspicious)
        # Freeze every task before applying results; strong candidates can be
        # adjacent and must not depend on asynchronous worker completion order.
        tasks = list(_tasks(sources, grid, selected, strong=True))
        jobs = _map_jobs(context, settings, search, options, tasks, pool, chunksize=1)
        for (i, j), result in zip(selected, jobs, strict=True):
            grid[i][j] = _apply_result(grid[i][j], result)
        if checkpoint_callback is not None:
            checkpoint_callback(grid, diagnostics)
        _propagate(context, settings, sources, grid, search, options, pool, options["polish_rounds"], "post_strong_propagation", diagnostics, checkpoint_callback)
        diagnostics["final_budget_retention_count"] = _retain_lower_budget_policies(context, settings, sources, grid, search, options)
        diagnostics["final_audit"] = _audit(context, settings, sources, grid, search, options, pool)
        diagnostics["final_local_audit"] = _audit(context, settings, sources, grid, search, options, pool, local=True)
        diagnostics["pre_rescue_max_scaled_gap"] = diagnostics["final_audit"]["max_scaled_gap"]
        diagnostics["pre_rescue_local_scaled_gap"] = diagnostics["final_local_audit"]["max_scaled_gap"]
        diagnostics["rescue_triggered"] = max(diagnostics["pre_rescue_max_scaled_gap"], diagnostics["pre_rescue_local_scaled_gap"]) > options["acceptance_scaled_tolerance"] and options["rescue_rounds"] > 0
        # Every rescue round retunes all cells. An audit never silently installs
        # its improved candidates, and no unresolved local gap is waived.
        for round_index in range(options["rescue_rounds"] if diagnostics["rescue_triggered"] else 0):
            _propagate(context, settings, sources, grid, search, options, pool, 1, "unconditional_local_rescue", diagnostics, checkpoint_callback)
            diagnostics["final_budget_retention_count"] += _retain_lower_budget_policies(context, settings, sources, grid, search, options)
            diagnostics["final_audit"] = _audit(context, settings, sources, grid, search, options, pool)
            diagnostics["final_local_audit"] = _audit(context, settings, sources, grid, search, options, pool, local=True)
            if max(diagnostics["final_audit"]["max_scaled_gap"], diagnostics["final_local_audit"]["max_scaled_gap"]) <= options["acceptance_scaled_tolerance"]:
                break
    diagnostics["elapsed_seconds"] = time.perf_counter() - started
    diagnostics["status"] = "neighbor_and_local_stable" if diagnostics["final_audit"]["violating_count"] == 0 else "finite_round_limit_with_neighbor_gaps"
    diagnostics["warnings"] = [] if diagnostics["status"] == "neighbor_and_local_stable" else ["final_neighbor_dominance_remains"]
    if diagnostics["final_local_audit"]["max_scaled_gap"] > options["acceptance_scaled_tolerance"]:
        diagnostics["status"] = "finite_round_limit_with_local_gaps"
        diagnostics["warnings"].append("final_local_search_improvement_remains")
    diagnostics["strong_search_coverage_complete"] = len(suspicious) == len(selected)
    diagnostics["warnings"].append("finite_search_does_not_certify_global_optimality")
    if len(suspicious) > len(selected):
        diagnostics["warnings"].append("strong_search_cell_budget_exhausted")
    return grid, diagnostics
