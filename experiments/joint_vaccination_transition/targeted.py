"""Bounded competing-branch joint search; no image smoothing or secondary objective."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import time

import numpy as np
from scipy.optimize import LinearConstraint, differential_evolution, minimize

from .engine import JointEvaluation, policy_vector, source_context
from .grid_refinement import audit_grid_local_search, audit_grid_neighbors
from .refinement_run import check_local_audit

_WORKER = None


class AuditFailure(ValueError):
    def __init__(self, message, neighbor, local):
        super().__init__(message)
        self.audits = {"neighbor_audit": neighbor, "local_audit": local}


class StrictEvaluation(JointEvaluation):
    def evaluate(self, policy, *, strict=True):
        if len(self.cache) >= 256:
            self.cache.clear()
        return super().evaluate(policy, strict=True)

    def objective(self, policy):
        try:
            return self.evaluate(policy, strict=True)[0]
        except (RuntimeError, ValueError, ArithmeticError) as exc:
            self.failures.append(str(exc))
            raise


def donor_coordinates(i, j, distances=(1, 2, 4, 8)):
    return sorted({(a, b) for d in distances for a, b in ((i-d, j), (i+d, j), (i, j-d), (i, j+d)) if 0 <= a <= 100 and 0 <= b <= 100})


def distinct(values, tolerance=1e-6):
    result = []
    for value in values:
        value = np.asarray(value, dtype=float)
        if not any(np.max(np.abs(value-prior)) < tolerance for prior in result):
            result.append(value.copy())
    return result


def branch_starts(ev, incumbent, donors):
    """Include distant branches and exchange vaccine/NPI blocks before ranking."""
    policies = distinct([ev.repair(incumbent), *(ev.repair(p) for p in donors)])
    vaccines = distinct([p[:8] for p in policies])[:4]
    screening = distinct([p[8:] for p in policies])[:4]
    policies.extend(ev.repair(np.r_[v, n]) for v in vaccines for n in screening)
    policies.extend(ev.repair(np.r_[incumbent[:8], np.full(4, n)]) for n in (0., 1.))
    return distinct(policies)


def choose_strict_improvement(ev, incumbent, candidates):
    old_policy = policy_vector(incumbent)
    old_score = ev.evaluate(old_policy, strict=True)[0]
    best_score, best_policy, method = old_score, old_policy, "targeted_incumbent"
    for policy, label in candidates:
        if not ev.feasible(policy):
            raise ValueError("infeasible targeted candidate")
        score = ev.evaluate(policy, strict=True)[0]
        if score < best_score:
            best_score, best_policy, method = score, policy, label
    record = ev.record((best_score, best_policy, method))
    if best_score >= old_score or record["objective_per_capita"] >= incumbent["objective_per_capita"]:
        return incumbent, old_score, old_score
    return record, old_score, best_score


def _local(ev, initial, search):
    zero = ev.budget == 0
    expand = (lambda x: np.r_[np.zeros(8), x]) if zero else (lambda x: x)
    start, upper = (initial[8:], np.ones(4)) if zero else (initial, ev.upper)
    constraints = () if zero else {"type": "ineq", "fun": lambda x: ev.budget-ev.population_weights@x[:8], "jac": lambda x: np.r_[-ev.population_weights, np.zeros(4)]}
    fit = minimize(lambda x: ev.objective(expand(x)), start, method="SLSQP", bounds=list(zip(np.zeros_like(upper), upper)), constraints=constraints,
                   options={"maxiter": search["local_maxiter"], "ftol": search["local_ftol"], "eps": search["local_eps"]})
    raw = expand(fit.x)
    feasible = ev.feasible(raw)
    result = ev.repair(raw) if feasible else None
    return result, {"success": bool(fit.success), "status": int(fit.status), "iterations": int(fit.nit), "message": str(fit.message), "candidate_feasible": feasible, "start": initial.tolist(), "endpoint": None if result is None else result.tolist()}


def search_cell(context, settings, source, cell, donor_policies, search, *, strong=True):
    if cell["chosen_method"] == "analytic_sufficient":
        return cell
    start, cpu = time.perf_counter(), time.process_time()
    ev = StrictEvaluation(context, settings, source, cell["vaccine_budget"], search)
    incumbent = policy_vector(cell["joint"])
    starts = branch_starts(ev, incumbent, donor_policies) if strong else distinct([ev.repair(incumbent), *(ev.repair(p) for p in donor_policies)])
    candidates = [(p, "targeted_branch") for p in starts]
    # Do not rank away distinct distant branches before giving them a local run.
    traces = []
    for initial in starts:
        endpoint, trace = _local(ev, initial, search)
        traces.append(trace)
        if endpoint is not None:
            candidates.append((endpoint, "targeted_branch_local"))
    repeats = []
    if strong:
        for repeat in range(search["de_repeats"]):
            seed = search["seed"] + source["chunk_index"]*1000000 + source["total_index"]*1000 + cell["budget_index"]*3 + repeat
            rng = np.random.default_rng(seed)
            # Fixed population has explicit branch representation and independent random fill.
            pool = [p.copy() for p in starts[:search["de_population"]//2]]
            while len(pool) < search["de_population"]:
                pool.append(ev.repair(ev.upper*rng.random(12)))
            zero = ev.budget == 0
            expand = (lambda x: np.r_[np.zeros(8), x]) if zero else (lambda x: x)
            initial, upper = (np.asarray(pool)[:, 8:], np.ones(4)) if zero else (np.asarray(pool), ev.upper)
            constraint = () if zero else LinearConstraint(np.r_[ev.population_weights, np.zeros(4)][None, :], -np.inf, ev.budget)
            fit = differential_evolution(lambda x: ev.objective(expand(x)), list(zip(np.zeros_like(upper), upper)), constraints=constraint, init=initial,
                                         maxiter=search["de_maxiter"], tol=search["de_tol"], atol=search["de_atol"], polish=False, seed=seed, workers=1)
            raw = expand(fit.x)
            if not ev.feasible(raw):
                raise ValueError("targeted DE produced no feasible endpoint")
            endpoint = ev.repair(raw)
            candidates.append((endpoint, f"targeted_DE_{repeat}"))
            polished, trace = _local(ev, endpoint, search)
            traces.append(trace)
            if polished is not None:
                candidates.append((polished, f"targeted_DE_{repeat}_local"))
            repeats.append({"seed": seed, "success": bool(fit.success), "iterations": int(fit.nit), "message": str(fit.message), "endpoint": endpoint.tolist(),
                            "strict_scaled_score": min(ev.evaluate(p, strict=True)[0] for p in (endpoint, polished) if p is not None)})
    chosen, old_score, score = choose_strict_improvement(ev, cell["joint"], candidates)
    if ev.failures:
        raise ValueError("numerical failures in targeted search")
    updated = deepcopy(cell)
    updated["joint"] = deepcopy(chosen)
    elapsed, consumed = time.perf_counter()-start, time.process_time()-cpu
    for key, value in (("elapsed_seconds", elapsed), ("cpu_seconds", consumed), ("evaluations", ev.calls)):
        updated[key] = cell[key] + value
    history = list(cell.get("targeted_search", []))
    history.append({"strong": strong, "initial_strict_scaled_score": old_score, "final_strict_scaled_score": score, "candidate_count": len(candidates),
                    "distinct_branch_starts": len(starts), "local_attempts": traces, "DE_repeats": repeats, "evaluations": ev.calls,
                    "elapsed_seconds": elapsed, "cpu_seconds": consumed, "evaluation_failure_count": 0,
                    "warnings": (["local_search_unsuccessful"] if any(not t["success"] for t in traces) else []) + (["DE_search_limit"] if any(not t["success"] for t in repeats) else []),
                    "secondary_selection_applied": False, "global_optimality_certified": False})
    updated["targeted_search"] = history
    ev.cache.clear()
    return updated


def _initialize(profile, r0, search):
    global _WORKER
    settings, context = source_context(profile, r0)
    _WORKER = context, settings, search


def _job(task):
    context, settings, search = _WORKER
    source, cell, donors, strong = task
    return search_cell(context, settings, source, cell, donors, search, strong=strong)


def refine_selected(sources, cells, selected, search, workers, checkpoint=None, completed_passes=0):
    grid = [list(row) for row in cells]
    selected = sorted(set(map(tuple, selected)))
    if any(not 0 <= i <= 100 or not 0 <= j <= 100 for i,j in selected):
        raise ValueError("target coordinate outside the fixed grid")
    if search["de_repeats"] != 2 or not 1 <= workers <= 192:
        raise ValueError("expected two independent DE repeats and bounded workers")
    with ProcessPoolExecutor(max_workers=workers, initializer=_initialize, initargs=(sources[0]["profile"], sources[0]["r0"], search)) as pool:
        for pass_index in range(completed_passes, 3):
            # Freeze all donors for each pass; completion order cannot choose the branch.
            distances = (1, 2, 4, 8) if pass_index == 0 else (1,)
            tasks = [(sources[i], grid[i][j], [policy_vector(grid[a][b]["joint"]) for a,b in donor_coordinates(i,j,distances)], pass_index==0) for i,j in selected]
            for offset in range(0, len(tasks), workers):
                # A failure drains this finite issued batch and starts no later batch.
                batch = tasks[offset:offset+workers]
                for (i,j), result in zip(selected[offset:offset+workers], pool.map(_job, batch, chunksize=1), strict=True):
                    grid[i][j] = result
            if checkpoint:
                checkpoint(grid, pass_index+1)
    return grid


def audit_grid(sources, grid, search, workers, local_maxiter=600):
    settings, context = source_context(sources[0]["profile"], sources[0]["r0"])
    options = {"local_starts": 5, "local_maxiter": local_maxiter, "acceptance_scaled_tolerance": 1e-6}
    neighbor = audit_grid_neighbors(context, settings, sources, grid, search, options, workers=workers)
    local = audit_grid_local_search(context, settings, sources, grid, search, options, workers=workers)
    if neighbor["evaluation_failure_count"] != 0 or not np.isfinite(neighbor["max_scaled_gap"]) or neighbor["max_scaled_gap"] > 1e-6:
        raise AuditFailure("final grid fails independent direct-neighbor audit", neighbor, local)
    try:
        check_local_audit(local, grid, 1e-6)
    except ValueError as exc:
        raise AuditFailure(str(exc), neighbor, local) from exc
    return neighbor, local
