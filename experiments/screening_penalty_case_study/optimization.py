"""Four-age penalty minimization subject to a reopened final-state loss cap."""

from __future__ import annotations

from itertools import product
import json
import time

import numpy as np
from scipy.optimize import brentq, differential_evolution, minimize

from experiments.free_screening_dynamics.configuration import ExperimentSettings, OBJECTIVES, PROJECT_ROOT, sha256_file
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluator


PENALTIES = ("total", "fairness", "age")
AGE_PRIORITY = np.linspace(0.0, 1.0, 4)
BOUNDS = ((0.0, 1.0),) * 4
MINIMUM_TOTAL = 1e-12
FEASIBILITY_TOLERANCE = 1e-9
PENALTY_TIE_TOLERANCE = 1e-9


def penalty_values(screening_rates, population_weights) -> dict[str, float | None]:
    """Report allocation penalties; zero resources have no defined shares."""
    rates = np.asarray(screening_rates, dtype=float)
    weights = np.asarray(population_weights, dtype=float)
    if rates.shape != (4,) or weights.shape != (4,) or not np.all(np.isfinite(rates)) or not np.all(np.isfinite(weights)):
        raise ValueError("rates and population weights must be four finite values")
    if np.any((rates < 0.0) | (rates > 1.0)) or np.any(weights <= 0.0) or not np.isclose(weights.sum(), 1.0):
        raise ValueError("rates must be in [0,1] and population weights positive with sum one")
    total = float(weights @ rates)
    if total <= MINIMUM_TOTAL:
        return {"total": total, "fairness": None, "age": None}
    shares = weights * rates / total
    return {"total": total, "fairness": float(np.sum((shares - weights) ** 2 / weights)), "age": float(1.0 - AGE_PRIORITY @ shares)}


def _penalty_score(rates, weights, penalty):
    values = penalty_values(rates, weights)
    return 1e6 if values[penalty] is None else values[penalty]


def _penalty_gradient(rates, weights, penalty):
    total = float(weights @ rates)
    if penalty == "total":
        return weights.copy()
    if total <= MINIMUM_TOTAL:
        return np.zeros(4)
    if penalty == "fairness":
        second_moment = float(weights @ np.square(rates))
        return 2.0 * weights * (rates * total - second_moment) / total**3
    priority = float((weights * AGE_PRIORITY) @ rates)
    return weights * (priority - AGE_PRIORITY * total) / total**2


def _unique_rates(candidates):
    unique = {}
    for candidate in candidates:
        rates = np.asarray(candidate, dtype=float)
        if rates.shape != (4,) or not np.all(np.isfinite(rates)) or np.any(rates < -1e-9) or np.any(rates > 1.0 + 1e-9):
            continue
        rates = np.clip(rates, 0.0, 1.0)
        rates[rates == 0.0] = 0.0
        unique.setdefault(rates.tobytes(), rates)
    return list(unique.values())


def _starting_candidates(objective):
    """Existing artifacts supply proposals only; selected points are rescored."""
    objective_index = OBJECTIVES.index(objective)
    rates, scores, sources, baseline_candidates = [], [], [], []
    grid_root = PROJECT_ROOT / "outputs/screening_boundary_grid/v6_r0_3"
    for path in sorted(grid_root.glob("case_*.npz")):
        with np.load(path, allow_pickle=False) as payload:
            proposed = np.asarray(payload["screening_rates"], dtype=float).reshape(-1, 4)
            outcomes = np.asarray(payload["normalized_totals"], dtype=float)[:, :, 1, objective_index].reshape(-1)
            if proposed.shape[0] != outcomes.size or not np.isfinite(proposed).all() or not np.isfinite(outcomes).all():
                raise ValueError(f"invalid grid proposals in {path.name}")
            rates.append(proposed)
            scores.append(outcomes)
            baseline_candidates.append(proposed[int(np.argmin(outcomes))])
            sources.append(path.relative_to(PROJECT_ROOT).as_posix())
    old_path = PROJECT_ROOT / "outputs/free_screening_dynamics/v6/cells" / f"{objective}__r0_030.json"
    if old_path.is_file():
        old = json.loads(old_path.read_text(encoding="utf-8"))
        if np.isclose(old["context"]["target_r0"], 3.0):
            pair = old.get("result", old.get("results", {}))
            if "second_opt" not in pair:
                pair = old
            if "second_opt" in pair:
                baseline_candidates.append(pair["second_opt"]["evaluation"]["screening_rates"])
                sources.append(old_path.relative_to(PROJECT_ROOT).as_posix())
    return (np.concatenate(rates) if rates else np.empty((0, 4)), np.concatenate(scores) if scores else np.empty(0), _unique_rates(baseline_candidates), sources)


def _local_candidate(function, initial, maxiter, *, constraints=(), gradient=None):
    result = minimize(function, np.clip(initial, 0.0, 1.0), method="SLSQP", jac=gradient, bounds=BOUNDS, constraints=constraints,
                      options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7})
    diagnostic = {"success": bool(result.success), "status": int(result.status), "message": str(result.message), "iterations": int(result.nit), "evaluations": int(result.nfev)}
    return np.clip(result.x, 0.0, 1.0), diagnostic


def _baseline_search(score, proposals, rng, repeats, maxiter, popsize, local_maxiter, agreement_tolerance):
    candidates = _unique_rates([*product((0.0, 1.0), repeat=4), np.full(4, 0.5), *proposals])
    candidates.sort(key=score)
    scale = score(candidates[0])
    runs, diagnostics = [], []
    for _ in range(repeats):
        de_seed = int(rng.integers(0, 2**32 - 1))
        result = differential_evolution(lambda rates: score(rates) / scale, BOUNDS, seed=de_seed, maxiter=maxiter, popsize=popsize,
                                        tol=1e-8, atol=1e-10, polish=False, workers=1, updating="immediate")
        polished, local = _local_candidate(lambda rates: score(rates) / scale, result.x, local_maxiter)
        best = min((result.x, polished), key=score)
        runs.append(best)
        diagnostics.append({"seed": de_seed, "de_success": bool(result.success), "de_message": str(result.message), "de_iterations": int(result.nit), "local": local, "normalized_objective": score(best)})
    local_runs = []
    for initial in _unique_rates([*candidates[:8], *rng.uniform(size=(4, 4))]):
        polished, local = _local_candidate(lambda rates: score(rates) / scale, initial, local_maxiter)
        best = min((initial, polished), key=score)
        candidates.append(best)
        local_runs.append({**local, "normalized_objective": score(best)})
    selected = min([*runs, *candidates], key=score)
    best_score = score(selected)
    gaps = [max(0.0, score(rates) / best_score - 1.0) for rates in runs]
    return selected, {"method": "independent_de_restarts_and_multistart_slsqp", "de_runs": diagnostics, "local_runs": local_runs,
                      "independent_relative_gaps": gaps, "relative_agreement_tolerance": agreement_tolerance,
                      "all_de_restarts_agree": all(gap <= agreement_tolerance for gap in gaps),
                      "global_optimality_certified": False}


def _grid_penalty_starts(grid_rates, grid_scores, baseline_score, cap, weights, penalty, count):
    feasible = grid_rates[grid_scores <= baseline_score * (1.0 + cap)]
    if not feasible.size:
        return []
    totals = feasible @ weights
    if penalty == "total":
        values = totals
    else:
        positive = totals > MINIMUM_TOTAL
        feasible, totals = feasible[positive], totals[positive]
        shares = feasible * weights / totals[:, None]
        values = np.sum((shares - weights) ** 2 / weights, axis=1) if penalty == "fairness" else 1.0 - shares @ AGE_PRIORITY
    order = np.argsort(values, kind="stable")
    selected = []
    for index in order:
        rates = feasible[index]
        if not any(np.max(np.abs(rates - previous)) < 0.03 for previous in selected):
            selected.append(rates)
            if len(selected) >= count:
                break
    return selected


def _restore_roundoff_feasibility(candidate, baseline, relative_score, cap):
    violation = relative_score(candidate) - 1.0 - cap
    if violation <= 0.0:
        return candidate
    if violation > 1e-6:
        return None
    margin = min(1e-10, cap / 1000.0)
    fraction = brentq(lambda value: relative_score(baseline + value * (candidate - baseline)) - 1.0 - cap + margin, 0.0, 1.0, xtol=1e-14)
    return np.clip(baseline + fraction * (candidate - baseline), 0.0, 1.0)


def _penalty_search(score, baseline, baseline_score, cap, penalty, weights, starts, local_maxiter):
    relative_score = lambda rates: score(rates) / baseline_score
    penalty_score = lambda rates: _penalty_score(rates, weights, penalty)
    constraints = [{"type": "ineq", "fun": lambda rates: 1.0 + cap - relative_score(rates)}]
    if penalty != "total":
        constraints.append({"type": "ineq", "fun": lambda rates: float(weights @ rates) - 10.0 * MINIMUM_TOTAL, "jac": lambda _rates: weights})
    candidates, diagnostics = [baseline.copy()], []
    for initial in _unique_rates(starts):
        if relative_score(initial) <= 1.0 + cap and (penalty == "total" or weights @ initial > MINIMUM_TOTAL):
            candidates.append(initial)
        candidate, diagnostic = _local_candidate(penalty_score, initial, local_maxiter, constraints=constraints,
                                                  gradient=lambda rates: _penalty_gradient(rates, weights, penalty))
        retained = _restore_roundoff_feasibility(candidate, baseline, relative_score, cap)
        valid = retained is not None and (penalty == "total" or weights @ retained > MINIMUM_TOTAL)
        if valid:
            candidates.append(retained)
        diagnostics.append({**diagnostic, "retained_feasible": bool(valid), "penalty": penalty_score(retained) if valid else None,
                            "relative_loss": relative_score(candidate) - 1.0})
    best_penalty = min(penalty_score(rates) for rates in candidates)
    selected = min((rates for rates in candidates if penalty_score(rates) <= best_penalty + PENALTY_TIE_TOLERANCE), key=score)
    return selected, {"method": "multistart_slsqp_with_strict_feasibility_replay", "start_count": len(diagnostics), "runs": diagnostics,
                      "best_penalty": penalty_score(selected), "penalty_tie_tolerance": PENALTY_TIE_TOLERANCE,
                      "successful_local_runs": sum(run["success"] for run in diagnostics), "global_optimality_certified": False}


def _policy_row(context, evaluator, objective, rates, kind, cap, baseline_score, search):
    evaluation = evaluator.evaluate(rates, strict=True)
    loss = evaluation.normalized_totals[objective][1] / baseline_score - 1.0
    residual = 0.0 if cap is None else loss - cap
    policy_id = f"{objective}__baseline" if cap is None else f"{objective}__{kind}__loss_{int(round(cap * 1000000)):06d}ppm"
    search_evaluation = evaluator.evaluate(rates, strict=False)
    return {"policy_id": policy_id, "kind": kind, "loss_cap": cap, "screening_rates": evaluation.screening_rates.tolist(),
            "evaluation": evaluation.as_dict(context), "penalties": penalty_values(rates, context.screening_resource_weights),
            "actual_relative_loss": float(loss), "constraint_residual": float(residual), "feasible": bool(residual <= FEASIBILITY_TOLERANCE),
            "search_strict_relative_difference": float(abs(search_evaluation.normalized_totals[objective][1] - evaluation.normalized_totals[objective][1]) / baseline_score),
            "search": search}


def optimize_objective(context: ExperimentContext, settings: ExperimentSettings, objective: str, *, loss_caps=(0.001, 0.005, 0.01, 0.02, 0.05), baseline_repeats=5, de_maxiter=240, de_popsize=12, penalty_starts=20, local_maxiter=300, seed=20260915) -> dict:
    """Find a best-known baseline and three allocation policies at each cap."""
    started = time.perf_counter()
    if objective not in OBJECTIVES or not np.isclose(context.target_r0, 3.0) or settings.version != "v6":
        raise ValueError("the penalty case study requires a declared objective, v6, and R0=3")
    caps = tuple(float(cap) for cap in loss_caps)
    if not caps or any(not np.isfinite(cap) or cap <= 0.0 for cap in caps) or tuple(sorted(set(caps))) != caps:
        raise ValueError("loss caps must be distinct increasing finite positive fractions")
    if min(baseline_repeats, de_maxiter, de_popsize, penalty_starts, local_maxiter) < 1:
        raise ValueError("all search counts must be positive")
    evaluator = PolicyEvaluator(context, settings)
    minimum_seen = [np.inf, None]

    def score(rates):
        value = float(evaluator.evaluate(rates, strict=True).normalized_totals[objective][1])
        if value < minimum_seen[0]:
            minimum_seen[:] = [value, np.asarray(rates, dtype=float).copy()]
        return value

    rng = np.random.default_rng(seed + 1000 * OBJECTIVES.index(objective))
    grid_rates, grid_scores, proposals, sources = _starting_candidates(objective)
    source_hashes = {source: sha256_file(PROJECT_ROOT / source) for source in sources}
    baseline, baseline_search = _baseline_search(score, proposals, rng, baseline_repeats, de_maxiter, de_popsize, local_maxiter, min(caps) / 10.0)
    score(baseline)
    baseline = min((baseline, minimum_seen[1]), key=score).copy()
    repairs = []
    for pass_index in range(3):
        baseline_score = score(baseline)
        policies = [_policy_row(context, evaluator, objective, baseline, "baseline", None, baseline_score, baseline_search)]
        for penalty_index, penalty in enumerate(PENALTIES):
            previous = baseline.copy()
            for cap_index, cap in enumerate(caps):
                independent_rng = np.random.default_rng(seed + 1000 * OBJECTIVES.index(objective) + 100 * penalty_index + cap_index + 1)
                grid_starts = _grid_penalty_starts(grid_rates, grid_scores, baseline_score, cap, context.screening_resource_weights, penalty, max(2, penalty_starts // 4))
                starts = _unique_rates([baseline, previous, *grid_starts, *independent_rng.uniform(size=(penalty_starts, 4))])[:penalty_starts]
                selected, diagnostic = _penalty_search(score, baseline, baseline_score, cap, penalty, context.screening_resource_weights, starts, local_maxiter)
                diagnostic["seed"] = seed + 1000 * OBJECTIVES.index(objective) + 100 * penalty_index + cap_index + 1
                policies.append(_policy_row(context, evaluator, objective, selected, penalty, cap, baseline_score, diagnostic))
                previous = selected
        if minimum_seen[0] >= baseline_score * (1.0 - 1e-8):
            break
        improved, diagnostic = _local_candidate(lambda rates: score(rates) / baseline_score, minimum_seen[1], local_maxiter)
        baseline = min((improved, minimum_seen[1]), key=score).copy()
        repairs.append({"pass": pass_index + 1, "previous_normalized_objective": baseline_score, "repaired_normalized_objective": score(baseline), "local": diagnostic})
    else:
        raise RuntimeError("baseline kept improving after three penalty sweeps; no stable comparison was saved")
    baseline_search["repairs"] = repairs
    baseline_search["independent_relative_gaps"] = [max(0.0, run["normalized_objective"] / baseline_score - 1.0) for run in baseline_search["de_runs"]]
    baseline_search["all_de_restarts_agree"] = all(gap <= baseline_search["relative_agreement_tolerance"] for gap in baseline_search["independent_relative_gaps"])
    warnings = [] if baseline_search["all_de_restarts_agree"] else ["independent_baseline_searches_do_not_all_agree_at_declared_relative_tolerance"]
    warnings.extend(f"{row['policy_id']}:no_successful_local_runs_feasible_candidate_retained" for row in policies[1:] if row["search"].get("successful_local_runs") == 0)
    baseline_penalties = policies[0]["penalties"]
    for row in policies:
        row["penalty_improvements"] = {name: {"absolute_reduction": None if baseline_penalties[name] is None or row["penalties"][name] is None else baseline_penalties[name] - row["penalties"][name],
                                                   "relative_reduction": None if baseline_penalties[name] in (None, 0.0) or row["penalties"][name] is None else (baseline_penalties[name] - row["penalties"][name]) / baseline_penalties[name]}
                                       for name in PENALTIES}
    return {"objective": objective, "r0": 3.0, "loss_caps": list(caps), "baseline": {"screening_rates": baseline.tolist(), "normalized_objective": baseline_score, "search": baseline_search},
            "policies": policies, "candidate_sources": sources, "candidate_source_hashes": source_hashes, "candidate_source_contract": "proposals only; all retained candidates recomputed with current strict evaluator",
            "warnings": warnings,
            "feasibility_tolerance": FEASIBILITY_TOLERANCE, "elapsed_seconds": time.perf_counter() - started}
