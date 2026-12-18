"""Review free-screening minima on both sides of the withdrawal threshold."""

from __future__ import annotations

from dataclasses import replace
import math

import numpy as np
from scipy.optimize import NonlinearConstraint, brentq, differential_evolution, minimize
from scipy.stats import qmc

from experiments.free_screening_dynamics.model import PolicyEvaluator
from experiments import free_screening_susceptible_ensemble as original
if hasattr(original, "__path__"):
    from experiments.free_screening_susceptible_ensemble import free_screening_susceptible_ensemble as original
from src.final_state import reproduction_number_after_terminal
from src.optimizers import deterministic_cell_seed


BOUNDS = ((0.0, 1.0),) * 4
BRANCH_GAP = 1e-8
STRICT_CTOL = 1e-13
AUDIT_CTOL = 5e-14
DE_ITERATIONS = 128
DE_POPULATION = 12
DE_REPEATS = 2
SOBOL_POINTS = 64
LOCAL_STARTS = 12
LOCAL_ITERATIONS = 300
OBJECTIVE_FIELDS = {"cumulative_infections": "final_infections", "deaths": "final_deaths"}


def _strict_evaluator(context, settings, ctol):
    return PolicyEvaluator(context, replace(settings, model=replace(settings.model, strict_ctol=ctol)))


def replay_policy(context, settings, rates, *, ctol=STRICT_CTOL):
    """Evaluate an exact policy under the inherited terminal-solution convention."""
    evaluator = _strict_evaluator(context, settings, ctol)
    return original.result_values(context, evaluator.evaluate(rates, strict=True))


def acceptance_margin(incumbent_replays, candidate_replays):
    """Guard against terminal-state numerical variation between replays."""
    return max(1e-12, 8 * abs(incumbent_replays[0] - incumbent_replays[1]),
               8 * abs(candidate_replays[0] - candidate_replays[1]))


def _distinct(rates):
    """Keep the original floating-point values of distinct start vectors."""
    keep = {}
    for rate in rates:
        key = tuple(np.round(rate, decimals=10))
        keep.setdefault(key, np.asarray(rate, dtype=float))
    return list(keep.values())


def _certificate(entry):
    return {"source": entry["source"], "rates": entry["rates"].tolist(),
            "search_score": entry["score"], "search_reff": entry["reff"]}


def _strict_candidates(context, settings, field, candidates, side):
    """Replay shortlisted points and retain only points still on the claimed side."""
    verified = []
    rejected = []
    unique = set()
    for entry in sorted(candidates, key=lambda item: item["score"]):
        key = tuple(entry["rates"])
        if key in unique:
            continue
        unique.add(key)
        try:
            primary = replay_policy(context, settings, entry["rates"])
            audit = replay_policy(context, settings, entry["rates"], ctol=AUDIT_CTOL)
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as error:
            rejected.append({**_certificate(entry), "reason": str(error)})
            continue
        reffs = [states["post_withdrawal_reff"] for states in (primary, audit)]
        if side and any(side * (reff - 1) < BRANCH_GAP / 2 for reff in reffs):
            rejected.append({**_certificate(entry), "reason": "strict replay changed branch", "strict_reffs": reffs})
            continue
        verified.append({"source": entry["source"], "rates": entry["rates"].tolist(),
                         "scores": [primary[field], audit[field]], "reffs": reffs, "values": audit})
        if len(verified) == 12:
            break
    return verified, rejected


def _contour_candidates(anchors, reff):
    """Bracket the withdrawal contour with monotone coordinate-wise shifts."""
    candidates = {}
    for target in (1 - 4 * BRANCH_GAP, 1.0, 1 + 4 * BRANCH_GAP):
        rates = []
        for anchor in anchors:
            def difference(shift):
                return reff(np.clip(anchor + shift, 0.0, 1.0)) - target

            shift = brentq(difference, -1.0, 1.0, xtol=1e-12)
            rates.append(np.clip(anchor + shift, 0.0, 1.0))
        candidates[target] = _distinct(rates)
    return candidates


def _branch_search(context, settings, field, side, anchors, projected, point, seed):
    """Run independent global seeds and polish distinct feasible starts."""
    def residual(rates):
        return side * (point(rates)[1] - 1.0) - BRANCH_GAP

    def objective(rates):
        return point(rates)[0] * 1000.0

    initial = _distinct([*anchors, *projected])
    feasible = [rates for rates in initial if residual(rates) >= 0.0]
    candidates = []

    def retain(rates, source):
        score, reff = point(rates)
        if side * (reff - 1.0) >= BRANCH_GAP:
            candidates.append({"source": source, "rates": rates, "score": score, "reff": reff})

    for index, rates in enumerate(feasible):
        retain(rates, f"screened_start_{index}")
    if len(feasible) < LOCAL_STARTS:
        raise RuntimeError(f"insufficient feasible starts on withdrawal branch {side}")

    runs = []
    constraint = NonlinearConstraint(residual, 0.0, np.inf)
    for repeat in range(DE_REPEATS):
        search_seed = seed(f"branch-{side}-de-{repeat}")
        result = differential_evolution(objective, BOUNDS, constraints=(constraint,), seed=search_seed, x0=feasible[repeat],
                                        maxiter=DE_ITERATIONS, popsize=DE_POPULATION, tol=1e-8, atol=1e-10,
                                        polish=False)
        runs.append({"seed": search_seed, "start": feasible[repeat].tolist(), "success": bool(result.success), "message": str(result.message),
                     "iterations": int(result.nit), "evaluations": int(result.nfev), "rates": result.x.tolist(),
                     "feasible": bool(residual(result.x) >= 0.0)})
        retain(result.x, f"differential_evolution_{repeat}")

    ordered = sorted(candidates, key=lambda candidate: candidate["score"])
    starts = _distinct([candidate["rates"] for candidate in ordered[:12]] + feasible + [candidate["rates"] for candidate in ordered])
    starts = starts[:LOCAL_STARTS]
    local = []
    for index, start in enumerate(starts):
        result = minimize(objective, start, method="SLSQP", bounds=BOUNDS,
                          constraints=({"type": "ineq", "fun": residual},),
                          options={"maxiter": LOCAL_ITERATIONS, "ftol": 1e-12, "eps": 1e-8})
        local.append({"start": start.tolist(), "rates": result.x.tolist(), "success": bool(result.success),
                      "status": int(result.status), "message": str(result.message), "iterations": int(result.nit),
                      "feasible": bool(residual(result.x) >= 0.0)})
        if result.success and np.all((result.x >= 0.0) & (result.x <= 1.0)):
            retain(result.x, f"slsqp_{index}")

    verified, rejected = _strict_candidates(context, settings, field, candidates, side)
    if not verified or not all(run["feasible"] for run in runs):
        raise RuntimeError(f"independent branch search did not verify a feasible policy on side {side}")
    return {"side": side, "design_size": len(initial), "projected_starts": len(projected),
            "feasible_starts": len(feasible), "distinct_starts": [start.tolist() for start in starts],
            "global_runs": runs, "local_runs": local, "verified": verified, "rejected": rejected}


def review_policy(context, settings, objective, sample_id, incumbent_rates, nominal_objective=None):
    """Search across the critical contour and adopt a replay-confirmed improvement."""
    field = OBJECTIVE_FIELDS[objective]
    incumbent_rates = np.asarray(incumbent_rates, dtype=float)
    incumbent_primary = replay_policy(context, settings, incumbent_rates)
    incumbent = replay_policy(context, settings, incumbent_rates, ctol=AUDIT_CTOL)
    incumbent_scores = [incumbent_primary[field], incumbent[field]]
    nominal = incumbent_scores[0] if nominal_objective is None else float(nominal_objective)
    if not math.isfinite(nominal):
        raise ValueError("the archived minimum is not finite")

    evaluator = PolicyEvaluator(context, settings)

    def point(rates):
        evaluated = evaluator.evaluate(np.clip(rates, 0.0, 1.0))
        reff = reproduction_number_after_terminal(context.initial_state, evaluated.cumulative_states[0], context.open_parameters)
        return evaluated.normalized_totals[objective][1], reff

    def seed(stage):
        key = {"study": "susceptible_critical_review_v1", "r0": int(context.target_r0), "objective": objective, "sample_id": int(sample_id)}
        return deterministic_cell_seed(key, stage, base_seed=settings.search.base_seed)

    sobol_seed = seed("sobol")
    design = qmc.Sobol(d=4, scramble=True, seed=sobol_seed).random_base2(int(math.log2(SOBOL_POINTS)))
    anchors = [np.zeros(4), np.ones(4), incumbent_rates, *design]
    low, high = (point(rates)[1] for rates in anchors[:2])
    if not low < 1 - 4 * BRANCH_GAP < 1 + 4 * BRANCH_GAP < high:
        raise RuntimeError(f"withdrawal threshold not bracketed: post Reff endpoints {low}, {high}")
    projected = _contour_candidates(anchors, lambda rates: point(rates)[1])
    branch_results = {name: _branch_search(context, settings, field, side, anchors, projected[1 + side * 4 * BRANCH_GAP], point, seed)
                      for name, side in (("subcritical", -1), ("supercritical", 1))}

    boundary = []
    for rates in projected[1.0]:
        score, reff = point(rates)
        boundary.append({"source": "critical_projection", "rates": rates, "score": score, "reff": reff})
    verified, rejected = _strict_candidates(context, settings, field, boundary, 0)
    ranked = sorted([*verified, *(candidate for branch in branch_results.values() for candidate in branch["verified"])],
                    key=lambda candidate: (max(candidate["scores"]), min(candidate["scores"])))
    reference_floor = min(*incumbent_scores, nominal)
    best = ranked[0]
    for candidate in ranked:
        if max(candidate["scores"]) + acceptance_margin(incumbent_scores, candidate["scores"]) < reference_floor:
            best = candidate
            break
    margin = acceptance_margin(incumbent_scores, best["scores"])
    updated = bool(max(best["scores"]) + margin < reference_floor)
    selected = best["values"] if updated else incumbent
    return {"incumbent_rates": incumbent_rates.tolist(), "selected_rates": best["rates"] if updated else incumbent_rates.tolist(),
            "incumbent": incumbent, "selected": selected, "updated": updated, "improvement": incumbent[field] - selected[field],
            "search": {"sobol_seed": sobol_seed, "branch_gap": BRANCH_GAP, "replay_ctol": [STRICT_CTOL, AUDIT_CTOL],
                       "incumbent_scores": incumbent_scores, "selected_scores": best["scores"] if updated else incumbent_scores,
                       "nominal_objective": nominal, "numerical_margin": margin, "best_candidate": best,
                       "branches": branch_results, "critical": {"projected_starts": len(boundary), "verified": verified, "rejected": rejected}}}
