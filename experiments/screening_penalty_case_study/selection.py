"""Cross-check all objectives and penalties using one strictly replayed pool."""

from __future__ import annotations

from dataclasses import dataclass, field
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import minimize

from experiments.free_screening_dynamics.configuration import OBJECTIVES, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from .artifacts import provenance, trajectory_key
from .configuration import PENALTIES, Settings
from .optimization import BOUNDS, FEASIBILITY_TOLERANCE, MINIMUM_TOTAL, PENALTY_TIE_TOLERANCE, _penalty_gradient, penalty_values


@dataclass
class Candidate:
    rates: np.ndarray
    evaluation: object
    penalties: dict
    origins: list[dict] = field(default_factory=list)

    def score(self, objective):
        return float(self.evaluation.normalized_totals[objective][1])


def _best_candidate(candidates, objective, baseline_score, cap, penalty):
    """Select minimum penalty, then lower burden within numerical penalty ties."""
    feasible = [candidate for candidate in candidates if candidate.score(objective) / baseline_score - 1.0 <= cap + FEASIBILITY_TOLERANCE
                and candidate.penalties[penalty] is not None]
    if not feasible:
        raise RuntimeError(f"no shared candidate satisfies {objective}/{penalty}/{cap}")
    best_penalty = min(candidate.penalties[penalty] for candidate in feasible)
    tied = [candidate for candidate in feasible if candidate.penalties[penalty] <= best_penalty + PENALTY_TIE_TOLERANCE]
    # Including penalty as the second key also excludes exact Pareto domination.
    return min(tied, key=lambda candidate: (candidate.score(objective), candidate.penalties[penalty]))


def _refine_candidate(initial, objective, baseline_score, cap, penalty, add_candidate, weights, maxiter):
    origin = {"type": "local_refinement", "objective": objective, "kind": penalty, "loss_cap": cap,
              "initial_screening_rates": initial.rates.tolist()}

    def score(rates):
        return add_candidate(rates, origin).score(objective) / baseline_score

    if penalty == "baseline":
        result = minimize(score, initial.rates, method="SLSQP", bounds=BOUNDS,
                          options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7})
    else:
        def penalty_score(rates):
            value = penalty_values(rates, weights)[penalty]
            return 1e6 if value is None else value

        constraints = [{"type": "ineq", "fun": lambda rates: 1.0 + cap - score(rates)}]
        if penalty != "total":
            constraints.append({"type": "ineq", "fun": lambda rates: float(weights @ rates) - 10.0 * MINIMUM_TOTAL, "jac": lambda _rates: weights})
        result = minimize(penalty_score, initial.rates, method="SLSQP", bounds=BOUNDS, constraints=constraints,
                          jac=lambda rates: _penalty_gradient(rates, weights, penalty),
                          options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7})
    candidate = add_candidate(np.clip(result.x, 0.0, 1.0), origin)
    return {**origin, "success": bool(result.success), "status": int(result.status), "message": str(result.message),
            "iterations": int(result.nit), "evaluations": int(result.nfev), "candidate_screening_rates": candidate.rates.tolist(),
            "initial_normalized_objective": initial.score(objective), "candidate_normalized_objective": candidate.score(objective),
            "initial_penalty": None if penalty == "baseline" else initial.penalties[penalty],
            "candidate_penalty": None if penalty == "baseline" else candidate.penalties[penalty]}


def _selected_row(candidate, original, baseline, objective, context):
    kind, cap = original["kind"], original["loss_cap"]
    baseline_score = baseline.score(objective)
    loss = candidate.score(objective) / baseline_score - 1.0
    residual = 0.0 if cap is None else loss - cap
    return {"policy_id": original["policy_id"], "objective": objective, "kind": kind, "loss_cap": cap,
            "screening_rates": candidate.rates.tolist(), "evaluation": candidate.evaluation.as_dict(context),
            "penalties": candidate.penalties, "actual_relative_loss": loss, "constraint_residual": residual,
            "feasible": bool(residual <= FEASIBILITY_TOLERANCE), "search_strict_relative_difference": 0.0,
            "search": {"method": "shared_candidate_pool_with_bounded_local_refinement", "global_optimality_certified": False},
            "selection_origin": {"candidate_key": trajectory_key(candidate.rates), "origins": candidate.origins,
                                 "original_policy_id": original["policy_id"], "original_screening_rates": original["screening_rates"],
                                 "changed_from_original": not np.array_equal(candidate.rates, original["screening_rates"])},
            "penalty_improvements": {name: {"absolute_reduction": None if baseline.penalties[name] is None or candidate.penalties[name] is None else baseline.penalties[name] - candidate.penalties[name],
                                              "relative_reduction": None if baseline.penalties[name] in (None, 0.0) or candidate.penalties[name] is None else (baseline.penalties[name] - candidate.penalties[name]) / baseline.penalties[name]}
                                     for name in PENALTIES}}


def select_policies(settings: Settings, *, local_maxiter: int = 60, refinement_rounds: int = 1) -> dict:
    """Return all 48 policies without writing or changing raw optimization files.

    Every raw and locally evaluated point belongs to one pool. Final baselines
    and policies are selected again after the last refinement, so a new baseline
    automatically tightens every loss cap. This certifies only pool comparisons.
    Set ``local_maxiter=0`` for a fast cross-check without further optimization.
    """
    if isinstance(local_maxiter, bool) or not isinstance(local_maxiter, int) or local_maxiter < 0:
        raise ValueError("local_maxiter must be a nonnegative integer")
    if isinstance(refinement_rounds, bool) or not isinstance(refinement_rounds, int) or refinement_rounds < 0:
        raise ValueError("refinement_rounds must be a nonnegative integer")
    started = time.perf_counter()
    source = provenance(settings, "optimization")
    context = build_experiment_context(settings.base, settings.r0)
    evaluator = PolicyEvaluator(context, settings.base)
    weights = context.screening_resource_weights
    pool: dict[bytes, Candidate] = {}

    def add_candidate(rates, origin):
        rates = np.asarray(rates, dtype=float)
        if rates.shape != (4,) or not np.isfinite(rates).all() or np.any((rates < 0.0) | (rates > 1.0)):
            raise ValueError("shared candidates require four finite screening rates in [0,1]")
        key = rates.tobytes()
        if key not in pool:
            pool[key] = Candidate(rates.copy(), evaluator.evaluate(rates, strict=True), penalty_values(rates, weights))
        candidate = pool[key]
        if origin not in candidate.origins:
            candidate.origins.append(origin)
        return candidate

    raw, source_hashes = {}, {}
    expected_identities = {("baseline", None)} | {(penalty, cap) for penalty in PENALTIES for cap in settings.loss_caps}
    for objective in OBJECTIVES:
        path = settings.output_root / "optimization" / f"{objective}.json"
        payload = json.loads(path.read_text(encoding="utf-8"))
        if payload.get("provenance") != source or payload.get("objective") != objective:
            raise ValueError(f"raw {objective} optimization provenance/identity mismatch")
        rows = payload["policies"]
        if len(rows) != len(expected_identities) or {(row["kind"], row["loss_cap"]) for row in rows} != expected_identities:
            raise ValueError(f"raw {objective} optimization lacks required strategy identities")
        raw[objective] = rows
        source_hashes[objective] = sha256_file(path)
        for row in rows:
            add_candidate(row["screening_rates"], {"type": "raw_optimization", "objective": objective, "policy_id": row["policy_id"]})
    raw_pool_count = len(pool)
    original_baselines = {objective: evaluator.evaluate(next(row for row in rows if row["kind"] == "baseline")["screening_rates"], strict=True).normalized_totals[objective][1]
                          for objective, rows in raw.items()}
    refinements = []
    if local_maxiter:
        for round_index in range(refinement_rounds):
            for objective in OBJECTIVES:
                baseline = min(pool.values(), key=lambda candidate: candidate.score(objective))
                if baseline.score(objective) < original_baselines[objective] * (1.0 - 1e-8):
                    diagnostic = _refine_candidate(baseline, objective, baseline.score(objective), None, "baseline", add_candidate, weights, local_maxiter)
                    refinements.append({"round": round_index + 1, **diagnostic})
                for penalty in PENALTIES:
                    for cap in settings.loss_caps:
                        baseline = min(pool.values(), key=lambda candidate: candidate.score(objective))
                        initial = _best_candidate(pool.values(), objective, baseline.score(objective), cap, penalty)
                        diagnostic = _refine_candidate(initial, objective, baseline.score(objective), cap, penalty, add_candidate, weights, local_maxiter)
                        refinements.append({"round": round_index + 1, **diagnostic})
    baselines = {objective: min(pool.values(), key=lambda candidate: candidate.score(objective)) for objective in OBJECTIVES}
    selected, dominated = [], []
    for objective, rows in raw.items():
        baseline = baselines[objective]
        for original in rows:
            cap, penalty = original["loss_cap"], original["kind"]
            candidate = baseline if cap is None else _best_candidate(pool.values(), objective, baseline.score(objective), cap, penalty)
            row = _selected_row(candidate, original, baseline, objective, context)
            if cap is not None:
                # Check exact two-coordinate dominance, not only penalty ranking.
                for alternative in pool.values():
                    value = alternative.penalties[penalty]
                    if value is None or alternative.score(objective) / baseline.score(objective) - 1.0 > cap + FEASIBILITY_TOLERANCE:
                        continue
                    if value <= candidate.penalties[penalty] and alternative.score(objective) <= candidate.score(objective) and (value < candidate.penalties[penalty] or alternative.score(objective) < candidate.score(objective)):
                        dominated.append(row["policy_id"])
                        break
            selected.append(row)
    if dominated:
        raise RuntimeError(f"shared-pool selection still contains dominated policies: {dominated}")
    return {"schema_version": "1.0", "provenance": source, "source_optimization_hashes": source_hashes,
            "selection_code_sha256": sha256_file(Path(__file__)), "policies": selected,
            "candidate_screening_rates": [candidate.rates.tolist() for candidate in pool.values()],
            "baseline_normalized_objectives": {objective: baselines[objective].score(objective) for objective in OBJECTIVES},
            "baseline_screening_rates": {objective: baselines[objective].rates.tolist() for objective in OBJECTIVES},
            "baseline_relative_changes_from_raw": {objective: baselines[objective].score(objective) / original_baselines[objective] - 1.0 for objective in OBJECTIVES},
            "selection_diagnostics": {"raw_candidate_count": raw_pool_count, "final_candidate_count": len(pool),
                                      "refinement_local_maxiter": local_maxiter, "refinement_rounds": refinement_rounds,
                                      "refinements": refinements, "pool_dominated_policy_count": len(dominated),
                                      "changed_policy_count": sum(row["selection_origin"]["changed_from_original"] for row in selected),
                                      "feasibility_tolerance": FEASIBILITY_TOLERANCE, "penalty_tie_tolerance": PENALTY_TIE_TOLERANCE,
                                      "global_optimality_certified": False, "elapsed_seconds": time.perf_counter() - started}}
