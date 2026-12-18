"""Fixed-total second-final closure search for one experiment coordinate."""

from __future__ import annotations

import time
from typing import Any

import numpy as np

from experiments.second_wave_dynamics.model import ExperimentContext, PolicyEvaluator
from src.optimizers import OptimizationConstraint, OptimizationProblem, fixed_total_starts, minimize_slsqp_multistart

from .configuration import ExperimentSettings


BOUNDS = ((0.0, 1.0),) * 3


def _check_coordinate(context: ExperimentContext, settings: ExperimentSettings, objective: str, r0_index: int, total_index: int) -> None:
    if objective not in settings.objectives:
        raise ValueError(f"unknown objective: {objective}")
    if not 0 <= int(r0_index) < len(settings.r0_values) or not 0 <= int(total_index) < len(settings.closure_totals):
        raise IndexError("experiment grid index is out of range")
    target_r0 = settings.r0_values[int(r0_index)]
    if not np.isclose(context.target_r0, target_r0, rtol=0.0, atol=1e-12):
        raise ValueError(f"context R0 {context.target_r0} does not match grid R0 {target_r0}")


def _local_options(settings: ExperimentSettings) -> dict[str, float | int]:
    return {"maxiter": settings.search.slsqp_max_iterations, "ftol": settings.search.slsqp_ftol, "eps": settings.search.slsqp_eps}


def optimize_second_opt(context: ExperimentContext, settings: ExperimentSettings, objective: str, r0_index: int, total_index: int) -> dict[str, Any]:
    """Minimize reopened second-final burden at one exact weighted closure total."""
    started = time.perf_counter()
    _check_coordinate(context, settings, objective, r0_index, total_index)
    total = float(settings.closure_totals[int(total_index)])
    weights = np.asarray(context.resource_weights, dtype=float)
    evaluator = PolicyEvaluator(context, settings)
    agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)

    if total_index in {0, len(settings.closure_totals) - 1}:
        closure = np.full(3, total, dtype=float)
        evaluation = evaluator.evaluate(closure, strict=True)
        score = float(evaluation.normalized_totals[objective][1])
        method = "singleton_direct_evaluation"
        search_agreement = True
        run_best_scores = [score]
        errors = [None]
        start_count = 1
    else:
        starts = fixed_total_starts(weights, total, max_starts=settings.search.fixed_slsqp_start_count)
        constraint = OptimizationConstraint("eq", lambda closure: float(weights @ closure - total), gradient=lambda _closure: weights.copy())
        problem = OptimizationProblem(initial=starts[0], objective=evaluator.objective(objective, "second"), bounds=BOUNDS, constraints=(constraint,))
        numerical = minimize_slsqp_multistart(
            problem,
            starts,
            strict_objective=evaluator.objective(objective, "second", strict=True),
            local_options=_local_options(settings),
            agreement_tolerance=agreement_tolerance,
        )
        evaluation = evaluator.evaluate(numerical.solution, strict=True)
        closure = np.asarray(evaluation.closure, dtype=float)
        score = float(evaluation.normalized_totals[objective][1])
        method = "feasible_multistart_slsqp"
        search_agreement = bool(numerical.search_agreement)
        run_best_scores = [None if value is None else float(value) for value in numerical.run_best_scores]
        errors = list(numerical.errors)
        start_count = len(starts)

    selected_total = float(weights @ closure)
    if abs(selected_total - total) > 1e-8:
        raise RuntimeError("strict second-opt solution violates its closure-total constraint")
    strict_payload = evaluation.as_dict(context)
    return {
        "success": True,
        "status": "validated_consensus" if search_agreement else "validated_unresolved_consensus",
        "optimized_objective": objective,
        "optimized_phase": "second_after_reopening",
        "closure": closure.tolist(),
        "closure_total": selected_total,
        "target_closure_total": total,
        "resource_residual": selected_total - total,
        "normalized_objective": score,
        "absolute_objective": context.total_population * score,
        "method": method,
        "search_agreement": search_agreement,
        "agreement_absolute_tolerance": settings.search.agreement_absolute_tolerances[objective],
        "agreement_normalized_tolerance": agreement_tolerance,
        "start_count": start_count,
        "run_best_scores": run_best_scores,
        "errors": errors,
        "elapsed_seconds": time.perf_counter() - started,
        "phases": strict_payload["phases"],
    }


__all__ = ["optimize_second_opt"]
