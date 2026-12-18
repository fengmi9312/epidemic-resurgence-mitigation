"""Direct three-control searches for one objective and one R0."""

from __future__ import annotations

import time
from typing import Any

import numpy as np

from src.optimizers import OptimizationConstraint, OptimizationProblem, RepeatedSearchResult, deterministic_cell_seed, fixed_total_starts, minimize_de_restarts, minimize_slsqp_multistart

from .configuration import ExperimentSettings
from .model import ExperimentContext, PolicyEvaluation, PolicyEvaluator


BOUNDS = ((0.0, 1.0),) * 3


def _search_payload(context: ExperimentContext, objective: str, phase: str, total: float | None, numerical, evaluation: PolicyEvaluation) -> dict[str, Any]:
    closure = np.asarray(numerical.solution, dtype=float)
    selected_total = float(context.resource_weights @ closure)
    return {
        "optimized_objective": objective,
        "optimized_phase": phase,
        "closure_total": selected_total,
        "resource_residual": 0.0 if total is None else selected_total - float(total),
        "normalized_objective": float(numerical.fun),
        "absolute_objective": context.total_population * float(numerical.fun),
        "search_agreement": bool(numerical.search_agreement),
        "run_best_scores": [None if score is None else float(score) for score in numerical.run_best_scores],
        "errors": list(numerical.errors),
        "elapsed_seconds": float(numerical.elapsed_seconds),
        "evaluation": evaluation.as_dict(context),
    }


def _local_options(settings: ExperimentSettings) -> dict[str, float | int]:
    search = settings.search
    return {"maxiter": search.slsqp_max_iterations, "ftol": search.slsqp_ftol, "eps": search.slsqp_eps}


def optimize_free_second(context: ExperimentContext, evaluator: PolicyEvaluator, settings: ExperimentSettings, objective: str, cell_key: dict[str, Any], *, reference_closure=None) -> dict[str, Any]:
    """Minimize the reopened-second absolute cumulative burden over [0, 1]^3."""
    score = evaluator.objective(objective, "second", strict=settings.resource_basis == "equal_settings")
    strict_score = evaluator.objective(objective, "second", strict=True)
    problem = OptimizationProblem(initial=np.full(3, 0.5), objective=score, bounds=BOUNDS)
    seeds = [
        deterministic_cell_seed(cell_key, "free-second-de", base_seed=settings.search.base_seed + repeat)
        for repeat in range(settings.search.de_repeats)
    ]
    agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    numerical = minimize_de_restarts(
        problem,
        seeds=seeds,
        strict_objective=strict_score,
        de_options={
            "maxiter": settings.search.de_max_iterations,
            "popsize": settings.search.de_population_size,
            "tol": settings.search.de_tolerance,
            "atol": settings.search.de_absolute_tolerance,
        },
        local_options=_local_options(settings),
        agreement_tolerance=agreement_tolerance,
    )
    reference = None
    if reference_closure is not None:
        reference_score = float(strict_score(reference_closure))
        local = minimize_slsqp_multistart(
            problem, [reference_closure], strict_objective=strict_score,
            local_options=_local_options(settings), agreement_tolerance=agreement_tolerance,
        )
        best = min((numerical, local), key=lambda candidate: candidate.fun)
        scores = numerical.run_best_scores + local.run_best_scores
        numerical = RepeatedSearchResult(
            best.solution, best.fun, sum(value is not None and value <= best.fun + agreement_tolerance for value in scores) >= 2,
            scores, numerical.elapsed_seconds + local.elapsed_seconds, numerical.errors + local.errors,
        )
        reference = {"closure": list(reference_closure), "strict_normalized_objective": reference_score,
                     "polished_normalized_objective": float(local.fun)}
    evaluation = evaluator.evaluate(numerical.solution, strict=True)
    payload = _search_payload(context, objective, "second", None, numerical, evaluation)
    payload["method"] = "repeated_de_then_slsqp"
    payload["agreement_absolute_tolerance"] = settings.search.agreement_absolute_tolerances[objective]
    payload["agreement_normalized_tolerance"] = agreement_tolerance
    payload["de_repeat_count"] = len(seeds)
    payload["seeds"] = seeds
    if reference is not None:
        payload["free_search_reference"] = reference
    return payload


def optimize_matched_first(context: ExperimentContext, evaluator: PolicyEvaluator, settings: ExperimentSettings, objective: str, total: float, second_closure) -> dict[str, Any]:
    """Minimize the first terminal burden at the free second-opt closure total."""
    starts = fixed_total_starts(context.resource_weights, total, initial=second_closure, max_starts=settings.search.slsqp_start_count)
    constraint = OptimizationConstraint(
        "eq",
        lambda closure: float(context.resource_weights @ closure - total),
        gradient=lambda _closure: context.resource_weights.copy(),
    )
    problem = OptimizationProblem(initial=starts[0], objective=evaluator.objective(objective, "first"), bounds=BOUNDS, constraints=(constraint,))
    agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    numerical = minimize_slsqp_multistart(
        problem,
        starts,
        strict_objective=evaluator.objective(objective, "first", strict=True),
        local_options=_local_options(settings),
        agreement_tolerance=agreement_tolerance,
        allow_singleton_agreement=total in {0.0, 1.0},
    )
    evaluation = evaluator.evaluate(numerical.solution, strict=True)
    payload = _search_payload(context, objective, "first", total, numerical, evaluation)
    payload["method"] = "feasible_multistart_slsqp"
    payload["agreement_absolute_tolerance"] = settings.search.agreement_absolute_tolerances[objective]
    payload["agreement_normalized_tolerance"] = agreement_tolerance
    payload["start_count"] = len(starts)
    return payload


def _refine_second_on_selected_total(context: ExperimentContext, evaluator: PolicyEvaluator, settings: ExperimentSettings, objective: str, second: dict[str, Any], matched_first: dict[str, Any]) -> dict[str, Any]:
    """Use a dominating matched-first policy to refine second-final on the same total plane."""
    tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    second_score = float(second["evaluation"]["phases"]["second"]["normalized_totals"][objective])
    matched_score = float(matched_first["evaluation"]["phases"]["second"]["normalized_totals"][objective])
    if matched_score >= second_score - tolerance:
        second["fixed_total_crosscheck_triggered"] = False
        return second

    total = float(second["closure_total"])
    starts = fixed_total_starts(context.resource_weights, total, initial=matched_first["evaluation"]["closure"], max_starts=settings.search.slsqp_start_count)
    constraint = OptimizationConstraint(
        "eq",
        lambda closure: float(context.resource_weights @ closure - total),
        gradient=lambda _closure: context.resource_weights.copy(),
    )
    problem = OptimizationProblem(initial=starts[0], objective=evaluator.objective(objective, "second"), bounds=BOUNDS, constraints=(constraint,))
    numerical = minimize_slsqp_multistart(
        problem,
        starts,
        strict_objective=evaluator.objective(objective, "second", strict=True),
        local_options=_local_options(settings),
        agreement_tolerance=tolerance,
    )
    evaluation = evaluator.evaluate(numerical.solution, strict=True)
    refined = _search_payload(context, objective, "second", total, numerical, evaluation)
    combined_scores = list(second["run_best_scores"]) + list(refined["run_best_scores"])
    finite_scores = [score for score in combined_scores if score is not None]
    best_score = min(finite_scores)
    refined.update({
        "method": "repeated_de_then_slsqp_with_fixed_total_crosscheck",
        "agreement_absolute_tolerance": settings.search.agreement_absolute_tolerances[objective],
        "agreement_normalized_tolerance": tolerance,
        "search_agreement": sum(score is not None and score <= best_score + tolerance for score in combined_scores) >= 2,
        "run_best_scores": combined_scores,
        "errors": list(second["errors"]) + list(refined["errors"]),
        "elapsed_seconds": float(second["elapsed_seconds"]) + float(refined["elapsed_seconds"]),
        "seeds": list(second["seeds"]),
        "de_repeat_count": int(second["de_repeat_count"]),
        "fixed_total_crosscheck_triggered": True,
        "fixed_total_crosscheck_start_count": len(starts),
        "initial_free_closure": list(second["evaluation"]["closure"]),
        "initial_free_normalized_objective": float(second["normalized_objective"]),
        "initial_free_absolute_objective": float(second["absolute_objective"]),
    })
    if "free_search_reference" in second:
        refined["free_search_reference"] = second["free_search_reference"]
    return refined


def optimize_objective_pair(context: ExperimentContext, settings: ExperimentSettings, objective: str, r0_index: int, *, reference_closure=None) -> dict[str, Any]:
    """Run free second-opt, then matched-total first-opt, with cross-evaluation."""
    started = time.perf_counter()
    evaluator = PolicyEvaluator(context, settings)
    cell_key = {
        "study": settings.name,
        "version": settings.version,
        "region_code": settings.region_code,
        "objective": objective,
        "r0_index": int(r0_index),
        "r0": context.target_r0,
    }
    second = optimize_free_second(context, evaluator, settings, objective, cell_key, reference_closure=reference_closure)
    second_closure = second["evaluation"]["closure"]
    first = optimize_matched_first(context, evaluator, settings, objective, float(second["closure_total"]), second_closure)
    second = _refine_second_on_selected_total(context, evaluator, settings, objective, second, first)

    second_first = float(second["evaluation"]["phases"]["first"]["normalized_totals"][objective])
    second_second = float(second["evaluation"]["phases"]["second"]["normalized_totals"][objective])
    first_first = float(first["evaluation"]["phases"]["first"]["normalized_totals"][objective])
    first_second = float(first["evaluation"]["phases"]["second"]["normalized_totals"][objective])
    tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    warnings = []
    if not second["search_agreement"]:
        warnings.append("second_opt_search_disagreement")
    if not first["search_agreement"]:
        warnings.append("matched_first_opt_search_disagreement")
    if second["errors"] and all(error is not None for error in second["errors"]):
        warnings.append("second_opt_all_runs_reported_errors")
    if first["errors"] and all(error is not None for error in first["errors"]):
        warnings.append("matched_first_opt_all_runs_reported_errors")
    if abs(float(first["resource_residual"])) > 1e-8:
        warnings.append("matched_total_residual")
    if second_second > first_second + tolerance:
        warnings.append("second_opt_dominated_by_matched_first_opt")
    if first_first > second_first + tolerance:
        warnings.append("matched_first_opt_dominated_by_second_opt")

    return {
        "objective": objective,
        "second_opt": second,
        "matched_total_first_opt": first,
        "qc": {"passed": not warnings, "warnings": warnings},
        "elapsed_seconds": time.perf_counter() - started,
    }


__all__ = ["optimize_free_second", "optimize_matched_first", "optimize_objective_pair"]
