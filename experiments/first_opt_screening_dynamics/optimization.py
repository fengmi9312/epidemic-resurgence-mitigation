"""Direct fixed-total, vaccination, and buffer searches for one grid cell."""

from __future__ import annotations

from dataclasses import dataclass
import time
from typing import Any

import numpy as np

from src.optimizers import OptimizationConstraint, OptimizationProblem, RepeatedSearchResult, deterministic_cell_seed, fixed_total_screening_starts, minimize_de_restarts, minimize_slsqp_multistart
from src.prevaccination import build_rt_target_prevaccination_problem, prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination

from .model import ExperimentContext, evaluate_buffer_states, evaluate_fixed_first_state, evaluate_fixed_states, evaluate_vaccination_state, reopened_rt_after_first, terminal_state_payload


BOUNDS = ((0.0, 1.0),) * 4


def _cell_key(settings, objective: str, r0_index: int, total_index: int, stage: str) -> dict[str, Any]:
    if objective not in settings.objectives:
        raise ValueError(f"unknown objective: {objective}")
    if not 0 <= int(r0_index) < len(settings.r0_values) or not 0 <= int(total_index) < len(settings.screening_totals):
        raise IndexError("experiment grid index is out of range")
    return {
        "study": settings.name,
        "version": settings.version,
        "objective": objective,
        "r0_index": int(r0_index),
        "r0": settings.r0_values[int(r0_index)],
        "total_index": int(total_index),
        "screening_total": settings.screening_totals[int(total_index)],
        "stage": stage,
    }


def _check_context_r0(context: ExperimentContext, settings, r0_index: int) -> None:
    target = settings.r0_values[int(r0_index)]
    if not np.isclose(context.target_r0, target, rtol=0.0, atol=1e-12):
        raise ValueError(f"context R0 {context.target_r0} does not match grid R0 {target}")


def _local_options(settings) -> dict[str, float | int]:
    return {"maxiter": settings.search.slsqp_max_iterations, "ftol": settings.search.slsqp_ftol, "eps": settings.search.slsqp_eps}


class _FixedEvaluator:
    def __init__(self, context: ExperimentContext, settings, objective: str) -> None:
        self.context = context
        self.settings = settings
        self.weights = np.asarray(context.objective_weights[objective], dtype=float)
        self._cache: dict[tuple[bytes, bool], np.ndarray] = {}

    def evaluate(self, screening, *, strict: bool) -> np.ndarray:
        policy = np.asarray(screening, dtype=float).reshape(-1)
        key = (policy.tobytes(), bool(strict))
        if key not in self._cache:
            self._cache[key] = evaluate_fixed_first_state(self.context, self.settings, policy, strict=strict)
        return self._cache[key]

    def objective(self, screening, *, strict: bool) -> float:
        first = self.evaluate(screening, strict=strict)
        return float(self.weights @ first)


def optimize_fixed(context: ExperimentContext, settings, objective: str, r0_index: int, total_index: int) -> dict[str, Any]:
    """Minimize first-final burden at one exact weighted screening total."""
    started = time.perf_counter()
    _cell_key(settings, objective, r0_index, total_index, "fixed")
    _check_context_r0(context, settings, r0_index)
    total = float(settings.screening_totals[int(total_index)])
    weights = np.asarray(context.screening_resource_weights, dtype=float)
    evaluator = _FixedEvaluator(context, settings, objective)
    agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)

    if total_index == 0 or total_index == len(settings.screening_totals) - 1:
        screening = np.full(4, total, dtype=float)
        first, second = evaluate_fixed_states(context, settings, screening, strict=True)
        score = float(context.objective_weights[objective] @ first)
        numerical = None
        method = "singleton_direct_evaluation"
        search_agreement = True
        run_best_scores = [score]
        errors = [None]
    else:
        starts = fixed_total_screening_starts(weights, total, max_starts=settings.search.fixed_slsqp_start_count)
        constraint = OptimizationConstraint("eq", lambda screening: float(weights @ screening - total), gradient=lambda _screening: weights.copy())
        problem = OptimizationProblem(initial=starts[0], objective=lambda screening: evaluator.objective(screening, strict=False), bounds=BOUNDS, constraints=(constraint,))
        numerical = minimize_slsqp_multistart(
            problem,
            starts,
            strict_objective=lambda screening: evaluator.objective(screening, strict=True),
            local_options=_local_options(settings),
            agreement_tolerance=agreement_tolerance,
        )
        screening = np.asarray(numerical.solution, dtype=float)
        first, second = evaluate_fixed_states(context, settings, screening, strict=True)
        score = float(context.objective_weights[objective] @ first)
        method = "feasible_multistart_slsqp"
        search_agreement = bool(numerical.search_agreement)
        run_best_scores = [None if value is None else float(value) for value in numerical.run_best_scores]
        errors = list(numerical.errors)

    selected_total = float(weights @ screening)
    if abs(selected_total - total) > 1e-8:
        raise RuntimeError("strict fixed-total solution violates its screening-total constraint")
    return {
        "success": True,
        "status": "validated_consensus" if search_agreement else "validated_unresolved_consensus",
        "optimized_objective": objective,
        "optimized_phase": "first",
        "screening_rates": screening.tolist(),
        "screening_total": selected_total,
        "target_screening_total": total,
        "resource_residual": selected_total - total,
        "normalized_objective": score,
        "absolute_objective": context.total_population * score,
        "method": method,
        "search_agreement": search_agreement,
        "agreement_absolute_tolerance": settings.search.agreement_absolute_tolerances[objective],
        "agreement_normalized_tolerance": agreement_tolerance,
        "run_best_scores": run_best_scores,
        "errors": errors,
        "elapsed_seconds": time.perf_counter() - started,
        "phases": {
            "first": terminal_state_payload(context, first),
            "second": terminal_state_payload(context, second),
        },
    }


def _vaccination_rt(context: ExperimentContext, susceptible, coverage, efficacy: float) -> float:
    return reproduction_number_after_prevaccination(
        coverage,
        efficacy,
        susceptible=susceptible,
        transmission_matrix=context.open_parameters.transmission_matrix,
        effective_infectiousness=context.open_parameters.effective_infectiousness,
    )


def _vaccination_boundary_start(context: ExperimentContext, susceptible, efficacy: float, target: float, upper, anchor) -> np.ndarray:
    low = np.clip(np.asarray(anchor, dtype=float), 0.0, upper)
    high = np.asarray(upper, dtype=float).copy()
    if _vaccination_rt(context, susceptible, low, efficacy) <= target:
        return low
    for _ in range(64):
        middle = 0.5 * (low + high)
        if _vaccination_rt(context, susceptible, middle, efficacy) <= target:
            high = middle
        else:
            low = middle
    return high + 1e-10 * (np.asarray(upper, dtype=float) - high)


def _vaccination_starts(context: ExperimentContext, susceptible, upper, settings, cell_key) -> tuple[np.ndarray, ...]:
    efficacy = settings.vaccination.efficacy
    target = settings.vaccination.rt_target
    anchors = [np.zeros_like(upper)]
    anchors.extend(np.where(np.arange(upper.size) == index, 0.0, upper) for index in range(upper.size))
    rng = np.random.default_rng(deterministic_cell_seed(cell_key, "vaccination-starts", base_seed=settings.search.base_seed))
    while len(anchors) < settings.vaccination.local_start_count:
        anchors.append(upper * rng.random(upper.size))
    starts = [np.asarray(upper, dtype=float).copy()]
    for anchor in anchors:
        candidate = _vaccination_boundary_start(context, susceptible, efficacy, target, upper, anchor)
        if not any(np.allclose(candidate, previous, rtol=0.0, atol=1e-13) for previous in starts):
            starts.append(candidate)
        if len(starts) >= settings.vaccination.local_start_count:
            break
    return tuple(starts)


def _vaccination_payload(context: ExperimentContext, settings, objective: str, first, coverage, status: str, success: bool, method: str, rt_before: float, *, numerical: RepeatedSearchResult | None) -> dict[str, Any]:
    second, rt_after, effective_protection = evaluate_vaccination_state(context, settings, first, coverage, settings.vaccination.efficacy, strict=True)
    coverage = np.asarray(coverage, dtype=float)
    equivalent_dose_count_by_age = context.population_counts * coverage
    protected_by_age = context.population_counts * effective_protection
    agreement = success if numerical is None else bool(numerical.search_agreement)
    return {
        "success": bool(success),
        "status": status,
        "source_objective": objective,
        "allocation_interpretation": "susceptible_targeted_coverage_equivalent",
        "coverage_equivalent_by_age": coverage.tolist(),
        "coverage_equivalent_upper_bounds": prevaccination_coverage_upper_bounds(np.asarray(context.initial_state.total, dtype=float) - np.asarray(first, dtype=float), settings.vaccination.efficacy).tolist(),
        "total_coverage_equivalent": float(context.population_weights @ coverage),
        "equivalent_dose_count_by_age": equivalent_dose_count_by_age.tolist(),
        "total_equivalent_dose_count": float(equivalent_dose_count_by_age.sum()),
        "effective_protection_by_age": effective_protection.tolist(),
        "effective_protected_absolute_by_age": protected_by_age.tolist(),
        "efficacy": settings.vaccination.efficacy,
        "rt_target": settings.vaccination.rt_target,
        "rt_before_vaccination": float(rt_before),
        "rt_after_vaccination": float(rt_after),
        "method": method,
        "search_agreement": agreement,
        "run_best_scores": [] if numerical is None else [None if value is None else float(value) for value in numerical.run_best_scores],
        "errors": [] if numerical is None else list(numerical.errors),
        "phases": {
            "first": terminal_state_payload(context, first),
            "second": terminal_state_payload(context, second),
        },
    }


def optimize_vaccination(context: ExperimentContext, settings, objective: str, r0_index: int, total_index: int, first_final) -> dict[str, Any]:
    """Find minimum population-weighted eight-age coverage with reopened Rt <= 0.999999."""
    started = time.perf_counter()
    cell_key = _cell_key(settings, objective, r0_index, total_index, "vaccination")
    _check_context_r0(context, settings, r0_index)
    first = np.asarray(first_final, dtype=float).reshape(-1)
    terminal_state_payload(context, first)
    base_total = np.asarray(context.initial_state.total, dtype=float).reshape(-1)
    susceptible = base_total - first
    zero = np.zeros_like(first)
    rt_before = _vaccination_rt(context, susceptible, zero, settings.vaccination.efficacy)
    if rt_before <= settings.vaccination.rt_target + settings.vaccination.inequality_tolerance:
        payload = _vaccination_payload(context, settings, objective, first, zero, "already_below_target", True, "zero_direct_evaluation", rt_before, numerical=None)
        payload["elapsed_seconds"] = time.perf_counter() - started
        return payload

    upper = prevaccination_coverage_upper_bounds(susceptible, settings.vaccination.efficacy)
    rt_at_upper = _vaccination_rt(context, susceptible, upper, settings.vaccination.efficacy)
    if rt_at_upper > settings.vaccination.rt_target + settings.vaccination.inequality_tolerance:
        payload = _vaccination_payload(context, settings, objective, first, upper, "infeasible_with_configured_efficacy", False, "feasible_upper_bound_direct_evaluation", rt_before, numerical=None)
        payload["rt_at_coverage_equivalent_upper_bounds"] = rt_at_upper
        payload["elapsed_seconds"] = time.perf_counter() - started
        return payload

    problem = build_rt_target_prevaccination_problem(
        settings.vaccination.efficacy,
        susceptible=susceptible,
        transmission_matrix=context.open_parameters.transmission_matrix,
        effective_infectiousness=context.open_parameters.effective_infectiousness,
        populations=context.population_weights,
        rt_target=settings.vaccination.rt_target,
        initial=upper,
    )
    starts = _vaccination_starts(context, susceptible, upper, settings, cell_key)
    numerical = minimize_slsqp_multistart(
        problem,
        starts,
        strict_objective=problem.objective,
        local_options={"maxiter": settings.vaccination.slsqp_max_iterations, "ftol": settings.vaccination.slsqp_ftol, "eps": settings.vaccination.slsqp_eps},
        agreement_tolerance=settings.vaccination.agreement_total_coverage_tolerance,
    )
    coverage = np.asarray(numerical.solution, dtype=float)
    rt_after = _vaccination_rt(context, susceptible, coverage, settings.vaccination.efficacy)
    if rt_after > settings.vaccination.rt_target + settings.vaccination.inequality_tolerance:
        raise RuntimeError("strict vaccination audit did not attain the configured Rt target")
    payload = _vaccination_payload(context, settings, objective, first, coverage, "validated_minimum", True, "feasible_multistart_slsqp", rt_before, numerical=numerical)
    payload["elapsed_seconds"] = time.perf_counter() - started
    return payload


@dataclass(frozen=True)
class _BufferEvaluation:
    second: np.ndarray
    third: np.ndarray
    score: float


class _BufferEvaluator:
    def __init__(self, context: ExperimentContext, settings, objective: str, first_final) -> None:
        self.context = context
        self.settings = settings
        self.first = np.asarray(first_final, dtype=float).reshape(-1)
        terminal_state_payload(context, self.first)
        self.weights = np.asarray(context.objective_weights[objective], dtype=float)
        self._cache: dict[tuple[bytes, bool], _BufferEvaluation] = {}

    def evaluate(self, screening, *, strict: bool) -> _BufferEvaluation:
        policy = np.asarray(screening, dtype=float).reshape(-1)
        key = (policy.tobytes(), bool(strict))
        if key not in self._cache:
            second, third = evaluate_buffer_states(self.context, self.settings, self.first, policy, strict=strict)
            self._cache[key] = _BufferEvaluation(second, third, float(self.weights @ third))
        return self._cache[key]

    def objective(self, screening, *, strict: bool) -> float:
        return self.evaluate(screening, strict=strict).score


def _buffer_de(settings, evaluator: _BufferEvaluator, cell_key, agreement_tolerance: float, *, retry: bool) -> tuple[RepeatedSearchResult, list[int]]:
    repeats = settings.search.buffer_retry_repeats if retry else settings.search.buffer_de_repeats
    max_iterations = settings.search.buffer_retry_max_iterations if retry else settings.search.buffer_de_max_iterations
    method = "buffer-strong-retry-de" if retry else "buffer-de"
    offset = settings.search.buffer_de_repeats if retry else 0
    seeds = [deterministic_cell_seed(cell_key, method, base_seed=settings.search.base_seed + offset + repeat) for repeat in range(repeats)]
    problem = OptimizationProblem(initial=np.full(4, 0.5), objective=lambda screening: evaluator.objective(screening, strict=False), bounds=BOUNDS)
    result = minimize_de_restarts(
        problem,
        seeds=seeds,
        strict_objective=lambda screening: evaluator.objective(screening, strict=True),
        de_options={
            "maxiter": max_iterations,
            "popsize": settings.search.buffer_de_population_size,
            "tol": settings.search.buffer_de_tolerance,
            "atol": settings.search.buffer_de_absolute_tolerance,
        },
        local_options=_local_options(settings),
        agreement_tolerance=agreement_tolerance,
    )
    return result, seeds


def _secondary_buffer_starts(evaluator: _BufferEvaluator, best, objective_limit: float, count: int, seed: int) -> tuple[np.ndarray, ...]:
    best = np.asarray(best, dtype=float)
    anchors = [np.zeros(4), *(best * (np.arange(4) != index) for index in range(4))]
    rng = np.random.default_rng(seed)
    while len(anchors) < count * 2:
        anchors.append(best * rng.random(4))
    starts = [best.copy()]
    for anchor in anchors:
        low = np.asarray(anchor, dtype=float)
        if evaluator.objective(low, strict=True) <= objective_limit:
            candidate = low
        else:
            high = best.copy()
            for _ in range(64):
                middle = 0.5 * (low + high)
                if evaluator.objective(middle, strict=True) <= objective_limit:
                    high = middle
                else:
                    low = middle
            candidate = high + 1e-10 * (best - high)
        if not any(np.allclose(candidate, previous, rtol=0.0, atol=1e-13) for previous in starts):
            starts.append(candidate)
        if len(starts) >= count:
            break
    return tuple(starts)


def _minimum_total_within_buffer_tie(context: ExperimentContext, settings, evaluator: _BufferEvaluator, best, best_score: float, tie_tolerance: float, cell_key) -> tuple[np.ndarray, RepeatedSearchResult | None, bool]:
    best = np.asarray(best, dtype=float)
    weights = np.asarray(context.screening_resource_weights, dtype=float)
    if float(weights @ best) <= settings.search.secondary_screening_total_tolerance:
        return best, None, False
    objective_limit = best_score + tie_tolerance
    starts = _secondary_buffer_starts(
        evaluator,
        best,
        objective_limit,
        settings.search.buffer_secondary_slsqp_start_count,
        deterministic_cell_seed(cell_key, "buffer-secondary-starts", base_seed=settings.search.base_seed),
    )
    scale = max(tie_tolerance, np.finfo(float).eps)
    constraint = OptimizationConstraint("ineq", lambda screening: float((objective_limit - evaluator.objective(screening, strict=True)) / scale))
    problem = OptimizationProblem(initial=starts[0], objective=lambda screening: float(weights @ screening), bounds=BOUNDS, constraints=(constraint,))
    numerical = minimize_slsqp_multistart(
        problem,
        starts,
        strict_objective=lambda screening: float(weights @ screening),
        local_options=_local_options(settings),
        agreement_tolerance=settings.search.secondary_screening_total_tolerance,
    )
    candidate = np.asarray(numerical.solution, dtype=float)
    candidate_score = evaluator.objective(candidate, strict=True)
    numerical_slack = max(tie_tolerance * 1e-7, 1e-14)
    if candidate_score > objective_limit + numerical_slack or float(weights @ candidate) > float(weights @ best):
        return best, numerical, False
    return candidate, numerical, True


def _buffer_primary_search_agreement(primary: RepeatedSearchResult, retry: RepeatedSearchResult | None, global_best_score: float, agreement_tolerance: float) -> bool:
    """Require two independent finite runs to reproduce the global primary best."""
    scores = [float(value) for result in (primary, retry) if result is not None for value in result.run_best_scores if value is not None and np.isfinite(value)]
    return sum(score <= global_best_score + agreement_tolerance for score in scores) >= 2


def _buffer_status(primary_search_agreement: bool, secondary_selection_agreement: bool, retry_used: bool) -> str:
    if primary_search_agreement and secondary_selection_agreement:
        return "validated_consensus"
    if not primary_search_agreement and not secondary_selection_agreement:
        return "validated_unresolved_primary_and_secondary_consensus_after_strong_retry"
    if not primary_search_agreement:
        return "validated_unresolved_consensus_after_strong_retry" if retry_used else "validated_unresolved_primary_consensus"
    return "validated_unresolved_secondary_selection_consensus"


def _buffer_payload(context: ExperimentContext, settings, objective: str, evaluator: _BufferEvaluator, screening, rt_before: float, *, status: str, method: str, strict_best_score: float, primary_tolerance: float, primary_search_agreement: bool, secondary_selection_applied: bool, retry_used: bool, primary: RepeatedSearchResult | None, retry: RepeatedSearchResult | None, secondary: RepeatedSearchResult | None, seeds: list[int]) -> dict[str, Any]:
    screening = np.asarray(screening, dtype=float)
    evaluation = evaluator.evaluate(screening, strict=True)
    selected_score = evaluation.score
    combined_results = tuple(result for result in (primary, retry) if result is not None)
    run_best_scores = [None if value is None else float(value) for result in combined_results for value in result.run_best_scores]
    errors = [error for result in combined_results for error in result.errors]
    secondary_search_agreement = True if secondary is None else bool(secondary.search_agreement)
    secondary_selection_agreement = secondary_search_agreement
    selection_agreement = bool(primary_search_agreement and secondary_selection_agreement)
    return {
        "success": True,
        "status": status,
        "source_objective": objective,
        "optimized_phase": "third_after_buffer_withdrawal",
        "screening_rates": screening.tolist(),
        "screening_total": float(context.screening_resource_weights @ screening),
        "normalized_objective": selected_score,
        "absolute_objective": context.total_population * selected_score,
        "strict_best_normalized_objective": strict_best_score,
        "strict_best_absolute_objective": context.total_population * strict_best_score,
        "selected_primary_gap_normalized": selected_score - strict_best_score,
        "primary_tie_absolute_tolerance": settings.search.buffer_primary_tie_absolute_tolerances[objective],
        "primary_tie_normalized_tolerance": primary_tolerance,
        "rt_before_buffer": float(rt_before),
        "rt_threshold_tolerance": settings.search.buffer_rt_threshold_tolerance,
        "rt_after_buffer": reopened_rt_after_first(context, evaluation.second),
        "method": method,
        "search_agreement": bool(primary_search_agreement),
        "selection_agreement": selection_agreement,
        "retry_used": bool(retry_used),
        "primary_search_agreement": bool(primary_search_agreement),
        "initial_primary_search_agreement": True if primary is None else bool(primary.search_agreement),
        "retry_search_agreement": None if retry is None else bool(retry.search_agreement),
        "secondary_search_agreement": secondary_search_agreement,
        "secondary_selection_applied": bool(secondary_selection_applied),
        "secondary_selection_agreement": secondary_selection_agreement,
        "seeds": seeds,
        "run_best_scores": run_best_scores,
        "errors": errors,
        "secondary_run_best_scores": [] if secondary is None else [None if value is None else float(value) for value in secondary.run_best_scores],
        "secondary_errors": [] if secondary is None else list(secondary.errors),
        "phases": {
            "second": terminal_state_payload(context, evaluation.second),
            "third": terminal_state_payload(context, evaluation.third),
        },
    }


def optimize_buffer_screening(context: ExperimentContext, settings, objective: str, r0_index: int, total_index: int, first_final) -> dict[str, Any]:
    """Minimize third-final burden after a temporary free buffer screening."""
    started = time.perf_counter()
    cell_key = _cell_key(settings, objective, r0_index, total_index, "buffer")
    _check_context_r0(context, settings, r0_index)
    evaluator = _BufferEvaluator(context, settings, objective, first_final)
    rt_before = reopened_rt_after_first(context, evaluator.first)
    zero = np.zeros(4, dtype=float)
    primary_tolerance = settings.search.normalized_buffer_tie_tolerance(objective, context.total_population)
    if rt_before <= 1.0 + settings.search.buffer_rt_threshold_tolerance:
        payload = _buffer_payload(
            context,
            settings,
            objective,
            evaluator,
            zero,
            rt_before,
            status="not_required_reopened_rt_at_most_one",
            method="zero_direct_evaluation",
            strict_best_score=evaluator.objective(zero, strict=True),
            primary_tolerance=primary_tolerance,
            primary_search_agreement=True,
            secondary_selection_applied=False,
            retry_used=False,
            primary=None,
            retry=None,
            secondary=None,
            seeds=[],
        )
        payload["elapsed_seconds"] = time.perf_counter() - started
        return payload

    agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    primary, primary_seeds = _buffer_de(settings, evaluator, cell_key, agreement_tolerance, retry=False)
    retry = None
    retry_seeds: list[int] = []
    candidates = [np.asarray(primary.solution, dtype=float), zero, np.ones(4, dtype=float)]
    scored = [(evaluator.objective(candidate, strict=True), candidate) for candidate in candidates]
    initial_best_score = min(score for score, _candidate in scored)
    if not primary.search_agreement or not _buffer_primary_search_agreement(primary, None, initial_best_score, agreement_tolerance):
        retry, retry_seeds = _buffer_de(settings, evaluator, cell_key, agreement_tolerance, retry=True)

    if retry is not None:
        retry_candidate = np.asarray(retry.solution, dtype=float)
        candidates.append(retry_candidate)
        scored.append((evaluator.objective(retry_candidate, strict=True), retry_candidate))
    strict_best_score, strict_best = min(scored, key=lambda pair: pair[0])
    selected, secondary, secondary_selection_applied = _minimum_total_within_buffer_tie(context, settings, evaluator, strict_best, strict_best_score, primary_tolerance, cell_key)
    selected_score = evaluator.objective(selected, strict=True)
    strict_best_score = min(strict_best_score, selected_score)
    primary_search_agreement = _buffer_primary_search_agreement(primary, retry, strict_best_score, agreement_tolerance)
    secondary_selection_agreement = True if secondary is None else bool(secondary.search_agreement)
    payload = _buffer_payload(
        context,
        settings,
        objective,
        evaluator,
        selected,
        rt_before,
        status=_buffer_status(primary_search_agreement, secondary_selection_agreement, retry is not None),
        method="repeated_de_then_slsqp_with_minimum_total_tiebreak",
        strict_best_score=strict_best_score,
        primary_tolerance=primary_tolerance,
        primary_search_agreement=primary_search_agreement,
        secondary_selection_applied=secondary_selection_applied,
        retry_used=retry is not None,
        primary=primary,
        retry=retry,
        secondary=secondary,
        seeds=[*primary_seeds, *retry_seeds],
    )
    payload["agreement_absolute_tolerance"] = settings.search.agreement_absolute_tolerances[objective]
    payload["agreement_normalized_tolerance"] = agreement_tolerance
    payload["elapsed_seconds"] = time.perf_counter() - started
    return payload


__all__ = ["optimize_buffer_screening", "optimize_fixed", "optimize_vaccination"]
