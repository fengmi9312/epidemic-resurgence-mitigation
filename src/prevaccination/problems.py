"""Pre-vaccination objective and constraint specifications without solvers."""

from __future__ import annotations

import numpy as np

from ..epidemiology.transmission import effective_reproduction_number, effective_reproduction_number_and_susceptible_gradient
from ..optimizers.specification import OptimizationConstraint, OptimizationProblem
from .calculations import prevaccination_coverage_upper_bounds, susceptible_after_prevaccination, total_prevaccination


def _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations, *, require_gradient: bool):
    susceptible_array = np.asarray(susceptible, dtype=float).reshape(-1)
    n_groups = susceptible_array.size
    efficacy_array = np.asarray(efficacy, dtype=float)
    if efficacy_array.ndim == 0:
        efficacy_array = np.full(n_groups, float(efficacy_array), dtype=float)
    effective_array = np.asarray(effective_infectiousness, dtype=float)
    if effective_array.ndim == 0:
        effective_array = np.full(n_groups, float(effective_array), dtype=float)
    populations_array = np.asarray(populations, dtype=float)
    if populations_array.ndim == 0:
        populations_array = np.full(n_groups, float(populations_array), dtype=float)
    matrix = np.asarray(transmission_matrix, dtype=float)
    if efficacy_array.shape != (n_groups,) or effective_array.shape != (n_groups,) or populations_array.shape != (n_groups,):
        raise ValueError("efficacy, effective_infectiousness, and populations must match susceptible")
    if matrix.shape != (n_groups, n_groups):
        raise ValueError("transmission_matrix must have shape (n_groups, n_groups)")
    if not np.all(np.isfinite(populations_array)) or np.any(populations_array < 0.0) or populations_array.sum() <= 0.0:
        raise ValueError("populations must be finite, non-negative, and have positive total")
    upper_bounds = prevaccination_coverage_upper_bounds(susceptible_array, efficacy_array)
    if require_gradient:
        effective_reproduction_number_and_susceptible_gradient(susceptible_array, matrix, effective_array)
    else:
        effective_reproduction_number(susceptible_array, matrix, effective_array)
    return efficacy_array.copy(), susceptible_array.copy(), matrix.copy(), effective_array.copy(), populations_array.copy(), upper_bounds


def _cached_rt_and_coverage_gradient(susceptible, efficacy, transmission_matrix, effective_infectiousness, *, use_gradient: bool):
    cached_coverage = None
    cached_value = None
    cached_gradient = None

    def evaluate(coverage):
        nonlocal cached_coverage, cached_value, cached_gradient
        coverage_array = np.asarray(coverage, dtype=float).reshape(-1)
        if cached_coverage is not None and np.array_equal(coverage_array, cached_coverage):
            return cached_value, cached_gradient
        reduced_susceptible = susceptible_after_prevaccination(susceptible, coverage_array, efficacy)
        if use_gradient:
            rt_value, susceptible_gradient = effective_reproduction_number_and_susceptible_gradient(reduced_susceptible, transmission_matrix, effective_infectiousness)
            coverage_gradient = -efficacy * susceptible_gradient
        else:
            rt_value = effective_reproduction_number(reduced_susceptible, transmission_matrix, effective_infectiousness)
            coverage_gradient = None
        cached_coverage = coverage_array.copy()
        cached_value = rt_value
        cached_gradient = coverage_gradient
        return cached_value, cached_gradient

    return evaluate


def build_fixed_supply_prevaccination_problem(vaccine_supply: float, efficacy, *, susceptible, transmission_matrix, effective_infectiousness, populations, initial=None, use_gradient: bool = True) -> OptimizationProblem:
    """Describe allocation of a fixed supply to minimize Rt."""
    if isinstance(vaccine_supply, (bool, np.bool_, str, bytes)):
        raise ValueError("vaccine_supply must be a finite non-negative number")
    vaccine_supply = float(vaccine_supply)
    if not np.isfinite(vaccine_supply) or vaccine_supply < 0.0:
        raise ValueError("vaccine_supply must be a finite non-negative number")
    use_gradient = bool(use_gradient)
    efficacy_array, susceptible_array, matrix, effective_array, populations_array, upper_bounds = _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations, require_gradient=use_gradient)
    maximum_supply = float(upper_bounds @ populations_array)
    if vaccine_supply > maximum_supply + 1e-12:
        raise ValueError("vaccine_supply exceeds feasible susceptible coverage")
    if initial is None:
        initial_array = np.zeros_like(upper_bounds) if maximum_supply == 0.0 else upper_bounds * (vaccine_supply / maximum_supply)
    else:
        initial_array = np.asarray(initial, dtype=float)
    evaluate_rt = _cached_rt_and_coverage_gradient(susceptible_array, efficacy_array, matrix, effective_array, use_gradient=use_gradient)
    supply_constraint = OptimizationConstraint(kind="eq", function=lambda coverage: total_prevaccination(coverage, populations_array) - vaccine_supply, gradient=lambda _coverage: populations_array.copy())
    objective_gradient = (lambda coverage: evaluate_rt(coverage)[1]) if use_gradient else None
    return OptimizationProblem(initial=initial_array, objective=lambda coverage: evaluate_rt(coverage)[0], gradient=objective_gradient, bounds=list(zip(np.zeros_like(upper_bounds), upper_bounds, strict=True)), constraints=(supply_constraint,))


def build_rt_target_prevaccination_problem(efficacy, *, susceptible, transmission_matrix, effective_infectiousness, populations, rt_target: float = 1.0, initial=None, use_gradient: bool = True) -> OptimizationProblem:
    """Describe minimum total coverage subject to an Rt upper target."""
    if isinstance(rt_target, (bool, np.bool_, str, bytes)):
        raise ValueError("rt_target must be a finite positive number")
    rt_target = float(rt_target)
    if not np.isfinite(rt_target) or rt_target <= 0.0:
        raise ValueError("rt_target must be a finite positive number")
    use_gradient = bool(use_gradient)
    efficacy_array, susceptible_array, matrix, effective_array, populations_array, upper_bounds = _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations, require_gradient=use_gradient)
    initial_array = np.zeros_like(upper_bounds) if initial is None else np.asarray(initial, dtype=float)
    evaluate_rt = _cached_rt_and_coverage_gradient(susceptible_array, efficacy_array, matrix, effective_array, use_gradient=use_gradient)
    rt_constraint = OptimizationConstraint(kind="ineq", function=lambda coverage: rt_target - evaluate_rt(coverage)[0], gradient=(lambda coverage: -evaluate_rt(coverage)[1]) if use_gradient else None)
    return OptimizationProblem(initial=initial_array, objective=lambda coverage: total_prevaccination(coverage, populations_array), gradient=lambda _coverage: populations_array.copy(), bounds=list(zip(np.zeros_like(upper_bounds), upper_bounds, strict=True)), constraints=(rt_constraint,))


__all__ = ["build_fixed_supply_prevaccination_problem", "build_rt_target_prevaccination_problem"]
