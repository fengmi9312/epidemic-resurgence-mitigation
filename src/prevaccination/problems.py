"""Pre-vaccination objectives and constraints for the shared optimizers."""

from __future__ import annotations

import numpy as np

from ..epidemiology.transmission import effective_reproduction_number
from ..optimizers import OptimizationConstraint, OptimizationProblem
from .calculations import _group_vector, _susceptible_vector, prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination, total_prevaccination


def _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations):
    susceptible_array = _susceptible_vector(susceptible)
    n_groups = susceptible_array.size
    upper_bounds = prevaccination_coverage_upper_bounds(susceptible_array, efficacy)
    efficacy_array = _group_vector(efficacy, n_groups, name="efficacy")
    effective_array = _group_vector(effective_infectiousness, n_groups, name="effective_infectiousness")
    populations_array = _group_vector(populations, n_groups, name="populations")
    if np.any(populations_array < 0.0) or not np.isclose(float(populations_array.sum()), 1.0, rtol=0.0, atol=1e-10):
        raise ValueError("populations must be non-negative population weights that sum to one")
    matrix = np.asarray(transmission_matrix, dtype=float)
    if matrix.shape != (n_groups, n_groups):
        raise ValueError("transmission_matrix must have shape (n_groups, n_groups)")
    effective_reproduction_number(susceptible_array, matrix, effective_array)
    return efficacy_array, susceptible_array, matrix.copy(), effective_array, populations_array, upper_bounds


def _validated_initial(initial, default, upper_bounds) -> NDArray[np.float64]:
    values = np.asarray(default if initial is None else initial, dtype=float)
    if values.ndim == 0:
        values = values.reshape(1)
    if values.shape != upper_bounds.shape or np.any(~np.isfinite(values)):
        raise ValueError(f"initial must be a finite vector of length {upper_bounds.size}")
    if np.any(values < 0.0) or np.any(values > upper_bounds + 1e-12):
        raise ValueError("initial must lie within the feasible coverage bounds")
    return np.minimum(values, upper_bounds).copy()


def _bounds(upper_bounds) -> tuple[tuple[float, float], ...]:
    return tuple((0.0, float(upper)) for upper in upper_bounds)


def build_fixed_supply_prevaccination_problem(vaccine_supply: float, efficacy, *, susceptible, transmission_matrix, effective_infectiousness, populations, initial=None) -> OptimizationProblem:
    """Minimize the post-vaccination reproduction number at fixed supply."""
    if isinstance(vaccine_supply, (bool, np.bool_, str, bytes)) or np.ndim(vaccine_supply) != 0:
        raise ValueError("vaccine_supply must be a finite non-negative number")
    supply = float(vaccine_supply)
    if not np.isfinite(supply) or supply < 0.0:
        raise ValueError("vaccine_supply must be a finite non-negative number")
    efficacy_array, susceptible_array, matrix, effective_array, populations_array, upper_bounds = _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations)
    maximum_supply = total_prevaccination(upper_bounds, populations_array)
    if supply > maximum_supply + 1e-12:
        raise ValueError("vaccine_supply exceeds feasible susceptible coverage")
    default = np.zeros_like(upper_bounds) if maximum_supply == 0.0 else upper_bounds * (supply / maximum_supply)
    initial_array = _validated_initial(initial, default, upper_bounds)
    if not np.isclose(total_prevaccination(initial_array, populations_array), supply, rtol=0.0, atol=1e-9):
        raise ValueError("initial must use exactly the configured vaccine_supply")

    def objective(coverage):
        return reproduction_number_after_prevaccination(coverage, efficacy_array, susceptible=susceptible_array, transmission_matrix=matrix, effective_infectiousness=effective_array)

    supply_constraint = OptimizationConstraint(
        kind="eq",
        function=lambda coverage: total_prevaccination(coverage, populations_array) - supply,
        gradient=lambda _coverage: populations_array.copy(),
    )
    return OptimizationProblem(initial=initial_array, objective=objective, bounds=_bounds(upper_bounds), constraints=(supply_constraint,))


def build_rt_target_prevaccination_problem(efficacy, *, susceptible, transmission_matrix, effective_infectiousness, populations, rt_target: float = 1.0, initial=None) -> OptimizationProblem:
    """Minimize total coverage subject to a post-vaccination Rt upper bound."""
    if isinstance(rt_target, (bool, np.bool_, str, bytes)) or np.ndim(rt_target) != 0:
        raise ValueError("rt_target must be a finite positive number")
    target = float(rt_target)
    if not np.isfinite(target) or target <= 0.0:
        raise ValueError("rt_target must be a finite positive number")
    efficacy_array, susceptible_array, matrix, effective_array, populations_array, upper_bounds = _problem_inputs(efficacy, susceptible, transmission_matrix, effective_infectiousness, populations)
    no_vaccine_rt = effective_reproduction_number(susceptible_array, matrix, effective_array)
    full_vaccine_rt = reproduction_number_after_prevaccination(upper_bounds, efficacy_array, susceptible=susceptible_array, transmission_matrix=matrix, effective_infectiousness=effective_array)
    if full_vaccine_rt > target + 1e-12:
        raise ValueError("rt_target cannot be reached within the feasible coverage bounds")
    default = np.zeros_like(upper_bounds) if no_vaccine_rt <= target else upper_bounds
    initial_array = _validated_initial(initial, default, upper_bounds)

    def objective(coverage):
        return total_prevaccination(coverage, populations_array)

    def target_residual(coverage):
        rt = reproduction_number_after_prevaccination(coverage, efficacy_array, susceptible=susceptible_array, transmission_matrix=matrix, effective_infectiousness=effective_array)
        return target - rt

    rt_constraint = OptimizationConstraint(
        kind="ineq",
        function=target_residual,
    )
    return OptimizationProblem(initial=initial_array, objective=objective, bounds=_bounds(upper_bounds), constraints=(rt_constraint,))


__all__ = ["build_fixed_supply_prevaccination_problem", "build_rt_target_prevaccination_problem"]
