"""NumPy implementation of improved resilient propagation with backtracking."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._bounds import normalize_bounds
from .specification import OptimizationProblem


@dataclass(frozen=True)
class IRpropPlusResult:
    """Result of one iRprop+ run."""

    solution: np.ndarray
    success: bool
    fun: float
    jac: np.ndarray
    nit: int
    nfev: int
    njev: int
    message: str
    step_sizes: np.ndarray
    current_solution: np.ndarray
    current_fun: float


def _as_step_vector(value, size: int, *, name: str) -> np.ndarray:
    """Return a positive finite scalar-or-vector step specification."""
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        array = np.full(size, float(array), dtype=float)
    if array.shape != (size,):
        raise ValueError(f"{name} must be a scalar or a length-{size} vector")
    if not np.all(np.isfinite(array)) or np.any(array <= 0.0):
        raise ValueError(f"{name} must contain only finite positive values")
    return array.copy()


def _validate_nonnegative_finite(value, *, name: str) -> float:
    """Validate and return one non-negative finite tolerance."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a non-negative finite number")
    value = float(value)
    if not np.isfinite(value) or value < 0.0:
        raise ValueError(f"{name} must be a non-negative finite number")
    return value


def _evaluate(problem: OptimizationProblem, variable: np.ndarray) -> tuple[float, np.ndarray]:
    """Evaluate and validate one scalar objective and gradient pair."""
    objective = np.asarray(problem.objective(variable.copy()))
    if objective.ndim != 0:
        raise ValueError("problem.objective must return a scalar")
    objective_value = float(objective)
    gradient = np.asarray(problem.gradient(variable.copy()), dtype=float)
    if gradient.shape != variable.shape:
        raise ValueError(f"problem.gradient must return shape {variable.shape}, found {gradient.shape}")
    if not np.isfinite(objective_value) or not np.all(np.isfinite(gradient)):
        raise FloatingPointError("problem objective and gradient must be finite")
    return objective_value, gradient.copy()


def _projected_gradient_sign(variable: np.ndarray, gradient: np.ndarray, lower: np.ndarray, upper: np.ndarray, gradient_tolerance: float) -> np.ndarray:
    """Return gradient signs after dead-zone and active-bound handling."""
    signs = np.zeros(variable.size, dtype=np.int8)
    signs[gradient > gradient_tolerance] = 1
    signs[gradient < -gradient_tolerance] = -1
    outward = ((variable <= lower) & (signs > 0)) | ((variable >= upper) & (signs < 0)) | (lower == upper)
    signs[outward] = 0
    return signs


def minimize_irprop_plus(problem: OptimizationProblem, *, initial_step=0.1, increase_factor: float = 1.2, decrease_factor: float = 0.5, min_step=1e-6, max_step=50.0, gradient_tolerance: float = 0.0, objective_increase_tolerance: float = 0.0, max_iterations: int = 1000) -> IRpropPlusResult:
    """Minimize a gradient-providing problem with box-aware iRprop+.

    The sign adaptation and objective-conditioned parameter backtracking follow
    Igel and Huesken's iRprop+ algorithm. Projection at box boundaries and the
    optional gradient dead-zone are explicit numerical extensions. General
    equality and inequality constraints are intentionally unsupported.
    """
    if not isinstance(problem, OptimizationProblem):
        raise TypeError("problem must be an OptimizationProblem")
    if problem.gradient is None:
        raise ValueError("iRprop+ requires problem.gradient")
    if problem.constraints:
        raise ValueError("iRprop+ supports box bounds but not general constraints")
    if isinstance(max_iterations, (bool, np.bool_)) or int(max_iterations) != max_iterations or max_iterations <= 0:
        raise ValueError("max_iterations must be a positive integer")
    max_iterations = int(max_iterations)
    increase_factor = float(increase_factor)
    decrease_factor = float(decrease_factor)
    if not np.isfinite(increase_factor) or increase_factor <= 1.0:
        raise ValueError("increase_factor must be finite and greater than one")
    if not np.isfinite(decrease_factor) or not 0.0 < decrease_factor < 1.0:
        raise ValueError("decrease_factor must be finite and lie strictly between zero and one")
    gradient_tolerance = _validate_nonnegative_finite(gradient_tolerance, name="gradient_tolerance")
    objective_increase_tolerance = _validate_nonnegative_finite(objective_increase_tolerance, name="objective_increase_tolerance")

    variable = np.asarray(problem.initial, dtype=float).copy()
    if variable.ndim != 1 or variable.size == 0 or not np.all(np.isfinite(variable)):
        raise ValueError("problem.initial must be a non-empty finite one-dimensional vector")
    normalized_bounds = normalize_bounds(problem.bounds, variable.size)
    if normalized_bounds is None:
        lower = np.full(variable.size, -np.inf)
        upper = np.full(variable.size, np.inf)
    else:
        lower, upper, _keep_feasible = normalized_bounds
    if np.any(variable < lower) or np.any(variable > upper):
        raise ValueError("problem.initial must satisfy the provided bounds")

    step_sizes = _as_step_vector(initial_step, variable.size, name="initial_step")
    min_steps = _as_step_vector(min_step, variable.size, name="min_step")
    max_steps = _as_step_vector(max_step, variable.size, name="max_step")
    if np.any(min_steps > max_steps):
        raise ValueError("min_step must not exceed max_step")
    if np.any(step_sizes < min_steps) or np.any(step_sizes > max_steps):
        raise ValueError("initial_step must lie between min_step and max_step")

    objective, gradient = _evaluate(problem, variable)
    nfev = njev = 1
    best_variable = variable.copy()
    best_objective = objective
    best_gradient = gradient.copy()
    previous_objective = objective
    previous_signs = np.zeros(variable.size, dtype=np.int8)
    previous_update = np.zeros(variable.size, dtype=float)
    success = False
    message = f"Maximum iterations reached ({max_iterations})"
    iterations = 0

    for iterations in range(1, max_iterations + 1):
        current_signs = _projected_gradient_sign(variable, gradient, lower, upper, gradient_tolerance)
        active = current_signs != 0
        if not np.any(active):
            success = True
            message = "Projected gradient is zero within tolerance"
            iterations -= 1
            break

        same_sign = active & (current_signs == previous_signs)
        reversed_sign = active & (current_signs == -previous_signs) & (previous_signs != 0)
        step_sizes[same_sign] = np.minimum(step_sizes[same_sign] * increase_factor, max_steps[same_sign])
        step_sizes[reversed_sign] = np.maximum(step_sizes[reversed_sign] * decrease_factor, min_steps[reversed_sign])

        proposed = variable.copy()
        regular_update = ~reversed_sign
        proposed[regular_update] -= current_signs[regular_update] * step_sizes[regular_update]
        if objective > previous_objective + objective_increase_tolerance:
            proposed[reversed_sign] -= previous_update[reversed_sign]
        proposed = np.clip(proposed, lower, upper)
        actual_update = proposed - variable

        stored_signs = current_signs.copy()
        stored_signs[reversed_sign] = 0
        stored_update = np.zeros_like(previous_update)
        stored_update[regular_update] = actual_update[regular_update]
        old_objective = objective

        previous_objective = old_objective
        previous_signs = stored_signs
        previous_update = stored_update
        if np.any(actual_update != 0.0):
            variable = proposed
            objective, gradient = _evaluate(problem, variable)
            nfev += 1
            njev += 1
            if objective < best_objective:
                best_variable = variable.copy()
                best_objective = objective
                best_gradient = gradient.copy()

        current_signs = _projected_gradient_sign(variable, gradient, lower, upper, gradient_tolerance)
        active = current_signs != 0
        if not np.any(active):
            success = True
            message = "Projected gradient is zero within tolerance"
            break
        if np.any(reversed_sign) and np.all(step_sizes[active] <= min_steps[active]):
            success = True
            message = "Step-size convergence: all active coordinate steps reached min_step"
            break

    return IRpropPlusResult(
        solution=best_variable.copy(),
        success=success,
        fun=float(best_objective),
        jac=best_gradient.copy(),
        nit=iterations,
        nfev=nfev,
        njev=njev,
        message=message,
        step_sizes=step_sizes.copy(),
        current_solution=variable.copy(),
        current_fun=float(objective),
    )


__all__ = ["IRpropPlusResult", "minimize_irprop_plus"]
