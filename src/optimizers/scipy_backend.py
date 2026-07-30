"""SciPy backend for optimizer-independent problem specifications."""

from __future__ import annotations

import numpy as np
from scipy.optimize import Bounds, minimize

from ._bounds import normalize_bounds
from .specification import OptimizationProblem


def _normalize_bounds(bounds, size: int):
    """Normalize generic bound pairs to SciPy's fixed-length Bounds object."""
    normalized = normalize_bounds(bounds, size)
    if normalized is None:
        return None
    lower, upper, keep_feasible = normalized
    return Bounds(lower, upper, keep_feasible=keep_feasible)


def _as_vector(value) -> np.ndarray:
    """Return a defensive one-dimensional floating-point copy."""
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        return array.reshape(1).copy()
    if array.ndim != 1:
        raise ValueError("optimizer variables must be one-dimensional")
    return array.copy()


def minimize_problem(problem: OptimizationProblem, *, method: str = "SLSQP", tol: float = 1e-8, options=None, **minimize_kwargs):
    """Solve an explicit problem without knowing its scientific meaning."""
    if not isinstance(problem, OptimizationProblem):
        raise TypeError("problem must be an OptimizationProblem")
    initial = _as_vector(problem.initial)
    normalized_bounds = _normalize_bounds(problem.bounds, initial.size)
    if normalized_bounds is not None and (np.any(initial < normalized_bounds.lb) or np.any(initial > normalized_bounds.ub)):
        raise ValueError("problem.initial must satisfy the provided bounds")

    def objective(variable):
        return float(problem.objective(_as_vector(variable)))

    gradient = None if problem.gradient is None else lambda variable: np.asarray(problem.gradient(_as_vector(variable)), dtype=float)
    scipy_constraints = []
    for constraint in problem.constraints:
        scipy_constraint = {"type": constraint.kind, "fun": lambda variable, constraint=constraint: float(constraint.function(_as_vector(variable)))}
        if constraint.gradient is not None:
            scipy_constraint["jac"] = lambda variable, constraint=constraint: np.asarray(constraint.gradient(_as_vector(variable)), dtype=float)
        scipy_constraints.append(scipy_constraint)

    if gradient is not None and "jac" not in minimize_kwargs:
        minimize_kwargs["jac"] = gradient
    result = minimize(objective, x0=initial, method=method, bounds=normalized_bounds, constraints=scipy_constraints, tol=tol, options=options, **minimize_kwargs)
    solution = _as_vector(result.x)
    if normalized_bounds is not None:
        solution = np.clip(solution, normalized_bounds.lb, normalized_bounds.ub)
    result.solution = solution
    return result


__all__ = ["minimize_problem"]
