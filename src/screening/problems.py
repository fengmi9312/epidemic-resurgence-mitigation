"""Optimizer-independent final-state problems for screening allocation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from ..final_state import FinalStateParameters, final_state_value, final_state_value_and_gradient
from ..optimizers import OptimizationConstraint, OptimizationProblem
from .calculations import predict_screening_final_states, select_screening_final_state_target


def _floating_tolerance(*values: float) -> float:
    """Return a scale-aware roundoff tolerance without a unit absolute floor."""
    scale = max((abs(float(value)) for value in values), default=0.0)
    return 64.0 * np.finfo(float).eps * scale


def _finite_nonnegative_scalar(value, *, name: str) -> float:
    """Return one validated finite non-negative scalar."""
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a finite non-negative number")
    scalar = float(value)
    if not np.isfinite(scalar) or scalar < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number")
    return scalar


def _normalize_rate_vector(value, n_groups: int, *, name: str) -> np.ndarray:
    """Return one finite non-negative group-rate vector."""
    array = np.asarray(value, dtype=float)
    if array.shape != (n_groups,) or np.any(~np.isfinite(array)) or np.any(array < 0.0):
        raise ValueError(f"{name} must be a finite non-negative vector of length n_groups")
    return array.copy()


def _normalize_upper_bounds(rate_upper_bounds, populations: np.ndarray, capacity: float) -> np.ndarray:
    """Return explicit or capacity-implied finite group-rate bounds."""
    if rate_upper_bounds is None:
        return np.divide(capacity, populations, out=np.zeros_like(populations), where=populations > 0.0)
    array = np.asarray(rate_upper_bounds, dtype=float)
    if array.ndim == 0:
        array = np.full(populations.size, float(array), dtype=float)
    if array.shape != populations.shape or np.any(~np.isfinite(array)) or np.any(array < 0.0):
        raise ValueError("rate_upper_bounds must be a finite non-negative scalar or vector of length n_groups")
    return array.copy()


def _default_initial(populations: np.ndarray, capacity: float, upper_bounds: np.ndarray, capacity_kind: str) -> np.ndarray:
    """Return a deterministic feasible starting allocation."""
    if capacity_kind == "ineq" or capacity == 0.0:
        return np.zeros_like(populations)
    maximum_capacity = float(populations @ upper_bounds)
    if maximum_capacity == 0.0:
        raise ValueError("screening_capacity exceeds the capacity permitted by rate_upper_bounds")
    tolerance = _floating_tolerance(capacity, maximum_capacity)
    if maximum_capacity < capacity - tolerance:
        raise ValueError("screening_capacity exceeds the capacity permitted by rate_upper_bounds")
    if np.all(capacity <= upper_bounds):
        return np.full(populations.size, capacity, dtype=float)
    scale = min(1.0, capacity / maximum_capacity)
    return upper_bounds * scale


def _validate_initial(initial, populations: np.ndarray, capacity: float, upper_bounds: np.ndarray, capacity_kind: str) -> np.ndarray:
    """Return a feasible initial screening allocation."""
    candidate = _normalize_rate_vector(initial, populations.size, name="initial")
    used_capacity = float(populations @ candidate)
    bound_tolerance = 64.0 * np.finfo(float).eps * np.maximum(np.abs(candidate), np.abs(upper_bounds))
    if np.any(candidate > upper_bounds + bound_tolerance):
        raise ValueError("initial must satisfy rate_upper_bounds")
    tolerance = _floating_tolerance(capacity, used_capacity)
    if capacity_kind == "eq" and not np.isclose(used_capacity, capacity, rtol=0.0, atol=tolerance):
        raise ValueError("initial must satisfy populations @ initial == screening_capacity")
    if capacity_kind == "ineq" and used_capacity > capacity + tolerance:
        raise ValueError("initial must satisfy populations @ initial <= screening_capacity")
    return np.minimum(candidate, upper_bounds)


def _screening_capacity_constraint(populations: np.ndarray, capacity: float, capacity_kind: str) -> OptimizationConstraint:
    """Return the requested weighted screening-capacity constraint."""
    if capacity_kind == "eq":
        return OptimizationConstraint(kind="eq", function=lambda rates: float(populations @ np.asarray(rates, dtype=float) - capacity), gradient=lambda _rates: populations.copy())
    return OptimizationConstraint(kind="ineq", function=lambda rates: float(capacity - populations @ np.asarray(rates, dtype=float)), gradient=lambda _rates: -populations.copy())


def build_screening_final_state_problem(model, initial_state, open_parameters: FinalStateParameters, phase_screening_rates: Sequence[Any | None], *, weights, screening_capacity, capacity_kind: str = "eq", initial=None, target_kind: str = "cumulative", target_phase: int = -1, rate_upper_bounds=None, use_gradient: bool = False, prediction_kwargs: Mapping[str, Any] | None = None) -> OptimizationProblem:
    """Build an exact group-screening problem targeting any terminal phase.

    Every ``None`` phase is filled with the same candidate vector. Reopening is
    represented explicitly by a zero vector. The default equality constraint
    is ``populations @ screening_rates == screening_capacity``; ``capacity_kind
    = 'ineq'`` instead imposes a maximum. No artificial unit upper bound is
    applied: without explicit operational bounds, the capacity constraint
    implies ``screening_rates[i] <= screening_capacity / populations[i]``.

    Gradients are opt-in because a reopened major-outbreak objective is
    non-smooth at its epidemic threshold even though the screening-to-lambda
    map and the final-state equation are differentiated exactly away from that
    threshold.
    """
    phases = tuple(phase_screening_rates)
    if not phases or not any(rates is None for rates in phases):
        raise ValueError("phase_screening_rates must contain at least one None candidate placeholder")
    if not isinstance(open_parameters, FinalStateParameters):
        raise TypeError("open_parameters must be a FinalStateParameters instance")
    if capacity_kind not in {"eq", "ineq"}:
        raise ValueError("capacity_kind must be 'eq' or 'ineq'")

    populations = np.asarray(model.get_attr("populations"), dtype=float).reshape(-1)
    if populations.size == 0 or np.any(~np.isfinite(populations)) or np.any(populations <= 0.0):
        raise ValueError("model populations must be finite and strictly positive")
    populations = populations / float(populations.sum())
    n_groups = populations.size
    capacity = _finite_nonnegative_scalar(screening_capacity, name="screening_capacity")
    upper_bounds = _normalize_upper_bounds(rate_upper_bounds, populations, capacity)
    maximum_capacity = float(populations @ upper_bounds)
    if capacity_kind == "eq" and maximum_capacity < capacity - _floating_tolerance(capacity, maximum_capacity):
        raise ValueError("screening_capacity exceeds the capacity permitted by rate_upper_bounds")

    if initial is None:
        initial_array = _default_initial(populations, capacity, upper_bounds, capacity_kind)
    else:
        initial_array = _validate_initial(initial, populations, capacity, upper_bounds, capacity_kind)

    weights_array = np.asarray(weights, dtype=float).reshape(-1)
    if weights_array.shape != (n_groups,) or np.any(~np.isfinite(weights_array)) or np.any(weights_array < 0.0) or float(weights_array.sum()) <= 0.0:
        raise ValueError("weights must be a finite non-negative group vector with positive total")
    prediction_options = dict(prediction_kwargs or {})

    def value(candidate):
        result = predict_screening_final_states(model, initial_state, open_parameters, phases, candidate_screening_rates=candidate, **prediction_options)
        target = select_screening_final_state_target(result, target_kind=target_kind, target_phase=target_phase)
        return final_state_value(target, weights_array)

    objective = lambda rates: float(value(rates))
    gradient = (lambda rates: final_state_value_and_gradient(rates, value)) if bool(use_gradient) else None
    constraint = _screening_capacity_constraint(populations, capacity, capacity_kind)
    bounds = [(0.0, float(upper)) for upper in upper_bounds]
    return OptimizationProblem(initial=initial_array, objective=objective, gradient=gradient, bounds=bounds, constraints=(constraint,))


__all__ = ["build_screening_final_state_problem"]
