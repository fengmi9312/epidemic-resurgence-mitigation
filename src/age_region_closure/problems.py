"""Optimizer-independent final-state problems for age-region closure."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from ..final_state import FinalStateParameters, final_state_value, final_state_value_and_gradient
from ..optimizers import OptimizationConstraint, OptimizationProblem
from .calculations import predict_age_region_closure_final_states, select_final_state_target


def _normalize_four_vector(value, *, name: str, nonnegative: bool = False) -> np.ndarray:
    """Validate one finite four-dimensional optimization vector."""
    array = np.asarray(value, dtype=float)
    if array.shape != (4,) or np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must be a finite vector of length 4")
    if nonnegative and np.any(array < 0.0):
        raise ValueError(f"{name} must be non-negative")
    return array.copy()


def _closure_budget_constraint(costs: np.ndarray, budget: float) -> OptimizationConstraint:
    """Return the inequality ``budget - costs @ closure >= 0``."""
    return OptimizationConstraint(kind="ineq", function=lambda closure: float(budget - costs @ np.asarray(closure, dtype=float)), gradient=lambda _closure: -costs.copy())


def build_age_region_closure_final_state_problem(model, initial_state, open_parameters: FinalStateParameters, phase_closures: Sequence[Any | None], *, weights, initial=None, target_kind: str = "cumulative", target_phase: int = -1, closure_costs=None, closure_budget: float | None = None, use_gradient: bool = False, prediction_kwargs: Mapping[str, Any] | None = None) -> OptimizationProblem:
    """Build a four-setting closure problem targeting any terminal phase.

    Every ``None`` in ``phase_closures`` is filled with the same candidate
    closure. Fixed phases, including reopening, must be explicit; an all-open
    phase is ``np.zeros(4)``. Gradient use is opt-in because the major-outbreak
    branch is non-smooth at the reopening threshold and its implicit Jacobian
    is singular there. Derivative-free or finite-difference optimization is the
    safe default for threshold-seeking second-wave objectives.
    """
    phase_closures = tuple(phase_closures)
    if not phase_closures or not any(closure is None for closure in phase_closures):
        raise ValueError("phase_closures must contain at least one None candidate placeholder")
    initial_array = np.zeros(4, dtype=float) if initial is None else _normalize_four_vector(initial, name="initial")
    if np.any((initial_array < 0.0) | (initial_array > 1.0)):
        raise ValueError("initial must lie in [0, 1]")

    weights_array = np.asarray(weights, dtype=float).reshape(-1)
    n_groups = int(model.get_attr("n_groups"))
    if weights_array.shape != (n_groups,) or np.any(~np.isfinite(weights_array)) or np.any(weights_array < 0.0) or float(weights_array.sum()) <= 0.0:
        raise ValueError("weights must be a finite non-negative group vector with positive total")
    prediction_options = dict(prediction_kwargs or {})

    def value(candidate):
        result = predict_age_region_closure_final_states(model, initial_state, open_parameters, phase_closures, candidate_closure=candidate, **prediction_options)
        target = select_final_state_target(result, target_kind=target_kind, target_phase=target_phase)
        return final_state_value(target, weights_array)

    objective = lambda closure: float(value(closure))
    gradient = (lambda closure: final_state_value_and_gradient(closure, value)) if bool(use_gradient) else None
    constraints = ()
    if (closure_costs is None) != (closure_budget is None):
        raise ValueError("closure_costs and closure_budget must be provided together")
    if closure_costs is not None:
        costs = _normalize_four_vector(closure_costs, name="closure_costs", nonnegative=True)
        if isinstance(closure_budget, (bool, np.bool_, str, bytes)):
            raise ValueError("closure_budget must be a finite non-negative number")
        budget = float(closure_budget)
        if not np.isfinite(budget) or budget < 0.0:
            raise ValueError("closure_budget must be a finite non-negative number")
        constraints = (_closure_budget_constraint(costs, budget),)

    return OptimizationProblem(initial=initial_array, objective=objective, gradient=gradient, bounds=[(0.0, 1.0)] * 4, constraints=constraints)


__all__ = ["build_age_region_closure_final_state_problem"]
