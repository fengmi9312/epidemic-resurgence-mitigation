"""Optimizer-independent problem specifications."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Callable, Protocol

import numpy as np


@dataclass(frozen=True)
class OptimizationConstraint:
    """One equality or inequality constraint independent of any solver API."""

    kind: str
    function: Callable[[np.ndarray], float]
    gradient: Callable[[np.ndarray], np.ndarray] | None = None

    def __post_init__(self) -> None:
        if self.kind not in {"eq", "ineq"}:
            raise ValueError("constraint kind must be either 'eq' or 'ineq'")
        if not callable(self.function):
            raise TypeError("constraint function must be callable")
        if self.gradient is not None and not callable(self.gradient):
            raise TypeError("constraint gradient must be callable when provided")


@dataclass(frozen=True)
class OptimizationProblem:
    """Objective, derivatives, and feasible set without a chosen optimizer."""

    initial: Any
    objective: Callable[[np.ndarray], float]
    gradient: Callable[[np.ndarray], np.ndarray] | None = None
    bounds: Any = None
    constraints: tuple[OptimizationConstraint, ...] = ()

    def __post_init__(self) -> None:
        initial = np.asarray(self.initial, dtype=float)
        if initial.ndim == 0:
            initial = initial.reshape(1)
        if initial.ndim != 1:
            raise ValueError("initial must be a scalar or one-dimensional vector")
        if not callable(self.objective):
            raise TypeError("objective must be callable")
        if self.gradient is not None and not callable(self.gradient):
            raise TypeError("gradient must be callable when provided")
        constraints = tuple(self.constraints)
        if any(not isinstance(constraint, OptimizationConstraint) for constraint in constraints):
            raise TypeError("constraints must contain OptimizationConstraint objects")
        object.__setattr__(self, "initial", initial.copy())
        object.__setattr__(self, "constraints", constraints)

    def with_initial(self, initial) -> "OptimizationProblem":
        """Return the same problem with a different optimizer starting point."""
        return replace(self, initial=initial)


class OptimizerResult(Protocol):
    """Minimum result interface required from any optimization algorithm."""

    solution: Any
    success: bool


class Optimizer(Protocol):
    """Callable interface implemented by SciPy or project-specific optimizers."""

    def __call__(self, problem: OptimizationProblem, **kwargs: Any) -> OptimizerResult: ...


__all__ = ["OptimizationConstraint", "OptimizationProblem", "Optimizer", "OptimizerResult"]
