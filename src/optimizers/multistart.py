"""Generic multi-start orchestration for optimization backends."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Iterable

import numpy as np

from .specification import OptimizationProblem, Optimizer, OptimizerResult


@dataclass(frozen=True)
class OptimizationRun:
    """Outcome of one named optimizer start."""

    name: str
    initial: np.ndarray
    result: OptimizerResult | None
    score: float
    valid: bool
    error: str | None = None


@dataclass(frozen=True)
class MultiStartResult:
    """Best valid result and the complete set of attempted starts."""

    best_run_index: int
    best_name: str
    best_result: OptimizerResult
    best_score: float
    runs: tuple[OptimizationRun, ...]


def minimize_multistart(problem: OptimizationProblem, starts: Iterable[tuple[str, Any]], *, optimizer: Optimizer, result_validator: Callable[[OptimizerResult], bool] | None = None, score: Callable[[OptimizerResult], float] | None = None, **optimizer_kwargs) -> MultiStartResult:
    """Run any injected optimizer from named starts and retain the best result."""
    if not isinstance(problem, OptimizationProblem):
        raise TypeError("problem must be an OptimizationProblem")
    if not callable(optimizer):
        raise TypeError("optimizer must be callable")
    starts = tuple(starts)
    if not starts:
        raise ValueError("starts must contain at least one named initial point")

    runs = []
    valid_candidates = []
    for run_index, (name, initial) in enumerate(starts):
        initial_array = np.asarray(initial, dtype=float).reshape(-1)
        try:
            result = optimizer(problem.with_initial(initial_array), **optimizer_kwargs)
            solution = np.asarray(result.solution, dtype=float).reshape(-1)
            evaluated_score = float(problem.objective(solution) if score is None else score(result))
            valid = bool(result.success and solution.size == problem.initial.size and np.all(np.isfinite(solution)) and np.isfinite(evaluated_score))
            if result_validator is not None:
                valid = valid and bool(result_validator(result))
            run = OptimizationRun(name=str(name), initial=initial_array.copy(), result=result, score=evaluated_score, valid=valid)
            if valid:
                valid_candidates.append((evaluated_score, run_index, result))
        except Exception as error:
            run = OptimizationRun(name=str(name), initial=initial_array.copy(), result=None, score=np.nan, valid=False, error=f"{type(error).__name__}: {error}")
        runs.append(run)

    if not valid_candidates:
        messages = " | ".join(f"{run.name}: {run.error or getattr(run.result, 'message', 'invalid result')}" for run in runs)
        raise RuntimeError(f"all {len(runs)} optimizer starts failed: {messages}")
    best_score, best_run_index, best_result = min(valid_candidates, key=lambda candidate: candidate[0])
    return MultiStartResult(best_run_index=best_run_index, best_name=runs[best_run_index].name, best_result=best_result, best_score=best_score, runs=tuple(runs))


__all__ = ["MultiStartResult", "OptimizationRun", "minimize_multistart"]
