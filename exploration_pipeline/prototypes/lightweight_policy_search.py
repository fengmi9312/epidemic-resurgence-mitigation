"""Box-search adapter used by older closure prototypes."""

from __future__ import annotations

import hashlib
from types import SimpleNamespace
from typing import Any, Callable

import numpy as np

from src.optimizers import OptimizationProblem, minimize_de_restarts


def _bound_pairs(bounds) -> tuple[tuple[float, float], ...]:
    if hasattr(bounds, "lb") and hasattr(bounds, "ub"):
        lower, upper = np.asarray(bounds.lb, dtype=float), np.asarray(bounds.ub, dtype=float)
        pairs = tuple((float(lo), float(hi)) for lo, hi in zip(lower, upper, strict=True))
    else:
        pairs = tuple((float(pair[0]), float(pair[1])) for pair in bounds)
    if not pairs or any(not np.isfinite(pair).all() or pair[0] > pair[1] for pair in pairs):
        raise ValueError("lightweight policy search requires finite ordered bounds")
    return pairs


def _seed(value: Any) -> int:
    if isinstance(value, (int, np.integer)):
        return int(value) % (2**32)
    digest = hashlib.sha256(repr(value).encode("utf-8")).digest()
    return int.from_bytes(digest[:4], byteorder="big", signed=False)


def _local_options(options) -> dict[str, Any]:
    source = {} if options is None else dict(options)
    return {"maxiter": int(source.get("maxiter", 150)), "ftol": float(source.get("ftol", 1e-11)), "eps": float(source.get("eps", 1e-7))}


def _as_legacy_result(result) -> SimpleNamespace:
    return SimpleNamespace(
        x=np.asarray(result.solution, dtype=float).copy(),
        fun=float(result.fun),
        success=True,
        message="lightweight repeated search",
        search_agreement=bool(result.search_agreement),
        run_best_scores=result.run_best_scores,
        errors=result.errors,
        elapsed_seconds=float(result.elapsed_seconds),
    )


def lightweight_box_search(objective: Callable[[np.ndarray], float], bounds, *, seed: Any = 0, repeats: int = 3, maxiter: int = 80, popsize: int = 8, tol: float = 1e-7, atol: float = 1e-9, local_options=None, strict_objective=None, agreement_tolerance: float = 1e-6):
    """Run the retained repeated-DE-plus-SLSQP search on one finite box."""
    pairs = _bound_pairs(bounds)
    initial = np.array([(lo + hi) / 2 for lo, hi in pairs], dtype=float)
    base = _seed(seed)
    seeds = tuple((base + 0x9E3779B9 * index) % (2**32) for index in range(max(1, int(repeats))))
    problem = OptimizationProblem(initial=initial, objective=objective, bounds=pairs)
    result = minimize_de_restarts(
        problem,
        seeds=seeds,
        strict_objective=strict_objective,
        de_options={"maxiter": int(maxiter), "popsize": int(popsize), "tol": float(tol), "atol": float(atol)},
        local_options=_local_options(local_options),
        agreement_tolerance=float(agreement_tolerance),
    )
    return _as_legacy_result(result)


__all__ = ["lightweight_box_search"]
