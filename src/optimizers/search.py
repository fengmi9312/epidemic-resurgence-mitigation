"""Small repeated searches with model-independent strict candidate validation."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace
import hashlib
import json
import time
from typing import Any, Callable

import numpy as np
from scipy.optimize import differential_evolution, minimize

_BOUND_TOLERANCE = 1e-9
_FEASIBILITY_TOLERANCE = 1e-8
_DE_DEFAULTS = {"maxiter": 80, "popsize": 8, "tol": 1e-7, "atol": 1e-9}
_LOCAL_DEFAULTS = {"maxiter": 150, "ftol": 1e-11, "eps": 1e-7}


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
    """Objective and feasible set without a chosen optimizer."""

    initial: Any
    objective: Callable[[np.ndarray], float]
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
        constraints = tuple(self.constraints)
        if any(not isinstance(constraint, OptimizationConstraint) for constraint in constraints):
            raise TypeError("constraints must contain OptimizationConstraint objects")
        object.__setattr__(self, "initial", initial.copy())
        object.__setattr__(self, "constraints", constraints)


def _canonical_seed_value(value: Any) -> Any:
    """Return a JSON-stable representation of one cell-key component."""
    if isinstance(value, np.generic):
        return _canonical_seed_value(value.item())
    if isinstance(value, np.ndarray):
        return [_canonical_seed_value(item) for item in value.tolist()]
    if isinstance(value, Mapping):
        return {str(key): _canonical_seed_value(item) for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))}
    if isinstance(value, (tuple, list)):
        return [_canonical_seed_value(item) for item in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(f"cell-key values must be JSON-compatible, found {type(value).__name__}")


def deterministic_cell_seed(cell_key: Any, method_name: str, *, base_seed: int = 0) -> int:
    """Derive a stable 32-bit seed without consulting neighboring cells."""
    if isinstance(base_seed, (bool, np.bool_)) or not isinstance(base_seed, (int, np.integer)):
        raise TypeError("base_seed must be an integer")
    if not isinstance(method_name, str) or not method_name:
        raise ValueError("method_name must be a non-empty string")
    payload = {"base_seed": int(base_seed), "cell_key": _canonical_seed_value(cell_key), "method": method_name}
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")
    return int.from_bytes(hashlib.sha256(encoded).digest()[:4], byteorder="little", signed=False)


@dataclass(frozen=True)
class RepeatedSearchResult:
    """Best valid run; agreement is not an independent-method/global certificate.

    ``run_best_scores`` and ``errors`` follow distinct seeds or deduplicated
    starts. A failed run has a ``None`` score. A local failure may have an error
    and a finite score because its strictly valid starting point was retained.
    """

    solution: np.ndarray
    fun: float
    search_agreement: bool
    run_best_scores: tuple[float | None, ...]
    elapsed_seconds: float
    errors: tuple[str | None, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "solution", np.asarray(self.solution, dtype=float).copy())


@dataclass(frozen=True)
class _Candidate:
    """One finite, feasible candidate after strict objective rescoring."""

    solution: np.ndarray
    strict_score: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "solution", np.asarray(self.solution, dtype=float).copy())


def _normalize_bounds(bounds, size: int):
    """Return lower and upper arrays for a finite box."""
    if bounds is None:
        return None
    bounds_list = list(bounds)
    if len(bounds_list) != size:
        raise ValueError("bounds must provide one (lower, upper) pair per variable")
    lower = np.empty(size, dtype=float)
    upper = np.empty(size, dtype=float)
    for index, bound_pair in enumerate(bounds_list):
        if len(bound_pair) != 2:
            raise ValueError("each bounds entry must contain exactly two values")
        lower_value, upper_value = bound_pair
        lower[index] = -np.inf if lower_value is None else float(lower_value)
        upper[index] = np.inf if upper_value is None else float(upper_value)
    if np.any(np.isnan(lower)) or np.any(np.isnan(upper)):
        raise ValueError("bounds cannot contain NaN")
    if np.any(lower > upper):
        raise ValueError("each lower bound must be <= the corresponding upper bound")
    return lower, upper


def _as_vector(value) -> np.ndarray:
    """Return a defensive one-dimensional floating-point copy."""
    array = np.asarray(value, dtype=float)
    if array.ndim != 1:
        raise ValueError("optimizer variables must be one-dimensional")
    return array.copy()


def _nonnegative_scalar(value, name: str, *, positive: bool = False) -> float:
    if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0:
        raise ValueError(f"{name} must be a finite {'positive' if positive else 'non-negative'} scalar")
    scalar = float(value)
    if not np.isfinite(scalar) or scalar < 0 or (positive and scalar == 0):
        raise ValueError(f"{name} must be a finite {'positive' if positive else 'non-negative'} scalar")
    return scalar


def _integer(value, name: str, *, minimum: int) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or int(value) < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _validated_problem(problem: OptimizationProblem, strict_objective):
    if not isinstance(problem, OptimizationProblem):
        raise TypeError("problem must be an OptimizationProblem")
    if problem.initial.size == 0:
        raise ValueError("problem must have at least one variable")
    if strict_objective is not None and not callable(strict_objective):
        raise TypeError("strict_objective must be callable when provided")
    normalized = _normalize_bounds(problem.bounds, problem.initial.size)
    if normalized is None or not np.isfinite(normalized[0]).all() or not np.isfinite(normalized[1]).all():
        raise ValueError("lightweight searches require finite bounds for every variable")
    lower, upper = normalized
    return replace(problem, bounds=tuple(zip(lower, upper, strict=True))), lower, upper


def _options(values, defaults: dict, allowed: set[str], name: str) -> dict:
    if values is not None and not isinstance(values, Mapping):
        raise TypeError(f"{name} must be a mapping")
    configured = dict(defaults)
    supplied = {} if values is None else dict(values)
    unknown = set(supplied) - allowed
    if unknown:
        raise ValueError(f"unsupported {name}: {', '.join(sorted(str(key) for key in unknown))}")
    configured.update(supplied)
    return configured


def _de_options(values) -> dict:
    configured = _options(values, _DE_DEFAULTS, set(_DE_DEFAULTS), "de_options")
    configured["maxiter"] = _integer(configured["maxiter"], "DE maxiter", minimum=0)
    configured["popsize"] = _integer(configured["popsize"], "DE popsize", minimum=1)
    for name in ("tol", "atol"):
        configured[name] = _nonnegative_scalar(configured[name], f"DE {name}")
    return configured


def _local_options(values) -> dict:
    configured = _options(values, _LOCAL_DEFAULTS, set(_LOCAL_DEFAULTS), "local_options")
    configured["maxiter"] = _integer(configured["maxiter"], "SLSQP maxiter", minimum=1)
    configured["ftol"] = _nonnegative_scalar(configured["ftol"], "SLSQP ftol")
    configured["eps"] = _nonnegative_scalar(configured["eps"], "SLSQP eps", positive=True)
    return configured


def _run_slsqp(problem: OptimizationProblem, initial, *, options: dict):
    """Run the sole retained local solver without exposing a generic backend."""
    def objective(variable):
        return float(problem.objective(_as_vector(variable)))

    scipy_constraints = []
    for constraint in problem.constraints:
        scipy_constraint = {"type": constraint.kind, "fun": lambda variable, constraint=constraint: float(constraint.function(_as_vector(variable)))}
        if constraint.gradient is not None:
            scipy_constraint["jac"] = lambda variable, constraint=constraint: np.asarray(constraint.gradient(_as_vector(variable)), dtype=float)
        scipy_constraints.append(scipy_constraint)
    return minimize(objective, x0=_as_vector(initial), method="SLSQP", bounds=problem.bounds, constraints=scipy_constraints, tol=None, options=options)


def _candidate(problem: OptimizationProblem, raw, lower: np.ndarray, upper: np.ndarray, strict_objective):
    """Validate one raw solver point and strictly rescore it."""
    policy = _as_vector(raw)
    if policy.shape != problem.initial.shape or not np.isfinite(policy).all():
        return None, "candidate has an invalid shape or non-finite coordinates"
    if np.any(lower - policy > _BOUND_TOLERANCE) or np.any(policy - upper > _BOUND_TOLERANCE):
        return None, "raw candidate violates bounds beyond roundoff tolerance"
    policy = np.clip(policy, lower, upper)
    for index, constraint in enumerate(problem.constraints):
        try:
            value = float(constraint.function(policy.copy()))
        except Exception as exception:
            return None, f"constraint[{index}] {type(exception).__name__}: {exception}"
        if not np.isfinite(value):
            return None, f"constraint[{index}] returned a non-finite value"
        if constraint.kind == "eq" and abs(value) > _FEASIBILITY_TOLERANCE:
            return None, f"constraint[{index}] equality residual exceeds tolerance"
        if constraint.kind == "ineq" and value < -_FEASIBILITY_TOLERANCE:
            return None, f"constraint[{index}] inequality violation exceeds tolerance"
    try:
        search_score = float(problem.objective(policy.copy()))
        if not np.isfinite(search_score):
            raise FloatingPointError("objective returned a non-finite value")
    except Exception as exception:
        return None, f"search objective {type(exception).__name__}: {exception}"
    if strict_objective is None:
        strict_score = search_score
    else:
        try:
            strict_score = float(strict_objective(policy.copy()))
            if not np.isfinite(strict_score):
                raise FloatingPointError("strict objective returned a non-finite value")
        except Exception as exception:
            return None, f"strict objective {type(exception).__name__}: {exception}"
    return _Candidate(policy, strict_score), None


def _polished_candidate(problem, initial, lower, upper, strict_objective, local_options: dict):
    retained, error = _candidate(problem, initial, lower, upper, strict_objective)
    if retained is None:
        return None, error
    try:
        result = _run_slsqp(problem, retained.solution, options=dict(local_options))
        if not bool(getattr(result, "success", False)):
            status = getattr(result, "status", None)
            message = str(getattr(result, "message", "")).strip()
            detail = ", ".join(part for part in (None if status is None else f"status={status}", message or None) if part is not None)
            diagnostic = "SLSQP did not converge"
            if detail:
                diagnostic += f" ({detail})"
            return retained, diagnostic
        polished, error = _candidate(problem, result.x, lower, upper, strict_objective)
        if polished is not None and polished.strict_score < retained.strict_score:
            retained = polished
    except Exception as exception:
        error = f"local {type(exception).__name__}: {exception}"
    return retained, error


def _result(candidates: list[_Candidate | None], errors: list[str | None], started: float, agreement_tolerance: float, *, allow_singleton_agreement: bool = False) -> RepeatedSearchResult:
    valid = [candidate for candidate in candidates if candidate is not None]
    if not valid:
        detail = "; ".join(error for error in errors if error)
        raise RuntimeError(f"no finite feasible candidate survived strict validation: {detail}")
    best = min(valid, key=lambda candidate: candidate.strict_score)
    scores = tuple(None if candidate is None else float(candidate.strict_score) for candidate in candidates)
    agreement_count = sum(score is not None and score <= best.strict_score + agreement_tolerance for score in scores)
    agreement = agreement_count >= 2 or (allow_singleton_agreement and len(candidates) == len(valid) == 1)
    return RepeatedSearchResult(best.solution, float(best.strict_score), bool(agreement), scores, time.perf_counter() - started, tuple(errors))


def minimize_de_restarts(problem: OptimizationProblem, *, seeds, strict_objective=None, de_options=None, local_options=None, agreement_tolerance: float = 1e-6) -> RepeatedSearchResult:
    """Run distinct seeded DE searches over a finite box and polish each result.

    General constraints are rejected; use ``minimize_slsqp_multistart`` for
    constrained problems. ``de_options`` accepts ``maxiter``, ``popsize``,
    ``tol``, and ``atol`` only. DE is always single-worker without built-in
    polishing. Every retained candidate is independently strictly rescored.
    A failed repeat is isolated; if all repeats fail, raise ``RuntimeError``.
    """
    started = time.perf_counter()
    problem, lower, upper = _validated_problem(problem, strict_objective)
    if problem.constraints:
        raise ValueError("DE restarts accept box bounds only, not general constraints")
    agreement_tolerance = _nonnegative_scalar(agreement_tolerance, "agreement_tolerance")
    configured_de = _de_options(de_options)
    configured_local = _local_options(local_options)
    seeds = tuple(_integer(seed, "seed", minimum=0) for seed in seeds)
    if not seeds or any(seed > 2**32 - 1 for seed in seeds):
        raise ValueError("seeds must contain at least one integer in [0, 2**32 - 1]")
    if len(set(seeds)) != len(seeds):
        raise ValueError("seeds must be distinct so repeats cannot inflate agreement")
    candidates, errors = [], []
    for seed in seeds:
        try:
            searched = differential_evolution(problem.objective, problem.bounds, seed=seed, polish=False, workers=1, updating="immediate", **configured_de)
            candidate, error = _polished_candidate(problem, searched.x, lower, upper, strict_objective, configured_local)
        except Exception as exception:
            candidate, error = None, f"DE {type(exception).__name__}: {exception}"
        candidates.append(candidate)
        errors.append(error)
    return _result(candidates, errors, started, agreement_tolerance)


def minimize_slsqp_multistart(problem: OptimizationProblem, starts, *, strict_objective=None, local_options=None, agreement_tolerance: float = 1e-6, allow_singleton_agreement: bool = False) -> RepeatedSearchResult:
    """Polish distinct starts, preserving each feasible strictly valid start.

    Constraints use the internal SLSQP adapter. Exact duplicate starts (also
    after roundoff clipping) count once. Only an explicit caller
    assertion permits agreement for one unique start; this does not establish
    that the feasible domain is mathematically a singleton. All failures raise.
    """
    started = time.perf_counter()
    problem, lower, upper = _validated_problem(problem, strict_objective)
    agreement_tolerance = _nonnegative_scalar(agreement_tolerance, "agreement_tolerance")
    configured_local = _local_options(local_options)
    if not isinstance(allow_singleton_agreement, (bool, np.bool_)):
        raise ValueError("allow_singleton_agreement must be Boolean")
    unique_starts = []
    for raw in starts:
        initial = np.asarray(raw, dtype=float)
        if initial.ndim == 0:
            initial = initial.reshape(1)
        if initial.shape != problem.initial.shape:
            raise ValueError("every start must match the problem dimension")
        if np.isfinite(initial).all() and np.all(lower - initial <= _BOUND_TOLERANCE) and np.all(initial - upper <= _BOUND_TOLERANCE):
            initial = np.clip(initial, lower, upper)
        if not any(np.array_equal(initial, previous, equal_nan=True) for previous in unique_starts):
            unique_starts.append(initial.copy())
    if not unique_starts:
        raise ValueError("starts must contain at least one starting point")
    candidates, errors = [], []
    for initial in unique_starts:
        try:
            candidate, error = _polished_candidate(problem, initial, lower, upper, strict_objective, configured_local)
        except Exception as exception:
            candidate, error = None, f"start {type(exception).__name__}: {exception}"
        candidates.append(candidate)
        errors.append(error)
    return _result(candidates, errors, started, agreement_tolerance, allow_singleton_agreement=bool(allow_singleton_agreement))


__all__ = [
    "OptimizationConstraint",
    "OptimizationProblem",
    "RepeatedSearchResult",
    "deterministic_cell_seed",
    "minimize_de_restarts",
    "minimize_slsqp_multistart",
]
