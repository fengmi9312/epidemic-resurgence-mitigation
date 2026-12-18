"""Construction and conversion utilities for discrete survival curves.

Time is always axis 0. Functions accept either a single curve with shape
``(time,)`` or grouped curves with shape ``(time, group)``.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import special

TailPolicy = Literal["append_zero", "preserve", "require_zero"]


def _finite_scalar(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a finite number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite number") from exc
    if not np.isfinite(result):
        raise ValueError(f"{name} must be a finite number")
    return result


def _nonnegative_tolerance(atol: float) -> float:
    value = _finite_scalar(atol, name="atol")
    if value < 0.0:
        raise ValueError("atol must be a finite non-negative number")
    return value


def _positive_scalar(value: float, *, name: str) -> float:
    result = _finite_scalar(value, name=name)
    if result <= 0.0:
        raise ValueError(f"{name} must be a finite positive number")
    return result


def _integer(value: int, *, name: str, minimum: int) -> int:
    numeric = _finite_scalar(value, name=name)
    if not numeric.is_integer():
        raise ValueError(f"{name} must be an integer")
    result = int(numeric)
    if result < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    return result


def _time_grid(n_steps: int, step_size: float) -> NDArray[np.float64]:
    n_steps = _integer(n_steps, name="n_steps", minimum=2)
    step_size = _positive_scalar(step_size, name="step_size")
    return np.arange(n_steps, dtype=float) * step_size


def validate_survival(survival: ArrayLike, *, name: str = "survival", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return a validated copy of one or more discrete survival curves."""
    atol = _nonnegative_tolerance(atol)
    array = np.asarray(survival, dtype=float)
    if array.ndim not in (1, 2):
        raise ValueError(f"{name} must be a 1D or 2D array")
    if array.shape[0] < 2:
        raise ValueError(f"{name} must contain at least two time points")
    if array.ndim == 2 and array.shape[1] < 1:
        raise ValueError(f"{name} must contain at least one group")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    if np.any(array < -atol) or np.any(array > 1.0 + atol):
        raise ValueError(f"all values in {name} must lie in [0, 1]")

    result = np.clip(array, 0.0, 1.0).copy()
    if not np.all(np.isclose(result[0], 1.0, rtol=0.0, atol=atol)):
        raise ValueError(f"the first value of each curve in {name} must be 1")
    result[0] = 1.0
    if np.any(np.diff(result, axis=0) > atol):
        raise ValueError(f"each curve in {name} must be non-increasing")
    # Project tolerance-sized upward noise back onto a valid monotone curve.
    result = np.minimum.accumulate(result, axis=0)
    result[np.abs(result) <= atol] = 0.0
    return result


def as_survival_matrix(survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", name: str = "survival", atol: float = 1e-12) -> NDArray[np.float64]:
    """Normalize survival input to ``(time, group)`` and apply a tail policy.

    ``append_zero`` retains data through each curve's first zero and appends a
    terminal zero row when any curve has no observed zero. ``preserve`` keeps
    the validated sampling window unchanged. ``require_zero`` additionally
    requires the last sampled value of every curve to be zero.
    """
    if tail_policy not in ("append_zero", "preserve", "require_zero"):
        raise ValueError("tail_policy must be 'append_zero', 'preserve', or 'require_zero'")
    array = validate_survival(survival, name=name, atol=atol)

    if n_groups is not None:
        if isinstance(n_groups, (bool, np.bool_)) or int(n_groups) != n_groups or int(n_groups) < 1:
            raise ValueError("n_groups must be a positive integer")
        n_groups = int(n_groups)

    if array.ndim == 1:
        target_groups = 1 if n_groups is None else n_groups
        matrix = np.repeat(array[:, None], target_groups, axis=1)
    else:
        matrix = array
        if n_groups is not None and matrix.shape[1] != n_groups:
            raise ValueError(f"{name} must contain exactly {n_groups} group columns")

    if tail_policy == "preserve":
        return matrix.copy()
    if tail_policy == "require_zero":
        if not np.all(matrix[-1] == 0.0):
            raise ValueError(f"the last value of every curve in {name} must be 0")
        return matrix.copy()

    n_rows, n_columns = matrix.shape
    effective_lengths: list[int] = []
    for column in range(n_columns):
        zero_indices = np.flatnonzero(matrix[:, column] == 0.0)
        effective_lengths.append(int(zero_indices[0] + 1) if zero_indices.size else n_rows + 1)
    effective_rows = max(effective_lengths)
    result = np.zeros((effective_rows, n_columns), dtype=float)
    rows_to_copy = min(n_rows, effective_rows)
    result[:rows_to_copy] = matrix[:rows_to_copy]
    return result


def hazard_from_survival(survival: ArrayLike, *, name: str = "survival", atol: float = 1e-12) -> NDArray[np.float64]:
    """Convert a survival curve into conditional hazards between samples."""
    array = validate_survival(survival, name=name, atol=atol)
    denominator = array[:-1]
    decrement = denominator - array[1:]
    hazard = np.zeros_like(decrement, dtype=float)
    np.divide(decrement, denominator, out=hazard, where=denominator != 0.0)
    return np.clip(hazard, 0.0, 1.0)


def weibull_survival(shape: float, scale: float, *, n_steps: int, step_size: float = 1.0) -> NDArray[np.float64]:
    """Sample a Weibull survival curve on an evenly spaced grid."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    time = _time_grid(n_steps, step_size)
    return np.exp(-np.power(time / scale, shape))


def weibull_mean(*, shape: float, scale: float) -> float:
    """Return the continuous Weibull mean."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    return float(scale * np.exp(special.gammaln(1.0 + 1.0 / shape)))
