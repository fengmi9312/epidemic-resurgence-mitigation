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
DEFAULT_MAX_SURVIVAL_STEPS = 1_000_000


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


def _nonnegative_scalar(value: float, *, name: str) -> float:
    result = _finite_scalar(value, name=name)
    if result < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number")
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


def pmf_from_survival(survival: ArrayLike, *, name: str = "survival", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return interval event probabilities ``S[t] - S[t + 1]``."""
    array = validate_survival(survival, name=name, atol=atol)
    return np.clip(array[:-1] - array[1:], 0.0, 1.0)


def survival_from_hazard(hazard: ArrayLike, *, name: str = "hazard", atol: float = 1e-12) -> NDArray[np.float64]:
    """Build survival samples from conditional hazards."""
    atol = _nonnegative_tolerance(atol)
    array = np.asarray(hazard, dtype=float)
    if array.ndim not in (1, 2):
        raise ValueError(f"{name} must be a 1D or 2D array")
    if array.shape[0] < 1 or (array.ndim == 2 and array.shape[1] < 1):
        raise ValueError(f"{name} must contain at least one value")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    if np.any(array < -atol) or np.any(array > 1.0 + atol):
        raise ValueError(f"all values in {name} must lie in [0, 1]")
    array = np.clip(array, 0.0, 1.0)
    remaining = np.cumprod(1.0 - array, axis=0)
    first_shape = (1,) if array.ndim == 1 else (1, array.shape[1])
    return np.concatenate([np.ones(first_shape, dtype=float), remaining], axis=0)


def discrete_mean_from_survival(survival: ArrayLike, *, step_size: float = 1.0, atol: float = 1e-12) -> float | NDArray[np.float64]:
    """Return the left-endpoint mean of a discretized event-time curve.

    Interval ``t`` is represented by its left endpoint ``t * step_size``. A
    terminal zero is required so the returned PMF has total mass 1.
    """
    step_size = _positive_scalar(step_size, name="step_size")
    array = validate_survival(survival, atol=atol)
    if not np.all(array[-1] == 0.0):
        raise ValueError("survival must end at 0 to define a complete discrete mean")
    pmf = np.clip(array[:-1] - array[1:], 0.0, 1.0)
    time = np.arange(pmf.shape[0], dtype=float) * step_size
    mean = time @ pmf if pmf.ndim == 1 else (time[:, None] * pmf).sum(axis=0)
    return float(mean) if np.ndim(mean) == 0 else np.asarray(mean, dtype=float)


def exponential_survival(rate: float, *, n_steps: int, step_size: float = 1.0) -> NDArray[np.float64]:
    """Sample an exponential survival curve on an evenly spaced grid."""
    rate = _nonnegative_scalar(rate, name="rate")
    return np.exp(-rate * _time_grid(n_steps, step_size))


def weibull_survival(shape: float, scale: float, *, n_steps: int, step_size: float = 1.0) -> NDArray[np.float64]:
    """Sample a Weibull survival curve on an evenly spaced grid."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    time = _time_grid(n_steps, step_size)
    return np.exp(-np.power(time / scale, shape))


def gamma_survival(shape: float, scale: float, *, n_steps: int, step_size: float = 1.0) -> NDArray[np.float64]:
    """Sample a Gamma survival curve on an evenly spaced grid."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    result = special.gammaincc(shape, _time_grid(n_steps, step_size) / scale)
    result[0] = 1.0
    return np.asarray(result, dtype=float)


def lognormal_survival(*, mu: float, sigma: float, n_steps: int, step_size: float = 1.0) -> NDArray[np.float64]:
    """Sample a lognormal survival curve on an evenly spaced grid."""
    mu = _finite_scalar(mu, name="mu")
    sigma = _positive_scalar(sigma, name="sigma")
    time = _time_grid(n_steps, step_size)
    result = np.ones_like(time)
    positive = time > 0.0
    result[positive] = special.ndtr((mu - np.log(time[positive])) / sigma)
    return result


def beta_survival(shape_a: float, shape_b: float, *, n_steps: int, delay_steps: int = 0, max_steps: int = DEFAULT_MAX_SURVIVAL_STEPS) -> NDArray[np.float64]:
    """Sample a Beta survival curve on its normalized bounded domain.

    ``delay_steps`` prepends that many additional samples equal to one. The
    legacy ``step`` parameter is intentionally absent because normalization by
    the support length made it cancel from the original formula.
    """
    shape_a = _positive_scalar(shape_a, name="shape_a")
    shape_b = _positive_scalar(shape_b, name="shape_b")
    n_steps = _integer(n_steps, name="n_steps", minimum=2)
    delay_steps = _integer(delay_steps, name="delay_steps", minimum=0)
    max_steps = _integer(max_steps, name="max_steps", minimum=2)
    if n_steps + delay_steps > max_steps:
        raise ValueError("requested survival curve exceeds max_steps")

    normalized_time = np.linspace(0.0, 1.0, n_steps)
    result = special.betaincc(shape_a, shape_b, normalized_time)
    result[0] = 1.0
    result[-1] = 0.0
    if delay_steps:
        result = np.concatenate([np.ones(delay_steps, dtype=float), result])
    return np.asarray(result, dtype=float)


def deterministic_survival(*, delay_steps: int = 0, max_steps: int = DEFAULT_MAX_SURVIVAL_STEPS) -> NDArray[np.float64]:
    """Return a point-mass survival curve after an optional discrete delay."""
    delay_steps = _integer(delay_steps, name="delay_steps", minimum=0)
    max_steps = _integer(max_steps, name="max_steps", minimum=2)
    if delay_steps + 2 > max_steps:
        raise ValueError("requested survival curve exceeds max_steps")
    return np.concatenate([np.ones(delay_steps + 1, dtype=float), np.zeros(1, dtype=float)])


def weibull_mean(*, shape: float, scale: float) -> float:
    """Return the continuous Weibull mean."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    return float(scale * np.exp(special.gammaln(1.0 + 1.0 / shape)))


def weibull_scale_from_mean(*, mean: float, shape: float) -> float:
    """Return the Weibull scale corresponding to a target mean and shape."""
    mean = _positive_scalar(mean, name="mean")
    shape = _positive_scalar(shape, name="shape")
    return float(mean / np.exp(special.gammaln(1.0 + 1.0 / shape)))


def gamma_mean(*, shape: float, scale: float) -> float:
    """Return the continuous Gamma mean."""
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    return float(shape * scale)


def gamma_scale_from_mean(*, mean: float, shape: float) -> float:
    """Return the Gamma scale corresponding to a target mean and shape."""
    mean = _positive_scalar(mean, name="mean")
    shape = _positive_scalar(shape, name="shape")
    return float(mean / shape)


def lognormal_mean(*, mu: float, sigma: float) -> float:
    """Return the continuous lognormal mean."""
    mu = _finite_scalar(mu, name="mu")
    sigma = _positive_scalar(sigma, name="sigma")
    return float(np.exp(mu + 0.5 * sigma**2))


def lognormal_mu_from_mean(*, mean: float, sigma: float) -> float:
    """Return lognormal ``mu`` corresponding to a target mean and sigma."""
    mean = _positive_scalar(mean, name="mean")
    sigma = _positive_scalar(sigma, name="sigma")
    return float(np.log(mean) - 0.5 * sigma**2)
