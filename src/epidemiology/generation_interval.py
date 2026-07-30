"""Generation-interval calculations shared by epidemic models.

Raw survival inputs default to ``tail_policy="append_zero"`` so their result
matches the model's input normalization. Pass ``"preserve"`` explicitly when
the observed sampling window must remain truncated.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import special

from .survival import TailPolicy, as_survival_matrix, hazard_from_survival, validate_survival


def _positive_scalar(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a finite positive number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite positive number") from exc
    if not np.isfinite(result) or result <= 0.0:
        raise ValueError(f"{name} must be a finite positive number")
    return result


def _nonnegative_scalar(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a finite non-negative number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite non-negative number") from exc
    if not np.isfinite(result) or result < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number")
    return result


def _positive_integer(value: int, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a positive integer")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a positive integer") from exc
    if not np.isfinite(numeric) or not numeric.is_integer() or numeric < 1.0:
        raise ValueError(f"{name} must be a positive integer")
    return int(numeric)


def _finite_positive_ratio(numerator: float, denominator: float, *, name: str) -> float:
    """Return a derived ratio or fail before float overflow corrupts a formula."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        ratio = float(np.divide(numerator, denominator))
    if not np.isfinite(ratio) or ratio <= 0.0:
        raise FloatingPointError(f"{name} is outside the representable positive float range")
    return ratio


def _scaled_weibull_time(elapsed_time: float, scale: float, shape: float) -> float:
    """Return ``(elapsed_time / scale)**shape`` using a checked log domain."""
    if elapsed_time == 0.0:
        return 0.0
    log_value = shape * (np.log(elapsed_time) - np.log(scale))
    if not np.isfinite(log_value) or log_value > np.log(np.finfo(float).max):
        raise FloatingPointError("scaled elapsed time exceeds the representable float range")
    with np.errstate(under="ignore"):
        return float(np.exp(log_value))


def _log_scaled_upper_incomplete_gamma(shape: float, lower_bound: float) -> float:
    """Return ``log(exp(x) * Gamma(shape, x))`` without tail underflow."""
    if lower_bound == 0.0:
        return float(special.gammaln(shape))

    regularized_tail = special.gammaincc(shape, lower_bound)
    if regularized_tail > 0.0:
        return float(lower_bound + special.gammaln(shape) + np.log(regularized_tail))

    # In the far upper tail Q(shape, x) can underflow even though exp(x) times
    # the upper incomplete Gamma remains representable. The standard continued
    # fraction gives Gamma(shape, x) = exp(-x) * x**shape * fraction.
    tiny = np.finfo(float).tiny
    denominator = lower_bound + 1.0 - shape
    if abs(denominator) < tiny:
        denominator = tiny
    c_value = 1.0 / tiny
    d_value = 1.0 / denominator
    fraction = d_value
    for iteration in range(1, 10_001):
        coefficient = -float(iteration) * (float(iteration) - shape)
        denominator += 2.0
        d_value = coefficient * d_value + denominator
        if abs(d_value) < tiny:
            d_value = tiny
        c_value = denominator + coefficient / c_value
        if abs(c_value) < tiny:
            c_value = tiny
        d_value = 1.0 / d_value
        multiplier = d_value * c_value
        fraction *= multiplier
        if abs(multiplier - 1.0) <= 8.0 * np.finfo(float).eps:
            if fraction <= 0.0 or not np.isfinite(fraction):
                raise FloatingPointError("scaled upper incomplete Gamma evaluation failed")
            return float(shape * np.log(lower_bound) + np.log(fraction))
    raise FloatingPointError("scaled upper incomplete Gamma continued fraction did not converge")


def _survival_pair(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None, tail_policy: TailPolicy, atol: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    infection = validate_survival(infection_survival, name="infection_survival", atol=atol)
    removal = validate_survival(removal_survival, name="removal_survival", atol=atol)

    observed_groups = [array.shape[1] for array in (infection, removal) if array.ndim == 2]
    if len(set(observed_groups)) > 1:
        raise ValueError("infection_survival and removal_survival must have the same group count")
    inferred_groups = observed_groups[0] if observed_groups else 1
    if n_groups is not None:
        n_groups = _positive_integer(n_groups, name="n_groups")
        if observed_groups and n_groups != inferred_groups:
            raise ValueError("n_groups does not match the grouped survival inputs")
        inferred_groups = n_groups

    infection_matrix = as_survival_matrix(
        infection,
        n_groups=inferred_groups,
        tail_policy=tail_policy,
        name="infection_survival",
        atol=atol,
    )
    removal_matrix = as_survival_matrix(
        removal,
        n_groups=inferred_groups,
        tail_policy=tail_policy,
        name="removal_survival",
        atol=atol,
    )
    return infection_matrix, removal_matrix


def infectiousness_kernel_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return infection-age hazards weighted by removal survival.

    The result always has shape ``(elapsed_time, group)``. Its time length is
    the shorter of the infection-hazard and removal-survival windows.
    """
    infection, removal = _survival_pair(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    infection_hazard = hazard_from_survival(infection, name="infection_survival", atol=atol)
    length = min(infection_hazard.shape[0], removal.shape[0])
    kernel = infection_hazard[:length] * removal[:length]
    return np.clip(kernel, 0.0, 1.0)


def effective_infectiousness_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", allow_infinite: bool = False, atol: float = 1e-12) -> NDArray[np.float64]:
    """Return ``-sum(log(1 - kernel))`` for every population group."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    if not allow_infinite and np.any(kernel >= 1.0):
        raise ValueError("the infectiousness kernel must be strictly below 1")
    with np.errstate(divide="ignore"):
        return -np.log1p(-kernel).sum(axis=0)


def generation_interval_pmf_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Normalize the infectiousness kernel into a generation-interval PMF."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    total = kernel.sum(axis=0)
    if np.any(total <= float(atol)):
        raise ValueError("each group must have positive infectiousness mass")
    return kernel / total[None, :]


def generation_interval_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return generation-interval survival curves with a terminal zero row."""
    pmf = generation_interval_pmf_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    result = np.concatenate(
        [np.ones((1, pmf.shape[1]), dtype=float), 1.0 - np.cumsum(pmf, axis=0)],
        axis=0,
    )
    result = np.clip(result, 0.0, 1.0)
    result[-1] = 0.0
    return result


def effective_infectiousness_weibull(*, infection_shape: float, infection_scale: float, removal_shape: float, removal_scale: float) -> float:
    """Return continuous-time effective infectiousness for Weibull curves."""
    infection_shape = _positive_scalar(infection_shape, name="infection_shape")
    infection_scale = _positive_scalar(infection_scale, name="infection_scale")
    removal_shape = _positive_scalar(removal_shape, name="removal_shape")
    removal_scale = _positive_scalar(removal_scale, name="removal_scale")
    ratio = _finite_positive_ratio(infection_shape, removal_shape, name="shape ratio")
    log_value = (
        infection_shape * (np.log(removal_scale) - np.log(infection_scale))
        + np.log(ratio)
        + special.gammaln(ratio)
    )
    with np.errstate(over="ignore", under="ignore"):
        return float(np.exp(log_value))


def conditional_effective_infectiousness_weibull(*, elapsed_time: float, infection_shape: float, infection_scale: float, removal_shape: float, removal_scale: float) -> float:
    """Return future Weibull effective infectiousness conditional on survival."""
    elapsed_time = _nonnegative_scalar(elapsed_time, name="elapsed_time")
    infection_shape = _positive_scalar(infection_shape, name="infection_shape")
    infection_scale = _positive_scalar(infection_scale, name="infection_scale")
    removal_shape = _positive_scalar(removal_shape, name="removal_shape")
    removal_scale = _positive_scalar(removal_scale, name="removal_scale")

    ratio = _finite_positive_ratio(infection_shape, removal_shape, name="shape ratio")
    scaled_time = _scaled_weibull_time(elapsed_time, removal_scale, removal_shape)
    log_value = (
        infection_shape * (np.log(removal_scale) - np.log(infection_scale))
        + np.log(ratio)
        + _log_scaled_upper_incomplete_gamma(ratio, scaled_time)
    )
    with np.errstate(over="ignore", under="ignore"):
        return float(np.exp(log_value))


def weibull_generation_interval_mean(*, infection_shape: float, removal_shape: float, removal_scale: float) -> float:
    """Return the continuous mean of the Weibull generation interval."""
    infection_shape = _positive_scalar(infection_shape, name="infection_shape")
    removal_shape = _positive_scalar(removal_shape, name="removal_shape")
    removal_scale = _positive_scalar(removal_scale, name="removal_scale")
    denominator_ratio = _finite_positive_ratio(infection_shape, removal_shape, name="shape ratio")
    numerator_ratio = _finite_positive_ratio(
        infection_shape + 1.0,
        removal_shape,
        name="shifted shape ratio",
    )
    log_ratio = special.gammaln(numerator_ratio) - special.gammaln(denominator_ratio)
    with np.errstate(over="ignore", under="ignore"):
        return float(removal_scale * np.exp(log_ratio))
