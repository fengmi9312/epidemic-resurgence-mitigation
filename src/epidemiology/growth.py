"""Euler-Lotka transforms, Weibull calibration, and observed-growth fitting."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Literal
import warnings

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import special
from scipy.integrate import quad
from scipy.optimize import OptimizeWarning, brentq, curve_fit, minimize_scalar

from ..support.numerics import solve_monotone_target
from .generation_interval import (
    effective_infectiousness_from_survival,
    infectiousness_kernel_from_survival,
)
from .survival import TailPolicy, pmf_from_survival, validate_survival, weibull_survival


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


def _finite_scalar(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be finite")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be finite") from exc
    if not np.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def _integer(value: int, *, name: str, minimum: int | None = None) -> int:
    requirement = "an integer" if minimum is None else f"an integer of at least {minimum}"
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be {requirement}")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be {requirement}") from exc
    if not np.isfinite(numeric) or not numeric.is_integer():
        raise ValueError(f"{name} must be {requirement}")
    result = int(numeric)
    if minimum is not None and result < minimum:
        raise ValueError(f"{name} must be {requirement}")
    return result


def _mass_vector(values: ArrayLike, *, name: str, require_unit_mass: bool) -> NDArray[np.float64]:
    array = np.asarray(values, dtype=float)
    if array.ndim != 1 or array.size == 0:
        raise ValueError(f"{name} must be a non-empty 1D array")
    if not np.all(np.isfinite(array)) or np.any(array < 0.0):
        raise ValueError(f"{name} must be finite and non-negative")
    total = float(array.sum())
    if total <= 0.0:
        raise ValueError(f"{name} must have positive mass")
    if require_unit_mass:
        if not np.isclose(total, 1.0, rtol=1e-8, atol=1e-12):
            raise ValueError(f"{name} must sum to 1")
        array = array / total
    return array


def _log_laplace(weights: NDArray[np.float64], growth_rate: float, step_size: float) -> float:
    positive = weights > 0.0
    times = np.arange(weights.size, dtype=float) * step_size
    return float(special.logsumexp(np.log(weights[positive]) - growth_rate * times[positive]))


def _growth_rate_for_log_target(weights: NDArray[np.float64], log_target: float, step_size: float, bracket: tuple[float, float] | None, max_bracket_expansions: int) -> float:
    if not np.any(weights[1:] > 0.0):
        raise ValueError("growth rate is not identifiable when all mass occurs at time zero")
    if bracket is None:
        scale = 1.0 / step_size
        bracket = (-scale, scale)
    return solve_monotone_target(
        lambda rate: _log_laplace(weights, rate, step_size),
        log_target,
        bracket=bracket,
        max_bracket_expansions=max_bracket_expansions,
    )


def reproduction_number_from_generation_pmf(*, growth_rate: float, generation_pmf: ArrayLike, step_size: float) -> float:
    """Return ``R0`` from a normalized discrete generation-interval PMF."""
    growth_rate = _finite_scalar(growth_rate, name="growth_rate")
    step_size = _positive_scalar(step_size, name="step_size")
    pmf = _mass_vector(generation_pmf, name="generation_pmf", require_unit_mass=True)
    log_reproduction_number = -_log_laplace(pmf, growth_rate, step_size)
    with np.errstate(over="ignore", under="ignore"):
        return float(np.exp(log_reproduction_number))


def growth_rate_from_generation_pmf(*, reproduction_number: float, generation_pmf: ArrayLike, step_size: float, bracket: tuple[float, float] | None = None, max_bracket_expansions: int = 64) -> float:
    """Solve the discrete generation-PMF Euler-Lotka equation for growth."""
    reproduction_number = _positive_scalar(reproduction_number, name="reproduction_number")
    step_size = _positive_scalar(step_size, name="step_size")
    pmf = _mass_vector(generation_pmf, name="generation_pmf", require_unit_mass=True)
    return _growth_rate_for_log_target(
        pmf,
        -np.log(reproduction_number),
        step_size,
        bracket,
        max_bracket_expansions,
    )


def reproduction_number_from_generation_survival(*, growth_rate: float, generation_survival: ArrayLike, step_size: float) -> float:
    """Return ``R0`` from a terminal-zero generation survival curve."""
    survival = validate_survival(generation_survival, name="generation_survival")
    if survival.ndim != 1 or survival[-1] != 0.0:
        raise ValueError("generation_survival must be a 1D curve ending at 0")
    return reproduction_number_from_generation_pmf(
        growth_rate=growth_rate,
        generation_pmf=pmf_from_survival(survival),
        step_size=step_size,
    )


def growth_rate_from_generation_survival(*, reproduction_number: float, generation_survival: ArrayLike, step_size: float, bracket: tuple[float, float] | None = None, max_bracket_expansions: int = 64) -> float:
    """Solve Euler-Lotka from a terminal-zero generation survival curve."""
    survival = validate_survival(generation_survival, name="generation_survival")
    if survival.ndim != 1 or survival[-1] != 0.0:
        raise ValueError("generation_survival must be a 1D curve ending at 0")
    return growth_rate_from_generation_pmf(
        reproduction_number=reproduction_number,
        generation_pmf=pmf_from_survival(survival),
        step_size=step_size,
        bracket=bracket,
        max_bracket_expansions=max_bracket_expansions,
    )


def reproduction_number_from_infectiousness_kernel(*, growth_rate: float, infectiousness_kernel: ArrayLike, effective_infectiousness: float, step_size: float) -> float:
    """Return the model-specific ``R0`` defined by kernel/lambda weighting."""
    growth_rate = _finite_scalar(growth_rate, name="growth_rate")
    effective_infectiousness = _positive_scalar(
        effective_infectiousness,
        name="effective_infectiousness",
    )
    step_size = _positive_scalar(step_size, name="step_size")
    kernel = _mass_vector(
        infectiousness_kernel,
        name="infectiousness_kernel",
        require_unit_mass=False,
    )
    log_reproduction_number = np.log(effective_infectiousness) - _log_laplace(
        kernel,
        growth_rate,
        step_size,
    )
    with np.errstate(over="ignore", under="ignore"):
        return float(np.exp(log_reproduction_number))


def growth_rate_from_infectiousness_kernel(*, reproduction_number: float, infectiousness_kernel: ArrayLike, effective_infectiousness: float, step_size: float, bracket: tuple[float, float] | None = None, max_bracket_expansions: int = 64) -> float:
    """Solve the model-specific kernel/lambda Euler-Lotka equation."""
    reproduction_number = _positive_scalar(reproduction_number, name="reproduction_number")
    effective_infectiousness = _positive_scalar(
        effective_infectiousness,
        name="effective_infectiousness",
    )
    step_size = _positive_scalar(step_size, name="step_size")
    kernel = _mass_vector(
        infectiousness_kernel,
        name="infectiousness_kernel",
        require_unit_mass=False,
    )
    log_target = np.log(effective_infectiousness) - np.log(reproduction_number)
    return _growth_rate_for_log_target(
        kernel,
        log_target,
        step_size,
        bracket,
        max_bracket_expansions,
    )


def reproduction_number_from_survival(*, growth_rate: float, infection_survival: ArrayLike, removal_survival: ArrayLike, step_size: float, tail_policy: TailPolicy = "append_zero") -> float:
    """Return model-specific ``R0`` directly from two survival curves."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        tail_policy=tail_policy,
    )
    if kernel.shape[1] != 1:
        raise ValueError("growth transforms currently require one survival group")
    effective = effective_infectiousness_from_survival(
        infection_survival,
        removal_survival,
        tail_policy=tail_policy,
    )
    return reproduction_number_from_infectiousness_kernel(
        growth_rate=growth_rate,
        infectiousness_kernel=kernel[:, 0],
        effective_infectiousness=float(effective[0]),
        step_size=step_size,
    )


def growth_rate_from_survival(*, reproduction_number: float, infection_survival: ArrayLike, removal_survival: ArrayLike, step_size: float, tail_policy: TailPolicy = "append_zero", bracket: tuple[float, float] | None = None, max_bracket_expansions: int = 64) -> float:
    """Solve model-specific growth directly from two survival curves."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        tail_policy=tail_policy,
    )
    if kernel.shape[1] != 1:
        raise ValueError("growth transforms currently require one survival group")
    effective = effective_infectiousness_from_survival(
        infection_survival,
        removal_survival,
        tail_policy=tail_policy,
    )
    return growth_rate_from_infectiousness_kernel(
        reproduction_number=reproduction_number,
        infectiousness_kernel=kernel[:, 0],
        effective_infectiousness=float(effective[0]),
        step_size=step_size,
        bracket=bracket,
        max_bracket_expansions=max_bracket_expansions,
    )


WeibullRootSelection = Literal["closest_to_one", "smallest", "largest", "raise"]


def _expm1_minus_identity(value: float) -> float:
    """Evaluate ``exp(value) - 1 - value`` accurately near zero."""
    if abs(value) < 1e-4:
        return float(
            value
            * value
            * (
                0.5
                + value
                * (1.0 / 6.0 + value * (1.0 / 24.0 + value * (1.0 / 120.0)))
            )
        )
    with np.errstate(over="ignore"):
        return float(np.expm1(value) - value)


def _tangent_roots_from_scan(function: Callable[[float], float], grid: NDArray[np.float64], values: NDArray[np.float64], *, residual_tolerance: float) -> list[float]:
    """Refine sampled local extrema that may only touch the target level."""
    roots: list[float] = []
    for index in range(1, grid.size - 1):
        center = values[index]
        is_minimum = center <= values[index - 1] and center <= values[index + 1]
        is_maximum = center >= values[index - 1] and center >= values[index + 1]
        if not (is_minimum or is_maximum):
            continue
        sign = 1.0 if is_minimum else -1.0
        result = minimize_scalar(
            lambda coefficient: sign * function(float(coefficient)),
            bounds=(float(grid[index - 1]), float(grid[index + 1])),
            method="bounded",
            options={"xatol": 1e-13, "maxiter": 500},
        )
        if result.success and abs(function(float(result.x))) <= residual_tolerance:
            roots.append(float(result.x))
    return roots


def _small_scaled_growth_log_laplace(scaled_growth: float, shape: float) -> float:
    """Evaluate a four-term Weibull moment series around zero growth."""
    coefficients = (-1.0, 0.5, -1.0 / 6.0, 1.0 / 24.0)
    delta = 0.0
    power = scaled_growth
    for order, coefficient in enumerate(coefficients, start=1):
        raw_moment = float(np.exp(special.gammaln(1.0 + order / shape)))
        delta += coefficient * power * raw_moment
        power *= scaled_growth
    return float(np.log1p(delta))


def _log_weibull_generation_laplace(growth_rate: float, shape: float, scale: float) -> float:
    """Return the log Laplace transform of a Weibull generation interval."""
    if shape == 1.0:
        denominator = 1.0 + growth_rate * scale
        if denominator <= 0.0:
            raise ValueError("the exponential generation-interval transform diverges")
        return float(-np.log(denominator))
    if growth_rate == 0.0:
        return 0.0
    if growth_rate < 0.0 and shape < 1.0:
        raise ValueError("negative-growth Laplace transform diverges for Weibull shape < 1")

    # In x = (t / scale)**shape the transform is an exponential expectation.
    # Integrating directly over x can miss a narrow peak at either zero or a
    # remote saddle. Instead use y = log(x), solve for the unique log-integrand
    # mode, and integrate only a shifted exponent whose maximum is zero.
    scaled_growth = growth_rate * scale
    if shape >= 1.0 and abs(scaled_growth) <= 1e-5:
        return _small_scaled_growth_log_laplace(scaled_growth, shape)
    if scaled_growth > 0.0:
        def positive_mode_equation(distance: float) -> float:
            return float(
                -np.expm1(-distance)
                - scaled_growth / shape * np.exp(-distance / shape)
            )

        upper_distance = 1.0
        while positive_mode_equation(upper_distance) < 0.0:
            upper_distance *= 2.0
            if not np.isfinite(upper_distance):
                raise FloatingPointError("could not locate the Weibull transform mode")
        mode_distance = brentq(
            positive_mode_equation,
            0.0,
            upper_distance,
            xtol=np.nextafter(0.0, 1.0),
            rtol=4.0 * np.finfo(float).eps,
            maxiter=300,
        )
        log_mode_location = -mode_distance
    else:
        magnitude = -scaled_growth
        decay_rate = (shape - 1.0) / shape

        def negative_mode_equation(log_location: float) -> float:
            return float(
                np.expm1(-log_location)
                + magnitude / shape * np.exp(-decay_rate * log_location)
            )

        upper_location = 1.0
        log_float_max = np.log(np.finfo(float).max)
        while negative_mode_equation(upper_location) > 0.0:
            upper_location *= 2.0
            if upper_location > log_float_max:
                return np.inf
        log_mode_location = brentq(
            negative_mode_equation,
            0.0,
            upper_location,
            xtol=np.nextafter(0.0, 1.0),
            rtol=4.0 * np.finfo(float).eps,
            maxiter=300,
        )

    mode_location = float(np.exp(log_mode_location))
    signed_power_term = float(-shape * np.expm1(log_mode_location))
    log_integrand_at_mode = (
        log_mode_location - mode_location - signed_power_term
    )
    if log_integrand_at_mode > -np.log(np.nextafter(0.0, 1.0)) + 50.0:
        return np.inf

    def shifted_integrand(log_offset: float) -> float:
        if log_offset > 700.0:
            return 0.0
        if log_offset < -50.0 and log_offset / shape < -50.0:
            # Both exponentials are negligible.  This is algebraically equal
            # to ``log_offset - (shape - 1) * mode_location + shape`` but
            # avoids subtracting two shape-sized numbers when shape is large.
            log_relative = log_offset + mode_location + signed_power_term
        else:
            first_remainder = _expm1_minus_identity(log_offset)
            second_remainder = _expm1_minus_identity(log_offset / shape)
            with np.errstate(over="ignore", invalid="ignore"):
                log_relative = (
                    -mode_location * first_remainder
                    - signed_power_term * second_remainder
                )
        if not np.isfinite(log_relative) or log_relative < -745.0:
            return 0.0
        return float(np.exp(min(log_relative, 0.0)))

    left, _ = quad(
        lambda distance: shifted_integrand(-distance),
        0.0,
        np.inf,
        epsabs=1e-12,
        epsrel=1e-10,
        limit=300,
    )
    right, _ = quad(
        shifted_integrand,
        0.0,
        np.inf,
        epsabs=1e-12,
        epsrel=1e-10,
        limit=300,
    )
    scaled_integral = left + right
    if not np.isfinite(scaled_integral) or scaled_integral <= 0.0:
        raise FloatingPointError("Weibull generation-interval transform failed")
    result = float(log_integrand_at_mode + np.log(scaled_integral))
    sign_tolerance = 128.0 * np.finfo(float).eps
    if growth_rate < 0.0 and result < 0.0:
        if result >= -sign_tolerance:
            return 0.0
        raise FloatingPointError("negative growth produced an invalid Weibull transform")
    if growth_rate > 0.0 and result > 0.0:
        if result <= sign_tolerance:
            return 0.0
        raise FloatingPointError("positive growth produced an invalid Weibull transform")
    return result


def reproduction_number_from_weibull_generation_interval(*, growth_rate: float, shape: float, scale: float) -> float:
    """Return continuous-time ``R0`` for a Weibull generation interval."""
    growth_rate = _finite_scalar(growth_rate, name="growth_rate")
    shape = _positive_scalar(shape, name="shape")
    scale = _positive_scalar(scale, name="scale")
    log_laplace = _log_weibull_generation_laplace(growth_rate, shape, scale)
    with np.errstate(over="ignore", under="ignore"):
        return float(np.exp(-log_laplace))


def calibrate_weibull_generation_scale(*, growth_rate: float, reproduction_number: float, shape: float, bracket: tuple[float, float] | None = None, max_bracket_expansions: int = 64) -> float:
    """Calibrate Weibull generation scale from growth and ``R0``."""
    growth_rate = _finite_scalar(growth_rate, name="growth_rate")
    if growth_rate == 0.0:
        raise ValueError("growth_rate must be non-zero for scale calibration")
    reproduction_number = _positive_scalar(reproduction_number, name="reproduction_number")
    shape = _positive_scalar(shape, name="shape")
    if (reproduction_number - 1.0) * growth_rate <= 0.0:
        raise ValueError("growth_rate and reproduction_number imply inconsistent epidemic directions")
    if shape == 1.0:
        return float((reproduction_number - 1.0) / growth_rate)
    if growth_rate < 0.0 and shape < 1.0:
        raise ValueError("negative-growth calibration is undefined for Weibull shape < 1")
    if bracket is None:
        reference = abs((reproduction_number - 1.0) / growth_rate)
        bracket = (max(reference / 4.0, np.finfo(float).eps), reference * 4.0)
    return solve_monotone_target(
        lambda candidate: -_log_weibull_generation_laplace(
            growth_rate,
            shape,
            candidate,
        ),
        np.log(reproduction_number),
        bracket=bracket,
        bounds=(np.nextafter(0.0, 1.0), np.inf),
        max_bracket_expansions=max_bracket_expansions,
    )


def calibrate_common_weibull_time_scale(
    *,
    growth_rate: float,
    reproduction_number: float,
    infection_shape: float,
    infection_base_scale: float,
    removal_shape: float,
    removal_base_scale: float,
    n_steps: int,
    step_size: float,
    coefficient_bracket: tuple[float, float] = (0.1, 10.0),
    tail_probability_tolerance: float | None = None,
    root_selection: WeibullRootSelection = "closest_to_one",
    scan_points: int = 257,
) -> float:
    """Calibrate a common coefficient for discretized Weibull model curves.

    Truncation on a finite time grid can make the objective non-monotone and
    create multiple roots. ``root_selection`` makes that ambiguity explicit;
    ``closest_to_one`` mirrors the legacy optimizer's initial coefficient.
    """
    growth_rate = _finite_scalar(growth_rate, name="growth_rate")
    reproduction_number = _positive_scalar(reproduction_number, name="reproduction_number")
    infection_shape = _positive_scalar(infection_shape, name="infection_shape")
    infection_base_scale = _positive_scalar(infection_base_scale, name="infection_base_scale")
    removal_shape = _positive_scalar(removal_shape, name="removal_shape")
    removal_base_scale = _positive_scalar(removal_base_scale, name="removal_base_scale")
    step_size = _positive_scalar(step_size, name="step_size")
    if root_selection not in ("closest_to_one", "smallest", "largest", "raise"):
        raise ValueError(
            "root_selection must be 'closest_to_one', 'smallest', 'largest', or 'raise'"
        )
    scan_points = _integer(scan_points, name="scan_points", minimum=3)

    def implied_reproduction_number(coefficient: float) -> float:
        infection = weibull_survival(
            infection_shape,
            coefficient * infection_base_scale,
            n_steps=n_steps,
            step_size=step_size,
        )
        removal = weibull_survival(
            removal_shape,
            coefficient * removal_base_scale,
            n_steps=n_steps,
            step_size=step_size,
        )
        return reproduction_number_from_survival(
            growth_rate=growth_rate,
            infection_survival=infection,
            removal_survival=removal,
            step_size=step_size,
            tail_policy="preserve",
        )

    lower, upper = float(coefficient_bracket[0]), float(coefficient_bracket[1])
    if not 0.0 < lower < upper or not np.isfinite(lower) or not np.isfinite(upper):
        raise ValueError("coefficient_bracket must contain two finite positive values")
    log_target = float(np.log(reproduction_number))

    def log_residual(coefficient: float) -> float:
        implied = implied_reproduction_number(coefficient)
        if not np.isfinite(implied) or implied <= 0.0:
            raise FloatingPointError(
                "common Weibull calibration produced a non-finite reproduction number"
            )
        return float(np.log(implied) - log_target)

    coefficient_grid = np.geomspace(lower, upper, scan_points)
    residual_grid = np.array(
        [log_residual(float(coefficient)) for coefficient in coefficient_grid],
        dtype=float,
    )
    roots: list[float] = []
    exact_tolerance = 1e-12
    for index in range(scan_points):
        if abs(residual_grid[index]) <= exact_tolerance:
            roots.append(float(coefficient_grid[index]))
        if index == scan_points - 1:
            continue
        left_residual = residual_grid[index]
        right_residual = residual_grid[index + 1]
        if left_residual * right_residual < 0.0:
            roots.append(
                float(
                    brentq(
                        log_residual,
                        float(coefficient_grid[index]),
                        float(coefficient_grid[index + 1]),
                        xtol=1e-12,
                        rtol=4.0 * np.finfo(float).eps,
                        maxiter=200,
                    )
                )
            )

    roots.extend(
        _tangent_roots_from_scan(
            log_residual,
            coefficient_grid,
            residual_grid,
            residual_tolerance=1e-10,
        )
    )

    unique_roots: list[float] = []
    for root in sorted(roots):
        if not unique_roots or not np.isclose(
            root,
            unique_roots[-1],
            rtol=1e-9,
            atol=1e-12,
        ):
            unique_roots.append(root)
    if not unique_roots:
        raise ValueError(
            "target could not be bracketed within coefficient_bracket; "
            "increase scan_points or widen the bracket"
        )
    if root_selection == "raise" and len(unique_roots) > 1:
        raise ValueError(
            "calibration has multiple roots within coefficient_bracket "
            f"({len(unique_roots)} roots)"
        )
    if root_selection == "smallest":
        coefficient = unique_roots[0]
    elif root_selection == "largest":
        coefficient = unique_roots[-1]
    else:
        coefficient = min(unique_roots, key=lambda value: (abs(np.log(value)), value))
    if tail_probability_tolerance is not None:
        tolerance = _finite_scalar(
            tail_probability_tolerance,
            name="tail_probability_tolerance",
        )
        if not 0.0 <= tolerance < 1.0:
            raise ValueError("tail_probability_tolerance must lie in [0, 1)")
        infection_tail = weibull_survival(
            infection_shape,
            coefficient * infection_base_scale,
            n_steps=n_steps,
            step_size=step_size,
        )[-1]
        removal_tail = weibull_survival(
            removal_shape,
            coefficient * removal_base_scale,
            n_steps=n_steps,
            step_size=step_size,
        )[-1]
        if max(infection_tail, removal_tail) > tolerance:
            raise RuntimeError("calibrated Weibull curves exceed the requested tail probability tolerance")
    return coefficient


class GrowthFitError(RuntimeError):
    """Raised when no candidate observation window can be fitted."""


@dataclass(frozen=True)
class GrowthFitResult:
    """Best exponential-growth fit selected across sliding windows."""

    growth_rate: float
    growth_rate_standard_error: float
    r_squared: float
    window_start: int
    window_end: int
    amplitude: float
    baseline: float
    covariance: NDArray[np.float64]
    attempted_windows: int
    successful_windows: int


def fit_exponential_growth(confirmed_cases: ArrayLike, *, start_index: int, window_size: int = 30, growth_rate_bounds: tuple[float, float] = (0.05, 2.0), sample_interval: float = 1.0, max_nfev: int = 10_000, tie_tolerance: float = 1e-12) -> GrowthFitResult:
    """Fit exponential growth by window; rate units follow ``sample_interval``."""
    confirmed = np.asarray(confirmed_cases, dtype=float)
    if confirmed.ndim != 1 or not np.all(np.isfinite(confirmed)) or np.any(confirmed < 0.0):
        raise ValueError("confirmed_cases must be a finite non-negative 1D array")
    if np.any(np.diff(confirmed) < 0.0):
        raise ValueError("confirmed_cases must be non-decreasing cumulative counts")
    window_size = _integer(window_size, name="window_size", minimum=4)
    start_index = _integer(start_index, name="start_index")
    if start_index < 0 or start_index + window_size > confirmed.size:
        raise ValueError("start_index and window_size do not define a valid observation window")
    lower_growth, upper_growth = map(float, growth_rate_bounds)
    if not np.isfinite(lower_growth) or not np.isfinite(upper_growth) or not 0.0 <= lower_growth < upper_growth:
        raise ValueError("growth_rate_bounds must be finite, non-negative, and increasing")
    sample_interval = _positive_scalar(sample_interval, name="sample_interval")
    max_nfev = _integer(max_nfev, name="max_nfev", minimum=1)
    tie_tolerance = _finite_scalar(tie_tolerance, name="tie_tolerance")
    if tie_tolerance < 0.0:
        raise ValueError("tie_tolerance must be finite and non-negative")

    relative_time = np.arange(window_size, dtype=float) * sample_interval

    def model(time: NDArray[np.float64], amplitude: float, growth_rate: float, baseline: float):
        with np.errstate(over="raise", invalid="raise"):
            return amplitude * np.exp(growth_rate * time) + baseline

    attempted = confirmed.size - window_size - start_index + 1
    successful = 0
    best: tuple[float, int, NDArray[np.float64], NDArray[np.float64]] | None = None
    for window_start in range(start_index, confirmed.size - window_size + 1):
        observations = confirmed[window_start : window_start + window_size]
        if np.all(observations == observations[0]):
            continue
        baseline_guess = max(0.0, float(observations[0]) * 0.5)
        amplitude_guess = max(float(observations[0]) - baseline_guess, np.finfo(float).eps)
        terminal_ratio = max(
            (float(observations[-1]) - baseline_guess) / amplitude_guess,
            1.0,
        )
        growth_guess = np.log(terminal_ratio) / max((window_size - 1) * sample_interval, sample_interval)
        growth_guess = float(np.clip(growth_guess, lower_growth, upper_growth))
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", OptimizeWarning)
                parameters, covariance = curve_fit(
                    model,
                    relative_time,
                    observations,
                    p0=(amplitude_guess, growth_guess, baseline_guess),
                    bounds=([0.0, lower_growth, -np.inf], [np.inf, upper_growth, np.inf]),
                    max_nfev=max_nfev,
                )
            fitted = model(relative_time, *parameters)
        except (RuntimeError, ValueError, FloatingPointError, OverflowError, OptimizeWarning):
            continue
        if (
            not np.all(np.isfinite(parameters))
            or not np.all(np.isfinite(covariance))
            or not np.all(np.isfinite(fitted))
        ):
            continue
        score_scale = max(
            float(np.max(np.abs(observations))),
            float(np.max(np.abs(fitted))),
            1.0,
        )
        scaled_observations = observations / score_scale
        scaled_fitted = fitted / score_scale
        residual_sum = float(np.square(scaled_observations - scaled_fitted).sum())
        total_sum = float(
            np.square(scaled_observations - scaled_observations.mean()).sum()
        )
        if total_sum <= 0.0:
            continue
        r_squared = 1.0 - residual_sum / total_sum
        if not np.isfinite(r_squared):
            continue
        standard_errors = np.sqrt(np.diag(covariance))
        if not np.all(np.isfinite(standard_errors)):
            continue
        successful += 1
        if best is None or r_squared > best[0] + tie_tolerance:
            best = (r_squared, window_start, parameters, covariance)

    if best is None:
        raise GrowthFitError(
            f"no exponential-growth window could be fitted ({attempted} attempted, {successful} successful)"
        )
    r_squared, window_start, parameters, covariance = best
    standard_errors = np.sqrt(np.diag(covariance))
    covariance_result = np.asarray(covariance, dtype=float).copy()
    covariance_result.setflags(write=False)
    return GrowthFitResult(
        growth_rate=float(parameters[1]),
        growth_rate_standard_error=float(standard_errors[1]),
        r_squared=float(r_squared),
        window_start=window_start,
        window_end=window_start + window_size,
        amplitude=float(parameters[0]),
        baseline=float(parameters[2]),
        covariance=covariance_result,
        attempted_windows=attempted,
        successful_windows=successful,
    )


__all__ = [
    "GrowthFitError",
    "GrowthFitResult",
    "WeibullRootSelection",
    "calibrate_common_weibull_time_scale",
    "calibrate_weibull_generation_scale",
    "fit_exponential_growth",
    "growth_rate_from_generation_pmf",
    "growth_rate_from_generation_survival",
    "growth_rate_from_infectiousness_kernel",
    "growth_rate_from_survival",
    "reproduction_number_from_generation_pmf",
    "reproduction_number_from_generation_survival",
    "reproduction_number_from_infectiousness_kernel",
    "reproduction_number_from_survival",
    "reproduction_number_from_weibull_generation_interval",
]
