"""Tests for Euler-Lotka transforms, calibration, and growth fitting."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import special

import src.epidemiology.growth as growth_module
from src.epidemiology import (
    GrowthFitError,
    calibrate_common_weibull_time_scale,
    calibrate_weibull_generation_scale,
    fit_exponential_growth,
    growth_rate_from_generation_pmf,
    growth_rate_from_generation_survival,
    growth_rate_from_infectiousness_kernel,
    growth_rate_from_survival,
    reproduction_number_from_generation_pmf,
    reproduction_number_from_generation_survival,
    reproduction_number_from_infectiousness_kernel,
    reproduction_number_from_survival,
    reproduction_number_from_weibull_generation_interval,
    weibull_survival,
)


def test_point_mass_generation_interval_has_closed_form_growth() -> None:
    pmf = np.zeros(6)
    pmf[5] = 1.0
    expected_growth = np.log(2.0) / 2.5
    growth = growth_rate_from_generation_pmf(
        reproduction_number=2.0,
        generation_pmf=pmf,
        step_size=0.5,
    )
    assert growth == pytest.approx(expected_growth)
    assert reproduction_number_from_generation_pmf(
        growth_rate=growth,
        generation_pmf=pmf,
        step_size=0.5,
    ) == pytest.approx(2.0)


def test_generation_survival_round_trip_supports_negative_growth() -> None:
    generation_survival = np.array([1.0, 1.0, 1.0, 0.0])
    growth = growth_rate_from_generation_survival(
        reproduction_number=0.5,
        generation_survival=generation_survival,
        step_size=1.0,
    )
    assert growth == pytest.approx(np.log(0.5) / 2.0)
    assert reproduction_number_from_generation_survival(
        growth_rate=growth,
        generation_survival=generation_survival,
        step_size=1.0,
    ) == pytest.approx(0.5)


def test_mass_only_at_time_zero_has_no_identifiable_growth_rate() -> None:
    for reproduction_number in (1.0, 2.0):
        with pytest.raises(ValueError, match="not identifiable"):
            growth_rate_from_generation_pmf(
                reproduction_number=reproduction_number,
                generation_pmf=[1.0],
                step_size=1.0,
            )


def test_kernel_lambda_transform_round_trip() -> None:
    kernel = np.array([0.2, 0.3375, 0.48, 0.2])
    effective = float(-np.log1p(-kernel).sum())
    growth_rate = 0.15
    reproduction_number = reproduction_number_from_infectiousness_kernel(
        growth_rate=growth_rate,
        infectiousness_kernel=kernel,
        effective_infectiousness=effective,
        step_size=0.5,
    )
    recovered_growth = growth_rate_from_infectiousness_kernel(
        reproduction_number=reproduction_number,
        infectiousness_kernel=kernel,
        effective_infectiousness=effective,
        step_size=0.5,
    )
    assert recovered_growth == pytest.approx(growth_rate)


def test_survival_growth_wrappers_preserve_model_kernel_definition() -> None:
    infection = np.array([1.0, 0.8, 0.5, 0.1, 0.0])
    removal = np.array([1.0, 0.9, 0.6, 0.2, 0.0])
    growth_rate = 0.1
    reproduction_number = reproduction_number_from_survival(
        growth_rate=growth_rate,
        infection_survival=infection,
        removal_survival=removal,
        step_size=1.0,
    )
    recovered = growth_rate_from_survival(
        reproduction_number=reproduction_number,
        infection_survival=infection,
        removal_survival=removal,
        step_size=1.0,
    )
    assert recovered == pytest.approx(growth_rate)


def test_raw_survival_default_matches_append_zero_then_model_preserve() -> None:
    infection = np.array([1.0, 0.8, 0.5])
    removal = np.array([1.0, 0.9, 0.6])
    growth_rate = 0.1
    default_reproduction_number = reproduction_number_from_survival(
        growth_rate=growth_rate,
        infection_survival=infection,
        removal_survival=removal,
        step_size=1.0,
    )

    infection_with_terminal_zero = np.append(infection, 0.0)
    removal_with_terminal_zero = np.append(removal, 0.0)
    model_reproduction_number = reproduction_number_from_survival(
        growth_rate=growth_rate,
        infection_survival=infection_with_terminal_zero,
        removal_survival=removal_with_terminal_zero,
        step_size=1.0,
        tail_policy="preserve",
    )
    assert default_reproduction_number == pytest.approx(model_reproduction_number)

    default_growth = growth_rate_from_survival(
        reproduction_number=default_reproduction_number,
        infection_survival=infection,
        removal_survival=removal,
        step_size=1.0,
    )
    model_growth = growth_rate_from_survival(
        reproduction_number=model_reproduction_number,
        infection_survival=infection_with_terminal_zero,
        removal_survival=removal_with_terminal_zero,
        step_size=1.0,
        tail_policy="preserve",
    )
    assert default_growth == pytest.approx(growth_rate)
    assert model_growth == pytest.approx(growth_rate)


def test_exponential_weibull_generation_interval_has_exact_transform_and_inverse() -> None:
    assert reproduction_number_from_weibull_generation_interval(
        growth_rate=0.2,
        shape=1.0,
        scale=5.0,
    ) == pytest.approx(2.0)
    assert calibrate_weibull_generation_scale(
        growth_rate=0.2,
        reproduction_number=2.0,
        shape=1.0,
    ) == pytest.approx(5.0)


def test_negative_growth_shape_two_weibull_matches_closed_form_log_transform() -> None:
    growth_rate = -30.0
    shape = 2.0
    scale = 1.0
    magnitude = -growth_rate * scale
    # For shape 2, E[exp(magnitude * T)] equals
    # 1 + magnitude * sqrt(pi) * exp(magnitude**2 / 4) * Phi(magnitude / sqrt(2)).
    log_nonconstant_term = (
        np.log(magnitude)
        + 0.5 * np.log(np.pi)
        + magnitude**2 / 4.0
        + special.log_ndtr(magnitude / np.sqrt(2.0))
    )
    expected_log_reproduction_number = -np.logaddexp(0.0, log_nonconstant_term)

    reproduction_number = reproduction_number_from_weibull_generation_interval(
        growth_rate=growth_rate,
        shape=shape,
        scale=scale,
    )
    assert np.log(reproduction_number) == pytest.approx(
        expected_log_reproduction_number,
        rel=1e-10,
        abs=1e-10,
    )


def test_weibull_log_laplace_handles_near_exponential_shape_and_narrow_peak() -> None:
    near_exponential_shape = np.nextafter(1.0, 2.0)
    assert reproduction_number_from_weibull_generation_interval(
        growth_rate=-0.5,
        shape=near_exponential_shape,
        scale=1.0,
    ) == pytest.approx(0.5, rel=1e-12)
    assert reproduction_number_from_weibull_generation_interval(
        growth_rate=-1e-16,
        shape=100.0,
        scale=1.0,
    ) <= 1.0
    assert reproduction_number_from_weibull_generation_interval(
        growth_rate=1000.0,
        shape=2.0,
        scale=1.0,
    ) == pytest.approx(500_003.0, rel=5e-11)


def test_weibull_log_laplace_handles_tiny_growth_and_underflowing_r0() -> None:
    positive = reproduction_number_from_weibull_generation_interval(
        growth_rate=1e-12,
        shape=1e6,
        scale=1.0,
    )
    negative = reproduction_number_from_weibull_generation_interval(
        growth_rate=-1e-12,
        shape=1e6,
        scale=1.0,
    )
    assert positive == pytest.approx(1.0 + 1e-12, abs=2e-16)
    assert negative == pytest.approx(1.0 - 1e-12, abs=2e-16)
    assert reproduction_number_from_weibull_generation_interval(
        growth_rate=-15.667791579196313,
        shape=1.0411003476772167,
        scale=1.0,
    ) == 0.0


def test_weibull_log_laplace_handles_large_shape_left_tail() -> None:
    concentrated = reproduction_number_from_weibull_generation_interval(
        growth_rate=100.0,
        shape=1e6,
        scale=1.0,
    )
    assert np.log(concentrated) == pytest.approx(99.99994227030736, abs=1e-10)

    # As shape tends to infinity, the Weibull interval tends to a point mass
    # at ``scale`` and therefore R0 tends to exp(growth_rate * scale).
    for growth_rate in (-1.0, 1.0):
        limiting = reproduction_number_from_weibull_generation_interval(
            growth_rate=growth_rate,
            shape=1e18,
            scale=1.0,
        )
        assert limiting == pytest.approx(np.exp(growth_rate), rel=1e-12)


def test_nonexponential_weibull_generation_scale_round_trip() -> None:
    target = reproduction_number_from_weibull_generation_interval(
        growth_rate=0.12,
        shape=2.0,
        scale=4.0,
    )
    calibrated = calibrate_weibull_generation_scale(
        growth_rate=0.12,
        reproduction_number=target,
        shape=2.0,
    )
    assert calibrated == pytest.approx(4.0, rel=1e-8)


def test_common_weibull_model_time_scale_round_trip() -> None:
    true_coefficient = 2.0
    n_steps = 600
    step_size = 0.05
    infection = weibull_survival(2.0, true_coefficient * 3.0, n_steps=n_steps, step_size=step_size)
    removal = weibull_survival(2.5, true_coefficient * 4.0, n_steps=n_steps, step_size=step_size)
    target = reproduction_number_from_survival(
        growth_rate=0.15,
        infection_survival=infection,
        removal_survival=removal,
        step_size=step_size,
        tail_policy="preserve",
    )
    calibrated = calibrate_common_weibull_time_scale(
        growth_rate=0.15,
        reproduction_number=target,
        infection_shape=2.0,
        infection_base_scale=3.0,
        removal_shape=2.5,
        removal_base_scale=4.0,
        n_steps=n_steps,
        step_size=step_size,
        coefficient_bracket=(1.0, 3.0),
        tail_probability_tolerance=1e-5,
    )
    assert calibrated == pytest.approx(true_coefficient, rel=1e-8)


@pytest.mark.parametrize(
    ("root_selection", "expected_coefficient"),
    [
        ("smallest", 0.1039252791507084),
        ("largest", 0.3247838502125663),
    ],
)
def test_common_weibull_nonmonotone_calibration_selects_requested_root(root_selection: str, expected_coefficient: float) -> None:
    coefficient = calibrate_common_weibull_time_scale(
        growth_rate=0.15,
        reproduction_number=1.21,
        infection_shape=2.0,
        infection_base_scale=3.0,
        removal_shape=2.5,
        removal_base_scale=4.0,
        n_steps=50,
        step_size=0.1,
        coefficient_bracket=(0.1, 10.0),
        root_selection=root_selection,
    )
    assert coefficient == pytest.approx(expected_coefficient, rel=1e-8, abs=1e-10)


def test_common_weibull_nonmonotone_calibration_rejects_ambiguous_roots() -> None:
    with pytest.raises(ValueError, match="multiple"):
        calibrate_common_weibull_time_scale(
            growth_rate=0.15,
            reproduction_number=1.21,
            infection_shape=2.0,
            infection_base_scale=3.0,
            removal_shape=2.5,
            removal_base_scale=4.0,
            n_steps=50,
            step_size=0.1,
            coefficient_bracket=(0.1, 10.0),
            root_selection="raise",
        )


def test_common_weibull_calibration_finds_tangent_root() -> None:
    coefficient = calibrate_common_weibull_time_scale(
        growth_rate=0.15,
        reproduction_number=1.1764032113001073,
        infection_shape=2.0,
        infection_base_scale=3.0,
        removal_shape=2.5,
        removal_base_scale=4.0,
        n_steps=50,
        step_size=0.1,
        coefficient_bracket=(0.1, 10.0),
        root_selection="raise",
    )
    assert coefficient == pytest.approx(0.18334656332510058, abs=2e-8)


def test_fit_exponential_growth_recovers_exact_rate_and_earliest_tie() -> None:
    time = np.arange(40, dtype=float)
    confirmed = 0.02 * np.exp(0.12 * time) + 0.005
    result = fit_exponential_growth(confirmed, start_index=0, window_size=30)
    assert result.growth_rate == pytest.approx(0.12, abs=1e-10)
    assert result.r_squared == pytest.approx(1.0)
    assert result.window_start == 0
    assert result.window_end == 30
    assert result.attempted_windows == 11
    assert result.successful_windows == 11
    assert np.all(np.isfinite(result.covariance))
    with pytest.raises(ValueError):
        result.covariance[0, 0] = 0.0


def test_fit_exponential_growth_respects_sample_interval() -> None:
    sample_interval = 2.0
    observation_time = np.arange(30, dtype=float) * sample_interval
    confirmed = 2.0 * np.exp(0.12 * observation_time) + 1.0
    result = fit_exponential_growth(
        confirmed,
        start_index=0,
        window_size=20,
        sample_interval=sample_interval,
    )
    assert result.growth_rate == pytest.approx(0.12, abs=1e-9)


def test_fit_exponential_growth_accepts_narrow_valid_rate_bounds() -> None:
    time = np.arange(30, dtype=float)
    confirmed = 2.0 * np.exp(0.12 * time) + 1.0
    result = fit_exponential_growth(
        confirmed,
        start_index=0,
        window_size=20,
        growth_rate_bounds=(0.1199999995, 0.1200000005),
    )
    assert result.growth_rate == pytest.approx(0.12, abs=5e-10)


def test_fit_exponential_growth_scores_large_finite_values_without_overflow(monkeypatch) -> None:
    time = np.arange(6, dtype=float)
    confirmed = 1e300 * np.exp(0.05 * time)

    def fixed_curve_fit(*_args, **_kwargs):
        return np.array([1e300, 0.05, 0.0]), np.eye(3)

    monkeypatch.setattr(growth_module, "curve_fit", fixed_curve_fit)
    result = fit_exponential_growth(confirmed, start_index=0, window_size=5)
    assert np.isfinite(result.r_squared)
    assert result.r_squared == pytest.approx(1.0)


def test_fit_exponential_growth_fails_cleanly_when_no_window_succeeds(monkeypatch) -> None:
    confirmed = np.exp(0.1 * np.arange(10, dtype=float))

    def fail_curve_fit(*_args, **_kwargs):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(growth_module, "curve_fit", fail_curve_fit)
    with pytest.raises(GrowthFitError, match="no exponential-growth window"):
        fit_exponential_growth(confirmed, start_index=0, window_size=5)


def test_fit_exponential_growth_validates_cumulative_series() -> None:
    with pytest.raises(ValueError, match="non-decreasing"):
        fit_exponential_growth([1.0, 2.0, 1.5, 3.0, 4.0], start_index=0, window_size=4)
    with pytest.raises(GrowthFitError):
        fit_exponential_growth(np.ones(8), start_index=0, window_size=4)
