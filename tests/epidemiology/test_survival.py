"""Tests for survival-distribution construction and conversion."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import (
    as_survival_matrix,
    discrete_mean_from_survival,
    exponential_survival,
    gamma_mean,
    gamma_scale_from_mean,
    gamma_survival,
    hazard_from_survival,
    lognormal_mean,
    lognormal_mu_from_mean,
    lognormal_survival,
    pmf_from_survival,
    survival_from_hazard,
    validate_survival,
    weibull_mean,
    weibull_scale_from_mean,
    weibull_survival,
)


def test_exponential_matches_shape_one_weibull_and_gamma() -> None:
    """Shape-one Weibull and Gamma curves are exponential curves."""
    rate = 0.4
    expected = exponential_survival(rate, n_steps=20, step_size=0.25)
    np.testing.assert_allclose(weibull_survival(1.0, 1.0 / rate, n_steps=20, step_size=0.25), expected)
    np.testing.assert_allclose(gamma_survival(1.0, 1.0 / rate, n_steps=20, step_size=0.25), expected)


def test_distribution_mean_parameter_round_trips() -> None:
    """Mean-to-parameter helpers invert the corresponding mean formulas."""
    target = 6.5
    weibull_shape = 2.3
    gamma_shape = 3.2
    sigma = 0.7
    weibull_scale = weibull_scale_from_mean(mean=target, shape=weibull_shape)
    gamma_scale = gamma_scale_from_mean(mean=target, shape=gamma_shape)
    lognormal_mu = lognormal_mu_from_mean(mean=target, sigma=sigma)
    assert weibull_mean(shape=weibull_shape, scale=weibull_scale) == pytest.approx(target)
    assert gamma_mean(shape=gamma_shape, scale=gamma_scale) == pytest.approx(target)
    assert lognormal_mean(mu=lognormal_mu, sigma=sigma) == pytest.approx(target)


def test_lognormal_survival_starts_at_one_and_decreases() -> None:
    """The lognormal curve handles time zero without logarithm artifacts."""
    survival = lognormal_survival(mu=1.0, sigma=0.5, n_steps=20, step_size=0.25)
    assert survival[0] == 1.0
    assert np.all(np.isfinite(survival))
    assert np.all(np.diff(survival) <= 0.0)


def test_hazard_round_trip_preserves_one_and_two_dimensional_curves() -> None:
    """Survival-to-hazard conversion is reversible before numerical loss."""
    one_dimensional = np.array([1.0, 0.8, 0.5, 0.1, 0.0])
    two_dimensional = np.column_stack([one_dimensional, np.array([1.0, 0.9, 0.7, 0.3, 0.0])])
    np.testing.assert_allclose(survival_from_hazard(hazard_from_survival(one_dimensional)), one_dimensional)
    np.testing.assert_allclose(survival_from_hazard(hazard_from_survival(two_dimensional)), two_dimensional)


def test_pmf_and_discrete_left_endpoint_mean() -> None:
    """A terminal-zero curve produces a unit-mass PMF and documented mean."""
    survival = np.array([1.0, 0.5, 0.0])
    np.testing.assert_allclose(pmf_from_survival(survival), np.array([0.5, 0.5]))
    assert pmf_from_survival(survival).sum() == pytest.approx(1.0)
    assert discrete_mean_from_survival(survival, step_size=2.0) == pytest.approx(1.0)


def test_survival_matrix_tail_policies_are_explicit() -> None:
    """Preserving, requiring, and appending a terminal zero remain distinct."""
    positive_tail = np.array([1.0, 0.8, 0.5, 0.1])
    preserved = as_survival_matrix(positive_tail, n_groups=2, tail_policy="preserve")
    appended = as_survival_matrix(positive_tail, n_groups=2, tail_policy="append_zero")
    assert preserved.shape == (4, 2)
    assert appended.shape == (5, 2)
    np.testing.assert_allclose(appended[-1], np.zeros(2))
    with pytest.raises(ValueError, match="last value"):
        as_survival_matrix(positive_tail, tail_policy="require_zero")


def test_tolerance_sized_increase_is_projected_to_a_valid_curve() -> None:
    """Accepted floating-point noise does not produce negative event mass."""
    survival = validate_survival([1.0, 0.5, 0.5 + 5e-13, 0.0], atol=1e-12)
    assert np.all(np.diff(survival) <= 0.0)
    assert pmf_from_survival(survival).sum() == pytest.approx(1.0)


def test_discrete_mean_requires_complete_probability_mass() -> None:
    """A truncated positive tail is not mislabeled as a complete mean."""
    with pytest.raises(ValueError, match="must end at 0"):
        discrete_mean_from_survival([1.0, 0.5, 0.1])


@pytest.mark.parametrize(
    "survival, message",
    [
        ([0.9, 0.5], "first value"),
        ([1.0, 0.4, 0.5], "non-increasing"),
        ([1.0, -0.1], r"\[0, 1\]"),
        ([1.0, np.nan], "finite"),
    ],
)
def test_invalid_survival_curves_are_rejected(survival: list[float], message: str) -> None:
    """Malformed probability curves fail near their public entry point."""
    with pytest.raises(ValueError, match=message):
        validate_survival(survival)


@pytest.mark.parametrize(
    "builder, kwargs",
    [
        (exponential_survival, {"rate": -0.1}),
        (weibull_survival, {"shape": 0.0, "scale": 2.0}),
        (gamma_survival, {"shape": 2.0, "scale": 0.0}),
        (lognormal_survival, {"mu": 0.0, "sigma": 0.0}),
    ],
)
def test_distribution_builders_reject_invalid_parameters(builder, kwargs: dict[str, float]) -> None:
    """Distribution constructors reject invalid rates, shapes, and scales."""
    with pytest.raises(ValueError):
        builder(**kwargs, n_steps=10)
