"""Tests for survival handling required by the closure runtime."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import (
    as_survival_matrix,
    hazard_from_survival,
    validate_survival,
    weibull_mean,
    weibull_survival,
)


def test_shape_one_weibull_matches_exponential_curve() -> None:
    """A shape-one Weibull follows the exponential survival equation."""
    rate = 0.4
    time = np.arange(20, dtype=float) * 0.25
    expected = np.exp(-rate * time)
    np.testing.assert_allclose(weibull_survival(1.0, 1.0 / rate, n_steps=20, step_size=0.25), expected)


def test_weibull_mean_matches_known_shape_two_value() -> None:
    """The retained mean helper follows scale times Gamma(1 + 1 / shape)."""
    assert weibull_mean(shape=2.0, scale=4.0) == pytest.approx(2.0 * np.sqrt(np.pi))


def test_hazard_conversion_handles_one_and_two_dimensional_curves() -> None:
    """Conditional hazards are computed independently for each group."""
    one_dimensional = np.array([1.0, 0.8, 0.5, 0.1, 0.0])
    two_dimensional = np.column_stack([one_dimensional, np.array([1.0, 0.9, 0.7, 0.3, 0.0])])
    np.testing.assert_allclose(hazard_from_survival(one_dimensional), np.array([0.2, 0.375, 0.8, 1.0]))
    np.testing.assert_allclose(hazard_from_survival(two_dimensional), np.array([[0.2, 0.1], [0.375, 2.0 / 9.0], [0.8, 4.0 / 7.0], [1.0, 1.0]]))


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
    np.testing.assert_array_equal(survival, np.array([1.0, 0.5, 0.5, 0.0]))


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


@pytest.mark.parametrize("kwargs", [{"shape": 0.0, "scale": 2.0}, {"shape": 2.0, "scale": 0.0}])
def test_weibull_builder_rejects_invalid_parameters(kwargs: dict[str, float]) -> None:
    """The retained Weibull constructor rejects invalid shapes and scales."""
    with pytest.raises(ValueError):
        weibull_survival(**kwargs, n_steps=10)
