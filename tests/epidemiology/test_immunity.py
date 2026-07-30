"""Tests for bounded Beta and delayed-immunity survival profiles."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import beta_survival, deterministic_survival, immunity_survival


def test_beta_survival_matches_legacy_normalized_domain() -> None:
    survival = beta_survival(2.0, 2.0, n_steps=5, delay_steps=2)
    np.testing.assert_allclose(survival, [1.0, 1.0, 1.0, 0.84375, 0.5, 0.15625, 0.0])


def test_deterministic_survival_returns_independent_float_arrays() -> None:
    first = deterministic_survival()
    second = deterministic_survival()
    np.testing.assert_array_equal(first, [1.0, 0.0])
    assert first.dtype == np.float64
    assert first is not second
    np.testing.assert_array_equal(deterministic_survival(delay_steps=2), [1.0, 1.0, 1.0, 0.0])
    np.testing.assert_array_equal(deterministic_survival(delay_steps=2, max_steps=4), [1.0, 1.0, 1.0, 0.0])
    with pytest.raises(ValueError, match="exceeds max_steps"):
        deterministic_survival(delay_steps=2, max_steps=3)


def test_delay_immunity_profile_matches_legacy_values() -> None:
    np.testing.assert_allclose(
        immunity_survival("delay", 2, samples_per_day=2),
        [1.0, 0.896484375, 0.5, 0.103515625, 0.0],
    )
    np.testing.assert_array_equal(immunity_survival("delay", 0, samples_per_day=2), [1.0, 0.0])


def test_delay_profile_caps_beta_width_then_adds_plateau() -> None:
    boundary = immunity_survival("delay", 6, samples_per_day=2)
    beyond = immunity_survival("delay", 7, samples_per_day=2)
    assert boundary.size == 13
    assert beyond.size == 14
    np.testing.assert_allclose(beyond[1:], boundary)


def test_variance_and_half_domain_profiles_are_valid_survival_curves() -> None:
    variance = immunity_survival("variance", 0.25, samples_per_day=2)
    assert variance.size == 21
    assert np.all(variance[:9] == 1.0)
    assert variance[-1] == 0.0
    assert np.all(np.diff(variance) <= 0.0)
    np.testing.assert_allclose(immunity_survival("var", 0.25, samples_per_day=2), variance)
    half_domain = immunity_survival("half_domain", 4, samples_per_day=2)
    assert half_domain.size == 9
    assert half_domain[0] == 1.0 and half_domain[-1] == 0.0
    np.testing.assert_array_equal(immunity_survival("half_domain", 0, samples_per_day=2), [1.0, 0.0])


@pytest.mark.parametrize(
    "call",
    [
        lambda: beta_survival(0.0, 2.0, n_steps=5),
        lambda: beta_survival(2.0, 2.0, n_steps=1),
        lambda: beta_survival(2.0, 2.0, n_steps=5, delay_steps=-1),
        lambda: beta_survival(2.0, 2.0, n_steps=5, delay_steps=3, max_steps=7),
        lambda: immunity_survival("delay", 1.5, samples_per_day=2),
        lambda: immunity_survival("variance", 1.5, samples_per_day=2),
        lambda: immunity_survival("unknown", 1, samples_per_day=2),
        lambda: immunity_survival("delay", 1, samples_per_day=0),
        lambda: immunity_survival("delay", 0, samples_per_day=2, max_steps=1),
        lambda: immunity_survival("delay", np.inf, samples_per_day=2),
        lambda: immunity_survival("variance", True, samples_per_day=2),
        lambda: beta_survival(True, 2.0, n_steps=5),
        lambda: beta_survival(2.0, 2.0, n_steps=np.inf),
    ],
)
def test_survival_profile_builders_reject_invalid_inputs(call) -> None:
    with pytest.raises(ValueError):
        call()
