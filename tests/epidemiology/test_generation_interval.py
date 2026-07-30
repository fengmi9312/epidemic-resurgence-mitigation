"""Tests for generation-interval and effective-infectiousness utilities."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import special

from src.epidemiology import (
    conditional_effective_infectiousness_weibull,
    effective_infectiousness_from_survival,
    effective_infectiousness_weibull,
    generation_interval_pmf_from_survival,
    generation_interval_survival,
    infectiousness_kernel_from_survival,
    weibull_generation_interval_mean,
)
from src.models import nm_sir


INFECTION_SURVIVAL = np.array([1.0, 0.8, 0.5, 0.1, 0.0])
REMOVAL_SURVIVAL = np.array([1.0, 0.9, 0.6, 0.2, 0.0])
EXPECTED_KERNEL = np.array([0.2, 0.3375, 0.48, 0.2])


def test_kernel_includes_transition_into_explicit_terminal_zero() -> None:
    """Current model semantics include the transition into the first zero."""
    kernel = infectiousness_kernel_from_survival(INFECTION_SURVIVAL, REMOVAL_SURVIVAL)
    assert kernel.shape == (4, 1)
    np.testing.assert_allclose(kernel[:, 0], EXPECTED_KERNEL)


def test_effective_infectiousness_uses_stable_log_sum() -> None:
    """Effective infectiousness is the sum of per-step log escape terms."""
    expected = -np.log1p(-EXPECTED_KERNEL).sum()
    actual = effective_infectiousness_from_survival(INFECTION_SURVIVAL, REMOVAL_SURVIVAL)
    np.testing.assert_allclose(actual, np.array([expected]))


def test_generation_interval_pmf_and_survival_are_normalized() -> None:
    """Generation-interval outputs are non-negative and carry unit mass."""
    pmf = generation_interval_pmf_from_survival(INFECTION_SURVIVAL, REMOVAL_SURVIVAL)
    survival = generation_interval_survival(INFECTION_SURVIVAL, REMOVAL_SURVIVAL)
    np.testing.assert_allclose(pmf[:, 0], EXPECTED_KERNEL / EXPECTED_KERNEL.sum())
    np.testing.assert_allclose(pmf.sum(axis=0), np.ones(1))
    np.testing.assert_allclose(survival[0], np.ones(1))
    np.testing.assert_allclose(survival[-1], np.zeros(1))
    assert np.all(np.diff(survival, axis=0) <= 0.0)


def test_positive_tail_changes_only_when_append_zero_is_requested() -> None:
    """The terminal hazard is never silently introduced by preserve mode."""
    infection = INFECTION_SURVIVAL[:-1]
    removal = REMOVAL_SURVIVAL[:-1]
    preserved = infectiousness_kernel_from_survival(infection, removal, tail_policy="preserve")
    appended = infectiousness_kernel_from_survival(infection, removal, tail_policy="append_zero")
    np.testing.assert_allclose(preserved[:, 0], EXPECTED_KERNEL[:-1])
    np.testing.assert_allclose(appended[:, 0], EXPECTED_KERNEL)


def test_default_positive_tail_policy_matches_model_input_normalization() -> None:
    """Public raw-input defaults and the stateful model append the same zero."""
    infection = INFECTION_SURVIVAL[:-1]
    removal = REMOVAL_SURVIVAL[:-1]
    public_kernel = infectiousness_kernel_from_survival(infection, removal)
    model = nm_sir(
        i0=0.01,
        populations=np.array([1.0]),
        contacts=np.ones((1, 1)),
        k=1.0,
        srv_inf=infection,
        srv_rem=removal,
        chunk_size=20,
    )
    np.testing.assert_allclose(public_kernel, model.get_attr("haz_cum"))


def test_grouped_and_shared_survival_inputs_broadcast_by_group() -> None:
    """A shared one-dimensional curve can pair with grouped removal curves."""
    grouped_removal = np.column_stack([REMOVAL_SURVIVAL, REMOVAL_SURVIVAL])
    kernel = infectiousness_kernel_from_survival(INFECTION_SURVIVAL, grouped_removal)
    assert kernel.shape == (4, 2)
    np.testing.assert_allclose(kernel[:, 0], kernel[:, 1])


def test_weibull_closed_forms_have_simple_equal_shape_limits() -> None:
    """Equal Weibull shapes and scales give known closed-form results."""
    parameters = {
        "infection_shape": 2.0,
        "infection_scale": 4.0,
        "removal_shape": 2.0,
        "removal_scale": 4.0,
    }
    assert effective_infectiousness_weibull(**parameters) == pytest.approx(1.0)
    assert conditional_effective_infectiousness_weibull(elapsed_time=0.0, **parameters) == pytest.approx(1.0)
    assert conditional_effective_infectiousness_weibull(elapsed_time=3.0, **parameters) == pytest.approx(1.0)
    assert weibull_generation_interval_mean(
        infection_shape=2.0,
        removal_shape=2.0,
        removal_scale=4.0,
    ) == pytest.approx(2.0 * np.sqrt(np.pi))


def test_conditional_weibull_remains_correct_after_gamma_tail_underflow() -> None:
    """Scaled upper-Gamma evaluation remains stable for very large times."""
    equal_shape = conditional_effective_infectiousness_weibull(
        elapsed_time=200.0,
        infection_shape=2.0,
        infection_scale=4.0,
        removal_shape=2.0,
        removal_scale=4.0,
    )
    shape_ratio_two = conditional_effective_infectiousness_weibull(
        elapsed_time=200.0,
        infection_shape=4.0,
        infection_scale=4.0,
        removal_shape=2.0,
        removal_scale=4.0,
    )
    shape_ratio_half = conditional_effective_infectiousness_weibull(
        elapsed_time=200.0,
        infection_shape=1.0,
        infection_scale=4.0,
        removal_shape=2.0,
        removal_scale=4.0,
    )
    assert equal_shape == pytest.approx(1.0)
    assert shape_ratio_two == pytest.approx(2.0 * (2500.0 + 1.0))
    assert shape_ratio_half == pytest.approx(0.5 * np.sqrt(np.pi) * special.erfcx(50.0))


def test_conditional_weibull_rejects_unrepresentable_scaled_time() -> None:
    """Extreme finite inputs fail explicitly instead of becoming a false zero."""
    with pytest.raises(FloatingPointError, match="scaled elapsed time"):
        conditional_effective_infectiousness_weibull(
            elapsed_time=1e308,
            infection_shape=2.0,
            infection_scale=1.0,
            removal_shape=2.0,
            removal_scale=1.0,
        )


def test_model_core_reuses_public_kernel_and_lambda_semantics() -> None:
    """The stateful model and public utilities agree for every group."""
    model = nm_sir(
        i0=0.01,
        populations=np.array([0.4, 0.6]),
        contacts=np.eye(2),
        k=1.0,
        srv_inf=INFECTION_SURVIVAL,
        srv_rem=REMOVAL_SURVIVAL,
        chunk_size=20,
    )
    expected_kernel = np.repeat(EXPECTED_KERNEL[:, None], 2, axis=1)
    expected_lambda = np.repeat(-np.log1p(-EXPECTED_KERNEL).sum(), 2)
    np.testing.assert_allclose(model.get_attr("haz_cum"), expected_kernel)
    np.testing.assert_allclose(model.get_attr("lambda_eff"), expected_lambda)
