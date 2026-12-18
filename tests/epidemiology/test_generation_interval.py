"""Tests for generation-interval and effective-infectiousness utilities."""

from __future__ import annotations

import numpy as np

from src.epidemiology import (
    effective_infectiousness_from_survival,
    generation_interval_pmf_from_survival,
    generation_interval_survival,
    infectiousness_kernel_from_survival,
)
from src.models import AgeRegionClosureModel


INFECTION_SURVIVAL = np.array([1.0, 0.8, 0.5, 0.1, 0.0])
REMOVAL_SURVIVAL = np.array([1.0, 0.9, 0.6, 0.2, 0.0])
EXPECTED_KERNEL = np.array([0.2, 0.3375, 0.48, 0.2])


def make_age_closure_model(*, i0, populations, contacts, k, srv_inf, srv_rem, chunk_size) -> AgeRegionClosureModel:
    """Build the active model while preserving a requested aggregate contact matrix."""
    population_counts = np.asarray(populations, dtype=float)
    population_fractions = population_counts / population_counts.sum()
    direct_contacts = np.asarray(contacts, dtype=float)
    setting_rates = np.zeros((4, population_counts.size, population_counts.size), dtype=float)
    setting_rates[0] = direct_contacts * population_fractions[None, :]
    return AgeRegionClosureModel(i0=i0, contact_rates_by_setting=setting_rates, population_counts=population_counts, age_labels=tuple(f"group-{index}" for index in range(population_counts.size)), region_name="Synthetic", k=k, srv_inf=srv_inf, srv_rem=srv_rem, chunk_size=chunk_size)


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
    model = make_age_closure_model(
        i0=0.01,
        populations=np.array([1.0]),
        contacts=np.ones((1, 1)),
        k=1.0,
        srv_inf=infection,
        srv_rem=removal,
        chunk_size=20,
    )
    np.testing.assert_allclose(public_kernel, model.infectiousness_kernel)


def test_grouped_and_shared_survival_inputs_broadcast_by_group() -> None:
    """A shared one-dimensional curve can pair with grouped removal curves."""
    grouped_removal = np.column_stack([REMOVAL_SURVIVAL, REMOVAL_SURVIVAL])
    kernel = infectiousness_kernel_from_survival(INFECTION_SURVIVAL, grouped_removal)
    assert kernel.shape == (4, 2)
    np.testing.assert_allclose(kernel[:, 0], kernel[:, 1])


def test_model_core_reuses_public_kernel_and_lambda_semantics() -> None:
    """The stateful model and public utilities agree for every group."""
    model = make_age_closure_model(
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
    np.testing.assert_allclose(model.infectiousness_kernel, expected_kernel)
    np.testing.assert_allclose(model.effective_infectiousness, expected_lambda)
