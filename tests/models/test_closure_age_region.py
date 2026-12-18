"""Tests for four-setting age-region contact construction and closure."""

from __future__ import annotations

import numpy as np
import pytest

from src.models import AgeRegionClosureModel


SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])


def make_age_region_model() -> AgeRegionClosureModel:
    """Return a two-age model with unequal population weights."""
    survival = np.array([1.0, 0.8, 0.3, 0.0])
    return AgeRegionClosureModel(i0=np.array([0.01, 0.02]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=survival, srv_rem=survival, chunk_size=20)


def test_age_region_model_converts_per_person_rates_without_double_population_weighting():
    model = make_age_region_model()
    total_rates = SETTING_RATES.sum(axis=0)
    populations = np.array([0.8, 0.2])
    np.testing.assert_allclose(model.population_weights, populations)
    np.testing.assert_allclose(model.contact_rates, total_rates)
    np.testing.assert_allclose(model.transmission_matrix, 0.35 * total_rates)


def test_each_closure_coordinate_removes_only_its_setting_matrix():
    model = make_age_region_model()
    for setting_index in range(4):
        closure = np.zeros(4)
        closure[setting_index] = 1.0
        expected_rates = SETTING_RATES.sum(axis=0) - SETTING_RATES[setting_index]
        np.testing.assert_allclose(model.contact_rates_for(closure), expected_rates)
        np.testing.assert_allclose(model.transmission_matrix_for(closure), model.transmission_scale * expected_rates)


def test_setting_closure_preserves_population_weighted_reciprocity():
    population_counts = np.array([80.0, 20.0])
    reciprocal_rates = SETTING_RATES.copy()
    reciprocal_rates[:, 1, 0] = population_counts[0] * reciprocal_rates[:, 0, 1] / population_counts[1]
    survival = np.array([1.0, 0.8, 0.3, 0.0])
    model = AgeRegionClosureModel(i0=np.array([0.01, 0.02]), contact_rates_by_setting=reciprocal_rates, population_counts=population_counts, age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=survival, srv_rem=survival, chunk_size=20)

    closure = np.array([0.15, 0.35, 0.55, 0.75])
    contact_rates = model.contact_rates_for(closure)
    contact_flows = population_counts[:, None] * contact_rates

    np.testing.assert_allclose(contact_flows, contact_flows.T, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(model.transmission_matrix_for(closure), model.transmission_scale * contact_rates, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(model.transmission_matrix, model.transmission_scale * reciprocal_rates.sum(axis=0), rtol=1e-12, atol=1e-12)


def test_set_and_clear_closure_restore_open_state():
    model = make_age_region_model()
    baseline = model.transmission_matrix
    closure = np.array([0.1, 0.4, 0.3, 0.2])
    model.set_closure(closure)
    np.testing.assert_allclose(model.closure, closure)
    assert model.transmission_matrix.sum() < baseline.sum()
    model.clear_closure()
    np.testing.assert_allclose(model.closure, np.zeros(4))
    np.testing.assert_allclose(model.transmission_matrix, baseline)


def test_public_model_arrays_are_defensive_copies():
    model = make_age_region_model()
    names = ("closure", "contact_rates", "transmission_matrix", "susceptible", "infectious", "removed", "cumulative_infections", "infection_probability")
    expected = {name: getattr(model, name) for name in names}
    for name in names:
        getattr(model, name).fill(-1.0)
    for name in names:
        np.testing.assert_allclose(getattr(model, name), expected[name])


def test_age_region_closure_linear_response_matches_exact_derivative():
    model = make_age_region_model()
    closure = np.array([0.1, 0.2, 0.3, 0.4])
    delta = 0.05
    baseline = model.transmission_matrix_for(closure)
    for setting_index in range(4):
        shifted = closure.copy()
        shifted[setting_index] += delta
        observed_change = model.transmission_matrix_for(shifted) - baseline
        expected_change = -delta * model.transmission_scale * SETTING_RATES[setting_index]
        np.testing.assert_allclose(observed_change, expected_change, rtol=1e-12, atol=1e-12)


def test_age_region_inputs_require_fixed_setting_order_and_positive_populations():
    survival = np.array([1.0, 0.5, 0.0])
    kwargs = dict(i0=0.01, contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.2, srv_inf=survival, srv_rem=survival)
    with pytest.raises(ValueError, match="setting_names"):
        AgeRegionClosureModel(**kwargs, setting_names=("school", "home", "work", "other"))
    with pytest.raises(ValueError, match="strictly positive"):
        AgeRegionClosureModel(**{**kwargs, "population_counts": np.array([100.0, 0.0])})
