"""Tests for four-setting age-region contact construction and closure."""

from __future__ import annotations

import numpy as np
import pytest

from src.models import nm_sir_age_region_closure


SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])


def make_age_region_model() -> nm_sir_age_region_closure:
    """Return a two-age model with unequal population weights."""
    survival = np.array([1.0, 0.8, 0.3, 0.0])
    return nm_sir_age_region_closure(i0=np.array([0.01, 0.02]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=survival, srv_rem=survival, chunk_size=20)


def test_age_region_model_converts_per_person_rates_without_double_population_weighting():
    model = make_age_region_model()
    total_rates = SETTING_RATES.sum(axis=0)
    populations = np.array([0.8, 0.2])
    np.testing.assert_allclose(model.get_attr("contact_rates"), total_rates)
    np.testing.assert_allclose(model.get_attr("contacts"), total_rates / populations[None, :])
    np.testing.assert_allclose(model.get_attr("totmat"), 0.35 * total_rates)


def test_each_closure_coordinate_removes_only_its_setting_matrix():
    model = make_age_region_model()
    for setting_index in range(4):
        closure = np.zeros(4)
        closure[setting_index] = 1.0
        parameters = model.calc_param_from_age_region_closure_strategy(closure)
        expected_rates = SETTING_RATES.sum(axis=0) - SETTING_RATES[setting_index]
        np.testing.assert_allclose(parameters["contact_rates"], expected_rates)
        np.testing.assert_allclose(parameters["totmat"], model.get_attr("k") * expected_rates)


def test_setting_closure_preserves_population_weighted_reciprocity():
    population_counts = np.array([80.0, 20.0])
    reciprocal_rates = SETTING_RATES.copy()
    reciprocal_rates[:, 1, 0] = population_counts[0] * reciprocal_rates[:, 0, 1] / population_counts[1]
    survival = np.array([1.0, 0.8, 0.3, 0.0])
    model = nm_sir_age_region_closure(i0=np.array([0.01, 0.02]), contact_rates_by_setting=reciprocal_rates, population_counts=population_counts, age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=survival, srv_rem=survival, chunk_size=20)

    parameters = model.calc_param_from_age_region_closure_strategy(np.array([0.15, 0.35, 0.55, 0.75]))
    contact_rates = parameters["contact_rates"]
    contact_flows = population_counts[:, None] * contact_rates

    np.testing.assert_allclose(contact_flows, contact_flows.T, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(parameters["contacts"], parameters["contacts"].T, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(model.get_attr("totmat"), model.get_attr("k") * reciprocal_rates.sum(axis=0), rtol=1e-12, atol=1e-12)


def test_set_and_clear_age_region_closure_restore_open_state():
    model = make_age_region_model()
    baseline = model.get_attr("totmat").copy()
    closure = np.array([0.1, 0.4, 0.3, 0.2])
    model.set_age_region_closure(closure)
    np.testing.assert_allclose(model.get_attr("age_region_closure"), closure)
    assert model.get_attr("totmat").sum() < baseline.sum()
    model.clear_age_region_closure()
    np.testing.assert_allclose(model.get_attr("age_region_closure"), np.zeros(4))
    np.testing.assert_allclose(model.get_attr("totmat"), baseline)
    assert not hasattr(model, "calc_param_from_prevac_strategy")


def test_age_region_closure_torch_gradient_matches_exact_derivative():
    torch = pytest.importorskip("torch")
    model = make_age_region_model()
    closure = torch.tensor([0.1, 0.2, 0.3, 0.4], dtype=torch.float64, requires_grad=True)
    value = model.calc_param_from_age_region_closure_strategy(closure)["totmat"].sum()
    value.backward()
    expected = -model.get_attr("k") * SETTING_RATES.sum(axis=(1, 2))
    np.testing.assert_allclose(closure.grad.detach().numpy(), expected, rtol=1e-12, atol=1e-12)


def test_age_region_inputs_require_fixed_setting_order_and_positive_populations():
    survival = np.array([1.0, 0.5, 0.0])
    kwargs = dict(i0=0.01, contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.2, srv_inf=survival, srv_rem=survival)
    with pytest.raises(ValueError, match="setting_names"):
        nm_sir_age_region_closure(**kwargs, setting_names=("school", "home", "work", "other"))
    with pytest.raises(ValueError, match="strictly positive"):
        nm_sir_age_region_closure(**{**kwargs, "population_counts": np.array([100.0, 0.0])})
