"""Focused contracts for the eight-age uniform contact-scale experiment."""

from __future__ import annotations

import numpy as np
import pytest

from experiments.age_contact_scale_rebound.model import CONTACT_SCALES, R0_VALUES, _example_model, build_reference, grid_row, predict_pair


@pytest.fixture(scope="module")
def reference():
    return build_reference()


def test_grid_axes_and_reference_use_existing_us_eight_age_inputs(reference):
    assert R0_VALUES.size == CONTACT_SCALES.size == 101
    np.testing.assert_allclose(R0_VALUES, np.linspace(1.0, 11.0, 101), rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(CONTACT_SCALES, np.linspace(0.0, 1.0, 101), rtol=0.0, atol=1e-14)
    assert reference.settings.region_code == "840"
    assert reference.settings.contact_variant == "reciprocal"
    assert len(reference.context.mixing.age_labels) == 8
    assert reference.context.achieved_r0 == pytest.approx(1.0, abs=1e-10)


def test_zero_and_full_contact_scaling_select_the_correct_terminal_branches(reference):
    suppressed = predict_pair(reference, 2.0, 0.0)
    unchanged = predict_pair(reference, 2.0, 1.0)
    np.testing.assert_allclose(suppressed.first_by_age, reference.settings.model.initial_infection, rtol=0.0, atol=1e-12)
    assert suppressed.second_fraction > suppressed.first_fraction
    np.testing.assert_allclose(unchanged.second_by_age, unchanged.first_by_age, rtol=0.0, atol=1e-10)
    assert suppressed.reopened_rt_at_first_final > 1.0
    assert unchanged.reopened_rt_at_first_final < 1.0


def test_record_contains_population_weighted_and_age_specific_final_states(reference):
    row = grid_row(reference, 10, 60, 2.0, 0.6)
    weights = reference.context.population_weights
    first = np.array([row[f"first_final_age_{age}_fraction"] for age in range(8)])
    second = np.array([row[f"second_final_age_{age}_fraction"] for age in range(8)])
    assert row["contact_reduction"] == pytest.approx(0.4, abs=1e-15)
    assert row["npi_on_r0"] == pytest.approx(1.2, abs=1e-15)
    assert row["first_final_fraction"] == pytest.approx(weights @ first, abs=1e-12)
    assert row["second_final_fraction"] == pytest.approx(weights @ second, abs=1e-12)
    assert np.all(second >= first)


def test_finite_day_model_scales_the_whole_contact_matrix_with_one_number(reference):
    model = _example_model(reference)
    fully_open = model.transmission_matrix
    model.set_closure(np.full(4, 0.4))
    np.testing.assert_allclose(model.transmission_matrix, 0.6 * fully_open, rtol=0.0, atol=1e-14)
    model.clear_closure()
    np.testing.assert_allclose(model.transmission_matrix, fully_open, rtol=0.0, atol=1e-14)


@pytest.mark.parametrize("base_r0,contact_scale", [(0.0, 0.5), (2.0, -0.1), (2.0, 1.1), (np.nan, 0.5)])
def test_out_of_domain_scales_are_rejected(reference, base_r0, contact_scale):
    with pytest.raises(ValueError):
        predict_pair(reference, base_r0, contact_scale)
