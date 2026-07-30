"""Tests for residence-density closure controls."""

from __future__ import annotations

import numpy as np


def test_residence_closure_strategy_reduces_transmission_matrix(residence_closure_model):
    """Residence closure should reduce density-derived transmission."""
    baseline_totmat = residence_closure_model.get_attr("totmat").copy()

    params = residence_closure_model.calc_param_from_residence_closure_strategy(np.array([0.5, 0.0]))

    assert params["totmat"].shape == baseline_totmat.shape
    assert params["totmat"].sum() < baseline_totmat.sum()


def test_set_and_clear_residence_closure_refreshes_model_state(residence_closure_model):
    """Applying and clearing residence closure should restore the open state."""
    baseline_contacts = residence_closure_model.get_attr("contacts").copy()
    baseline_totmat = residence_closure_model.get_attr("totmat").copy()

    residence_closure_model.set_residence_closure(np.array([0.5, 0.0]))

    np.testing.assert_allclose(residence_closure_model.get_attr("residence_closure"), np.array([0.5, 0.0]))
    assert residence_closure_model.get_attr("totmat").sum() < baseline_totmat.sum()

    residence_closure_model.clear_residence_closure()

    np.testing.assert_allclose(residence_closure_model.get_attr("residence_closure"), np.zeros(2))
    np.testing.assert_allclose(residence_closure_model.get_attr("contacts"), baseline_contacts)
    np.testing.assert_allclose(residence_closure_model.get_attr("totmat"), baseline_totmat)
