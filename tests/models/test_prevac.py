"""Tests for pre-vaccination controls."""

from __future__ import annotations

import numpy as np
import pytest


def test_prevac_strategy_reduces_susceptible_state(residence_closure_model):
    """Pre-vaccination parameters should subtract efficacy-weighted coverage from susceptible mass."""
    current_s = residence_closure_model.get_dist("s").copy()

    params = residence_closure_model.calc_param_from_prevac_strategy(np.array([0.1, 0.2]), efficacy=np.array([0.5, 0.25]))

    np.testing.assert_allclose(params["st"], current_s - np.array([0.05, 0.05]))


def test_set_prevac_mutates_current_susceptible_state(residence_closure_model):
    """Applying pre-vaccination should update the live susceptible state."""
    current_s = residence_closure_model.get_dist("s").copy()

    residence_closure_model.set_prevac(np.array([0.1, 0.2]), efficacy=np.array([0.5, 0.25]))

    np.testing.assert_allclose(residence_closure_model.get_dist("s"), current_s - np.array([0.05, 0.05]))


def test_prevac_rejects_out_of_bounds_coverage(residence_closure_model):
    """Coverage values outside [0, 1] should be rejected."""
    with pytest.raises(ValueError, match="prevac"):
        residence_closure_model.calc_param_from_prevac_strategy(np.array([1.5, 0.0]), efficacy=np.ones(2))


def test_prevac_can_skip_unit_interval_validation_for_external_differentiation(residence_closure_model):
    current_s = residence_closure_model.get_dist("s").copy()
    coverage = np.array([-0.1, 0.2])

    params = residence_closure_model.calc_param_from_prevac_strategy(coverage, efficacy=np.array([0.5, 0.25]), validate_bounds=False)

    np.testing.assert_allclose(params["st"], current_s - coverage * np.array([0.5, 0.25]))
