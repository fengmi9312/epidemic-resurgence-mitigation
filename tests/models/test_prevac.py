"""Tests for pre-vaccination controls."""

from __future__ import annotations

import numpy as np
import pytest

from src.models import nm_sir
from src.models._mixins import PrevacMixin


class PrevacTestModel(PrevacMixin, nm_sir):
    """Test-only composition of vaccination controls with the open model."""


@pytest.fixture
def prevac_model() -> PrevacTestModel:
    """Return a direct-contact model without any closure strategy."""
    return PrevacTestModel(i0=np.array([0.01, 0.02]), populations=np.array([0.6, 0.4]), contacts=np.array([[1.0, 0.3], [0.2, 0.8]]), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)


def test_prevac_strategy_reduces_susceptible_state(prevac_model):
    """Pre-vaccination parameters should subtract efficacy-weighted coverage from susceptible mass."""
    current_s = prevac_model.get_dist("s").copy()

    params = prevac_model.calc_param_from_prevac_strategy(np.array([0.1, 0.2]), efficacy=np.array([0.5, 0.25]))

    np.testing.assert_allclose(params["st"], current_s - np.array([0.05, 0.05]))


def test_set_prevac_mutates_current_susceptible_state(prevac_model):
    """Applying pre-vaccination should update the live susceptible state."""
    current_s = prevac_model.get_dist("s").copy()

    prevac_model.set_prevac(np.array([0.1, 0.2]), efficacy=np.array([0.5, 0.25]))

    np.testing.assert_allclose(prevac_model.get_dist("s"), current_s - np.array([0.05, 0.05]))


def test_prevac_rejects_out_of_bounds_coverage(prevac_model):
    """Coverage values outside [0, 1] should be rejected."""
    with pytest.raises(ValueError, match="prevac"):
        prevac_model.calc_param_from_prevac_strategy(np.array([1.5, 0.0]), efficacy=np.ones(2))


def test_prevac_can_skip_unit_interval_validation_for_external_differentiation(prevac_model):
    current_s = prevac_model.get_dist("s").copy()
    coverage = np.array([-0.1, 0.2])

    params = prevac_model.calc_param_from_prevac_strategy(coverage, efficacy=np.array([0.5, 0.25]), validate_bounds=False)

    np.testing.assert_allclose(params["st"], current_s - coverage * np.array([0.5, 0.25]))
