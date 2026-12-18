"""Tests for the stateless pre-vaccination calculations."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import effective_reproduction_number
from src.prevaccination import prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination, susceptible_after_prevaccination, total_prevaccination


def test_susceptible_after_prevaccination_uses_targeted_coverage_equivalent():
    susceptible = np.array([0.8, 0.4])
    coverage = np.array([0.2, 0.5])
    efficacy = np.array([0.5, 0.25])

    np.testing.assert_allclose(susceptible_after_prevaccination(susceptible, coverage, efficacy), np.array([0.7, 0.275]))
    np.testing.assert_allclose(susceptible_after_prevaccination(susceptible, 0.2, 0.5), susceptible - 0.1)


def test_prevaccination_validates_age_vectors_and_available_susceptible_mass():
    with pytest.raises(ValueError, match="length 2"):
        susceptible_after_prevaccination(np.array([0.8, 0.4]), np.array([0.1, 0.2, 0.3]), 0.8)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        susceptible_after_prevaccination(np.array([0.8, 0.4]), np.array([1.1, 0.0]), 0.8)
    with pytest.raises(ValueError, match="cannot exceed susceptible"):
        susceptible_after_prevaccination(np.array([0.1, 0.8]), np.array([0.5, 0.0]), np.array([0.5, 1.0]))
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        susceptible_after_prevaccination(np.array([1.2, 0.4]), 0.1, 0.8)
    with pytest.raises(ValueError, match="finite"):
        susceptible_after_prevaccination(np.array([0.8, 0.4]), 0.1, np.nan)


def test_prevaccination_upper_bounds_include_zero_efficacy_and_total_units():
    upper = prevaccination_coverage_upper_bounds(np.array([0.1, 0.8, 0.4]), np.array([0.5, 1.0, 0.0]))

    np.testing.assert_allclose(upper, np.array([0.2, 0.8, 1.0]))
    assert np.isclose(total_prevaccination(upper, np.array([0.5, 0.3, 0.2])), 0.54)
    assert np.isclose(total_prevaccination(upper, np.array([500.0, 300.0, 200.0])), 540.0)
    with pytest.raises(ValueError, match="positive total"):
        total_prevaccination(upper, np.zeros(3))
    with pytest.raises(ValueError, match="populations"):
        total_prevaccination(np.array([0.1, 0.2, 0.3, 0.4]), np.ones((2, 2)))


def test_reproduction_number_after_prevaccination_uses_reduced_susceptible_state():
    susceptible = np.array([0.7, 0.5])
    coverage = np.array([0.2, 0.1])
    efficacy = np.array([0.8, 0.9])
    transmission = np.array([[1.6, 0.4], [0.3, 1.2]])
    effective = np.array([0.8, 1.0])
    expected_susceptible = susceptible_after_prevaccination(susceptible, coverage, efficacy)

    observed = reproduction_number_after_prevaccination(coverage, efficacy, susceptible=susceptible, transmission_matrix=transmission, effective_infectiousness=effective)

    assert np.isclose(observed, effective_reproduction_number(expected_susceptible, transmission, effective))
    assert observed <= effective_reproduction_number(susceptible, transmission, effective)
