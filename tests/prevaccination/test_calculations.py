"""Tests for stateless pre-vaccination calculations."""

from __future__ import annotations

import numpy as np
import pytest

from src.prevaccination import prevaccination_coverage_upper_bounds, susceptible_after_prevaccination, total_prevaccination


def test_susceptible_after_prevaccination_applies_efficacy_weighted_coverage():
    susceptible = np.array([0.8, 0.4])
    coverage = np.array([0.2, 0.5])
    efficacy = np.array([0.5, 0.25])

    reduced = susceptible_after_prevaccination(susceptible, coverage, efficacy)

    np.testing.assert_allclose(reduced, np.array([0.7, 0.275]))


def test_prevaccination_rejects_reduction_beyond_susceptible_mass():
    with pytest.raises(ValueError, match="cannot exceed susceptible"):
        susceptible_after_prevaccination(np.array([0.1, 0.8]), np.array([0.5, 0.0]), np.array([0.5, 1.0]))


def test_prevaccination_upper_bounds_and_weighted_total_are_explicit():
    upper = prevaccination_coverage_upper_bounds(np.array([0.1, 0.8, 0.4]), np.array([0.5, 1.0, 0.0]))

    np.testing.assert_allclose(upper, np.array([0.2, 0.8, 1.0]))
    assert np.isclose(total_prevaccination(np.array([0.2, 0.8, 1.0]), np.array([0.5, 0.3, 0.2])), 0.54)
