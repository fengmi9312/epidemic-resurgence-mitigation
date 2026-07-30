"""Tests for independent-source infection probability calculations."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from src.epidemiology import effective_reproduction_number, effective_reproduction_number_and_susceptible_gradient, infection_probability_from_exposures


def test_infection_probability_matches_legacy_product_formula() -> None:
    exposures = np.array([[1.0, 2.0], [0.0, 0.5]])
    probabilities = np.array([0.1, 0.2])
    expected = 1.0 - np.power(1.0 - probabilities[None, :], exposures).prod(axis=1)
    np.testing.assert_allclose(infection_probability_from_exposures(exposures, probabilities), expected)


def test_infection_probability_handles_certain_sources_and_zero_exposure() -> None:
    exposures = np.array([[0.0, 0.0], [0.0, 2.0], [3.0, 0.0]])
    probabilities = np.array([0.2, 1.0])
    np.testing.assert_allclose(
        infection_probability_from_exposures(exposures, probabilities),
        np.array([0.0, 1.0, 1.0 - 0.8**3]),
    )


def test_sparse_and_dense_exposure_results_match() -> None:
    exposures = np.array([[0.0, 1.5], [2.0, 0.0]])
    probabilities = np.array([0.3, 0.4])
    dense = infection_probability_from_exposures(exposures, probabilities)
    sparse_result = infection_probability_from_exposures(sparse.csr_matrix(exposures), probabilities)
    np.testing.assert_allclose(sparse_result, dense)


@pytest.mark.parametrize(
    "exposures, probabilities",
    [
        ([1.0, 2.0], [0.1, 0.2]),
        ([[-1.0]], [0.1]),
        ([[1.0]], [1.1]),
        ([[1.0, 2.0]], [0.1]),
    ],
)
def test_infection_probability_rejects_invalid_inputs(exposures, probabilities) -> None:
    with pytest.raises(ValueError):
        infection_probability_from_exposures(exposures, probabilities)


def test_reproduction_number_susceptible_gradient_matches_finite_difference() -> None:
    susceptible = np.array([0.7, 0.5])
    transmission = np.array([[1.2, 0.4], [0.3, 0.9]])
    effective = np.array([0.8, 1.1])
    value, gradient = effective_reproduction_number_and_susceptible_gradient(susceptible, transmission, effective)
    finite_difference = np.zeros_like(susceptible)
    step = 1e-6
    for index in range(susceptible.size):
        plus = susceptible.copy()
        minus = susceptible.copy()
        plus[index] += step
        minus[index] -= step
        finite_difference[index] = (effective_reproduction_number(plus, transmission, effective) - effective_reproduction_number(minus, transmission, effective)) / (2.0 * step)

    assert np.isclose(value, effective_reproduction_number(susceptible, transmission, effective))
    np.testing.assert_allclose(gradient, finite_difference, rtol=1e-5, atol=1e-7)


def test_reproduction_number_gradient_rejects_repeated_dominant_eigenvalue() -> None:
    with pytest.raises(RuntimeError, match="not simple"):
        effective_reproduction_number_and_susceptible_gradient(np.ones(2), np.eye(2), np.ones(2))
