"""Tests for independent-source infection probability calculations."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from src.epidemiology import effective_reproduction_number, infection_probability_from_exposures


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


def test_effective_reproduction_number_matches_one_group_product() -> None:
    value = effective_reproduction_number([0.5], [[4.0]], [0.75])
    assert value == pytest.approx(1.5)
