"""Tests for priority grouping and vaccine allocation utilities."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import (
    allocate_vaccine_with_priority,
    group_indices_by_priority,
    normalized_allocation_inequity,
)


def test_group_indices_by_priority_is_stable_across_ties() -> None:
    assert group_indices_by_priority([2.0, 1.0, 2.0, 3.0]) == ((3,), (0, 2), (1,))
    assert group_indices_by_priority([5.0, 5.0, 5.0]) == ((0, 1, 2),)
    assert group_indices_by_priority([-1.0, -3.0, -2.0]) == ((0,), (2,), (1,))
    assert group_indices_by_priority([2.0, 1.0, 2.0], descending=False) == ((1,), (0, 2))


def test_normalized_allocation_inequity_has_expected_extremes() -> None:
    assert normalized_allocation_inequity([1.0, 1.0, 1.0]) == pytest.approx(0.0)
    assert normalized_allocation_inequity([1.0, 0.0, 0.0]) == pytest.approx(1.0)
    assert normalized_allocation_inequity([1.0, 2.0, 3.0]) == pytest.approx(1.0 / 3.0)
    assert normalized_allocation_inequity([20.0, 10.0, 30.0]) == pytest.approx(1.0 / 3.0)
    with pytest.raises(ValueError, match="positive total"):
        normalized_allocation_inequity([0.0, 0.0])


def test_allocate_vaccine_with_priority_uses_two_stages() -> None:
    susceptible = np.array([0.5, 0.2, 0.8])
    populations = np.array([100.0, 200.0, 50.0])
    allocation = allocate_vaccine_with_priority(
        susceptible,
        populations,
        70.0,
        priority_groups=[0],
    )
    np.testing.assert_allclose(allocation, np.array([0.5, 0.05, 0.2]))
    assert allocation @ populations == pytest.approx(70.0)
    assert np.all(allocation <= susceptible)


def test_allocate_vaccine_without_priority_and_with_excess_supply() -> None:
    susceptible = np.array([0.5, 0.25])
    populations = np.array([100.0, 200.0])
    proportional = allocate_vaccine_with_priority(susceptible, populations, 50.0)
    np.testing.assert_allclose(proportional, np.array([0.25, 0.125]))
    saturated = allocate_vaccine_with_priority(susceptible, populations, 1_000.0)
    np.testing.assert_allclose(saturated, susceptible)


@pytest.mark.parametrize("priority", [[0, 0], [-1], [3], [True]])
def test_allocate_vaccine_rejects_invalid_priority_indices(priority) -> None:
    with pytest.raises(ValueError):
        allocate_vaccine_with_priority([0.5, 0.5, 0.5], [1.0, 1.0, 1.0], 1.0, priority_groups=priority)
