"""Tests for the retained multigroup final-size solver."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from src.epidemiology import solve_multigroup_final_size


def test_one_group_multigroup_solver_satisfies_final_size_equation() -> None:
    actual = solve_multigroup_final_size(
        total=[1.0],
        susceptible=[0.99],
        removed=[0.0],
        next_generation_matrix=[[2.0]],
        atol=1e-14,
        rtol=1e-12,
    )
    final_size = float(actual[0])
    assert final_size == pytest.approx(0.8002039676767995)
    assert final_size - 0.01 + 0.99 * np.expm1(-2.0 * final_size) == pytest.approx(0.0, abs=1e-14)


@pytest.mark.parametrize("reproduction_number", [0.999, 1.0, 1.001])
@pytest.mark.parametrize("initial_infected", [0.0, 1e-8])
def test_one_group_solver_is_stable_at_the_epidemic_threshold(reproduction_number: float, initial_infected: float) -> None:
    result = solve_multigroup_final_size(
        total=[1.0],
        susceptible=[1.0 - initial_infected],
        removed=[0.0],
        next_generation_matrix=[[reproduction_number]],
        atol=0.0,
        rtol=1e-10,
    )[0]
    if initial_infected == 0.0 and reproduction_number <= 1.0:
        assert result == 0.0
    residual = result - initial_infected + (1.0 - initial_infected) * np.expm1(
        -reproduction_number * result
    )
    assert residual == pytest.approx(0.0, abs=1e-14)


def test_multigroup_newton_fallback_handles_mixed_near_threshold_components() -> None:
    reproduction_numbers = np.array([0.999, 1.0, 1.001])
    result = solve_multigroup_final_size(
        total=np.ones(3),
        susceptible=np.ones(3),
        removed=np.zeros(3),
        next_generation_matrix=np.diag(reproduction_numbers),
        atol=0.0,
        rtol=1e-8,
    )
    residual = result + np.expm1(-reproduction_numbers * result)
    np.testing.assert_allclose(residual, np.zeros(3), atol=1e-15)
    assert result[0] == 0.0
    assert result[2] > 0.0


@pytest.mark.parametrize(
    "matrix",
    [np.ones((2, 2)) / 2.0, sparse.csr_matrix(np.ones((2, 2)) / 2.0)],
)
def test_zero_seed_critical_multigroup_returns_exact_trivial_solution(matrix) -> None:
    result = solve_multigroup_final_size(
        total=np.ones(2),
        susceptible=np.ones(2),
        removed=np.zeros(2),
        next_generation_matrix=matrix,
    )
    np.testing.assert_array_equal(result, np.zeros(2))


@pytest.mark.parametrize("seed", [1e-16, 1e-12])
def test_critical_multigroup_solver_resolves_tiny_positive_seed(seed: float) -> None:
    susceptible = np.full(2, 1.0 - seed)
    represented_seed = float(1.0 - susceptible[0])
    result = solve_multigroup_final_size(
        total=np.ones(2),
        susceptible=susceptible,
        removed=np.zeros(2),
        next_generation_matrix=np.ones((2, 2)) / 2.0,
        atol=0.0,
        rtol=1e-10,
    )
    np.testing.assert_allclose(result, np.full(2, result[0]), rtol=0.0, atol=1e-15)
    assert result[0] > represented_seed
    residual = result[0] - represented_seed + susceptible[0] * np.expm1(-result[0])
    assert residual == pytest.approx(0.0, abs=1e-15)


def test_diagonal_multigroup_and_sparse_solvers_match_independent_groups() -> None:
    infected = np.array([0.01, 0.02])
    reproduction_numbers = np.array([1.5, 2.5])
    matrix = np.diag(reproduction_numbers)
    kwargs = {
        "total": np.ones(2),
        "susceptible": 1.0 - infected,
        "removed": np.zeros(2),
        "atol": 1e-14,
        "rtol": 1e-12,
    }
    dense = solve_multigroup_final_size(next_generation_matrix=matrix, **kwargs)
    sparse_result = solve_multigroup_final_size(next_generation_matrix=sparse.csr_matrix(matrix), **kwargs)
    residual = dense - infected + (1.0 - infected) * np.expm1(-reproduction_numbers * dense)
    np.testing.assert_allclose(residual, np.zeros(2), rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(sparse_result, dense)
