"""Tests for homogeneous and multigroup final-size utilities."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from src.epidemiology import (
    calibrate_transmission_scale_from_final_size,
    reproduction_number_from_final_size,
    solve_contact_network_final_size,
    solve_homogeneous_final_size,
    solve_multigroup_final_size,
)


def test_homogeneous_final_size_known_values_and_inverse() -> None:
    final_size = solve_homogeneous_final_size(reproduction_number=2.0, initial_infected=0.01)
    assert final_size == pytest.approx(0.8002039676767995)
    recovered = reproduction_number_from_final_size(final_size=final_size, initial_infected=0.01)
    assert recovered == pytest.approx(2.0)
    assert solve_homogeneous_final_size(
        reproduction_number=0.0,
        initial_infected=0.2,
        initial_removed=0.1,
    ) == pytest.approx(0.3)


def test_homogeneous_zero_seed_branch_is_explicit() -> None:
    major = solve_homogeneous_final_size(reproduction_number=3.0, branch="major_outbreak")
    physical = solve_homogeneous_final_size(reproduction_number=3.0, branch="physical")
    trivial = solve_homogeneous_final_size(reproduction_number=3.0, branch="trivial")
    assert major == pytest.approx(0.9404797907073595)
    assert physical == 0.0
    assert trivial == 0.0
    assert solve_homogeneous_final_size(reproduction_number=1.0) == 0.0
    with pytest.raises(ValueError, match="trivial branch"):
        solve_homogeneous_final_size(reproduction_number=3.0, initial_infected=0.01, branch="trivial")


def test_one_group_multigroup_solver_matches_homogeneous_equation() -> None:
    expected = solve_homogeneous_final_size(reproduction_number=2.0, initial_infected=0.01)
    actual = solve_multigroup_final_size(
        total=[1.0],
        susceptible=[0.99],
        removed=[0.0],
        next_generation_matrix=[[2.0]],
        atol=1e-14,
        rtol=1e-12,
    )
    np.testing.assert_allclose(actual, [expected], rtol=1e-9, atol=1e-11)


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
    expected = solve_homogeneous_final_size(
        reproduction_number=1.0,
        initial_infected=represented_seed,
    )
    result = solve_multigroup_final_size(
        total=np.ones(2),
        susceptible=susceptible,
        removed=np.zeros(2),
        next_generation_matrix=np.ones((2, 2)) / 2.0,
        atol=0.0,
        rtol=1e-10,
    )
    np.testing.assert_allclose(result, np.full(2, expected), rtol=1e-8, atol=1e-15)


def test_diagonal_multigroup_and_sparse_solvers_match_independent_groups() -> None:
    infected = np.array([0.01, 0.02])
    reproduction_numbers = np.array([1.5, 2.5])
    matrix = np.diag(reproduction_numbers)
    expected = np.array(
        [
            solve_homogeneous_final_size(reproduction_number=value, initial_infected=seed)
            for value, seed in zip(reproduction_numbers, infected, strict=True)
        ]
    )
    kwargs = {
        "total": np.ones(2),
        "susceptible": 1.0 - infected,
        "removed": np.zeros(2),
        "atol": 1e-14,
        "rtol": 1e-12,
    }
    dense = solve_multigroup_final_size(next_generation_matrix=matrix, **kwargs)
    sparse_result = solve_multigroup_final_size(next_generation_matrix=sparse.csr_matrix(matrix), **kwargs)
    np.testing.assert_allclose(dense, expected, rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(sparse_result, dense)


def test_contact_network_parameterization_and_scale_calibration_round_trip() -> None:
    target = solve_homogeneous_final_size(reproduction_number=2.0, initial_infected=0.01)
    direct = solve_contact_network_final_size(
        transmission_scale=1.0,
        population_weights=[1.0],
        contacts=[[4.0]],
        effective_infectiousness=0.5,
        initial_infected=0.01,
    )
    np.testing.assert_allclose(direct, [target], rtol=1e-8)
    calibrated = calibrate_transmission_scale_from_final_size(
        target_weighted_final_size=target,
        population_weights=[1.0],
        contacts=[[4.0]],
        effective_infectiousness=0.5,
        initial_infected=0.01,
        bracket=(0.0, 2.0),
    )
    assert calibrated == pytest.approx(1.0, rel=2e-8)


def test_transmission_scale_calibration_fails_for_target_below_baseline() -> None:
    with pytest.raises(ValueError, match="could not be bracketed"):
        calibrate_transmission_scale_from_final_size(
            target_weighted_final_size=0.001,
            population_weights=[1.0],
            contacts=[[1.0]],
            effective_infectiousness=1.0,
            initial_infected=0.01,
            bracket=(0.0, 1.0),
            max_bracket_expansions=3,
        )


def test_transmission_scale_calibration_rejects_exact_unit_final_size() -> None:
    with pytest.raises(ValueError, match="exact final size of 1"):
        calibrate_transmission_scale_from_final_size(
            target_weighted_final_size=1.0,
            population_weights=[1.0],
            contacts=[[1.0]],
            effective_infectiousness=1.0,
            initial_infected=0.01,
        )
