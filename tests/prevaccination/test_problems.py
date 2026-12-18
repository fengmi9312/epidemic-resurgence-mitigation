"""Tests for pre-vaccination problem construction on the shared optimizer."""

from __future__ import annotations

import numpy as np
import pytest

from src.optimizers import OptimizationProblem, minimize_slsqp_multistart
import src.prevaccination as prevaccination
from src.prevaccination import build_fixed_supply_prevaccination_problem, build_rt_target_prevaccination_problem, reproduction_number_after_prevaccination, total_prevaccination


def _inputs():
    return {
        "efficacy": np.array([0.8, 0.9]),
        "susceptible": np.array([0.7, 0.5]),
        "transmission_matrix": np.array([[1.6, 0.4], [0.3, 1.2]]),
        "effective_infectiousness": np.array([0.8, 1.0]),
        "populations": np.array([0.6, 0.4]),
    }


def test_public_api_contains_only_the_six_prevaccination_operations():
    assert prevaccination.__all__ == [
        "build_fixed_supply_prevaccination_problem",
        "build_rt_target_prevaccination_problem",
        "prevaccination_coverage_upper_bounds",
        "reproduction_number_after_prevaccination",
        "susceptible_after_prevaccination",
        "total_prevaccination",
    ]


def test_fixed_supply_problem_has_a_feasible_default_and_exact_rt_objective():
    inputs = _inputs()
    problem = build_fixed_supply_prevaccination_problem(0.2, **inputs)

    assert isinstance(problem, OptimizationProblem)
    assert abs(problem.constraints[0].function(problem.initial)) <= 1e-12
    assert np.isclose(problem.objective(problem.initial), reproduction_number_after_prevaccination(problem.initial, inputs["efficacy"], susceptible=inputs["susceptible"], transmission_matrix=inputs["transmission_matrix"], effective_infectiousness=inputs["effective_infectiousness"]))
    np.testing.assert_allclose(problem.constraints[0].gradient(problem.initial), inputs["populations"])

    result = minimize_slsqp_multistart(problem, [problem.initial, np.array([1.0 / 3.0, 0.0]), np.array([0.0, 0.5])], local_options={"maxiter": 300, "ftol": 1e-11, "eps": 1e-7})

    assert abs(problem.constraints[0].function(result.solution)) <= 1e-8
    assert np.isfinite(result.fun)
    assert result.fun <= min(problem.objective(np.array([1.0 / 3.0, 0.0])), problem.objective(np.array([0.0, 0.5]))) + 1e-8


def test_fixed_supply_problem_rejects_an_unavailable_supply():
    with pytest.raises(ValueError, match="exceeds feasible"):
        build_fixed_supply_prevaccination_problem(2.0, **_inputs())


def test_problem_builders_require_population_weights_and_reachable_target():
    with pytest.raises(ValueError, match="sum to one"):
        build_fixed_supply_prevaccination_problem(20.0, **{**_inputs(), "populations": np.array([60.0, 40.0])})
    with pytest.raises(ValueError, match="cannot be reached"):
        build_rt_target_prevaccination_problem(0.0, susceptible=np.array([0.8]), transmission_matrix=np.array([[2.0]]), effective_infectiousness=np.array([1.0]), populations=np.array([1.0]), rt_target=1.0)


def test_rt_target_problem_solves_with_finite_difference_constraint():
    inputs = _inputs()
    target = 0.8
    problem = build_rt_target_prevaccination_problem(**inputs, rt_target=target)
    upper = np.array([bound[1] for bound in problem.bounds])
    result = minimize_slsqp_multistart(problem, [problem.initial, 0.8 * upper, 0.5 * upper], local_options={"maxiter": 300, "ftol": 1e-11, "eps": 1e-7})

    assert problem.constraints[0].gradient is None
    assert problem.constraints[0].function(result.solution) >= -1e-7
    assert np.isclose(result.fun, total_prevaccination(result.solution, inputs["populations"]), rtol=0.0, atol=1e-12)
    assert reproduction_number_after_prevaccination(result.solution, inputs["efficacy"], susceptible=inputs["susceptible"], transmission_matrix=inputs["transmission_matrix"], effective_infectiousness=inputs["effective_infectiousness"]) <= target + 1e-7
