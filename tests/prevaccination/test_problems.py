"""Tests for scientific problem construction without embedded solvers."""

from __future__ import annotations

import numpy as np

from src.prevaccination import build_fixed_supply_prevaccination_problem, build_rt_target_prevaccination_problem
from src.optimizers import OptimizationProblem, minimize_problem


def prevaccination_inputs():
    return {
        "efficacy": np.array([0.8, 0.9]),
        "susceptible": np.array([0.7, 0.5]),
        "transmission_matrix": np.array([[1.6, 0.4], [0.3, 1.2]]),
        "effective_infectiousness": np.array([0.8, 1.0]),
        "populations": np.array([0.6, 0.4]),
    }


def test_fixed_supply_builder_returns_problem_and_analytic_gradient():
    problem = build_fixed_supply_prevaccination_problem(0.2, **prevaccination_inputs())
    finite_difference = np.zeros(2)
    step = 1e-6
    for index in range(2):
        plus = problem.initial.copy()
        minus = problem.initial.copy()
        plus[index] += step
        minus[index] -= step
        finite_difference[index] = (problem.objective(plus) - problem.objective(minus)) / (2.0 * step)

    assert isinstance(problem, OptimizationProblem)
    assert abs(problem.constraints[0].function(problem.initial)) <= 1e-12
    np.testing.assert_allclose(problem.gradient(problem.initial), finite_difference, rtol=1e-5, atol=1e-7)


def test_rt_target_problem_uses_feasible_susceptible_bounds_before_solving():
    inputs = prevaccination_inputs()
    problem = build_rt_target_prevaccination_problem(**inputs)
    upper_bounds = np.array([bound[1] for bound in problem.bounds])

    np.testing.assert_allclose(upper_bounds, inputs["susceptible"] / inputs["efficacy"])
    assert np.all(upper_bounds * inputs["efficacy"] <= inputs["susceptible"] + 1e-12)

    result = minimize_problem(problem, method="SLSQP", tol=1e-10, options={"maxiter": 300, "ftol": 1e-10})

    assert result.success
    assert problem.constraints[0].function(result.solution) >= -1e-7


def test_rt_target_problem_without_gradient_does_not_evaluate_eigenvalue_sensitivity(monkeypatch):
    import src.prevaccination.problems as prevaccination_module

    def reject_gradient_path(*_args, **_kwargs):
        raise AssertionError("analytic gradient path should not run")

    monkeypatch.setattr(prevaccination_module, "effective_reproduction_number_and_susceptible_gradient", reject_gradient_path)
    problem = build_rt_target_prevaccination_problem(**prevaccination_inputs(), use_gradient=False)

    assert problem.constraints[0].gradient is None
    assert np.isfinite(problem.constraints[0].function(problem.initial))


def test_fixed_supply_problem_can_disable_eigenvalue_gradient(monkeypatch):
    import src.prevaccination.problems as prevaccination_module

    def reject_gradient_path(*_args, **_kwargs):
        raise AssertionError("analytic gradient path should not run")

    monkeypatch.setattr(prevaccination_module, "effective_reproduction_number_and_susceptible_gradient", reject_gradient_path)
    problem = build_fixed_supply_prevaccination_problem(0.2, **prevaccination_inputs(), use_gradient=False)

    assert problem.gradient is None
    assert np.isfinite(problem.objective(problem.initial))
