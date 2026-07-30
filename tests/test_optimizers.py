"""Tests for optimization backends independent of scientific models."""

from __future__ import annotations

import sys
from types import SimpleNamespace

import numpy as np

from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_multistart, minimize_problem


def test_minimize_problem_solves_generic_bounded_quadratic():
    """The optimizer should solve a problem with no scientific semantics."""
    target = np.array([0.2, 0.8])
    problem = OptimizationProblem(
        initial=np.array([0.5, 0.5]),
        objective=lambda variable: float(np.sum((variable - target) ** 2)),
        gradient=lambda variable: 2.0 * (variable - target),
        bounds=[(0.0, 1.0), (0.0, 1.0)],
    )

    result = minimize_problem(problem, method="SLSQP", tol=1e-12)

    assert result.success
    np.testing.assert_allclose(result.solution, target, atol=1e-8)


def test_minimize_problem_adapts_solver_independent_constraint():
    """Generic constraints should be translated only inside the backend."""
    target = np.array([0.3, 0.7])
    total_constraint = OptimizationConstraint(kind="eq", function=lambda variable: float(variable.sum() - 1.0), gradient=lambda _variable: np.ones(2))
    problem = OptimizationProblem(
        initial=np.array([0.5, 0.5]),
        objective=lambda variable: float(np.sum((variable - target) ** 2)),
        gradient=lambda variable: 2.0 * (variable - target),
        bounds=[(0.0, 1.0), (0.0, 1.0)],
        constraints=(total_constraint,),
    )

    result = minimize_problem(problem, method="SLSQP", tol=1e-12)

    assert result.success
    np.testing.assert_allclose(result.solution, target, atol=1e-8)
    assert abs(total_constraint.function(result.solution)) <= 1e-10


def test_problem_start_can_change_without_changing_objective_definition():
    """Multi-start orchestration can replace only the numerical start."""
    problem = OptimizationProblem(initial=np.zeros(2), objective=lambda variable: float(variable @ variable))
    restarted = problem.with_initial(np.ones(2))

    np.testing.assert_array_equal(problem.initial, np.zeros(2))
    np.testing.assert_array_equal(restarted.initial, np.ones(2))
    assert restarted.objective is problem.objective


def test_minimize_multistart_runs_and_selects_outside_experiment_code():
    """Repeated starts and best-run selection belong to the optimizer layer."""
    target = np.array([0.25, 0.75])
    problem = OptimizationProblem(initial=np.zeros(2), objective=lambda variable: float(np.sum((variable - target) ** 2)), gradient=lambda variable: 2.0 * (variable - target), bounds=[(0.0, 1.0), (0.0, 1.0)])
    starts = [("low", np.array([0.0, 0.0])), ("high", np.array([1.0, 1.0]))]

    multistart = minimize_multistart(problem, starts, optimizer=minimize_problem, method="SLSQP", tol=1e-12)

    assert len(multistart.runs) == 2
    assert all(run.valid for run in multistart.runs)
    np.testing.assert_allclose(multistart.best_result.solution, target, atol=1e-6)


def test_minimize_multistart_accepts_custom_optimizer_without_scipy_result(monkeypatch):
    """A project-specific algorithm needs only solution and success fields."""
    target = np.array([0.2, 0.2])
    problem = OptimizationProblem(initial=np.zeros(2), objective=lambda variable: float(np.sum((variable - target) ** 2)))
    starts = [("low", np.array([0.0, 0.0])), ("high", np.array([1.0, 1.0]))]
    received_initials = []

    def custom_optimizer(candidate_problem, *, shift):
        received_initials.append(candidate_problem.initial.copy())
        return SimpleNamespace(solution=candidate_problem.initial + shift, success=True, message="custom algorithm completed")

    monkeypatch.setitem(sys.modules, "src.optimizers.scipy_backend", None)
    multistart = minimize_multistart(problem, starts, optimizer=custom_optimizer, shift=0.0)

    assert multistart.best_name == "low"
    assert not hasattr(multistart.best_result, "fun")
    np.testing.assert_allclose(received_initials, [starts[0][1], starts[1][1]])
