"""Tests for the box-aware iRprop+ numerical backend."""

from __future__ import annotations

import numpy as np
import pytest

from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_irprop_plus


def test_irprop_plus_solves_bounded_quadratic_from_corner():
    """Independent sign steps should converge from a box corner."""
    target = np.array([0.23, 0.77])
    problem = OptimizationProblem(
        initial=np.zeros(2),
        objective=lambda variable: float(np.sum((variable - target) ** 2)),
        gradient=lambda variable: 2.0 * (variable - target),
        bounds=[(0.0, 1.0), (0.0, 1.0)],
    )

    result = minimize_irprop_plus(problem, initial_step=0.05, min_step=1e-8, max_step=0.2, max_iterations=1000)

    assert result.success
    np.testing.assert_allclose(result.solution, target, atol=2e-7)
    assert result.fun <= 1e-12


def test_irprop_plus_finds_nonsmooth_cusp():
    """Sign reversals should reduce the coordinate step around a kink."""
    target = 0.37
    problem = OptimizationProblem(
        initial=np.array([0.0]),
        objective=lambda variable: float(abs(variable[0] - target)),
        gradient=lambda variable: np.array([-1.0 if variable[0] < target else 1.0 if variable[0] > target else 0.0]),
        bounds=[(0.0, 1.0)],
    )

    result = minimize_irprop_plus(problem, initial_step=0.1, min_step=1e-8, max_step=0.2, max_iterations=1000)

    assert result.success
    np.testing.assert_allclose(result.solution, [target], atol=2e-7)


def test_irprop_plus_increases_step_when_sign_is_consistent():
    """The second same-direction update should use the increased step."""
    problem = OptimizationProblem(initial=np.array([0.1]), objective=lambda variable: float(-variable[0]), gradient=lambda _variable: np.array([-1.0]), bounds=[(0.0, 1.0)])

    result = minimize_irprop_plus(problem, initial_step=0.1, min_step=1e-6, max_step=0.5, max_iterations=2)

    assert not result.success
    np.testing.assert_allclose(result.current_solution, [0.32])
    np.testing.assert_allclose(result.step_sizes, [0.12])


def test_irprop_plus_keeps_improving_sign_reversal():
    """A sign reversal should not be undone when the objective improved."""
    evaluated = []

    def objective(variable):
        evaluated.append(variable.copy())
        return float((variable[0] - 0.96) ** 2)

    problem = OptimizationProblem(initial=np.array([0.9]), objective=objective, gradient=lambda variable: 2.0 * (variable - 0.96), bounds=[(0.0, 1.0)])
    result = minimize_irprop_plus(problem, initial_step=0.2, min_step=1e-6, max_step=0.5, max_iterations=2)

    np.testing.assert_allclose(evaluated, [[0.9], [1.0]])
    np.testing.assert_allclose(result.current_solution, [1.0])
    np.testing.assert_allclose(result.step_sizes, [0.1])


def test_irprop_plus_rolls_back_actual_clipped_update_when_objective_worsens():
    """Backtracking must undo the actual boundary-clipped move, not its proposal."""
    evaluated = []

    def objective(variable):
        evaluated.append(variable.copy())
        return float((variable[0] - 0.92) ** 2)

    problem = OptimizationProblem(initial=np.array([0.9]), objective=objective, gradient=lambda variable: 2.0 * (variable - 0.92), bounds=[(0.0, 1.0)])
    result = minimize_irprop_plus(problem, initial_step=0.2, min_step=1e-6, max_step=0.5, max_iterations=2)

    np.testing.assert_allclose(evaluated, [[0.9], [1.0], [0.9]])
    np.testing.assert_allclose(result.current_solution, [0.9])
    np.testing.assert_allclose(result.step_sizes, [0.1])


def test_irprop_plus_treats_outward_bound_gradient_as_projected_zero():
    """A lower-bound solution should terminate without proposing an invalid step."""
    problem = OptimizationProblem(initial=np.array([0.0]), objective=lambda variable: float((variable[0] + 1.0) ** 2), gradient=lambda variable: 2.0 * (variable + 1.0), bounds=[(0.0, 1.0)])

    result = minimize_irprop_plus(problem)

    assert result.success
    assert result.nit == 0
    np.testing.assert_array_equal(result.solution, [0.0])


def test_irprop_plus_requires_gradient_and_rejects_general_constraints():
    """The backend should advertise its intentionally narrow problem contract."""
    no_gradient = OptimizationProblem(initial=np.zeros(1), objective=lambda variable: float(variable @ variable))
    constrained = OptimizationProblem(
        initial=np.zeros(1),
        objective=lambda variable: float(variable @ variable),
        gradient=lambda variable: 2.0 * variable,
        constraints=(OptimizationConstraint(kind="eq", function=lambda variable: float(variable[0])),),
    )

    with pytest.raises(ValueError, match="requires problem.gradient"):
        minimize_irprop_plus(no_gradient)
    with pytest.raises(ValueError, match="not general constraints"):
        minimize_irprop_plus(constrained)


def test_irprop_plus_rejects_wrong_gradient_shape():
    """A malformed derivative should fail before any numerical update."""
    problem = OptimizationProblem(initial=np.zeros(2), objective=lambda variable: float(variable @ variable), gradient=lambda _variable: np.zeros(1))

    with pytest.raises(ValueError, match="problem.gradient must return shape"):
        minimize_irprop_plus(problem)
