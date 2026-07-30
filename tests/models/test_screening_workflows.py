"""Tests for exact external screening prediction and problem construction."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value
from src.models import nm_sir_age_region_screening
from src.optimizers import OptimizationProblem, minimize_problem
from src.screening import build_screening_final_state_problem, build_screening_phase_parameters, predict_screening_final_states, select_screening_final_state_target


def make_workflow_inputs():
    """Return a non-trivial two-age screening model and external inputs."""
    setting_rates = np.array([
        [[1.2, 0.5], [0.3, 0.9]],
        [[0.8, 0.4], [0.2, 0.3]],
        [[0.5, 0.7], [0.4, 0.4]],
        [[0.9, 0.6], [0.5, 0.8]],
    ])
    survival = weibull_survival(2.0, 4.0, n_steps=201, step_size=0.05)
    survival[-1] = 0.0
    time = np.arange(survival.size, dtype=float) * 0.05
    screening_survival_unit = np.exp(-0.25 * time)
    model = nm_sir_age_region_screening(i0=np.array([0.002, 0.003]), contact_rates_by_setting=setting_rates, population_counts=np.array([65.0, 35.0]), age_labels=("young", "old"), region_name="Example", k=0.8, srv_inf=survival, srv_rem=survival, srv_screening_unit=screening_survival_unit, chunk_size=500)
    parameters = final_state_parameters_from_model(model).updated(memory_term=np.array([0.3, 0.2]))
    return model, epidemic_state_from_model(model), parameters


def finite_difference(function, point: np.ndarray, step: float = 1e-6) -> np.ndarray:
    """Return a centered finite-difference gradient."""
    gradient = np.zeros_like(point)
    for index in range(point.size):
        plus = point.copy()
        minus = point.copy()
        plus[index] += step
        minus[index] -= step
        gradient[index] = (function(plus) - function(minus)) / (2.0 * step)
    return gradient


def test_screening_phase_parameters_change_only_effective_infectiousness():
    model, _state, open_parameters = make_workflow_inputs()
    rates = np.array([0.3, 0.7])

    phase = build_screening_phase_parameters(model, open_parameters, (rates,))[0]

    np.testing.assert_array_equal(phase.transmission_matrix, open_parameters.transmission_matrix)
    np.testing.assert_array_equal(phase.memory_term, open_parameters.memory_term)
    np.testing.assert_allclose(phase.effective_infectiousness, model.calc_effective_infectiousness_from_screening(rates))


def test_screening_prediction_uses_zero_memory_and_supports_reopening():
    model, state, open_parameters = make_workflow_inputs()
    controlled = np.array([0.4, 0.6])
    result = predict_screening_final_states(model, state, open_parameters, (controlled, np.zeros(2)), ctol=1e-10, max_iter=50000)
    zero_memory_parameters = open_parameters.updated(memory_term=np.zeros(2))
    expected = predict_screening_final_states(model, state, zero_memory_parameters, (controlled, np.zeros(2)), ctol=1e-10, max_iter=50000)

    assert len(result) == 2
    np.testing.assert_allclose(result.cumulative, expected.cumulative, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(select_screening_final_state_target(result, target_kind="cumulative", target_phase=0), result.cumulative[0])
    np.testing.assert_allclose(select_screening_final_state_target(result, target_kind="incremental", target_phase=1), result.incremental[1])


def test_screening_problem_builds_exact_equality_capacity_and_second_phase_target():
    model, state, open_parameters = make_workflow_inputs()
    populations = model.get_attr("populations")
    capacity = 0.4
    candidate = np.array([0.3, (capacity - populations[0] * 0.3) / populations[1]])
    options = {"ctol": 1e-10, "max_iter": 50000}
    problem = build_screening_final_state_problem(model, state, open_parameters, (None, np.zeros(2)), weights=populations, screening_capacity=capacity, initial=candidate, target_kind="cumulative", target_phase=1, prediction_kwargs=options)

    assert isinstance(problem, OptimizationProblem)
    assert problem.gradient is None
    assert len(problem.constraints) == 1
    assert problem.constraints[0].kind == "eq"
    assert problem.constraints[0].function(candidate) == 0.0
    np.testing.assert_array_equal(problem.constraints[0].gradient(candidate), populations)
    expected = predict_screening_final_states(model, state, open_parameters, (candidate, np.zeros(2)), **options)
    assert np.isclose(problem.objective(candidate), final_state_value(expected.cumulative[1], populations))


def test_screening_problem_exact_gradient_matches_finite_difference_away_from_threshold():
    model, state, open_parameters = make_workflow_inputs()
    populations = model.get_attr("populations")
    candidate = np.array([0.4, 0.4])
    problem = build_screening_final_state_problem(model, state, open_parameters, (None,), weights=populations, screening_capacity=0.4, initial=candidate, target_kind="cumulative", target_phase=0, use_gradient=True, prediction_kwargs={"ctol": 1e-10, "max_iter": 50000})

    analytic = problem.gradient(candidate)
    numerical = finite_difference(problem.objective, candidate)
    np.testing.assert_allclose(analytic, numerical, rtol=2e-4, atol=2e-6)


def test_reopened_second_final_gradient_matches_finite_difference_away_from_threshold():
    model, state, open_parameters = make_workflow_inputs()
    populations = model.get_attr("populations")
    candidate = np.array([0.1, 0.1])
    problem = build_screening_final_state_problem(model, state, open_parameters, (None, np.zeros(2)), weights=populations, screening_capacity=0.1, initial=candidate, target_kind="cumulative", target_phase=1, use_gradient=True, prediction_kwargs={"ctol": 1e-10, "max_iter": 50000})

    analytic = problem.gradient(candidate)
    numerical = finite_difference(problem.objective, candidate)
    np.testing.assert_allclose(analytic, numerical, rtol=2e-4, atol=2e-6)


def test_screening_problem_supports_maximum_capacity_and_explicit_rate_caps():
    model, state, open_parameters = make_workflow_inputs()
    populations = model.get_attr("populations")
    problem = build_screening_final_state_problem(model, state, open_parameters, (None,), weights=populations, screening_capacity=0.5, capacity_kind="ineq", rate_upper_bounds=np.array([0.6, 0.9]))

    np.testing.assert_array_equal(problem.initial, np.zeros(2))
    assert problem.constraints[0].kind == "ineq"
    assert problem.constraints[0].function(np.array([0.2, 0.3])) == 0.5 - populations @ np.array([0.2, 0.3])
    np.testing.assert_array_equal(problem.constraints[0].gradient(problem.initial), -populations)
    assert problem.bounds == [(0.0, 0.6), (0.0, 0.9)]


def test_positive_capacity_rejects_zero_operational_rate_caps_even_when_tiny():
    model, state, open_parameters = make_workflow_inputs()
    with pytest.raises(ValueError, match="exceeds the capacity"):
        build_screening_final_state_problem(model, state, open_parameters, (None,), weights=model.get_attr("populations"), screening_capacity=1e-12, rate_upper_bounds=np.zeros(2))


def test_exact_problem_runs_through_generic_optimizer_and_preserves_capacity():
    model, state, open_parameters = make_workflow_inputs()
    populations = model.get_attr("populations")
    problem = build_screening_final_state_problem(model, state, open_parameters, (None,), weights=populations, screening_capacity=0.4, use_gradient=True, prediction_kwargs={"ctol": 1e-10, "max_iter": 50000})

    result = minimize_problem(problem, method="SLSQP", tol=1e-9, options={"maxiter": 100})

    assert result.success
    assert populations @ result.solution == pytest.approx(0.4, abs=1e-10)
    assert np.all(result.solution >= 0.0)
