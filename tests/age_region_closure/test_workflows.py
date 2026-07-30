"""Tests for external multi-phase prediction and problem construction."""

from __future__ import annotations

import numpy as np

from src.age_region_closure import build_age_region_closure_final_state_problem, build_age_region_closure_phase_parameters, predict_age_region_closure_final_states, select_final_state_target
from src.epidemiology import weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value
from src.models import nm_sir_age_region_closure
from src.optimizers import OptimizationProblem


def make_workflow_inputs():
    """Return a non-trivial two-age model and its external prediction inputs."""
    setting_rates = np.array([
        [[1.2, 0.5], [0.3, 0.9]],
        [[0.8, 0.4], [0.2, 0.3]],
        [[0.5, 0.7], [0.4, 0.4]],
        [[0.9, 0.6], [0.5, 0.8]],
    ])
    survival = weibull_survival(2.0, 4.0, n_steps=201, step_size=0.05)
    survival[-1] = 0.0
    model = nm_sir_age_region_closure(i0=np.array([0.002, 0.003]), contact_rates_by_setting=setting_rates, population_counts=np.array([65.0, 35.0]), age_labels=("young", "old"), region_name="Example", k=0.8, srv_inf=survival, srv_rem=survival, chunk_size=500)
    return model, epidemic_state_from_model(model), final_state_parameters_from_model(model)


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


def test_arbitrary_phase_sequence_zeros_memory_after_first_terminal():
    model, state, open_parameters = make_workflow_inputs()
    closures = (np.array([0.2, 0.3, 0.4, 0.1]), np.array([0.1, 0.2, 0.2, 0.1]), np.zeros(4))
    parameters = build_age_region_closure_phase_parameters(model, open_parameters, closures)
    assert len(parameters) == 3
    np.testing.assert_allclose(parameters[0].memory_term, open_parameters.memory_term)
    np.testing.assert_allclose(parameters[1].memory_term, np.zeros(2))
    np.testing.assert_allclose(parameters[2].memory_term, np.zeros(2))
    result = predict_age_region_closure_final_states(model, state, open_parameters, closures, ctol=1e-10, max_iter=50000)
    assert len(result) == 3
    np.testing.assert_allclose(select_final_state_target(result, target_kind="cumulative", target_phase=-1), result.final)
    np.testing.assert_allclose(select_final_state_target(result, target_kind="incremental", target_phase=1), result.incremental[1])


def test_problem_fills_candidate_phase_and_builds_optional_cost_constraint():
    model, state, open_parameters = make_workflow_inputs()
    candidate = np.array([0.2, 0.3, 0.4, 0.1])
    weights = model.get_attr("populations")
    problem = build_age_region_closure_final_state_problem(model, state, open_parameters, (None, np.zeros(4)), weights=weights, initial=candidate, target_kind="cumulative", target_phase=1, closure_costs=np.array([0.2, 1.0, 0.8, 0.5]), closure_budget=0.8, prediction_kwargs={"ctol": 1e-10, "max_iter": 50000})
    assert isinstance(problem, OptimizationProblem)
    assert len(problem.constraints) == 1
    expected = predict_age_region_closure_final_states(model, state, open_parameters, (candidate, np.zeros(4)), ctol=1e-10, max_iter=50000)
    assert np.isclose(problem.objective(candidate), final_state_value(expected.cumulative[1], weights))
    assert problem.constraints[0].function(candidate) == 0.8 - np.array([0.2, 1.0, 0.8, 0.5]) @ candidate


def test_problem_torch_gradient_matches_finite_difference_for_second_increment():
    model, state, open_parameters = make_workflow_inputs()
    candidate = np.array([0.15, 0.25, 0.35, 0.2])
    problem = build_age_region_closure_final_state_problem(model, state, open_parameters, (None, np.zeros(4)), weights=model.get_attr("populations"), initial=candidate, target_kind="incremental", target_phase=1, use_gradient=True, prediction_kwargs={"ctol": 1e-10, "max_iter": 50000})
    analytic = problem.gradient(candidate)
    numerical = finite_difference(problem.objective, candidate)
    np.testing.assert_allclose(analytic, numerical, rtol=2e-4, atol=2e-6)


def test_second_wave_problem_does_not_enable_threshold_gradient_by_default():
    model, state, open_parameters = make_workflow_inputs()
    problem = build_age_region_closure_final_state_problem(model, state, open_parameters, (None, np.zeros(4)), weights=model.get_attr("populations"), target_phase=1)
    assert problem.gradient is None
