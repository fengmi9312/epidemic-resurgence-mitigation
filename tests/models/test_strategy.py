"""Tests for age-setting intervention parameter transformations."""

from __future__ import annotations

import numpy as np
import pytest

from src.final_state import FinalStateParameters, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient, predict_final_state, predict_final_state_sequence
from src.models import nm_sir_age_region_closure
from ._survival import make_weibull_survival


SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])


def make_non_extreme_age_region_closure_strategy_model() -> nm_sir_age_region_closure:
    """Return an age-setting closure model whose target is away from 0 and 1."""
    survival = make_weibull_survival()
    return nm_sir_age_region_closure(i0=np.array([0.002, 0.002]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.4, srv_inf=survival, srv_rem=survival, chunk_size=500)


@pytest.fixture
def age_region_closure_model() -> nm_sir_age_region_closure:
    """Provide the retained four-setting closure model for interface checks."""
    return make_non_extreme_age_region_closure_strategy_model()


def finite_difference_gradient(value_fn, baseline: np.ndarray, *, step_size: float = 1e-6) -> np.ndarray:
    """Estimate a strategy gradient with centered finite differences."""
    baseline = np.asarray(baseline, dtype=float)
    gradient = np.zeros_like(baseline)
    for index in np.ndindex(baseline.shape):
        plus = baseline.copy()
        minus = baseline.copy()
        plus[index] += step_size
        minus[index] -= step_size
        gradient[index] = (float(value_fn(plus)) - float(value_fn(minus))) / (2.0 * step_size)
    return gradient


def advance_until_terminal_state(model: nm_sir_age_region_closure, *, ctol: float = 1e-7, itol: float = 1e-7, max_steps: int = 20000) -> int:
    """Advance until new cumulative infections and active infections are negligible."""
    for step in range(1, max_steps + 1):
        previous_c = model.get_dist("c").copy()
        model.step_forward()
        c_delta = np.max(np.abs(model.get_dist("c") - previous_c))
        active_i = np.max(np.abs(model.get_dist("i")))
        if c_delta < ctol and active_i < itol:
            return step
    raise AssertionError("forward simulation did not reach a terminal state")


def age_region_closure_parameters(model: nm_sir_age_region_closure, open_parameters: FinalStateParameters, closure) -> FinalStateParameters:
    """Return one phase's parameters after applying age-setting closure."""
    transmission_matrix = model.calc_param_from_age_region_closure_strategy(closure)["totmat"]
    return open_parameters.updated(transmission_matrix=transmission_matrix)


@pytest.mark.parametrize("method_name", ["prdt_dist", "prdt_val", "prdt_grad", "prdt_second_dist", "prdt_second_val", "prdt_second_grad", "solve_strategy", "solve_prevac_minimize_rt", "solve_prevac_minimize_total", "list_strategies", "calc_param_from_strategy", "set_strategy", "clear_strategy"])
def test_model_does_not_expose_external_workflow_methods(age_region_closure_model, method_name):
    """External workflows and generic strategy dispatch must remain outside models."""
    assert not hasattr(age_region_closure_model, method_name)


def test_first_final_state_prediction_uses_age_region_closure_parameters():
    """External prediction should consume explicit setting-closure parameters."""
    model = make_non_extreme_age_region_closure_strategy_model()
    closure = np.array([0.2, 0.3, 0.2, 0.3])
    weights = model.get_attr("populations")
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)

    direct_params = model.calc_param_from_age_region_closure_strategy(closure)
    parameters_from_strategy = open_parameters.updated(transmission_matrix=direct_params["totmat"])
    pred_from_strategy = predict_final_state(state, parameters_from_strategy, ctol=1e-12, max_iter=100000)
    value_from_strategy = final_state_value(pred_from_strategy, weights)
    open_matrix = model.calc_param_from_age_region_closure_strategy(np.zeros(4))["totmat"]
    open_value = final_state_value(predict_final_state(state, open_parameters.updated(transmission_matrix=open_matrix), ctol=1e-12, max_iter=100000), weights)

    assert np.isclose(value_from_strategy, pred_from_strategy @ weights)
    assert 0.1 < value_from_strategy < 0.8
    assert value_from_strategy < open_value


def test_first_final_state_strategy_gradient_matches_finite_difference():
    """Strategy gradients should match finite differences of strategy prediction values."""
    model = make_non_extreme_age_region_closure_strategy_model()
    closure = np.array([0.2, 0.3, 0.2, 0.3])
    weights = model.get_attr("populations")
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)

    value_function = lambda candidate: final_state_value(predict_final_state(state, age_region_closure_parameters(model, open_parameters, candidate), ctol=1e-12, max_iter=100000), weights)
    analytic_grad, target_value = final_state_value_and_gradient(closure, value_function, return_value=True)
    finite_diff_grad = finite_difference_gradient(value_function, closure)

    assert 0.1 < target_value < 0.8
    np.testing.assert_allclose(analytic_grad, finite_diff_grad, rtol=1e-5, atol=1e-7)


def test_second_final_state_prediction_uses_age_region_closure_parameters():
    """Second-state helpers should match explicit setting-closure parameters."""
    model = make_non_extreme_age_region_closure_strategy_model()
    closure = np.full(4, 0.43)
    weights = model.get_attr("populations")
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)

    direct_matrix = model.calc_param_from_age_region_closure_strategy(closure)["totmat"]
    controlled_parameters = open_parameters.updated(transmission_matrix=direct_matrix)
    reopened_parameters = final_state_parameters_after_terminal(open_parameters)
    sequence = predict_final_state_sequence(state, (controlled_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    first_terminal = sequence[0]
    second_terminal = sequence.final
    second_value = final_state_value(second_terminal, weights)

    assert np.isclose(second_value, second_terminal @ weights)
    assert 0.1 < first_terminal @ weights < 0.8
    assert 0.1 < second_value < 0.9
    assert second_value > first_terminal @ weights + 0.1


def test_second_final_state_strategy_prediction_matches_forward_after_reopening():
    """Second-state prediction should match forward simulation after closure is removed."""
    prediction_model = make_non_extreme_age_region_closure_strategy_model()
    simulation_model = make_non_extreme_age_region_closure_strategy_model()
    closure = np.full(4, 0.43)
    weights = prediction_model.get_attr("populations")
    state = epidemic_state_from_model(prediction_model)
    open_parameters = final_state_parameters_from_model(prediction_model)
    controlled_parameters = age_region_closure_parameters(prediction_model, open_parameters, closure)
    reopened_parameters = final_state_parameters_after_terminal(open_parameters)

    predicted_sequence = predict_final_state_sequence(state, (controlled_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    predicted_first_terminal = predicted_sequence[0]
    predicted_second_terminal = predicted_sequence.final

    simulation_model.set_age_region_closure(closure)
    advance_until_terminal_state(simulation_model)
    actual_first_terminal = simulation_model.get_dist("c").copy()
    simulation_model.clear_age_region_closure()
    advance_until_terminal_state(simulation_model)
    actual_second_terminal = simulation_model.get_dist("c")

    assert actual_second_terminal @ weights > actual_first_terminal @ weights + 0.1
    assert predicted_second_terminal @ weights > predicted_first_terminal @ weights + 0.1
    np.testing.assert_allclose(actual_second_terminal, predicted_second_terminal, rtol=1e-3, atol=1e-3)


def test_two_phase_strategy_torch_gradient_matches_finite_difference():
    """Torch gradients through both terminal phases should match finite differences."""
    model = make_non_extreme_age_region_closure_strategy_model()
    closure = np.full(4, 0.43)
    weights = model.get_attr("populations")
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    reopened_parameters = final_state_parameters_after_terminal(open_parameters)

    value_function = lambda candidate: final_state_value(predict_final_state_sequence(state, (age_region_closure_parameters(model, open_parameters, candidate), reopened_parameters), ctol=1e-12, max_iter=100000).final, weights)
    analytic_grad, target_value = final_state_value_and_gradient(closure, value_function, return_value=True)
    finite_diff_grad = finite_difference_gradient(value_function, closure)

    assert 0.1 < target_value < 0.9
    np.testing.assert_allclose(analytic_grad, finite_diff_grad, rtol=1e-5, atol=1e-7)
