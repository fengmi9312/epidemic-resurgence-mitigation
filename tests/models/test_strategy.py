"""Numerical tests for closure transmission and terminal-state workflows."""

from __future__ import annotations

import numpy as np

from src.final_state import FinalStateParameters, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, predict_final_state, predict_final_state_sequence
from src.models import AgeRegionClosureModel
from ._survival import make_weibull_survival


SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])


def make_non_extreme_age_region_closure_model() -> AgeRegionClosureModel:
    """Return an age-setting closure model whose targets are away from 0 and 1."""
    survival = make_weibull_survival()
    return AgeRegionClosureModel(i0=np.array([0.002, 0.002]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.4, srv_inf=survival, srv_rem=survival, chunk_size=500)


def advance_until_terminal_state(model: AgeRegionClosureModel, *, ctol: float = 1e-7, itol: float = 1e-7, max_steps: int = 20000) -> int:
    """Advance until cumulative growth and active infections are negligible."""
    for step in range(1, max_steps + 1):
        previous = model.cumulative_infections
        model.step_forward()
        if np.max(np.abs(model.cumulative_infections - previous)) < ctol and np.max(np.abs(model.infectious)) < itol:
            return step
    raise AssertionError("forward simulation did not reach a terminal state")


def closure_parameters(model: AgeRegionClosureModel, open_parameters: FinalStateParameters, closure) -> FinalStateParameters:
    """Return one live phase with the closure-transformed transmission matrix."""
    return FinalStateParameters(model.transmission_matrix_for(closure), open_parameters.effective_infectiousness, open_parameters.memory_term)


def test_closure_transmission_transform_drives_first_final_state() -> None:
    model = make_non_extreme_age_region_closure_model()
    closure = np.array([0.2, 0.3, 0.2, 0.3])
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    controlled_parameters = closure_parameters(model, open_parameters, closure)

    np.testing.assert_allclose(controlled_parameters.transmission_matrix, model.transmission_matrix_for(closure))
    np.testing.assert_allclose(model.transmission_matrix_for(closure), model.transmission_scale * model.contact_rates_for(closure))
    controlled = predict_final_state(state, controlled_parameters, ctol=1e-12, max_iter=100000)
    opened = predict_final_state(state, open_parameters, ctol=1e-12, max_iter=100000)
    controlled_value = float(controlled @ model.population_weights)

    assert 0.1 < controlled_value < 0.8
    assert controlled_value < float(opened @ model.population_weights)


def test_two_phase_closure_result_uses_absolute_cumulative_states() -> None:
    model = make_non_extreme_age_region_closure_model()
    closure = np.full(4, 0.43)
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    controlled_parameters = closure_parameters(model, open_parameters, closure)
    reopened_parameters = final_state_parameters_after_terminal(open_parameters)

    sequence = predict_final_state_sequence(state, (controlled_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    first_terminal, second_terminal = sequence.cumulative
    initial_cumulative = np.asarray(state.total) - np.asarray(state.susceptible)

    assert np.all(second_terminal >= first_terminal - 1e-12)
    np.testing.assert_allclose(sequence.incremental[0], first_terminal - initial_cumulative)
    np.testing.assert_allclose(sequence.incremental[1], second_terminal - first_terminal)
    assert float(second_terminal @ model.population_weights) > float(first_terminal @ model.population_weights) + 0.1


def test_two_phase_prediction_matches_stepwise_closure_then_reopening() -> None:
    """Conditional reopening agrees with a tiny live tail in forward simulation."""
    prediction_model = make_non_extreme_age_region_closure_model()
    simulation_model = make_non_extreme_age_region_closure_model()
    closure = np.full(4, 0.43)
    state = epidemic_state_from_model(prediction_model)
    open_parameters = final_state_parameters_from_model(prediction_model)
    controlled_parameters = closure_parameters(prediction_model, open_parameters, closure)
    reopened_parameters = final_state_parameters_after_terminal(open_parameters)

    predicted = predict_final_state_sequence(state, (controlled_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    simulation_model.set_closure(closure)
    advance_until_terminal_state(simulation_model)
    actual_first = simulation_model.cumulative_infections
    simulation_model.clear_closure()
    advance_until_terminal_state(simulation_model)
    actual_second = simulation_model.cumulative_infections

    assert float(actual_second @ simulation_model.population_weights) > float(actual_first @ simulation_model.population_weights) + 0.1
    assert float(predicted.final @ prediction_model.population_weights) > float(predicted.cumulative[0] @ prediction_model.population_weights) + 0.1
    np.testing.assert_allclose(actual_first, predicted.cumulative[0], rtol=5e-2, atol=1e-3)
    np.testing.assert_allclose(actual_second, predicted.final, rtol=1e-3, atol=1e-3)
