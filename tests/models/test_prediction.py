"""NumPy tests for the public final-state prediction contract."""

from __future__ import annotations

import numpy as np

from src.epidemiology import solve_multigroup_final_size
from src.final_state import EpidemicState, FinalStateParameters, FinalStateSequenceResult, epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, predict_final_state, predict_final_state_sequence
from src.models import AgeRegionClosureModel
from ._survival import make_weibull_survival


def make_non_extreme_prediction_model() -> AgeRegionClosureModel:
    """Return a two-group model whose terminal state is neither extinct nor saturated."""
    survival = make_weibull_survival()
    population_counts = np.array([55.0, 45.0])
    population_weights = population_counts / population_counts.sum()
    setting_rates = np.zeros((4, 2, 2), dtype=float)
    setting_rates[0] = np.eye(2) * population_weights[None, :]
    return AgeRegionClosureModel(i0=np.array([0.002, 0.002]), contact_rates_by_setting=setting_rates, population_counts=population_counts, age_labels=("younger", "older"), region_name="Synthetic", k=3.0, srv_inf=survival, srv_rem=survival, chunk_size=500)


def advance_until_first_final_state(model: AgeRegionClosureModel, *, ctol: float = 1e-7, itol: float = 1e-7, max_steps: int = 10000) -> int:
    """Advance until new cumulative infections and active infections are negligible."""
    for step in range(1, max_steps + 1):
        previous = model.cumulative_infections
        model.step_forward()
        cumulative_delta = np.max(np.abs(model.cumulative_infections - previous))
        active_infections = np.max(np.abs(model.infectious))
        if cumulative_delta < ctol and active_infections < itol:
            return step
    raise AssertionError("forward simulation did not reach the first final state")


def _phase_parameters(base: FinalStateParameters, transmission_matrix, *, after_terminal: bool = False) -> FinalStateParameters:
    parameters = FinalStateParameters(
        transmission_matrix=np.asarray(transmission_matrix, dtype=float),
        effective_infectiousness=np.asarray(base.effective_infectiousness, dtype=float),
        memory_term=np.asarray(base.memory_term, dtype=float),
    )
    return final_state_parameters_after_terminal(parameters) if after_terminal else parameters


def test_prediction_accepts_custom_total_below_one(age_closure_model) -> None:
    """Largest-branch initialization follows a custom total, not a vector of ones."""
    total = np.array([0.8, 0.75])
    susceptible = np.array([0.7, 0.62])
    removed = np.array([0.05, 0.08])
    effective = age_closure_model.effective_infectiousness
    transmission = age_closure_model.transmission_matrix
    state = epidemic_state_from_model(age_closure_model, total=total, susceptible=susceptible, removed=removed)
    parameters = final_state_parameters_from_model(age_closure_model, transmission_matrix=transmission, effective_infectiousness=effective, memory_term=np.zeros(2))

    assert isinstance(state, EpidemicState)
    assert isinstance(parameters, FinalStateParameters)
    predicted = predict_final_state(state, parameters, ctol=1e-12)
    expected = solve_multigroup_final_size(
        total=total,
        susceptible=susceptible,
        removed=removed,
        next_generation_matrix=transmission * effective[None, :],
        atol=0.0,
        rtol=1e-12,
    )
    np.testing.assert_allclose(predicted, expected)


def test_predict_final_state_returns_bounded_group_distribution(age_closure_model) -> None:
    """A terminal prediction is finite, cumulative, bounded, and group-shaped."""
    state = epidemic_state_from_model(age_closure_model)
    parameters = final_state_parameters_from_model(age_closure_model)
    predicted = predict_final_state(state, parameters, ctol=1e-8)

    assert predicted.shape == (2,)
    assert np.all(np.isfinite(predicted))
    assert np.all(predicted >= age_closure_model.cumulative_infections - 1e-8)
    assert np.all(predicted <= np.asarray(state.total) + 1e-8)


def test_live_memory_prediction_matches_forward_terminal_state() -> None:
    """The model snapshot retains infection-age memory needed to match forward simulation."""
    model = make_non_extreme_prediction_model()
    for _ in range(60):
        model.step_forward()
    state = epidemic_state_from_model(model)
    live_parameters = final_state_parameters_from_model(model)
    fresh_parameters = final_state_parameters_after_terminal(live_parameters)

    assert np.any(np.abs(live_parameters.memory_term) > 0.0)
    predicted_live = predict_final_state(state, live_parameters, ctol=1e-12, max_iter=100000)
    predicted_fresh = predict_final_state(state, fresh_parameters, ctol=1e-12, max_iter=100000)
    assert not np.allclose(predicted_live, predicted_fresh, rtol=0.0, atol=1e-7)

    advance_until_first_final_state(model)
    forward_terminal = model.cumulative_infections
    assert np.all((forward_terminal > 0.1) & (forward_terminal < 0.8))
    np.testing.assert_allclose(forward_terminal, predicted_live, rtol=1e-2, atol=1e-3)


def test_three_phase_sequence_matches_explicit_absolute_state_transitions(age_closure_model) -> None:
    """Cumulative and incremental results agree with explicit terminal transitions."""
    initial_state = epidemic_state_from_model(age_closure_model)
    open_parameters = final_state_parameters_from_model(age_closure_model)
    transmission = np.asarray(open_parameters.transmission_matrix, dtype=float)
    phase_parameters = (
        _phase_parameters(open_parameters, 0.65 * transmission),
        _phase_parameters(open_parameters, 0.82 * transmission, after_terminal=True),
        _phase_parameters(open_parameters, transmission, after_terminal=True),
    )

    sequence = predict_final_state_sequence(initial_state, phase_parameters, ctol=1e-12, max_iter=100000)
    first = predict_final_state(initial_state, phase_parameters[0], ctol=1e-12, max_iter=100000)
    second_state = epidemic_state_after_terminal(initial_state, first)
    second = predict_final_state(second_state, phase_parameters[1], ctol=1e-12, max_iter=100000)
    third_state = epidemic_state_after_terminal(second_state, second)
    third = predict_final_state(third_state, phase_parameters[2], ctol=1e-12, max_iter=100000)

    assert isinstance(sequence, FinalStateSequenceResult)
    assert len(sequence) == 3
    np.testing.assert_allclose(sequence.cumulative, (first, second, third), rtol=1e-12, atol=1e-12)
    initial_cumulative = np.asarray(initial_state.total) - np.asarray(initial_state.susceptible)
    np.testing.assert_allclose(sequence.incremental, (first - initial_cumulative, second - first, third - second), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(sequence.final, third, rtol=1e-12, atol=1e-12)


def test_sequence_uses_phase_specific_zero_memory_after_terminal() -> None:
    """A reopened phase uses zero terminal memory rather than first-phase live memory."""
    model = make_non_extreme_prediction_model()
    initial_state = epidemic_state_from_model(model)
    base = final_state_parameters_from_model(model)
    transmission = np.asarray(base.transmission_matrix, dtype=float)
    first_parameters = FinalStateParameters(0.35 * transmission, base.effective_infectiousness, np.array([0.02, 0.01]))
    reopened_parameters = final_state_parameters_after_terminal(_phase_parameters(base, 0.45 * transmission))
    reused_memory_parameters = FinalStateParameters(reopened_parameters.transmission_matrix, reopened_parameters.effective_infectiousness, first_parameters.memory_term)

    sequence = predict_final_state_sequence(initial_state, (first_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    first = predict_final_state(initial_state, first_parameters, ctol=1e-12, max_iter=100000)
    reopened_state = epidemic_state_after_terminal(initial_state, first)
    expected_second = predict_final_state(reopened_state, reopened_parameters, ctol=1e-12, max_iter=100000)
    reused_memory_second = predict_final_state(reopened_state, reused_memory_parameters, ctol=1e-12, max_iter=100000)

    np.testing.assert_allclose(sequence.final, expected_second, rtol=1e-12, atol=1e-12)
    assert not np.allclose(sequence.final, reused_memory_second, rtol=1e-6, atol=1e-8)
