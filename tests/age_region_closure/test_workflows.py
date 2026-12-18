"""Tests for the public age-region closure calculation surface."""

from __future__ import annotations

import numpy as np

from src.age_region_closure import expand_nonhome_closure, nonhome_closure_resource_weights, predict_age_region_closure_final_states
from src.epidemiology import weibull_survival
from src.final_state import FinalStateParameters, FinalStateSequenceResult, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, predict_final_state_sequence
from src.models import AgeRegionClosureModel


SETTING_RATES = np.array([
    [[1.2, 0.5], [0.3, 0.9]],
    [[0.8, 0.4], [0.2, 0.3]],
    [[0.5, 0.7], [0.4, 0.4]],
    [[0.9, 0.6], [0.5, 0.8]],
])


def make_workflow_inputs():
    """Return a non-trivial two-age model and its public prediction inputs."""
    survival = weibull_survival(2.0, 4.0, n_steps=201, step_size=0.05)
    survival[-1] = 0.0
    model = AgeRegionClosureModel(i0=np.array([0.002, 0.003]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([65.0, 35.0]), age_labels=("young", "old"), region_name="Example", k=0.8, srv_inf=survival, srv_rem=survival, chunk_size=500)
    return model, epidemic_state_from_model(model), final_state_parameters_from_model(model)


def _parameters_for(model: AgeRegionClosureModel, open_parameters: FinalStateParameters, closure, *, after_terminal: bool) -> FinalStateParameters:
    parameters = FinalStateParameters(model.transmission_matrix_for(closure), open_parameters.effective_infectiousness, open_parameters.memory_term)
    return final_state_parameters_after_terminal(parameters) if after_terminal else parameters


def test_nonhome_closure_expansion_and_resource_weights_are_explicit_numpy_values() -> None:
    model, _, _ = make_workflow_inputs()
    reduced = np.array([0.2, 0.4, 0.6])
    expanded = expand_nonhome_closure(reduced)
    manual_volumes = np.einsum("i,sij->s", model.population_weights, model.contact_rates_by_setting)[1:]

    np.testing.assert_array_equal(expanded, np.array([0.0, 0.2, 0.4, 0.6]))
    assert not np.shares_memory(expanded, reduced)
    resource_weights = nonhome_closure_resource_weights(model)
    np.testing.assert_allclose(resource_weights, manual_volumes / manual_volumes.sum())
    assert np.all(resource_weights > 0.0)
    assert resource_weights.sum() == 1.0


def test_arbitrary_closure_sequence_matches_explicit_phase_parameters() -> None:
    model, state, open_parameters = make_workflow_inputs()
    closures = (np.array([0.2, 0.3, 0.4, 0.1]), np.array([0.1, 0.2, 0.2, 0.1]), np.zeros(4))
    wrapped = predict_age_region_closure_final_states(model, state, open_parameters, closures, ctol=1e-10, max_iter=50000)
    explicit_parameters = tuple(_parameters_for(model, open_parameters, closure, after_terminal=index > 0) for index, closure in enumerate(closures))
    explicit = predict_final_state_sequence(state, explicit_parameters, ctol=1e-10, max_iter=50000)

    assert isinstance(wrapped, FinalStateSequenceResult)
    assert len(wrapped) == 3
    np.testing.assert_allclose(wrapped.cumulative, explicit.cumulative, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(wrapped.incremental, explicit.incremental, rtol=1e-12, atol=1e-12)
    assert np.all(wrapped.cumulative[1] >= wrapped.cumulative[0] - 1e-12)
    assert np.all(wrapped.final >= wrapped.cumulative[1] - 1e-12)


def test_candidate_phase_and_conditional_reintroduction_are_explicit() -> None:
    model, state, open_parameters = make_workflow_inputs()
    candidate = np.full(4, 0.8)
    reopened = np.zeros(4)

    filled = predict_age_region_closure_final_states(model, state, open_parameters, (None, reopened), candidate_closure=candidate, ctol=1e-10, max_iter=50000)
    explicit = predict_age_region_closure_final_states(model, state, open_parameters, (candidate, reopened), ctol=1e-10, max_iter=50000)

    np.testing.assert_allclose(filled.cumulative, explicit.cumulative, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(filled.incremental, explicit.incremental, rtol=1e-12, atol=1e-12)
    assert np.all(filled.final >= filled.cumulative[0] - 1e-12)
    assert np.any(filled.incremental[1] > 1e-4)


def test_fresh_first_phase_uses_conditional_reintroduction_branch() -> None:
    model, state, open_parameters = make_workflow_inputs()
    result = predict_age_region_closure_final_states(model, state, open_parameters, (np.zeros(4),), initial_memory="zero", ctol=1e-10, max_iter=50000)
    initial_cumulative = np.asarray(state.total) - np.asarray(state.susceptible)

    assert np.all(result.final >= initial_cumulative - 1e-12)
    assert np.any(result.final > initial_cumulative + 0.1)
