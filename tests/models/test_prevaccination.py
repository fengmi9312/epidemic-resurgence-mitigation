"""Tests for pre-vaccination composed with the age-region closure model."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import effective_reproduction_number
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, predict_final_state
from src.models import AgeRegionClosureModel
from src.optimizers import minimize_slsqp_multistart
from src.prevaccination import build_rt_target_prevaccination_problem, reproduction_number_after_prevaccination
from ._survival import make_weibull_survival


def _prediction_model() -> AgeRegionClosureModel:
    survival = make_weibull_survival()
    population_counts = np.array([55.0, 45.0])
    population_weights = population_counts / population_counts.sum()
    setting_rates = np.zeros((4, 2, 2), dtype=float)
    setting_rates[0] = np.eye(2) * population_weights[None, :]
    return AgeRegionClosureModel(i0=np.array([0.002, 0.002]), contact_rates_by_setting=setting_rates, population_counts=population_counts, age_labels=("younger", "older"), region_name="Synthetic", k=3.0, srv_inf=survival, srv_rem=survival, chunk_size=500)


def _advance_to_terminal(model: AgeRegionClosureModel, *, max_steps: int = 10000) -> None:
    for _ in range(max_steps):
        previous = model.cumulative_infections
        model.step_forward()
        if np.max(np.abs(model.cumulative_infections - previous)) < 1e-7 and np.max(model.infectious) < 1e-7:
            return
    raise AssertionError("model did not reach its terminal state")


def test_preview_prevaccination_does_not_change_model_state(age_closure_model):
    susceptible = age_closure_model.susceptible

    preview = age_closure_model.preview_prevaccination(np.array([0.1, 0.2]), np.array([0.5, 0.25]))

    np.testing.assert_allclose(preview, susceptible - np.array([0.05, 0.05]))
    np.testing.assert_allclose(age_closure_model.susceptible, susceptible)
    np.testing.assert_allclose(age_closure_model.effective_immunization, np.zeros(2))


def test_set_prevaccination_changes_only_susceptible_and_tracks_protected_mass(age_closure_model):
    closure = np.array([0.0, 0.2, 0.3, 0.4])
    age_closure_model.set_closure(closure)
    susceptible = age_closure_model.susceptible
    infectious = age_closure_model.infectious
    removed = age_closure_model.removed
    cumulative = age_closure_model.cumulative_infections
    transmission = age_closure_model.transmission_matrix
    probability = age_closure_model.infection_probability
    coverage = np.array([0.1, 0.2])
    efficacy = np.array([0.5, 0.25])
    protected = coverage * efficacy

    age_closure_model.set_prevaccination(coverage, efficacy)

    np.testing.assert_allclose(age_closure_model.susceptible, susceptible - protected)
    np.testing.assert_allclose(age_closure_model.infectious, infectious)
    np.testing.assert_allclose(age_closure_model.removed, removed)
    np.testing.assert_allclose(age_closure_model.cumulative_infections, cumulative)
    np.testing.assert_allclose(age_closure_model.infection_probability, probability)
    np.testing.assert_allclose(age_closure_model.transmission_matrix, transmission)
    np.testing.assert_allclose(age_closure_model.closure, closure)
    np.testing.assert_allclose(age_closure_model.prevaccination_coverage, coverage)
    np.testing.assert_allclose(age_closure_model.vaccine_efficacy, efficacy)
    np.testing.assert_allclose(age_closure_model.effective_immunization, protected)
    np.testing.assert_allclose(age_closure_model.susceptible + age_closure_model.infectious + age_closure_model.removed + age_closure_model.effective_immunization, np.ones(2))


def test_prevaccination_adjusts_final_state_total_and_remains_conserved(age_closure_model):
    age_closure_model.set_prevaccination(0.2, 0.5)
    snapshot = epidemic_state_from_model(age_closure_model)

    np.testing.assert_allclose(snapshot.total, np.full(2, 0.9))
    np.testing.assert_allclose(np.asarray(snapshot.total) - np.asarray(snapshot.susceptible), age_closure_model.cumulative_infections)

    age_closure_model.step_forward()

    np.testing.assert_allclose(age_closure_model.susceptible + age_closure_model.infectious + age_closure_model.removed, age_closure_model.epidemic_total)


def test_prevaccination_final_state_prediction_matches_live_dynamics():
    model = _prediction_model()
    model.set_prevaccination(0.1, 0.7)
    snapshot = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model)
    predicted = predict_final_state(snapshot, parameters, ctol=1e-12, max_iter=100000)

    _advance_to_terminal(model)

    assert np.all(predicted >= np.asarray(snapshot.total) - np.asarray(snapshot.susceptible) - 1e-12)
    assert np.all(predicted <= np.asarray(snapshot.total) + 1e-12)
    # The closed-form final-size equation is the continuous-hazard counterpart
    # of this small-step discrete simulation, so agreement is approximate.
    np.testing.assert_allclose(predicted, model.cumulative_infections, rtol=2e-2, atol=1e-3)


def test_closure_terminal_then_minimum_prevaccination_controls_reopened_rt():
    model = _prediction_model()
    model.set_closure(np.array([0.8, 0.0, 0.0, 0.0]))
    _advance_to_terminal(model)
    first_terminal = model.cumulative_infections
    model.clear_closure()
    rt_before = effective_reproduction_number(model.susceptible, model.transmission_matrix, model.effective_infectiousness)
    problem = build_rt_target_prevaccination_problem(0.9, susceptible=model.susceptible, transmission_matrix=model.transmission_matrix, effective_infectiousness=model.effective_infectiousness, populations=model.population_weights, rt_target=1.0)
    upper = np.array([bound[1] for bound in problem.bounds])
    result = minimize_slsqp_multistart(problem, [problem.initial, 0.8 * upper, 0.5 * upper], local_options={"maxiter": 300, "ftol": 1e-11, "eps": 1e-7})
    rt_after = reproduction_number_after_prevaccination(result.solution, 0.9, susceptible=model.susceptible, transmission_matrix=model.transmission_matrix, effective_infectiousness=model.effective_infectiousness)

    assert rt_before > 1.0
    assert rt_after <= 1.0 + 1e-7
    assert np.all(result.solution <= upper + 1e-12)

    model.set_prevaccination(result.solution, 0.9)

    np.testing.assert_allclose(model.cumulative_infections, first_terminal)
    assert effective_reproduction_number(model.susceptible, model.transmission_matrix, model.effective_infectiousness) <= 1.0 + 1e-7


def test_prevaccination_properties_are_defensive_and_invalid_coverage_is_rejected(age_closure_model):
    age_closure_model.set_prevaccination(np.array([0.1, 0.2]), 0.5)
    expected = age_closure_model.effective_immunization
    age_closure_model.prevaccination_coverage.fill(-1.0)
    age_closure_model.vaccine_efficacy.fill(-1.0)
    age_closure_model.effective_immunization.fill(-1.0)

    np.testing.assert_allclose(age_closure_model.effective_immunization, expected)
    with pytest.raises(RuntimeError, match="only once"):
        age_closure_model.set_prevaccination(np.zeros(2), 0.5)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        age_closure_model.preview_prevaccination(np.array([1.5, 0.0]), 0.5)
    with pytest.raises(ValueError, match="length 2"):
        age_closure_model.preview_prevaccination(0.1, 0.5, susceptible=np.array([0.8]))
