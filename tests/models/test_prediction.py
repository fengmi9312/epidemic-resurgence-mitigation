"""Tests for final-state prediction helpers."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import solve_multigroup_final_size
from src.final_state import epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient, predict_final_state, predict_final_state_sequence, predict_zero_memory_final_state, predict_zero_memory_final_state_sequence
from src.models import nm_sir
from ._survival import make_weibull_survival


def make_non_extreme_prediction_model() -> nm_sir:
    """Return a two-group model whose terminal state is neither extinct nor saturated."""
    survival = make_weibull_survival()
    return nm_sir(i0=np.array([0.002, 0.002]), populations=np.array([0.55, 0.45]), contacts=np.eye(2), k=3.0, srv_inf=survival, srv_rem=survival, chunk_size=500)


def advance_until_first_final_state(model: nm_sir, *, ctol: float = 1e-7, itol: float = 1e-7, max_steps: int = 10000) -> int:
    """Advance until new cumulative infections and active infections are both negligible."""
    for step in range(1, max_steps + 1):
        previous_c = model.get_dist("c").copy()
        model.step_forward()
        c_delta = np.max(np.abs(model.get_dist("c") - previous_c))
        active_i = np.max(np.abs(model.get_dist("i")))
        if c_delta < ctol and active_i < itol:
            return step
    raise AssertionError("forward simulation did not reach the first final state")


def finite_difference_gradient(value_fn, baseline: np.ndarray, *, step_size: float = 1e-6) -> np.ndarray:
    """Estimate a gradient with centered finite differences."""
    baseline = np.asarray(baseline, dtype=float)
    gradient = np.zeros_like(baseline)
    for index in np.ndindex(baseline.shape):
        plus = baseline.copy()
        minus = baseline.copy()
        plus[index] += step_size
        minus[index] -= step_size
        gradient[index] = (float(value_fn(plus)) - float(value_fn(minus))) / (2.0 * step_size)
    return gradient


def test_prediction_accepts_custom_total_below_one(sir_model) -> None:
    """Largest-branch initialization follows a custom total, not a vector of ones."""
    total = np.array([0.8, 0.75])
    susceptible = np.array([0.7, 0.62])
    removed = np.array([0.05, 0.08])
    effective = sir_model.get_attr("lambda_eff")
    totmat = sir_model.get_attr("totmat")
    state = epidemic_state_from_model(sir_model, total=total, susceptible=susceptible, removed=removed)
    parameters = final_state_parameters_from_model(sir_model, transmission_matrix=totmat, effective_infectiousness=effective, memory_term=np.zeros(2))
    predicted = predict_final_state(state, parameters, ctol=1e-12)
    expected = solve_multigroup_final_size(
        total=total,
        susceptible=susceptible,
        removed=removed,
        next_generation_matrix=totmat * effective[None, :],
        atol=0.0,
        rtol=1e-12,
    )
    np.testing.assert_allclose(predicted, expected)


def test_torch_prediction_infers_dtype_from_total(sir_model) -> None:
    torch = pytest.importorskip("torch")
    total = torch.ones(2, dtype=torch.float32)
    state = epidemic_state_from_model(sir_model).updated(total=total)
    parameters = final_state_parameters_from_model(sir_model)
    predicted = predict_final_state(state, parameters, ctol=1e-6)
    assert torch.is_tensor(predicted)
    assert predicted.dtype == torch.float32
    assert predicted.device == total.device


def test_predict_final_state_returns_bounded_group_distribution(sir_model):
    """The first final-state prediction should be finite, bounded, and group-shaped."""
    state = epidemic_state_from_model(sir_model)
    parameters = final_state_parameters_from_model(sir_model)
    pred = predict_final_state(state, parameters, ctol=1e-8)

    assert pred.shape == (2,)
    assert np.all(np.isfinite(pred))
    assert np.all(pred >= sir_model.get_dist("c") - 1e-8)
    assert np.all(pred <= 1.0 + 1e-8)


def test_final_state_value_matches_weighted_distribution(sir_model):
    """The scalar prediction helper should match an explicit weighted dot product."""
    weights = np.array([2.0, 3.0])
    state = epidemic_state_from_model(sir_model)
    parameters = final_state_parameters_from_model(sir_model)
    pred = predict_final_state(state, parameters, ctol=1e-8)

    assert np.isclose(final_state_value(pred, weights), pred @ weights)


def test_first_final_state_rt_gradient_matches_finite_difference():
    """The first final-state gradient with respect to rt should match finite differences."""
    model = make_non_extreme_prediction_model()
    weights = model.get_attr("populations")
    rt = np.array([0.05, 0.04])
    st = np.array([0.90, 0.91])
    state = epidemic_state_from_model(model, susceptible=st, removed=rt)
    parameters = final_state_parameters_from_model(model)

    value_function = lambda candidate_rt: final_state_value(predict_final_state(state.updated(removed=candidate_rt), parameters, ctol=1e-12, max_iter=100000), weights)
    analytic_grad, target_value = final_state_value_and_gradient(rt, value_function, return_value=True)
    finite_diff_grad = finite_difference_gradient(value_function, rt)

    assert 0.1 < target_value < 0.8
    np.testing.assert_allclose(analytic_grad, finite_diff_grad, rtol=1e-5, atol=1e-7)


def test_final_state_gradient_can_flow_through_effective_infectiousness():
    """A strategy may differentiate through phase parameters other than the matrix."""
    model = make_non_extreme_prediction_model()
    state = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model)
    weights = model.get_attr("populations")
    baseline_effective = np.asarray(parameters.effective_infectiousness, dtype=float)

    value_function = lambda candidate: final_state_value(predict_final_state(state, parameters.updated(effective_infectiousness=candidate), ctol=1e-12, max_iter=100000), weights)
    analytic_gradient = final_state_value_and_gradient(baseline_effective, value_function)
    finite_difference = finite_difference_gradient(value_function, baseline_effective)

    np.testing.assert_allclose(analytic_gradient, finite_difference, rtol=1e-5, atol=1e-7)


def test_final_state_gradient_can_flow_through_memory_term():
    """An NPI may differentiate through its phase-specific infection-history term."""
    model = make_non_extreme_prediction_model()
    state = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model)
    weights = model.get_attr("populations")
    baseline_memory = np.array([0.003, 0.002], dtype=float)

    value_function = lambda candidate: final_state_value(predict_final_state(state, parameters.updated(memory_term=candidate), ctol=1e-12, max_iter=100000), weights)
    analytic_gradient = final_state_value_and_gradient(baseline_memory, value_function)
    finite_difference = finite_difference_gradient(value_function, baseline_memory)

    np.testing.assert_allclose(analytic_gradient, finite_difference, rtol=1e-5, atol=1e-7)


def test_first_final_state_prediction_matches_forward_terminal_state():
    """The first final-state solver should agree with explicit forward simulation."""
    model = make_non_extreme_prediction_model()
    state = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model)
    predicted_terminal_c = predict_final_state(state, parameters, ctol=1e-12, max_iter=100000)

    advance_until_first_final_state(model)
    forward_terminal_c = model.get_dist("c")
    assert np.all(forward_terminal_c > 0.1)
    assert np.all(forward_terminal_c < 0.8)
    np.testing.assert_allclose(forward_terminal_c, predicted_terminal_c, rtol=1e-2, atol=1e-3)


def test_three_phase_sequence_matches_explicit_state_transitions(sir_model) -> None:
    """A three-phase sequence should equal three explicit terminal transitions."""
    initial_state = epidemic_state_from_model(sir_model)
    open_parameters = final_state_parameters_from_model(sir_model)
    transmission = np.asarray(open_parameters.transmission_matrix, dtype=float)
    zero_memory_parameters = final_state_parameters_after_terminal(open_parameters)
    phase_parameters = (
        open_parameters.updated(transmission_matrix=0.65 * transmission),
        zero_memory_parameters.updated(transmission_matrix=0.82 * transmission),
        zero_memory_parameters,
    )

    sequence = predict_final_state_sequence(initial_state, phase_parameters, ctol=1e-12, max_iter=100000)
    first = predict_final_state(initial_state, phase_parameters[0], ctol=1e-12, max_iter=100000)
    second_state = epidemic_state_after_terminal(initial_state, first)
    second = predict_final_state(second_state, phase_parameters[1], ctol=1e-12, max_iter=100000)
    third_state = epidemic_state_after_terminal(second_state, second)
    third = predict_final_state(third_state, phase_parameters[2], ctol=1e-12, max_iter=100000)

    assert len(sequence) == 3
    np.testing.assert_allclose(sequence.cumulative, (first, second, third), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(sequence.incremental[0], first - (np.asarray(initial_state.total) - np.asarray(initial_state.susceptible)), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(sequence.incremental[1], second - first, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(sequence.incremental[2], third - second, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(sequence.final, third, rtol=1e-12, atol=1e-12)


def test_sequence_uses_explicit_zero_memory_after_first_terminal_phase():
    """A later phase must use its own zero memory instead of reusing phase-one memory."""
    model = make_non_extreme_prediction_model()
    initial_state = epidemic_state_from_model(model)
    base_parameters = final_state_parameters_from_model(model)
    transmission = np.asarray(base_parameters.transmission_matrix, dtype=float)
    first_parameters = base_parameters.updated(transmission_matrix=0.35 * transmission, memory_term=np.array([0.02, 0.01]))
    reopened_parameters = base_parameters.updated(transmission_matrix=0.45 * transmission, memory_term=np.zeros(2))

    sequence = predict_final_state_sequence(initial_state, (first_parameters, reopened_parameters), ctol=1e-12, max_iter=100000)
    first = predict_final_state(initial_state, first_parameters, ctol=1e-12, max_iter=100000)
    reopened_state = epidemic_state_after_terminal(initial_state, first)
    expected_second = predict_final_state(reopened_state, reopened_parameters, ctol=1e-12, max_iter=100000)
    reused_memory_second = predict_final_state(reopened_state, reopened_parameters.updated(memory_term=first_parameters.memory_term), ctol=1e-12, max_iter=100000)

    np.testing.assert_allclose(sequence.final, expected_second, rtol=1e-12, atol=1e-12)
    assert not np.allclose(sequence.final, reused_memory_second, rtol=1e-6, atol=1e-8)


def test_zero_memory_prediction_ignores_supplied_memory_term():
    """The dedicated wrapper should zero even a deliberately non-zero input."""
    model = make_non_extreme_prediction_model()
    state = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model).updated(memory_term=np.array([0.04, 0.02]))

    predicted = predict_zero_memory_final_state(state, parameters, ctol=1e-12, max_iter=100000)
    expected = predict_final_state(state, parameters.updated(memory_term=np.zeros(2)), ctol=1e-12, max_iter=100000)
    with_memory = predict_final_state(state, parameters, ctol=1e-12, max_iter=100000)

    np.testing.assert_allclose(predicted, expected, rtol=1e-12, atol=1e-12)
    assert not np.allclose(predicted, with_memory, rtol=1e-6, atol=1e-8)


def test_zero_memory_sequence_zeros_every_phase_including_first():
    """The screening-oriented sequence convention should apply to all phases."""
    model = make_non_extreme_prediction_model()
    state = epidemic_state_from_model(model)
    parameters = final_state_parameters_from_model(model)
    transmission = np.asarray(parameters.transmission_matrix, dtype=float)
    phases = (
        parameters.updated(transmission_matrix=0.7 * transmission, memory_term=np.array([0.03, 0.01])),
        parameters.updated(transmission_matrix=0.9 * transmission, memory_term=np.array([0.02, 0.04])),
    )

    predicted = predict_zero_memory_final_state_sequence(state, phases, ctol=1e-12, max_iter=100000)
    explicit = predict_final_state_sequence(state, tuple(phase.updated(memory_term=np.zeros(2)) for phase in phases), ctol=1e-12, max_iter=100000)

    np.testing.assert_allclose(predicted.cumulative, explicit.cumulative, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(predicted.incremental, explicit.incremental, rtol=1e-12, atol=1e-12)
