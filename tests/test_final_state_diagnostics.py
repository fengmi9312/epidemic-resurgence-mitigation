"""Tests for diagnostics and transitions derived from absolute final states."""

from __future__ import annotations

import numpy as np
import pytest

from src.final_state import EpidemicState, FinalStateParameters, epidemic_state_after_terminal, final_state_parameters_after_terminal, reproduction_number_after_terminal, susceptible_after_terminal


def _state() -> EpidemicState:
    return EpidemicState(total=np.ones(2), susceptible=np.array([0.9, 0.8]), removed=np.array([0.1, 0.2]))


def test_susceptible_after_terminal_uses_absolute_cumulative_state() -> None:
    terminal = np.array([0.4, 0.2])

    result = susceptible_after_terminal(_state(), terminal)

    np.testing.assert_allclose(result, np.array([0.6, 0.8]))


def test_reproduction_number_after_terminal_uses_reopened_parameters() -> None:
    parameters = FinalStateParameters(
        transmission_matrix=np.diag([2.0, 3.0]),
        effective_infectiousness=np.array([0.5, 0.25]),
        memory_term=np.array([99.0, 99.0]),
    )

    result = reproduction_number_after_terminal(_state(), np.array([0.4, 0.2]), parameters)

    assert result == pytest.approx(0.6)


@pytest.mark.parametrize("terminal", [np.array([0.1]), np.array([-0.1, 0.2]), np.array([0.05, 0.2]), np.array([0.1, 1.1])])
def test_susceptible_after_terminal_rejects_invalid_absolute_state(terminal) -> None:
    with pytest.raises(ValueError):
        susceptible_after_terminal(_state(), terminal)


def test_terminal_transition_carries_absolute_state_and_zeros_memory() -> None:
    initial = _state()
    terminal = np.array([0.4, 0.5])
    live_parameters = FinalStateParameters(np.eye(2), np.array([0.8, 0.7]), np.array([0.3, 0.2]))

    next_state = epidemic_state_after_terminal(initial, terminal)
    next_parameters = final_state_parameters_after_terminal(live_parameters)

    np.testing.assert_array_equal(next_state.total, initial.total)
    np.testing.assert_allclose(next_state.susceptible, np.array([0.6, 0.5]))
    np.testing.assert_array_equal(next_state.removed, terminal)
    np.testing.assert_array_equal(next_parameters.transmission_matrix, live_parameters.transmission_matrix)
    np.testing.assert_array_equal(next_parameters.effective_infectiousness, live_parameters.effective_infectiousness)
    np.testing.assert_array_equal(next_parameters.memory_term, np.zeros(2))
