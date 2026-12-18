"""Diagnostics derived from absolute epidemic terminal states."""

from __future__ import annotations

from ..epidemiology.transmission import effective_reproduction_number
from .inputs import EpidemicState, FinalStateParameters, susceptible_after_terminal


def reproduction_number_after_terminal(initial_state: EpidemicState, terminal_cumulative, reopened_parameters: FinalStateParameters) -> float:
    """Return the effective reproduction number after removing an intervention.

    ``terminal_cumulative`` is the absolute cumulative terminal state after the
    controlled phase. ``reopened_parameters`` describes the transmission
    matrix and effective infectiousness after the intervention is removed.
    Its memory term is irrelevant because a reproduction number is a local
    next-generation diagnostic, not another final-state prediction.
    """
    if not isinstance(reopened_parameters, FinalStateParameters):
        raise TypeError("reopened_parameters must be a FinalStateParameters instance")
    susceptible = susceptible_after_terminal(initial_state, terminal_cumulative)
    return effective_reproduction_number(susceptible, reopened_parameters.transmission_matrix, reopened_parameters.effective_infectiousness)


__all__ = ["reproduction_number_after_terminal", "susceptible_after_terminal"]
