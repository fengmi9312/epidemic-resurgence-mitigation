"""Explicit state and phase parameters for epidemic final-state calculations."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from ..support.tensors import is_torch_tensor, require_torch, to_torch_tensor
from ..support.utilities import available_history_length, reverse_history_stop


@dataclass(frozen=True)
class EpidemicState:
    """Epidemic state carried into and between terminal-outbreak phases."""

    total: Any
    susceptible: Any
    removed: Any

    def updated(self, **changes) -> "EpidemicState":
        """Return a copy with explicitly replaced state fields."""
        return replace(self, **changes)


@dataclass(frozen=True)
class FinalStateParameters:
    """Phase-specific final-state inputs that an intervention may replace."""

    transmission_matrix: Any
    effective_infectiousness: Any
    memory_term: Any

    def updated(self, **changes) -> "FinalStateParameters":
        """Return a copy with explicitly replaced phase parameters."""
        return replace(self, **changes)


def memory_term_from_model(model) -> np.ndarray:
    """Extract the model's baseline residual infection-age contribution.

    This adapter reads model state but performs no prediction and does not
    mutate the model. An intervention may transform the returned value when it
    constructs the ``FinalStateParameters`` for a particular phase.
    """

    current_step = int(model.get_attr("current_step"))
    cumulative_length = int(model.get_attr("cum_len"))
    head = reverse_history_stop(current_step, cumulative_length)
    tail = available_history_length(current_step, cumulative_length)
    incoming_infections = np.asarray(model.get_attr("i_in"), dtype=float)
    infectiousness_kernel = np.asarray(model.get_attr("lambda_arr"), dtype=float)
    removal_survival = np.asarray(model.get_attr("srv_rem"), dtype=float)
    active_infections = np.asarray(model.get_attr("i"), dtype=float)
    effective_infectiousness = np.asarray(model.get_attr("lambda_eff"), dtype=float).copy()
    recent_incoming = incoming_infections[current_step:head:-1]
    memory_term = (infectiousness_kernel[:tail] * recent_incoming * removal_survival[:tail]).sum(axis=0)
    memory_term = memory_term - effective_infectiousness * active_infections[current_step]
    return np.asarray(memory_term, dtype=float)


def epidemic_state_from_model(model, *, total=None, susceptible=None, removed=None) -> EpidemicState:
    """Create an immutable epidemic-state snapshot from a stateful model."""

    current_susceptible = np.asarray(model.get_dist("s"), dtype=float).copy()
    current_removed = np.asarray(model.get_dist("r"), dtype=float).copy()
    return EpidemicState(
        total=np.ones_like(current_susceptible) if total is None else np.asarray(total, dtype=float).copy(),
        susceptible=current_susceptible if susceptible is None else np.asarray(susceptible, dtype=float).copy(),
        removed=current_removed if removed is None else np.asarray(removed, dtype=float).copy(),
    )


def final_state_parameters_from_model(model, *, transmission_matrix=None, effective_infectiousness=None, memory_term=None) -> FinalStateParameters:
    """Create immutable baseline phase parameters from a model."""

    matrix = model.get_attr("totmat") if transmission_matrix is None else transmission_matrix
    effective = model.get_attr("lambda_eff") if effective_infectiousness is None else effective_infectiousness
    memory = memory_term_from_model(model) if memory_term is None else memory_term
    return FinalStateParameters(
        transmission_matrix=matrix.copy() if hasattr(matrix, "copy") else matrix,
        effective_infectiousness=np.asarray(effective, dtype=float).copy(),
        memory_term=np.asarray(memory, dtype=float).copy(),
    )


def final_state_parameters_after_terminal(parameters: FinalStateParameters) -> FinalStateParameters:
    """Reuse a transmission environment after a terminal state with no residual infection memory."""

    if is_torch_tensor(parameters.memory_term):
        torch = require_torch()
        memory_term = torch.zeros_like(parameters.memory_term)
    else:
        memory_term = np.zeros_like(np.asarray(parameters.memory_term, dtype=float))
    return parameters.updated(memory_term=memory_term)


def epidemic_state_after_terminal(state: EpidemicState, terminal_cumulative) -> EpidemicState:
    """Carry one terminal cumulative state into the next outbreak phase."""

    if is_torch_tensor(terminal_cumulative):
        terminal = terminal_cumulative.reshape(-1)
        total = to_torch_tensor(state.total, device=terminal.device, dtype=terminal.dtype).reshape(-1)
    else:
        terminal = np.asarray(terminal_cumulative, dtype=float).reshape(-1)
        total = np.asarray(state.total, dtype=float).reshape(-1)
    if total.shape != terminal.shape:
        raise ValueError("terminal_cumulative must match the epidemic-state group shape")
    return EpidemicState(total=total, susceptible=total - terminal, removed=terminal)


__all__ = [
    "EpidemicState",
    "FinalStateParameters",
    "epidemic_state_after_terminal",
    "epidemic_state_from_model",
    "final_state_parameters_after_terminal",
    "final_state_parameters_from_model",
    "memory_term_from_model",
]
