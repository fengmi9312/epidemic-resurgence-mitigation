"""Explicit state and phase parameters for epidemic final-state calculations."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from ..support.tensors import is_torch_tensor, require_torch, to_torch_tensor


@dataclass(frozen=True)
class EpidemicState:
    """Epidemic state carried into and between terminal-outbreak phases."""

    total: Any
    susceptible: Any
    removed: Any


@dataclass(frozen=True)
class FinalStateParameters:
    """Phase-specific final-state inputs that an intervention may replace."""

    transmission_matrix: Any
    effective_infectiousness: Any
    memory_term: Any

    def updated(self, **changes) -> "FinalStateParameters":
        """Return a copy with explicitly replaced phase parameters."""
        return replace(self, **changes)


def epidemic_state_from_model(model, *, total=None, susceptible=None, removed=None) -> EpidemicState:
    """Create an immutable epidemic-state snapshot from a stateful model."""

    current_susceptible = np.asarray(model.susceptible, dtype=float).copy()
    current_removed = np.asarray(model.removed, dtype=float).copy()
    current_total = np.asarray(getattr(model, "epidemic_total", np.ones_like(current_susceptible)), dtype=float).copy()
    return EpidemicState(
        total=current_total if total is None else np.asarray(total, dtype=float).copy(),
        susceptible=current_susceptible if susceptible is None else np.asarray(susceptible, dtype=float).copy(),
        removed=current_removed if removed is None else np.asarray(removed, dtype=float).copy(),
    )


def final_state_parameters_from_model(model, *, transmission_matrix=None, effective_infectiousness=None, memory_term=None) -> FinalStateParameters:
    """Create immutable baseline phase parameters from a model."""

    matrix = model.transmission_matrix if transmission_matrix is None else transmission_matrix
    effective = model.effective_infectiousness if effective_infectiousness is None else effective_infectiousness
    memory = model.final_state_memory() if memory_term is None else memory_term
    return FinalStateParameters(
        transmission_matrix=matrix.copy() if hasattr(matrix, "copy") else matrix,
        effective_infectiousness=np.asarray(effective, dtype=float).copy(),
        memory_term=np.asarray(memory, dtype=float).copy(),
    )


def final_state_parameters_after_terminal(parameters: FinalStateParameters) -> FinalStateParameters:
    """Reuse a transmission environment after a terminal state with no residual infection memory."""
    if is_torch_tensor(parameters.memory_term):
        memory_term = require_torch().zeros_like(parameters.memory_term)
    else:
        memory_term = np.zeros_like(np.asarray(parameters.memory_term, dtype=float))
    return parameters.updated(memory_term=memory_term)


def susceptible_after_terminal(state: EpidemicState, terminal_cumulative):
    """Validate an absolute terminal state and return the remaining susceptible mass."""
    if not isinstance(state, EpidemicState):
        raise TypeError("state must be an EpidemicState instance")
    if is_torch_tensor(terminal_cumulative):
        torch = require_torch()
        terminal = terminal_cumulative.reshape(-1)
        if not terminal.is_floating_point():
            terminal = terminal.to(dtype=torch.float64)
        total = to_torch_tensor(state.total, device=terminal.device, dtype=terminal.dtype).reshape(-1)
        susceptible = to_torch_tensor(state.susceptible, device=terminal.device, dtype=terminal.dtype).reshape(-1)
        if susceptible.shape != total.shape or terminal.shape != total.shape:
            raise ValueError("state and terminal_cumulative must have the same group shape")
        if not bool(torch.isfinite(total).all()) or bool(torch.any(total < 0.0)):
            raise ValueError("state.total must contain finite non-negative values")
        if not bool(torch.isfinite(susceptible).all()) or bool(torch.any((susceptible < 0.0) | (susceptible > total))):
            raise ValueError("state.susceptible must lie between zero and state.total")
        if not bool(torch.isfinite(terminal).all()):
            raise ValueError("terminal_cumulative must contain finite values")
        tolerance = 64.0 * torch.finfo(terminal.dtype).eps * torch.maximum(torch.ones_like(total), torch.abs(total))
        if bool(torch.any(terminal < total - susceptible - tolerance)) or bool(torch.any(terminal > total + tolerance)):
            raise ValueError("terminal_cumulative must lie between the initial cumulative state and state.total")
        return torch.minimum(torch.maximum(total - terminal, torch.zeros_like(total)), total)
    total = np.asarray(state.total, dtype=float).reshape(-1)
    susceptible = np.asarray(state.susceptible, dtype=float).reshape(-1)
    terminal = np.asarray(terminal_cumulative, dtype=float).reshape(-1)
    if susceptible.shape != total.shape or terminal.shape != total.shape:
        raise ValueError("state and terminal_cumulative must have the same group shape")
    if np.any(~np.isfinite(total)) or np.any(total < 0.0):
        raise ValueError("state.total must contain finite non-negative values")
    if np.any(~np.isfinite(susceptible)) or np.any(susceptible < 0.0) or np.any(susceptible > total):
        raise ValueError("state.susceptible must lie between zero and state.total")
    if np.any(~np.isfinite(terminal)):
        raise ValueError("terminal_cumulative must contain finite values")
    tolerance = 64.0 * np.finfo(float).eps * np.maximum(1.0, np.abs(total))
    if np.any(terminal < total - susceptible - tolerance) or np.any(terminal > total + tolerance):
        raise ValueError("terminal_cumulative must lie between the initial cumulative state and state.total")
    return np.clip(total - terminal, 0.0, total)


def epidemic_state_after_terminal(state: EpidemicState, terminal_cumulative) -> EpidemicState:
    """Carry one terminal cumulative state into the next outbreak phase."""
    susceptible = susceptible_after_terminal(state, terminal_cumulative)
    if is_torch_tensor(susceptible):
        total = to_torch_tensor(state.total, device=susceptible.device, dtype=susceptible.dtype).reshape(-1)
    else:
        total = np.asarray(state.total, dtype=float).reshape(-1)
    return EpidemicState(total=total, susceptible=susceptible, removed=total - susceptible)


__all__ = [
    "EpidemicState",
    "FinalStateParameters",
    "epidemic_state_after_terminal",
    "epidemic_state_from_model",
    "final_state_parameters_after_terminal",
    "final_state_parameters_from_model",
    "susceptible_after_terminal",
]
