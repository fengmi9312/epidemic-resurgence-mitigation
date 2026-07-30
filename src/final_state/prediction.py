"""Model-independent single- and multi-phase final-state predictions."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import sparse

from ..epidemiology.final_size import solve_multigroup_final_size
from ..support.tensors import is_torch_tensor, require_torch, resolve_torch_device_dtype, to_torch_tensor
from .inputs import EpidemicState, FinalStateParameters, epidemic_state_after_terminal


_IMPLICIT_FINAL_STATE_FUNCTION = None


@dataclass(frozen=True)
class FinalStateSequenceResult:
    """Cumulative and phase-increment terminal states in phase order."""

    cumulative: tuple[Any, ...]
    incremental: tuple[Any, ...]

    @property
    def final(self):
        """Return the cumulative terminal state after the last phase."""
        if not self.cumulative:
            raise ValueError("the final-state sequence contains no phases")
        return self.cumulative[-1]

    def __len__(self) -> int:
        return len(self.cumulative)

    def __getitem__(self, index):
        return self.cumulative[index]


def _contains_torch(*values: Any) -> bool:
    """Return whether any nested input is a Torch tensor."""
    pending = list(values)
    while pending:
        value = pending.pop()
        if is_torch_tensor(value):
            return True
        if isinstance(value, dict):
            pending.extend(value.values())
        elif isinstance(value, (list, tuple)):
            pending.extend(value)
    return False


def _get_implicit_final_state_function():
    """Return a lazily defined, memory-efficient Torch fixed-point operator."""
    global _IMPLICIT_FINAL_STATE_FUNCTION
    if _IMPLICIT_FINAL_STATE_FUNCTION is not None:
        return _IMPLICIT_FINAL_STATE_FUNCTION

    torch = require_torch()

    class ImplicitFinalState(torch.autograd.Function):
        @staticmethod
        def forward(ctx, total, susceptible, removed, effective, memory, transmission, initial_guess, ctol, max_iter):
            with torch.no_grad():
                current = total.clone() if initial_guess is None else initial_guess.clone()
                for _ in range(max_iter):
                    force = transmission @ (effective * (current - removed) + memory)
                    updated = total - susceptible * torch.exp(-force)
                    if torch.all(torch.abs(updated - current) <= torch.abs(current) * ctol):
                        ctx.save_for_backward(total, susceptible, removed, effective, memory, transmission, updated)
                        return updated
                    current = updated
            raise RuntimeError("predict_final_state did not converge within max_iter")

        @staticmethod
        def backward(ctx, gradient_output):
            total, susceptible, removed, effective, memory, transmission, solution = ctx.saved_tensors
            force = transmission @ (effective * (solution - removed) + memory)
            survival = torch.exp(-force)
            remaining = susceptible * survival
            fixed_point_jacobian = torch.eye(solution.numel(), device=solution.device, dtype=solution.dtype) - remaining[:, None] * transmission * effective[None, :]
            adjoint = torch.linalg.solve(fixed_point_jacobian.transpose(0, 1), gradient_output)
            weighted_adjoint = remaining * adjoint
            transmitted_adjoint = transmission.transpose(0, 1) @ weighted_adjoint
            infection_source = effective * (solution - removed) + memory

            grad_total = adjoint if ctx.needs_input_grad[0] else None
            grad_susceptible = -survival * adjoint if ctx.needs_input_grad[1] else None
            grad_removed = -effective * transmitted_adjoint if ctx.needs_input_grad[2] else None
            grad_effective = (solution - removed) * transmitted_adjoint if ctx.needs_input_grad[3] else None
            grad_memory = transmitted_adjoint if ctx.needs_input_grad[4] else None
            grad_transmission = weighted_adjoint[:, None] * infection_source[None, :] if ctx.needs_input_grad[5] else None
            return grad_total, grad_susceptible, grad_removed, grad_effective, grad_memory, grad_transmission, None, None, None

    _IMPLICIT_FINAL_STATE_FUNCTION = ImplicitFinalState
    return _IMPLICIT_FINAL_STATE_FUNCTION


def predict_final_state(state: EpidemicState, parameters: FinalStateParameters, *, initial_guess=None, ctol: float = 1e-6, max_iter: int = 10000):
    """Solve one multigroup terminal cumulative-infection equation.

    The returned vector is terminal cumulative infected/removed mass by group,
    not an explicit ``(S, I, R)`` tuple. At a terminal state, ``I=0`` and
    ``S=total-cumulative``.
    """

    values = (state.total, state.susceptible, state.removed, parameters.memory_term, parameters.transmission_matrix, parameters.effective_infectiousness, initial_guess)
    if _contains_torch(*values):
        device, dtype = resolve_torch_device_dtype(*values)
        total_t = to_torch_tensor(state.total, device=device, dtype=dtype).reshape(-1)
        susceptible_t = to_torch_tensor(state.susceptible, device=device, dtype=dtype).reshape(-1)
        removed_t = to_torch_tensor(state.removed, device=device, dtype=dtype).reshape(-1)
        memory_t = to_torch_tensor(parameters.memory_term, device=device, dtype=dtype).reshape(-1)
        transmission_t = to_torch_tensor(parameters.transmission_matrix, device=device, dtype=dtype)
        effective_t = to_torch_tensor(parameters.effective_infectiousness, device=device, dtype=dtype).reshape(-1)
        initial_t = None if initial_guess is None else to_torch_tensor(initial_guess, device=device, dtype=dtype).reshape(-1)
        implicit_final_state = _get_implicit_final_state_function()
        return implicit_final_state.apply(total_t, susceptible_t, removed_t, effective_t, memory_t, transmission_t, initial_t, ctol, max_iter)

    effective = np.asarray(parameters.effective_infectiousness, dtype=float).reshape(-1)
    memory = np.asarray(parameters.memory_term, dtype=float).reshape(-1)
    if sparse.issparse(parameters.transmission_matrix):
        transmission = parameters.transmission_matrix.astype(float).tocsr()
        next_generation_matrix = transmission.multiply(effective[None, :]).tocsr()
    else:
        transmission = np.asarray(parameters.transmission_matrix, dtype=float)
        next_generation_matrix = transmission * effective[None, :]
    cumulative_force_offset = np.asarray(transmission @ memory, dtype=float).ravel()
    return solve_multigroup_final_size(
        total=state.total,
        susceptible=state.susceptible,
        removed=state.removed,
        next_generation_matrix=next_generation_matrix,
        cumulative_force_offset=cumulative_force_offset,
        initial_guess=initial_guess,
        atol=0.0,
        rtol=ctol,
        max_iterations=max_iter,
    )


def _parameters_with_zero_memory(parameters: FinalStateParameters) -> FinalStateParameters:
    """Return phase parameters with a backend-compatible zero memory vector."""
    if not isinstance(parameters, FinalStateParameters):
        raise TypeError("parameters must be a FinalStateParameters instance")
    effective = parameters.effective_infectiousness
    if is_torch_tensor(effective):
        torch = require_torch()
        memory = torch.zeros_like(effective)
    else:
        memory = np.zeros_like(np.asarray(effective, dtype=float))
    return parameters.updated(memory_term=memory)


def predict_zero_memory_final_state(state: EpidemicState, parameters: FinalStateParameters, *, initial_guess=None, ctol: float = 1e-6, max_iter: int = 10000):
    """Predict one terminal state while explicitly ignoring infection memory.

    This wrapper is intended for a fresh epidemic phase or a phase beginning
    after a genuinely terminal state. It does not turn the underlying
    non-Markovian model into a memoryless model; it fixes the phase's residual
    infection-age contribution to zero and reuses the generic final-state
    solver.
    """
    zero_memory_parameters = _parameters_with_zero_memory(parameters)
    return predict_final_state(state, zero_memory_parameters, initial_guess=initial_guess, ctol=ctol, max_iter=max_iter)


def _initial_cumulative_like(state: EpidemicState, reference):
    """Return the state's initial cumulative mass using a result's backend."""
    if is_torch_tensor(reference):
        total = to_torch_tensor(state.total, device=reference.device, dtype=reference.dtype).reshape(-1)
        susceptible = to_torch_tensor(state.susceptible, device=reference.device, dtype=reference.dtype).reshape(-1)
        return total - susceptible
    return np.asarray(state.total, dtype=float).reshape(-1) - np.asarray(state.susceptible, dtype=float).reshape(-1)


def predict_final_state_sequence(initial_state: EpidemicState, phase_parameters: Sequence[FinalStateParameters], *, initial_guesses: Sequence[Any | None] | None = None, ctol: float = 1e-6, max_iter: int = 10000) -> FinalStateSequenceResult:
    """Predict terminal states for any number of terminal-separated phases."""

    phases = tuple(phase_parameters)
    if not phases:
        raise ValueError("phase_parameters must contain at least one phase")
    if not all(isinstance(parameters, FinalStateParameters) for parameters in phases):
        raise TypeError("every phase must be a FinalStateParameters instance")
    guesses = (None,) * len(phases) if initial_guesses is None else tuple(initial_guesses)
    if len(guesses) != len(phases):
        raise ValueError("initial_guesses must have one entry per phase")

    current_state = initial_state
    cumulative_states = []
    incremental_states = []
    for phase_index, (parameters, initial_guess) in enumerate(zip(phases, guesses, strict=True)):
        cumulative = predict_final_state(current_state, parameters, initial_guess=initial_guess, ctol=ctol, max_iter=max_iter)
        cumulative_states.append(cumulative)
        incremental_states.append(cumulative - _initial_cumulative_like(current_state, cumulative))
        if phase_index + 1 < len(phases):
            current_state = epidemic_state_after_terminal(current_state, cumulative)
    return FinalStateSequenceResult(cumulative=tuple(cumulative_states), incremental=tuple(incremental_states))


def predict_zero_memory_final_state_sequence(initial_state: EpidemicState, phase_parameters: Sequence[FinalStateParameters], *, initial_guesses: Sequence[Any | None] | None = None, ctol: float = 1e-6, max_iter: int = 10000) -> FinalStateSequenceResult:
    """Predict terminal-separated phases with zero memory in every phase.

    The first phase is also forced to zero memory. Use the generic sequence
    predictor instead when starting from a live epidemic snapshot whose
    infection-age history must contribute to the final-state equation.
    """
    phases = tuple(phase_parameters)
    zero_memory_phases = tuple(_parameters_with_zero_memory(parameters) for parameters in phases)
    return predict_final_state_sequence(initial_state, zero_memory_phases, initial_guesses=initial_guesses, ctol=ctol, max_iter=max_iter)


def final_state_value(final_state, weights):
    """Return a weighted scalar summary of an already predicted state."""
    if is_torch_tensor(final_state):
        weights_t = to_torch_tensor(weights, device=final_state.device, dtype=final_state.dtype).reshape(-1)
        return final_state @ weights_t
    return np.asarray(final_state, dtype=float) @ np.asarray(weights, dtype=float)


__all__ = [
    "FinalStateSequenceResult",
    "final_state_value",
    "predict_final_state",
    "predict_final_state_sequence",
    "predict_zero_memory_final_state",
    "predict_zero_memory_final_state_sequence",
]
