"""Exact terminal-state calculations for continuous screening allocation."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from ..final_state import FinalStateParameters, FinalStateSequenceResult, predict_zero_memory_final_state_sequence


def fill_candidate_screening_rates(phase_screening_rates: Sequence[Any | None], candidate_screening_rates=None) -> tuple[Any, ...]:
    """Replace every ``None`` phase placeholder with one candidate vector."""
    phase_rates = tuple(phase_screening_rates)
    if not phase_rates:
        raise ValueError("phase_screening_rates must contain at least one phase")
    if any(rates is None for rates in phase_rates) and candidate_screening_rates is None:
        raise ValueError("candidate_screening_rates is required when phase_screening_rates contains None")
    return tuple(candidate_screening_rates if rates is None else rates for rates in phase_rates)


def screening_parameters(model, open_parameters: FinalStateParameters, screening_rates) -> FinalStateParameters:
    """Replace only effective infectiousness for one screening phase.

    The model calculation is exact and stateless: it does not apply live rates,
    mutate the model, or construct ``lambda_arr``. Memory is deliberately dealt
    with by the zero-memory prediction wrapper rather than hidden here.
    """
    if not isinstance(open_parameters, FinalStateParameters):
        raise TypeError("open_parameters must be a FinalStateParameters instance")
    calculator = getattr(model, "calc_effective_infectiousness_from_screening", None)
    if not callable(calculator):
        raise TypeError("model must provide calc_effective_infectiousness_from_screening")
    effective_infectiousness = calculator(screening_rates)
    return open_parameters.updated(effective_infectiousness=effective_infectiousness)


def build_screening_phase_parameters(model, open_parameters: FinalStateParameters, phase_screening_rates: Sequence[Any | None], *, candidate_screening_rates=None) -> tuple[FinalStateParameters, ...]:
    """Build exact parameters for any ordered screening/reopening sequence."""
    phase_rates = fill_candidate_screening_rates(phase_screening_rates, candidate_screening_rates)
    return tuple(screening_parameters(model, open_parameters, rates) for rates in phase_rates)


def predict_screening_final_states(model, initial_state, open_parameters: FinalStateParameters, phase_screening_rates: Sequence[Any | None], *, candidate_screening_rates=None, initial_guesses=None, ctol: float = 1e-6, max_iter: int = 10000) -> FinalStateSequenceResult:
    """Predict fresh or terminal-separated phases under exact screening rates.

    Every phase uses zero infection-age memory. A non-trivial reopened wave is
    therefore the major-outbreak branch conditional on reintroduction, not a
    spontaneous restart from an exactly infection-free terminal state.
    """
    phase_parameters = build_screening_phase_parameters(model, open_parameters, phase_screening_rates, candidate_screening_rates=candidate_screening_rates)
    return predict_zero_memory_final_state_sequence(initial_state, phase_parameters, initial_guesses=initial_guesses, ctol=ctol, max_iter=max_iter)


def select_screening_final_state_target(result: FinalStateSequenceResult, *, target_kind: str = "cumulative", target_phase: int = -1):
    """Select one cumulative or phase-increment terminal-state vector."""
    if not isinstance(result, FinalStateSequenceResult):
        raise TypeError("result must be a FinalStateSequenceResult")
    if target_kind == "cumulative":
        values = result.cumulative
    elif target_kind == "incremental":
        values = result.incremental
    else:
        raise ValueError("target_kind must be 'cumulative' or 'incremental'")
    if isinstance(target_phase, bool) or not isinstance(target_phase, int):
        raise TypeError("target_phase must be an integer")
    try:
        return values[target_phase]
    except IndexError as error:
        raise IndexError(f"target_phase {target_phase} is outside a {len(values)}-phase sequence") from error


__all__ = ["build_screening_phase_parameters", "fill_candidate_screening_rates", "predict_screening_final_states", "screening_parameters", "select_screening_final_state_target"]
