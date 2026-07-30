"""External multi-phase calculations for four-setting age-region closure.

After the first terminal state, infection memory is zero. The generic final-size
solver selects its largest fixed point, so a non-trivial later phase means the
major-outbreak outcome conditional on an arbitrarily small reintroduction. It
does not mean that an exactly infection-free system restarts spontaneously.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from ..final_state import FinalStateParameters, FinalStateSequenceResult, final_state_parameters_after_terminal, predict_final_state_sequence


def fill_candidate_closure(phase_closures: Sequence[Any | None], candidate_closure=None) -> tuple[Any, ...]:
    """Replace every ``None`` phase placeholder with one candidate closure."""
    closures = tuple(phase_closures)
    if not closures:
        raise ValueError("phase_closures must contain at least one phase")
    if any(closure is None for closure in closures) and candidate_closure is None:
        raise ValueError("candidate_closure is required when phase_closures contains None")
    return tuple(candidate_closure if closure is None else closure for closure in closures)


def age_region_closure_parameters(model, open_parameters: FinalStateParameters, closure, *, after_terminal: bool = False) -> FinalStateParameters:
    """Build complete phase parameters for one selected closure."""
    if not isinstance(open_parameters, FinalStateParameters):
        raise TypeError("open_parameters must be a FinalStateParameters instance")
    transmission_matrix = model.calc_param_from_age_region_closure_strategy(closure)["totmat"]
    parameters = open_parameters.updated(transmission_matrix=transmission_matrix)
    return final_state_parameters_after_terminal(parameters) if after_terminal else parameters


def build_age_region_closure_phase_parameters(model, open_parameters: FinalStateParameters, phase_closures: Sequence[Any | None], *, candidate_closure=None) -> tuple[FinalStateParameters, ...]:
    """Build terminal-separated phases under the conditional-reintroduction convention."""
    closures = fill_candidate_closure(phase_closures, candidate_closure)
    return tuple(age_region_closure_parameters(model, open_parameters, closure, after_terminal=index > 0) for index, closure in enumerate(closures))


def predict_age_region_closure_final_states(model, initial_state, open_parameters: FinalStateParameters, phase_closures: Sequence[Any | None], *, candidate_closure=None, initial_guesses=None, ctol: float = 1e-6, max_iter: int = 10000) -> FinalStateSequenceResult:
    """Predict cumulative and incremental terminal states for closure phases.

    A non-trivial result after a zero-memory terminal phase is conditional on
    reintroduction and uses the final-size solver's major-outbreak branch.
    """
    phase_parameters = build_age_region_closure_phase_parameters(model, open_parameters, phase_closures, candidate_closure=candidate_closure)
    return predict_final_state_sequence(initial_state, phase_parameters, initial_guesses=initial_guesses, ctol=ctol, max_iter=max_iter)


def select_final_state_target(result: FinalStateSequenceResult, *, target_kind: str = "cumulative", target_phase: int = -1):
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


__all__ = ["age_region_closure_parameters", "build_age_region_closure_phase_parameters", "fill_candidate_closure", "predict_age_region_closure_final_states", "select_final_state_target"]
