"""External multi-phase calculations for four-setting age-region closure.

After the first terminal state, infection memory is zero. The generic final-size
solver selects its largest fixed point, so a non-trivial later phase means the
major-outbreak outcome conditional on an arbitrarily small reintroduction. It
does not mean that an exactly infection-free system restarts spontaneously.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from ..final_state import FinalStateParameters, FinalStateSequenceResult, final_state_parameters_after_terminal, predict_final_state_sequence
from ..models import CLOSURE_SETTINGS


def expand_nonhome_closure(nonhome_closure) -> np.ndarray:
    """Prepend the fixed open-home control to school/work/other closures."""
    closure = np.asarray(nonhome_closure, dtype=float)
    if closure.shape != (3,) or np.any(~np.isfinite(closure)) or np.any((closure < 0.0) | (closure > 1.0)):
        raise ValueError("nonhome_closure must be a finite vector of length 3 in [0, 1]")
    return np.concatenate((np.zeros(1, dtype=float), closure))


def nonhome_closure_resource_weights(model) -> np.ndarray:
    """Return normalized school/work/other contact-volume weights."""
    if tuple(model.setting_names) != CLOSURE_SETTINGS:
        raise ValueError(f"model setting_names must be exactly {CLOSURE_SETTINGS}")
    volumes = np.einsum("i,sij->s", model.population_weights, model.contact_rates_by_setting)[1:]
    if np.any(~np.isfinite(volumes)) or np.any(volumes <= 0.0):
        raise ValueError("school, work, and other must each have positive contact volume")
    return volumes / float(volumes.sum())


def _fill_candidate_closure(phase_closures: Sequence[Any | None], candidate_closure=None) -> tuple[Any, ...]:
    """Replace every ``None`` phase placeholder with one candidate closure."""
    closures = tuple(phase_closures)
    if not closures:
        raise ValueError("phase_closures must contain at least one phase")
    if any(closure is None for closure in closures) and candidate_closure is None:
        raise ValueError("candidate_closure is required when phase_closures contains None")
    return tuple(candidate_closure if closure is None else closure for closure in closures)


def _closure_parameters(model, open_parameters: FinalStateParameters, closure, *, after_terminal: bool = False) -> FinalStateParameters:
    """Build complete phase parameters for one selected closure."""
    if not isinstance(open_parameters, FinalStateParameters):
        raise TypeError("open_parameters must be a FinalStateParameters instance")
    transmission_matrix = model.transmission_matrix_for(closure)
    parameters = open_parameters.updated(transmission_matrix=transmission_matrix)
    return final_state_parameters_after_terminal(parameters) if after_terminal else parameters


def _phase_parameters(model, open_parameters: FinalStateParameters, phase_closures: Sequence[Any | None], *, candidate_closure=None, initial_memory: str = "preserve") -> tuple[FinalStateParameters, ...]:
    """Build terminal-separated phases under the conditional-reintroduction convention."""
    if initial_memory not in {"preserve", "zero"}:
        raise ValueError("initial_memory must be 'preserve' or 'zero'")
    closures = _fill_candidate_closure(phase_closures, candidate_closure)
    return tuple(_closure_parameters(model, open_parameters, closure, after_terminal=index > 0 or initial_memory == "zero") for index, closure in enumerate(closures))


def predict_age_region_closure_final_states(model, initial_state, open_parameters: FinalStateParameters, phase_closures: Sequence[Any | None], *, candidate_closure=None, initial_memory: str = "preserve", initial_guesses=None, ctol: float = 1e-6, max_iter: int = 10000) -> FinalStateSequenceResult:
    """Predict cumulative and incremental terminal states for closure phases.

    A non-trivial result after a zero-memory terminal phase is conditional on
    reintroduction and uses the final-size solver's major-outbreak branch.
    ``initial_memory`` explicitly chooses whether the first controlled phase
    preserves a live epidemic snapshot or represents a fresh epidemic.
    """
    phase_parameters = _phase_parameters(model, open_parameters, phase_closures, candidate_closure=candidate_closure, initial_memory=initial_memory)
    return predict_final_state_sequence(initial_state, phase_parameters, initial_guesses=initial_guesses, ctol=ctol, max_iter=max_iter)


__all__ = ["expand_nonhome_closure", "nonhome_closure_resource_weights", "predict_age_region_closure_final_states"]
