"""State and final-state prediction APIs for epidemic terminal states."""

from .diagnostics import reproduction_number_after_terminal
from .inputs import (
    EpidemicState,
    FinalStateParameters,
    epidemic_state_after_terminal,
    epidemic_state_from_model,
    final_state_parameters_after_terminal,
    final_state_parameters_from_model,
    susceptible_after_terminal,
)
from .prediction import FinalStateSequenceResult, predict_final_state, predict_final_state_sequence

__all__ = [
    "EpidemicState",
    "FinalStateParameters",
    "FinalStateSequenceResult",
    "epidemic_state_after_terminal",
    "epidemic_state_from_model",
    "final_state_parameters_after_terminal",
    "final_state_parameters_from_model",
    "predict_final_state",
    "predict_final_state_sequence",
    "reproduction_number_after_terminal",
    "susceptible_after_terminal",
]
