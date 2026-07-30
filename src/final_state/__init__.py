"""External final-state state, parameter, prediction, and differentiation APIs."""

from .gradients import final_state_value_and_gradient
from .inputs import EpidemicState, FinalStateParameters, epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, memory_term_from_model
from .prediction import FinalStateSequenceResult, final_state_value, predict_final_state, predict_final_state_sequence, predict_zero_memory_final_state, predict_zero_memory_final_state_sequence

__all__ = [
    "EpidemicState",
    "FinalStateParameters",
    "FinalStateSequenceResult",
    "epidemic_state_after_terminal",
    "epidemic_state_from_model",
    "final_state_parameters_after_terminal",
    "final_state_parameters_from_model",
    "final_state_value",
    "final_state_value_and_gradient",
    "memory_term_from_model",
    "predict_final_state",
    "predict_final_state_sequence",
    "predict_zero_memory_final_state",
    "predict_zero_memory_final_state_sequence",
]
