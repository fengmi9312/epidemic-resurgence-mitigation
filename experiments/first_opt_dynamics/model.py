"""State transitions and strict terminal-state payloads for the study."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from experiments.second_wave_dynamics.model import ExperimentContext, build_experiment_context as build_baseline_context
from src.age_region_closure import expand_nonhome_closure, predict_age_region_closure_final_states
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, final_state_parameters_after_terminal, predict_final_state
from src.prevaccination import susceptible_after_prevaccination

from .configuration import EQUAL_SETTINGS


OPEN_CLOSURE = np.zeros(4, dtype=float)


def build_experiment_context(settings, target_r0: float) -> ExperimentContext:
    """Apply the selected closure-total weights without changing transmission."""
    context = build_baseline_context(settings, target_r0)
    if getattr(settings, "closure_resource_basis", None) == EQUAL_SETTINGS:
        weights = np.full(context.resource_weights.shape, 1.0 / context.resource_weights.size)
        weights.setflags(write=False)
        context = replace(context, resource_weights=weights)
    return context


def _ctol(settings, strict: bool) -> float:
    return settings.model.strict_ctol if strict else settings.model.search_ctol


def _state(context: ExperimentContext, value, name: str) -> np.ndarray:
    state = np.asarray(value, dtype=float).reshape(-1)
    if state.shape != context.population_counts.shape or np.any(~np.isfinite(state)):
        raise ValueError(f"{name} must contain one finite value for each model age group")
    tolerance = 64.0 * np.finfo(float).eps
    if np.any(state < -tolerance) or np.any(state > 1.0 + tolerance):
        raise ValueError(f"{name} must lie in [0, 1]")
    return np.clip(state, 0.0, 1.0)


def _closure(value) -> np.ndarray:
    closure = np.asarray(value, dtype=float).reshape(-1)
    if closure.shape != (3,) or np.any(~np.isfinite(closure)) or np.any((closure < 0.0) | (closure > 1.0)):
        raise ValueError("closure must be a finite school/work/other vector in [0, 1]")
    return closure.copy()


def _ordered_states(context: ExperimentContext, values, labels: tuple[str, ...]) -> tuple[np.ndarray, ...]:
    states = tuple(_state(context, value, label) for value, label in zip(values, labels, strict=True))
    tolerance = 64.0 * np.finfo(float).eps
    for earlier, later in zip(states, states[1:]):
        if np.any(later < earlier - tolerance):
            raise RuntimeError("terminal cumulative infections cannot decrease between phases")
    return states


def terminal_state_payload(context: ExperimentContext, cumulative_state) -> dict:
    """Serialize one absolute cumulative terminal state by age and objective."""
    cumulative = _state(context, cumulative_state, "cumulative_state")
    infections = context.population_counts * cumulative
    deaths = infections * context.ifr
    yll = infections * context.yll_per_infection
    normalized = {name: float(np.asarray(weights, dtype=float) @ cumulative) for name, weights in context.objective_weights.items()}
    return {
        "cumulative_infection_fraction_by_age": cumulative.tolist(),
        "cumulative_infections_by_age": infections.tolist(),
        "expected_deaths_by_age": deaths.tolist(),
        "expected_yll_by_age": yll.tolist(),
        "normalized_totals": normalized,
        "absolute_totals": {name: context.total_population * value for name, value in normalized.items()},
    }


def evaluate_fixed_states(context: ExperimentContext, settings, closure, *, strict: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate a first-stage closure and complete reopening."""
    reduced = _closure(closure)
    prediction = predict_age_region_closure_final_states(
        context.model,
        context.initial_state,
        context.open_parameters,
        (None, OPEN_CLOSURE),
        candidate_closure=expand_nonhome_closure(reduced),
        initial_memory="preserve",
        ctol=_ctol(settings, strict),
        max_iter=settings.model.max_final_state_iterations,
    )
    return _ordered_states(context, prediction.cumulative, ("first_final", "second_final"))


def evaluate_fixed_first_state(context: ExperimentContext, settings, closure, *, strict: bool = False) -> np.ndarray:
    """Evaluate only first-final while searching a fixed-total policy."""
    reduced = _closure(closure)
    prediction = predict_age_region_closure_final_states(
        context.model,
        context.initial_state,
        context.open_parameters,
        (None,),
        candidate_closure=expand_nonhome_closure(reduced),
        initial_memory="preserve",
        ctol=_ctol(settings, strict),
        max_iter=settings.model.max_final_state_iterations,
    )
    return _state(context, prediction.final, "first_final")


def reopened_rt_after_first(context: ExperimentContext, first_final) -> float:
    """Return complete-reopening Rt at one first terminal state."""
    first = _state(context, first_final, "first_final")
    total = np.asarray(context.initial_state.total, dtype=float).reshape(-1)
    susceptible = total - first
    return effective_reproduction_number(susceptible, context.open_parameters.transmission_matrix, context.open_parameters.effective_infectiousness)


def evaluate_vaccination_state(context: ExperimentContext, settings, first_final, coverage, efficacy: float, *, strict: bool = False) -> tuple[np.ndarray, float, np.ndarray]:
    """Predict reopening after effective vaccine protection at first-final state.

    Protected mass is outside the subsequent epidemic total. Cumulative
    infections already incurred remain in ``removed`` and are never counted as
    vaccine protection.
    """
    first = _state(context, first_final, "first_final")
    coverage_by_age = np.asarray(coverage, dtype=float).reshape(-1)
    if coverage_by_age.shape != first.shape or np.any(~np.isfinite(coverage_by_age)) or np.any((coverage_by_age < 0.0) | (coverage_by_age > 1.0)):
        raise ValueError("coverage must contain one finite value in [0, 1] per age group")
    if not np.isfinite(efficacy) or not 0.0 < float(efficacy) <= 1.0:
        raise ValueError("efficacy must lie in (0, 1]")
    base_total = np.asarray(context.initial_state.total, dtype=float).reshape(-1)
    susceptible_before = base_total - first
    susceptible_after = susceptible_after_prevaccination(susceptible_before, coverage_by_age, float(efficacy))
    effective_protection = susceptible_before - susceptible_after
    vaccinated_state = EpidemicState(total=base_total - effective_protection, susceptible=susceptible_after, removed=first)
    parameters = final_state_parameters_after_terminal(context.open_parameters)
    second = predict_final_state(vaccinated_state, parameters, ctol=_ctol(settings, strict), max_iter=settings.model.max_final_state_iterations)
    second_state = _state(context, second, "vaccinated_second_final")
    tolerance = 64.0 * np.finfo(float).eps
    if np.any(second_state < first - tolerance) or np.any(second_state > vaccinated_state.total + tolerance):
        raise RuntimeError("vaccinated second terminal state violates its epidemic-mass bounds")
    rt_after = effective_reproduction_number(susceptible_after, parameters.transmission_matrix, parameters.effective_infectiousness)
    return second_state, float(rt_after), effective_protection


def evaluate_buffer_states(context: ExperimentContext, settings, first_final, closure, *, strict: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate temporary buffer closure followed by complete reopening."""
    first = _state(context, first_final, "first_final")
    reduced = _closure(closure)
    base_total = np.asarray(context.initial_state.total, dtype=float).reshape(-1)
    state_after_first = EpidemicState(total=base_total, susceptible=base_total - first, removed=first)
    prediction = predict_age_region_closure_final_states(
        context.model,
        state_after_first,
        context.open_parameters,
        (None, OPEN_CLOSURE),
        candidate_closure=expand_nonhome_closure(reduced),
        initial_memory="zero",
        ctol=_ctol(settings, strict),
        max_iter=settings.model.max_final_state_iterations,
    )
    second, third = _ordered_states(context, prediction.cumulative, ("buffer_second_final", "post_buffer_third_final"))
    tolerance = 64.0 * np.finfo(float).eps
    if np.any(second < first - tolerance):
        raise RuntimeError("buffer terminal state cannot precede the first terminal state")
    return second, third


def reevaluate_fixed_strict(context: ExperimentContext, settings, closure) -> dict:
    first, second = evaluate_fixed_states(context, settings, closure, strict=True)
    return {"phases": {"first": terminal_state_payload(context, first), "second": terminal_state_payload(context, second)}}


def reevaluate_vaccination_strict(context: ExperimentContext, settings, first_final, coverage) -> dict:
    second, rt_after, protection = evaluate_vaccination_state(context, settings, first_final, coverage, settings.vaccination.efficacy, strict=True)
    return {
        "rt_after_vaccination": rt_after,
        "effective_protection_by_age": protection.tolist(),
        "phases": {
            "first": terminal_state_payload(context, first_final),
            "second": terminal_state_payload(context, second),
        },
    }


def reevaluate_buffer_strict(context: ExperimentContext, settings, first_final, closure) -> dict:
    second, third = evaluate_buffer_states(context, settings, first_final, closure, strict=True)
    return {
        "rt_after_buffer": reopened_rt_after_first(context, second),
        "phases": {
            "second": terminal_state_payload(context, second),
            "third": terminal_state_payload(context, third),
        },
    }


__all__ = [
    "ExperimentContext",
    "build_experiment_context",
    "evaluate_buffer_states",
    "evaluate_fixed_first_state",
    "evaluate_fixed_states",
    "evaluate_vaccination_state",
    "reevaluate_buffer_strict",
    "reevaluate_fixed_strict",
    "reevaluate_vaccination_strict",
    "reopened_rt_after_first",
    "terminal_state_payload",
]
