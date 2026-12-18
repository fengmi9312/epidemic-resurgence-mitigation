"""United States eight-age final states and a contact-scaling lift example."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from experiments.second_wave_dynamics.configuration import ExperimentSettings, load_settings
from experiments.second_wave_dynamics.model import ExperimentContext, build_experiment_context
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, predict_final_state
from src.models import AgeRegionClosureModel


STUDY = "age_contact_scale_rebound"
SCHEMA_VERSION = "1.0"
R0_VALUES = np.linspace(1.0, 11.0, 101)
CONTACT_SCALES = np.linspace(0.0, 1.0, 101)
EXAMPLE_BASE_R0 = 2.0
EXAMPLE_CONTACT_SCALE = 0.6
EXAMPLE_SAMPLE_DAYS = 1
EXAMPLE_LIFT_DAY = 210
TERMINAL_FINAL_GAP_TOLERANCE = 0.001
TERMINAL_INFECTIOUS_TOLERANCE = 0.00002
MAX_EXAMPLE_DAYS = 800


@dataclass(frozen=True)
class Reference:
    settings: ExperimentSettings
    context: ExperimentContext

    @property
    def transmission_at_r0_one(self) -> NDArray[np.float64]:
        return np.asarray(self.context.open_parameters.transmission_matrix, dtype=float)


@dataclass(frozen=True)
class FinalPair:
    first_by_age: NDArray[np.float64]
    second_by_age: NDArray[np.float64]
    first_fraction: float
    second_fraction: float
    reopened_rt_at_first_final: float


@dataclass(frozen=True)
class Example:
    rows: list[dict[str, object]]
    lift_day: int
    time_horizon_days: int
    scenario_rows: dict[str, int]
    continued_npi_on_final_fraction: float
    cumulative_at_lift_fraction: float
    infectious_at_lift_fraction: float
    predicted_npi_off_final_from_lift_fraction: float
    asymptotic_npi_off_final_fraction: float
    reopened_rt_at_lift: float
    no_npi_final_fraction: float


def build_reference() -> Reference:
    """Calibrate only once; all grid cells rescale this reference matrix."""
    settings = load_settings()
    context = build_experiment_context(settings, 1.0)
    if len(context.mixing.age_labels) != 8 or not np.isclose(context.achieved_r0, 1.0, rtol=0.0, atol=1e-10):
        raise RuntimeError("the reference must contain eight United States ages at R0=1")
    return Reference(settings=settings, context=context)


def predict_pair(reference: Reference, base_r0: float, contact_scale: float) -> FinalPair:
    """Return terminal NPI-on and conditional post-lift cumulative infections.

    The post-lift calculation is the largest zero-seed final-size branch after
    the NPI-on phase has become truly terminal. It represents an arbitrarily
    small reintroduction, not spontaneous growth from an infection-free state.
    """
    base_r0, contact_scale = float(base_r0), float(contact_scale)
    if not np.isfinite(base_r0) or base_r0 <= 0.0 or not np.isfinite(contact_scale) or not 0.0 <= contact_scale <= 1.0:
        raise ValueError("base_r0 must be positive and contact_scale must lie in [0, 1]")
    open_parameters = reference.context.open_parameters
    first_parameters = open_parameters.updated(transmission_matrix=base_r0 * contact_scale * reference.transmission_at_r0_one)
    first = np.asarray(predict_final_state(reference.context.initial_state, first_parameters, ctol=reference.settings.model.strict_ctol, max_iter=reference.settings.model.max_final_state_iterations), dtype=float)
    reopened = final_state_parameters_after_terminal(open_parameters.updated(transmission_matrix=base_r0 * reference.transmission_at_r0_one))
    second_state = epidemic_state_after_terminal(reference.context.initial_state, first)
    second = np.asarray(predict_final_state(second_state, reopened, ctol=reference.settings.model.strict_ctol, max_iter=reference.settings.model.max_final_state_iterations), dtype=float)
    if np.any(first < -1e-10) or np.any(second < first - 1e-10) or np.any(second > 1.0 + 1e-10):
        raise RuntimeError("final-state prediction violated cumulative physical bounds")
    weights = reference.context.population_weights
    rt = effective_reproduction_number(second_state.susceptible, reopened.transmission_matrix, reopened.effective_infectiousness)
    return FinalPair(first_by_age=first, second_by_age=second, first_fraction=float(weights @ first), second_fraction=float(weights @ second), reopened_rt_at_first_final=rt)


def grid_row(reference: Reference, r0_index: int, scale_index: int, base_r0: float, contact_scale: float) -> dict[str, object]:
    pair = predict_pair(reference, base_r0, contact_scale)
    row: dict[str, object] = {
        "r0_index": r0_index,
        "scale_index": scale_index,
        "base_r0": base_r0,
        "contact_scale": contact_scale,
        "contact_reduction": 1.0 - contact_scale,
        "npi_on_r0": base_r0 * contact_scale,
        "first_final_fraction": pair.first_fraction,
        "second_final_fraction": pair.second_fraction,
        "reopened_rt_at_first_final": pair.reopened_rt_at_first_final,
    }
    for age_index in range(8):
        row[f"first_final_age_{age_index}_fraction"] = float(pair.first_by_age[age_index])
        row[f"second_final_age_{age_index}_fraction"] = float(pair.second_by_age[age_index])
    return row


def _example_model(reference: Reference) -> AgeRegionClosureModel:
    settings = reference.settings
    mixing = reference.context.mixing
    survival = weibull_survival(settings.model.weibull_shape, settings.model.weibull_scale_days, n_steps=settings.model.survival_steps, step_size=settings.model.time_step_days)
    return AgeRegionClosureModel(
        i0=settings.model.initial_infection,
        contact_rates_by_setting=mixing.contact_rates_by_setting,
        population_counts=mixing.population_counts,
        age_labels=mixing.age_labels,
        region_name=mixing.region_name,
        k=EXAMPLE_BASE_R0 / reference.context.reference_r0_at_k1,
        srv_inf=survival,
        srv_rem=survival,
    )


def _trajectory_row(model: AgeRegionClosureModel, weights: NDArray[np.float64], day: int, scenario: str, phase: str, contact_scale: float, event: str = "") -> dict[str, object]:
    cumulative = model.cumulative_infections
    infectious = model.infectious
    row: dict[str, object] = {
        "scenario": scenario,
        "phase": phase,
        "event": event,
        "time_days": day,
        "base_r0": EXAMPLE_BASE_R0,
        "active_contact_scale": contact_scale,
        "cumulative_infection_fraction": float(weights @ cumulative),
        "infectious_fraction": float(weights @ infectious),
    }
    for age_index in range(8):
        row[f"cumulative_infection_age_{age_index}_fraction"] = float(cumulative[age_index])
        row[f"infectious_age_{age_index}_fraction"] = float(infectious[age_index])
    return row


def _advance_one_day(model: AgeRegionClosureModel, steps_per_day: int) -> None:
    for _ in range(steps_per_day):
        model.step_forward()


def simulate_example(reference: Reference) -> Example:
    """Lift uniform contact reduction on day 210, preserving residual infection."""
    step_days = reference.settings.model.time_step_days
    steps_per_day = round(EXAMPLE_SAMPLE_DAYS / step_days)
    if not np.isclose(steps_per_day * step_days, EXAMPLE_SAMPLE_DAYS, rtol=0.0, atol=1e-12):
        raise ValueError("the example sampling interval must be divisible by the model time step")
    pair = predict_pair(reference, EXAMPLE_BASE_R0, EXAMPLE_CONTACT_SCALE)
    weights = reference.context.population_weights
    model = _example_model(reference)
    model.set_closure(np.full(4, 1.0 - EXAMPLE_CONTACT_SCALE))
    controlled_rows = [_trajectory_row(model, weights, 0, "controlled_then_reopened", "npi_on", EXAMPLE_CONTACT_SCALE, "npi_on_start")]
    lift_day = EXAMPLE_LIFT_DAY
    for day in range(1, lift_day + 1):
        _advance_one_day(model, steps_per_day)
        row = _trajectory_row(model, weights, day, "controlled_then_reopened", "npi_on", EXAMPLE_CONTACT_SCALE)
        controlled_rows.append(row)
    controlled_rows[-1]["event"] = "npi_lift"

    cumulative_at_lift = float(controlled_rows[-1]["cumulative_infection_fraction"])
    infectious_at_lift = float(controlled_rows[-1]["infectious_fraction"])
    model.clear_closure()
    reopened_state = epidemic_state_from_model(model)
    reopened_parameters = final_state_parameters_from_model(model)
    reopened_target = np.asarray(predict_final_state(reopened_state, reopened_parameters, ctol=reference.settings.model.strict_ctol, max_iter=reference.settings.model.max_final_state_iterations), dtype=float)
    reopened_target_fraction = float(weights @ reopened_target)
    reopened_rt_at_lift = effective_reproduction_number(reopened_state.susceptible, reopened_parameters.transmission_matrix, reopened_parameters.effective_infectiousness)
    if reopened_rt_at_lift <= 1.0 or reopened_target_fraction <= cumulative_at_lift:
        raise RuntimeError("the selected example does not exhibit a post-lift rebound")
    controlled_rows.append(_trajectory_row(model, weights, lift_day, "controlled_then_reopened", "npi_off", 1.0, "npi_off_start"))
    terminal_day = None
    for day in range(lift_day + 1, MAX_EXAMPLE_DAYS + 1):
        _advance_one_day(model, steps_per_day)
        row = _trajectory_row(model, weights, day, "controlled_then_reopened", "npi_off", 1.0)
        controlled_rows.append(row)
        gap = reopened_target_fraction - float(row["cumulative_infection_fraction"])
        if 0.0 <= gap <= TERMINAL_FINAL_GAP_TOLERANCE and float(row["infectious_fraction"]) <= TERMINAL_INFECTIOUS_TOLERANCE:
            terminal_day = day
            row["event"] = "operational_second_final"
            break
    if terminal_day is None:
        raise RuntimeError(f"the post-lift trajectory did not reach its operational terminal state: lift_day={lift_day}, last_day={MAX_EXAMPLE_DAYS}, target={reopened_target_fraction:.9g}, cumulative={controlled_rows[-1]['cumulative_infection_fraction']:.9g}, infectious={controlled_rows[-1]['infectious_fraction']:.9g}")

    no_npi = _example_model(reference)
    no_npi_rows = [_trajectory_row(no_npi, weights, 0, "no_npi", "no_npi", 1.0, "no_npi_start")]
    for day in range(1, terminal_day + 1):
        _advance_one_day(no_npi, steps_per_day)
        no_npi_rows.append(_trajectory_row(no_npi, weights, day, "no_npi", "no_npi", 1.0))
    no_npi_rows[-1]["event"] = "no_npi_horizon"
    return Example(
        rows=controlled_rows + no_npi_rows,
        lift_day=lift_day,
        time_horizon_days=terminal_day,
        scenario_rows={"controlled_then_reopened": len(controlled_rows), "no_npi": len(no_npi_rows)},
        continued_npi_on_final_fraction=pair.first_fraction,
        cumulative_at_lift_fraction=cumulative_at_lift,
        infectious_at_lift_fraction=infectious_at_lift,
        predicted_npi_off_final_from_lift_fraction=reopened_target_fraction,
        asymptotic_npi_off_final_fraction=pair.second_fraction,
        reopened_rt_at_lift=reopened_rt_at_lift,
        no_npi_final_fraction=float(no_npi_rows[-1]["cumulative_infection_fraction"]),
    )


__all__ = ["CONTACT_SCALES", "EXAMPLE_BASE_R0", "EXAMPLE_CONTACT_SCALE", "EXAMPLE_LIFT_DAY", "Example", "FinalPair", "R0_VALUES", "Reference", "SCHEMA_VERSION", "STUDY", "build_reference", "grid_row", "predict_pair", "simulate_example"]
