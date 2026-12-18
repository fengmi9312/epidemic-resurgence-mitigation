"""Compare final-state predictions with continuous day-150 screening lifting.

The prediction assumes an asymptotic screened first final. The time evolution
lifts screening at day 150 without resetting the still-active infection cohorts.
"""

from __future__ import annotations

import copy
import csv
import json
import logging
import math
from pathlib import Path

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import PROJECT_ROOT, load_settings
from experiments.first_opt_screening_dynamics.model import reopened_rt_after_first
from experiments.first_opt_screening_dynamics.optimization import optimize_fixed
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.second_opt_screening_dynamics.optimization import optimize_second_opt
from src.epidemiology import infection_probability_from_exposures


CONFIG = PROJECT_ROOT / "config" / "experiments" / "first_opt_screening_dynamics_v6.json"
OUTPUT_ROOT = PROJECT_ROOT / "outputs" / "screening_case_study"
LOG_ROOT = PROJECT_ROOT / "logs" / "screening_case_study"
R0 = 3.0
SCREENING_TOTAL = 0.25
OBJECTIVE = "cumulative_infections"
LIFTING_DAY = 150.0
SAMPLE_DAYS = 1.0
MAX_PHASE_DAYS = 1000.0
TERMINAL_INFECTIOUS = 1e-7
TERMINAL_INCIDENCE = 1e-9
SCREENING_COLUMNS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")


def _frozen_screening_survival(screening_survival: np.ndarray, step: int, lift_step: int, length: int) -> np.ndarray:
    """Stop new screening at lifting without reactivating isolated cohorts."""
    elapsed_since_lift = step - lift_step
    factors = np.ones((length, screening_survival.shape[1]), dtype=float)
    old_ages = np.arange(elapsed_since_lift, length)
    factors[old_ages] = screening_survival[old_ages - elapsed_since_lift]
    return factors


def _continuous_trajectory(context, settings, rates: np.ndarray) -> tuple[list[tuple[float, str, float]], np.ndarray, np.ndarray, float]:
    """Advance one infection history, switching off screening at day 150."""
    screened_model = copy.deepcopy(context.model)
    screened_model.set_screening_rates(rates)
    open_model = copy.deepcopy(context.model)
    open_model.set_screening_rates(np.zeros(4))
    screened_kernel = np.asarray(screened_model.infectiousness_kernel, dtype=float)
    screened_removal = np.asarray(screened_model.removal_survival, dtype=float)
    screening_survival = np.asarray(screened_model.screening_survival, dtype=float)
    open_kernel = np.asarray(open_model.infectiousness_kernel, dtype=float)
    open_removal = np.asarray(open_model.removal_survival, dtype=float)
    matrix = np.asarray(open_model.transmission_matrix, dtype=float)
    dt = settings.model.time_step_days
    sample_steps = round(SAMPLE_DAYS / dt)
    lift_step = round(LIFTING_DAY / dt)
    max_steps = lift_step + round(MAX_PHASE_DAYS / dt)
    incidence = np.zeros((max_steps + 1, context.population_counts.size), dtype=float)
    incidence[0] = settings.model.initial_infection
    susceptible = 1.0 - incidence[0]
    cumulative = incidence[0].copy()
    samples = [(0.0, "screening", float(context.population_weights @ cumulative))]
    first_by_age = None

    for step in range(max_steps):
        history = incidence[step :: -1]
        if step < lift_step:
            length = min(step + 1, screened_kernel.shape[0])
            infectious_kernel = screened_kernel[:length]
        else:
            length = min(step + 1, open_kernel.shape[0])
            infectious_kernel = open_kernel[:length] * _frozen_screening_survival(screening_survival, step, lift_step, length)
        infectious_force = np.einsum("ij,ij->j", infectious_kernel, history[:length])
        new_infections = susceptible * infection_probability_from_exposures(matrix, infectious_force)
        susceptible -= new_infections
        cumulative += new_infections
        incidence[step + 1] = new_infections
        following = step + 1
        if following < lift_step:
            next_length = min(following + 1, screened_removal.shape[0])
            removal = screened_removal[:next_length]
        else:
            next_length = min(following + 1, open_removal.shape[0])
            removal = open_removal[:next_length] * _frozen_screening_survival(screening_survival, following, lift_step, next_length)
        infectious = np.einsum("ij,ij->j", removal, incidence[following :: -1][:next_length])
        day = following * dt
        if (step + 1) % sample_steps == 0:
            phase = "screening" if following <= lift_step else "open"
            samples.append((day, phase, float(context.population_weights @ cumulative)))
        if following == lift_step:
            first_by_age = cumulative.copy()
            if not np.isclose(samples[-1][0], day, rtol=0.0, atol=1e-10):
                samples.append((day, "screening", float(context.population_weights @ cumulative)))
            samples.append((day, "open", float(context.population_weights @ cumulative)))
        if following > lift_step and day >= LIFTING_DAY + 20.0 and float(np.max(infectious)) < TERMINAL_INFECTIOUS and float(np.max(new_infections)) < TERMINAL_INCIDENCE:
            if not np.isclose(samples[-1][0], day, rtol=0.0, atol=1e-10):
                samples.append((day, "open", float(context.population_weights @ cumulative)))
            return samples, first_by_age, cumulative.copy(), day
    raise RuntimeError(f"open dynamics did not reach the infectious cutoff by day {LIFTING_DAY + MAX_PHASE_DAYS}: infectious={float(np.max(infectious)):.3g}, cumulative={float(context.population_weights @ cumulative):.8g}")


def _comparison_policies(weights: np.ndarray) -> dict[str, tuple[str, np.ndarray]]:
    uniform = np.full(4, SCREENING_TOTAL)
    young = np.array([SCREENING_TOTAL / weights[0], 0.0, 0.0, 0.0])
    working = np.array([0.0, SCREENING_TOTAL / weights[1], 0.0, 0.0])
    older = np.full(4, (SCREENING_TOTAL - weights[3]) / (1.0 - weights[3]))
    older[3] = 1.0
    return {
        "representative": ("Uniform screening", uniform),
        "alternative_young": ("0–19-focused", young),
        "alternative_working": ("20–39-focused", working),
        "alternative_older": ("60+-focused", older),
    }


def _write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run() -> dict:
    settings = load_settings(CONFIG)
    context = build_experiment_context(settings, R0)
    evaluator = PolicyEvaluator(context, settings)
    r0_index = next(index for index, value in enumerate(settings.r0_values) if math.isclose(value, R0, abs_tol=1e-12))
    total_index = next(index for index, value in enumerate(settings.screening_totals) if math.isclose(value, SCREENING_TOTAL, abs_tol=1e-12))
    first_search = optimize_fixed(context, settings, OBJECTIVE, r0_index, total_index)
    second_search = optimize_second_opt(context, settings, OBJECTIVE, r0_index, total_index)

    policies = _comparison_policies(context.screening_resource_weights)
    policies["first_opt"] = ("First-final optimum", np.asarray(first_search["screening_rates"], dtype=float))
    policies["second_opt"] = ("Second-final best-found", np.asarray(second_search["screening_rates"], dtype=float))
    evaluations = {}
    trajectories = {}
    for policy_id, (label, rates) in policies.items():
        if np.any((rates < -1e-12) | (rates > 1.0 + 1e-12)) or abs(float(context.screening_resource_weights @ rates) - SCREENING_TOTAL) > 1e-8:
            raise RuntimeError(f"{policy_id} violates the fixed screening total")
        evaluations[policy_id] = evaluator.evaluate(rates, strict=True)
        trajectories[policy_id] = _continuous_trajectory(context, settings, rates)

    lifting_day = LIFTING_DAY
    policy_rows: list[dict] = []
    age_rows: list[dict] = []
    trajectory_rows: list[dict] = []
    max_error = 0.0
    for policy_id, (label, rates) in policies.items():
        evaluation = evaluations[policy_id]
        samples, observed_first_by_age, observed_second_by_age, second_end_day = trajectories[policy_id]
        opened_rt = reopened_rt_after_first(context, evaluation.cumulative_states[0])
        first_pred, second_pred = evaluation.normalized_totals[OBJECTIVE]
        first_observed = float(context.population_weights @ observed_first_by_age)
        second_observed = float(context.population_weights @ observed_second_by_age)
        max_error = max(max_error, abs(first_pred - first_observed), abs(second_pred - second_observed))
        row = {
            "policy_id": policy_id, "label": label, "r0": R0, "profile": settings.version,
            "screening_total": float(context.screening_resource_weights @ rates),
            **dict(zip(SCREENING_COLUMNS, map(float, rates), strict=True)),
            "predicted_first_final": float(first_pred), "predicted_second_final": float(second_pred),
            "simulated_first_at_lift": first_observed, "simulated_second_final": second_observed,
            "first_absolute_error": abs(first_pred - first_observed), "second_absolute_error": abs(second_pred - second_observed),
            "first_phase_end_day": lifting_day, "lifting_day": lifting_day, "second_phase_end_day": second_end_day - lifting_day,
            "reopened_rt_after_predicted_first": opened_rt,
            "search_agreement": "" if policy_id not in {"first_opt", "second_opt"} else (first_search if policy_id == "first_opt" else second_search)["search_agreement"],
        }
        policy_rows.append(row)
        for phase, predicted, observed in (("first", evaluation.cumulative_states[0], observed_first_by_age), ("second", evaluation.cumulative_states[1], observed_second_by_age)):
            for age_index, age_label in enumerate(context.mixing.age_labels):
                age_rows.append({"policy_id": policy_id, "phase": phase, "age_index": age_index, "age_group": age_label, "predicted_cumulative_fraction": float(predicted[age_index]), "observed_cumulative_fraction": float(observed[age_index])})
        for day, phase, value in samples:
            trajectory_rows.append({"policy_id": policy_id, "time_days": day, "phase": phase, "cumulative_infections_fraction": value, "point_kind": "simulated"})

    display_end_day = max(row["time_days"] for row in trajectory_rows)
    for policy_id in policies:
        final_row = next(row for row in reversed(trajectory_rows) if row["policy_id"] == policy_id)
        if final_row["time_days"] < display_end_day:
            trajectory_rows.append({"policy_id": policy_id, "time_days": display_end_day, "phase": "open", "cumulative_infections_fraction": final_row["cumulative_infections_fraction"], "point_kind": "terminal_extension"})

    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    _write_csv(OUTPUT_ROOT / "policies.csv", policy_rows)
    _write_csv(OUTPUT_ROOT / "age_final_states.csv", age_rows)
    _write_csv(OUTPUT_ROOT / "trajectories.csv", trajectory_rows)
    metadata = {
        "study": "screening_case_study", "profile": settings.version,
        "screening_unit_effective_infectiousness_reduction_percent": 80,
        "r0": R0, "objective": OBJECTIVE, "population_weighted_screening_total": SCREENING_TOTAL,
        "screening_group_labels": context.screening_group_labels,
        "screening_resource_weights": context.screening_resource_weights.tolist(),
        "time_step_days": settings.model.time_step_days,
        "trajectory_sampling_days": SAMPLE_DAYS,
        "screened_phase_fixed_lifting_day": LIFTING_DAY,
        "open_phase_terminal_infectious_cutoff": TERMINAL_INFECTIOUS,
        "open_phase_incidence_cutoff_per_step": TERMINAL_INCIDENCE,
        "open_phase_importation_seed": 0.0,
        "cohorts_infected_before_lifting": "retain their infection-age history and screening survival attained at lifting; no new screening afterward",
        "lifting_day": lifting_day,
        "shared_display_end_day": display_end_day,
        "first_opt_search_agreement": bool(first_search["search_agreement"]),
        "second_opt_search_agreement": bool(second_search["search_agreement"]),
        "representative_second_to_first_ratio": float(evaluations["representative"].normalized_totals[OBJECTIVE][1] / evaluations["representative"].normalized_totals[OBJECTIVE][0]),
        "maximum_aggregate_prediction_error": max_error,
        "interpretation": "all policies lift on day 150 with their infection-age cohorts preserved and no artificial seed; first-final and second-final predictions are asymptotic terminal-separated references, while the simulated first value is the cumulative state at lifting; displayed post-terminal plateaus extend to a common time axis endpoint",
    }
    (OUTPUT_ROOT / "metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if not 1.5 <= metadata["representative_second_to_first_ratio"] <= 2.0:
        raise RuntimeError("selected representative screening policy does not have the requested final-state ratio")
    return metadata


def main() -> int:
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG_ROOT / "run.log", level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True)
    logging.info("Starting screening case study with R0=%s and weighted screening total=%s", R0, SCREENING_TOTAL)
    result = run()
    logging.info("Completed screening case study: ratio=%s, maximum aggregate prediction error=%s", result["representative_second_to_first_ratio"], result["maximum_aggregate_prediction_error"])
    print(json.dumps({"output": str(OUTPUT_ROOT.relative_to(PROJECT_ROOT)), "ratio": result["representative_second_to_first_ratio"], "max_prediction_error": result["maximum_aggregate_prediction_error"], "lifting_day": result["lifting_day"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
