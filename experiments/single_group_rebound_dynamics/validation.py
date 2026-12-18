"""Validate the grid and withdrawal example as two independent artifacts."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from .artifacts import EXAMPLE_FILENAME, EXAMPLE_METADATA_FILENAME, EXAMPLE_VALIDATION_FILENAME, GRID_FILENAME, GRID_METADATA_FILENAME, GRID_VALIDATION_FILENAME, OUTPUT_ROOT, PER_100K, artifact_receipt, code_sha256, sha256_file, write_json
from .model import SETTINGS, two_phase_final_states


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _finite(row: dict[str, str], field: str) -> float:
    value = float(row[field])
    if not np.isfinite(value):
        raise ValueError(f"{field} is non-finite")
    return value


def _metadata_errors(metadata: dict[str, Any], artifact: str, result_path: Path, rows: int) -> list[str]:
    errors = []
    schema_version = "4.0" if artifact == "withdrawal_example" else "3.0"
    if (metadata.get("schema_version"), metadata.get("study"), metadata.get("artifact"), metadata.get("status")) != (schema_version, SETTINGS.name, artifact, "complete") or "version" in metadata:
        errors.append("metadata identity or status is invalid")
    if metadata.get("code_sha256") != code_sha256():
        errors.append("metadata code digest does not match the current experiment code")
    try:
        if metadata.get("result") != artifact_receipt(result_path, rows):
            errors.append("result receipt does not match path, rows, bytes, or SHA-256")
    except Exception as exception:
        errors.append(f"unable to verify result receipt: {type(exception).__name__}: {exception}")
    return errors


def _validation_record(artifact: str, rows: int, result_path: Path, errors: list[str]) -> dict[str, Any]:
    return {
        "schema_version": "4.0" if artifact == "withdrawal_example" else "3.0",
        "study": SETTINGS.name,
        "artifact": artifact,
        "status": "invalid" if errors else "valid",
        "error_count": len(errors),
        "errors": errors,
        "rows": rows,
        "result_sha256": sha256_file(result_path) if result_path.is_file() else None,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }


def validate_grid(output_root: Path = OUTPUT_ROOT) -> dict[str, Any]:
    result_path = output_root / GRID_FILENAME
    metadata_path = output_root / GRID_METADATA_FILENAME
    errors: list[str] = []
    try:
        rows = _read_csv(result_path)
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except Exception as exception:
        rows, metadata = [], {}
        errors.append(f"unable to read grid artifacts: {type(exception).__name__}: {exception}")

    expected_count = SETTINGS.r0_count * SETTINGS.control_count
    if len(rows) != expected_count:
        errors.append(f"grid contains {len(rows)} rows, expected {expected_count}")
    for row_number, row in enumerate(rows):
        try:
            r0_index, control_index = divmod(row_number, SETTINGS.control_count)
            if (int(row["r0_index"]), int(row["control_index"])) != (r0_index, control_index):
                errors.append(f"grid row {row_number} is out of order")
            base_r0 = _finite(row, "base_r0")
            control = _finite(row, "control_strength")
            controlled_r0 = _finite(row, "controlled_r0")
            first = _finite(row, "first_final_fraction")
            second = _finite(row, "second_final_fraction")
            increment = _finite(row, "second_increment_fraction")
            reopened_rt = _finite(row, "reopened_rt_at_first_final")
            possible_text = row["second_wave_possible"].strip().casefold()
            if possible_text not in {"true", "false"}:
                raise ValueError("second_wave_possible must be true or false")
            expected_r0 = SETTINGS.r0_values[r0_index]
            expected_control = SETTINGS.control_values[control_index]
            if not np.allclose((base_r0, control), (expected_r0, expected_control), rtol=0.0, atol=1e-12):
                errors.append(f"grid row {row_number} is off the declared coordinates")
            if not np.isclose(controlled_r0, base_r0 * (1.0 - control), rtol=0.0, atol=1e-12):
                errors.append(f"grid row {row_number} has an invalid controlled R0")
            if not SETTINGS.initial_infected_fraction - 1e-12 <= first <= second + 1e-12 or second > 1.0 + 1e-12:
                errors.append(f"grid row {row_number} has invalid final states")
            if not np.isclose(increment, second - first, rtol=0.0, atol=1e-12):
                errors.append(f"grid row {row_number} has an invalid increment")
            reported_per_100k = np.array([
                _finite(row, "first_final_infections_per_100k"),
                _finite(row, "second_final_infections_per_100k"),
                _finite(row, "second_increment_infections_per_100k"),
            ])
            if not np.allclose(reported_per_100k, PER_100K * np.array((first, second, increment)), rtol=0.0, atol=1e-8):
                errors.append(f"grid row {row_number} has invalid per-100,000 values")
            possible = possible_text == "true"
            if not np.isclose(reopened_rt, base_r0 * (1.0 - first), rtol=0.0, atol=1e-12) or possible != (reopened_rt > 1.0 + 1e-12):
                errors.append(f"grid row {row_number} has an invalid reopened threshold")
            first_residual = first - (1.0 - (1.0 - SETTINGS.initial_infected_fraction) * np.exp(-controlled_r0 * first))
            second_residual = second - (1.0 - (1.0 - first) * np.exp(-base_r0 * (second - first)))
            if abs(first_residual) > 2e-11 or abs(second_residual) > 2e-11:
                errors.append(f"grid row {row_number} fails the final-size equations")
        except Exception as exception:
            errors.append(f"unable to validate grid row {row_number}: {type(exception).__name__}: {exception}")

    errors.extend(_metadata_errors(metadata, "final_state_grid", result_path, len(rows)))
    declared_grid = metadata.get("grid", {})
    if declared_grid.get("coordinates") != expected_count:
        errors.append("metadata grid size is invalid")
    record = _validation_record("final_state_grid", len(rows), result_path, errors)
    write_json(output_root / GRID_VALIDATION_FILENAME, record)
    return record


def _trajectory_columns(rows: list[dict[str, str]]) -> dict[str, Any]:
    numeric_fields = (
        "time_days",
        "phase_time_days",
        "susceptible_fraction",
        "infectious_fraction",
        "removed_fraction",
        "cumulative_infection_fraction",
        "cumulative_infections_per_100k",
        "infectious_per_100k",
        "active_reproduction_number",
        "control_strength",
        "instantaneous_rt",
    )
    values: dict[str, Any] = {field: np.array([_finite(row, field) for row in rows]) for field in numeric_fields}
    values["phase"] = np.array([row["phase"] for row in rows])
    values["events"] = tuple(row["event"] for row in rows if row["event"])
    return values


def _common_trajectory_errors(label: str, values: dict[str, Any]) -> list[str]:
    errors = []
    time = values["time_days"]
    susceptible = values["susceptible_fraction"]
    infectious = values["infectious_fraction"]
    removed = values["removed_fraction"]
    cumulative = values["cumulative_infection_fraction"]
    if np.any(np.diff(time) < -1e-12) or np.any(np.diff(cumulative) < -1e-10):
        errors.append(f"{label} time or cumulative infections are not monotone")
    expected_initial = (1.0 - SETTINGS.initial_infected_fraction, SETTINGS.initial_infected_fraction, 0.0)
    if not np.isclose(time[0], 0.0, rtol=0.0, atol=1e-12) or not np.allclose((susceptible[0], infectious[0], removed[0]), expected_initial, rtol=0.0, atol=2e-12):
        errors.append(f"{label} does not start at the declared day-zero initial state")
    if np.any(np.diff(time) > SETTINGS.trajectory_sample_step_days + 1e-10):
        errors.append(f"{label} exceeds the declared sampling step in days")
    fractions = np.column_stack((susceptible, infectious, removed, cumulative))
    if fractions.min() < -2e-10 or fractions.max() > 1.0 + 2e-10 or np.max(np.abs(susceptible + infectious + removed - 1.0)) > 2e-10:
        errors.append(f"{label} violates physical mass bounds")
    if not np.allclose(cumulative, infectious + removed, rtol=0.0, atol=2e-10):
        errors.append(f"{label} cumulative infections are inconsistent")
    if not np.allclose(values["cumulative_infections_per_100k"], PER_100K * cumulative, rtol=0.0, atol=1e-8) or not np.allclose(values["infectious_per_100k"], PER_100K * infectious, rtol=0.0, atol=1e-8):
        errors.append(f"{label} per-100,000 values are invalid")
    if not np.allclose(values["instantaneous_rt"], values["active_reproduction_number"] * susceptible, rtol=0.0, atol=1e-12):
        errors.append(f"{label} instantaneous Rt is invalid")
    return errors


def _day_dynamics_errors(label: str, values: dict[str, Any]) -> list[str]:
    """Check the day scale against the SIR rates, independent of final sizes."""

    errors = []
    phases = values["phase"]
    boundaries = np.flatnonzero(np.r_[True, phases[1:] != phases[:-1], True])
    removal_rate = 1.0 / SETTINGS.mean_infectious_period_days
    for start, stop in zip(boundaries[:-1], boundaries[1:]):
        times = values["time_days"][start:stop]
        states = np.column_stack([values[field][start:stop] for field in ("susceptible_fraction", "infectious_fraction", "removed_fraction")])
        if times.size < 2 or np.any(np.diff(times) <= 0.0):
            errors.append(f"{label} phase {phases[start]} does not have strictly increasing day samples")
            continue
        reproduction_number = float(values["active_reproduction_number"][start])

        def day_rhs(_time, state):
            incidence = reproduction_number * removal_rate * state[0] * state[1]
            removal = removal_rate * state[1]
            return (-incidence, incidence - removal, removal)

        solution = solve_ivp(day_rhs, (times[0], times[-1]), states[0], t_eval=times, method="DOP853", rtol=1e-10, atol=1e-12, max_step=0.05 * SETTINGS.mean_infectious_period_days)
        if not solution.success or solution.y.shape != states.T.shape or not np.allclose(solution.y.T, states, rtol=0.0, atol=2e-10):
            errors.append(f"{label} phase {phases[start]} does not follow the declared SIR rates per day")
    return errors


def validate_example(output_root: Path = OUTPUT_ROOT) -> dict[str, Any]:
    result_path = output_root / EXAMPLE_FILENAME
    metadata_path = output_root / EXAMPLE_METADATA_FILENAME
    errors: list[str] = []
    try:
        rows = _read_csv(result_path)
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except Exception as exception:
        rows, metadata = [], {}
        errors.append(f"unable to read example artifacts: {type(exception).__name__}: {exception}")

    expected_scenarios = ("controlled_then_reopened", "no_control")
    continued_control = two_phase_final_states(SETTINGS.selected_r0, SETTINGS.selected_control_strength, SETTINGS.initial_infected_fraction)
    if not rows:
        errors.append("withdrawal example is empty")
    else:
        try:
            scenario_names = tuple(row["scenario"] for row in rows)
            controlled_rows = [row for row in rows if row["scenario"] == "controlled_then_reopened"]
            no_control_rows = [row for row in rows if row["scenario"] == "no_control"]
            if set(scenario_names) != set(expected_scenarios) or scenario_names != ("controlled_then_reopened",) * len(controlled_rows) + ("no_control",) * len(no_control_rows):
                errors.append("example scenarios are missing, unexpected, or not grouped")
            if metadata.get("scenarios") != list(expected_scenarios) or metadata.get("scenario_rows") != {"controlled_then_reopened": len(controlled_rows), "no_control": len(no_control_rows)}:
                errors.append("example scenario metadata does not match the CSV")

            controlled = _trajectory_columns(controlled_rows)
            errors.extend(_common_trajectory_errors("controlled-then-reopened trajectory", controlled))
            errors.extend(_day_dynamics_errors("controlled-then-reopened trajectory", controlled))
            time = controlled["time_days"]
            phase_time = controlled["phase_time_days"]
            susceptible = controlled["susceptible_fraction"]
            infectious = controlled["infectious_fraction"]
            removed = controlled["removed_fraction"]
            cumulative = controlled["cumulative_infection_fraction"]
            active_r0 = controlled["active_reproduction_number"]
            control = controlled["control_strength"]
            phases = controlled["phase"]
            event_names = controlled["events"]
            expected_events = (
                "first_phase_start",
                "scheduled_control_withdrawal",
                "reopened_with_residual_infection",
                "second_wave_peak",
                "operational_second_final",
            )

            expected_active = np.where(phases == "controlled", continued_control.controlled_r0, SETTINGS.selected_r0)
            expected_control = np.where(phases == "controlled", SETTINGS.selected_control_strength, 0.0)
            if set(phases) != {"controlled", "reopened"} or not np.allclose(active_r0, expected_active, rtol=0.0, atol=1e-12) or not np.allclose(control, expected_control, rtol=0.0, atol=1e-12):
                errors.append("example phases or phase parameters are invalid")
            expected_phase_times = np.where(phases == "controlled", time, time - SETTINGS.withdrawal_time_days)
            if not np.allclose(phase_time, expected_phase_times, rtol=0.0, atol=1e-12):
                errors.append("example phase times do not match elapsed days within each phase")
            if event_names != expected_events:
                errors.append("example events are missing, duplicated, or out of order")
            else:
                event_index = {row["event"]: index for index, row in enumerate(controlled_rows) if row["event"]}
                withdrawal = event_index["scheduled_control_withdrawal"]
                reopened = event_index["reopened_with_residual_infection"]
                peak = event_index["second_wave_peak"]
                terminal = event_index["operational_second_final"]
                if event_index["first_phase_start"] != 0 or terminal != len(controlled_rows) - 1 or withdrawal + 1 != reopened or not np.isclose(time[withdrawal], SETTINGS.withdrawal_time_days, rtol=0.0, atol=1e-12) or not np.isclose(time[reopened], SETTINGS.withdrawal_time_days, rtol=0.0, atol=1e-12) or not np.isclose(phase_time[reopened], 0.0, rtol=0.0, atol=1e-12):
                    errors.append("example withdrawal boundary is invalid")
                if tuple(phases) != ("controlled",) * (withdrawal + 1) + ("reopened",) * (len(phases) - reopened):
                    errors.append("example phases do not change exactly at the declared withdrawal")
                if not reopened < peak < terminal:
                    errors.append("second-wave events are out of order")
                if not np.allclose(np.array((susceptible[withdrawal], infectious[withdrawal], removed[withdrawal])), np.array((susceptible[reopened], infectious[reopened], removed[reopened])), rtol=0.0, atol=2e-12):
                    errors.append("state changed discontinuously when control was withdrawn")
                if np.any(np.diff(infectious[reopened : peak + 1]) < -1e-12) or np.any(np.diff(infectious[peak:]) > 1e-12):
                    errors.append("infectious prevalence does not rise and fall around the second-wave peak")
                if not np.isclose(susceptible[peak], 1.0 / SETTINGS.selected_r0, rtol=0.0, atol=2e-10):
                    errors.append("second-wave peak does not occur at susceptible fraction 1/R0")
                if cumulative[-1] <= cumulative[withdrawal]:
                    errors.append("the declared rebound does not increase cumulative infections")
                if not np.isclose(infectious[-1], SETTINGS.reopened_terminal_infected_fraction, rtol=1e-6, atol=1e-14):
                    errors.append("example does not end at the declared reopened terminal threshold")
                controlled_invariant = np.log(susceptible[withdrawal] / susceptible[0]) + continued_control.controlled_r0 * (removed[withdrawal] - removed[0])
                reopened_invariant = np.log(susceptible[terminal] / susceptible[reopened]) + SETTINGS.selected_r0 * (removed[terminal] - removed[reopened])
                if abs(controlled_invariant) > 2e-10 or abs(reopened_invariant) > 2e-10:
                    errors.append("example violates an SIR phase invariant")

                expected_metadata = {
                    "initial_infected_fraction": SETTINGS.initial_infected_fraction,
                    "base_r0": SETTINGS.selected_r0,
                    "control_strength": SETTINGS.selected_control_strength,
                    "controlled_r0": continued_control.controlled_r0,
                    "withdrawal_time_days": SETTINGS.withdrawal_time_days,
                    "mean_infectious_period_days": SETTINGS.mean_infectious_period_days,
                    "removal_rate_per_day": 1.0 / SETTINGS.mean_infectious_period_days,
                    "base_transmission_rate_per_day": SETTINGS.selected_r0 / SETTINGS.mean_infectious_period_days,
                    "controlled_transmission_rate_per_day": continued_control.controlled_r0 / SETTINGS.mean_infectious_period_days,
                    "trajectory_sample_step_days": SETTINGS.trajectory_sample_step_days,
                    "cumulative_at_withdrawal_fraction": cumulative[withdrawal],
                    "infectious_at_withdrawal_fraction": infectious[withdrawal],
                    "continued_control_final_fraction": continued_control.first_final_fraction,
                    "reopened_terminal_infected_fraction": SETTINGS.reopened_terminal_infected_fraction,
                    "reopened_rt_at_withdrawal": SETTINGS.selected_r0 * susceptible[withdrawal],
                    "second_wave_peak_time_days": time[peak],
                    "second_wave_peak_infectious_fraction": infectious[peak],
                    "second_final_fraction": cumulative[terminal],
                    "second_final_time_days": time[terminal],
                    "second_increment_fraction": cumulative[terminal] - cumulative[withdrawal],
                }
                if any(not np.isclose(float(metadata.get(key, np.nan)), value, rtol=0.0, atol=2e-12) for key, value in expected_metadata.items()) or metadata.get("second_wave_possible") is not True:
                    errors.append("example metadata does not match the fixed-time withdrawal trajectory")

            no_control = _trajectory_columns(no_control_rows)
            errors.extend(_common_trajectory_errors("no-control trajectory", no_control))
            errors.extend(_day_dynamics_errors("no-control trajectory", no_control))
            no_control_time = no_control["time_days"]
            no_control_susceptible = no_control["susceptible_fraction"]
            no_control_infectious = no_control["infectious_fraction"]
            no_control_removed = no_control["removed_fraction"]
            no_control_cumulative = no_control["cumulative_infection_fraction"]
            no_control_events = no_control["events"]
            if set(no_control["phase"]) != {"no_control"} or not np.allclose(no_control["phase_time_days"], no_control_time, rtol=0.0, atol=1e-12) or not np.allclose(no_control["active_reproduction_number"], SETTINGS.selected_r0, rtol=0.0, atol=1e-12) or not np.allclose(no_control["control_strength"], 0.0, rtol=0.0, atol=1e-12):
                errors.append("no-control phase or parameters are invalid")
            expected_no_control_events = ("no_control_start", "no_control_peak", "no_control_final")
            if no_control_events != expected_no_control_events:
                errors.append("no-control events are missing, duplicated, or out of order")
            else:
                no_control_event_index = {row["event"]: index for index, row in enumerate(no_control_rows) if row["event"]}
                no_control_peak = no_control_event_index["no_control_peak"]
                no_control_terminal = no_control_event_index["no_control_final"]
                if no_control_event_index["no_control_start"] != 0 or not 0 < no_control_peak < no_control_terminal or no_control_terminal != len(no_control_rows) - 1:
                    errors.append("no-control events are out of order")
                if np.any(np.diff(no_control_infectious[: no_control_peak + 1]) < -1e-12) or np.any(np.diff(no_control_infectious[no_control_peak:]) > 1e-12):
                    errors.append("no-control prevalence does not rise and fall around its peak")
                if not np.isclose(no_control_susceptible[no_control_peak], 1.0 / SETTINGS.selected_r0, rtol=0.0, atol=2e-10):
                    errors.append("no-control peak does not occur at susceptible fraction 1/R0")
                if not np.isclose(no_control_infectious[-1], SETTINGS.reopened_terminal_infected_fraction, rtol=1e-6, atol=1e-14):
                    errors.append("no-control trajectory does not end at the terminal threshold")
                no_control_invariant = np.log(no_control_susceptible[-1] / no_control_susceptible[0]) + SETTINGS.selected_r0 * (no_control_removed[-1] - no_control_removed[0])
                if abs(no_control_invariant) > 2e-10:
                    errors.append("no-control trajectory violates the SIR invariant")
                expected_no_control_metadata = {
                    "no_control_peak_time_days": no_control_time[no_control_peak],
                    "no_control_peak_infectious_fraction": no_control_infectious[no_control_peak],
                    "no_control_final_time_days": no_control_time[no_control_terminal],
                    "no_control_final_fraction": no_control_cumulative[no_control_terminal],
                    "final_fraction_avoided_by_controlled_then_reopened": no_control_cumulative[no_control_terminal] - cumulative[-1],
                }
                if any(not np.isclose(float(metadata.get(key, np.nan)), value, rtol=0.0, atol=2e-12) for key, value in expected_no_control_metadata.items()):
                    errors.append("example metadata does not match the no-control trajectory")
        except Exception as exception:
            errors.append(f"unable to validate example rows: {type(exception).__name__}: {exception}")

    if metadata.get("time_unit") != "days" or any("mean_infectious_periods" in key for key in metadata):
        errors.append("example metadata must declare physical days without legacy normalized time fields")
    provenance = metadata.get("mean_infectious_period_provenance", {})
    if not isinstance(provenance, dict) or provenance.get("reference_weibull_shape") != 2.826 or provenance.get("reference_weibull_scale_days") != 5.665 or provenance.get("mean_formula") != "5.665 * Gamma(1 + 1 / 2.826)" or not str(provenance.get("single_group_removal_distribution", "")).startswith("exponential"):
        errors.append("example mean infectious period provenance is invalid")
    if rows and any("time_in_mean_infectious_periods" in row or "phase_time" in row for row in rows):
        errors.append("example CSV contains legacy normalized time columns")
    errors.extend(_metadata_errors(metadata, "withdrawal_example", result_path, len(rows)))
    record = _validation_record("withdrawal_example", len(rows), result_path, errors)
    write_json(output_root / EXAMPLE_VALIDATION_FILENAME, record)
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact", choices=("all", "grid", "example"), default="all", help="validate only the selected artifact, or both by default")
    args = parser.parse_args()
    records = []
    if args.artifact in ("all", "grid"):
        records.append(("grid", validate_grid()))
    if args.artifact in ("all", "example"):
        records.append(("example", validate_example()))
    for label, record in records:
        print(f"{label}={record['status']} rows={record['rows']} errors={record['error_count']}")
    return 1 if any(record["error_count"] for _, record in records) else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["validate_example", "validate_grid"]
