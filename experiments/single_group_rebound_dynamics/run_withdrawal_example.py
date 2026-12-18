"""Compute the controlled-withdrawal and matching no-control time series."""

from __future__ import annotations

from datetime import datetime, timezone
import logging
import time
from typing import Any

import numpy as np

from .artifacts import EXAMPLE_FILENAME, EXAMPLE_METADATA_FILENAME, LOG_ROOT, OUTPUT_ROOT, PER_100K, artifact_receipt, code_sha256, runtime_record, write_csv, write_json
from .model import NoControlTrajectoryResult, SETTINGS, TrajectoryResult, simulate_no_control_trajectory, simulate_selected_trajectory


def _scenario_rows(scenario: str, time_days, phase_time_days, phase, event, active_r0, control, susceptible, infectious, removed, cumulative, instantaneous_rt) -> list[dict[str, Any]]:
    return [
        {
            "scenario": scenario,
            "time_days": time_days[index],
            "phase_time_days": phase_time_days[index],
            "phase": phase[index],
            "event": event[index],
            "active_reproduction_number": active_r0[index],
            "control_strength": control[index],
            "susceptible_fraction": susceptible[index],
            "infectious_fraction": infectious[index],
            "removed_fraction": removed[index],
            "cumulative_infection_fraction": cumulative[index],
            "cumulative_infections_per_100k": PER_100K * cumulative[index],
            "infectious_per_100k": PER_100K * infectious[index],
            "instantaneous_rt": instantaneous_rt[index],
        }
        for index in range(len(time_days))
    ]


def build_example_rows(trajectory: TrajectoryResult | None = None, no_control: NoControlTrajectoryResult | None = None) -> list[dict[str, Any]]:
    if trajectory is None:
        trajectory = simulate_selected_trajectory(SETTINGS)
    if no_control is None:
        no_control = simulate_no_control_trajectory(SETTINGS)
    controlled_rows = _scenario_rows(
        "controlled_then_reopened",
        trajectory.time_days,
        trajectory.phase_time_days,
        trajectory.phase,
        trajectory.event,
        trajectory.active_reproduction_number,
        trajectory.control_strength,
        trajectory.susceptible_fraction,
        trajectory.infectious_fraction,
        trajectory.removed_fraction,
        trajectory.cumulative_infection_fraction,
        trajectory.instantaneous_rt,
    )
    no_control_rows = _scenario_rows(
        "no_control",
        no_control.time_days,
        no_control.time_days,
        ("no_control",) * no_control.time_days.size,
        no_control.event,
        np.full(no_control.time_days.size, SETTINGS.selected_r0),
        np.zeros(no_control.time_days.size),
        no_control.susceptible_fraction,
        no_control.infectious_fraction,
        no_control.removed_fraction,
        no_control.cumulative_infection_fraction,
        no_control.instantaneous_rt,
    )
    return controlled_rows + no_control_rows


def run_example() -> dict[str, Any]:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.FileHandler(LOG_ROOT / "withdrawal_example.log", encoding="utf-8"), logging.StreamHandler()],
        force=True,
    )
    started = time.perf_counter()
    trajectory = simulate_selected_trajectory(SETTINGS)
    no_control = simulate_no_control_trajectory(SETTINGS)
    rows = build_example_rows(trajectory, no_control)
    result_path = OUTPUT_ROOT / EXAMPLE_FILENAME
    write_csv(result_path, rows)
    withdrawal_index = trajectory.event.index("scheduled_control_withdrawal")
    peak_index = trajectory.event.index("second_wave_peak") if trajectory.second_wave_possible else None
    second_increment = trajectory.second_final_fraction - trajectory.cumulative_at_withdrawal_fraction
    metadata = {
        "schema_version": "4.0",
        "status": "complete",
        "study": SETTINGS.name,
        "artifact": "withdrawal_example",
        "scenarios": ["controlled_then_reopened", "no_control"],
        "scenario_rows": {
            "controlled_then_reopened": trajectory.time_days.size,
            "no_control": no_control.time_days.size,
        },
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": time.perf_counter() - started,
        "time_unit": "days",
        "mean_infectious_period_days": SETTINGS.mean_infectious_period_days,
        "mean_infectious_period_provenance": {
            "calibration": "match the continuous Weibull mean of the age_contact_scale_rebound removal survival",
            "reference_weibull_shape": 2.826,
            "reference_weibull_scale_days": 5.665,
            "mean_formula": "5.665 * Gamma(1 + 1 / 2.826)",
            "single_group_removal_distribution": "exponential with the matched mean; the Weibull shape is not used in this SIR ODE",
        },
        "removal_rate_per_day": 1.0 / SETTINGS.mean_infectious_period_days,
        "base_transmission_rate_per_day": SETTINGS.selected_r0 / SETTINGS.mean_infectious_period_days,
        "controlled_transmission_rate_per_day": SETTINGS.selected_r0 * (1.0 - SETTINGS.selected_control_strength) / SETTINGS.mean_infectious_period_days,
        "trajectory_sample_step_days": SETTINGS.trajectory_sample_step_days,
        "initial_infected_fraction": SETTINGS.initial_infected_fraction,
        "base_r0": SETTINGS.selected_r0,
        "control_strength": SETTINGS.selected_control_strength,
        "controlled_r0": SETTINGS.selected_r0 * (1.0 - SETTINGS.selected_control_strength),
        "withdrawal_time_days": trajectory.withdrawal_time_days,
        "cumulative_at_withdrawal_fraction": trajectory.cumulative_at_withdrawal_fraction,
        "infectious_at_withdrawal_fraction": float(trajectory.infectious_fraction[withdrawal_index]),
        "continued_control_final_fraction": trajectory.continued_control_final_fraction,
        "reopened_terminal_infected_fraction": SETTINGS.reopened_terminal_infected_fraction,
        "reopened_rt_at_withdrawal": trajectory.reopened_rt_at_withdrawal,
        "second_wave_possible": trajectory.second_wave_possible,
        "second_wave_peak_time_days": trajectory.peak_time_days,
        "second_wave_peak_infectious_fraction": None if peak_index is None else float(trajectory.infectious_fraction[peak_index]),
        "second_final_fraction": trajectory.second_final_fraction,
        "second_final_time_days": trajectory.final_time_days,
        "second_increment_fraction": second_increment,
        "no_control_peak_time_days": no_control.peak_time_days,
        "no_control_peak_infectious_fraction": float(no_control.infectious_fraction[no_control.event.index("no_control_peak")]),
        "no_control_final_time_days": no_control.final_time_days,
        "no_control_final_fraction": no_control.final_fraction,
        "final_fraction_avoided_by_controlled_then_reopened": no_control.final_fraction - trajectory.second_final_fraction,
        "strict_zero_warning": "with I exactly zero and no importation, deterministic SIR cannot restart",
        "code_sha256": code_sha256(),
        "runtime": runtime_record(),
        "result": artifact_receipt(result_path, len(rows)),
    }
    write_json(OUTPUT_ROOT / EXAMPLE_METADATA_FILENAME, metadata)
    logging.info(
        "wrote %d time-series rows (%d controlled-then-reopened, %d no-control); withdrawal_time_days=%.1f; second_wave_possible=%s",
        len(rows),
        trajectory.time_days.size,
        no_control.time_days.size,
        trajectory.withdrawal_time_days,
        trajectory.second_wave_possible,
    )
    return metadata


def main() -> int:
    metadata = run_example()
    print(f"{metadata['result']['path']} ({metadata['result']['rows']} rows)")
    print((OUTPUT_ROOT / EXAMPLE_METADATA_FILENAME).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["build_example_rows", "run_example"]
