"""Focused contracts for the split single-group control-withdrawal experiment."""

from __future__ import annotations

import ast
import csv
from dataclasses import replace
from math import gamma
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np
import pytest
from scipy.optimize import brentq

from experiments.single_group_rebound_dynamics.artifacts import EXAMPLE_FILENAME, EXAMPLE_METADATA_FILENAME, EXAMPLE_VALIDATION_FILENAME, GRID_FILENAME, GRID_METADATA_FILENAME, GRID_VALIDATION_FILENAME, LOG_ROOT, OUTPUT_ROOT, artifact_receipt, write_csv, write_json
from experiments.single_group_rebound_dynamics import run_withdrawal_example as withdrawal_runner
from experiments.single_group_rebound_dynamics.model import SETTINGS, critical_control_strength_for_rebound, simulate_no_control_trajectory, simulate_selected_trajectory, two_phase_final_states
from experiments.single_group_rebound_dynamics.run_grid import build_grid_rows
from experiments.single_group_rebound_dynamics.run_withdrawal_example import build_example_rows
from experiments.single_group_rebound_dynamics.validation import validate_example


PROJECT_ROOT = Path(__file__).resolve().parents[2]
GRID_RUNNER = PROJECT_ROOT / "experiments" / "single_group_rebound_dynamics" / "run_grid.py"
EXAMPLE_RUNNER = PROJECT_ROOT / "experiments" / "single_group_rebound_dynamics" / "run_withdrawal_example.py"
ARTIFACTS_MODULE = PROJECT_ROOT / "experiments" / "single_group_rebound_dynamics" / "artifacts.py"
VALIDATION_MODULE = PROJECT_ROOT / "experiments" / "single_group_rebound_dynamics" / "validation.py"
GRID_PLOTTER = PROJECT_ROOT / "analysis_pipeline" / "scripts" / "plot_single_group_final_state_grid.py"
EXAMPLE_PLOTTER = PROJECT_ROOT / "analysis_pipeline" / "scripts" / "plot_single_group_withdrawal_example.py"


@pytest.fixture(scope="module")
def trajectories():
    return simulate_selected_trajectory(), simulate_no_control_trajectory()


@pytest.fixture
def example_artifact(tmp_path, monkeypatch, trajectories):
    trajectory, no_control = trajectories
    monkeypatch.setattr(withdrawal_runner, "OUTPUT_ROOT", tmp_path)
    monkeypatch.setattr(withdrawal_runner, "LOG_ROOT", MagicMock())
    monkeypatch.setattr(withdrawal_runner, "simulate_selected_trajectory", lambda _settings: trajectory)
    monkeypatch.setattr(withdrawal_runner, "simulate_no_control_trajectory", lambda _settings: no_control)
    monkeypatch.setattr(withdrawal_runner.logging, "FileHandler", lambda *_args, **_kwargs: withdrawal_runner.logging.NullHandler())
    monkeypatch.setattr(withdrawal_runner.logging, "basicConfig", lambda **_kwargs: None)
    return tmp_path, withdrawal_runner.run_example()


def _source_names(path: Path) -> tuple[set[str], set[str], str]:
    source = path.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(path))
    modules: set[str] = set()
    imported_names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            modules.add(node.module or "")
            imported_names.update(alias.name for alias in node.names)
    return modules, imported_names, source


def _literal_dict_keys(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    return {
        key.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Dict)
        for key in node.keys
        if isinstance(key, ast.Constant) and isinstance(key.value, str)
    }


def test_grid_contains_the_requested_101_by_101_coordinates_in_stable_order():
    rows = build_grid_rows()

    assert not hasattr(SETTINGS, "version")
    assert SETTINGS.r0_values.size == SETTINGS.control_values.size == 101
    np.testing.assert_allclose(SETTINGS.r0_values, np.linspace(1.0, 11.0, 101), rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(SETTINGS.control_values, np.linspace(0.0, 1.0, 101), rtol=0.0, atol=1e-14)
    assert len(rows) == 101 * 101
    assert (rows[0]["r0_index"], rows[0]["control_index"], rows[0]["base_r0"], rows[0]["control_strength"]) == (0, 0, 1.0, 0.0)
    assert (rows[-1]["r0_index"], rows[-1]["control_index"], rows[-1]["base_r0"], rows[-1]["control_strength"]) == (100, 100, 11.0, 1.0)

    for row in rows:
        assert row["controlled_r0"] == pytest.approx(row["base_r0"] * (1.0 - row["control_strength"]), abs=1e-14)
        assert SETTINGS.initial_infected_fraction - 1e-12 <= row["first_final_fraction"] <= 1.0 + 1e-12
        assert row["first_final_fraction"] <= row["second_final_fraction"] + 1e-12
        assert row["second_final_fraction"] <= 1.0 + 1e-12
        assert row["second_increment_fraction"] == pytest.approx(row["second_final_fraction"] - row["first_final_fraction"], abs=1e-14)


def test_selected_grid_coordinate_has_the_expected_asymptotic_final_states():
    result = two_phase_final_states(2.0, 0.4)

    assert SETTINGS.selected_r0 == pytest.approx(2.0)
    assert SETTINGS.selected_control_strength == pytest.approx(0.4)
    assert result.controlled_r0 == pytest.approx(1.2, abs=1e-15)
    assert result.first_final_fraction == pytest.approx(0.3212485178525832, rel=1e-11, abs=1e-13)
    assert result.second_final_fraction == pytest.approx(0.6442205818271690, rel=1e-11, abs=1e-13)
    assert result.second_increment_fraction == pytest.approx(0.3229720639745858, rel=1e-11, abs=1e-13)
    assert result.reopened_rt_at_first_final == pytest.approx(1.3575029642948335, rel=1e-11, abs=1e-13)
    assert result.second_increment_fraction > 0.0
    assert result.second_wave_possible is True


def test_r0_2_rebound_threshold_is_30_8854822_percent_control():
    threshold = critical_control_strength_for_rebound(2.0)

    assert threshold == pytest.approx(0.3088548221107277, rel=1e-12, abs=1e-14)
    assert two_phase_final_states(2.0, 0.3).second_wave_possible is False
    assert two_phase_final_states(2.0, 0.4).second_wave_possible is True


def test_control_boundaries_have_the_expected_phase_meaning():
    no_control = two_phase_final_states(2.0, 0.0)
    complete_control = two_phase_final_states(2.0, 1.0)

    assert no_control.controlled_r0 == pytest.approx(2.0)
    assert no_control.second_final_fraction == pytest.approx(no_control.first_final_fraction, abs=1e-11)
    assert no_control.second_increment_fraction == pytest.approx(0.0, abs=1e-11)

    assert complete_control.controlled_r0 == pytest.approx(0.0)
    assert complete_control.first_final_fraction == pytest.approx(SETTINGS.initial_infected_fraction, abs=1e-12)
    assert complete_control.second_final_fraction > complete_control.first_final_fraction
    assert complete_control.second_wave_possible is True


def test_selected_trajectory_withdraws_at_day_300_then_grows_to_a_second_peak_and_final(trajectories):
    trajectory, no_control = trajectories
    time = trajectory.time_days
    susceptible = trajectory.susceptible_fraction
    infectious = trajectory.infectious_fraction
    removed = trajectory.removed_fraction
    cumulative = trajectory.cumulative_infection_fraction
    named_events = [(index, event) for index, event in enumerate(trajectory.event) if event]
    event_indices = {event: index for index, event in named_events}

    assert [event for _index, event in named_events] == [
        "first_phase_start",
        "scheduled_control_withdrawal",
        "reopened_with_residual_infection",
        "second_wave_peak",
        "operational_second_final",
    ]
    assert trajectory.second_wave_possible is True
    assert SETTINGS.mean_infectious_period_days == pytest.approx(5.665 * gamma(1.0 + 1.0 / 2.826), abs=1e-14)
    assert SETTINGS.mean_infectious_period_days == pytest.approx(5.046195405173067, abs=1e-14)
    assert SETTINGS.trajectory_sample_step_days == 0.5
    assert trajectory.peak_time_days is not None
    for old_name in ("time_in_mean_infectious_periods", "phase_time", "withdrawal_time", "peak_time", "final_time"):
        assert not hasattr(trajectory, old_name)
    np.testing.assert_allclose(susceptible + infectious + removed, 1.0, rtol=0.0, atol=2e-12)
    np.testing.assert_allclose(cumulative, infectious + removed, rtol=0.0, atol=2e-12)
    np.testing.assert_allclose(cumulative, 1.0 - susceptible, rtol=0.0, atol=2e-12)
    assert np.all(np.diff(time) >= 0.0)
    assert np.all(np.diff(cumulative) >= -2e-12)

    withdrawal_index = event_indices["scheduled_control_withdrawal"]
    reopened_index = event_indices["reopened_with_residual_infection"]
    peak_index = event_indices["second_wave_peak"]
    second_final_index = event_indices["operational_second_final"]
    assert reopened_index == withdrawal_index + 1
    assert time[withdrawal_index] == 300.0
    assert trajectory.withdrawal_time_days == 300.0
    assert time[withdrawal_index] == pytest.approx(time[reopened_index], abs=1e-12)
    assert trajectory.phase_time_days[reopened_index] == pytest.approx(0.0, abs=1e-12)
    np.testing.assert_allclose(time[:reopened_index], np.arange(0.0, 300.5, 0.5), rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(trajectory.phase_time_days[reopened_index:], time[reopened_index:] - 300.0, rtol=0.0, atol=1e-12)
    assert time[reopened_index] < time[peak_index] < time[second_final_index]
    assert trajectory.peak_time_days == pytest.approx(time[peak_index], abs=1e-12)
    assert trajectory.final_time_days == pytest.approx(time[second_final_index], abs=1e-12)
    assert trajectory.phase[withdrawal_index] == "controlled"
    assert trajectory.phase[reopened_index] == "reopened"
    assert trajectory.control_strength[withdrawal_index] == pytest.approx(0.4)
    assert trajectory.control_strength[reopened_index] == pytest.approx(0.0)
    assert trajectory.active_reproduction_number[withdrawal_index] == pytest.approx(1.2)
    assert trajectory.active_reproduction_number[reopened_index] == pytest.approx(2.0)

    second_threshold = SETTINGS.reopened_terminal_infected_fraction
    np.testing.assert_allclose(
        [susceptible[reopened_index], infectious[reopened_index], removed[reopened_index]],
        [susceptible[withdrawal_index], infectious[withdrawal_index], removed[withdrawal_index]],
        rtol=0.0,
        atol=2e-14,
    )
    assert trajectory.cumulative_at_withdrawal_fraction == pytest.approx(cumulative[withdrawal_index], abs=1e-14)
    assert trajectory.continued_control_final_fraction == pytest.approx(0.3212485178525832, rel=1e-11, abs=1e-13)
    assert trajectory.continued_control_final_fraction > trajectory.cumulative_at_withdrawal_fraction
    assert trajectory.reopened_rt_at_withdrawal == pytest.approx(SETTINGS.selected_r0 * susceptible[withdrawal_index], abs=1e-13)
    assert trajectory.instantaneous_rt[reopened_index] == pytest.approx(trajectory.reopened_rt_at_withdrawal, abs=1e-13)
    assert trajectory.reopened_rt_at_withdrawal > 1.0

    assert infectious[second_final_index] == pytest.approx(second_threshold, rel=1e-6, abs=1e-14)
    assert np.all(np.diff(infectious[reopened_index : peak_index + 1]) >= -1e-13)
    assert np.all(np.diff(infectious[peak_index:]) <= 1e-13)
    assert infectious[peak_index] == pytest.approx(np.max(infectious[reopened_index:]), abs=1e-13)
    assert susceptible[peak_index] == pytest.approx(1.0 / SETTINGS.selected_r0, abs=2e-10)
    controlled_invariant = np.log(susceptible[withdrawal_index] / susceptible[0]) + 1.2 * removed[withdrawal_index]
    assert controlled_invariant == pytest.approx(0.0, abs=2e-11)
    expected_terminal_susceptible = brentq(
        lambda terminal_susceptible: np.log(terminal_susceptible / susceptible[withdrawal_index])
        + SETTINGS.selected_r0 * (1.0 - terminal_susceptible - second_threshold - removed[withdrawal_index]),
        1e-12,
        1.0 / SETTINGS.selected_r0,
        xtol=1e-14,
    )
    assert trajectory.second_final_fraction == pytest.approx(1.0 - expected_terminal_susceptible, abs=2e-11)
    asymptotic = two_phase_final_states(SETTINGS.selected_r0, SETTINGS.selected_control_strength)
    assert asymptotic.second_final_fraction < trajectory.second_final_fraction < no_control.final_fraction
    assert cumulative[second_final_index] == pytest.approx(trajectory.second_final_fraction, abs=1e-14)
    invariant_at_withdrawal = np.log(susceptible[withdrawal_index]) + SETTINGS.selected_r0 * removed[withdrawal_index]
    invariant_at_second_final = np.log(susceptible[second_final_index]) + SETTINGS.selected_r0 * removed[second_final_index]
    assert invariant_at_second_final == pytest.approx(invariant_at_withdrawal, abs=2e-11)



def test_no_control_trajectory_has_the_matching_parameters_peak_final_and_mass_balance(trajectories):
    _trajectory, no_control = trajectories
    time = no_control.time_days
    susceptible = no_control.susceptible_fraction
    infectious = no_control.infectious_fraction
    removed = no_control.removed_fraction
    cumulative = no_control.cumulative_infection_fraction
    named_events = [(index, event) for index, event in enumerate(no_control.event) if event]
    event_indices = {event: index for index, event in named_events}

    for old_name in ("time_in_mean_infectious_periods", "peak_time", "final_time"):
        assert not hasattr(no_control, old_name)
    assert [event for _index, event in named_events] == ["no_control_start", "no_control_peak", "no_control_final"]
    np.testing.assert_allclose(susceptible + infectious + removed, 1.0, rtol=0.0, atol=2e-12)
    np.testing.assert_allclose(cumulative, infectious + removed, rtol=0.0, atol=2e-12)
    np.testing.assert_allclose(cumulative, 1.0 - susceptible, rtol=0.0, atol=2e-12)
    np.testing.assert_allclose(no_control.instantaneous_rt, SETTINGS.selected_r0 * susceptible, rtol=0.0, atol=1e-13)
    assert np.all(np.diff(time) > 0.0)
    assert np.all(np.diff(time) <= SETTINGS.trajectory_sample_step_days + 1e-12)
    assert np.all(np.diff(cumulative) >= -2e-12)

    peak_index = event_indices["no_control_peak"]
    final_index = event_indices["no_control_final"]
    assert np.all(np.diff(infectious[: peak_index + 1]) >= -1e-13)
    assert np.all(np.diff(infectious[peak_index:]) <= 1e-13)
    assert susceptible[peak_index] == pytest.approx(0.5, abs=2e-12)
    assert cumulative[peak_index] == pytest.approx(0.5, abs=2e-12)
    assert time[peak_index] == pytest.approx(6.0532655812280085 * SETTINGS.mean_infectious_period_days, rel=1e-10, abs=1e-10)
    assert no_control.peak_time_days == pytest.approx(time[peak_index], abs=1e-14)
    assert infectious[peak_index] == pytest.approx(0.15442741105536417, rel=1e-10, abs=1e-12)
    assert time[final_index] == pytest.approx(43.32727115018071 * SETTINGS.mean_infectious_period_days, rel=1e-10, abs=1e-9)
    assert no_control.final_time_days == pytest.approx(time[final_index], abs=1e-14)
    assert infectious[final_index] == pytest.approx(SETTINGS.reopened_terminal_infected_fraction, rel=1e-6, abs=1e-14)
    assert cumulative[final_index] == pytest.approx(0.7974954428249343, rel=1e-10, abs=1e-12)
    assert no_control.final_fraction == pytest.approx(cumulative[final_index], abs=1e-14)


@pytest.mark.parametrize("scenario_index,simulator", [(0, simulate_selected_trajectory), (1, simulate_no_control_trajectory)])
def test_changing_the_day_scale_preserves_sir_states_and_scales_event_times(scenario_index, simulator, trajectories):
    day_trajectory = trajectories[scenario_index]
    mean_days = SETTINGS.mean_infectious_period_days
    normalized_settings = replace(
        SETTINGS,
        mean_infectious_period_days=1.0,
        withdrawal_time_days=SETTINGS.withdrawal_time_days / mean_days,
        trajectory_sample_step_days=SETTINGS.trajectory_sample_step_days / mean_days,
    )
    normalized_trajectory = simulator(normalized_settings)

    assert normalized_trajectory.event == day_trajectory.event
    np.testing.assert_allclose(day_trajectory.time_days, mean_days * normalized_trajectory.time_days, rtol=0.0, atol=2e-8)
    for field in ("susceptible_fraction", "infectious_fraction", "removed_fraction", "cumulative_infection_fraction"):
        np.testing.assert_allclose(getattr(day_trajectory, field), getattr(normalized_trajectory, field), rtol=0.0, atol=2e-11)
    assert day_trajectory.peak_time_days == pytest.approx(mean_days * normalized_trajectory.peak_time_days, abs=2e-8)
    assert day_trajectory.final_time_days == pytest.approx(mean_days * normalized_trajectory.final_time_days, abs=2e-8)
    if scenario_index == 0:
        assert normalized_trajectory.withdrawal_time_days == pytest.approx(300.0 / mean_days, abs=1e-12)
        assert normalized_trajectory.withdrawal_time_days != pytest.approx(60.0, abs=1e-3)


@pytest.mark.parametrize("simulator", [simulate_selected_trajectory, simulate_no_control_trajectory])
@pytest.mark.parametrize("mean_days", [0.0, -1.0, float("nan"), float("inf"), float("-inf")])
def test_simulators_reject_nonpositive_or_nonfinite_mean_infectious_period(simulator, mean_days):
    with pytest.raises(ValueError, match="mean_infectious_period_days"):
        simulator(replace(SETTINGS, mean_infectious_period_days=mean_days))


def test_withdrawal_example_rows_are_a_two_scenario_long_table_with_shared_day_columns(trajectories):
    trajectory, no_control = trajectories
    rows = build_example_rows(trajectory, no_control)
    controlled_rows = [row for row in rows if row["scenario"] == "controlled_then_reopened"]
    no_control_rows = [row for row in rows if row["scenario"] == "no_control"]

    assert len(controlled_rows) == trajectory.time_days.size
    assert len(no_control_rows) == no_control.time_days.size
    assert len(rows) == trajectory.time_days.size + no_control.time_days.size
    assert {row["scenario"] for row in rows} == {"controlled_then_reopened", "no_control"}
    expected_columns = {
        "scenario", "time_days", "phase_time_days", "phase", "event", "active_reproduction_number", "control_strength",
        "susceptible_fraction", "infectious_fraction", "removed_fraction", "cumulative_infection_fraction",
        "cumulative_infections_per_100k", "infectious_per_100k", "instantaneous_rt",
    }
    assert all(set(row) == expected_columns for row in rows)
    assert [row["event"] for row in controlled_rows if row["event"]] == [
        "first_phase_start",
        "scheduled_control_withdrawal",
        "reopened_with_residual_infection",
        "second_wave_peak",
        "operational_second_final",
    ]
    assert [row["event"] for row in no_control_rows if row["event"]] == ["no_control_start", "no_control_peak", "no_control_final"]

    for row in controlled_rows:
        expected_r0 = 1.2 if row["phase"] == "controlled" else 2.0
        expected_control = 0.4 if row["phase"] == "controlled" else 0.0
        assert row["active_reproduction_number"] == pytest.approx(expected_r0)
        assert row["control_strength"] == pytest.approx(expected_control)
    for row in no_control_rows:
        assert row["phase"] == "no_control"
        assert row["phase_time_days"] == pytest.approx(row["time_days"])
        assert row["active_reproduction_number"] == pytest.approx(2.0)
        assert row["control_strength"] == pytest.approx(0.0)
    for row in rows:
        assert row["susceptible_fraction"] + row["infectious_fraction"] + row["removed_fraction"] == pytest.approx(1.0, abs=2e-12)
        assert row["cumulative_infection_fraction"] == pytest.approx(row["infectious_fraction"] + row["removed_fraction"], abs=2e-12)
        assert row["cumulative_infections_per_100k"] == pytest.approx(100_000.0 * row["cumulative_infection_fraction"])
        assert row["infectious_per_100k"] == pytest.approx(100_000.0 * row["infectious_fraction"])


def test_withdrawal_runner_metadata_reports_physical_days_and_both_scenarios(example_artifact, trajectories):
    output_root, metadata = example_artifact
    trajectory, no_control = trajectories

    assert metadata["schema_version"] == "4.0"
    assert metadata["time_unit"] == "days"
    assert metadata["mean_infectious_period_days"] == SETTINGS.mean_infectious_period_days
    assert metadata["removal_rate_per_day"] == pytest.approx(1.0 / SETTINGS.mean_infectious_period_days, abs=1e-14)
    assert metadata["trajectory_sample_step_days"] == 0.5
    assert metadata["withdrawal_time_days"] == 300.0
    assert not any("mean_infectious_periods" in key for key in metadata)
    assert metadata["scenarios"] == ["controlled_then_reopened", "no_control"]
    assert metadata["scenario_rows"] == {"controlled_then_reopened": trajectory.time_days.size, "no_control": no_control.time_days.size}
    assert metadata["result"] == artifact_receipt(output_root / EXAMPLE_FILENAME, trajectory.time_days.size + no_control.time_days.size)
    assert metadata["second_wave_peak_time_days"] == pytest.approx(trajectory.peak_time_days, abs=1e-12)
    assert metadata["second_final_time_days"] == pytest.approx(trajectory.final_time_days, abs=1e-12)
    assert metadata["no_control_peak_time_days"] == pytest.approx(6.0532655812280085 * SETTINGS.mean_infectious_period_days, rel=1e-10, abs=1e-10)
    assert metadata["no_control_peak_infectious_fraction"] == pytest.approx(0.15442741105536417, rel=1e-10, abs=1e-12)
    assert metadata["no_control_final_time_days"] == pytest.approx(43.32727115018071 * SETTINGS.mean_infectious_period_days, rel=1e-10, abs=1e-9)
    assert metadata["no_control_final_fraction"] == pytest.approx(0.7974954428249343, rel=1e-10, abs=1e-12)
    assert metadata["final_fraction_avoided_by_controlled_then_reopened"] == pytest.approx(no_control.final_fraction - trajectory.second_final_fraction, abs=1e-12)


def test_example_validation_accepts_the_day_schema(example_artifact):
    output_root, _metadata = example_artifact
    validation = validate_example(output_root)

    assert validation["schema_version"] == "4.0"
    assert validation["status"] == "valid"
    assert validation["errors"] == []


@pytest.mark.parametrize(
    "field,value",
    [
        ("schema_version", "3.0"),
        ("time_unit", "one mean infectious period (gamma = 1)"),
        ("mean_infectious_period_days", 1.0),
        ("removal_rate_per_day", 1.0),
        ("withdrawal_time_days", 60.0),
    ],
)
def test_example_validation_rejects_legacy_or_inconsistent_time_metadata(example_artifact, field, value):
    output_root, metadata = example_artifact
    metadata[field] = value
    write_json(output_root / EXAMPLE_METADATA_FILENAME, metadata)

    validation = validate_example(output_root)

    assert validation["status"] == "invalid"
    assert validation["errors"]


@pytest.mark.parametrize("corruption", ["legacy_columns", "normalized_day_values", "normalized_no_control_values"])
def test_example_validation_rejects_normalized_times_with_a_current_result_receipt(example_artifact, corruption):
    output_root, metadata = example_artifact
    result_path = output_root / EXAMPLE_FILENAME
    with result_path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        if corruption == "legacy_columns":
            row["time_in_mean_infectious_periods"] = row.pop("time_days")
            row["phase_time"] = row.pop("phase_time_days")
        elif corruption == "normalized_day_values" or row["scenario"] == "no_control":
            row["time_days"] = float(row["time_days"]) / SETTINGS.mean_infectious_period_days
            row["phase_time_days"] = float(row["phase_time_days"]) / SETTINGS.mean_infectious_period_days
    if corruption == "normalized_no_control_values":
        metadata["no_control_peak_time_days"] /= SETTINGS.mean_infectious_period_days
        metadata["no_control_final_time_days"] /= SETTINGS.mean_infectious_period_days
    write_csv(result_path, rows)
    metadata["result"] = artifact_receipt(result_path, len(rows))
    write_json(output_root / EXAMPLE_METADATA_FILENAME, metadata)

    validation = validate_example(output_root)

    assert validation["status"] == "invalid"
    assert validation["errors"]
    assert not any("receipt" in error for error in validation["errors"])


def test_active_single_group_artifacts_and_metadata_are_unversioned():
    assert OUTPUT_ROOT == PROJECT_ROOT / "outputs" / "single_group_rebound_dynamics"
    assert LOG_ROOT == PROJECT_ROOT / "logs" / "single_group_rebound_dynamics"
    assert GRID_FILENAME == "final_state_grid.csv"
    assert GRID_METADATA_FILENAME == "final_state_grid_metadata.json"
    assert GRID_VALIDATION_FILENAME == "final_state_grid_validation.json"
    assert EXAMPLE_FILENAME == "withdrawal_example.csv"
    assert EXAMPLE_METADATA_FILENAME == "withdrawal_example_metadata.json"
    assert EXAMPLE_VALIDATION_FILENAME == "withdrawal_example_validation.json"
    assert "SETTINGS.version" not in ARTIFACTS_MODULE.read_text(encoding="utf-8")
    for path in (GRID_RUNNER, EXAMPLE_RUNNER, VALIDATION_MODULE):
        assert "version" not in _literal_dict_keys(path)


def test_grid_and_example_runners_have_separate_responsibilities():
    grid_modules, grid_names, grid_source = _source_names(GRID_RUNNER)
    example_modules, example_names, example_source = _source_names(EXAMPLE_RUNNER)

    assert not any(module.endswith("run_withdrawal_example") for module in grid_modules)
    assert not any(module.endswith("run_grid") for module in example_modules)
    assert {"EXAMPLE_FILENAME", "EXAMPLE_METADATA_FILENAME", "simulate_selected_trajectory", "simulate_no_control_trajectory", "build_example_rows"}.isdisjoint(grid_names)
    assert {"GRID_FILENAME", "GRID_METADATA_FILENAME", "build_grid_rows"}.isdisjoint(example_names)
    assert "final_state_grid" in grid_source
    assert "withdrawal_example" not in grid_source
    assert "withdrawal_example" in example_source
    assert "final_state_grid" not in example_source


@pytest.mark.parametrize(
    ("plotter", "result_filename", "metadata_filename", "validation_filename", "figure_filename"),
    [
        (GRID_PLOTTER, "final_state_grid.csv", "final_state_grid_metadata.json", "final_state_grid_validation.json", "single_group_final_state_grid.png"),
        (EXAMPLE_PLOTTER, "withdrawal_example.csv", "withdrawal_example_metadata.json", "withdrawal_example_validation.json", "single_group_withdrawal_example.png"),
    ],
)
def test_plotters_read_unversioned_validated_results_without_importing_experiment_code(plotter: Path, result_filename: str, metadata_filename: str, validation_filename: str, figure_filename: str):
    modules, imported_names, source = _source_names(plotter)

    assert not any(module == "experiments" or module.startswith("experiments.") for module in modules)
    assert {"SETTINGS", "two_phase_final_states", "simulate_selected_trajectory", "simulate_no_control_trajectory", "build_grid_rows", "build_example_rows", "run_grid", "run_example"}.isdisjoint(imported_names)
    assert "pd.read_csv" in source
    assert result_filename in source
    assert metadata_filename in source
    assert validation_filename in source
    assert figure_filename in source
    assert 'RESULT_ROOT = PROJECT_ROOT / "outputs" / "single_group_rebound_dynamics"\n' in source
    assert 'metadata.get("version")' not in source
    if plotter == EXAMPLE_PLOTTER:
        assert 'data["scenario"]' in source
        assert '"controlled_then_reopened"' in source
        assert '"no_control"' in source
