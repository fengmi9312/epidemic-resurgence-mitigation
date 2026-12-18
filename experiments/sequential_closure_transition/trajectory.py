"""Scheduled vaccination and closure trajectories for an accepted R0=2 cell."""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import os
from pathlib import Path
import time
from types import SimpleNamespace
from uuid import uuid4

import numpy as np

from experiments.closure_equal_settings.workflow import ROOT, checked, record
from experiments.screening_transition_examples.scheduled_dynamics import CohortState, advance_segment, initial_state
from src.age_region_closure import expand_nonhome_closure


EXAMPLE_INITIAL_INDEX = 60
EXAMPLE_BUDGET_INDEX = 10
VACCINATION_START = 300
SEED_DAY = 400
TRANSITION_WITHDRAWAL = 800
OBSERVATION_END = 1000
SEED_FRACTION = 10 / 100_000
SAMPLE_DAYS = 0.5
OBJECTIVES = ("cumulative_infections", "deaths")
PATHWAYS = {
    "direct_withdrawal": {"initial_closure": (0, VACCINATION_START), "withdrawn_before_seed": (VACCINATION_START, SEED_DAY),
                          "post_withdrawal": (SEED_DAY, OBSERVATION_END)},
    "vaccination_only": {"initial_closure": (0, VACCINATION_START), "vaccination": (VACCINATION_START, SEED_DAY),
                         "post_withdrawal": (SEED_DAY, OBSERVATION_END)},
    "vaccination_transitional_closure": {"initial_closure": (0, VACCINATION_START), "vaccination": (VACCINATION_START, SEED_DAY),
                                         "transitional_closure": (SEED_DAY, TRANSITION_WITHDRAWAL),
                                         "post_withdrawal": (TRANSITION_WITHDRAWAL, OBSERVATION_END)},
}
WITHDRAWAL = dict(zip(PATHWAYS, (VACCINATION_START, SEED_DAY, TRANSITION_WITHDRAWAL), strict=True))
TERMINAL_FIELDS = dict(zip(PATHWAYS, ("direct_withdrawal_final", "vaccine_only_final", "sequential_final"), strict=True))
COLUMNS = ("objective", "strategy", "phase", "time_days", "cumulative_infections_percent", "natural_removal_deaths_per_100000")
STATE_FIELDS = ("susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage")
TRAJECTORIES_FILE = "trajectories.csv.gz"
METADATA_FILE = "trajectory_metadata.json"


def _output_dir(path):
    path = checked(Path(path))
    if not path.is_relative_to(ROOT / "outputs" / "sequential_closure_transition") or not path.is_dir():
        raise ValueError("closure trajectories require their own result directory")
    return path


def _vector(value, size, field):
    values = np.asarray(value, dtype=float)
    if values.shape != (size,) or not np.isfinite(values).all() or np.any((values < 0) | (values > 1)):
        raise ValueError(f"{field} requires {size} finite fractions in [0,1]")
    return values


def _advance_closure_segment(state, model, closure, schedule, end_day, *, doses=None, efficacy):
    # Reuse the same renewal integrator at zero screening. A closure switch
    # changes contact transmission only, so all infection cohorts persist.
    closed_contacts = SimpleNamespace(
        transmission_matrix=model.transmission_matrix_for(expand_nonhome_closure(closure)),
        screening_unit_survival=np.ones_like(model.infectiousness_kernel),
        removal_survival=model.removal_survival,
        infectiousness_kernel=model.infectiousness_kernel,
    )
    end, arrays, diagnostics = advance_segment(
        state, closed_contacts, np.zeros(4), schedule, duration_days=end_day - state.time_days,
        additional_coverage=doses, efficacy=efficacy,
    )
    if diagnostics["status"] != "prescribed_duration" or end.time_days != end_day:
        raise ValueError("closure phase stopped outside its observation schedule")
    return end, arrays


def _seed(state, weights):
    """Introduce the matched exposure in proportion to remaining susceptibility."""
    susceptible = 1 - state.cumulative - state.protected
    available = float(weights @ susceptible)
    if state.time_days != SEED_DAY or not np.isfinite(available) or available <= SEED_FRACTION or np.any(susceptible < -1e-12):
        raise ValueError("the day-400 introduction requires sufficient susceptibility")
    added = SEED_FRACTION * np.maximum(susceptible, 0) / (weights @ np.maximum(susceptible, 0))
    np.testing.assert_allclose(weights @ added, SEED_FRACTION, atol=1e-18, rtol=0)
    incoming = state.incoming.copy()
    incoming[0] += added
    return CohortState(state.time_days, state.cumulative + added, state.protected.copy(), state.coverage.copy(), incoming), added


def _validate_phases(phases, windows, coverage, efficacy, added):
    if tuple(phases) != tuple(windows):
        raise ValueError("trajectory phases differ from the prescribed order")
    previous = None
    for phase, arrays in phases.items():
        start, end = windows[phase]
        expected_days = np.arange(start, end + SAMPLE_DAYS, SAMPLE_DAYS)
        np.testing.assert_array_equal(arrays["time_days"], expected_days)
        if any(not np.isfinite(arrays[field]).all() or np.any(arrays[field] < -1e-12) for field in STATE_FIELDS):
            raise ValueError("nonfinite or negative trajectory mass")
        np.testing.assert_allclose(arrays["susceptible"] + arrays["infectious"] + arrays["removed"] + arrays["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["cumulative"], arrays["infectious"] + arrays["removed"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["protected"], efficacy * arrays["vaccination_coverage"], atol=1e-12, rtol=0)
        if any(np.any(np.diff(arrays[field], axis=0) < -1e-12) for field in ("cumulative", "removed", "protected", "vaccination_coverage")):
            raise ValueError("trajectory shows decreasing cumulative mass")
        if phase == "vaccination":
            prescribed = ((expected_days - VACCINATION_START) / (SEED_DAY - VACCINATION_START))[:, None] * coverage
        else:
            prescribed = np.broadcast_to(coverage if start >= SEED_DAY else np.zeros_like(coverage), arrays["vaccination_coverage"].shape)
        np.testing.assert_allclose(arrays["vaccination_coverage"], prescribed, atol=1e-15, rtol=0)
        if previous is not None:
            changes = {"susceptible": -added, "infectious": added, "cumulative": added} if start == SEED_DAY else {}
            for field in STATE_FIELDS:
                np.testing.assert_allclose(arrays[field][0], previous[field][-1] + changes.get(field, 0), atol=1e-12, rtol=0)
        previous = arrays


def _trajectory_case(settings, context, row):
    source_vmin = float(row["vmin"])
    if (row["initial_index"], row["budget_index"]) != (EXAMPLE_INITIAL_INDEX, EXAMPLE_BUDGET_INDEX) or not (EXAMPLE_BUDGET_INDEX / 100 < source_vmin <= 1):
        raise ValueError("the closure trajectory cell must be at U=60%, B=10% and require a transition")
    initial, coverage, transition = (_vector(row[key], n, key) for key, n in (("initial_closure", 3), ("vaccine_coverage", 8), ("transitional_closure", 3)))
    weights = context.population_weights
    closure_weights = context.resource_weights
    np.testing.assert_allclose(closure_weights @ initial, EXAMPLE_INITIAL_INDEX / 100, atol=1e-9, rtol=0)
    np.testing.assert_allclose(weights @ coverage, EXAMPLE_BUDGET_INDEX / 100, atol=1e-9, rtol=0)
    if not np.any(transition > 0):
        raise ValueError("the selected comparison cell must have nonzero transitional closure")
    efficacy = settings.vaccination.efficacy
    schedule = {"time_step_days": settings.model.time_step_days, "sample_days": SAMPLE_DAYS, "terminal_window_days": 50}
    model = context.model
    empty_closure = np.zeros_like(initial)
    start = initial_state(model, settings.model.initial_infection)

    def advance(state, closure, end_day, doses=None):
        return _advance_closure_segment(state, model, closure, schedule, end_day, doses=doses, efficacy=efficacy)

    switch, first = advance(start, initial, VACCINATION_START)
    vaccinated, rollout = advance(switch, initial, SEED_DAY, coverage)
    open_at_seed, reopened_early = advance(switch, empty_closure, SEED_DAY)
    seeded_direct, direct_seed = _seed(open_at_seed, weights)
    seeded_vaccinated, vaccinated_seed = _seed(vaccinated, weights)
    _, direct = advance(seeded_direct, empty_closure, OBSERVATION_END)
    _, vaccine_only = advance(seeded_vaccinated, empty_closure, OBSERVATION_END)
    withdrawal, transition_arrays = advance(seeded_vaccinated, transition, TRANSITION_WITHDRAWAL)
    _, eventual = advance(withdrawal, empty_closure, OBSERVATION_END)
    trajectories = {
        "direct_withdrawal": {"initial_closure": first, "withdrawn_before_seed": reopened_early, "post_withdrawal": direct},
        "vaccination_only": {"initial_closure": first, "vaccination": rollout, "post_withdrawal": vaccine_only},
        "vaccination_transitional_closure": {"initial_closure": first, "vaccination": rollout, "transitional_closure": transition_arrays,
                                             "post_withdrawal": eventual},
    }
    objective = row["objective"]
    case = {"initial_closure": initial.tolist(), "vaccination_coverage": coverage.tolist(), "transitional_closure": transition.tolist(),
            "vmin": source_vmin, "cohort_histories_preserved": True, "strategies": {}}
    values = []
    for strategy, phases in trajectories.items():
        direct_strategy = strategy == "direct_withdrawal"
        added = direct_seed if direct_strategy else vaccinated_seed
        _validate_phases(phases, PATHWAYS[strategy], np.zeros_like(coverage) if direct_strategy else coverage, efficacy, added)
        expected = float(row[TERMINAL_FIELDS[strategy]])
        if not math.isfinite(expected) or not 0 <= expected <= 1:
            raise ValueError("the source heatmap outcome must be a finite normalized objective")
        for phase, arrays in phases.items():
            infections = 100 * (arrays["cumulative"] @ weights)
            deaths = 100_000 * (arrays["removed"] @ (weights * context.ifr))
            values.extend((objective, strategy, phase, day, infections_i, deaths_i)
                          for day, infections_i, deaths_i in zip(arrays["time_days"], infections, deaths, strict=True))
        observed = float(infections[-1] / 100 if objective == "cumulative_infections" else deaths[-1] / 100_000)
        case["strategies"][strategy] = {"withdrawal_day": WITHDRAWAL[strategy], "added_population_fraction_by_age": added.tolist(),
                                        "observation_endpoint_normalized": observed, "heatmap_terminal_normalized": expected,
                                        "observation_minus_heatmap": observed - expected}
    return case, values


def _publish(path, payload):
    """Publish a fully synchronized artifact without replacing an existing one."""
    temporary = checked(path.with_name(f".{path.name}.{uuid4().hex}.tmp"))
    try:
        with temporary.open("xb") as stream:
            if stream.write(payload) != len(payload):
                raise OSError("short trajectory artifact write")
            stream.flush()
            os.fsync(stream.fileno())
        if os.name == "nt":
            os.rename(checked(temporary), checked(path))
        else:
            os.link(checked(temporary), checked(path))
    finally:
        if temporary.exists():
            checked(temporary).unlink()


def write_trajectories(settings, context, rows, output_dir):
    """Compute, check and publish exact comparisons for the two accepted cells."""
    directory = _output_dir(output_dir)
    cells = tuple(rows)
    if len(cells) != len(OBJECTIVES) or {row["objective"] for row in cells} != set(OBJECTIVES) or context.target_r0 != 2:
        raise ValueError("two accepted R0=2 objective cells are required")
    path = checked(directory / TRAJECTORIES_FILE)
    metadata_path = checked(directory / METADATA_FILE)
    if metadata_path.exists():
        return validate_trajectories(directory, cells)
    started, cpu_started = time.perf_counter(), time.process_time()
    cases, values = {}, []
    for row in cells:
        case, curve = _trajectory_case(settings, context, row)
        cases[row["objective"]] = case
        values.extend(curve)
    if path.exists():
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            actual = list(csv.reader(stream))
        if tuple(actual[0]) != COLUMNS or actual[1:] != [[str(value) for value in row] for row in values]:
            raise ValueError("the previously published trajectory samples differ")
    else:
        with io.StringIO(newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(COLUMNS)
            writer.writerows(values)
            payload = gzip.compress(stream.getvalue().encode("utf-8"), mtime=0)
        _publish(path, payload)
    metadata = {
        "status": "valid", "error_count": 0, "r0": 2, "initial_intensity": EXAMPLE_INITIAL_INDEX / 100,
        "vaccine_budget": EXAMPLE_BUDGET_INDEX / 100, "seed_day": SEED_DAY, "seed_per_100_000": 10,
        "vaccination_start_day": VACCINATION_START, "vaccination_days": SEED_DAY - VACCINATION_START,
        "transitional_closure_start_day": SEED_DAY, "observation_end_day": OBSERVATION_END,
        "endpoint_is_terminal_state": False, "time_step_days": settings.model.time_step_days, "sample_days": SAMPLE_DAYS,
        "setting_labels": list(context.mixing.setting_names[1:]), "age_labels": list(context.mixing.age_labels),
        "population_weights": context.population_weights.tolist(), "setting_weights": context.resource_weights.tolist(),
        "efficacy": settings.vaccination.efficacy, "cases": cases, "trajectories": record(path),
        "elapsed_seconds": time.perf_counter() - started, "cpu_seconds": time.process_time() - cpu_started,
    }
    _publish(metadata_path, (json.dumps(metadata, allow_nan=False, indent=2) + "\n").encode("utf-8"))
    return validate_trajectories(directory, cells)


def validate_trajectories(output_dir, rows=None):
    """Independently check persisted curves, timing, allocations, and provenance."""
    directory = _output_dir(output_dir)
    metadata_path = directory / METADATA_FILE
    metadata = json.loads(checked(metadata_path).read_text(encoding="utf-8"))
    path = directory / TRAJECTORIES_FILE
    if (metadata["status"], metadata["error_count"], metadata["r0"], metadata["initial_intensity"], metadata["vaccine_budget"],
        metadata["observation_end_day"], metadata["seed_day"], metadata["seed_per_100_000"], metadata["endpoint_is_terminal_state"]) != (
        "valid", 0, 2, EXAMPLE_INITIAL_INDEX / 100, EXAMPLE_BUDGET_INDEX / 100, OBSERVATION_END, SEED_DAY, 10, False
    ) or metadata["trajectories"] != record(path) or set(metadata["cases"]) != set(OBJECTIVES):
        raise ValueError("trajectory metadata or file digest differs")
    if len(metadata["age_labels"]) != 8 or metadata["setting_labels"] != ["school", "work", "other"]:
        raise ValueError("trajectory age and setting labels differ")
    weights = _vector(metadata["population_weights"], 8, "population_weights")
    closure_weights = _vector(metadata["setting_weights"], 3, "setting_weights")
    np.testing.assert_allclose((weights.sum(), closure_weights.sum()), 1, atol=1e-12, rtol=0)
    expected = {} if rows is None else {row["objective"]: row for row in rows}
    with gzip.open(checked(path), "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("trajectory CSV schema differs")
        curves = {}
        for row in reader:
            key = row["objective"], row["strategy"], row["phase"]
            curves.setdefault(key, []).append(tuple(float(row[field]) for field in COLUMNS[3:]))

    for objective, case in metadata["cases"].items():
        if set(case["strategies"]) != set(PATHWAYS) or not EXAMPLE_BUDGET_INDEX / 100 < case["vmin"] <= 1:
            raise ValueError("trajectory source cell or strategy set differs")
        allocations = (case["initial_closure"], case["vaccination_coverage"], case["transitional_closure"])
        initial, vaccine, transition = (_vector(array, n, field) for array, n, field in zip(allocations, (3, 8, 3), ("initial_closure", "vaccine_coverage", "transitional_closure"), strict=True))
        np.testing.assert_allclose((initial @ closure_weights, vaccine @ weights), (metadata["initial_intensity"], metadata["vaccine_budget"]), atol=1e-9, rtol=0)
        if not np.any(transition > 0):
            raise ValueError("the example has no transitional closure")
        if expected:
            for stored, field in zip(allocations, ("initial_closure", "vaccine_coverage", "transitional_closure"), strict=True):
                np.testing.assert_array_equal(stored, expected[objective][field])

        shared = {}
        for strategy, phases in PATHWAYS.items():
            case_strategy = case["strategies"][strategy]
            if case_strategy["withdrawal_day"] != WITHDRAWAL[strategy]:
                raise ValueError("the closure withdrawal day differs")
            np.testing.assert_allclose(weights @ _vector(case_strategy["added_population_fraction_by_age"], 8, "added infections"), SEED_FRACTION, atol=1e-18, rtol=0)
            previous = None
            for phase, (start, end) in phases.items():
                values = np.asarray(curves.pop((objective, strategy, phase)))
                np.testing.assert_array_equal(values[:, 0], np.arange(start, end + SAMPLE_DAYS, SAMPLE_DAYS))
                if not np.isfinite(values).all() or np.any(values[:, 1:] < -1e-10) or np.any(np.diff(values[:, 1:], axis=0) < -1e-10):
                    raise ValueError("trajectory values are nonfinite, negative, or decreasing")
                if previous is not None:
                    introduction = 100 * SEED_FRACTION if start == SEED_DAY else 0
                    np.testing.assert_allclose(values[0, 1:], previous + (introduction, 0), atol=1e-10, rtol=0)
                if phase in ("initial_closure", "vaccination"):
                    np.testing.assert_array_equal(values, shared.setdefault(phase, values))
                previous = values[-1, 1:]
            observed = float(previous[0] / 100 if objective == "cumulative_infections" else previous[1] / 100_000)
            terminal = case_strategy["heatmap_terminal_normalized"]
            if expected and terminal != expected[objective][TERMINAL_FIELDS[strategy]]:
                raise ValueError("recorded comparison heatmap outcome differs")
            if (observed != case_strategy["observation_endpoint_normalized"] or not 0 <= terminal <= 1
                or observed - terminal != case_strategy["observation_minus_heatmap"]):
                raise ValueError("the observation and terminal-outcome comparison differs")
    if curves:
        raise ValueError("unexpected extra trajectory rows")
    return {"status": "valid", "error_count": 0, "trajectories": record(path), "metadata": record(metadata_path),
            "elapsed_seconds": metadata["elapsed_seconds"], "cpu_seconds": metadata["cpu_seconds"]}
