"""Simulate the two selected v6/R0=2 policies before any time-curve plotting."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import json
import time

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import save_case
from experiments.screening_transition_examples.scheduled_dynamics import advance_segment, initial_state


OUTPUT = owned("outputs/sequential_vaccination_transition/v6_r0_2_time_examples")
LOG = owned("logs/sequential_vaccination_transition/v6_r0_2_time_examples")
POINTS = owned("analysis_pipeline/outputs/sequential_vaccination_transition/v6_r0_2_selected_p2/selected_points.json")
SELECTION = owned("analysis_pipeline/logs/sequential_vaccination_transition/v6_r0_2_selected_p2/plot_receipt.json")
SOURCE_CONFIG = owned("config/experiments/first_opt_screening_dynamics_v6.json")
PHASES = ("initial_npi", "vaccination", "transitional_npi", "post_withdrawal")
SCHEDULE = {"time_step_days": .01, "sample_days": .5, "max_phase_days": 700, "terminal_window_days": 50, "increment_tolerance": 1e-7, "infectious_tolerance": 1e-8}


def load_points():
    receipt = json.loads(SELECTION.read_text(encoding="utf-8"))
    if receipt["status"] != "complete" or receipt["selected_points"] != record(POINTS):
        raise ValueError("the selected heatmap points are not accepted")
    points = json.loads(POINTS.read_text(encoding="utf-8"))
    if (points["profile"], points["r0"], points["initial_intensity"], points["vaccine_budget"]) != ("v6", 2, .15, .10) or {point["objective"] for point in points["points"]} != {"cumulative_infections", "deaths"}:
        raise ValueError("the selected example coordinates differ")
    digest = code_sha256(SOURCE_CONFIG)
    for point in points["points"]:
        item = point["source_row"]
        if record(item["path"]) != item:
            raise ValueError("a selected source row changed")
        with gzip.open(owned(item["path"]), "rt", encoding="utf-8") as stream:
            row = json.load(stream)
        if row["source"] != point["source"] or row["cells"][10] != point["cell"] or point["source"]["source_code_sha256"] != digest:
            raise ValueError("the policy or frozen model identity changed")
    return points


def check_phases(phases, states, policy, efficacy):
    for left, right in zip(PHASES[:-1], PHASES[1:], strict=True):
        for field in ("time_days", "cumulative", "infectious", "removed", "susceptible", "protected", "vaccination_coverage"):
            np.testing.assert_array_equal(phases[left][field][-1], phases[right][field][0])
        np.testing.assert_array_equal(states[left][1].incoming, states[right][0].incoming)
    for phase, arrays in phases.items():
        if any(not np.isfinite(values).all() for values in arrays.values()) or np.any(np.diff(arrays["time_days"]) <= 0):
            raise ValueError("invalid scheduled trajectory")
        np.testing.assert_allclose(arrays["susceptible"] + arrays["infectious"] + arrays["removed"] + arrays["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["cumulative"], arrays["infectious"] + arrays["removed"], atol=1e-12, rtol=0)
        for field in ("cumulative", "removed", "protected", "vaccination_coverage"):
            if np.any(arrays[field] < -1e-12) or np.any(np.diff(arrays[field], axis=0) < -1e-12):
                raise ValueError("negative or decreasing cumulative compartment")
        np.testing.assert_allclose(arrays["protected"], efficacy * arrays["vaccination_coverage"], atol=1e-12, rtol=0)
        expected = policy["initial_screening"] if phase in ("initial_npi", "vaccination") else policy["transitional_screening"] if phase == "transitional_npi" else [0.] * 4
        np.testing.assert_array_equal(arrays["screening_rates"], np.broadcast_to(expected, arrays["screening_rates"].shape))
    np.testing.assert_allclose(phases["vaccination"]["vaccination_coverage"][-1], policy["vaccination_coverage"], atol=1e-15, rtol=0)
    for phase in ("transitional_npi", "post_withdrawal"):
        np.testing.assert_allclose(phases[phase]["vaccination_coverage"], np.broadcast_to(policy["vaccination_coverage"], phases[phase]["vaccination_coverage"].shape), atol=1e-15, rtol=0)


def run():
    points = load_points()
    if OUTPUT.exists() or LOG.exists():
        raise FileExistsError("preserve existing sequential time-example data and logs")
    settings = load_settings(SOURCE_CONFIG)
    if settings.model.time_step_days != SCHEDULE["time_step_days"]:
        raise ValueError("the requested integration step differs from the source model")
    context = build_experiment_context(settings, 2.0)
    input_config = json.loads(SOURCE_CONFIG.read_text(encoding="utf-8"))
    inputs = [record(path) for path in input_config["inputs"].values()]
    OUTPUT.mkdir(parents=True)
    started, wall, cpu = datetime.now(timezone.utc).isoformat(), time.perf_counter(), time.process_time()
    cases = {}
    for point in points["points"]:
        objective, source, cell = point["objective"], point["source"], point["cell"]
        policy = {"initial_screening": source["initial_policy4"], "vaccination_coverage": cell["sequential"]["coverage8"], "transitional_screening": cell["sequential"]["screening4"]}
        np.testing.assert_allclose(context.population_weights, source["population_weights8"], atol=1e-15, rtol=0)
        np.testing.assert_allclose(context.screening_resource_weights, source["screening_weights4"], atol=1e-15, rtol=0)
        print("Simulating " + objective + ": initial0-200, vaccination200-260, transitional260-550, withdrawn550-700", flush=True)
        start = initial_state(context.model, settings.model.initial_infection)
        switch, initial, d0 = advance_segment(start, context.model, policy["initial_screening"], SCHEDULE, duration_days=200)
        vaccinated, rollout, d1 = advance_segment(switch, context.model, policy["initial_screening"], SCHEDULE, duration_days=60, additional_coverage=np.asarray(policy["vaccination_coverage"]), efficacy=settings.vaccination.efficacy)
        withdrawn, transition, d2 = advance_segment(vaccinated, context.model, policy["transitional_screening"], SCHEDULE, duration_days=290)
        end, after, d3 = advance_segment(withdrawn, context.model, np.zeros(4), SCHEDULE, duration_days=150)
        phases = dict(zip(PHASES, (initial, rollout, transition, after), strict=True))
        states = dict(zip(PHASES, ((start, switch), (switch, vaccinated), (vaccinated, withdrawn), (withdrawn, end)), strict=True))
        check_phases(phases, states, policy, settings.vaccination.efficacy)
        case = save_case(OUTPUT, objective, phases, states, dict(zip(PHASES, (d0, d1, d2, d3), strict=True)), context)
        case["cumulative_at_day700_fraction"] = case.pop("final_cumulative_infections_fraction")
        case.update({"policy": policy, "source_row": point["source_row"], "source_grid_score_per_capita": cell["sequential"]["objective_per_capita"], "source_vmin": source["vmin"], "first_state_day200_max_age_difference_from_asymptotic_grid": float(np.max(np.abs(initial["cumulative"][-1] - np.asarray(source["first8"])))), "natural_removal_deaths_at_day700_per_100000": float(1e5 * ((context.population_weights * context.ifr) @ after["removed"][-1])), "warnings": sorted(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"]))})
        cases[objective] = case
    if any(record(item["path"]) != item for item in inputs):
        raise ValueError("a model input changed during simulation")
    metadata = {"schema_version": "1.0", "status": "complete_requested_window", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "profile": "v6", "r0": 2, "initial_intensity": .15, "vaccine_budget": .1, "schedule": SCHEDULE, "source_points": record(POINTS), "source_selection_receipt": record(SELECTION), "source_config": record(SOURCE_CONFIG), "source_code_sha256": code_sha256(SOURCE_CONFIG), "input_records": inputs, "code_records": [record(path) for path in (__file__, "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py", "experiments/screening_transition_examples/run.py")], "cases": cases, "population_weights": context.population_weights, "screening_weights": context.screening_resource_weights, "age_labels": context.mixing.age_labels, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection, "efficacy": settings.vaccination.efficacy, "vaccine_delay_days": 0, "terminal_state_verified": False, "policies_reoptimized_for_schedule": False, "added_infection_seed": False, "cohort_history_reset": False, "elapsed_seconds": time.perf_counter() - wall, "local_cpu_seconds": time.process_time() - cpu}
    write_json(OUTPUT / "metadata.json", metadata)
    validation = validate_saved()
    write_json(OUTPUT / "validation.json", validation)
    write_json(LOG / "completion.json", {"status": "complete", "metadata": record(OUTPUT / "metadata.json"), "validation": record(OUTPUT / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    print(json.dumps(validation), flush=True)


def validate_saved():
    metadata = json.loads((OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    for item in [metadata["source_points"], metadata["source_selection_receipt"], metadata["source_config"], *metadata["input_records"], *metadata["code_records"]]:
        if record(item["path"]) != item:
            raise ValueError("a saved time-example source changed")
    samples = {}
    for objective, case in metadata["cases"].items():
        for key in ("arrays", "curves"):
            if record(case[key]["path"]) != case[key]:
                raise ValueError("a saved trajectory changed")
        if case["phase_times"] != {"initial_npi": [0, 200], "vaccination": [200, 260], "transitional_npi": [260, 550], "post_withdrawal": [550, 700]}:
            raise ValueError("the saved time schedule differs")
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            samples[objective] = sum(len(saved[phase + "__time_days"]) for phase in PHASES)
    return {"status": "valid_requested_window", "error_count": 0, "metadata": record(OUTPUT / "metadata.json"), "sample_counts": samples, "phase_state_continuity_verified": True, "mass_balance_verified": True, "uniform_60_day_vaccination_verified": True, "terminal_state_verified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    if parser.parse_args().check_only:
        print(json.dumps(validate_saved()))
    else:
        run()


if __name__ == "__main__":
    main()
