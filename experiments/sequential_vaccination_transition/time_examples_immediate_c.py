"""Vaccinate300-400, switch immediately, withdraw800 and observe through1000."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import time

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import save_case
from experiments.screening_transition_examples.scheduled_dynamics import advance_segment, initial_state
from experiments.sequential_vaccination_transition.time_examples import POINTS, SELECTION, SOURCE_CONFIG, load_points
from experiments.sequential_vaccination_transition.time_examples_converged import add_post_vaccination_seed


OUTPUT = owned("outputs/sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c")
LOG = owned("logs/sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c")
PHASES = ("initial_npi", "vaccination", "transitional_npi", "post_withdrawal")
SCHEDULE = {"time_step_days": .01, "sample_days": .5, "max_phase_days": 110000, "terminal_window_days": 50, "increment_tolerance": 1e-7, "infectious_tolerance": 1e-8}
VACCINATION_START_DAY = 300
VACCINATION_DAYS = 100
TRANSITION_START_DAY = VACCINATION_START_DAY + VACCINATION_DAYS
NPI_WITHDRAWAL_DAY = 800
OBSERVATION_END_DAY = 1000
POST_WITHDRAWAL_OBSERVATION_DAYS = OBSERVATION_END_DAY - NPI_WITHDRAWAL_DAY
SEED_FRACTION = 10 / 100000


def validate_arrays(phases, incoming, policy, seed_event, population_weights, efficacy, diagnostics):
    for phase, a in phases.items():
        if any(not np.isfinite(value).all() for value in a.values()) or np.any(np.diff(a["time_days"]) <= 0):
            raise ValueError("nonfinite state or invalid time order")
        np.testing.assert_allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(a["cumulative"], a["infectious"] + a["removed"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(a["protected"], efficacy * a["vaccination_coverage"], atol=1e-12, rtol=0)
        for key in ("cumulative", "removed", "protected", "vaccination_coverage"):
            if np.any(a[key] < -1e-12) or np.any(np.diff(a[key], axis=0) < -1e-12):
                raise ValueError("invalid irreversible mass")
        rates = policy["initial_screening"] if phase in PHASES[:2] else policy["transitional_screening"] if phase == "transitional_npi" else np.zeros(4)
        np.testing.assert_array_equal(a["screening_rates"], np.broadcast_to(rates, a["screening_rates"].shape))
    for left, right in zip(PHASES[:-1], PHASES[1:], strict=True):
        if left == "vaccination":
            continue
        for key in ("time_days", "susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage"):
            np.testing.assert_array_equal(phases[left][key][-1], phases[right][key][0])
        np.testing.assert_array_equal(incoming[left][1], incoming[right][0])
    before, after = phases["vaccination"], phases["transitional_npi"]
    if phases["initial_npi"]["time_days"][-1] != VACCINATION_START_DAY or before["time_days"][0] != VACCINATION_START_DAY or before["time_days"][-1] != TRANSITION_START_DAY or after["time_days"][0] != TRANSITION_START_DAY:
        raise ValueError("transitional NPI must start immediately at vaccination completion on400")
    fraction = (before["time_days"] - VACCINATION_START_DAY) / VACCINATION_DAYS
    np.testing.assert_allclose(before["vaccination_coverage"], fraction[:, None] * policy["vaccination_coverage"], atol=1e-15, rtol=0)
    susceptible = before["susceptible"][-1]
    added = SEED_FRACTION * susceptible / (population_weights @ susceptible)
    np.testing.assert_allclose(seed_event["added_fraction_by_age"], added, atol=1e-15, rtol=0)
    np.testing.assert_allclose(population_weights @ added, SEED_FRACTION, atol=1e-18, rtol=0)
    if seed_event["time_days"] != TRANSITION_START_DAY or seed_event["population_fraction"] != SEED_FRACTION:
        raise ValueError("the prescribed single infection introduction differs")
    for key in ("time_days", "protected", "vaccination_coverage"):
        np.testing.assert_array_equal(before[key][-1], after[key][0])
    for key, change in (("susceptible", -added), ("infectious", added), ("cumulative", added), ("removed", 0)):
        np.testing.assert_allclose(after[key][0], before[key][-1] + change, atol=1e-15, rtol=0)
    expected = incoming["vaccination"][1].copy()
    expected[0] += added
    np.testing.assert_array_equal(incoming["transitional_npi"][0], expected)
    if after["time_days"][-1] != NPI_WITHDRAWAL_DAY or diagnostics["transitional_npi"]["status"] != "prescribed_duration":
        raise ValueError("transitional NPI must end on the prescribed day800")
    post = phases["post_withdrawal"]
    if post["time_days"][0] != NPI_WITHDRAWAL_DAY or post["time_days"][-1] != OBSERVATION_END_DAY or diagnostics["post_withdrawal"]["status"] != "prescribed_duration":
        raise ValueError("withdrawal must use the fixed800-1000 observation")


def run():
    if OUTPUT.exists() or (LOG / "completion.json").exists() or (LOG / "failed.json").exists():
        raise FileExistsError("preserve the existing immediate-transition run")
    points = load_points()
    settings = load_settings(SOURCE_CONFIG)
    context = build_experiment_context(settings, 2.)
    if settings.model.time_step_days != SCHEDULE["time_step_days"]:
        raise ValueError("the source integration step differs")
    input_records = [record(path) for path in json.loads(SOURCE_CONFIG.read_text(encoding="utf-8"))["inputs"].values()]
    OUTPUT.mkdir(parents=True)
    started, wall, cpu = datetime.now(timezone.utc).isoformat(), time.perf_counter(), time.process_time()
    cases = {}
    for point in points["points"]:
        objective, source, cell = point["objective"], point["source"], point["cell"]
        policy = {"initial_screening": source["initial_policy4"], "vaccination_coverage": cell["sequential"]["coverage8"], "transitional_screening": cell["sequential"]["screening4"]}
        np.testing.assert_allclose(context.population_weights, source["population_weights8"], atol=1e-15, rtol=0)
        np.testing.assert_allclose(context.screening_resource_weights, source["screening_weights4"], atol=1e-15, rtol=0)
        start = initial_state(context.model, settings.model.initial_infection)
        switch, initial, d0 = advance_segment(start, context.model, policy["initial_screening"], SCHEDULE, duration_days=VACCINATION_START_DAY)
        vaccinated, rollout, d1 = advance_segment(switch, context.model, policy["initial_screening"], SCHEDULE, duration_days=VACCINATION_DAYS, additional_coverage=np.asarray(policy["vaccination_coverage"]), efficacy=settings.vaccination.efficacy)
        seeded, seed_event = add_post_vaccination_seed(vaccinated, context.population_weights)
        print(f"{objective}: vaccination complete, single seed and immediate transitional NPI at day{TRANSITION_START_DAY:g}", flush=True)
        withdrawn, transition, d2 = advance_segment(seeded, context.model, policy["transitional_screening"], SCHEDULE, duration_days=NPI_WITHDRAWAL_DAY - TRANSITION_START_DAY)
        end, after, d3 = advance_segment(withdrawn, context.model, np.zeros(4), SCHEDULE, duration_days=POST_WITHDRAWAL_OBSERVATION_DAYS)
        phases = dict(zip(PHASES, (initial, rollout, transition, after), strict=True))
        states = dict(zip(PHASES, ((start, switch), (switch, vaccinated), (seeded, withdrawn), (withdrawn, end)), strict=True))
        diagnostics = dict(zip(PHASES, (d0, d1, d2, d3), strict=True))
        validate_arrays(phases, {p: (s.incoming, e.incoming) for p, (s, e) in states.items()}, policy, seed_event, context.population_weights, settings.vaccination.efficacy, diagnostics)
        case = save_case(OUTPUT, objective, phases, states, diagnostics, context)
        case["observation_endpoint_cumulative_infections_fraction"] = case.pop("final_cumulative_infections_fraction")
        case.update({"policy": policy, "post_vaccination_seed": seed_event, "source_row": point["source_row"], "source_vmin": source["vmin"], "warnings": sorted(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"])), "observation_endpoint_natural_removal_deaths_per_100000": float(1e5 * ((context.population_weights * context.ifr) @ after["removed"][-1])), "endpoint_is_terminal_state": False})
        print(f"{objective}: withdrew at day{withdrawn.time_days:g}, observation ends day{end.time_days:g}", flush=True)
        cases[objective] = case
    if any(record(item["path"]) != item for item in input_records):
        raise ValueError("a model input changed")
    code = (__file__, "experiments/sequential_vaccination_transition/time_examples.py", "experiments/sequential_vaccination_transition/time_examples_converged.py", "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py", "experiments/screening_transition_examples/run.py", "experiments/screening_penalty_case_study/trajectories.py")
    metadata = {"schema_version": "1.0", "status": "complete_immediate_transitional_npi_observation", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "profile": "v6", "r0": 2, "initial_intensity": .15, "vaccine_budget": .1, "schedule": SCHEDULE, "source_points": record(POINTS), "source_selection_receipt": record(SELECTION), "source_config": record(SOURCE_CONFIG), "source_code_sha256": code_sha256(SOURCE_CONFIG), "input_records": input_records, "code_records": [record(path) for path in code], "cases": cases, "population_weights": context.population_weights, "screening_weights": context.screening_resource_weights, "age_labels": context.mixing.age_labels, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection, "efficacy": settings.vaccination.efficacy, "vaccine_delay_days": 0, "vaccination_start_day": VACCINATION_START_DAY, "vaccination_days": VACCINATION_DAYS, "transitional_npi_start_day": TRANSITION_START_DAY, "npi_withdrawal_day": NPI_WITHDRAWAL_DAY, "observation_end_day": OBSERVATION_END_DAY, "transitional_npi_terminal_state_required": False, "post_vaccination_wait_days": 0, "post_vaccination_seed_fraction": SEED_FRACTION, "initial_phase_terminal_state_verified": False, "additional_seed_at_withdrawal": False, "post_withdrawal_observation_days": POST_WITHDRAWAL_OBSERVATION_DAYS, "post_withdrawal_terminal_state_required": False, "endpoint_is_terminal_state": False, "policies_reoptimized_for_schedule": False, "cohort_history_reset": False, "elapsed_seconds": time.perf_counter() - wall, "local_cpu_seconds": time.process_time() - cpu}
    previous = LOG / "before_fixed100/manifest.json"
    if previous.exists():
        metadata["previous_run_archive"] = record(previous)
    write_json(OUTPUT / "metadata.json", metadata)
    validation = validate_saved()
    write_json(OUTPUT / "validation.json", validation)
    write_json(LOG / "completion.json", {"status": "complete", "metadata": record(OUTPUT / "metadata.json"), "validation": record(OUTPUT / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    print(json.dumps(validation), flush=True)


def validate_saved():
    metadata = json.loads((OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    if code_sha256(SOURCE_CONFIG) != metadata["source_code_sha256"]:
        raise ValueError("the frozen model identity changed")
    for item in [metadata["source_points"], metadata["source_selection_receipt"], metadata["source_config"], *metadata["input_records"], *metadata["code_records"]]:
        if record(item["path"]) != item:
            raise ValueError("an immediate-transition source changed")
    times = {}
    for objective, case in metadata["cases"].items():
        for key in ("arrays", "curves"):
            if record(case[key]["path"]) != case[key]:
                raise ValueError("an immediate-transition trajectory changed")
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            phases = {phase: {key.split("__", 1)[1]: saved[key] for key in saved.files if key.startswith(phase + "__") and not key.endswith("_incoming")} for phase in PHASES}
            incoming = {phase: (saved[phase + "__start_incoming"], saved[phase + "__end_incoming"]) for phase in PHASES}
            validate_arrays(phases, incoming, case["policy"], case["post_vaccination_seed"], np.asarray(metadata["population_weights"]), metadata["efficacy"], case["diagnostics"])
        times[objective] = case["phase_times"]
    if metadata["vaccination_days"] != VACCINATION_DAYS or metadata["transitional_npi_start_day"] != TRANSITION_START_DAY or metadata["npi_withdrawal_day"] != NPI_WITHDRAWAL_DAY or metadata["observation_end_day"] != OBSERVATION_END_DAY or metadata["post_vaccination_wait_days"] != 0 or metadata["additional_seed_at_withdrawal"] is not False:
        raise ValueError("the immediate transition or single-introduction contract differs")
    return {"status": "valid_immediate_transitional_npi_observation", "error_count": 0, "metadata": record(OUTPUT / "metadata.json"), "phase_times": times, "vaccination_days": VACCINATION_DAYS, "transitional_npi_start_day": TRANSITION_START_DAY, "post_vaccination_wait_days": 0, "one_time_introduction_per_100000": 10, "transitional_npi_terminal_state_required": False, "npi_withdrawal_day": NPI_WITHDRAWAL_DAY, "observation_end_day": OBSERVATION_END_DAY, "post_withdrawal_observation_days": POST_WITHDRAWAL_OBSERVATION_DAYS, "post_withdrawal_terminal_state_required": False, "endpoint_is_terminal_state": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    if parser.parse_args().check_only:
        print(json.dumps(validate_saved()))
    else:
        run()


if __name__ == "__main__":
    main()
