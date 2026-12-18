"""Vaccinate on days300-360, introduce one small infection seed, then converge."""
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
from experiments.screening_transition_examples.scheduled_dynamics import CohortState, SegmentLimitError, advance_segment, initial_state
from experiments.screening_penalty_case_study.trajectories import _remaining_infections_bound
from experiments.sequential_vaccination_transition.time_examples import POINTS, SELECTION, SOURCE_CONFIG, load_points


OUTPUT = owned("outputs/sequential_vaccination_transition/v6_r0_2_time_examples_converged")
LOG = owned("logs/sequential_vaccination_transition/v6_r0_2_time_examples_converged")
PHASES = ("initial_npi", "vaccination", "post_vaccination_settle", "transitional_npi", "post_withdrawal")
SCHEDULE = {"time_step_days": .01, "sample_days": .5, "max_phase_days": 110000, "terminal_window_days": 50, "increment_tolerance": 1e-7, "infectious_tolerance": 1e-8}
VACCINATION_START_DAY = 300
VACCINATION_DAYS = 60
POST_VACCINATION_SEED_FRACTION = 10 / 100000
POST_WITHDRAWAL_TOTAL_CEILING_DAYS = 500000
TAIL_CONTINUATION_DAYS = 50000


def add_post_vaccination_seed(state, population_weights):
    """Transfer susceptible mass to new infections without replacing old cohorts."""
    susceptible = 1 - state.cumulative - state.protected
    available = float(population_weights @ susceptible)
    if not np.isfinite(susceptible).all() or np.any(susceptible < 0) or available <= POST_VACCINATION_SEED_FRACTION:
        raise ValueError("insufficient susceptible population for the prescribed seed")
    added = POST_VACCINATION_SEED_FRACTION * susceptible / available
    incoming = state.incoming.copy()
    incoming[0] += added
    seeded = CohortState(state.time_days, state.cumulative + added, state.protected.copy(), state.coverage.copy(), incoming)
    event = {"time_days": state.time_days, "population_fraction": POST_VACCINATION_SEED_FRACTION, "infections_per_100000": 10, "added_fraction_by_age": added, "allocation": "proportional to remaining susceptible population by age", "mass_source": "susceptible to newly infected; total population unchanged", "existing_cohorts_preserved": True}
    return seeded, event


def validate_seed_transition(before, after, incoming_before, incoming_after, event, population_weights):
    added = POST_VACCINATION_SEED_FRACTION * before["susceptible"][-1] / (population_weights @ before["susceptible"][-1])
    np.testing.assert_allclose(event["added_fraction_by_age"], added, atol=1e-15, rtol=0)
    np.testing.assert_allclose(population_weights @ added, POST_VACCINATION_SEED_FRACTION, atol=1e-18, rtol=0)
    if event["time_days"] != VACCINATION_START_DAY + VACCINATION_DAYS or event["population_fraction"] != POST_VACCINATION_SEED_FRACTION or event["infections_per_100000"] != 10 or event["existing_cohorts_preserved"] is not True:
        raise ValueError("the saved infection introduction differs from the prescribed event")
    for field in ("time_days", "protected", "vaccination_coverage", "screening_rates"):
        np.testing.assert_array_equal(before[field][-1], after[field][0])
    for field, change in (("cumulative", added), ("infectious", added), ("susceptible", -added), ("removed", 0)):
        np.testing.assert_allclose(after[field][0], before[field][-1] + change, atol=1e-15, rtol=0)
    expected_incoming = incoming_before.copy()
    expected_incoming[0] += added
    np.testing.assert_array_equal(incoming_after, expected_incoming)


def advance_to_final(objective, phase, state, context, screening):
    print(f"{objective}: advancing {phase} from day{state.time_days:g} to its final-state bounds", flush=True)
    try:
        end, arrays, diagnostics = advance_segment(state, context.model, screening, SCHEDULE)
    except SegmentLimitError as error:
        path = owned(OUTPUT / f"{objective}_{phase}_incomplete.npz")
        with path.open("xb") as stream:
            np.savez_compressed(stream, **error.arrays, checkpoint_incoming=error.state.incoming, checkpoint_cumulative=error.state.cumulative, checkpoint_protected=error.state.protected, checkpoint_coverage=error.state.coverage, checkpoint_time_days=error.state.time_days)
        failure_path = LOG / "failed.json"
        if failure_path.exists():
            failure_path = LOG / f"{objective}_{phase}_failed.json"
        write_json(failure_path, {"status": "incomplete", "objective": objective, "phase": phase, "checkpoint": record(path), "diagnostics": error.diagnostics})
        raise
    if diagnostics["status"] != "converged" or len(diagnostics["terminal_windows"]) != 2 or not all(window["valid"] for window in diagnostics["terminal_windows"]):
        raise ValueError("a phase lacks two accepted final-state windows")
    print(f"{objective}: {phase} converged at day{end.time_days:g}", flush=True)
    return end, arrays, diagnostics


def validate_arrays(phases, states, policy, efficacy, diagnostics, seed_event, population_weights):
    for left, right in zip(PHASES[:-1], PHASES[1:], strict=True):
        if left == "vaccination":
            validate_seed_transition(phases[left], phases[right], states[left][1].incoming, states[right][0].incoming, seed_event, population_weights)
            continue
        for field in ("time_days", "cumulative", "infectious", "removed", "susceptible", "protected", "vaccination_coverage"):
            np.testing.assert_array_equal(phases[left][field][-1], phases[right][field][0])
        np.testing.assert_array_equal(states[left][1].incoming, states[right][0].incoming)
    for phase, arrays in phases.items():
        if any(not np.isfinite(values).all() for values in arrays.values()) or np.any(np.diff(arrays["time_days"]) <= 0):
            raise ValueError("invalid converged trajectory")
        np.testing.assert_allclose(arrays["susceptible"] + arrays["infectious"] + arrays["removed"] + arrays["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["cumulative"], arrays["infectious"] + arrays["removed"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["protected"], efficacy * arrays["vaccination_coverage"], atol=1e-12, rtol=0)
        for field in ("cumulative", "removed", "protected", "vaccination_coverage"):
            if np.any(arrays[field] < -1e-12) or np.any(np.diff(arrays[field], axis=0) < -1e-12):
                raise ValueError("invalid cumulative mass")
        expected = policy["initial_screening"] if phase in PHASES[:3] else policy["transitional_screening"] if phase == "transitional_npi" else [0.] * 4
        np.testing.assert_array_equal(arrays["screening_rates"], np.broadcast_to(expected, arrays["screening_rates"].shape))
        if phase not in ("initial_npi", "vaccination"):
            windows = diagnostics[phase]["terminal_windows"]
            if diagnostics[phase]["status"] != "converged" or len(windows) != 2 or not all(window["valid"] for window in windows):
                raise ValueError("a policy switched before its accepted final state")
    rollout = phases["vaccination"]
    if phases["initial_npi"]["time_days"][-1] != VACCINATION_START_DAY or rollout["time_days"][0] != VACCINATION_START_DAY:
        raise ValueError("vaccination must start on day300")
    fraction = (rollout["time_days"] - rollout["time_days"][0]) / VACCINATION_DAYS
    np.testing.assert_allclose(rollout["vaccination_coverage"], fraction[:, None] * np.asarray(policy["vaccination_coverage"]), atol=1e-15, rtol=0)
    if rollout["time_days"][-1] - rollout["time_days"][0] != VACCINATION_DAYS:
        raise ValueError("the vaccine rollout is not60 days")


def recover_completed_infection_case(point, context, efficacy):
    """Independently verify the saved completed case without repeating its tail."""
    objective = "cumulative_infections"
    source, cell = point["source"], point["cell"]
    policy = {"initial_screening": source["initial_policy4"], "vaccination_coverage": cell["sequential"]["coverage8"], "transitional_screening": cell["sequential"]["screening4"]}
    phases, states, diagnostics = {}, {}, {}
    model = context.model
    with np.load(OUTPUT / f"{objective}.npz", allow_pickle=False) as saved:
        for phase in PHASES:
            prefix = phase + "__"
            arrays = {key[len(prefix):]: saved[key] for key in saved.files if key.startswith(prefix) and not key.endswith("_incoming")}
            phases[phase] = arrays
            states[phase] = tuple(CohortState(float(arrays["time_days"][index]), arrays["cumulative"][index], arrays["protected"][index], arrays["vaccination_coverage"][index], saved[prefix + label + "_incoming"]) for label, index in (("start", 0), ("end", -1)))
            diagnostic = {"status": "prescribed_duration" if phase in PHASES[:2] else "converged", "start_day": float(arrays["time_days"][0]), "end_day": float(arrays["time_days"][-1]), "terminal_windows": [], "incoming_history_preserved": True, "screening_distribution_replaced": True, "added_infection_seed": 0., "terminal_tail_cleared": False}
            if phase not in PHASES[:2]:
                rates = arrays["screening_rates"][-1][np.repeat(np.arange(4), 2)]
                kernel = model.infectiousness_kernel * np.exp(np.log(np.maximum(model.screening_unit_survival, np.finfo(float).tiny))[:len(model.infectiousness_kernel)] * rates)
                remaining = np.einsum("ij,ij->j", np.cumsum(kernel[::-1], axis=0)[::-1], states[phase][1].incoming[:len(kernel)])
                bound = _remaining_infections_bound(arrays["susceptible"][-1], model.transmission_matrix, kernel.sum(axis=0), remaining, SCHEDULE["increment_tolerance"])
                if bound is None:
                    raise ValueError("a saved completed phase lacks a replayable terminal bound")
                window_steps = round(SCHEDULE["terminal_window_days"] / SCHEDULE["sample_days"])
                for index in (len(arrays["time_days"]) - window_steps - 1, len(arrays["time_days"]) - 1):
                    increment = float(np.max(arrays["cumulative"][index] - arrays["cumulative"][index - window_steps]))
                    future = float(np.max(arrays["cumulative"][-1] - arrays["cumulative"][index])) + bound
                    infectious = float(np.max(arrays["infectious"][index]))
                    valid = future <= SCHEDULE["increment_tolerance"] and increment <= SCHEDULE["increment_tolerance"] and infectious <= SCHEDULE["infectious_tolerance"] and arrays["rt_discrete"][index] <= 1
                    diagnostic["terminal_windows"].append({"time_days": float(arrays["time_days"][index]), "increment": increment, "maximum_natural_infectious": infectious, "remaining_infections_bound": future, "valid": bool(valid)})
                diagnostic["terminal_bound_method"] = "saved actual remaining increment plus independently replayed final frozen-susceptibility bound"
            diagnostics[phase] = diagnostic
    _, seed_event = add_post_vaccination_seed(states["vaccination"][1], context.population_weights)
    validate_arrays(phases, states, policy, efficacy, diagnostics, seed_event, context.population_weights)
    tail = diagnostics["post_withdrawal"]
    tail["resumed_checkpoint"] = record(OUTPUT / "cumulative_infections_post_withdrawal_incomplete.npz")
    tail["continuation_segments"] = [{"arrays": record(OUTPUT / f"cumulative_infections_tail_segment_{index:02d}.npz")} for index in range(1, 8)]
    tail["total_phase_ceiling_days"] = POST_WITHDRAWAL_TOTAL_CEILING_DAYS
    return {"arrays": record(OUTPUT / f"{objective}.npz"), "curves": record(OUTPUT / f"{objective}.csv"), "phase_times": {phase: [float(a["time_days"][0]), float(a["time_days"][-1])] for phase, a in phases.items()}, "diagnostics": diagnostics, "post_vaccination_seed": seed_event, "policy": policy, "source_row": point["source_row"], "source_grid_score_per_capita": cell["sequential"]["objective_per_capita"], "source_vmin": source["vmin"], "initial_at_vaccination_max_age_difference_from_grid": float(np.max(np.abs(phases["initial_npi"]["cumulative"][-1] - np.asarray(source["first8"])))), "final_cumulative_infections_fraction": float(context.population_weights @ phases["post_withdrawal"]["cumulative"][-1]), "final_natural_removal_deaths_per_100000": float(1e5 * ((context.population_weights * context.ifr) @ phases["post_withdrawal"]["removed"][-1])), "warnings": sorted(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"])), "completed_case_reused_byte_for_byte": True}


def resume_post_withdrawal(objective, withdrawn, context):
    """Continue the exact retained tail with no further infection introduction."""
    failure_path = LOG / ("failed.json" if objective == "cumulative_infections" else "deaths_finite_limit.json")
    failure = json.loads(failure_path.read_text(encoding="utf-8"))
    checkpoint = failure["checkpoint"]
    if failure["objective"] != objective or failure["phase"] != "post_withdrawal" or record(checkpoint["path"]) != checkpoint:
        raise ValueError("the original day360-seeded tail checkpoint differs")
    with np.load(owned(checkpoint["path"]), allow_pickle=False) as saved:
        prefix = {key: saved[key] for key in saved.files if not key.startswith("checkpoint_")}
        state = CohortState(float(saved["checkpoint_time_days"]), saved["checkpoint_cumulative"], saved["checkpoint_protected"], saved["checkpoint_coverage"], saved["checkpoint_incoming"])
    if prefix["time_days"][0] != withdrawn.time_days or state.time_days != failure["diagnostics"]["end_day"] or state.time_days - withdrawn.time_days != SCHEDULE["max_phase_days"]:
        raise ValueError("the reconstructed phase differs from the retained checkpoint")
    np.testing.assert_array_equal(prefix["cumulative"][0], withdrawn.cumulative)
    np.testing.assert_array_equal(prefix["protected"][0], withdrawn.protected)
    np.testing.assert_array_equal(prefix["vaccination_coverage"][0], withdrawn.coverage)
    natural_i = np.einsum("ij,ij->j", context.model.removal_survival, withdrawn.incoming)
    np.testing.assert_array_equal(prefix["infectious"][0], natural_i)
    segments, records = [prefix], []
    for index in range(1, 1 + int(np.ceil(POST_WITHDRAWAL_TOTAL_CEILING_DAYS / TAIL_CONTINUATION_DAYS))):
        remaining = withdrawn.time_days + POST_WITHDRAWAL_TOTAL_CEILING_DAYS - state.time_days
        if remaining <= 0:
            break
        schedule = dict(SCHEDULE, max_phase_days=min(TAIL_CONTINUATION_DAYS, remaining))
        print(f"{objective}: continuing retained tail from day{state.time_days:g}, no added seed", flush=True)
        try:
            end, arrays, diagnostics = advance_segment(state, context.model, np.zeros(4), schedule)
        except SegmentLimitError as error:
            end, arrays, diagnostics = error.state, error.arrays, error.diagnostics
        for key in ("time_days", "cumulative", "infectious", "removed", "susceptible", "protected", "vaccination_coverage", "screening_rates", "rt_discrete", "rt_reference"):
            np.testing.assert_array_equal(segments[-1][key][-1], arrays[key][0])
        arrays["phase_time_days"] = arrays["time_days"] - withdrawn.time_days
        path = owned(OUTPUT / f"{objective}_tail_segment_{index:02d}.npz")
        with path.open("xb") as stream:
            np.savez_compressed(stream, **arrays, start_incoming=state.incoming, checkpoint_incoming=end.incoming, checkpoint_cumulative=end.cumulative, checkpoint_protected=end.protected, checkpoint_coverage=end.coverage, checkpoint_time_days=end.time_days)
        records.append({"arrays": record(path), "diagnostics": diagnostics})
        segments.append(arrays)
        state = end
        print(f"{objective}: saved tail through day{state.time_days:g}; status={diagnostics['status']}", flush=True)
        if diagnostics["status"] == "converged":
            combined = {key: np.concatenate([prefix[key], *(segment[key][1:] for segment in segments[1:])]) for key in prefix}
            combined_diagnostics = dict(diagnostics, start_day=withdrawn.time_days, resumed_checkpoint=checkpoint, continuation_segments=records, total_phase_ceiling_days=POST_WITHDRAWAL_TOTAL_CEILING_DAYS)
            return state, combined, combined_diagnostics
    write_json(LOG / f"{objective}_tail_resume_failed.json", {"status": "incomplete", "last_checkpoint": records[-1], "total_phase_ceiling_days": POST_WITHDRAWAL_TOTAL_CEILING_DAYS})
    raise ValueError("the extended finite tail horizon ended without terminal bounds")


def run(resume_objective=None):
    points = load_points()
    if (LOG / "completion.json").exists() or (OUTPUT / "metadata.json").exists():
        raise FileExistsError("preserve existing phase-final simulation data")
    if resume_objective:
        if resume_objective == "cumulative_infections" and (not OUTPUT.exists() or {path.name for path in OUTPUT.iterdir()} != {"cumulative_infections_post_withdrawal_incomplete.npz"}):
            raise FileExistsError("resume only the original closed tail owner; preserve all other outputs")
        if resume_objective == "deaths":
            manifest = json.loads((LOG / "infection_complete_death_limit/manifest.json").read_text(encoding="utf-8"))
            if {path.name for path in OUTPUT.iterdir()} != {owned(item["path"]).name for item in manifest["files"]} or any(record(item["path"]) != item for item in manifest["files"]):
                raise ValueError("the preserved completed infection case or death checkpoint changed")
        resume_record = LOG / ("tail_resume_started.json" if resume_objective == "cumulative_infections" else "deaths_tail_resume_started.json")
        failure_record = LOG / ("failed.json" if resume_objective == "cumulative_infections" else "deaths_finite_limit.json")
        source_record = LOG / ("day360_first_limit/manifest.json" if resume_objective == "cumulative_infections" else "infection_complete_death_limit/manifest.json")
        write_json(resume_record, {"started_at_utc": datetime.now(timezone.utc).isoformat(), "runner": record(__file__), "previous_failure": record(failure_record), "previous_source_manifest": record(source_record), "total_post_withdrawal_ceiling_days": POST_WITHDRAWAL_TOTAL_CEILING_DAYS, "additional_seed_at_withdrawal": False})
    elif OUTPUT.exists() or (LOG / "failed.json").exists():
        raise FileExistsError("preserve existing phase-final simulation data; use the explicit tail continuation")
    settings = load_settings(SOURCE_CONFIG)
    context = build_experiment_context(settings, 2.0)
    if settings.model.time_step_days != SCHEDULE["time_step_days"]:
        raise ValueError("source integration step differs")
    inputs = [record(path) for path in json.loads(SOURCE_CONFIG.read_text(encoding="utf-8"))["inputs"].values()]
    OUTPUT.mkdir(parents=True, exist_ok=bool(resume_objective))
    started, wall, cpu = datetime.now(timezone.utc).isoformat(), time.perf_counter(), time.process_time()
    cases = {}
    for point in points["points"]:
        objective, source, cell = point["objective"], point["source"], point["cell"]
        if resume_objective == "deaths" and objective == "cumulative_infections":
            cases[objective] = recover_completed_infection_case(point, context, settings.vaccination.efficacy)
            print("cumulative_infections: verified completed saved case; no tail recomputation", flush=True)
            continue
        policy = {"initial_screening": source["initial_policy4"], "vaccination_coverage": cell["sequential"]["coverage8"], "transitional_screening": cell["sequential"]["screening4"]}
        np.testing.assert_allclose(context.population_weights, source["population_weights8"], atol=1e-15, rtol=0)
        np.testing.assert_allclose(context.screening_resource_weights, source["screening_weights4"], atol=1e-15, rtol=0)
        start = initial_state(context.model, settings.model.initial_infection)
        print(f"{objective}: prescribed initial NPI to day{VACCINATION_START_DAY}; vaccination lasts{VACCINATION_DAYS} days", flush=True)
        switch, initial, d0 = advance_segment(start, context.model, policy["initial_screening"], SCHEDULE, duration_days=VACCINATION_START_DAY)
        vaccinated, rollout, d1 = advance_segment(switch, context.model, policy["initial_screening"], SCHEDULE, duration_days=VACCINATION_DAYS, additional_coverage=np.asarray(policy["vaccination_coverage"]), efficacy=settings.vaccination.efficacy)
        seeded, seed_event = add_post_vaccination_seed(vaccinated, context.population_weights)
        print(f"{objective}: introduced10 infections per100000 at day{seeded.time_days:g}", flush=True)
        settled, settle, d2 = advance_to_final(objective, "post_vaccination_settle", seeded, context, policy["initial_screening"])
        withdrawn, transition, d3 = advance_to_final(objective, "transitional_npi", settled, context, policy["transitional_screening"])
        if resume_objective == objective:
            end, after, d4 = resume_post_withdrawal(objective, withdrawn, context)
        else:
            end, after, d4 = advance_to_final(objective, "post_withdrawal", withdrawn, context, np.zeros(4))
        phases = dict(zip(PHASES, (initial, rollout, settle, transition, after), strict=True))
        states = dict(zip(PHASES, ((start, switch), (switch, vaccinated), (seeded, settled), (settled, withdrawn), (withdrawn, end)), strict=True))
        diagnostics = dict(zip(PHASES, (d0, d1, d2, d3, d4), strict=True))
        validate_arrays(phases, states, policy, settings.vaccination.efficacy, diagnostics, seed_event, context.population_weights)
        case = save_case(OUTPUT, objective, phases, states, diagnostics, context)
        case["post_vaccination_seed"] = seed_event
        case.update({"policy": policy, "source_row": point["source_row"], "source_grid_score_per_capita": cell["sequential"]["objective_per_capita"], "source_vmin": source["vmin"], "initial_at_vaccination_max_age_difference_from_grid": float(np.max(np.abs(initial["cumulative"][-1] - np.asarray(source["first8"])))), "final_natural_removal_deaths_per_100000": float(1e5 * ((context.population_weights * context.ifr) @ after["removed"][-1])), "warnings": sorted(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"]))})
        cases[objective] = case
    if any(record(item["path"]) != item for item in inputs):
        raise ValueError("a model input changed")
    metadata = {"schema_version": "1.0", "status": "complete_phase_final_states", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "profile": "v6", "r0": 2, "initial_intensity": .15, "vaccine_budget": .1, "schedule": SCHEDULE, "source_points": record(POINTS), "source_selection_receipt": record(SELECTION), "source_config": record(SOURCE_CONFIG), "source_code_sha256": code_sha256(SOURCE_CONFIG), "input_records": inputs, "code_records": [record(path) for path in (__file__, "experiments/sequential_vaccination_transition/time_examples.py", "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py", "experiments/screening_transition_examples/run.py")], "cases": cases, "population_weights": context.population_weights, "screening_weights": context.screening_resource_weights, "age_labels": context.mixing.age_labels, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection, "efficacy": settings.vaccination.efficacy, "vaccine_delay_days": 0, "terminal_state_verified": True, "policies_reoptimized_for_schedule": False, "added_infection_seed": False, "cohort_history_reset": False, "elapsed_seconds": time.perf_counter() - wall, "local_cpu_seconds": time.process_time() - cpu}
    metadata["status"] = "complete_day300_60d_with_post_vaccination_seed"
    metadata["code_records"].append(record("experiments/screening_penalty_case_study/trajectories.py"))
    metadata["vaccination_start_day"] = VACCINATION_START_DAY
    metadata["vaccination_days"] = VACCINATION_DAYS
    metadata["added_infection_seed"] = True
    metadata["post_vaccination_seed_fraction"] = POST_VACCINATION_SEED_FRACTION
    metadata["additional_seed_at_withdrawal"] = False
    if resume_objective:
        metadata["tail_resume"] = record(resume_record)
        metadata["prior_failed_attempt_cpu_seconds"] = None
        metadata["prior_failed_attempt_elapsed_seconds"] = None
        metadata["prior_partial_continuation_cpu_seconds"] = None
        metadata["prior_partial_continuation_elapsed_seconds"] = None
    metadata["initial_phase_terminal_state_verified"] = False
    previous = owned(LOG / "before_seeded60/archive_manifest.json")
    if previous.exists():
        metadata["previous_run_archive"] = record(previous)
    write_json(OUTPUT / "metadata.json", metadata)
    validation = validate_saved()
    write_json(OUTPUT / "validation.json", validation)
    write_json(LOG / "completion.json", {"status": "complete", "metadata": record(OUTPUT / "metadata.json"), "validation": record(OUTPUT / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    print(json.dumps(validation), flush=True)


def validate_saved():
    metadata = json.loads((OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    for item in [metadata["source_points"], metadata["source_selection_receipt"], metadata["source_config"], *metadata["input_records"], *metadata["code_records"]]:
        if record(item["path"]) != item:
            raise ValueError("phase-final simulation source changed")
    times = {}
    for objective, case in metadata["cases"].items():
        for field in ("arrays", "curves"):
            if record(case[field]["path"]) != case[field]:
                raise ValueError("phase-final trajectory changed")
        for phase in PHASES:
            if phase in ("initial_npi", "vaccination"):
                continue
            windows = case["diagnostics"][phase]["terminal_windows"]
            if len(windows) != 2 or not all(window["valid"] for window in windows):
                raise ValueError("a saved phase-final gate is missing")
        tail = case["diagnostics"]["post_withdrawal"]
        if "resumed_checkpoint" in tail:
            for item in [tail["resumed_checkpoint"], *(segment["arrays"] for segment in tail["continuation_segments"])]:
                if record(item["path"]) != item:
                    raise ValueError("a retained tail checkpoint changed")
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            before = {key: saved["vaccination__" + key] for key in ("susceptible", "time_days", "protected", "vaccination_coverage", "screening_rates", "cumulative", "infectious", "removed")}
            after = {key: saved["post_vaccination_settle__" + key] for key in before}
            validate_seed_transition(before, after, saved["vaccination__end_incoming"], saved["post_vaccination_settle__start_incoming"], case["post_vaccination_seed"], np.asarray(metadata["population_weights"]))
        times[objective] = case["phase_times"]
    if metadata["vaccination_start_day"] != 300 or metadata["initial_phase_terminal_state_verified"] is not False:
        raise ValueError("the initial stage must be explicitly prescribed to day300")
    if metadata["vaccination_days"] != VACCINATION_DAYS or any(case["phase_times"]["initial_npi"] != [0, 300] or case["phase_times"]["vaccination"] != [300, 300 + VACCINATION_DAYS] for case in metadata["cases"].values()):
        raise ValueError("saved vaccination timing differs from day300-360")
    if metadata["added_infection_seed"] is not True or metadata["post_vaccination_seed_fraction"] != POST_VACCINATION_SEED_FRACTION:
        raise ValueError("the one-time post-vaccination seed is missing")
    if metadata["additional_seed_at_withdrawal"] is not False:
        raise ValueError("the scenario cannot introduce another seed at withdrawal")
    if "tail_resume" in metadata and record(metadata["tail_resume"]["path"]) != metadata["tail_resume"]:
        raise ValueError("tail continuation provenance changed")
    return {"status": "valid_day300_60d_with_post_vaccination_seed", "error_count": 0, "metadata": record(OUTPUT / "metadata.json"), "phase_times": times, "vaccination_start_day": 300, "vaccination_days": VACCINATION_DAYS, "initial_phase_terminal_state_verified": False, "two_terminal_windows_per_later_epidemic_phase": True, "phase_state_continuity_except_prescribed_seed_verified": True, "post_vaccination_seed_verified": True, "post_vaccination_seed_fraction": POST_VACCINATION_SEED_FRACTION, "uniform_vaccination_verified": True, "terminal_state_verified": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check-only", action="store_true")
    group.add_argument("--resume-day360-tail", action="store_true")
    group.add_argument("--resume-deaths-tail", action="store_true")
    args = parser.parse_args()
    if args.check_only:
        print(json.dumps(validate_saved()))
    else:
        run(resume_objective="deaths" if args.resume_deaths_tail else "cumulative_infections" if args.resume_day360_tail else None)


if __name__ == "__main__":
    main()
