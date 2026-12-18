"""Add direct-withdrawal and vaccine-only trajectories to the saved v6/R0=2 examples."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import time

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.configuration import load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import curve_rows, owned, record, write_json
from experiments.screening_transition_examples.run_day200 import save_case
from experiments.screening_transition_examples.scheduled_dynamics import CohortState, advance_segment
from experiments.sequential_vaccination_transition import time_examples_immediate_c as reference
from experiments.sequential_vaccination_transition.time_examples_converged import add_post_vaccination_seed


OUTPUT = owned("outputs/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1")
LOG = owned("logs/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1")
PATHWAYS = ("direct_withdrawal", "vaccination_only")


def checked_reference():
    reference.validate_saved()
    metadata = json.loads((reference.OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    completion = json.loads((reference.LOG / "completion.json").read_text(encoding="utf-8"))
    validation = json.loads((reference.OUTPUT / "validation.json").read_text(encoding="utf-8"))
    if completion["status"] != "complete" or validation["error_count"] != 0 or completion["metadata"] != record(reference.OUTPUT / "metadata.json") or completion["validation"] != record(reference.OUTPUT / "validation.json"):
        raise ValueError("comparison trajectories require the completed original example")
    return metadata


def read_case(case):
    if any(record(case[key]["path"]) != case[key] for key in ("arrays", "curves")):
        raise ValueError("a trajectory artifact changed")
    with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
        phases = {phase: {key.split("__", 1)[1]: saved[key] for key in saved.files if key.startswith(phase + "__") and not key.endswith("_incoming")} for phase in case["phase_times"]}
        histories = {phase: (saved[phase + "__start_incoming"], saved[phase + "__end_incoming"]) for phase in phases}
    return phases, histories


def boundary_state(arrays, incoming, endpoint):
    index = 0 if endpoint == "start" else -1
    return CohortState(float(arrays["time_days"][index]), arrays["cumulative"][index].copy(), arrays["protected"][index].copy(), arrays["vaccination_coverage"][index].copy(), incoming.copy())


def validate_case(case, source, metadata, pathway):
    phases, histories = read_case(case)
    original, original_histories = read_case(source)
    expected_times = {"initial_npi": [0, 300], "withdrawn_before_seed": [300, 400], "post_withdrawal": [400, 1000]} if pathway == "direct_withdrawal" else {"initial_npi": [0, 300], "vaccination": [300, 400], "post_withdrawal": [400, 1000]}
    if case["phase_times"] != expected_times or case["seed_event"]["time_days"] != 400 or case["seed_event"]["population_fraction"] != reference.SEED_FRACTION:
        raise ValueError("comparison schedule or common day400 exposure differs")
    np.testing.assert_array_equal(case["policy"]["transitional_screening"], np.zeros(4))
    np.testing.assert_array_equal(case["policy"]["vaccination_coverage"], np.zeros(8) if pathway == "direct_withdrawal" else source["policy"]["vaccination_coverage"])
    for phase in ("initial_npi",) if pathway == "direct_withdrawal" else ("initial_npi", "vaccination"):
        for field in original[phase]:
            np.testing.assert_array_equal(phases[phase][field], original[phase][field])
        for actual, expected in zip(histories[phase], original_histories[phase], strict=True):
            np.testing.assert_array_equal(actual, expected)
    for phase, arrays in phases.items():
        if any(not np.isfinite(a).all() for a in arrays.values()) or np.any(np.diff(arrays["time_days"]) <= 0):
            raise ValueError("invalid comparison time samples")
        np.testing.assert_allclose(arrays["susceptible"] + arrays["infectious"] + arrays["removed"] + arrays["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["cumulative"], arrays["infectious"] + arrays["removed"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(arrays["protected"], metadata["efficacy"] * arrays["vaccination_coverage"], atol=1e-12, rtol=0)
        for field in ("cumulative", "removed", "protected", "vaccination_coverage"):
            if np.any(arrays[field] < -1e-12) or np.any(np.diff(arrays[field], axis=0) < -1e-12):
                raise ValueError("negative or decreasing irreversible mass")
        controlled = phase == "initial_npi" or phase == "vaccination"
        rates = source["policy"]["initial_screening"] if controlled else np.zeros(4)
        np.testing.assert_array_equal(arrays["screening_rates"], np.broadcast_to(rates, arrays["screening_rates"].shape))
        coverage = np.zeros(8) if pathway == "direct_withdrawal" else np.asarray(source["policy"]["vaccination_coverage"])
        if phase != "initial_npi" and phase != "vaccination":
            np.testing.assert_allclose(arrays["vaccination_coverage"], np.broadcast_to(coverage, arrays["vaccination_coverage"].shape), atol=1e-15, rtol=0)
    middle = "withdrawn_before_seed" if pathway == "direct_withdrawal" else "vaccination"
    for field in ("time_days", "cumulative", "susceptible", "infectious", "removed", "protected", "vaccination_coverage"):
        np.testing.assert_array_equal(phases["initial_npi"][field][-1], phases[middle][field][0])
    np.testing.assert_array_equal(histories["initial_npi"][1], histories[middle][0])
    before, after = phases[middle], phases["post_withdrawal"]
    weights = np.asarray(metadata["population_weights"])
    added = reference.SEED_FRACTION * before["susceptible"][-1] / (weights @ before["susceptible"][-1])
    np.testing.assert_allclose(case["seed_event"]["added_fraction_by_age"], added, atol=1e-15, rtol=0)
    np.testing.assert_allclose(weights @ added, reference.SEED_FRACTION, atol=1e-18, rtol=0)
    for field, change in (("cumulative", added), ("susceptible", -added), ("infectious", added), ("removed", 0), ("protected", 0), ("vaccination_coverage", 0), ("time_days", 0)):
        np.testing.assert_allclose(after[field][0], before[field][-1] + change, atol=1e-15, rtol=0)
    expected_history = histories[middle][1].copy()
    expected_history[0] += added
    np.testing.assert_array_equal(histories["post_withdrawal"][0], expected_history)
    if pathway == "vaccination_only":
        np.testing.assert_array_equal(histories["post_withdrawal"][0], original_histories["transitional_npi"][0])
        for field in ("cumulative", "susceptible", "infectious", "removed", "protected", "vaccination_coverage"):
            np.testing.assert_array_equal(after[field][0], original["transitional_npi"][field][0])
    expected = pd.DataFrame(curve_rows(phases, weights, metadata["screening_weights"], metadata["ifr"], metadata["yll_per_infection"]))
    actual = pd.read_csv(owned(case["curves"]["path"]), float_precision="round_trip")
    if actual.phase.tolist() != expected.phase.tolist():
        raise ValueError("comparison CSV phase order differs from its age arrays")
    np.testing.assert_allclose(actual.drop(columns="phase"), expected.drop(columns="phase"), atol=1e-10, rtol=1e-12)
    return len(actual)


def validate_saved():
    metadata = json.loads((OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    original = checked_reference()
    for item in metadata["source_records"] + metadata["code_records"]:
        if record(item["path"]) != item:
            raise ValueError("a comparison source changed")
    samples = {objective: {pathway: validate_case(case, original["cases"][objective], metadata, pathway) for pathway, case in cases.items()} for objective, cases in metadata["cases"].items()}
    return {"status": "valid_rebound_comparisons", "error_count": 0, "metadata": record(OUTPUT / "metadata.json"), "sample_counts": samples, "original_prefixes_exact": True, "mass_and_seed_conservation": True, "cohort_histories_preserved": True, "csv_age_array_agreement": True, "all_pathways_day400_infections_per_100000": 10, "endpoint_is_terminal_state": False}


def run():
    if OUTPUT.exists() or LOG.exists():
        raise FileExistsError("preserve the existing comparison run")
    original = checked_reference()
    settings = load_settings(reference.SOURCE_CONFIG)
    context = build_experiment_context(settings, 2.0)
    OUTPUT.mkdir(parents=True)
    started, wall, cpu = datetime.now(timezone.utc).isoformat(), time.perf_counter(), time.process_time()
    cases = {}
    for objective, source in original["cases"].items():
        saved, histories = read_case(source)
        start = boundary_state(saved["initial_npi"], histories["initial_npi"][0], "start")
        switch = boundary_state(saved["initial_npi"], histories["initial_npi"][1], "end")
        vaccinated = boundary_state(saved["vaccination"], histories["vaccination"][1], "end")
        before_seed, early, early_diagnostics = advance_segment(switch, context.model, np.zeros(4), reference.SCHEDULE, duration_days=100)
        branches = {}
        for pathway in PATHWAYS:
            direct = pathway == "direct_withdrawal"
            middle = "withdrawn_before_seed" if direct else "vaccination"
            middle_arrays = early if direct else saved["vaccination"]
            middle_end = before_seed if direct else vaccinated
            seeded, event = add_post_vaccination_seed(middle_end, context.population_weights)
            end, after, diagnostics = advance_segment(seeded, context.model, np.zeros(4), reference.SCHEDULE, duration_days=600)
            phases = {"initial_npi": saved["initial_npi"], middle: middle_arrays, "post_withdrawal": after}
            states = {"initial_npi": (start, switch), middle: (switch, middle_end), "post_withdrawal": (seeded, end)}
            checks = {"initial_npi": source["diagnostics"]["initial_npi"], middle: early_diagnostics if direct else source["diagnostics"]["vaccination"], "post_withdrawal": diagnostics}
            case = save_case(OUTPUT, objective + "_" + pathway, phases, states, checks, context)
            case["observation_endpoint_cumulative_infections_fraction"] = case.pop("final_cumulative_infections_fraction")
            policy = {"initial_screening": source["policy"]["initial_screening"], "vaccination_coverage": np.zeros(8) if direct else source["policy"]["vaccination_coverage"], "transitional_screening": np.zeros(4)}
            case.update({"seed_event": event, "npi_withdrawal_day": 300 if direct else 400, "endpoint_is_terminal_state": False, "policy": policy, "source_trajectory": source["arrays"]})
            branches[pathway] = case
            print(objective + ": " + pathway + " complete through day1000", flush=True)
        cases[objective] = branches
    source_records = [record(reference.OUTPUT / name) for name in ("metadata.json", "validation.json")]
    source_records += [record(reference.LOG / "completion.json"), original["source_config"], original["source_points"], original["source_selection_receipt"], *original["input_records"]]
    source_records += [source[key] for source in original["cases"].values() for key in ("arrays", "curves")]
    metadata = {"status": "complete_rebound_comparison_window", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "source_records": source_records, "code_records": [record(path) for path in (__file__, "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py", "experiments/screening_transition_examples/run.py", "experiments/sequential_vaccination_transition/time_examples_converged.py")], "cases": cases, "population_weights": original["population_weights"], "screening_weights": original["screening_weights"], "ifr": original["ifr"], "yll_per_infection": original["yll_per_infection"], "efficacy": original["efficacy"], "schedule": reference.SCHEDULE, "profile": "v6", "r0": 2, "initial_intensity": .15, "vaccine_budget": .1, "vaccination_start_day": 300, "vaccination_days": 100, "seed_day": 400, "all_pathways_seed_per_100000": 10, "observation_end_day": 1000, "endpoint_is_terminal_state": False, "policies_reoptimized": False, "elapsed_seconds": time.perf_counter() - wall, "local_cpu_seconds": time.process_time() - cpu}
    write_json(OUTPUT / "metadata.json", metadata)
    validation = validate_saved()
    write_json(OUTPUT / "validation.json", validation)
    write_json(LOG / "completion.json", {"status": "complete", "metadata": record(OUTPUT / "metadata.json"), "validation": record(OUTPUT / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    print(json.dumps(validation), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    if parser.parse_args().check_only:
        print(json.dumps(validate_saved()))
    else:
        run()


if __name__ == "__main__":
    main()
