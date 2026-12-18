"""Start the saved vaccination/transitional policies on day 200, vaccinate 60 days."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import time

import numpy as np

from experiments.screening_transition_examples.run import curve_rows, owned, plain, record, validate_artifacts, write_json
from experiments.screening_transition_examples.scheduled_dynamics import SegmentLimitError, advance_segment, initial_state

CONFIG = "config/experiments/screening_transition_examples_v6_r0_3_day200_60d.json"
CASES = {"vaccination_60d": ("initial_npi", "vaccination", "post_withdrawal"), "transitional_npi": ("initial_npi", "transitional_npi", "post_withdrawal")}


def load_config():
    config = json.loads(owned(CONFIG).read_text(encoding="utf-8"))
    if config["switch_day"] != 200 or config["vaccination_days"] != 60 or config["r0"] != 3:
        raise ValueError("this named schedule requires day200, 60-day vaccination and R0=3")
    return config


def save_case(output, name, phases, states, diagnostics, context):
    path = owned(output / (name + ".npz"))
    payload = {phase + "__" + key: value for phase, fields in phases.items() for key, value in fields.items()}
    for phase, (start, end) in states.items():
        for label, state in (("start", start), ("end", end)):
            payload[phase + "__" + label + "_incoming"] = state.incoming
    with path.open("xb") as stream:
        np.savez_compressed(stream, **payload)
    rows = list(curve_rows(phases, context.population_weights, context.screening_resource_weights, context.ifr, context.yll_per_infection))
    csv_path = owned(output / (name + ".csv"))
    with csv_path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0]); writer.writeheader(); writer.writerows(rows)
    return {"arrays": record(path), "curves": record(csv_path), "phase_times": {phase: [float(a["time_days"][0]), float(a["time_days"][-1])] for phase, a in phases.items()}, "diagnostics": diagnostics, "final_cumulative_infections_fraction": float(context.population_weights @ phases["post_withdrawal"]["cumulative"][-1])}


def run_examples():
    from experiments.first_opt_screening_dynamics.configuration import load_settings
    from experiments.first_opt_screening_dynamics.model import build_experiment_context
    config = load_config()
    output = owned(config["output_root"])
    if output.exists():
        raise FileExistsError("preserve the existing schedule run; use --check-only")
    validate_artifacts()
    previous = json.loads(owned(config["policy_metadata"]).read_text(encoding="utf-8"))
    settings = load_settings(owned(config["source_config"]))
    if settings.model.time_step_days != config["time_step_days"]:
        raise ValueError("the configured time step differs from the source model")
    context = build_experiment_context(settings, config["r0"])
    policy = {"initial_screening": previous["source"]["initial_screening"], "transitional_screening": previous["source"]["transitional_screening"], "vaccination_coverage": previous["source"]["source_vaccine_coverage"], "efficacy": previous["vaccination"]["efficacy"], "vaccination_total": float(context.population_weights @ np.asarray(previous["source"]["source_vaccine_coverage"])), "selection": "unchanged source-figure policies at v6/R0=3/initial screening25%; no reoptimization"}
    output.mkdir(parents=True)
    started, cpu_started = time.perf_counter(), time.process_time()
    print("Simulating the shared history through day200", flush=True)
    start = initial_state(context.model, settings.model.initial_infection)
    switch, initial, initial_diagnostics = advance_segment(start, context.model, policy["initial_screening"], config, duration_days=config["switch_day"])
    cases = {}
    for name in CASES:
        print("Continuing " + name + " without resetting infection cohorts", flush=True)
        vaccine_case = name == "vaccination_60d"
        phase = CASES[name][1]
        middle, middle_arrays, middle_diag = advance_segment(switch, context.model, policy["initial_screening"] if vaccine_case else policy["transitional_screening"], config, duration_days=config["vaccination_days"] if vaccine_case else None, additional_coverage=np.asarray(policy["vaccination_coverage"]) if vaccine_case else None, efficacy=policy["efficacy"])
        try:
            final, final_arrays, final_diag = advance_segment(middle, context.model, np.zeros(4), config)
        except SegmentLimitError as error:
            checkpoint = owned(output / (name + "_incomplete.npz"))
            with checkpoint.open("xb") as stream:
                np.savez_compressed(stream, **error.arrays, checkpoint_incoming=error.state.incoming, checkpoint_cumulative=error.state.cumulative, checkpoint_coverage=error.state.coverage, checkpoint_protected=error.state.protected, checkpoint_time_days=error.state.time_days)
            write_json(owned(config["log_root"]) / (name + "_incomplete.json"), {"status": "incomplete", "checkpoint": record(checkpoint), "diagnostics": error.diagnostics})
            raise
        cases[name] = save_case(output, name, {"initial_npi": initial, phase: middle_arrays, "post_withdrawal": final_arrays}, {"initial_npi": (start, switch), phase: (switch, middle), "post_withdrawal": (middle, final)}, {"initial_npi": initial_diagnostics, phase: middle_diag, "post_withdrawal": final_diag}, context)
    old_root = owned(previous["config"]["output_root"])
    with np.load(old_root / "vaccination_30d.npz") as old:
        selected = old["initial_npi__time_days"] <= config["switch_day"]
        initial_difference = float(np.max(np.abs(initial["cumulative"] - old["initial_npi__cumulative"][selected])))
        if initial_difference > 1e-11:
            raise ValueError("the shared initial trajectory differs from the previous renewal calculation")
    metadata = {"schema_version": "1.0", "created_at_utc": datetime.now(timezone.utc).isoformat(), "config": config, "code_records": [record(path) for path in (CONFIG, __file__, "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run.py", "experiments/screening_penalty_case_study/trajectories.py")], "source_metadata": record(config["policy_metadata"]), "source_validation": record(old_root / "validation.json"), "source_code_sha256": previous["source"]["source_code_sha256"], "source_warnings": previous["interpretation"]["source_warnings"], "policy": policy, "age_labels": context.mixing.age_labels, "population_weights": context.population_weights, "screening_weights": context.screening_resource_weights, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection, "cases": cases, "initial_previous_run_max_difference": initial_difference, "interpretation": {"continuous_infection_cohorts": True, "switch_replaces_infectious_duration_distribution_for_existing_cohorts": True, "additional_infection_seeds": False, "infectious_tail_cleared": False, "immediate_efficacy": policy["efficacy"], "vaccination_timing": "uniform coverage-equivalent doses on days200-260, applied before each infection step", "policies_reoptimized_for_schedule": False}, "elapsed_seconds": time.perf_counter() - started, "local_cpu_seconds": time.process_time() - cpu_started}
    write_json(output / "metadata.json", metadata)
    validation = validate_saved()
    write_json(output / "validation.json", validation)
    write_json(owned(config["log_root"]) / "completion.json", {"status": "complete", "metadata": record(output / "metadata.json"), "validation": record(output / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    return validation


def validate_saved():
    from experiments.first_opt_screening_dynamics.configuration import code_sha256
    config = load_config(); output = owned(config["output_root"])
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    if code_sha256(owned(config["source_config"])) != metadata["source_code_sha256"]:
        raise ValueError("the frozen scientific source identity changed")
    for item in [*metadata["code_records"], metadata["source_metadata"], metadata["source_validation"]]:
        if record(item["path"]) != item:
            raise ValueError("a schedule/source identity changed: " + item["path"])
    previous = json.loads(owned(metadata["source_metadata"]["path"]).read_text(encoding="utf-8"))
    policy = metadata["policy"]
    if policy["vaccination_coverage"] != previous["source"]["source_vaccine_coverage"] or policy["transitional_screening"] != previous["source"]["transitional_screening"] or policy["initial_screening"] != previous["source"]["initial_screening"]:
        raise ValueError("the saved policies changed instead of just their timing")
    checks = []; first_copies = []
    for name, order in CASES.items():
        case = metadata["cases"][name]
        for kind in ("arrays", "curves"):
            if record(case[kind]["path"]) != case[kind]:
                raise ValueError("saved schedule trajectory changed")
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            from experiments.screening_transition_examples.run import SAMPLED
            phases = {phase: {key: saved[phase + "__" + key] for key in SAMPLED} for phase in order}
            first_copies.append(phases["initial_npi"]["cumulative"])
            for index, phase in enumerate(order):
                a = phases[phase]; d = case["diagnostics"][phase]
                if any(not np.isfinite(value).all() for value in a.values()) or np.any(np.diff(a["time_days"]) <= 0):
                    raise ValueError("nonfinite scheduled state or invalid time")
                if any(np.any(a[key] < -1e-10) or np.any(a[key] > 1 + 1e-10) for key in ("susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage", "screening_rates")):
                    raise ValueError("invalid physical fraction")
                if not np.allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1, atol=1e-12, rtol=0) or not np.allclose(a["cumulative"], a["infectious"] + a["removed"], atol=1e-12, rtol=0):
                    raise ValueError("infection/vaccination mass balance failed")
                if any(np.any(np.diff(a[key], axis=0) < -1e-11) for key in ("cumulative", "removed", "protected", "vaccination_coverage")):
                    raise ValueError("irreversible cumulative mass decreased")
                if d["added_infection_seed"] or d["terminal_tail_cleared"]:
                    raise ValueError("continuous schedule cannot add seeds or clear a tail")
                expected_screening = np.zeros(4) if phase == "post_withdrawal" else policy["transitional_screening"] if phase == "transitional_npi" else policy["initial_screening"]
                if not np.allclose(a["screening_rates"], expected_screening, atol=0, rtol=0):
                    raise ValueError("screening schedule differs from its fixed policy")
                if index:
                    preceding = order[index - 1]; b = phases[preceding]
                    for key in ("time_days", "cumulative", "infectious", "removed", "protected", "susceptible", "vaccination_coverage"):
                        if not np.array_equal(a[key][0], b[key][-1]):
                            raise ValueError("state was reset at a policy transition: " + key)
                    if not np.array_equal(saved[phase + "__start_incoming"], saved[preceding + "__end_incoming"]):
                        raise ValueError("infection-age history was reset")
                if phase == "post_withdrawal" or phase == "transitional_npi":
                    if d["status"] != "converged" or len(d["terminal_windows"]) != 2 or any(not w["valid"] or w["remaining_infections_bound"] > config["increment_tolerance"] for w in d["terminal_windows"]):
                        raise ValueError("a terminal segment lacks two future-infection bounds")
            if phases["initial_npi"]["time_days"][-1] != 200:
                raise ValueError("the initial phase must end at day200")
            if name == "vaccination_60d":
                a = phases["vaccination"]
                expected = a["phase_time_days"][:, None] / 60 * np.asarray(policy["vaccination_coverage"])
                if a["time_days"][-1] != 260 or not np.allclose(a["vaccination_coverage"], expected, atol=1e-15, rtol=0) or not np.allclose(a["protected"], policy["efficacy"] * expected, atol=1e-15, rtol=0):
                    raise ValueError("the60-day dose/protection schedule is inconsistent")
            elif any(np.any(a["protected"]) or np.any(a["vaccination_coverage"]) for a in phases.values()):
                raise ValueError("the no-vaccine path contains vaccine protection")
            expected_rows = list(curve_rows(phases, np.asarray(metadata["population_weights"]), np.asarray(metadata["screening_weights"]), np.asarray(metadata["ifr"]), np.asarray(metadata["yll_per_infection"])))
        with owned(case["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != len(expected_rows) or any(any(row[key] != value if isinstance(value, str) else not np.isclose(float(row[key]), value, atol=1e-12, rtol=1e-13) for key, value in expected.items()) for row, expected in zip(rows, expected_rows, strict=True)):
            raise ValueError("CSV aggregate differs from the age-specific trajectories")
        checks.append({"case": name, "samples": len(rows), "final_cumulative_infections_fraction": case["final_cumulative_infections_fraction"]})
    if not np.array_equal(*first_copies) or metadata["initial_previous_run_max_difference"] > 1e-11:
        raise ValueError("the shared initial trajectory changed")
    return {"status": "valid_with_source_warnings", "error_count": 0, "errors": [], "metadata": record(output / "metadata.json"), "cases": checks, "source_warnings_retained": metadata["source_warnings"], "continuous_histories": True, "added_infection_seeds": False, "policies_reoptimized_for_schedule": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    try:
        result = validate_saved() if args.check_only else run_examples()
    except Exception as error:
        if not args.check_only:
            config = load_config(); failure = owned(config["log_root"]) / "failure.json"
            if not failure.exists():
                write_json(failure, {"status": "failed", "error_type": type(error).__name__, "error": str(error)})
        raise
    print(json.dumps(result, default=plain), flush=True)


if __name__ == "__main__":
    main()
