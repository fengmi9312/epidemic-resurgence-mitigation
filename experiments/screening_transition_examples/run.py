"""Simulate vaccination rollout and no-vaccine transitional-screening examples.

Phases are terminal-separated, as in the source terminal-state figures. A
converged residual infectious tail is transferred to natural removals, and each
later epidemic receives an explicitly recorded small seed from susceptibility.
The 30-day rollout takes place at the quiescent first endpoint, with original
screening retained. Protection accrues linearly with delivered coverage.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CONFIG = "config/experiments/screening_transition_examples_v6_r0_3.json"
CASES = {"vaccination_30d": ("initial_npi", "vaccination", "post_withdrawal"), "transitional_npi": ("initial_npi", "transitional_npi", "post_withdrawal")}
SAMPLED = ("time_days", "phase_time_days", "susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage", "incidence_per_day", "screening_rates", "rt_reference", "rt_discrete")


def owned(path):
    path = (ROOT / path).absolute()
    if path.resolve() != path or not path.is_relative_to(ROOT) or any(p in {"AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"} for p in path.relative_to(ROOT).parts):
        raise ValueError("artifact path escapes repository ownership or enters a protected directory")
    return path


def record(path):
    path = owned(path)
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def plain(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def write_json(path, value):
    path = owned(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with owned(path).open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False, default=plain)
        stream.write("\n")
    return record(path)


def load_config():
    config = json.loads(owned(CONFIG).read_text(encoding="utf-8"))
    if config["r0"] != 3.0 or config["initial_screening_total"] != 0.25 or config["vaccination_days"] != 30.0:
        raise ValueError("this named example fixes R0=3, initial25%, and a30-day rollout")
    if not 0 < config["check_seed_fraction"] < config["seed_fraction"] < 1 or config["max_phase_days"] <= 0:
        raise ValueError("finite horizons and ordered positive seed fractions are required")
    return config


def load_source(config):
    from analysis_pipeline.scripts.plot_screening_v6_cumulative_panels import CONTACT_PATH, RESULT_ROOT, _checked_inputs, _contact_intensity, _vaccination_allocations
    rows, metadata = _checked_inputs(apply_refinement=False)
    selected = rows.loc[(rows.r0_index == config["r0_index"]) & (rows.total_index == config["total_index"])]
    if len(selected) != 1:
        raise ValueError("the selected source coordinate is not unique")
    row = selected.iloc[0]
    refined = 1 + 1e-10 < float(row.buffer_rt_before) <= 1.6
    if refined:
        rows, metadata = _checked_inputs()
        row = rows.loc[(rows.r0_index == config["r0_index"]) & (rows.total_index == config["total_index"])].iloc[0]
    if not np.isclose(row.r0, config["r0"]) or not np.isclose(row.target_screening_total, config["initial_screening_total"]):
        raise ValueError("source coordinate values differ from their indices")
    _, _, _, _, ages = _contact_intensity()
    coverage = _vaccination_allocations(metadata, ages)[config["total_index"], config["r0_index"]]
    bands = ("0_19", "20_39", "40_59", "60_plus")
    inputs = [config["source_config"], RESULT_ROOT / "summary.csv.gz", RESULT_ROOT / "run_metadata.json", RESULT_ROOT / "validation.json", RESULT_ROOT / "age_distributions.csv.gz", CONTACT_PATH]
    if refined:
        inputs += [RESULT_ROOT / "transition_refinement_v1/run_metadata.json", RESULT_ROOT / "transition_refinement_v1/summary.csv"]
    source_row = {key: None if isinstance(value, (float, np.floating)) and np.isnan(value) else value for key, value in row.to_dict().items()}
    return {"row": source_row, "initial_screening": np.array([row["first_opt_screening_" + b] for b in bands]), "transitional_screening": np.array([row["buffer_screening_" + b] for b in bands]), "source_vaccine_coverage": coverage, "source_code_sha256": metadata["code_sha256"], "transition_refinement_applied_at_case": refined, "input_records": [record(path) for path in inputs]}


def reproduction_curve(susceptible, matrix, effective):
    return np.array([float(np.max(np.real(np.linalg.eigvals(s[:, None] * matrix * effective[None, :])))) for s in susceptible])


def physical_phase(raw, protected, coverage, screening, matrix, reference_effective, discrete_effective, offset):
    cumulative = raw["cumulative_fraction_by_age"] - protected
    removed = raw["natural_removed_fraction_by_age"] - protected
    susceptible = 1.0 - cumulative - protected
    count = len(raw["time_days"])
    return {"time_days": raw["time_days"] + offset, "phase_time_days": raw["time_days"], "susceptible": susceptible, "infectious": raw["natural_infectious_fraction_by_age"], "removed": removed, "cumulative": cumulative, "protected": np.broadcast_to(protected, cumulative.shape).copy(), "vaccination_coverage": np.broadcast_to(coverage, cumulative.shape).copy(), "incidence_per_day": raw["incidence_fraction_by_age_per_day"], "screening_rates": np.broadcast_to(screening, (count, 4)).copy(), "rt_reference": reproduction_curve(susceptible, matrix, reference_effective), "rt_discrete": reproduction_curve(susceptible, matrix, discrete_effective)}


def simulate_phase(context, settings, config, cumulative_before, protected, coverage, screening, *, offset=0.0, seed_fraction=None, initial=False):
    from experiments.screening_penalty_case_study.trajectories import _simulate_phase
    model = context.model
    natural = np.asarray(model.removal_survival)
    survival_factor = np.power(model.screening_unit_survival, screening[context.model_age_to_screening_group][None, :])
    kernel = model.infectiousness_kernel * survival_factor[:len(model.infectiousness_kernel)]
    seed = np.full(8, settings.model.initial_infection) if initial else float(seed_fraction) * np.maximum(1.0 - cumulative_before - protected, 0.0)
    raw, diagnostics = _simulate_phase(model.transmission_matrix, kernel, natural, natural * survival_factor, cumulative_before + protected, seed, time_step_days=settings.model.time_step_days, sample_days=config["sample_days"], max_phase_days=config["max_phase_days"], terminal_window_days=config["terminal_window_days"], terminal_infectious_tolerance=config["infectious_tolerance"], terminal_increment_tolerance=config["increment_tolerance"], terminal_tail_bound=True)
    if not diagnostics["converged"]:
        raise RuntimeError("phase failed finite terminal checks: " + json.dumps(diagnostics))
    reference = -np.log1p(-kernel).sum(axis=0)
    arrays = physical_phase(raw, protected, coverage, screening, model.transmission_matrix, reference, kernel.sum(axis=0), offset)
    diagnostics.update(imported_infections_by_age=seed.tolist(), final_cumulative_by_age=arrays["cumulative"][-1].tolist(), terminal_tail_transferred_to_removed_by_age=arrays["infectious"][-1].tolist())
    return arrays, diagnostics


def vaccination_rollout(first_cumulative, coverage, efficacy, screening, matrix, reference_effective, discrete_effective, *, duration_days, sample_days, offset):
    if duration_days <= 0 or sample_days <= 0 or not np.isclose(round(duration_days / sample_days) * sample_days, duration_days):
        raise ValueError("rollout duration must be a positive multiple of the sample interval")
    if np.any(coverage < 0) or np.any(coverage > 1) or np.any(efficacy * coverage > 1 - first_cumulative + 1e-12):
        raise ValueError("vaccination plan exceeds available susceptible mass")
    times = np.arange(round(duration_days / sample_days) + 1) * sample_days
    doses = times[:, None] / duration_days * coverage
    protected = efficacy * doses
    cumulative = np.broadcast_to(first_cumulative, protected.shape).copy()
    susceptible = 1 - cumulative - protected
    return {"time_days": times + offset, "phase_time_days": times, "susceptible": susceptible, "infectious": np.zeros_like(cumulative), "removed": cumulative.copy(), "cumulative": cumulative, "protected": protected, "vaccination_coverage": doses, "incidence_per_day": np.zeros_like(cumulative), "screening_rates": np.broadcast_to(screening, (len(times), 4)).copy(), "rt_reference": reproduction_curve(susceptible, matrix, reference_effective), "rt_discrete": reproduction_curve(susceptible, matrix, discrete_effective)}


def curve_rows(phases, weights, screening_weights, ifr, yll):
    for phase, a in phases.items():
        for i, time_day in enumerate(a["time_days"]):
            yield {"phase": phase, "time_days": float(time_day), "phase_time_days": float(a["phase_time_days"][i]), "incidence_per_100000_per_day": float(1e5 * (weights @ a["incidence_per_day"][i])), "infectious_per_100000": float(1e5 * (weights @ a["infectious"][i])), "cumulative_infections_percent": float(100 * (weights @ a["cumulative"][i])), "susceptible_percent": float(100 * (weights @ a["susceptible"][i])), "natural_removed_percent": float(100 * (weights @ a["removed"][i])), "vaccine_protected_percent": float(100 * (weights @ a["protected"][i])), "vaccine_coverage_equivalent_percent": float(100 * (weights @ a["vaccination_coverage"][i])), "screening_total_percent": float(100 * (screening_weights @ a["screening_rates"][i])), "effective_reproduction_number": float(a["rt_reference"][i]), "discrete_effective_reproduction_number": float(a["rt_discrete"][i]), "natural_removal_deaths_per_100000": float(1e5 * ((weights * ifr) @ a["removed"][i])), "natural_removal_yll_per_100000": float(1e5 * ((weights * yll) @ a["removed"][i]))}


def write_case(output, name, phases, checks, context):
    data_path = owned(output / (name + ".npz"))
    arrays = {phase + "__" + key: values for phase, fields in phases.items() for key, values in fields.items()}
    arrays.update({"seed_check__" + phase + "__" + key: values for phase, fields in checks.items() for key, values in fields.items()})
    with data_path.open("xb") as stream:
        np.savez_compressed(stream, **arrays)
    csv_path = owned(output / (name + ".csv"))
    with csv_path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=next(curve_rows(phases, context.population_weights, context.screening_resource_weights, context.ifr, context.yll_per_infection)).keys())
        writer.writeheader()
        writer.writerows(curve_rows(phases, context.population_weights, context.screening_resource_weights, context.ifr, context.yll_per_infection))
    return {"arrays": record(data_path), "curves": record(csv_path)}


def run_examples():
    from experiments.first_opt_screening_dynamics.configuration import load_settings
    from experiments.first_opt_screening_dynamics.model import build_experiment_context, evaluate_buffer_states, evaluate_fixed_states
    from experiments.first_opt_screening_dynamics.optimization import optimize_vaccination
    config = load_config()
    output, log = owned(config["output_root"]), owned(config["log_root"])
    if output.exists():
        raise FileExistsError("preserve the existing run; use --check-only to inspect it")
    output.mkdir(parents=True)
    log.mkdir(parents=True, exist_ok=True)
    for name in ("TMP", "TEMP", "TMPDIR", "MPLCONFIGDIR", "XDG_CACHE_HOME", "XDG_CONFIG_HOME", "XDG_DATA_HOME", "NUMBA_CACHE_DIR"):
        cache = owned(log / "runtime" / name.lower()); cache.mkdir(parents=True, exist_ok=True); os.environ[name] = str(cache)
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[name] = "1"
    started, cpu_started = time.perf_counter(), time.process_time()
    print("Verifying the saved v6 source case", flush=True)
    source = load_source(config)
    settings = load_settings(owned(config["source_config"]))
    context = build_experiment_context(settings, config["r0"])
    zero = np.zeros(8); zero_screening = np.zeros(4)
    on = source["initial_screening"]; transitional = source["transitional_screening"]
    if not np.isclose(context.screening_resource_weights @ on, config["initial_screening_total"], atol=1e-8):
        raise ValueError("source NPI-on allocation violates its saved total")
    print("Simulating the shared NPI-on phase", flush=True)
    initial, initial_diagnostics = simulate_phase(context, settings, config, zero, zero, zero, on, initial=True)
    first = initial["cumulative"][-1]
    first_time = float(initial["time_days"][-1])
    strict_first, strict_open = evaluate_fixed_states(context, settings, on, strict=True)
    print("Finding minimum vaccination at the simulated first endpoint", flush=True)
    vaccine = optimize_vaccination(context, settings, "cumulative_infections", config["r0_index"], config["total_index"], first)
    if not vaccine["success"] or vaccine["status"] != "validated_minimum" or any(error is not None for error in vaccine["errors"]):
        raise RuntimeError("minimum-vaccine search did not pass its numerical checks")
    coverage = np.asarray(vaccine["coverage_equivalent_by_age"])
    protection = np.asarray(vaccine["effective_protection_by_age"])
    kernel = context.model.infectiousness_kernel
    factor = np.power(context.model.screening_unit_survival, on[context.model_age_to_screening_group][None, :])[:len(kernel)]
    screened_kernel = kernel * factor
    rollout = vaccination_rollout(first, coverage, settings.vaccination.efficacy, on, context.model.transmission_matrix, -np.log1p(-screened_kernel).sum(axis=0), screened_kernel.sum(axis=0), duration_days=config["vaccination_days"], sample_days=config["sample_days"], offset=first_time)
    cases = {}
    for name in CASES:
        print("Simulating " + name + " and its smaller-seed check", flush=True)
        runs = []
        for seed in (config["seed_fraction"], config["check_seed_fraction"]):
            if name == "vaccination_30d":
                final, diag = simulate_phase(context, settings, config, first, protection, coverage, zero_screening, offset=first_time + config["vaccination_days"], seed_fraction=seed)
                runs.append(({"initial_npi": initial, "vaccination": rollout, "post_withdrawal": final}, {"initial_npi": initial_diagnostics, "post_withdrawal": diag}))
            else:
                middle, middle_diag = simulate_phase(context, settings, config, first, zero, zero, transitional, offset=first_time, seed_fraction=seed)
                final, diag = simulate_phase(context, settings, config, middle["cumulative"][-1], zero, zero, zero_screening, offset=float(middle["time_days"][-1]), seed_fraction=seed)
                runs.append(({"initial_npi": initial, "transitional_npi": middle, "post_withdrawal": final}, {"initial_npi": initial_diagnostics, "transitional_npi": middle_diag, "post_withdrawal": diag}))
        phases, diagnostics = runs[0]
        checks, check_diagnostics = runs[1]
        difference = float(np.max(np.abs(phases["post_withdrawal"]["cumulative"][-1] - checks["post_withdrawal"]["cumulative"][-1])))
        if difference > config["seed_endpoint_tolerance"]:
            raise RuntimeError("finite-seed endpoints exceed the declared sensitivity tolerance")
        cases[name] = {**write_case(output, name, phases, checks, context), "phase_order": list(phases), "phase_times": {key: [float(a["time_days"][0]), float(a["time_days"][-1])] for key, a in phases.items()}, "diagnostics": diagnostics, "seed_check_diagnostics": check_diagnostics, "seed_final_max_age_difference": difference, "final_cumulative_infections_fraction": float(context.population_weights @ phases["post_withdrawal"]["cumulative"][-1])}
    buffer_reference = evaluate_buffer_states(context, settings, first, transitional, strict=True)
    metadata = {"schema_version": "1.0", "study": config["study"], "version": config["version"], "created_at_utc": datetime.now(timezone.utc).isoformat(), "config": config, "code_records": [record(CONFIG), record(__file__), record(Path(__file__).with_name("__init__.py")), record("experiments/screening_penalty_case_study/trajectories.py")], "source": source, "population_weights": context.population_weights, "population_counts": context.population_counts, "screening_weights": context.screening_resource_weights, "age_labels": context.mixing.age_labels, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection, "open_transmission_matrix": context.open_parameters.transmission_matrix, "open_effective_infectiousness": context.open_parameters.effective_infectiousness, "vaccination": vaccine, "cases": cases, "reference_diagnostics": {"source_analytical_first_by_age": strict_first, "simulated_first_by_age": first, "first_max_age_difference": float(np.max(np.abs(first - strict_first))), "no_continuation_open_reference_by_age": strict_open, "buffer_reference_from_simulated_first_by_age": buffer_reference}, "interpretation": {"terminal_separated": True, "later_seed_taken_from_remaining_susceptibles": True, "residual_terminal_infectious_tail_moved_to_removed": True, "vaccination_original_npi_retained_for30_days": True, "rollout_is_linear_coverage_equivalent_with_immediate_configured_efficacy": True, "minimum_vaccine_recomputed_at_simulated_first_endpoint": True, "original_grid_and_figures_modified": False, "global_optimality_certified": False, "source_warnings": json.loads(source["row"]["qc_warnings"])}, "elapsed_seconds": time.perf_counter() - started, "local_cpu_seconds": time.process_time() - cpu_started}
    write_json(output / "metadata.json", metadata)
    validation = validate_artifacts(output)
    write_json(output / "validation.json", validation)
    write_json(log / "completion.json", {"status": "complete", "metadata": record(output / "metadata.json"), "validation": record(output / "validation.json"), "elapsed_seconds": metadata["elapsed_seconds"], "local_cpu_seconds": metadata["local_cpu_seconds"]})
    return validation


def validate_artifacts(output=None):
    from experiments.first_opt_screening_dynamics.configuration import code_sha256
    config = load_config(); output = owned(config["output_root"] if output is None else output)
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    if code_sha256(owned(config["source_config"])) != metadata["source"]["source_code_sha256"]:
        raise ValueError("the frozen source model/configuration identity changed")
    for item in [*metadata["code_records"], *metadata["source"]["input_records"]]:
        if record(item["path"]) != item:
            raise ValueError("source or code identity changed: " + item["path"])
    weights = np.asarray(metadata["population_weights"]); screening_weights = np.asarray(metadata["screening_weights"])
    vaccination = metadata["vaccination"]
    if vaccination["rt_after_vaccination"] > vaccination["rt_target"] + 1e-8:
        raise ValueError("minimum vaccination failed its original reopened Rt target")
    checks = []; first_copies = []
    for name, order in CASES.items():
        case = metadata["cases"][name]
        for kind in ("arrays", "curves"):
            if record(case[kind]["path"]) != case[kind]:
                raise ValueError("trajectory bytes changed")
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            phases = {phase: {key: saved[phase + "__" + key] for key in SAMPLED} for phase in order}
            first_copies.append(phases["initial_npi"]["cumulative"].copy())
            previous = None
            for phase, a in phases.items():
                if np.any(np.diff(a["time_days"]) <= 0) or any(not np.isfinite(values).all() for values in a.values()):
                    raise ValueError("non-finite trajectory or non-increasing within-phase time")
                if any(np.any(a[key] < -1e-10) or np.any(a[key] > 1 + 1e-10) for key in ("susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage", "screening_rates")):
                    raise ValueError("physical fraction outside [0,1]")
                if not np.allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1, atol=2e-11, rtol=0) or not np.allclose(a["cumulative"], a["infectious"] + a["removed"], atol=2e-11, rtol=0):
                    raise ValueError("vaccination must conserve mass without becoming an infection")
                if np.any(np.diff(a["cumulative"], axis=0) < -1e-12):
                    raise ValueError("cumulative infections decrease")
                if previous is not None:
                    seed = np.zeros(8) if phase == "vaccination" else np.asarray(case["diagnostics"][phase]["imported_infections_by_age"])
                    if not np.allclose(a["cumulative"][0], previous + seed, atol=1e-12, rtol=0):
                        raise ValueError("phase transition changed the inherited cumulative state")
                previous = a["cumulative"][-1]
                if phase != "vaccination":
                    d = case["diagnostics"][phase]
                    if not d["converged"] or d["terminal_successive_windows"] != 2 or not 0 <= d["terminal_remaining_infections_bound"] <= config["increment_tolerance"]:
                        raise ValueError("a phase lacks two terminal windows and a future-incidence bound")
            if name == "vaccination_30d":
                a = phases["vaccination"]; coverage = np.asarray(vaccination["coverage_equivalent_by_age"])
                if a["phase_time_days"][-1] != 30 or not np.allclose(a["vaccination_coverage"], a["phase_time_days"][:, None] / 30 * coverage, atol=1e-12, rtol=0) or not np.allclose(a["protected"], vaccination["efficacy"] * a["vaccination_coverage"], atol=1e-12, rtol=0):
                    raise ValueError("the30-day rollout or its protection is inconsistent")
                if not np.allclose(a["screening_rates"], metadata["source"]["initial_screening"], atol=0, rtol=0):
                    raise ValueError("original NPI must remain throughout vaccination")
            else:
                if any(np.any(a["vaccination_coverage"] != 0) or np.any(a["protected"] != 0) for a in phases.values()):
                    raise ValueError("no-vaccine pathway contains vaccine protection")
                if not np.allclose(phases["transitional_npi"]["screening_rates"], metadata["source"]["transitional_screening"], atol=0, rtol=0):
                    raise ValueError("transitional NPI differs from the curated source policy")
            if np.any(phases["post_withdrawal"]["screening_rates"] != 0):
                raise ValueError("NPI was not fully withdrawn")
            last_check = saved["seed_check__post_withdrawal__cumulative"][-1]
            for check_diagnostics in case["seed_check_diagnostics"].values():
                if not check_diagnostics["converged"] or check_diagnostics["terminal_successive_windows"] != 2 or not 0 <= check_diagnostics["terminal_remaining_infections_bound"] <= config["increment_tolerance"]:
                    raise ValueError("the smaller-seed check lacks a valid terminal bound")
            if np.max(np.abs(previous - last_check)) > config["seed_endpoint_tolerance"]:
                raise ValueError("seed sensitivity exceeds the declared tolerance")
            expected_rows = list(curve_rows(phases, weights, screening_weights, np.asarray(metadata["ifr"]), np.asarray(metadata["yll_per_infection"])))
        with owned(case["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != len(expected_rows):
            raise ValueError("CSV sampling differs from the age-resolved arrays")
        for actual, expected in zip(rows, expected_rows, strict=True):
            if any(actual[key] != value if isinstance(value, str) else not np.isclose(float(actual[key]), value, rtol=1e-13, atol=1e-12) for key, value in expected.items()):
                raise ValueError("CSV aggregate differs from independently checked age states")
        checks.append({"case": name, "samples": len(rows), "seed_endpoint_max_age_difference": case["seed_final_max_age_difference"]})
    if not np.array_equal(*first_copies):
        raise ValueError("the two paths do not share the same initial trajectory")
    return {"status": "valid_with_warnings", "error_count": 0, "errors": [], "metadata": record(output / "metadata.json"), "cases": checks, "source_warnings_retained": metadata["interpretation"]["source_warnings"], "global_optimality_certified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    result = validate_artifacts() if args.check_only else run_examples()
    print(json.dumps(result, default=plain, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
