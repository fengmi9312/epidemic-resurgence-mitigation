"""Add two complete small-seed checks without rewriting the original study.

The original 1e-8 primary trajectories and their validation remain authoritative
records of that run. This supplemental experiment extends one previously
truncated 1e-10 check and compares it with 1e-12 using the unchanged simulator.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import logging
import multiprocessing
from pathlib import Path
import time

import numpy as np

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from .artifacts import provenance, trajectory_key, write_json, write_npz
from .configuration import DEFAULT_CONFIG, load_settings, writable
from .trajectories import _outcome_arrays, _simulate_phase
from .validation import validate_natural_removal_arrays


POLICY_KEY = "183ee9b6eb9ea52cc3ce"
SEEDS = (1e-10, 1e-12)
INITIAL_HORIZON_DAYS = 10000.0
OVERLAP_FRACTION_TOLERANCE = 1e-10


def _source_record(settings) -> dict:
    """Lock the original scientific inputs, optimizer outputs and trajectories."""
    root = settings.output_root
    metadata = json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))
    original_path = root / "trajectories" / f"{POLICY_KEY}.npz"
    with np.load(original_path, allow_pickle=False) as original:
        original_source = json.loads(str(original["provenance_json"].item()))
        rates = original["screening_rates"].copy()
    current_source = provenance(settings, "trajectories")
    if original_source != current_source or trajectory_key(rates) != POLICY_KEY:
        raise ValueError("original trajectory scientific provenance or strategy has changed")
    if len(metadata["trajectory_files"]) != 46:
        raise ValueError("the complete original set of 46 trajectories must be present")
    preserved = {item["file"]: item["sha256"] for item in metadata["trajectory_files"]}
    preserved.update(metadata["aggregate_files"])
    preserved.update({f"optimization/{item['objective']}.json": item["sha256"] for item in metadata["optimization_files"]})
    preserved["validation.json"] = sha256_file(root / "validation.json")
    preserved["run_metadata.json"] = sha256_file(root / "run_metadata.json")
    for relative, expected in preserved.items():
        if sha256_file(root / relative) != expected:
            raise ValueError(f"original artifact hash mismatch: {relative}")
    return {
        "component": "screening_penalty_seed_extension",
        "original_trajectory_provenance": original_source,
        "original_trajectory_file": original_path.relative_to(PROJECT_ROOT).as_posix(),
        "original_trajectory_sha256": sha256_file(original_path),
        "preserved_original_artifacts": preserved,
        "driver_file": Path(__file__).resolve().relative_to(PROJECT_ROOT).as_posix(),
        "driver_sha256": sha256_file(Path(__file__)),
        "screening_rates": rates.tolist(),
        "trajectory_key": POLICY_KEY,
        "primary_importation_fraction_unchanged": settings.importation_fraction,
    }


def _relative_differences(left, right, weights, reference) -> dict:
    return {metric: abs(float(weights[metric] @ (left - right))) / float(reference[metric]) for metric in OBJECTIVES}


def _extension_worker(config_path: str, seed: float, source: dict) -> dict:
    settings = load_settings(Path(config_path))
    destination = writable(settings.output_root / "extensions" / f"{POLICY_KEY}_seed_{seed:.0e}.npz")
    execution = {
        "phase": "npi_off", "importation_fraction": seed,
        "initial_horizon_days": INITIAL_HORIZON_DAYS, "maximum_horizon_days": INITIAL_HORIZON_DAYS * 64,
        "time_step_days": settings.base.model.time_step_days, "sample_days": settings.sample_days,
        "initial_state": "strict first final as natural removals, per-capita seed deducted from susceptible mass",
        "replay": "full phase from time zero; original daily samples do not contain resumable infection-age state",
    }
    run_source = {**source, "execution_override": execution}
    if destination.exists():
        with np.load(destination, allow_pickle=False) as saved:
            if json.loads(str(saved["provenance_json"].item())) != run_source:
                raise ValueError(f"existing supplemental trajectory has different provenance: {destination}")
            diagnostics = json.loads(str(saved["diagnostics_json"].item()))
        return {"seed": seed, "file": destination.name, "sha256": sha256_file(destination), "diagnostics": diagnostics, "resumed": True}
    started = time.perf_counter()
    context = build_experiment_context(settings.base, settings.r0)
    evaluation = PolicyEvaluator(context, settings.base).evaluate(source["screening_rates"], strict=True)
    first = evaluation.cumulative_states[0]
    model = context.model
    natural = np.asarray(model.removal_survival)
    arrays, diagnostics = _simulate_phase(
        model.transmission_matrix, model.infectiousness_kernel, natural, natural, first, np.full_like(first, seed),
        time_step_days=settings.base.model.time_step_days, sample_days=settings.sample_days,
        max_phase_days=INITIAL_HORIZON_DAYS, extend_horizon=True,
    )
    _outcome_arrays(arrays, context)
    final = arrays["cumulative_fraction_by_age"][-1]
    diagnostics["elapsed_seconds"] = time.perf_counter() - started
    diagnostics["final_normalized_totals"] = {metric: float(context.objective_weights[metric] @ final) for metric in OBJECTIVES}
    diagnostics["relative_errors_vs_strict"] = {metric: abs(diagnostics["final_normalized_totals"][metric] / evaluation.normalized_totals[metric][1] - 1.0) for metric in OBJECTIVES}
    payload = {f"npi_off_{name}": value for name, value in arrays.items()}
    payload.update(screening_rates=np.asarray(source["screening_rates"]), age_labels=np.asarray(context.mixing.age_labels),
                   population_counts=context.population_counts, ifr=context.ifr, yll_per_infection=context.yll_per_infection,
                   provenance_json=np.asarray(json.dumps(run_source, sort_keys=True)),
                   diagnostics_json=np.asarray(json.dumps(diagnostics, sort_keys=True, allow_nan=False)))
    write_npz(destination, payload)
    return {"seed": seed, "file": destination.name, "sha256": sha256_file(destination), "diagnostics": diagnostics, "resumed": False}


def _validate_extensions(settings, source: dict, records: list[dict]) -> dict:
    context = build_experiment_context(settings.base, settings.r0)
    evaluation = PolicyEvaluator(context, settings.base).evaluate(source["screening_rates"], strict=True)
    reference = {metric: evaluation.normalized_totals[metric][1] for metric in OBJECTIVES}
    errors = []
    finals = {}
    extended_times = extended_cumulative = extended_removed = None
    for record in records:
        path = settings.output_root / "extensions" / record["file"]
        if sha256_file(path) != record["sha256"]:
            errors.append(f"supplemental file hash mismatch: {path.name}")
        with np.load(path, allow_pickle=False) as arrays:
            saved_source = json.loads(str(arrays["provenance_json"].item()))
            if any(saved_source.get(name) != value for name, value in source.items()):
                errors.append(f"{record['seed']}: supplemental provenance differs from its locked source")
            errors.extend(f"{record['seed']}: {message}" for message in validate_natural_removal_arrays(arrays, context, "npi_off"))
            diagnostics = json.loads(str(arrays["diagnostics_json"].item()))
            if not diagnostics["converged"]:
                errors.append(f"{record['seed']}: extended trajectory has not converged")
            first = evaluation.cumulative_states[0]
            if not np.allclose(arrays["npi_off_cumulative_fraction_by_age"][0], first + record["seed"], atol=1e-12, rtol=0.0):
                errors.append(f"{record['seed']}: initial imported infection mass is inconsistent")
            if not np.allclose(arrays["npi_off_natural_removed_fraction_by_age"][0], first, atol=1e-12, rtol=0.0):
                errors.append(f"{record['seed']}: prior first-final natural removals are inconsistent")
            finals[record["seed"]] = arrays["npi_off_cumulative_fraction_by_age"][-1].copy()
            if record["seed"] == SEEDS[0]:
                extended_times = arrays["npi_off_time_days"].copy()
                extended_cumulative = arrays["npi_off_cumulative_fraction_by_age"].copy()
                extended_removed = arrays["npi_off_natural_removed_fraction_by_age"].copy()
    with np.load(PROJECT_ROOT / source["original_trajectory_file"], allow_pickle=False) as original:
        original_diagnostics = json.loads(str(original["diagnostics_json"].item()))
        original_main = original["npi_off_cumulative_fraction_by_age"][-1]
        original_check = original["seed_check_cumulative_fraction_by_age"][-1]
        original_times = original["seed_check_time_days"]
        length = len(original_times)
        overlap = {"sample_count": length, "through_day": float(original_times[-1]), "fraction_tolerance": OVERLAP_FRACTION_TOLERANCE}
        overlap["time_axis_identical"] = bool(np.array_equal(extended_times[:length], original_times))
        overlap["max_cumulative_fraction_difference"] = float(np.max(np.abs(extended_cumulative[:length] - original["seed_check_cumulative_fraction_by_age"])))
        overlap["max_natural_removed_fraction_difference"] = float(np.max(np.abs(extended_removed[:length] - original["seed_check_natural_removed_fraction_by_age"])))
        overlap["passed"] = overlap["time_axis_identical"] and max(overlap["max_cumulative_fraction_difference"], overlap["max_natural_removed_fraction_difference"]) <= OVERLAP_FRACTION_TOLERANCE
        if not overlap["passed"]:
            errors.append("extended 1e-10 trajectory does not reproduce the original overlapping samples")
        original_pair = _relative_differences(original_main, original_check, context.objective_weights, reference)
        completed_original_pair = _relative_differences(original_main, finals[SEEDS[0]], context.objective_weights, reference)
    refined_pair = _relative_differences(finals[SEEDS[0]], finals[SEEDS[1]], context.objective_weights, reference)
    refined_passed = all(value <= settings.relative_final_tolerance for value in refined_pair.values())
    if not refined_passed:
        errors.append("the 1e-10 versus 1e-12 pair still exceeds the unchanged importation tolerance")
    for relative, expected in source["preserved_original_artifacts"].items():
        if sha256_file(settings.output_root / relative) != expected:
            errors.append(f"original artifact was modified during supplemental run: {relative}")
    if provenance(settings, "trajectories") != source["original_trajectory_provenance"] or sha256_file(Path(__file__)) != source["driver_sha256"]:
        errors.append("scientific source or extension driver changed during execution")
    original_validation = json.loads((settings.output_root / "validation.json").read_text(encoding="utf-8"))
    original_passed = original_diagnostics["seed_check"]["converged"] and all(value <= settings.relative_final_tolerance for value in original_pair.values())
    return {
        "schema_version": "1.0", "scope": "supplemental_small_seed_extension_only",
        "status": "valid" if not errors else "invalid", "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "trajectory_key": POLICY_KEY, "relative_tolerance": settings.relative_final_tolerance,
        "error_count": len(errors), "errors": errors, "original_artifact_count_checked": len(source["preserved_original_artifacts"]),
        "original_full_validation_status_preserved": original_validation["status"],
        "original_full_validation_errors_preserved": original_validation["errors"],
        "original_main_check_pair": {"status": "passed" if original_passed else "failed", "check_converged": original_diagnostics["seed_check"]["converged"], "relative_differences": original_pair},
        "original_main_vs_completed_1e10": {"status": "passed" if all(value <= settings.relative_final_tolerance for value in completed_original_pair.values()) else "failed", "relative_differences": completed_original_pair},
        "completed_1e10_vs_1e12": {"status": "passed" if refined_passed else "failed", "relative_differences": refined_pair},
        "original_1e10_overlap": overlap,
        "interpretation": "Supplemental convergence does not override the original failed seed-pair check or replace any shared 1e-8 primary trajectory.",
    }


def run(config_path: Path = DEFAULT_CONFIG) -> dict:
    settings = load_settings(config_path)
    source = _source_record(settings)
    output = writable(settings.output_root / "extensions")
    output.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=[logging.FileHandler(writable(settings.log_root / "seed_extension.log"), encoding="utf-8"), logging.StreamHandler()], force=True)
    metadata = {"status": "running", "scope": "supplemental_small_seed_extension_only", "started_at_utc": datetime.now(timezone.utc).isoformat(), "source": source, "seeds": list(SEEDS), "initial_horizon_days": INITIAL_HORIZON_DAYS, "worker_count": 2, "files": []}
    write_json(output / "metadata.json", metadata)
    started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = {pool.submit(_extension_worker, str(settings.config_path), seed, source): seed for seed in SEEDS}
        for future in as_completed(futures):
            record = future.result()
            metadata["files"].append(record)
            write_json(output / "metadata.json", metadata)
            logging.info("Completed seed %.0e: converged=%s, terminal_day=%.0f, elapsed=%.1f s", record["seed"], record["diagnostics"]["converged"], record["diagnostics"]["terminal_day"], record["diagnostics"]["elapsed_seconds"])
    receipt = _validate_extensions(settings, source, metadata["files"])
    write_json(output / "validation.json", receipt)
    metadata.update(status="complete" if receipt["status"] == "valid" else "failed", completed_at_utc=datetime.now(timezone.utc).isoformat(), elapsed_seconds=time.perf_counter() - started, validation_sha256=sha256_file(output / "validation.json"))
    write_json(output / "metadata.json", metadata)
    logging.info("Supplemental validation: %s; original seed-pair status remains %s", receipt["status"], receipt["original_main_check_pair"]["status"])
    if receipt["error_count"]:
        raise RuntimeError(f"supplemental validation failed: {receipt['errors']}")
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    args = parser.parse_args()
    print(json.dumps(run(args.config), indent=2))


if __name__ == "__main__":
    main()
