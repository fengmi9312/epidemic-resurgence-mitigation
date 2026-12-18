"""Check two first-final policies with a smaller seed, preserving the main run."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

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
from .artifacts import provenance, write_json, write_npz
from .configuration import DEFAULT_CONFIG, load_settings, writable
from .trajectories import _outcome_arrays, _simulate_phase
from .validation import validate_natural_removal_arrays


KEYS = ("cde00a827da1da0fc303", "976248299f02d7bbc5f2")
SEED = 1e-12
INITIAL_HORIZON_DAYS = 10000.0


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _check(root, hashes):
    for name, expected in hashes.items():
        if sha256_file(root / name) != expected:
            raise ValueError(f"preserved artifact changed: {name}")


def _worker(config_path, policy, source):
    settings = load_settings(Path(config_path))
    key = policy["trajectory_key"]
    path = settings.output_root / "first_final/seed_checks" / f"{key}_seed_1e-12.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as arrays:
            if json.loads(str(arrays["provenance_json"].item())) != source:
                raise ValueError("supplemental seed trajectory provenance mismatch")
            diagnostic = json.loads(str(arrays["diagnostics_json"].item()))
    else:
        started = time.perf_counter()
        context = build_experiment_context(settings.base, settings.r0)
        first = PolicyEvaluator(context, settings.base).evaluate(policy["screening_rates"], strict=True).cumulative_states[0]
        model = context.model
        natural = np.asarray(model.removal_survival)
        arrays, diagnostic = _simulate_phase(model.transmission_matrix, model.infectiousness_kernel, natural, natural,
                                             first, np.full_like(first, SEED), time_step_days=settings.base.model.time_step_days,
                                             sample_days=settings.sample_days, max_phase_days=INITIAL_HORIZON_DAYS, extend_horizon=True)
        _outcome_arrays(arrays, context)
        diagnostic["elapsed_seconds"] = time.perf_counter() - started
        diagnostic["final_absolute_totals"] = {metric: float(arrays[f"{metric}_by_age"][-1].sum()) for metric in OBJECTIVES}
        payload = {f"npi_off_{name}": value for name, value in arrays.items()}
        payload.update(screening_rates=np.asarray(policy["screening_rates"]), population_counts=context.population_counts,
                       ifr=context.ifr, yll_per_infection=context.yll_per_infection, age_labels=np.asarray(context.mixing.age_labels),
                       provenance_json=np.asarray(json.dumps(source, sort_keys=True)),
                       diagnostics_json=np.asarray(json.dumps(diagnostic, sort_keys=True, allow_nan=False)))
        write_npz(path, payload)
    return {"policy_id": policy["policy_id"], "trajectory_key": key, "seed": SEED, "file": path.name,
            "sha256": sha256_file(path), "diagnostics": diagnostic}


def run(config_path=DEFAULT_CONFIG):
    settings = load_settings(Path(config_path))
    addon = settings.output_root / "first_final"
    root = writable(addon / "seed_checks")
    root.mkdir(parents=True, exist_ok=True)
    log = writable(settings.log_root / "first_final/seed_checks.log")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", force=True,
                        handlers=[logging.FileHandler(log, encoding="utf-8"), logging.StreamHandler()])
    started = time.perf_counter()
    original = _read(addon / "metadata.json")
    original_receipt = _read(addon / "validation.json")
    if original_receipt["status"] != "invalid" or original_receipt["error_count"] != 5:
        raise ValueError("this supplement targets the recorded five sensitivity errors")
    affected = {message.split("/")[0] for message in original_receipt["errors"]}
    if affected != set(KEYS) or any("importation sensitivity" not in message for message in original_receipt["errors"]):
        raise ValueError("the source exception is not the expected two-policy seed sensitivity")
    preserved = dict(original["aggregate_files"])
    preserved.update({row["file"]: row["sha256"] for row in original["trajectory_files"]})
    preserved.update({row["file"]: row["sha256"] for row in original["optimization_files"]})
    preserved["metadata.json"] = sha256_file(addon / "metadata.json")
    _check(addon, preserved)
    _check(settings.output_root, original["source_artifact_hashes"])
    scientific = provenance(settings, "trajectories")
    if scientific != original["provenance"]["trajectories"]:
        raise ValueError("scientific trajectory provenance changed")
    source = {"preserved_addon_artifacts": preserved, "preserved_original_artifacts": original["source_artifact_hashes"],
              "original_addon_validation": original_receipt, "trajectory_provenance": scientific,
              "driver_file": Path(__file__).resolve().relative_to(PROJECT_ROOT).as_posix(), "driver_sha256": sha256_file(Path(__file__)),
              "main_seed": settings.importation_fraction, "existing_check_seed": settings.check_importation_fraction,
              "supplemental_seed": SEED, "initial_horizon_days": INITIAL_HORIZON_DAYS, "maximum_horizon_days": 64 * INITIAL_HORIZON_DAYS,
              "sample_days": settings.sample_days, "time_step_days": settings.base.model.time_step_days}
    policies = [row for row in _read(addon / "selected_policies.json")["policies"] if row["trajectory_key"] in KEYS]
    metadata = {"schema_version": "1.0", "status": "running", "source": source, "files": []}
    write_json(root / "metadata.json", metadata)
    records = []
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = [pool.submit(_worker, str(settings.config_path), row, source) for row in policies]
        for future in as_completed(futures):
            record = future.result()
            records.append(record)
            metadata["files"] = records
            write_json(root / "metadata.json", metadata)
            logging.info("Seed check complete: %s, day %.1f, converged=%s", record["policy_id"], record["diagnostics"]["terminal_day"], record["diagnostics"]["converged"])
    context = build_experiment_context(settings.base, settings.r0)
    errors, comparisons = [], []
    for record in records:
        policy = next(row for row in policies if row["trajectory_key"] == record["trajectory_key"])
        with np.load(root / record["file"], allow_pickle=False) as fresh, np.load(addon / "trajectories" / f"{record['trajectory_key']}.npz", allow_pickle=False) as old:
            errors.extend(f"{record['trajectory_key']}: {message}" for message in validate_natural_removal_arrays(fresh, context, "npi_off"))
            old_diagnostic = json.loads(str(old["diagnostics_json"].item()))
            if not record["diagnostics"]["converged"] or not old_diagnostic["seed_check"]["converged"]:
                errors.append(f"{record['trajectory_key']}: at least one small-seed trajectory is unconverged")
            differences = {}
            for metric in OBJECTIVES:
                before = float(old[f"seed_check_{metric}_by_age"][-1].sum())
                after = float(fresh[f"npi_off_{metric}_by_age"][-1].sum())
                reference = policy["evaluation"]["phases"]["second"]["absolute_totals"][metric]
                differences[metric] = abs(before - after) / reference
                if differences[metric] > settings.relative_final_tolerance:
                    errors.append(f"{record['trajectory_key']}/{metric}: 1e-10 versus 1e-12 sensitivity exceeds tolerance")
            comparisons.append({"policy_id": policy["policy_id"], "trajectory_key": record["trajectory_key"],
                                "existing_1e10_terminal_day": old_diagnostic["seed_check"]["terminal_day"],
                                "new_1e12_terminal_day": record["diagnostics"]["terminal_day"], "relative_differences": differences,
                                "status": "passed" if max(differences.values()) <= settings.relative_final_tolerance else "failed"})
    _check(addon, preserved)
    _check(settings.output_root, source["preserved_original_artifacts"])
    if sha256_file(Path(__file__)) != source["driver_sha256"]:
        errors.append("supplemental driver changed during execution")
    receipt = {"schema_version": "1.0", "status": "invalid" if errors else "valid", "scope": "supplemental_1e10_vs_1e12_only",
               "validated_at_utc": datetime.now(timezone.utc).isoformat(), "error_count": len(errors), "errors": errors,
               "trajectory_count": len(records), "relative_tolerance": settings.relative_final_tolerance, "comparisons": comparisons,
               "original_addon_validation_status_preserved": original_receipt["status"],
               "original_addon_validation_errors_preserved": original_receipt["errors"],
               "original_artifact_count_checked": len(source["preserved_original_artifacts"]), "addon_artifact_count_checked": len(preserved),
               "interpretation": "Smaller-seed agreement does not replace the original 1e-8 curves or reclassify the original invalid seed-pair receipt."}
    write_json(root / "validation.json", receipt)
    metadata.update(status="complete" if not errors else "invalid", files=records,
                    validation_sha256=sha256_file(root / "validation.json"), elapsed_seconds=time.perf_counter() - started)
    write_json(root / "metadata.json", metadata)
    logging.info("Supplement complete: %s, %d errors, %.1f seconds", metadata["status"], len(errors), metadata["elapsed_seconds"])
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    result = run(parser.parse_args().config)
    if result["error_count"]:
        raise SystemExit(1)
