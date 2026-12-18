"""Compute the 24 v6 screening boundary surfaces at R0=3 or R0=9."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import logging
import multiprocessing
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings, sha256_file
from experiments.free_screening_dynamics.model import build_experiment_context
from .model import PHASES, boundary_cases, evaluate_case


CONFIG = PROJECT_ROOT / "config" / "experiments" / "free_screening_dynamics_v6.json"
R0 = 3.0


def _grid_count(value: int) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or not 2 <= value <= 101:
        raise ValueError("grid_count must be an integer from 2 through 101")
    return value


def output_root(grid_count: int = 101, r0: float = R0) -> Path:
    count = _grid_count(grid_count)
    if r0 not in (3.0, 9.0):
        raise ValueError("the named v6 boundary grids use R0=3 or R0=9")
    suffix = "" if count == 101 else f"_grid_{count}"
    return PROJECT_ROOT / "outputs" / "screening_boundary_grid" / f"v6_r0_{r0:g}{suffix}"


def _writable(path: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"write escapes project root: {path}")
    for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"):
        if resolved.is_relative_to(PROJECT_ROOT / name):
            raise ValueError(f"write enters read-only data: {path}")
    return resolved


def write_json(path: Path, payload: dict) -> None:
    destination = _writable(path)
    temporary = _writable(destination.with_suffix(destination.suffix + ".tmp"))
    _writable(destination.parent).mkdir(parents=True, exist_ok=True)
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temporary, destination)


def case_filename(case) -> str:
    return f"case_{case.case_id:02d}.npz"


def provenance(settings) -> dict:
    paths = set((PROJECT_ROOT / "src").rglob("*.py"))
    paths.update(Path(__file__).with_name(name) for name in ("__init__.py", "run.py", "model.py", "validation.py"))
    paths.update(PROJECT_ROOT / relative for relative in (
        "experiments/free_screening_dynamics/model.py",
        "experiments/free_screening_dynamics/configuration.py",
        "experiments/second_wave_dynamics/configuration.py",
        "experiments/screening_profiles.py",
    ))
    code = {path.relative_to(PROJECT_ROOT).as_posix(): sha256_file(path) for path in sorted(paths)}
    inputs = {key: {"path": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(path)} for key, path in settings.input_paths.items()}
    for key in ("mixing_validation", "risk_validation"):
        receipt = json.loads(settings.input_paths[key].read_text(encoding="utf-8"))
        if receipt.get("status") != "valid":
            raise ValueError(f"input validation must be valid: {key}")
    return {
        "config_path": CONFIG.relative_to(PROJECT_ROOT).as_posix(),
        "config_sha256": sha256_file(CONFIG),
        "code_sha256": hashlib.sha256(json.dumps(code, sort_keys=True).encode()).hexdigest(),
        "code_files": code,
        "inputs": inputs,
    }


def _run_case(case_id: int, grid_count: int, source: dict, r0: float = R0) -> dict:
    settings = load_settings(CONFIG)
    case = next(case for case in boundary_cases() if case.case_id == case_id)
    destination = _writable(output_root(grid_count, r0) / case_filename(case))
    axis = np.linspace(0.0, 1.0, grid_count)
    if destination.exists():
        with np.load(destination, allow_pickle=False) as saved:
            if json.loads(str(saved["provenance_json"].item())) != source or int(saved["case_id"]) != case_id or float(saved["r0"]) != r0 or not np.array_equal(saved["axis"], axis):
                raise ValueError(f"existing case has incompatible provenance or coordinates: {destination}")
            elapsed = float(saved["elapsed_seconds"])
        return {"case_id": case_id, "file": destination.name, "sha256": sha256_file(destination), "elapsed_seconds": elapsed, "resumed": True}
    start = time.perf_counter()
    context = build_experiment_context(settings, r0)
    arrays = evaluate_case(case, axis, context, settings)
    cumulative = arrays["cumulative_fraction"]
    infections = cumulative * context.population_counts
    elapsed = time.perf_counter() - start
    arrays.update(
        schema_version=np.asarray("1.0"), case_id=np.asarray(case.case_id),
        fixed_groups=np.asarray(case.fixed_groups), fixed_rates=np.asarray(case.fixed_rates),
        varying_groups=np.asarray(case.varying_groups), axis=axis,
        phase_labels=np.asarray(PHASES), age_labels=np.asarray(context.mixing.age_labels),
        screening_group_labels=np.asarray(context.screening_group_labels), objective_labels=np.asarray(OBJECTIVES),
        population_counts=context.population_counts, population_weights=context.population_weights,
        ifr=context.ifr, yll_per_infection=context.yll_per_infection,
        r0=np.asarray(r0), achieved_r0=np.asarray(context.achieved_r0),
        infections_by_age=infections, deaths_by_age=infections * context.ifr,
        yll_by_age=infections * context.yll_per_infection,
        provenance_json=np.asarray(json.dumps(source, sort_keys=True)), elapsed_seconds=np.asarray(elapsed),
    )
    _writable(destination.parent).mkdir(parents=True, exist_ok=True)
    temporary = _writable(destination.with_suffix(".npz.tmp"))
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    os.replace(temporary, destination)
    return {"case_id": case_id, "file": destination.name, "sha256": sha256_file(destination), "elapsed_seconds": elapsed, "resumed": False}


def _write_index(root: Path, settings, records: list[dict], grid_count: int) -> None:
    by_id = {record["case_id"]: record for record in records}
    rows = []
    labels = settings.screening.group_labels
    for case in boundary_cases():
        rows.append({
            "case_id": case.case_id,
            "fixed_group_1": labels[case.fixed_groups[0]], "fixed_rate_1": case.fixed_rates[0],
            "fixed_group_2": labels[case.fixed_groups[1]], "fixed_rate_2": case.fixed_rates[1],
            "axis_0_group": labels[case.varying_groups[0]], "axis_1_group": labels[case.varying_groups[1]],
            "grid_count": grid_count, "point_count": grid_count**2,
            "file": by_id[case.case_id]["file"], "sha256": by_id[case.case_id]["sha256"],
        })
    destination = _writable(root / "cases.csv")
    temporary = _writable(root / "cases.csv.tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, destination)


def run(*, workers: int = 8, grid_count: int = 101, r0: float = R0) -> dict:
    count = _grid_count(grid_count)
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    root = _writable(output_root(count, r0))
    root.mkdir(parents=True, exist_ok=True)
    log_root = _writable(PROJECT_ROOT / "logs" / "screening_boundary_grid" / root.name)
    log_root.mkdir(parents=True, exist_ok=True)
    _writable(log_root / "run.log")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=[logging.FileHandler(log_root / "run.log", encoding="utf-8"), logging.StreamHandler()], force=True)
    settings = load_settings(CONFIG)
    source = provenance(settings)
    cases = boundary_cases()
    metadata_path = root / "run_metadata.json"
    if metadata_path.exists():
        previous = json.loads(metadata_path.read_text(encoding="utf-8"))
        if previous.get("provenance") != source:
            raise ValueError("existing output tree has different provenance; preserve it and use matching code/inputs")
    started = time.perf_counter()
    metadata = {
        "schema_version": "1.0", "study": "screening_boundary_grid", "version": "v6", "status": "running",
        "r0": r0, "grid_count": count, "case_count": len(cases), "point_count": len(cases) * count**2,
        "scientific_parameters": {"region_code": settings.region_code, "contact_variant": settings.contact_variant, "model": asdict(settings.model), "screening": asdict(settings.screening)},
        "phase_labels": list(PHASES), "objective_labels": list(OBJECTIVES),
        "array_order": {"cumulative_fraction": ["axis_0", "axis_1", "phase", "model_age"], "totals": ["axis_0", "axis_1", "phase", "objective"]},
        "phase_contract": "NPI-on first terminal; NPI-off absolute cumulative second terminal after complete withdrawal, infinitesimal reintroduction on the major-outbreak branch",
        "grid_contract": "All six fixed-band pairs, each at (0,0),(0,1),(1,0),(1,1); both remaining bands independently span inclusive [0,1]; overlapping boundaries retained",
        "provenance": source, "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "runtime": {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform(), "workers": min(workers, len(cases)), "thread_environment": settings.thread_environment},
        "cases": [],
    }
    write_json(metadata_path, metadata)
    write_json(root / "validation.json", {"status": "pending", "reason": "run has not passed final validation"})
    records = []
    try:
        if workers == 1:
            for case in cases:
                records.append(_run_case(case.case_id, count, source, r0))
                logging.info("case %s complete (%s/%s)", case.case_id, len(records), len(cases))
        else:
            with ProcessPoolExecutor(max_workers=min(workers, len(cases)), mp_context=multiprocessing.get_context("spawn")) as pool:
                futures = {pool.submit(_run_case, case.case_id, count, source, r0): case.case_id for case in cases}
                for future in as_completed(futures):
                    records.append(future.result())
                    logging.info("case %s complete (%s/%s)", futures[future], len(records), len(cases))
        metadata["cases"] = sorted(records, key=lambda record: record["case_id"])
        metadata["compute_wall_seconds"] = time.perf_counter() - started
        metadata["summed_case_seconds"] = sum(record["elapsed_seconds"] for record in records)
        metadata["status"] = "computed"
        _write_index(root, settings, records, count)
        metadata["cases_csv_sha256"] = sha256_file(root / "cases.csv")
        write_json(metadata_path, metadata)
        from .validation import validate

        validation_started = time.perf_counter()
        receipt = validate(count, r0)
        metadata["validation_wall_seconds"] = time.perf_counter() - validation_started
        if receipt["status"] != "valid":
            raise RuntimeError(f"boundary grid failed validation: {receipt.get('errors')}")
        metadata["status"] = "complete"
        metadata["completed_at_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(metadata_path, metadata)
        logging.info("validated %s cases / %s points in %.1fs", len(cases), metadata["point_count"], time.perf_counter() - started)
        return metadata
    except Exception as exc:
        metadata.update(status="failed", error=str(exc))
        write_json(metadata_path, metadata)
        logging.exception("boundary grid failed")
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--grid-count", type=int, default=101, help="inclusive axis point count; non-101 grids use separate output trees")
    parser.add_argument("--r0", type=float, choices=(3.0, 9.0), default=R0)
    arguments = parser.parse_args()
    result = run(workers=arguments.workers, grid_count=arguments.grid_count, r0=arguments.r0)
    print(json.dumps({"status": result["status"], "points": result["point_count"], "output_root": str(output_root(arguments.grid_count, arguments.r0))}))


if __name__ == "__main__":
    main()
