"""Run and aggregate the formal local United States closure experiment."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import math
import importlib.metadata
import json
import logging
import multiprocessing
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, sha256_file


CELL_SCHEMA_VERSION = "1.0"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def write_json_atomic(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    os.replace(temporary, path)


def _atomic_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def _r0_key(r0: float) -> int:
    key = int(round(10.0 * float(r0)))
    if abs(key / 10.0 - float(r0)) > 1e-10:
        raise ValueError(f"R0 is not on the configured tenth grid: {r0}")
    return key


def cell_path(output_root: Path, objective: str, r0: float) -> Path:
    return output_root / "cells" / f"{objective}__r0_{_r0_key(r0):03d}.json"


def _cell_is_compatible(path: Path, identity: dict[str, Any], config_digest: str, source_digest: str) -> bool:
    if not path.is_file():
        return False
    try:
        with path.open("r", encoding="utf-8") as stream:
            payload = json.load(stream)
        return (
            payload.get("schema_version") == CELL_SCHEMA_VERSION
            and payload.get("status") == "complete"
            and payload.get("identity") == identity
            and payload.get("provenance") == {"config_sha256": config_digest, "code_sha256": source_digest}
            and payload.get("result", {}).get("objective") == identity["objective"]
        )
    except (OSError, ValueError, TypeError):
        return False


def _input_manifest(settings) -> list[dict[str, Any]]:
    manifest = []
    paths = dict(settings.input_paths)
    if settings.search.free_search_reference is not None:
        paths["free_search_reference"] = settings.search.free_search_reference[0]
    for name, path in paths.items():
        if not path.is_file():
            raise FileNotFoundError(f"required formal input is missing: {path}")
        manifest.append({"name": name, "path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)})
    return manifest


def _free_search_references(settings) -> dict[tuple[str, int], tuple[float, float, float]]:
    reference = settings.search.free_search_reference
    if reference is None:
        return {}
    path, expected_digest = reference
    if sha256_file(path) != expected_digest:
        raise ValueError("free-search reference summary differs from its configured SHA-256")
    policies = {}
    with path.open("r", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            objective = row["objective"]
            if objective not in settings.objectives:
                continue
            index = int(row["r0_index"])
            policy = tuple(float(row[f"second_opt_closure_{setting}"]) for setting in ("school", "work", "other"))
            key = (objective, index)
            if key in policies or not 0 <= index < len(settings.r0_values) or float(row["r0"]) != settings.r0_values[index]:
                raise ValueError(f"invalid or repeated free-search reference for {key}")
            if any(not math.isfinite(value) or not 0.0 <= value <= 1.0 for value in policy):
                raise ValueError(f"invalid closure coordinates in free-search reference for {key}")
            policies[key] = policy
    if len(policies) != settings.expected_cell_count:
        raise ValueError(f"free-search reference has {len(policies)} expected coordinates, need {settings.expected_cell_count}")
    return policies


def _git_state() -> dict[str, Any]:
    def command(*arguments: str) -> str | None:
        result = subprocess.run(["git", *arguments], cwd=PROJECT_ROOT, text=True, capture_output=True, check=False)
        return result.stdout.strip() if result.returncode == 0 else None

    status = command("status", "--porcelain", "--untracked-files=no")
    return {"commit": command("rev-parse", "HEAD"), "tracked_worktree_dirty": None if status is None else bool(status)}


def _runtime_provenance(workers: int) -> dict[str, Any]:
    versions = {}
    for package in ("numpy", "scipy"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    return {
        "created_at_utc": _utc_now(),
        "platform": platform.platform(),
        "python": sys.version,
        "packages": versions,
        "logical_cpu_count": os.cpu_count(),
        "workers": workers,
        "thread_environment": {name: os.environ.get(name) for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
        "git": _git_state(),
    }


def _identity(settings, objective: str, r0_index: int) -> dict[str, Any]:
    r0 = settings.r0_values[r0_index]
    return {
        "study": settings.name,
        "version": settings.version,
        "region_code": settings.region_code,
        "objective": objective,
        "r0_index": r0_index,
        "r0_key": _r0_key(r0),
        "r0": r0,
    }


def _run_cell(config_path: str, objective: str, r0_index: int, config_digest: str, source_digest: str, reference_closure=None) -> dict[str, Any]:
    from .model import build_experiment_context
    from .optimization import optimize_objective_pair

    settings = load_settings(config_path)
    identity = _identity(settings, objective, r0_index)
    context = build_experiment_context(settings, identity["r0"])
    result = optimize_objective_pair(context, settings, objective, r0_index, reference_closure=reference_closure)
    payload = {
        "schema_version": CELL_SCHEMA_VERSION,
        "status": "complete",
        "identity": identity,
        "provenance": {"config_sha256": config_digest, "code_sha256": source_digest},
        "context": {
            "region_name": context.mixing.region_name,
            "contact_variant": context.mixing.contact_variant,
            "age_labels": list(context.mixing.age_labels),
            "population_counts": context.population_counts.tolist(),
            "population_weights": context.population_weights.tolist(),
            "ifr": context.ifr.tolist(),
            "expected_yll_per_infection_years": context.yll_per_infection.tolist(),
            "resource_weights": context.resource_weights.tolist(),
            "target_r0": context.target_r0,
            "achieved_r0": context.achieved_r0,
            "reference_r0_at_k1": context.reference_r0_at_k1,
            "transmission_scale": context.transmission_scale,
        },
        "result": result,
        "completed_at_utc": _utc_now(),
    }
    if settings.resource_basis == "equal_settings":
        from src.age_region_closure import nonhome_closure_resource_weights

        payload["context"]["contact_weights"] = nonhome_closure_resource_weights(context.model).tolist()
    write_json_atomic(cell_path(settings.output_root, objective, identity["r0"]), payload)
    return {"objective": objective, "r0_index": r0_index, "r0": identity["r0"], "elapsed_seconds": result["elapsed_seconds"], "qc_passed": result["qc"]["passed"]}


def _read_cells(settings, config_digest: str, source_digest: str) -> list[dict[str, Any]]:
    cells = []
    for objective in settings.objectives:
        for r0_index, r0 in enumerate(settings.r0_values):
            identity = _identity(settings, objective, r0_index)
            path = cell_path(settings.output_root, objective, r0)
            if not _cell_is_compatible(path, identity, config_digest, source_digest):
                continue
            with path.open("r", encoding="utf-8") as stream:
                cells.append(json.load(stream))
    return cells


def _summary_row(cell: dict[str, Any]) -> dict[str, Any]:
    identity, context, result = cell["identity"], cell["context"], cell["result"]
    row: dict[str, Any] = {
        "objective": identity["objective"],
        "r0_index": identity["r0_index"],
        "r0": identity["r0"],
        "achieved_r0": context["achieved_r0"],
        "transmission_scale": context["transmission_scale"],
        "resource_weight_school": context["resource_weights"][0],
        "resource_weight_work": context["resource_weights"][1],
        "resource_weight_other": context["resource_weights"][2],
        "qc_passed": result["qc"]["passed"],
        "qc_warnings": json.dumps(result["qc"]["warnings"], separators=(",", ":")),
        "cell_elapsed_seconds": result["elapsed_seconds"],
    }
    contact_weights = context.get("contact_weights")
    if contact_weights is not None:
        for setting, weight in zip(("school", "work", "other"), contact_weights, strict=True):
            row[f"contact_weight_{setting}"] = weight
    for policy_name in ("second_opt", "matched_total_first_opt"):
        policy = result[policy_name]
        prefix = policy_name
        row[f"{prefix}_closure_school"] = policy["evaluation"]["closure"][0]
        row[f"{prefix}_closure_work"] = policy["evaluation"]["closure"][1]
        row[f"{prefix}_closure_other"] = policy["evaluation"]["closure"][2]
        row[f"{prefix}_closure_total"] = policy["closure_total"]
        if contact_weights is not None:
            row[f"{prefix}_contact_total"] = sum(weight * rate for weight, rate in zip(contact_weights, policy["evaluation"]["closure"], strict=True))
        row[f"{prefix}_resource_residual"] = policy["resource_residual"]
        row[f"{prefix}_search_agreement"] = policy["search_agreement"]
        row[f"{prefix}_search_elapsed_seconds"] = policy["elapsed_seconds"]
        row[f"{prefix}_run_best_scores"] = json.dumps(policy["run_best_scores"], separators=(",", ":"))
        row[f"{prefix}_errors"] = json.dumps(policy["errors"], separators=(",", ":"))
        for phase in ("first", "second"):
            phase_result = policy["evaluation"]["phases"][phase]
            for metric in OBJECTIVES:
                row[f"{prefix}_{phase}_{metric}_normalized"] = phase_result["normalized_totals"][metric]
                row[f"{prefix}_{phase}_{metric}_absolute"] = phase_result["absolute_totals"][metric]
    return row


def _age_rows(cell: dict[str, Any]) -> list[dict[str, Any]]:
    identity, context, result = cell["identity"], cell["context"], cell["result"]
    rows = []
    for policy_name in ("second_opt", "matched_total_first_opt"):
        policy = result[policy_name]
        for phase in ("first", "second"):
            phase_result = policy["evaluation"]["phases"][phase]
            for age_index, age_group in enumerate(context["age_labels"]):
                rows.append({
                    "objective": identity["objective"],
                    "r0_index": identity["r0_index"],
                    "r0": identity["r0"],
                    "policy": policy_name,
                    "phase": phase,
                    "age_index": age_index,
                    "age_group": age_group,
                    "population_count": context["population_counts"][age_index],
                    "cumulative_infection_fraction": phase_result["cumulative_infection_fraction_by_age"][age_index],
                    "cumulative_infections": phase_result["cumulative_infections_by_age"][age_index],
                    "expected_deaths": phase_result["expected_deaths_by_age"][age_index],
                    "expected_yll": phase_result["expected_yll_by_age"][age_index],
                })
    return rows


def aggregate(settings, cells: list[dict[str, Any]]) -> dict[str, Any]:
    objective_order = {name: index for index, name in enumerate(settings.objectives)}
    ordered = sorted(cells, key=lambda cell: (objective_order[cell["identity"]["objective"]], cell["identity"]["r0_index"]))
    summary_rows = [_summary_row(cell) for cell in ordered]
    age_rows = [row for cell in ordered for row in _age_rows(cell)]
    summary_path = settings.output_root / settings.summary_filename
    age_path = settings.output_root / settings.age_distribution_filename
    _atomic_csv(summary_path, summary_rows)
    _atomic_csv(age_path, age_rows)
    return {
        "summary_rows": len(summary_rows),
        "age_distribution_rows": len(age_rows),
        "summary": {"path": summary_path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(summary_path)} if summary_rows else None,
        "age_distributions": {"path": age_path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(age_path)} if age_rows else None,
    }


def _selected_tasks(settings, objectives: list[str] | None, r0_indices: list[int] | None) -> list[tuple[str, int]]:
    selected_objectives = settings.objectives if objectives is None else tuple(dict.fromkeys(objectives))
    selected_indices = tuple(range(len(settings.r0_values))) if r0_indices is None else tuple(dict.fromkeys(r0_indices))
    if any(objective not in settings.objectives for objective in selected_objectives):
        raise ValueError("selected objective is not declared by the experiment")
    if any(index < 0 or index >= len(settings.r0_values) for index in selected_indices):
        raise ValueError(f"R0 indices must lie in [0, {len(settings.r0_values) - 1}]")
    return [(objective, index) for objective in selected_objectives for index in selected_indices]


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--workers", type=int)
    parser.add_argument("--objective", action="append", choices=OBJECTIVES, dest="objectives")
    parser.add_argument("--r0-index", action="append", type=int, dest="r0_indices", help="Run selected zero-based R0 grid indices; repeat as needed.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    settings = load_settings(args.config)
    workers = settings.default_workers if args.workers is None else args.workers
    if workers < 1:
        raise ValueError("workers must be positive")
    for name, value in settings.thread_environment.items():
        os.environ[name] = value
    tasks = _selected_tasks(settings, args.objectives, args.r0_indices)
    settings.output_root.mkdir(parents=True, exist_ok=True)
    settings.log_root.mkdir(parents=True, exist_ok=True)
    log_path = settings.log_root / "run.log"
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=[logging.FileHandler(log_path, encoding="utf-8"), logging.StreamHandler()])

    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    inputs = _input_manifest(settings)
    references = _free_search_references(settings)
    provenance = _runtime_provenance(workers)
    metadata_path = settings.output_root / settings.metadata_filename
    if metadata_path.is_file():
        with metadata_path.open("r", encoding="utf-8") as stream:
            previous = json.load(stream)
        if previous.get("config_sha256") != config_digest or previous.get("code_sha256") != source_digest:
            raise RuntimeError("the output directory contains a run from different code or configuration")

    pending = []
    for objective, r0_index in tasks:
        identity = _identity(settings, objective, r0_index)
        path = cell_path(settings.output_root, objective, identity["r0"])
        if path.exists() and not _cell_is_compatible(path, identity, config_digest, source_digest):
            raise RuntimeError(f"incompatible or incomplete cell already exists: {path}")
        if not path.exists():
            pending.append((objective, r0_index))

    metadata = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "status": "running",
        "config": json.loads(settings.config_path.read_text(encoding="utf-8")),
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "inputs": inputs,
        "runtime": provenance,
        "selected_task_count": len(tasks),
        "pending_at_start": len(pending),
        "started_at_utc": _utc_now(),
    }
    write_json_atomic(metadata_path, metadata)
    logging.info("Formal run: %d selected cells, %d already complete, %d pending, %d workers", len(tasks), len(tasks) - len(pending), len(pending), workers)

    failures = []
    completed_now = 0
    started = time.perf_counter()
    if workers == 1:
        iterator = []
        for objective, r0_index in pending:
            try:
                iterator.append(_run_cell(str(settings.config_path), objective, r0_index, config_digest, source_digest, references.get((objective, r0_index))))
            except Exception as exception:
                logging.exception("Cell failed: objective=%s r0_index=%d", objective, r0_index)
                failures.append({"objective": objective, "r0_index": r0_index, "error": f"{type(exception).__name__}: {exception}"})
            completed_now += 1
            elapsed = time.perf_counter() - started
            logging.info("Processed %d/%d pending cells in %.1fs", completed_now, len(pending), elapsed)
    else:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
            future_tasks = {pool.submit(_run_cell, str(settings.config_path), objective, r0_index, config_digest, source_digest, references.get((objective, r0_index))): (objective, r0_index) for objective, r0_index in pending}
            for future in as_completed(future_tasks):
                objective, r0_index = future_tasks[future]
                completed_now += 1
                try:
                    result = future.result()
                    elapsed = time.perf_counter() - started
                    rate = completed_now / elapsed if elapsed else 0.0
                    eta = (len(pending) - completed_now) / rate if rate else 0.0
                    logging.info("Completed %d/%d objective=%s R0=%.1f cell=%.2fs elapsed=%.1fs ETA=%.1fs qc=%s", completed_now, len(pending), objective, result["r0"], result["elapsed_seconds"], elapsed, eta, result["qc_passed"])
                except Exception as exception:
                    logging.exception("Cell failed: objective=%s r0_index=%d", objective, r0_index)
                    failures.append({"objective": objective, "r0_index": r0_index, "error": f"{type(exception).__name__}: {exception}"})

    cells = _read_cells(settings, config_digest, source_digest)
    artifacts = aggregate(settings, cells)
    qc_passed_count = sum(int(cell["result"]["qc"]["passed"]) for cell in cells)
    if failures:
        status = "failed"
    elif len(cells) != settings.expected_cell_count:
        status = "partial"
    elif qc_passed_count != settings.expected_cell_count:
        status = "complete_with_warnings"
    else:
        status = "complete"
    metadata.update({
        "status": status,
        "finished_at_utc": _utc_now(),
        "wall_seconds": time.perf_counter() - started,
        "compatible_cell_count": len(cells),
        "expected_cell_count": settings.expected_cell_count,
        "optimization_stage_count": 2 * len(cells),
        "search_agreement_count": sum(int(cell["result"][policy]["search_agreement"]) for cell in cells for policy in ("second_opt", "matched_total_first_opt")),
        "qc_passed_count": qc_passed_count,
        "failures": failures,
        "artifacts": artifacts,
    })
    write_json_atomic(metadata_path, metadata)
    logging.info("Run status=%s compatible_cells=%d/%d wall=%.1fs", metadata["status"], len(cells), settings.expected_cell_count, metadata["wall_seconds"])
    return 1 if failures or status == "complete_with_warnings" else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["aggregate", "cell_path", "main", "write_json_atomic"]
