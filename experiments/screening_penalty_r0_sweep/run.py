"""Run resumable terminal-state screening-penalty cells on the formal R0 grid."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import time
from typing import Any

for _thread_name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_name] = "1"

from experiments.free_screening_dynamics.model import build_experiment_context
from experiments.screening_penalty_case_study.terminal_sweep import run_terminal_sweep

from .configuration import DEFAULT_CONFIG, PROJECT_ROOT, Settings, code_manifest, code_sha256, input_manifest, load_settings, runtime_versions, sha256_file, writable


CELL_SCHEMA_VERSION = "1.0"
DEFAULT_CHUNK_COUNT = 34


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _write_json(path: Path, payload: dict) -> None:
    destination = writable(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = writable(destination.with_name(f".{destination.name}.{os.getpid()}.tmp"))
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temporary, destination)


def _context_payload(context) -> dict[str, Any]:
    return {
        "region_name": context.mixing.region_name,
        "contact_variant": context.mixing.contact_variant,
        "age_labels": list(context.mixing.age_labels),
        "population_counts": context.population_counts.tolist(),
        "population_weights": context.population_weights.tolist(),
        "ifr": context.ifr.tolist(),
        "expected_yll_per_infection_years": context.yll_per_infection.tolist(),
        "screening_group_labels": list(context.screening_group_labels),
        "model_age_to_screening_group": context.model_age_to_screening_group.tolist(),
        "screening_resource_weights": context.screening_resource_weights.tolist(),
        "screening_weibull_shape": context.screening_weibull_shape,
        "screening_weibull_scale_days": context.screening_weibull_scale_days,
        "target_r0": context.target_r0,
        "achieved_r0": context.achieved_r0,
        "reference_r0_at_k1": context.reference_r0_at_k1,
        "transmission_scale": context.transmission_scale,
    }


def _required_identities(settings: Settings) -> set[tuple[str, str, float | None]]:
    return {
        (objective, strategy, cap)
        for objective in settings.objectives
        for strategy, cap in (("baseline", None), *((penalty, cap) for penalty in settings.penalties for cap in settings.loss_caps))
    }


def _check_terminal_result(settings: Settings, r0: float, result: dict) -> None:
    if result.get("schema_version") != "1.0" or not abs(float(result.get("r0", -1.0)) - r0) <= 1e-12:
        raise RuntimeError("optimizer returned the wrong schema or R0")
    if tuple(result.get("objectives", ())) != settings.objectives or tuple(result.get("penalties", ())) != settings.penalties:
        raise RuntimeError("optimizer returned the wrong objective or penalty contract")
    policies = result.get("policies")
    if not isinstance(policies, list) or len(policies) != settings.expected_policy_count_per_cell or result.get("policy_count") != len(policies):
        raise RuntimeError("optimizer returned the wrong policy count")
    identities = {(row.get("objective"), row.get("kind"), row.get("loss_cap")) for row in policies}
    if identities != _required_identities(settings):
        raise RuntimeError("optimizer did not return each required policy identity exactly once")
    if any(row.get("feasible") is not True for row in policies):
        raise RuntimeError("optimizer returned an infeasible terminal policy")
    for row in policies:
        evaluation = row.get("evaluation", {})
        if tuple(evaluation.get("phases", {})) != ("first", "second"):
            raise RuntimeError("policy evaluation must contain ordered first and second terminal states")
        if len(row.get("screening_rates", ())) != 4:
            raise RuntimeError("policy screening vector must contain four age-group rates")
    json.dumps(result, allow_nan=False)


def _matches_existing(cell: dict, settings: Settings, r0_index: int, config_digest: str, source_digest: str, inputs: dict) -> bool:
    return (
        cell.get("schema_version") == CELL_SCHEMA_VERSION
        and cell.get("study") == settings.name
        and cell.get("version") == settings.version
        and cell.get("stage") == "optimize"
        and cell.get("status") == "complete"
        and cell.get("r0_index") == r0_index
        and abs(float(cell.get("r0", -1.0)) - settings.r0_values[r0_index]) <= 1e-12
        and cell.get("config_sha256") == config_digest
        and cell.get("code_sha256") == source_digest
        and cell.get("input_manifest") == inputs
    )


def run_cell(settings: Settings, r0_index: int, *, workers: int | None = None) -> dict:
    """Compute one atomic, resumable R0 cell and return its receipt."""
    if r0_index < 0 or r0_index >= settings.expected_cell_count:
        raise ValueError("r0_index is outside the configured grid")
    workers = settings.default_workers if workers is None else workers
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    inputs = input_manifest(settings)
    cell_path = settings.cell_directory(r0_index) / settings.cell_filename
    if cell_path.exists():
        existing = _read_json(cell_path)
        if not _matches_existing(existing, settings, r0_index, config_digest, source_digest, inputs):
            raise ValueError(f"existing cell has stale or conflicting provenance: {cell_path}")
        _check_terminal_result(settings, settings.r0_values[r0_index], existing["result"])
        return {"r0_index": r0_index, "r0": settings.r0_values[r0_index], "file": cell_path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(cell_path), "elapsed_seconds": 0.0, "resumed": True}

    started = time.perf_counter()
    started_at = _utc_now()
    r0 = settings.r0_values[r0_index]
    context = build_experiment_context(settings.base, r0)
    result = run_terminal_sweep(context, settings, workers=workers)
    _check_terminal_result(settings, r0, result)
    payload = {
        "schema_version": CELL_SCHEMA_VERSION,
        "study": settings.name,
        "version": settings.version,
        "stage": "optimize",
        "status": "complete",
        "r0_index": r0_index,
        "r0": r0,
        "config_path": settings.config_path.relative_to(PROJECT_ROOT).as_posix(),
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "code_manifest": code_manifest(settings.config_path),
        "input_manifest": inputs,
        "runtime_versions": runtime_versions(),
        "thread_environment": settings.thread_environment,
        "context": _context_payload(context),
        "terminal_state_contract": "Analytical cumulative screened first final and cumulative unscreened second final; deaths and YLL at both finals weight cumulative infections by population and IFR/YLL-per-infection.",
        "trajectory_data_generated": False,
        "result": result,
        "started_at_utc": started_at,
        "completed_at_utc": _utc_now(),
        "elapsed_seconds": time.perf_counter() - started,
    }
    _write_json(cell_path, payload)
    return {"r0_index": r0_index, "r0": r0, "file": cell_path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(cell_path), "elapsed_seconds": payload["elapsed_seconds"], "resumed": False}


def chunk_indices(cell_count: int, chunk_index: int, chunk_count: int) -> tuple[int, ...]:
    """Assign a balanced strided subset of the ordered R0 grid to one chunk."""
    if cell_count < 1 or chunk_count < 1 or chunk_count > cell_count or chunk_index < 0 or chunk_index >= chunk_count:
        raise ValueError("invalid chunk coordinates")
    return tuple(range(chunk_index, cell_count, chunk_count))


def _receipt_path(settings: Settings, value: str | None, label: str) -> Path:
    if value is None:
        return settings.log_root / "receipts" / f"{label}.json"
    path = Path(value)
    resolved = path.resolve() if path.is_absolute() else (PROJECT_ROOT / path).resolve()
    if not resolved.is_relative_to(settings.log_root):
        raise ValueError("receipt must remain under the configured log root")
    return writable(resolved)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--stage", choices=("optimize",), default="optimize")
    parser.add_argument("--workers", type=int)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--r0-index", action="append", type=int, dest="r0_indices")
    choice.add_argument("--chunk-index", type=int)
    parser.add_argument("--chunk-count", type=int, default=DEFAULT_CHUNK_COUNT)
    parser.add_argument("--receipt")
    args = parser.parse_args(argv)

    settings = load_settings(args.config)
    if args.r0_indices is not None:
        indices = tuple(dict.fromkeys(args.r0_indices))
        label = "r0_" + "_".join(f"{index:03d}" for index in indices)
    else:
        indices = chunk_indices(settings.expected_cell_count, args.chunk_index, args.chunk_count)
        label = f"chunk_{args.chunk_index:03d}_of_{args.chunk_count:03d}"
    receipt_path = _receipt_path(settings, args.receipt, label)
    started = time.perf_counter()
    records, failures = [], []
    print(f"{settings.name}/{settings.version} stage=optimize indices={indices} workers={args.workers or settings.default_workers}", flush=True)
    for r0_index in indices:
        try:
            record = run_cell(settings, r0_index, workers=args.workers)
            records.append(record)
            print(f"r0_index={r0_index} r0={record['r0']:.1f} resumed={record['resumed']} wall={record['elapsed_seconds']:.1f}s", flush=True)
        except Exception as exception:
            failure = {"r0_index": r0_index, "r0": settings.r0_values[r0_index] if 0 <= r0_index < settings.expected_cell_count else None, "error": f"{type(exception).__name__}: {exception}"}
            failures.append(failure)
            print(f"FAILED r0_index={r0_index}: {failure['error']}", flush=True)
    receipt = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "optimize",
        "status": "failed" if failures else "complete",
        "r0_indices": list(indices),
        "chunk_index": args.chunk_index,
        "chunk_count": None if args.r0_indices is not None else args.chunk_count,
        "workers": settings.default_workers if args.workers is None else args.workers,
        "records": records,
        "failures": failures,
        "config_sha256": sha256_file(settings.config_path),
        "code_sha256": code_sha256(settings.config_path),
        "runtime_versions": runtime_versions(),
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _utc_now(),
    }
    _write_json(receipt_path, receipt)
    print(json.dumps({"status": receipt["status"], "cells": len(records), "failures": len(failures), "receipt": str(receipt_path)}, indent=2), flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["CELL_SCHEMA_VERSION", "DEFAULT_CHUNK_COUNT", "chunk_indices", "main", "run_cell"]
