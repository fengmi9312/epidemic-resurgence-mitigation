"""Run saved free-screening NPI-on vaccination and transitional-NPI continuations."""

from __future__ import annotations

import os

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np

from experiments.first_opt_screening_dynamics.io import write_json_atomic
from experiments.first_opt_screening_dynamics.model import build_experiment_context, reevaluate_fixed_strict
from experiments.first_opt_screening_dynamics.optimization import optimize_buffer_screening, optimize_vaccination
from .configuration import OBJECTIVES, Settings, VERSIONS, ensure_writable, load_settings, sha256_file
from .reuse import create_reuse_manifest, load_reuse_manifest, reuse_path


_SETTINGS: Settings | None = None
_REUSED: dict | None = None


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _name(objective: str, r0_index: int) -> str:
    return f"{objective}__r0_{10 + r0_index:03d}"


def cell_path(settings: Settings, objective: str, r0_index: int) -> Path:
    return settings.output_root / "cells" / f"{_name(objective, r0_index)}.json"


def _source_cell(settings: Settings, objective: str, r0_index: int) -> tuple[dict, str]:
    path = settings.source_root / "cells" / f"{_name(objective, r0_index)}.json"
    digest = sha256_file(path)
    cell = json.loads(path.read_text(encoding="utf-8"))
    identity = cell.get("identity", {})
    expected = {"study": "free_screening_dynamics", "version": settings.version, "region_code": "840", "objective": objective, "r0_index": r0_index, "r0_key": 10 + r0_index, "r0": settings.source_settings.r0_values[r0_index]}
    if cell.get("schema_version") != "1.0" or cell.get("status") != "complete" or identity != expected or cell.get("provenance") != {"config_sha256": sha256_file(settings.source_config), "code_sha256": settings.source_receipt["code_sha256"]}:
        raise ValueError(f"invalid saved NPI-on source cell: {path}")
    return cell, digest


def verify_source_inventory(settings: Settings) -> None:
    """Bounded pre-submission gate for all 303 locally produced free-screening cells."""
    for objective in OBJECTIVES:
        for r0_index in range(101):
            cell, _ = _source_cell(settings, objective, r0_index)
            if not isinstance(cell.get("result", {}).get("matched_total_first_opt"), dict):
                raise ValueError(f"missing saved NPI-on allocation: {_name(objective, r0_index)}")


def _close(left, right, *, atol: float = 2e-9) -> bool:
    try:
        a, b = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
        return a.shape == b.shape and bool(np.all(np.isfinite(a))) and bool(np.all(np.isfinite(b))) and bool(np.allclose(a, b, rtol=2e-10, atol=atol))
    except (ValueError, TypeError):
        return False


def _source_policy_and_context(settings: Settings, objective: str, r0_index: int) -> tuple[dict, dict, str, object]:
    source, source_digest = _source_cell(settings, objective, r0_index)
    policy = source["result"]["matched_total_first_opt"]
    context = build_experiment_context(settings.continuation_settings, settings.continuation_settings.r0_values[r0_index])
    saved_context = source["context"]
    for key, value in {
        "population_counts": context.population_counts,
        "population_weights": context.population_weights,
        "screening_resource_weights": context.screening_resource_weights,
        "screening_weibull_shape": context.screening_weibull_shape,
        "screening_weibull_scale_days": context.screening_weibull_scale_days,
        "transmission_scale": context.transmission_scale,
        "achieved_r0": context.achieved_r0,
    }.items():
        if not _close(saved_context.get(key), value, atol=1e-10):
            raise ValueError(f"saved source context.{key} differs from active model")
    rates = np.asarray(policy["evaluation"]["screening_rates"], dtype=float)
    total = float(policy["screening_total"])
    if rates.shape != (4,) or np.any(~np.isfinite(rates)) or np.any((rates < 0) | (rates > 1)) or not _close(total, context.screening_resource_weights @ rates, atol=1e-10):
        raise ValueError("saved source screening policy or total is invalid")
    replay = reevaluate_fixed_strict(context, settings.continuation_settings, rates)
    for phase in ("first", "second"):
        original = policy["evaluation"]["phases"][phase]
        for key in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
            if not _close(original[key], replay["phases"][phase][key]):
                raise ValueError(f"saved source {phase}.{key} differs from strict replay")
    return source, policy, source_digest, context


def _init_worker(settings: Settings, reused: dict) -> None:
    global _SETTINGS, _REUSED
    _SETTINGS, _REUSED = settings, reused


def _compute_cell(objective: str, r0_index: int) -> tuple[str, bool, float]:
    if _SETTINGS is None or _REUSED is None:
        raise RuntimeError("worker was not initialized")
    settings = _SETTINGS
    started = time.perf_counter()
    source, policy, source_digest, context = _source_policy_and_context(settings, objective, r0_index)
    first = policy["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"]
    total = float(policy["screening_total"])
    entry = _REUSED.get(_name(objective, r0_index))
    if entry is not None and entry.get("source_cell_sha256") != source_digest:
        raise ValueError("saved reuse entry has a stale free-screening source digest")
    if entry is None:
        # The existing optimizer indexes a total grid only to name deterministic searches.
        # The source policy's continuous total is the single valid grid point here.
        search_settings = replace(settings.continuation_settings, name="free_npi_on_screening_continuations", screening_totals=(total,))
        vaccination = optimize_vaccination(context, search_settings, objective, r0_index, 0, first)
        buffer = optimize_buffer_screening(context, search_settings, objective, r0_index, 0, first)
    else:
        vaccination, buffer = entry["minimum_vaccination"], entry["buffer_screening"]
    warnings = []
    if policy.get("search_agreement") is not True:
        warnings.append("source_npi_on_search_disagreement")
    if vaccination.get("success") is not True:
        warnings.append("vaccination_infeasible")
    elif vaccination.get("search_agreement") is not True:
        warnings.append("vaccination_search_disagreement")
    if buffer.get("search_agreement") is not True:
        warnings.append("transitional_search_disagreement")
    if buffer.get("secondary_selection_agreement") is not True:
        warnings.append("transitional_secondary_selection_disagreement")
    payload = {
        "schema_version": "1.0",
        "status": "complete",
        "identity": {"study": "free_npi_on_screening_continuations", "version": settings.version, "objective": objective, "r0_index": r0_index, "r0": settings.continuation_settings.r0_values[r0_index]},
        "provenance": {"config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "source_validation_sha256": settings.source_validation_sha256, "source_summary_sha256": settings.source_summary_sha256, "source_cell_sha256": source_digest, "reuse_manifest_sha256": sha256_file(reuse_path(settings))},
        "source_policy": policy,
        "source_context": source["context"],
        "source_reuse": None if entry is None else {key: entry[key] for key in ("old_coordinate", "old_shard", "old_shard_sha256", "old_cell_sha256")},
        "minimum_vaccination": vaccination,
        "buffer_screening": buffer,
        "qc": {"passed": not warnings, "warnings": warnings},
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _now(),
    }
    destination = cell_path(settings, objective, r0_index)
    ensure_writable(destination)
    write_json_atomic(destination, payload)
    return _name(objective, r0_index), entry is not None, payload["elapsed_seconds"]


def _compatible_cell(settings: Settings, objective: str, r0_index: int, reuse: dict, reuse_digest: str) -> bool:
    path = cell_path(settings, objective, r0_index)
    if not path.is_file():
        return False
    try:
        from .postprocess import _checked_cell
        cell = _checked_cell(settings, objective, r0_index, reuse, reuse_digest)
        return cell.get("status") == "complete"
    except (OSError, ValueError, TypeError, KeyError, RuntimeError):
        return False


def run_compute(settings: Settings, chunk_index: int, chunk_count: int, workers: int, selected_r0: int | None, selected_objective: str | None) -> int:
    if not 1 <= chunk_count <= 20 or not 0 <= chunk_index < chunk_count or workers < 1:
        raise ValueError("chunk count, chunk index, or workers are invalid")
    manifest = load_reuse_manifest(settings)
    reuse_digest = sha256_file(reuse_path(settings))
    tasks = [(objective, r0_index) for objective in OBJECTIVES for r0_index in range(101) if r0_index % chunk_count == chunk_index and (selected_r0 is None or r0_index == selected_r0) and (selected_objective is None or objective == selected_objective)]
    pending = [(objective, r0_index) for objective, r0_index in tasks if not _compatible_cell(settings, objective, r0_index, manifest, reuse_digest)]
    ensure_writable(settings.output_root / "cells" / "probe.json")
    ensure_writable(settings.log_root / "probe.json")
    settings.output_root.joinpath("cells").mkdir(parents=True, exist_ok=True)
    settings.log_root.mkdir(parents=True, exist_ok=True)
    failures = []
    reused_count = 0
    started = time.perf_counter()
    if workers == 1:
        _init_worker(settings, manifest["reused"])
        for objective, r0_index in pending:
            try:
                _, reused, elapsed = _compute_cell(objective, r0_index)
                reused_count += int(reused)
                print(f"{settings.version} {objective} r0_index={r0_index} reused={reused} seconds={elapsed:.1f}", flush=True)
            except Exception as exc:
                failures.append(f"{objective}/r0_index={r0_index}: {type(exc).__name__}: {exc}")
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(settings, manifest["reused"])) as pool:
            futures = {pool.submit(_compute_cell, objective, r0_index): (objective, r0_index) for objective, r0_index in pending}
            for future in as_completed(futures):
                objective, r0_index = futures[future]
                try:
                    _, reused, elapsed = future.result()
                    reused_count += int(reused)
                    print(f"{settings.version} {objective} r0_index={r0_index} reused={reused} seconds={elapsed:.1f}", flush=True)
                except Exception as exc:
                    failures.append(f"{objective}/r0_index={r0_index}: {type(exc).__name__}: {exc}")
    receipt = {"schema_version": "1.0", "version": settings.version, "stage": "compute", "chunk_index": chunk_index, "chunk_count": chunk_count, "selected_r0_index": selected_r0, "selected_task_count": len(tasks), "already_complete": len(tasks) - len(pending), "completed_now": len(pending) - len(failures), "reused_now": reused_count, "errors": failures, "elapsed_seconds": time.perf_counter() - started, "config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "reuse_manifest_sha256": reuse_digest, "finished_at_utc": _now()}
    receipt_path = settings.log_root / f"compute_chunk_{chunk_index:02d}.json"
    ensure_writable(receipt_path)
    write_json_atomic(receipt_path, receipt)
    return 0 if not failures else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=VERSIONS, required=True)
    parser.add_argument("--stage", choices=("reuse", "compute"), required=True)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--r0-index", type=int, help="Bounded local verification only")
    parser.add_argument("--objective", choices=OBJECTIVES, help="Bounded local verification only")
    args = parser.parse_args(argv)
    settings = load_settings(args.version)
    if args.stage == "reuse":
        result = create_reuse_manifest(settings)
        print(f"{settings.version}: {result['reused_count']} exact fixed-total continuations reusable from {result['candidate_count']} candidate coordinates")
        return 0
    if args.r0_index is not None and not 0 <= args.r0_index < 101:
        raise ValueError("r0-index must lie in [0, 100]")
    return run_compute(settings, args.chunk_index, args.chunk_count, args.workers, args.r0_index, args.objective)


if __name__ == "__main__":
    raise SystemExit(main())
