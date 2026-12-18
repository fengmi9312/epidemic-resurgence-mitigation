"""Run resumable fixed or continuation shards for first-opt screening."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import lru_cache
import os
from pathlib import Path
import time
from typing import Any

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, code_sha256, load_settings, runtime_versions
from .aggregate import _validation_record
from .io import sha256_file, write_json_atomic
from .model import build_experiment_context
from .optimization import optimize_buffer_screening, optimize_fixed, optimize_vaccination
from .storage import STAGES, all_coordinates, canonical_sha256, cell_identity, load_stage_cells, next_shard_sequence, stage_shard_manifest, write_stage_shard


CELL_SCHEMA_VERSION = "1.0"
_WORKER_SETTINGS = None
_WORKER_STAGE = ""
_CONFIG_SHA256 = ""
_CODE_SHA256 = ""


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _initialize_worker(config_path: str, stage: str, config_digest: str, source_digest: str) -> None:
    global _WORKER_SETTINGS, _WORKER_STAGE, _CONFIG_SHA256, _CODE_SHA256
    _WORKER_SETTINGS = load_settings(config_path)
    _WORKER_STAGE = stage
    _CONFIG_SHA256 = config_digest
    _CODE_SHA256 = source_digest
    _context.cache_clear()


@lru_cache(maxsize=None)
def _context(r0_index: int):
    if _WORKER_SETTINGS is None:
        raise RuntimeError("worker settings were not initialized")
    return build_experiment_context(_WORKER_SETTINGS, _WORKER_SETTINGS.r0_values[r0_index])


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


def _compute_fixed(task: tuple[str, int, int]) -> dict[str, Any]:
    objective, r0_index, total_index = task
    context = _context(r0_index)
    started = time.perf_counter()
    first_opt = optimize_fixed(context, _WORKER_SETTINGS, objective, r0_index, total_index)
    warnings = [] if first_opt.get("search_agreement", False) else ["fixed_search_disagreement"]
    return {
        "schema_version": CELL_SCHEMA_VERSION,
        "stage": "fixed",
        "status": "complete",
        "identity": cell_identity(_WORKER_SETTINGS, objective, r0_index, total_index),
        "provenance": {"config_sha256": _CONFIG_SHA256, "code_sha256": _CODE_SHA256},
        "context": _context_payload(context),
        "first_opt": first_opt,
        "qc": {"passed": not warnings, "warnings": warnings},
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _utc_now(),
    }


def _compute_continuation(task: tuple[str, int, int, list[float], str]) -> dict[str, Any]:
    objective, r0_index, total_index, first_final, fixed_digest = task
    context = _context(r0_index)
    started = time.perf_counter()
    vaccination = optimize_vaccination(context, _WORKER_SETTINGS, objective, r0_index, total_index, first_final)
    buffer = optimize_buffer_screening(context, _WORKER_SETTINGS, objective, r0_index, total_index, first_final)
    warnings = []
    if vaccination.get("success") is not True:
        warnings.append("vaccination_infeasible")
    elif vaccination.get("search_agreement") is False:
        warnings.append("vaccination_search_disagreement")
    if not buffer.get("search_agreement", False):
        warnings.append("buffer_search_disagreement")
    if not buffer.get("secondary_selection_agreement", False):
        warnings.append("buffer_secondary_selection_disagreement")
    return {
        "schema_version": CELL_SCHEMA_VERSION,
        "stage": "continuation",
        "status": "complete",
        "identity": cell_identity(_WORKER_SETTINGS, objective, r0_index, total_index),
        "provenance": {"config_sha256": _CONFIG_SHA256, "code_sha256": _CODE_SHA256},
        "fixed_cell_sha256": fixed_digest,
        "minimum_vaccination": vaccination,
        "buffer_screening": buffer,
        "qc": {"passed": not warnings, "warnings": warnings},
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _utc_now(),
    }


def _run_block(tasks: tuple[Any, ...]) -> dict[str, Any]:
    cells = []
    failures = []
    for task in tasks:
        try:
            cell = _compute_fixed(task) if _WORKER_STAGE == "fixed" else _compute_continuation(task)
            cells.append(cell)
        except Exception as exception:
            objective, r0_index, total_index = task[:3]
            failures.append({"objective": objective, "r0_index": r0_index, "total_index": total_index, "error": f"{type(exception).__name__}: {exception}"})
    return {"cells": cells, "failures": failures}


def _selected_coordinates(settings, objectives: list[str] | None, r0_indices: list[int] | None, total_indices: list[int] | None) -> list[tuple[str, int, int]]:
    selected_objectives = settings.objectives if objectives is None else tuple(dict.fromkeys(objectives))
    selected_r0 = tuple(range(len(settings.r0_values))) if r0_indices is None else tuple(dict.fromkeys(r0_indices))
    selected_totals = tuple(range(len(settings.screening_totals))) if total_indices is None else tuple(dict.fromkeys(total_indices))
    if any(objective not in settings.objectives for objective in selected_objectives):
        raise ValueError("an objective is outside the configured experiment")
    if any(index < 0 or index >= len(settings.r0_values) for index in selected_r0):
        raise ValueError("an R0 index is outside the configured experiment")
    if any(index < 0 or index >= len(settings.screening_totals) for index in selected_totals):
        raise ValueError("a screening-total index is outside the configured experiment")
    return [(objective, r0_index, total_index) for objective in selected_objectives for r0_index in selected_r0 for total_index in selected_totals]


def _partition_blocks(settings, selected: set[tuple[str, int, int]], completed: set[tuple[str, int, int]], block_size: int, chunk_index: int, chunk_count: int) -> list[tuple[tuple[str, int, int], ...]]:
    if block_size < 1 or not 1 <= chunk_count <= 20 or chunk_index < 0 or chunk_index >= chunk_count:
        raise ValueError("block size and chunk coordinates are invalid")
    coordinates = all_coordinates(settings)
    blocks = []
    for start in range(0, len(coordinates), block_size):
        block_index = start // block_size
        if block_index % chunk_count != chunk_index:
            continue
        block = tuple(key for key in coordinates[start : start + block_size] if key in selected and key not in completed)
        if block:
            blocks.append(block)
    return blocks


def _continuation_blocks(blocks: list[tuple[tuple[str, int, int], ...]], fixed_cells: dict[tuple[str, int, int], dict[str, Any]]) -> list[tuple[Any, ...]]:
    prepared = []
    accepted_qc = (
        {"passed": True, "warnings": []},
        {"passed": False, "warnings": ["fixed_search_disagreement"]},
    )
    for block in blocks:
        values = []
        for key in block:
            if key not in fixed_cells:
                raise RuntimeError(f"missing fixed dependency for continuation coordinate {key}")
            fixed = fixed_cells[key]
            qc = fixed.get("qc", {})
            if qc not in accepted_qc:
                raise RuntimeError(f"fixed dependency has unsupported QC for coordinate {key}")
            first_final = fixed["first_opt"]["phases"]["first"]["cumulative_infection_fraction_by_age"]
            values.append((*key, first_final, canonical_sha256(fixed)))
        prepared.append(tuple(values))
    return prepared


def _check_existing_continuation_dependencies(existing: dict[tuple[str, int, int], dict[str, Any]], fixed_cells: dict[tuple[str, int, int], dict[str, Any]]) -> None:
    for key, continuation in existing.items():
        fixed = fixed_cells.get(key)
        if fixed is None:
            raise RuntimeError(f"existing continuation has no fixed dependency for coordinate {key}")
        if continuation.get("fixed_cell_sha256") != canonical_sha256(fixed):
            raise RuntimeError(f"existing continuation has a stale fixed dependency for coordinate {key}")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=STAGES, required=True)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--workers", type=int)
    parser.add_argument("--block-size", type=int)
    parser.add_argument("--shard-size", type=int)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    parser.add_argument("--objective", action="append", choices=OBJECTIVES, dest="objectives")
    parser.add_argument("--r0-index", action="append", type=int, dest="r0_indices")
    parser.add_argument("--total-index", action="append", type=int, dest="total_indices")
    parser.add_argument("--receipt", help="optional JSON receipt below the configured experiment log root")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    settings = load_settings(args.config)
    workers = settings.default_workers if args.workers is None else args.workers
    block_size = settings.cell_block_size if args.block_size is None else args.block_size
    shard_size = settings.shard_cell_count if args.shard_size is None else args.shard_size
    if workers < 1 or block_size < 1 or shard_size < 1:
        raise ValueError("workers, block size, and shard size must be positive")
    if not 1 <= args.chunk_count <= 20 or not 0 <= args.chunk_index < args.chunk_count:
        raise ValueError("chunk count must be from 1 through 20 and chunk index must be in range")
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    existing = load_stage_cells(settings, args.stage, config_digest, source_digest)
    selected = set(_selected_coordinates(settings, args.objectives, args.r0_indices, args.total_indices))
    fixed_cells = load_stage_cells(settings, "fixed", config_digest, source_digest) if args.stage == "continuation" else {}
    if args.stage == "continuation":
        _validation_record(settings.output_root / "fixed_validation.json", {"valid", "valid_with_warnings"}, settings, "fixed", config_digest, source_digest, stage_shard_manifest(settings, "fixed"))
        _check_existing_continuation_dependencies(existing, fixed_cells)
    blocks = _partition_blocks(settings, selected, set(existing), block_size, args.chunk_index, args.chunk_count)
    worker_blocks = _continuation_blocks(blocks, fixed_cells) if args.stage == "continuation" else blocks
    assigned_count = sum(len(block) for block in worker_blocks)
    sequence = next_shard_sequence(settings, args.stage, args.chunk_index)
    started_at = _utc_now()
    started = time.perf_counter()
    print(f"first_opt_screening_dynamics stage={args.stage} chunk={args.chunk_index}/{args.chunk_count} pending={assigned_count} blocks={len(worker_blocks)} workers={workers}", flush=True)

    written = warning_count = 0
    failures: list[dict[str, Any]] = []
    pending_cells: list[dict[str, Any]] = []

    def retain(block_result: dict[str, Any]) -> None:
        nonlocal sequence, written, warning_count, pending_cells
        failures.extend(block_result["failures"])
        pending_cells.extend(block_result["cells"])
        warning_count += sum(cell.get("qc", {}).get("passed") is not True for cell in block_result["cells"])
        while len(pending_cells) >= shard_size:
            batch, pending_cells = pending_cells[:shard_size], pending_cells[shard_size:]
            path = write_stage_shard(settings, args.stage, args.chunk_index, args.chunk_count, sequence, batch, config_digest, source_digest)
            written += len(batch)
            sequence += 1
            print(f"wrote {path.name} cells={len(batch)} total_written={written}", flush=True)

    initializer = (str(settings.config_path), args.stage, config_digest, source_digest)
    if workers == 1:
        _initialize_worker(*initializer)
        for index, block in enumerate(worker_blocks, start=1):
            retain(_run_block(block))
            if index == 1 or index == len(worker_blocks) or index % max(1, len(worker_blocks) // 20) == 0:
                print(f"blocks={index}/{len(worker_blocks)} written={written} buffered={len(pending_cells)} failures={len(failures)}", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_initialize_worker, initargs=initializer) as pool:
            futures = [pool.submit(_run_block, block) for block in worker_blocks]
            for index, future in enumerate(as_completed(futures), start=1):
                retain(future.result())
                if index == 1 or index == len(futures) or index % max(1, len(futures) // 20) == 0:
                    print(f"blocks={index}/{len(futures)} written={written} buffered={len(pending_cells)} failures={len(failures)} elapsed={time.perf_counter() - started:.1f}s", flush=True)
    if pending_cells:
        path = write_stage_shard(settings, args.stage, args.chunk_index, args.chunk_count, sequence, pending_cells, config_digest, source_digest)
        written += len(pending_cells)
        print(f"wrote {path.name} cells={len(pending_cells)} total_written={written}", flush=True)

    receipt = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": args.stage,
        "chunk_index": args.chunk_index,
        "chunk_count": args.chunk_count,
        "workers": workers,
        "block_size": block_size,
        "shard_cell_count": shard_size,
        "selected_cell_count": len(selected),
        "already_complete_cell_count": len(selected.intersection(existing)),
        "assigned_pending_cell_count": assigned_count,
        "written_cell_count": written,
        "warning_cell_count": warning_count,
        "failures": failures,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "started_at_utc": started_at,
        "finished_at_utc": _utc_now(),
        "wall_seconds": time.perf_counter() - started,
        "status": "failed" if failures else "complete",
    }
    if args.receipt:
        receipt_path = Path(args.receipt).resolve()
        if not receipt_path.is_relative_to(settings.log_root.resolve()):
            raise ValueError("receipt must remain below the configured experiment log root")
        write_json_atomic(receipt_path, receipt)
    print(f"status={receipt['status']} stage={args.stage} written={written} warnings={warning_count} failures={len(failures)} wall={receipt['wall_seconds']:.1f}s", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["CELL_SCHEMA_VERSION", "main"]
