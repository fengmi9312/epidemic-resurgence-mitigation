"""Run resumable compressed shards for fixed-total second-opt screening."""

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

from experiments.first_opt_dynamics.io import sha256_file, write_json_atomic
from experiments.free_screening_dynamics.model import build_experiment_context

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, code_sha256, load_settings, runtime_versions
from .optimization import optimize_second_opt
from .storage import STAGES, all_coordinates, cell_identity, load_stage_cells, next_shard_sequence, write_stage_shard


CELL_SCHEMA_VERSION = "1.0"
_WORKER_SETTINGS = None
_CONFIG_SHA256 = ""
_CODE_SHA256 = ""


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _initialize_worker(config_path: str, config_digest: str, source_digest: str) -> None:
    global _WORKER_SETTINGS, _CONFIG_SHA256, _CODE_SHA256
    _WORKER_SETTINGS = load_settings(config_path)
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


def _compute_second_opt(task: tuple[str, int, int]) -> dict[str, Any]:
    objective, r0_index, total_index = task
    context = _context(r0_index)
    started = time.perf_counter()
    second_opt = optimize_second_opt(context, _WORKER_SETTINGS, objective, r0_index, total_index)
    warnings = []
    if second_opt.get("success") is not True:
        warnings.append("second_opt_unsuccessful")
    if second_opt.get("search_agreement") is not True:
        warnings.append("second_opt_search_disagreement")
    run_errors = second_opt.get("errors")
    if isinstance(run_errors, list) and run_errors and all(error is not None for error in run_errors):
        warnings.append("second_opt_all_runs_reported_errors")
    return {
        "schema_version": CELL_SCHEMA_VERSION,
        "stage": "second_opt",
        "status": "complete",
        "identity": cell_identity(_WORKER_SETTINGS, objective, r0_index, total_index),
        "provenance": {"config_sha256": _CONFIG_SHA256, "code_sha256": _CODE_SHA256},
        "context": _context_payload(context),
        "second_opt": second_opt,
        "qc": {"passed": not warnings, "warnings": warnings},
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _utc_now(),
    }


def _run_block(tasks: tuple[tuple[str, int, int], ...]) -> dict[str, Any]:
    cells = []
    failures = []
    for objective, r0_index, total_index in tasks:
        try:
            cells.append(_compute_second_opt((objective, r0_index, total_index)))
        except Exception as exception:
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
    if block_size < 1 or chunk_count < 1 or chunk_index < 0 or chunk_index >= chunk_count:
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
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    stage = args.stage
    existing = load_stage_cells(settings, stage, config_digest, source_digest)
    selected = set(_selected_coordinates(settings, args.objectives, args.r0_indices, args.total_indices))
    blocks = _partition_blocks(settings, selected, set(existing), block_size, args.chunk_index, args.chunk_count)
    assigned_count = sum(len(block) for block in blocks)
    sequence = next_shard_sequence(settings, stage, args.chunk_index)
    started_at = _utc_now()
    started = time.perf_counter()
    print(f"second_opt_screening_dynamics stage={stage} chunk={args.chunk_index}/{args.chunk_count} pending={assigned_count} blocks={len(blocks)} workers={workers}", flush=True)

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
            path = write_stage_shard(settings, stage, args.chunk_index, args.chunk_count, sequence, batch, config_digest, source_digest)
            written += len(batch)
            sequence += 1
            print(f"wrote {path.name} cells={len(batch)} total_written={written}", flush=True)

    initializer = (str(settings.config_path), config_digest, source_digest)
    if workers == 1:
        _initialize_worker(*initializer)
        for index, block in enumerate(blocks, start=1):
            retain(_run_block(block))
            if index == 1 or index == len(blocks) or index % max(1, len(blocks) // 20) == 0:
                print(f"blocks={index}/{len(blocks)} written={written} buffered={len(pending_cells)} failures={len(failures)}", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_initialize_worker, initargs=initializer) as pool:
            futures = [pool.submit(_run_block, block) for block in blocks]
            for index, future in enumerate(as_completed(futures), start=1):
                retain(future.result())
                if index == 1 or index == len(futures) or index % max(1, len(futures) // 20) == 0:
                    print(f"blocks={index}/{len(futures)} written={written} buffered={len(pending_cells)} failures={len(failures)} elapsed={time.perf_counter() - started:.1f}s", flush=True)
    if pending_cells:
        path = write_stage_shard(settings, stage, args.chunk_index, args.chunk_count, sequence, pending_cells, config_digest, source_digest)
        written += len(pending_cells)
        print(f"wrote {path.name} cells={len(pending_cells)} total_written={written}", flush=True)

    receipt = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": stage,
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
    print(f"status={receipt['status']} stage={stage} written={written} warnings={warning_count} failures={len(failures)} wall={receipt['wall_seconds']:.1f}s", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["CELL_SCHEMA_VERSION", "main"]

