"""Compressed shard storage for the 30,603-coordinate second-opt grid."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
from typing import Any, Iterable

from experiments.first_opt_dynamics.io import read_json_gz, sha256_file, write_json_gz_atomic


SHARD_SCHEMA_VERSION = "1.0"
STAGES = ("second_opt",)
_SHARD_FILENAME = re.compile(r"^chunk_(\d+)_(\d{6})\.json\.gz$")


def coordinate_key(identity: dict[str, Any]) -> tuple[str, int, int]:
    if not isinstance(identity, dict):
        raise ValueError("cell identity must be a JSON object")
    objective = identity.get("objective")
    r0_index = identity.get("r0_index")
    total_index = identity.get("total_index")
    if not isinstance(objective, str) or isinstance(r0_index, bool) or not isinstance(r0_index, int) or isinstance(total_index, bool) or not isinstance(total_index, int):
        raise ValueError("cell identity has invalid coordinate types")
    return objective, r0_index, total_index


def cell_identity(settings, objective: str, r0_index: int, total_index: int) -> dict[str, Any]:
    return {
        "study": settings.name,
        "version": settings.version,
        "region_code": settings.region_code,
        "objective": objective,
        "r0_index": int(r0_index),
        "r0": settings.r0_values[r0_index],
        "total_index": int(total_index),
        "screening_total": settings.screening_totals[total_index],
    }


def all_coordinates(settings) -> list[tuple[str, int, int]]:
    return [
        (objective, r0_index, total_index)
        for objective in settings.objectives
        for r0_index in range(len(settings.r0_values))
        for total_index in range(len(settings.screening_totals))
    ]


def canonical_sha256(value: Any) -> str:
    encoded = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def stage_root(settings, stage: str) -> Path:
    if stage not in STAGES:
        raise ValueError(f"unknown experiment stage: {stage}")
    return settings.output_root / stage


def shard_paths(settings, stage: str) -> list[Path]:
    return sorted((stage_root(settings, stage) / "shards").glob("*.json.gz"))


def stage_shard_manifest(settings, stage: str) -> dict[str, Any]:
    paths = shard_paths(settings, stage)
    digest = hashlib.sha256()
    total_bytes = 0
    for path in paths:
        size = path.stat().st_size
        total_bytes += size
        digest.update(f"{sha256_file(path)}  {size}  {path.name}\n".encode("utf-8"))
    return {"file_count": len(paths), "bytes": total_bytes, "sha256": digest.hexdigest()}


def load_stage_cells(settings, stage: str, config_digest: str, source_digest: str) -> dict[tuple[str, int, int], dict[str, Any]]:
    expected_provenance = {"config_sha256": config_digest, "code_sha256": source_digest}
    expected_coordinates = set(all_coordinates(settings))
    cells: dict[tuple[str, int, int], dict[str, Any]] = {}
    declared_chunk_counts: set[int] = set()
    for path in shard_paths(settings, stage):
        shard = read_json_gz(path)
        if shard.get("schema_version") != SHARD_SCHEMA_VERSION or shard.get("stage") != stage:
            raise ValueError(f"incompatible shard envelope: {path}")
        if shard.get("study") != settings.name or shard.get("version") != settings.version or shard.get("provenance") != expected_provenance:
            raise ValueError(f"shard provenance does not match the active experiment: {path}")
        match = _SHARD_FILENAME.fullmatch(path.name)
        chunk_index = shard.get("chunk_index")
        chunk_count = shard.get("chunk_count")
        if match is None or isinstance(chunk_index, bool) or not isinstance(chunk_index, int) or isinstance(chunk_count, bool) or not isinstance(chunk_count, int) or chunk_count < 1 or not 0 <= chunk_index < chunk_count or int(match.group(1)) != chunk_index:
            raise ValueError(f"invalid shard chunk envelope or filename: {path}")
        declared_chunk_counts.add(chunk_count)
        values = shard.get("cells")
        if not isinstance(values, list) or not values or shard.get("cell_count") != len(values):
            raise ValueError(f"shard must contain a non-empty cell list: {path}")
        for cell in values:
            if not isinstance(cell, dict) or cell.get("schema_version") != "1.0" or cell.get("stage") != stage or cell.get("status") != "complete" or cell.get("provenance") != expected_provenance:
                raise ValueError(f"invalid {stage} cell in shard: {path}")
            try:
                key = coordinate_key(cell.get("identity"))
            except (TypeError, ValueError) as exception:
                raise ValueError(f"invalid cell identity in shard {path}: {exception}") from None
            if key not in expected_coordinates or cell["identity"] != cell_identity(settings, *key):
                raise ValueError(f"cell identity does not match the configured grid in shard: {path}")
            if key in cells:
                raise ValueError(f"duplicate coordinate {key} across {stage} shards")
            cells[key] = cell
    if len(declared_chunk_counts) > 1:
        raise ValueError(f"{stage} shards mix incompatible chunk counts: {sorted(declared_chunk_counts)}")
    return cells


def next_shard_sequence(settings, stage: str, chunk_index: int) -> int:
    sequences = []
    for path in shard_paths(settings, stage):
        match = _SHARD_FILENAME.fullmatch(path.name)
        if match is None:
            raise ValueError(f"invalid shard filename: {path.name}")
        if int(match.group(1)) == chunk_index:
            sequences.append(int(match.group(2)))
    return 0 if not sequences else max(sequences) + 1


def write_stage_shard(settings, stage: str, chunk_index: int, chunk_count: int, sequence: int, cells: Iterable[dict[str, Any]], config_digest: str, source_digest: str) -> Path:
    values = list(cells)
    if not values:
        raise ValueError("cannot write an empty result shard")
    if isinstance(chunk_index, bool) or not isinstance(chunk_index, int) or isinstance(chunk_count, bool) or not isinstance(chunk_count, int) or chunk_count < 1 or not 0 <= chunk_index < chunk_count:
        raise ValueError("invalid shard chunk coordinates")
    if isinstance(sequence, bool) or not isinstance(sequence, int) or sequence < 0:
        raise ValueError("shard sequence must be a non-negative integer")
    destination = stage_root(settings, stage) / "shards" / f"chunk_{chunk_index:02d}_{sequence:06d}.json.gz"
    payload = {
        "schema_version": SHARD_SCHEMA_VERSION,
        "study": settings.name,
        "version": settings.version,
        "stage": stage,
        "chunk_index": chunk_index,
        "chunk_count": chunk_count,
        "provenance": {"config_sha256": config_digest, "code_sha256": source_digest},
        "cell_count": len(values),
        "cells": values,
        "written_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    write_json_gz_atomic(destination, payload, replace=False)
    return destination


__all__ = [
    "SHARD_SCHEMA_VERSION",
    "STAGES",
    "all_coordinates",
    "canonical_sha256",
    "cell_identity",
    "coordinate_key",
    "load_stage_cells",
    "next_shard_sequence",
    "shard_paths",
    "stage_shard_manifest",
    "stage_root",
    "write_stage_shard",
]


