"""Shared artifact paths and small serialization helpers for the two runners."""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import sys
from typing import Any

from .model import SETTINGS


PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_ROOT = PROJECT_ROOT / "outputs" / SETTINGS.name
LOG_ROOT = PROJECT_ROOT / "logs" / SETTINGS.name
GRID_FILENAME = "final_state_grid.csv"
GRID_METADATA_FILENAME = "final_state_grid_metadata.json"
GRID_VALIDATION_FILENAME = "final_state_grid_validation.json"
EXAMPLE_FILENAME = "withdrawal_example.csv"
EXAMPLE_METADATA_FILENAME = "withdrawal_example_metadata.json"
EXAMPLE_VALIDATION_FILENAME = "withdrawal_example_validation.json"
PER_100K = 100_000.0


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def code_sha256() -> str:
    records = []
    for path in sorted(Path(__file__).resolve().parent.glob("*.py")):
        records.append(f"{sha256_file(path)}  {path.relative_to(PROJECT_ROOT).as_posix()}\n")
    return hashlib.sha256("".join(records).encode("utf-8")).hexdigest()


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("cannot write an empty result table")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    os.replace(temporary, path)


def artifact_receipt(path: Path, rows: int) -> dict[str, Any]:
    return {
        "path": path.relative_to(PROJECT_ROOT).as_posix(),
        "rows": rows,
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def runtime_record() -> dict[str, Any]:
    packages = {}
    for package in ("numpy", "scipy"):
        try:
            packages[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            packages[package] = None
    return {"python": sys.version, "platform": platform.platform(), "packages": packages}


__all__ = [
    "EXAMPLE_FILENAME",
    "EXAMPLE_METADATA_FILENAME",
    "EXAMPLE_VALIDATION_FILENAME",
    "GRID_FILENAME",
    "GRID_METADATA_FILENAME",
    "GRID_VALIDATION_FILENAME",
    "LOG_ROOT",
    "OUTPUT_ROOT",
    "PER_100K",
    "PROJECT_ROOT",
    "artifact_receipt",
    "code_sha256",
    "runtime_record",
    "sha256_file",
    "write_csv",
    "write_json",
]
