"""Artifact paths, provenance receipts, and atomic writers for this study."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Any

from experiments.second_wave_dynamics.configuration import ExperimentSettings, sha256_file

from .model import STUDY


PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_ROOT = PROJECT_ROOT / "outputs" / STUDY
LOG_ROOT = PROJECT_ROOT / "logs" / STUDY
GRID_CSV = "final_state_grid.csv"
GRID_METADATA = "grid_metadata.json"
GRID_VALIDATION = "grid_validation.json"
EXAMPLE_CSV = "withdrawal_example.csv"
EXAMPLE_METADATA = "example_metadata.json"
EXAMPLE_VALIDATION = "example_validation.json"


def code_sha256(settings: ExperimentSettings) -> str:
    sources = sorted((PROJECT_ROOT / "src").rglob("*.py"))
    sources.extend(sorted((PROJECT_ROOT / "experiments" / STUDY).glob("*.py")))
    sources.extend(PROJECT_ROOT / "experiments" / "second_wave_dynamics" / name for name in ("configuration.py", "model.py"))
    sources.append(settings.config_path)
    payload = "".join(f"{sha256_file(path)}  {path.relative_to(PROJECT_ROOT).as_posix()}\n" for path in sorted(set(sources)))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def input_receipts(settings: ExperimentSettings) -> dict[str, dict[str, object]]:
    for key in ("mixing_validation", "risk_validation"):
        record = json.loads(settings.input_paths[key].read_text(encoding="utf-8"))
        if record.get("status") != "valid":
            raise ValueError(f"the {key} source has no valid validation receipt")
    return {
        key: {"path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for key, path in settings.input_paths.items()
    }


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError("cannot write an empty result table")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def write_json(path: Path, record: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(record, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    os.replace(temporary, path)


def receipt(path: Path, rows: int) -> dict[str, object]:
    return {"path": path.relative_to(PROJECT_ROOT).as_posix(), "rows": rows, "bytes": path.stat().st_size, "sha256": sha256_file(path)}


__all__ = ["EXAMPLE_CSV", "EXAMPLE_METADATA", "EXAMPLE_VALIDATION", "GRID_CSV", "GRID_METADATA", "GRID_VALIDATION", "LOG_ROOT", "OUTPUT_ROOT", "PROJECT_ROOT", "code_sha256", "input_receipts", "receipt", "sha256_file", "write_csv", "write_json"]
