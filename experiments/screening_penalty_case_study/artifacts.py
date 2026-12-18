"""Atomic case-study artifacts and scientific input/code provenance."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

import numpy as np

from experiments.free_screening_dynamics.configuration import PROJECT_ROOT, sha256_file
from .configuration import Settings, writable


def write_json(path: Path, payload: dict) -> None:
    destination = writable(path)
    temporary = writable(destination.with_suffix(destination.suffix + ".tmp"))
    writable(destination.parent).mkdir(parents=True, exist_ok=True)
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temporary, destination)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError("cannot write an empty case-study table")
    destination = writable(path)
    temporary = writable(destination.with_suffix(destination.suffix + ".tmp"))
    writable(destination.parent).mkdir(parents=True, exist_ok=True)
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, destination)


def write_npz(path: Path, arrays: dict) -> None:
    destination = writable(path)
    temporary = writable(destination.with_suffix(destination.suffix + ".tmp"))
    writable(destination.parent).mkdir(parents=True, exist_ok=True)
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    os.replace(temporary, destination)


def provenance(settings: Settings, component: str) -> dict:
    if component not in ("optimization", "trajectories"):
        raise ValueError("unknown scientific component")
    paths = set((PROJECT_ROOT / "src").rglob("*.py"))
    paths.update((PROJECT_ROOT / "experiments/free_screening_dynamics").glob("*.py"))
    paths.update(PROJECT_ROOT / relative for relative in (
        "experiments/screening_profiles.py", "experiments/second_wave_dynamics/configuration.py",
        "experiments/screening_penalty_case_study/configuration.py",
        f"experiments/screening_penalty_case_study/{component}.py",
    ))
    code = {path.relative_to(PROJECT_ROOT).as_posix(): sha256_file(path) for path in sorted(paths)}
    inputs = {name: {"path": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(path)} for name, path in settings.base.input_paths.items()}
    for name in ("mixing_validation", "risk_validation"):
        if json.loads(settings.base.input_paths[name].read_text(encoding="utf-8")).get("status") != "valid":
            raise ValueError(f"input receipt is not valid: {name}")
    return {
        "component": component, "study_config_sha256": sha256_file(settings.config_path),
        "base_config_sha256": sha256_file(settings.base.config_path), "inputs": inputs,
        "code_files": code, "code_sha256": hashlib.sha256(json.dumps(code, sort_keys=True).encode()).hexdigest(),
    }


def trajectory_key(rates) -> str:
    return hashlib.sha256(np.asarray(rates, dtype="<f8").tobytes()).hexdigest()[:20]
