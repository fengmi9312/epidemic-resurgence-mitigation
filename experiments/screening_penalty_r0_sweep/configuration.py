"""Validated settings and provenance for the v6 screening-penalty R0 sweep."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import platform
from pathlib import Path
import sys

import numpy as np
import scipy

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, ExperimentSettings, load_settings as load_base_settings, sha256_file


DEFAULT_CONFIG = PROJECT_ROOT / "config/experiments/screening_penalty_r0_sweep_v6.json"
BASE_CONFIG = PROJECT_ROOT / "config/experiments/free_screening_dynamics_v6.json"
PENALTIES = ("total", "fairness", "age", "first_final")
ALLOCATION_PENALTIES = ("total", "fairness", "age")
PHASES = ("npi_on", "npi_off")
PROTECTED_LOCAL_ROOTS = tuple(PROJECT_ROOT / name for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"))


def writable(path: str | Path) -> Path:
    """Resolve one writable project path without crossing protected roots."""
    resolved = Path(path).resolve()
    if not resolved.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"destination is outside the repository: {path}")
    if any(resolved.is_relative_to(root) for root in PROTECTED_LOCAL_ROOTS):
        raise ValueError(f"destination is read-only: {path}")
    return resolved


def _mapping(value: object, name: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a JSON object")
    return value


def _positive_integer(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return value


def _project_path(value: object, name: str) -> Path:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a non-empty project-relative path")
    candidate = (PROJECT_ROOT / value).resolve()
    if Path(value).is_absolute() or not candidate.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"{name} must remain inside the project")
    return candidate


@dataclass(frozen=True)
class Settings:
    config_path: Path
    name: str
    version: str
    base: ExperimentSettings
    objectives: tuple[str, ...]
    penalties: tuple[str, ...]
    age_priority_weights: tuple[float, ...]
    r0_values: tuple[float, ...]
    loss_caps: tuple[float, ...]
    seed: int
    baseline_repeats: int
    de_maxiter: int
    de_popsize: int
    penalty_starts: int
    local_maxiter: int
    shared_local_maxiter: int
    shared_refinement_rounds: int
    default_workers: int
    thread_environment: dict[str, str]
    output_root: Path
    log_root: Path
    cell_filename: str
    summary_filename: str
    penalty_comparison_filename: str
    age_distribution_filename: str
    final_states_filename: str
    metadata_filename: str
    validation_filename: str

    @property
    def expected_cell_count(self) -> int:
        return len(self.r0_values)

    @property
    def expected_policy_count_per_cell(self) -> int:
        return len(self.objectives) * (1 + len(self.penalties) * len(self.loss_caps))

    def cell_directory(self, r0_index: int) -> Path:
        if r0_index < 0 or r0_index >= len(self.r0_values):
            raise ValueError("r0_index is outside the configured grid")
        return self.output_root / "cells" / f"r0_{int(round(10.0 * self.r0_values[r0_index])):03d}"


def load_settings(path: str | Path = DEFAULT_CONFIG) -> Settings:
    config_path = Path(path).resolve()
    if not config_path.is_relative_to(PROJECT_ROOT) or not config_path.is_file():
        raise FileNotFoundError(f"experiment config not found inside the project: {config_path}")
    raw = json.loads(config_path.read_text(encoding="utf-8"))
    if raw.get("schema_version") != "1.0":
        raise ValueError("schema_version must equal '1.0'")

    study = _mapping(raw.get("study"), "study")
    name, version = study.get("name"), study.get("version")
    if name != "screening_penalty_r0_sweep" or version != "v6":
        raise ValueError("study.name/version must equal screening_penalty_r0_sweep/v6")
    objectives = tuple(study.get("objectives", ()))
    penalties = tuple(study.get("penalties", ()))
    if objectives != OBJECTIVES or penalties != PENALTIES:
        raise ValueError(f"objectives and penalties must equal {OBJECTIVES} and {PENALTIES}")
    age_priority = tuple(float(value) for value in study.get("age_priority_weights", ()))
    if not np.array_equal(age_priority, np.linspace(0.0, 1.0, 4)):
        raise ValueError("age priority must use four equally spaced rank weights")

    grid = _mapping(study.get("r0"), "study.r0")
    if set(grid) != {"start", "step", "count"}:
        raise ValueError("study.r0 must contain start, step, and count")
    start, step = float(grid["start"]), float(grid["step"])
    count = _positive_integer(grid["count"], "study.r0.count")
    r0_values = tuple(round(start + step * index, 10) for index in range(count))
    if start != 1.0 or step != 0.1 or count != 101 or r0_values[-1] != 11.0:
        raise ValueError("the formal grid must be R0=1.0..11.0 in 0.1 increments (101 points)")

    caps = tuple(float(value) for value in raw.get("loss_caps", ()))
    if caps != (0.001, 0.005, 0.01, 0.02, 0.05):
        raise ValueError("loss caps must be 0.1%, 0.5%, 1%, 2%, and 5%")
    search = _mapping(raw.get("search"), "search")
    required_search = {"seed", "baseline_repeats", "de_maxiter", "de_popsize", "penalty_starts", "local_maxiter", "shared_local_maxiter", "shared_refinement_rounds"}
    if set(search) != required_search:
        raise ValueError(f"search must contain exactly {sorted(required_search)}")
    search_values = {key: _positive_integer(value, f"search.{key}") for key, value in search.items()}

    runtime = _mapping(raw.get("runtime"), "runtime")
    default_workers = _positive_integer(runtime.get("default_workers"), "runtime.default_workers")
    threads = _mapping(runtime.get("thread_environment"), "runtime.thread_environment")
    expected_threads = {name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")}
    if threads != expected_threads:
        raise ValueError("all four numerical thread variables must be pinned to one")

    base_path = _project_path(study.get("base_config"), "study.base_config")
    if base_path != BASE_CONFIG:
        raise ValueError("study.base_config must reference the formal free_screening_dynamics_v6 configuration")
    base = load_base_settings(base_path)
    if base.version != version:
        raise ValueError("the referenced free-screening configuration must be v6")

    artifacts = _mapping(raw.get("artifacts"), "artifacts")
    required_artifacts = {"output_root", "log_root", "cell_filename", "summary_filename", "penalty_comparison_filename", "age_distribution_filename", "final_states_filename", "metadata_filename", "validation_filename"}
    if set(artifacts) != required_artifacts:
        raise ValueError(f"artifacts must contain exactly {sorted(required_artifacts)}")
    output_root = writable(_project_path(artifacts["output_root"], "artifacts.output_root"))
    log_root = writable(_project_path(artifacts["log_root"], "artifacts.log_root"))
    if output_root != PROJECT_ROOT / "outputs/screening_penalty_r0_sweep/v6" or log_root != PROJECT_ROOT / "logs/screening_penalty_r0_sweep/v6":
        raise ValueError("formal output and log roots must use screening_penalty_r0_sweep/v6")
    filenames = {name: artifacts[name] for name in required_artifacts.difference({"output_root", "log_root"})}
    if any(not isinstance(value, str) or not value or Path(value).name != value for value in filenames.values()):
        raise ValueError("artifact filenames must be plain non-empty filenames")

    return Settings(config_path=config_path, name=name, version=version, base=base, objectives=objectives, penalties=penalties,
                    age_priority_weights=age_priority, r0_values=r0_values, loss_caps=caps, default_workers=default_workers,
                    thread_environment=dict(threads), output_root=output_root, log_root=log_root, **search_values, **filenames)


def input_manifest(settings: Settings) -> dict[str, dict[str, str]]:
    """Return the immutable scientific input manifest used by every cell."""
    paths = {"base_configuration": settings.base.config_path, **settings.base.input_paths}
    return {name: {"path": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(path)} for name, path in sorted(paths.items())}


def input_manifest_sha256(settings: Settings) -> str:
    payload = json.dumps(input_manifest(settings), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def runtime_versions() -> dict[str, str]:
    return {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform()}


def code_manifest(config_path: str | Path = DEFAULT_CONFIG) -> dict[str, str]:
    """Hash the complete terminal-state scientific and artifact pipeline."""
    config = Path(config_path).resolve()
    paths = set(PROJECT_ROOT.glob("src/**/*.py"))
    paths.update((PROJECT_ROOT / "experiments/free_screening_dynamics").glob("*.py"))
    paths.update((PROJECT_ROOT / "experiments/screening_penalty_r0_sweep").glob("*.py"))
    paths.update(PROJECT_ROOT / relative for relative in (
        "experiments/screening_profiles.py",
        "experiments/second_wave_dynamics/configuration.py",
        "experiments/screening_penalty_case_study/optimization.py",
        "experiments/screening_penalty_case_study/terminal_sweep.py",
    ))
    paths.add(BASE_CONFIG)
    paths.add(config)
    return {path.relative_to(PROJECT_ROOT).as_posix(): sha256_file(path) for path in sorted(paths)}


def code_sha256(config_path: str | Path = DEFAULT_CONFIG) -> str:
    payload = json.dumps(code_manifest(config_path), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


__all__ = [
    "ALLOCATION_PENALTIES", "BASE_CONFIG", "DEFAULT_CONFIG", "OBJECTIVES", "PENALTIES", "PHASES", "PROJECT_ROOT", "Settings",
    "code_manifest", "code_sha256", "input_manifest", "input_manifest_sha256", "load_settings", "runtime_versions", "sha256_file", "writable",
]
