"""Small fixed-case configuration and repository-local artifact checks."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from experiments.free_screening_dynamics.configuration import ExperimentSettings, OBJECTIVES, PROJECT_ROOT, load_settings as load_base_settings


DEFAULT_CONFIG = PROJECT_ROOT / "config/experiments/screening_penalty_case_study_v6_r0_3.json"
PENALTIES = ("total", "fairness", "age")
PHASES = ("npi_on", "npi_off")


def writable(path: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"destination is outside the repository: {path}")
    protected = ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp")
    if any(resolved.is_relative_to(PROJECT_ROOT / name) for name in protected):
        raise ValueError(f"destination is read-only: {path}")
    return resolved


@dataclass(frozen=True)
class Settings:
    config_path: Path
    base: ExperimentSettings
    r0: float
    loss_caps: tuple[float, ...]
    seed: int
    baseline_repeats: int
    de_maxiter: int
    de_popsize: int
    penalty_starts: int
    local_maxiter: int
    importation_fraction: float
    check_importation_fraction: float
    sample_days: float
    max_phase_days: float
    relative_final_tolerance: float
    default_workers: int
    output_root: Path
    log_root: Path


def load_settings(path: Path = DEFAULT_CONFIG) -> Settings:
    config_path = Path(path).resolve()
    raw = json.loads(config_path.read_text(encoding="utf-8"))
    if raw["schema_version"] != "1.0" or raw["r0"] != 3.0:
        raise ValueError("this case study requires schema 1.0 and R0=3")
    if tuple(raw["objectives"]) != OBJECTIVES or tuple(raw["penalties"]) != PENALTIES:
        raise ValueError("the three objective and penalty labels must match the fixed study")
    if not np.array_equal(raw["age_priority_weights"], np.linspace(0.0, 1.0, 4)):
        raise ValueError("age priority uses four equally spaced age-rank weights")
    caps = tuple(float(value) for value in raw["loss_caps"])
    if caps != (0.001, 0.005, 0.01, 0.02, 0.05):
        raise ValueError("the fixed loss caps must be 0.1%, 0.5%, 1%, 2%, and 5%")
    base = load_base_settings(PROJECT_ROOT / raw["base_config"])
    if base.version != "v6":
        raise ValueError("this case study requires v6")
    search = raw["search"]
    for name, value in search.items():
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"search.{name} must be a positive integer")
    trajectory = raw["trajectory"]
    for name, value in trajectory.items():
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"trajectory.{name} must be finite and positive")
    if not trajectory["check_importation_fraction"] < trajectory["importation_fraction"] < base.model.initial_infection:
        raise ValueError("importation check must be smaller than primary importation and initial infection")
    if trajectory["relative_final_tolerance"] > min(caps) / 10:
        raise ValueError("trajectory tolerance must be at most one tenth of the smallest loss cap")
    if isinstance(raw["default_workers"], bool) or not isinstance(raw["default_workers"], int) or raw["default_workers"] < 1:
        raise ValueError("default_workers must be a positive integer")
    return Settings(config_path=config_path, base=base, r0=3.0, loss_caps=caps, **search, **trajectory,
                    default_workers=raw["default_workers"], output_root=writable(PROJECT_ROOT / raw["output_root"]),
                    log_root=writable(PROJECT_ROOT / raw["log_root"]))
