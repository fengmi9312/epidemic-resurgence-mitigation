"""Validated settings and provenance for the formal free-screening study."""

from __future__ import annotations

from dataclasses import dataclass, fields
import hashlib
import json
import math
from pathlib import Path

from experiments.screening_profiles import DEFAULT_SCREENING_VERSION, SCREENING_PROFILES
from experiments.second_wave_dynamics.configuration import (
    ExperimentSettings as CommonExperimentSettings,
    ModelSettings,
    OBJECTIVES,
    PROJECT_ROOT,
    SearchSettings,
    load_settings as load_common_settings,
    sha256_file,
)


DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "experiments" / f"free_screening_dynamics_{DEFAULT_SCREENING_VERSION}.json"
EXPECTED_SCREENING_GROUP_LABELS = ("0-19", "20-39", "40-59", "60+")
EXPECTED_MODEL_AGE_TO_SCREENING_GROUP = (0, 0, 1, 1, 2, 2, 3, 3)
EXPECTED_SCREENING_BOUNDS = ((0.0, 1.0),) * 4


@dataclass(frozen=True)
class ScreeningSettings:
    """Scientific interpretation and domain of the four screening variables."""

    group_labels: tuple[str, ...]
    model_age_to_screening_group: tuple[int, ...]
    bounds: tuple[tuple[float, float], ...]
    weibull_shape: float
    weibull_scale_days: float

    @property
    def variable_count(self) -> int:
        return len(self.group_labels)


@dataclass(frozen=True)
class ExperimentSettings(CommonExperimentSettings):
    screening: ScreeningSettings


def code_sha256(config_path: str | Path) -> str:
    """Hash this experiment and every shared code tree it executes."""
    paths = set(PROJECT_ROOT.glob("src/**/*.py"))
    paths.update((PROJECT_ROOT / "experiments" / "free_screening_dynamics").glob("*.py"))
    paths.add(PROJECT_ROOT / "experiments" / "screening_profiles.py")
    paths.add(PROJECT_ROOT / "experiments" / "second_wave_dynamics" / "configuration.py")
    paths.add(Path(config_path).resolve())
    records = []
    for path in sorted(paths):
        relative = path.resolve().relative_to(PROJECT_ROOT).as_posix()
        records.append(f"{sha256_file(path)}  {relative}\n")
    return hashlib.sha256("".join(records).encode("utf-8")).hexdigest()


def _screening_settings(raw: object, version: str) -> ScreeningSettings:
    if not isinstance(raw, dict):
        raise ValueError("screening must be a JSON object")
    required = {"group_labels", "model_age_to_screening_group", "bounds", "weibull_shape", "weibull_scale_days"}
    if set(raw) != required:
        raise ValueError(f"screening must contain exactly {sorted(required)}")

    labels = tuple(raw["group_labels"]) if isinstance(raw["group_labels"], list) else ()
    if labels != EXPECTED_SCREENING_GROUP_LABELS:
        raise ValueError(f"screening.group_labels must equal {EXPECTED_SCREENING_GROUP_LABELS}")

    mapping_raw = raw["model_age_to_screening_group"]
    if not isinstance(mapping_raw, list) or any(isinstance(value, bool) or not isinstance(value, int) for value in mapping_raw):
        raise ValueError("screening.model_age_to_screening_group must be an integer list")
    mapping = tuple(mapping_raw)
    if mapping != EXPECTED_MODEL_AGE_TO_SCREENING_GROUP:
        raise ValueError(f"screening.model_age_to_screening_group must equal {EXPECTED_MODEL_AGE_TO_SCREENING_GROUP}")

    bounds_raw = raw["bounds"]
    if (
        not isinstance(bounds_raw, list)
        or len(bounds_raw) != len(labels)
        or any(not isinstance(pair, list) or len(pair) != 2 for pair in bounds_raw)
        or any(isinstance(value, bool) for pair in bounds_raw for value in pair)
    ):
        raise ValueError("screening.bounds must contain one [lower, upper] pair per screening group")
    try:
        bounds = tuple(tuple(float(value) for value in pair) for pair in bounds_raw)
    except (TypeError, ValueError):
        raise ValueError("screening.bounds must contain finite numeric pairs") from None
    if any(not all(math.isfinite(value) for value in pair) for pair in bounds):
        raise ValueError("screening.bounds must contain finite numeric pairs")
    if bounds != EXPECTED_SCREENING_BOUNDS:
        raise ValueError("the formal screening variables must each be bounded to [0, 1]")

    expected = SCREENING_PROFILES[version]
    try:
        weibull_shape = float(raw["weibull_shape"])
        weibull_scale_days = float(raw["weibull_scale_days"])
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"screening Weibull shape/scale for {version} must equal {(expected.weibull_shape, expected.weibull_scale_days)}") from None
    if not math.isfinite(weibull_shape) or not math.isfinite(weibull_scale_days) or (weibull_shape, weibull_scale_days) != (expected.weibull_shape, expected.weibull_scale_days):
        raise ValueError(f"screening Weibull shape/scale for {version} must equal {(expected.weibull_shape, expected.weibull_scale_days)}")
    return ScreeningSettings(labels, mapping, bounds, weibull_shape, weibull_scale_days)


def load_settings(path: str | Path = DEFAULT_CONFIG_PATH) -> ExperimentSettings:
    """Load common formal-study settings plus the screening contract."""
    common = load_common_settings(path)
    if common.name != "free_screening_dynamics" or common.version not in SCREENING_PROFILES:
        raise ValueError(f"study.name/version must equal free_screening_dynamics and one of {tuple(SCREENING_PROFILES)}")
    with common.config_path.open("r", encoding="utf-8") as stream:
        raw = json.load(stream)
    declared_reduction = raw.get("study", {}).get("effective_infectiousness_reduction_percent")
    expected_reduction = SCREENING_PROFILES[common.version].effective_infectiousness_reduction_percent
    if isinstance(declared_reduction, bool) or declared_reduction != expected_reduction:
        raise ValueError(f"study.effective_infectiousness_reduction_percent for {common.version} must equal {expected_reduction}")
    screening = _screening_settings(raw.get("screening"), common.version)
    expected_output_root = PROJECT_ROOT / "outputs" / "free_screening_dynamics" / common.version
    expected_log_root = PROJECT_ROOT / "logs" / "free_screening_dynamics" / common.version
    if common.output_root != expected_output_root or common.log_root != expected_log_root:
        raise ValueError(f"formal artifacts for {common.version} must use matching free_screening_dynamics output and log roots")
    inherited = {field.name: getattr(common, field.name) for field in fields(CommonExperimentSettings)}
    return ExperimentSettings(**inherited, screening=screening)


__all__ = [
    "DEFAULT_CONFIG_PATH",
    "ExperimentSettings",
    "ModelSettings",
    "OBJECTIVES",
    "PROJECT_ROOT",
    "ScreeningSettings",
    "SearchSettings",
    "code_sha256",
    "load_settings",
    "sha256_file",
]
