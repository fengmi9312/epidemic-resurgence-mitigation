"""Validated settings and provenance for fixed-total second-opt screening."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from importlib.metadata import version as package_version
import json
import math
import platform
from pathlib import Path
from typing import Any

from experiments.screening_profiles import DEFAULT_SCREENING_VERSION, SCREENING_PROFILES
from experiments.first_opt_dynamics.io import sha256_file


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "experiments" / f"second_opt_screening_dynamics_{DEFAULT_SCREENING_VERSION}.json"
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
INPUT_KEYS = ("mixing_dataset", "mixing_metadata", "mixing_validation", "risk_weights", "risk_metadata", "risk_validation")
SCREENING_GROUP_LABELS = ("0-19", "20-39", "40-59", "60+")
MODEL_AGE_TO_SCREENING_GROUP = (0, 0, 1, 1, 2, 2, 3, 3)
SCREENING_BOUNDS = ((0.0, 1.0),) * 4


@dataclass(frozen=True)
class ModelSettings:
    initial_infection: float
    time_step_days: float
    survival_steps: int
    weibull_shape: float
    weibull_scale_days: float
    search_ctol: float
    strict_ctol: float
    max_final_state_iterations: int


@dataclass(frozen=True)
class SearchSettings:
    fixed_slsqp_start_count: int
    slsqp_max_iterations: int
    slsqp_ftol: float
    slsqp_eps: float
    agreement_absolute_tolerances: dict[str, float]

    def normalized_agreement_tolerance(self, objective: str, total_population: float) -> float:
        if objective not in self.agreement_absolute_tolerances:
            raise ValueError(f"missing objective tolerance for {objective}")
        if not math.isfinite(total_population) or total_population <= 0.0:
            raise ValueError("total_population must be finite and positive")
        return self.agreement_absolute_tolerances[objective] / total_population


@dataclass(frozen=True)
class ScreeningSettings:
    group_labels: tuple[str, ...]
    model_age_to_screening_group: tuple[int, ...]
    bounds: tuple[tuple[float, float], ...]
    weibull_shape: float
    weibull_scale_days: float


@dataclass(frozen=True)
class ExperimentSettings:
    config_path: Path
    name: str
    version: str
    region_code: str
    objectives: tuple[str, ...]
    contact_variant: str
    r0_values: tuple[float, ...]
    screening_totals: tuple[float, ...]
    input_paths: dict[str, Path]
    model: ModelSettings
    screening: ScreeningSettings
    search: SearchSettings
    default_workers: int
    cell_block_size: int
    shard_cell_count: int
    thread_environment: dict[str, str]
    output_root: Path
    log_root: Path
    summary_filename: str
    age_distribution_filename: str
    metadata_filename: str
    validation_filename: str

    @property
    def expected_cell_count(self) -> int:
        return len(self.objectives) * len(self.r0_values) * len(self.screening_totals)


def runtime_versions() -> dict[str, str]:
    """Return numerical-runtime versions that affect reproducibility."""
    return {
        "python_implementation": platform.python_implementation(),
        "python": platform.python_version(),
        "numpy": package_version("numpy"),
        "scipy": package_version("scipy"),
    }


def code_sha256(config_path: str | Path) -> str:
    """Hash this experiment and every imported scientific/runtime dependency."""
    experiment_root = PROJECT_ROOT / "experiments" / "second_opt_screening_dynamics"
    paths = list((PROJECT_ROOT / "src").rglob("*.py"))
    paths.extend(experiment_root.rglob("*.py"))
    shared_screening_root = PROJECT_ROOT / "experiments" / "free_screening_dynamics"
    paths.extend(shared_screening_root / name for name in ("configuration.py", "model.py"))
    paths.append(PROJECT_ROOT / "experiments" / "screening_profiles.py")
    paths.append(PROJECT_ROOT / "experiments" / "second_wave_dynamics" / "configuration.py")
    paths.append(PROJECT_ROOT / "experiments" / "first_opt_dynamics" / "io.py")
    slurm_root = experiment_root / "slurm"
    if slurm_root.is_dir():
        paths.extend(path for path in slurm_root.rglob("*") if path.is_file())
    paths.append(Path(config_path).resolve())
    records = []
    for path in sorted(set(path.resolve() for path in paths)):
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        records.append(f"{sha256_file(path)}  {relative}\n")
    records.append(f"runtime  {json.dumps(runtime_versions(), sort_keys=True, separators=(',', ':'))}\n")
    return hashlib.sha256("".join(records).encode("utf-8")).hexdigest()


def _mapping(value: Any, name: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a JSON object")
    return value


def _finite(value: Any, name: str, *, positive: bool = False, nonnegative: bool = False) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite number")
    result = float(value)
    if not math.isfinite(result) or (positive and result <= 0.0) or (nonnegative and result < 0.0):
        raise ValueError(f"{name} has an invalid value")
    return result


def _integer(value: Any, name: str, *, minimum: int = 1) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return value


def _project_path(value: Any, name: str) -> Path:
    if not isinstance(value, str) or not value.strip() or Path(value).is_absolute():
        raise ValueError(f"{name} must be a non-empty project-relative path")
    path = (PROJECT_ROOT / value).resolve()
    if not path.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"{name} escapes the project root")
    return path


def _filename(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip() or Path(value).name != value:
        raise ValueError(f"{name} must be one filename without directories")
    return value


def _grid(raw: dict[str, Any], name: str, *, expected_start: float, expected_step: float, expected_count: int, expected_end: float) -> tuple[float, ...]:
    start = _finite(raw.get("start"), f"{name}.start", nonnegative=True)
    step = _finite(raw.get("step"), f"{name}.step", positive=True)
    count = _integer(raw.get("count"), f"{name}.count")
    values = tuple(round(start + step * index, 12) for index in range(count))
    if count != expected_count or start != expected_start or step != expected_step or values[-1] != expected_end:
        raise ValueError(f"{name} must contain {expected_count} values from {expected_start} through {expected_end} by {expected_step}")
    return values


def _objective_tolerances(raw: dict[str, Any]) -> dict[str, float]:
    values = _mapping(raw.get("agreement_absolute_tolerances"), "search.agreement_absolute_tolerances")
    if set(values) != set(OBJECTIVES):
        raise ValueError(f"search.agreement_absolute_tolerances must contain exactly {OBJECTIVES}")
    return {objective: _finite(values[objective], f"search.agreement_absolute_tolerances.{objective}", positive=True) for objective in OBJECTIVES}


def _screening_settings(raw: dict[str, Any], version: str) -> ScreeningSettings:
    required = {"group_labels", "model_age_to_screening_group", "bounds", "weibull_shape", "weibull_scale_days"}
    if set(raw) != required:
        raise ValueError(f"screening must contain exactly {sorted(required)}")
    labels_raw = raw["group_labels"]
    labels = tuple(labels_raw) if isinstance(labels_raw, list) else ()
    mapping_raw = raw["model_age_to_screening_group"]
    if not isinstance(mapping_raw, list) or any(isinstance(value, bool) or not isinstance(value, int) for value in mapping_raw):
        raise ValueError("screening.model_age_to_screening_group must be an integer list")
    mapping = tuple(mapping_raw)
    bounds_raw = raw["bounds"]
    if not isinstance(bounds_raw, list) or len(bounds_raw) != 4 or any(not isinstance(pair, list) or len(pair) != 2 for pair in bounds_raw) or any(isinstance(value, bool) for pair in bounds_raw for value in pair):
        raise ValueError("screening.bounds must contain four numeric [lower, upper] pairs")
    try:
        bounds = tuple(tuple(float(value) for value in pair) for pair in bounds_raw)
    except (TypeError, ValueError):
        raise ValueError("screening.bounds must contain four numeric [lower, upper] pairs") from None
    if labels != SCREENING_GROUP_LABELS or mapping != MODEL_AGE_TO_SCREENING_GROUP or bounds != SCREENING_BOUNDS:
        raise ValueError("screening groups, age mapping, and [0, 1] bounds must match the formal four-control contract")
    shape = _finite(raw.get("weibull_shape"), "screening.weibull_shape", positive=True)
    scale = _finite(raw.get("weibull_scale_days"), "screening.weibull_scale_days", positive=True)
    expected = SCREENING_PROFILES[version]
    expected_weibull = (expected.weibull_shape, expected.weibull_scale_days)
    if (shape, scale) != expected_weibull:
        raise ValueError(f"screening Weibull shape/scale for {version} must equal {expected_weibull}")
    return ScreeningSettings(labels, mapping, bounds, shape, scale)


def load_settings(path: str | Path = DEFAULT_CONFIG_PATH) -> ExperimentSettings:
    config_path = Path(path).resolve()
    if not config_path.is_relative_to(PROJECT_ROOT) or not config_path.is_file():
        raise FileNotFoundError(f"experiment config not found inside the project: {config_path}")
    with config_path.open("r", encoding="utf-8") as stream:
        raw = json.load(stream)
    if raw.get("schema_version") != "1.0":
        raise ValueError("experiment schema_version must equal '1.0'")

    study = _mapping(raw.get("study"), "study")
    name = str(study.get("name", "")).strip()
    version = str(study.get("version", "")).strip()
    objectives = tuple(study.get("objectives", ()))
    if name != "second_opt_screening_dynamics" or version not in SCREENING_PROFILES:
        raise ValueError(f"study.name/version must equal second_opt_screening_dynamics and one of {tuple(SCREENING_PROFILES)}")
    declared_reduction = study.get("effective_infectiousness_reduction_percent")
    expected_reduction = SCREENING_PROFILES[version].effective_infectiousness_reduction_percent
    if isinstance(declared_reduction, bool) or declared_reduction != expected_reduction:
        raise ValueError(f"study.effective_infectiousness_reduction_percent for {version} must equal {expected_reduction}")
    if objectives != OBJECTIVES:
        raise ValueError(f"study.objectives must equal {OBJECTIVES}")
    if str(study.get("region_code", "")).zfill(3) != "840":
        raise ValueError("this formal experiment is fixed to United States M49 code 840")
    if str(study.get("contact_variant", "")).strip().casefold() != "reciprocal":
        raise ValueError("the formal experiment requires reciprocal Prem/WPP contact inputs")
    r0_values = _grid(_mapping(study.get("r0"), "study.r0"), "study.r0", expected_start=1.0, expected_step=0.1, expected_count=101, expected_end=11.0)
    screening_totals = _grid(_mapping(study.get("screening_total"), "study.screening_total"), "study.screening_total", expected_start=0.0, expected_step=0.01, expected_count=101, expected_end=1.0)

    inputs = _mapping(raw.get("inputs"), "inputs")
    input_paths = {key: _project_path(inputs.get(key), f"inputs.{key}") for key in INPUT_KEYS}
    if any(not value.is_relative_to(PROJECT_ROOT / "data_assets") for value in input_paths.values()):
        raise ValueError("all formal inputs must remain below data_assets")

    model_raw = _mapping(raw.get("model"), "model")
    model = ModelSettings(
        initial_infection=_finite(model_raw.get("initial_infection"), "model.initial_infection", nonnegative=True),
        time_step_days=_finite(model_raw.get("time_step_days"), "model.time_step_days", positive=True),
        survival_steps=_integer(model_raw.get("survival_steps"), "model.survival_steps", minimum=2),
        weibull_shape=_finite(model_raw.get("weibull_shape"), "model.weibull_shape", positive=True),
        weibull_scale_days=_finite(model_raw.get("weibull_scale_days"), "model.weibull_scale_days", positive=True),
        search_ctol=_finite(model_raw.get("search_ctol"), "model.search_ctol", positive=True),
        strict_ctol=_finite(model_raw.get("strict_ctol"), "model.strict_ctol", positive=True),
        max_final_state_iterations=_integer(model_raw.get("max_final_state_iterations"), "model.max_final_state_iterations"),
    )
    if not 0.0 <= model.initial_infection < 1.0 or model.strict_ctol >= model.search_ctol:
        raise ValueError("initial infection or final-state tolerance ordering is invalid")
    if not math.isclose((model.survival_steps - 1) * model.time_step_days, 30.0, rel_tol=0.0, abs_tol=1e-12):
        raise ValueError("the formal survival grid must end at 30 days")

    screening = _screening_settings(_mapping(raw.get("screening"), "screening"), version)

    search_raw = _mapping(raw.get("search"), "search")
    search = SearchSettings(
        fixed_slsqp_start_count=_integer(search_raw.get("fixed_slsqp_start_count"), "search.fixed_slsqp_start_count", minimum=2),
        slsqp_max_iterations=_integer(search_raw.get("slsqp_max_iterations"), "search.slsqp_max_iterations"),
        slsqp_ftol=_finite(search_raw.get("slsqp_ftol"), "search.slsqp_ftol", nonnegative=True),
        slsqp_eps=_finite(search_raw.get("slsqp_eps"), "search.slsqp_eps", positive=True),
        agreement_absolute_tolerances=_objective_tolerances(search_raw),
    )
    if search.fixed_slsqp_start_count != 32:
        raise ValueError("the formal second-opt experiment requires exactly 32 fixed-total SLSQP starts")

    runtime = _mapping(raw.get("runtime"), "runtime")
    thread_environment = _mapping(runtime.get("thread_environment"), "runtime.thread_environment")
    required_thread_variables = {"OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"}
    if set(thread_environment) != required_thread_variables or any(str(value) != "1" for value in thread_environment.values()):
        raise ValueError("runtime.thread_environment must pin all four numerical libraries to one thread")

    artifacts = _mapping(raw.get("artifacts"), "artifacts")
    output_root = _project_path(artifacts.get("output_root"), "artifacts.output_root")
    log_root = _project_path(artifacts.get("log_root"), "artifacts.log_root")
    expected_output_root = PROJECT_ROOT / "outputs" / "second_opt_screening_dynamics" / version
    expected_log_root = PROJECT_ROOT / "logs" / "second_opt_screening_dynamics" / version
    if output_root != expected_output_root or log_root != expected_log_root:
        raise ValueError(f"formal artifacts for {version} must use matching second_opt_screening_dynamics output and log roots")

    return ExperimentSettings(
        config_path=config_path,
        name=name,
        version=version,
        region_code="840",
        objectives=objectives,
        contact_variant="reciprocal",
        r0_values=r0_values,
        screening_totals=screening_totals,
        input_paths=input_paths,
        model=model,
        screening=screening,
        search=search,
        default_workers=_integer(runtime.get("default_workers"), "runtime.default_workers"),
        cell_block_size=_integer(runtime.get("cell_block_size"), "runtime.cell_block_size"),
        shard_cell_count=_integer(runtime.get("shard_cell_count"), "runtime.shard_cell_count"),
        thread_environment={str(key): str(value) for key, value in thread_environment.items()},
        output_root=output_root,
        log_root=log_root,
        summary_filename=_filename(artifacts.get("summary_filename"), "artifacts.summary_filename"),
        age_distribution_filename=_filename(artifacts.get("age_distribution_filename"), "artifacts.age_distribution_filename"),
        metadata_filename=_filename(artifacts.get("metadata_filename"), "artifacts.metadata_filename"),
        validation_filename=_filename(artifacts.get("validation_filename"), "artifacts.validation_filename"),
    )


__all__ = [
    "DEFAULT_CONFIG_PATH",
    "ExperimentSettings",
    "ModelSettings",
    "OBJECTIVES",
    "PROJECT_ROOT",
    "SearchSettings",
    "ScreeningSettings",
    "code_sha256",
    "load_settings",
    "runtime_versions",
    "sha256_file",
]
