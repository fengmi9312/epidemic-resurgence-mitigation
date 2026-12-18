"""Validated settings and provenance for fixed-total first-opt screening."""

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
from .io import sha256_file


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "experiments" / f"first_opt_screening_dynamics_{DEFAULT_SCREENING_VERSION}.json"
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
INPUT_KEYS = ("mixing_dataset", "mixing_metadata", "mixing_validation", "risk_weights", "risk_metadata", "risk_validation")
EXPECTED_SCREENING_GROUP_LABELS = ("0-19", "20-39", "40-59", "60+")
EXPECTED_MODEL_AGE_TO_SCREENING_GROUP = (0, 0, 1, 1, 2, 2, 3, 3)
EXPECTED_SCREENING_BOUNDS = ((0.0, 1.0),) * 4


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
class ScreeningSettings:
    group_labels: tuple[str, ...]
    model_age_to_screening_group: tuple[int, ...]
    bounds: tuple[tuple[float, float], ...]
    weibull_shape: float
    weibull_scale_days: float

    @property
    def variable_count(self) -> int:
        return len(self.group_labels)


@dataclass(frozen=True)
class SearchSettings:
    base_seed: int
    fixed_slsqp_start_count: int
    buffer_secondary_slsqp_start_count: int
    slsqp_max_iterations: int
    slsqp_ftol: float
    slsqp_eps: float
    buffer_de_repeats: int
    buffer_de_max_iterations: int
    buffer_de_population_size: int
    buffer_de_tolerance: float
    buffer_de_absolute_tolerance: float
    buffer_retry_repeats: int
    buffer_retry_max_iterations: int
    agreement_absolute_tolerances: dict[str, float]
    buffer_primary_tie_absolute_tolerances: dict[str, float]
    secondary_screening_total_tolerance: float
    buffer_rt_threshold_tolerance: float

    def normalized_agreement_tolerance(self, objective: str, total_population: float) -> float:
        return _normalized_absolute_tolerance(self.agreement_absolute_tolerances, objective, total_population)

    def normalized_buffer_tie_tolerance(self, objective: str, total_population: float) -> float:
        return _normalized_absolute_tolerance(self.buffer_primary_tie_absolute_tolerances, objective, total_population)


@dataclass(frozen=True)
class VaccinationSettings:
    allocation_interpretation: str
    efficacy: float
    rt_target: float
    inequality_tolerance: float
    local_start_count: int
    slsqp_max_iterations: int
    slsqp_ftol: float
    slsqp_eps: float
    agreement_total_coverage_tolerance: float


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
    vaccination: VaccinationSettings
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
    """Return numerical-runtime versions that affect optimization reproducibility."""
    return {
        "python_implementation": platform.python_implementation(),
        "python": platform.python_version(),
        "numpy": package_version("numpy"),
        "scipy": package_version("scipy"),
    }


def code_sha256(config_path: str | Path) -> str:
    """Hash scientific code, configuration, and numerical-runtime versions."""
    experiment_root = PROJECT_ROOT / "experiments" / "first_opt_screening_dynamics"
    paths = list((PROJECT_ROOT / "src").rglob("*.py"))
    paths.extend(experiment_root.rglob("*.py"))
    shared_dependency_root = PROJECT_ROOT / "experiments" / "free_screening_dynamics"
    paths.extend(shared_dependency_root / name for name in ("configuration.py", "model.py"))
    paths.append(PROJECT_ROOT / "experiments" / "screening_profiles.py")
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


def _objective_tolerances(raw: dict[str, Any], name: str, *, positive: bool = False) -> dict[str, float]:
    values = _mapping(raw.get(name), f"search.{name}")
    if set(values) != set(OBJECTIVES):
        raise ValueError(f"search.{name} must contain exactly {OBJECTIVES}")
    return {objective: _finite(values[objective], f"search.{name}.{objective}", positive=positive, nonnegative=not positive) for objective in OBJECTIVES}


def _normalized_absolute_tolerance(values: dict[str, float], objective: str, total_population: float) -> float:
    if objective not in values:
        raise ValueError(f"missing objective tolerance for {objective}")
    if not math.isfinite(total_population) or total_population <= 0.0:
        raise ValueError("total_population must be finite and positive")
    return values[objective] / total_population


def _screening_settings(raw: Any, version: str) -> ScreeningSettings:
    values = _mapping(raw, "screening")
    required = {"group_labels", "model_age_to_screening_group", "bounds", "weibull_shape", "weibull_scale_days"}
    if set(values) != required:
        raise ValueError(f"screening must contain exactly {sorted(required)}")
    labels = tuple(values["group_labels"]) if isinstance(values["group_labels"], list) else ()
    if labels != EXPECTED_SCREENING_GROUP_LABELS:
        raise ValueError(f"screening.group_labels must equal {EXPECTED_SCREENING_GROUP_LABELS}")
    mapping_raw = values["model_age_to_screening_group"]
    if not isinstance(mapping_raw, list) or any(isinstance(value, bool) or not isinstance(value, int) for value in mapping_raw):
        raise ValueError("screening.model_age_to_screening_group must be an integer list")
    mapping = tuple(mapping_raw)
    if mapping != EXPECTED_MODEL_AGE_TO_SCREENING_GROUP:
        raise ValueError(f"screening.model_age_to_screening_group must equal {EXPECTED_MODEL_AGE_TO_SCREENING_GROUP}")
    bounds_raw = values["bounds"]
    if not isinstance(bounds_raw, list) or len(bounds_raw) != 4 or any(not isinstance(pair, list) or len(pair) != 2 for pair in bounds_raw) or any(isinstance(value, bool) for pair in bounds_raw for value in pair):
        raise ValueError("screening.bounds must contain four [lower, upper] pairs")
    try:
        bounds = tuple(tuple(float(value) for value in pair) for pair in bounds_raw)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("screening.bounds must contain finite numeric pairs") from None
    if any(not all(math.isfinite(value) for value in pair) for pair in bounds) or bounds != EXPECTED_SCREENING_BOUNDS:
        raise ValueError("the formal screening variables must each be bounded to [0, 1]")
    shape = _finite(values["weibull_shape"], "screening.weibull_shape", positive=True)
    scale = _finite(values["weibull_scale_days"], "screening.weibull_scale_days", positive=True)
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
    objectives = tuple(study.get("objectives", ()))
    if objectives != OBJECTIVES:
        raise ValueError(f"study.objectives must equal {OBJECTIVES}")
    if str(study.get("region_code", "")).zfill(3) != "840":
        raise ValueError("this formal experiment is fixed to United States M49 code 840")
    if str(study.get("contact_variant", "")).strip().casefold() != "reciprocal":
        raise ValueError("the formal experiment requires reciprocal Prem/WPP contact inputs")
    r0_values = _grid(_mapping(study.get("r0"), "study.r0"), "study.r0", expected_start=1.0, expected_step=0.1, expected_count=101, expected_end=11.0)
    screening_totals = _grid(_mapping(study.get("screening_total"), "study.screening_total"), "study.screening_total", expected_start=0.0, expected_step=0.01, expected_count=101, expected_end=1.0)
    name = str(study.get("name", "")).strip()
    version = str(study.get("version", "")).strip()
    if name != "first_opt_screening_dynamics" or version not in SCREENING_PROFILES:
        raise ValueError(f"study.name/version must equal first_opt_screening_dynamics and one of {tuple(SCREENING_PROFILES)}")
    declared_reduction = study.get("effective_infectiousness_reduction_percent")
    expected_reduction = SCREENING_PROFILES[version].effective_infectiousness_reduction_percent
    if isinstance(declared_reduction, bool) or declared_reduction != expected_reduction:
        raise ValueError(f"study.effective_infectiousness_reduction_percent for {version} must equal {expected_reduction}")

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

    screening = _screening_settings(raw.get("screening"), version)

    search_raw = _mapping(raw.get("search"), "search")
    search = SearchSettings(
        base_seed=_integer(search_raw.get("base_seed"), "search.base_seed", minimum=0),
        fixed_slsqp_start_count=_integer(search_raw.get("fixed_slsqp_start_count"), "search.fixed_slsqp_start_count", minimum=2),
        buffer_secondary_slsqp_start_count=_integer(search_raw.get("buffer_secondary_slsqp_start_count"), "search.buffer_secondary_slsqp_start_count", minimum=2),
        slsqp_max_iterations=_integer(search_raw.get("slsqp_max_iterations"), "search.slsqp_max_iterations"),
        slsqp_ftol=_finite(search_raw.get("slsqp_ftol"), "search.slsqp_ftol", nonnegative=True),
        slsqp_eps=_finite(search_raw.get("slsqp_eps"), "search.slsqp_eps", positive=True),
        buffer_de_repeats=_integer(search_raw.get("buffer_de_repeats"), "search.buffer_de_repeats", minimum=2),
        buffer_de_max_iterations=_integer(search_raw.get("buffer_de_max_iterations"), "search.buffer_de_max_iterations", minimum=0),
        buffer_de_population_size=_integer(search_raw.get("buffer_de_population_size"), "search.buffer_de_population_size"),
        buffer_de_tolerance=_finite(search_raw.get("buffer_de_tolerance"), "search.buffer_de_tolerance", nonnegative=True),
        buffer_de_absolute_tolerance=_finite(search_raw.get("buffer_de_absolute_tolerance"), "search.buffer_de_absolute_tolerance", nonnegative=True),
        buffer_retry_repeats=_integer(search_raw.get("buffer_retry_repeats"), "search.buffer_retry_repeats", minimum=2),
        buffer_retry_max_iterations=_integer(search_raw.get("buffer_retry_max_iterations"), "search.buffer_retry_max_iterations", minimum=0),
        agreement_absolute_tolerances=_objective_tolerances(search_raw, "agreement_absolute_tolerances"),
        buffer_primary_tie_absolute_tolerances=_objective_tolerances(search_raw, "buffer_primary_tie_absolute_tolerances", positive=True),
        secondary_screening_total_tolerance=_finite(search_raw.get("secondary_screening_total_tolerance"), "search.secondary_screening_total_tolerance", nonnegative=True),
        buffer_rt_threshold_tolerance=_finite(search_raw.get("buffer_rt_threshold_tolerance"), "search.buffer_rt_threshold_tolerance", nonnegative=True),
    )
    if search.buffer_retry_repeats < search.buffer_de_repeats or search.buffer_retry_max_iterations < search.buffer_de_max_iterations:
        raise ValueError("buffer retry search must be at least as strong as the primary DE search")
    if search.fixed_slsqp_start_count != 32 or search.buffer_secondary_slsqp_start_count != 16:
        raise ValueError("the formal screening searches require 32 fixed starts and 16 secondary starts")

    vaccine_raw = _mapping(raw.get("vaccination"), "vaccination")
    allocation_interpretation = str(vaccine_raw.get("allocation_interpretation", "")).strip()
    if allocation_interpretation != "susceptible_targeted_coverage_equivalent":
        raise ValueError("vaccination.allocation_interpretation must explicitly declare susceptible_targeted_coverage_equivalent")
    vaccination = VaccinationSettings(
        allocation_interpretation=allocation_interpretation,
        efficacy=_finite(vaccine_raw.get("efficacy"), "vaccination.efficacy", positive=True),
        rt_target=_finite(vaccine_raw.get("rt_target"), "vaccination.rt_target", positive=True),
        inequality_tolerance=_finite(vaccine_raw.get("inequality_tolerance"), "vaccination.inequality_tolerance", nonnegative=True),
        local_start_count=_integer(vaccine_raw.get("local_start_count"), "vaccination.local_start_count", minimum=2),
        slsqp_max_iterations=_integer(vaccine_raw.get("slsqp_max_iterations"), "vaccination.slsqp_max_iterations"),
        slsqp_ftol=_finite(vaccine_raw.get("slsqp_ftol"), "vaccination.slsqp_ftol", nonnegative=True),
        slsqp_eps=_finite(vaccine_raw.get("slsqp_eps"), "vaccination.slsqp_eps", positive=True),
        agreement_total_coverage_tolerance=_finite(vaccine_raw.get("agreement_total_coverage_tolerance"), "vaccination.agreement_total_coverage_tolerance", nonnegative=True),
    )
    if vaccination.efficacy != 0.9 or vaccination.rt_target != 0.999999:
        raise ValueError("the formal vaccination continuation requires efficacy=0.9 and Rt target=0.999999")
    if vaccination.efficacy > 1.0:
        raise ValueError("vaccination efficacy cannot exceed one")

    runtime = _mapping(raw.get("runtime"), "runtime")
    thread_environment = _mapping(runtime.get("thread_environment"), "runtime.thread_environment")
    required_thread_variables = {"OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"}
    if set(thread_environment) != required_thread_variables or any(str(value) != "1" for value in thread_environment.values()):
        raise ValueError("runtime.thread_environment must pin all four numerical libraries to one thread")

    artifacts = _mapping(raw.get("artifacts"), "artifacts")
    output_root = _project_path(artifacts.get("output_root"), "artifacts.output_root")
    log_root = _project_path(artifacts.get("log_root"), "artifacts.log_root")
    if not output_root.is_relative_to(PROJECT_ROOT / "outputs") or not log_root.is_relative_to(PROJECT_ROOT / "logs"):
        raise ValueError("formal outputs and logs must remain below their repository-root artifact directories")
    expected_output_root = PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / version
    expected_log_root = PROJECT_ROOT / "logs" / "first_opt_screening_dynamics" / version
    if output_root != expected_output_root or log_root != expected_log_root:
        raise ValueError(f"formal artifacts for {version} must use matching first_opt_screening_dynamics output and log roots")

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
        vaccination=vaccination,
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
    "VaccinationSettings",
    "code_sha256",
    "load_settings",
    "runtime_versions",
    "sha256_file",
]
