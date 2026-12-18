"""Declared settings and provenance helpers for the formal closure study."""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json
import math
from pathlib import Path
from typing import Any


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "experiments" / "second_wave_dynamics.json"
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
INPUT_KEYS = ("mixing_dataset", "mixing_metadata", "mixing_validation", "risk_weights", "risk_metadata", "risk_validation")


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
    base_seed: int
    de_repeats: int
    de_max_iterations: int
    de_population_size: int
    de_tolerance: float
    de_absolute_tolerance: float
    slsqp_start_count: int
    slsqp_max_iterations: int
    slsqp_ftol: float
    slsqp_eps: float
    agreement_absolute_tolerances: dict[str, float]
    free_search_reference: tuple[Path, str] | None = None

    def normalized_agreement_tolerance(self, objective: str, total_population: float) -> float:
        if objective not in self.agreement_absolute_tolerances:
            raise ValueError(f"missing agreement tolerance for objective: {objective}")
        if not math.isfinite(total_population) or total_population <= 0.0:
            raise ValueError("total_population must be finite and positive")
        return self.agreement_absolute_tolerances[objective] / total_population


@dataclass(frozen=True)
class ExperimentSettings:
    config_path: Path
    name: str
    version: str
    region_code: str
    objectives: tuple[str, ...]
    contact_variant: str
    r0_values: tuple[float, ...]
    input_paths: dict[str, Path]
    model: ModelSettings
    search: SearchSettings
    default_workers: int
    thread_environment: dict[str, str]
    output_root: Path
    log_root: Path
    summary_filename: str
    age_distribution_filename: str
    metadata_filename: str
    validation_filename: str
    resource_basis: str = field(default="contact_volume", kw_only=True)

    @property
    def expected_cell_count(self) -> int:
        return len(self.r0_values) * len(self.objectives)


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def code_sha256(config_path: str | Path) -> str:
    """Hash the active scientific, optimizer, experiment, and configuration code."""
    paths = sorted(PROJECT_ROOT.glob("src/**/*.py"))
    paths.extend(sorted((PROJECT_ROOT / "experiments" / "second_wave_dynamics").glob("*.py")))
    paths.append(Path(config_path).resolve())
    records = []
    for path in sorted(set(paths)):
        relative = path.resolve().relative_to(PROJECT_ROOT).as_posix()
        records.append(f"{sha256_file(path)}  {relative}\n")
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


def load_settings(path: str | Path = DEFAULT_CONFIG_PATH) -> ExperimentSettings:
    config_path = Path(path).resolve()
    if not config_path.is_relative_to(PROJECT_ROOT) or not config_path.is_file():
        raise FileNotFoundError(f"experiment config not found inside the project: {config_path}")
    with config_path.open("r", encoding="utf-8") as stream:
        raw = json.load(stream)
    if raw.get("schema_version") != "1.0":
        raise ValueError("experiment schema_version must equal '1.0'")

    study = _mapping(raw.get("study"), "study")
    resource_basis = study.get("resource_basis", "contact_volume")
    if resource_basis not in ("contact_volume", "equal_settings"):
        raise ValueError("study.resource_basis must be 'contact_volume' or 'equal_settings'")
    objectives = tuple(study.get("objectives", ()))
    expected_objectives = OBJECTIVES if resource_basis == "contact_volume" else OBJECTIVES[:2]
    if objectives != expected_objectives:
        raise ValueError(f"study.objectives must equal {expected_objectives}")
    region_code = str(study.get("region_code", "")).zfill(3)
    if region_code != "840":
        raise ValueError("this formal experiment is fixed to United States M49 code 840")
    r0 = _mapping(study.get("r0"), "study.r0")
    start = _finite(r0.get("start"), "study.r0.start", positive=True)
    step = _finite(r0.get("step"), "study.r0.step", positive=True)
    count = _integer(r0.get("count"), "study.r0.count")
    r0_values = tuple(round(start + step * index, 12) for index in range(count))
    if count != 101 or start != 1.0 or step != 0.1 or r0_values[-1] != 11.0:
        raise ValueError("the formal R0 grid must contain 101 values from 1.0 through 11.0 by 0.1")

    name = str(study.get("name", "")).strip()
    version = str(study.get("version", "")).strip()
    contact_variant = str(study.get("contact_variant", "")).strip().casefold()
    if not name or not version or contact_variant != "reciprocal":
        raise ValueError("study name/version must be non-empty and contact_variant must be reciprocal")

    inputs = _mapping(raw.get("inputs"), "inputs")
    input_paths = {key: _project_path(inputs.get(key), f"inputs.{key}") for key in INPUT_KEYS}
    if any(not path.is_relative_to(PROJECT_ROOT / "data_assets") for path in input_paths.values()):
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

    search_raw = _mapping(raw.get("optimizer"), "optimizer")
    reference = None
    if "free_search_reference" in search_raw:
        reference_raw = _mapping(search_raw["free_search_reference"], "optimizer.free_search_reference")
        reference_path = _project_path(reference_raw.get("path"), "optimizer.free_search_reference.path")
        reference_sha256 = reference_raw.get("sha256")
        if resource_basis != "equal_settings" or not reference_path.is_relative_to(PROJECT_ROOT / "outputs"):
            raise ValueError("a free-search reference is only supported for equal-settings runs and must be below outputs")
        if not isinstance(reference_sha256, str) or len(reference_sha256) != 64 or any(character not in "0123456789abcdef" for character in reference_sha256):
            raise ValueError("optimizer.free_search_reference.sha256 must be a lowercase hex SHA-256 digest")
        reference = (reference_path, reference_sha256)
    agreement_absolute_tolerances = _mapping(search_raw.get("agreement_absolute_tolerances"), "optimizer.agreement_absolute_tolerances")
    if set(agreement_absolute_tolerances) != set(OBJECTIVES):
        raise ValueError(f"optimizer.agreement_absolute_tolerances must contain exactly {OBJECTIVES}")
    search = SearchSettings(
        base_seed=_integer(search_raw.get("base_seed"), "optimizer.base_seed", minimum=0),
        de_repeats=_integer(search_raw.get("de_repeats"), "optimizer.de_repeats", minimum=2),
        de_max_iterations=_integer(search_raw.get("de_max_iterations"), "optimizer.de_max_iterations", minimum=0),
        de_population_size=_integer(search_raw.get("de_population_size"), "optimizer.de_population_size"),
        de_tolerance=_finite(search_raw.get("de_tolerance"), "optimizer.de_tolerance", nonnegative=True),
        de_absolute_tolerance=_finite(search_raw.get("de_absolute_tolerance"), "optimizer.de_absolute_tolerance", nonnegative=True),
        slsqp_start_count=_integer(search_raw.get("slsqp_start_count"), "optimizer.slsqp_start_count", minimum=2),
        slsqp_max_iterations=_integer(search_raw.get("slsqp_max_iterations"), "optimizer.slsqp_max_iterations"),
        slsqp_ftol=_finite(search_raw.get("slsqp_ftol"), "optimizer.slsqp_ftol", nonnegative=True),
        slsqp_eps=_finite(search_raw.get("slsqp_eps"), "optimizer.slsqp_eps", positive=True),
        agreement_absolute_tolerances={objective: _finite(agreement_absolute_tolerances[objective], f"optimizer.agreement_absolute_tolerances.{objective}", nonnegative=True) for objective in OBJECTIVES},
        free_search_reference=reference,
    )

    runtime = _mapping(raw.get("runtime"), "runtime")
    thread_environment = _mapping(runtime.get("thread_environment"), "runtime.thread_environment")
    if set(thread_environment) != {"OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"} or any(str(value) != "1" for value in thread_environment.values()):
        raise ValueError("runtime thread environment must pin all four numerical libraries to one thread")
    artifacts = _mapping(raw.get("artifacts"), "artifacts")

    output_root = _project_path(artifacts.get("output_root"), "artifacts.output_root")
    log_root = _project_path(artifacts.get("log_root"), "artifacts.log_root")
    if not output_root.is_relative_to(PROJECT_ROOT / "outputs") or not log_root.is_relative_to(PROJECT_ROOT / "logs"):
        raise ValueError("formal outputs and logs must remain below their repository-root artifact directories")
    if resource_basis == "equal_settings" and (output_root == PROJECT_ROOT / "outputs" / "second_wave_dynamics" / "v1" or log_root == PROJECT_ROOT / "logs" / "second_wave_dynamics" / "v1"):
        raise ValueError("equal-settings runs require their own output and log owner")
    if reference is not None and reference[0].is_relative_to(output_root):
        raise ValueError("a free-search reference cannot be an output of the same run")

    return ExperimentSettings(
        config_path=config_path,
        name=name,
        version=version,
        region_code=region_code,
        objectives=objectives,
        contact_variant=contact_variant,
        r0_values=r0_values,
        input_paths=input_paths,
        model=model,
        search=search,
        default_workers=_integer(runtime.get("default_workers"), "runtime.default_workers"),
        thread_environment={str(key): str(value) for key, value in thread_environment.items()},
        output_root=output_root,
        log_root=log_root,
        summary_filename=_filename(artifacts.get("summary_filename"), "artifacts.summary_filename"),
        age_distribution_filename=_filename(artifacts.get("age_distribution_filename"), "artifacts.age_distribution_filename"),
        metadata_filename=_filename(artifacts.get("metadata_filename"), "artifacts.metadata_filename"),
        validation_filename=_filename(artifacts.get("validation_filename"), "artifacts.validation_filename"),
        resource_basis=resource_basis,
    )


__all__ = ["DEFAULT_CONFIG_PATH", "ExperimentSettings", "ModelSettings", "OBJECTIVES", "PROJECT_ROOT", "SearchSettings", "code_sha256", "load_settings", "sha256_file"]
