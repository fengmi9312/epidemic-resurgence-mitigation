"""Configuration and immutable source receipts for saved free-screening continuations."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

from experiments.first_opt_screening_dynamics.configuration import load_settings as load_continuation_settings
from experiments.free_screening_dynamics.configuration import load_settings as load_source_settings
from experiments.first_opt_screening_dynamics.io import sha256_file


PROJECT_ROOT = Path(__file__).resolve().parents[2]
VERSIONS = ("v5", "v6", "v7")
OBJECTIVES = ("cumulative_infections", "deaths", "yll")


@dataclass(frozen=True)
class Settings:
    version: str
    config_path: Path
    source_config: Path
    continuation_config: Path
    source_root: Path
    old_fixed_root: Path
    output_root: Path
    log_root: Path
    source_settings: object
    continuation_settings: object
    config_sha256: str
    code_sha256: str
    source_receipt: dict
    source_validation_sha256: str
    source_summary_sha256: str


def _path(value: str, expected: Path) -> Path:
    path = (PROJECT_ROOT / value).resolve()
    if path != expected.resolve() or not path.is_relative_to(PROJECT_ROOT):
        raise ValueError(f"configured path does not equal its dedicated project path: {value}")
    return path


def ensure_writable(path: Path) -> None:
    """Reject a write target or atomic temporary path escaping the project."""
    for target in (path, path.with_suffix(path.suffix + ".tmp"), path.parent):
        resolved = target.resolve(strict=False)
        if not resolved.is_relative_to(PROJECT_ROOT.resolve()):
            raise ValueError(f"write path escapes the authorized project root: {target}")


def code_sha256(config_path: Path, source_config: Path, continuation_config: Path) -> str:
    paths = set((PROJECT_ROOT / "src").rglob("*.py"))
    paths.update((PROJECT_ROOT / "experiments" / "first_opt_screening_dynamics").glob("*.py"))
    paths.update((PROJECT_ROOT / "experiments" / "free_screening_dynamics").glob("*.py"))
    package_root = PROJECT_ROOT / "experiments" / "free_npi_on_screening_continuations"
    paths.update(path for path in package_root.rglob("*") if path.is_file() and path.suffix in {".py", ".sh", ".sbatch", ".ps1"})
    paths.update((config_path, source_config, continuation_config, PROJECT_ROOT / "experiments" / "screening_profiles.py"))
    records = [f"{sha256_file(path)}  {path.relative_to(PROJECT_ROOT).as_posix()}\n" for path in sorted(paths)]
    return hashlib.sha256("".join(records).encode("utf-8")).hexdigest()


def load_settings(version: str) -> Settings:
    if version not in VERSIONS:
        raise ValueError(f"version must be one of {VERSIONS}")
    config_path = PROJECT_ROOT / "config" / "experiments" / f"free_npi_on_screening_continuations_{version}.json"
    raw = json.loads(config_path.read_text(encoding="utf-8"))
    if set(raw) != {"schema_version", "version", "source_config", "continuation_config", "source_root", "output_root", "log_root"} or raw["schema_version"] != "1.0" or raw["version"] != version:
        raise ValueError("continuation config has an incompatible schema or version")
    source_config = _path(raw["source_config"], PROJECT_ROOT / "config" / "experiments" / f"free_screening_dynamics_{version}.json")
    continuation_config = _path(raw["continuation_config"], PROJECT_ROOT / "config" / "experiments" / f"first_opt_screening_dynamics_{version}.json")
    source_root = _path(raw["source_root"], PROJECT_ROOT / "outputs" / "free_screening_dynamics" / version)
    old_fixed_root = PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / version
    output_root = _path(raw["output_root"], PROJECT_ROOT / "outputs" / "free_npi_on_screening_continuations" / version)
    log_root = _path(raw["log_root"], PROJECT_ROOT / "logs" / "free_npi_on_screening_continuations" / version)
    source_settings = load_source_settings(source_config)
    continuation_settings = load_continuation_settings(continuation_config)
    if source_settings.version != version or continuation_settings.version != version or source_settings.objectives != OBJECTIVES or continuation_settings.objectives != OBJECTIVES or source_settings.r0_values != continuation_settings.r0_values:
        raise ValueError("source and continuation grids or versions differ")
    if vars(source_settings.model) != vars(continuation_settings.model) or source_settings.input_paths != continuation_settings.input_paths or vars(source_settings.screening) != vars(continuation_settings.screening) or source_settings.region_code != continuation_settings.region_code or source_settings.contact_variant != continuation_settings.contact_variant:
        raise ValueError("source and continuation scientific model inputs differ")
    validation_path = source_root / "validation.json"
    receipt = json.loads(validation_path.read_text(encoding="utf-8"))
    if receipt.get("status") not in {"valid", "valid_with_warnings"} or receipt.get("error_count") != 0 or receipt.get("cell_count") != 303 or receipt.get("config_sha256") != sha256_file(source_config):
        raise ValueError(f"source free-screening validation failed: {validation_path}")
    summary_path = source_root / "summary.csv"
    summary_digest = sha256_file(summary_path)
    if receipt.get("artifacts", {}).get("summary", {}).get("sha256") != summary_digest or receipt.get("artifacts", {}).get("summary", {}).get("rows") != 303:
        raise ValueError("source free-screening summary digest or count disagrees with validation")
    return Settings(version, config_path, source_config, continuation_config, source_root, old_fixed_root, output_root, log_root, source_settings, continuation_settings, sha256_file(config_path), code_sha256(config_path, source_config, continuation_config), receipt, sha256_file(validation_path), summary_digest)


__all__ = ["Settings", "PROJECT_ROOT", "VERSIONS", "OBJECTIVES", "ensure_writable", "load_settings", "sha256_file"]
