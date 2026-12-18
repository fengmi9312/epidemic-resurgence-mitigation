"""Settings and immutable input manifests for joint transition optimization."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import subprocess

from experiments.first_opt_screening_dynamics.configuration import load_settings as load_source_settings
from experiments.first_opt_screening_dynamics.io import sha256_file

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = ROOT / "config/experiments/joint_vaccination_transition_v1.json"
OBJECTIVES = ("cumulative_infections", "deaths", "yll")


@dataclass(frozen=True)
class StudySettings:
    config_path: Path
    profiles: tuple[str, ...]
    objectives: tuple[str, ...]
    r0_values: tuple[float, ...]
    budgets: tuple[float, ...]
    intensities: tuple[float, ...]
    search: dict
    output_root: Path
    log_root: Path
    recovery: dict | None = None

    @property
    def row_count(self):
        return len(self.profiles) * len(self.objectives) * len(self.r0_values) * len(self.intensities)

    @property
    def cell_count(self):
        return self.row_count * len(self.budgets)


def safe_write_path(path):
    lexical = os.path.normcase(os.path.abspath(os.fspath(path)))
    if os.name != "nt":
        resolved = subprocess.run(["realpath", "-m", str(path)], check=True, capture_output=True, text=True).stdout.strip()
        path = Path(resolved)
    else:
        path = Path(path).resolve()
    if os.path.normcase(os.fspath(path)) != lexical:
        raise ValueError(f"write destination resolves through an alias or symbolic link: {path}")
    if not path.is_relative_to(ROOT) or any(path.is_relative_to(ROOT / p) for p in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp")):
        raise ValueError(f"write destination is outside authorized repository paths: {path}")
    return path


def load_settings(path=DEFAULT_CONFIG):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("configuration must be inside the repository")
    raw = json.loads(path.read_text(encoding="utf-8"))
    if raw["schema_version"] != "1.0" or raw["study"] != "joint_vaccination_transition" or raw["version"] != "v1":
        raise ValueError("unrecognized joint experiment configuration")
    if raw["profiles"] != ["v5", "v6", "v7"] or tuple(raw["objectives"]) != OBJECTIVES or raw["r0_values"] != [2, 5, 8, 11]:
        raise ValueError("the v1 grid fixes three profiles, three objectives and four R0 values")
    for name in ("initial_intensity", "vaccine_budget"):
        if raw[name] != {"start": 0.0, "step": 0.01, "count": 101}:
            raise ValueError(f"{name} must be 0..1 by .01")
    search = raw["search"]
    for key, value in search.items():
        if isinstance(value, bool) or not isinstance(value, (float, int)) or value <= 0:
            raise ValueError(f"invalid search setting {key}")
    grid = tuple(i / 100 for i in range(101))
    recovery = raw.get("recovery")
    if recovery:
        for key in ("original_output_root", "original_manifest_path", "original_tree_root"):
            target = (ROOT / recovery[key]).resolve()
            if not target.is_relative_to(ROOT):
                raise ValueError("recovery source escapes repository")
        original_output = (ROOT / recovery["original_output_root"]).resolve()
        original_log = (ROOT / recovery["original_manifest_path"]).resolve().parent
        for name in ("output_root", "log_root"):
            destination = (ROOT / raw["artifacts"][name]).resolve()
            if any(destination.is_relative_to(old) or old.is_relative_to(destination) for old in (original_output, original_log)):
                raise ValueError("recovery roots must not overlap the immutable original run")
        if len(recovery["original_manifest_sha256"]) != 64 or any(c not in "0123456789abcdef" for c in recovery["original_manifest_sha256"]):
            raise ValueError("recovery requires a pinned original manifest")
    return StudySettings(path, tuple(raw["profiles"]), OBJECTIVES, tuple(raw["r0_values"]), grid, grid, search, safe_write_path(ROOT / raw["artifacts"]["output_root"]), safe_write_path(ROOT / raw["artifacts"]["log_root"]), recovery)


def source_settings(profile):
    if profile not in ("v5", "v6", "v7"):
        raise ValueError("unknown screening profile")
    return load_source_settings(ROOT / f"config/experiments/first_opt_screening_dynamics_{profile}.json")


def row_identity(profile, objective, r0, total_index):
    return f"{profile}_{objective}_r{round((r0 - 1) * 10):03d}_i{total_index:03d}"


def expected_rows(settings):
    records = []
    chunk_index = 0
    for profile in settings.profiles:
        for r0 in settings.r0_values:
            for objective in settings.objectives:
                for i, intensity in enumerate(settings.intensities):
                    records.append({"row_id": row_identity(profile, objective, r0, i), "chunk_index": chunk_index, "profile": profile, "objective": objective, "r0_index": round((r0 - 1) * 10), "r0": r0, "total_index": i, "initial_intensity": intensity})
                chunk_index += 1
    return records


def _file_record(path):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("manifest dependency escapes repository")
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha256_file(path), "bytes": path.stat().st_size}


def build_manifest(config=None, *, write=False):
    settings = load_settings(config or DEFAULT_CONFIG)
    dependencies = {settings.config_path}
    dependencies.update((ROOT / "src").rglob("*.py"))
    dependencies.update((ROOT / "experiments/joint_vaccination_transition").rglob("*.py"))
    dependencies.update(p for p in (ROOT / "experiments/joint_vaccination_transition").rglob("*") if p.is_file() and p.suffix in (".sbatch", ".ps1", ".sh"))
    dependencies.update((ROOT / "experiments/first_opt_screening_dynamics").rglob("*.py"))
    dependencies.update(ROOT / "experiments/free_screening_dynamics" / name for name in ("configuration.py", "model.py"))
    dependencies.add(ROOT / "experiments/screening_profiles.py")
    sources = set()
    for profile in settings.profiles:
        source = source_settings(profile)
        dependencies.add(source.config_path)
        sources.update(source.input_paths.values())
        sources.update(source.output_root / name for name in (source.summary_filename, source.age_distribution_filename, source.metadata_filename, source.validation_filename))
    ordering = lambda p: p.relative_to(ROOT).as_posix()
    value = {"schema_version": "1.0", "study": "joint_vaccination_transition", "version": "v1", "row_count": settings.row_count, "cell_count": settings.cell_count, "profiles": list(settings.profiles), "objectives": list(settings.objectives), "r0_values": list(settings.r0_values), "budgets": list(settings.budgets), "expected_row_ids": [r["row_id"] for r in expected_rows(settings)], "source_records": [_file_record(p) for p in sorted(sources, key=ordering)], "scientific_code_records": [_file_record(p) for p in sorted(dependencies, key=ordering)]}
    if settings.recovery:
        value["recovery"] = settings.recovery
    path = safe_write_path(settings.output_root / "input_manifest.json")
    if path.exists():
        existing = json.loads(path.read_text(encoding="utf-8"))
        if existing != value and ((settings.output_root / "rows_raw").exists() or (settings.output_root / "rows").exists()):
            raise RuntimeError("existing scientific row outputs prevent replacement of their immutable manifest")
    text = json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    if write:
        from .io import write_json_atomic
        write_json_atomic(path, value)
        if sha256_file(path) != digest:
            raise RuntimeError("manifest serialization changed its declared digest")
    return {"sha256": digest, "manifest": value, "path": path.relative_to(ROOT).as_posix()}


def load_manifest(settings):
    path = settings.output_root / "input_manifest.json"
    digest = sha256_file(path)
    pinned = os.environ.get("JOINT_TRANSITION_MANIFEST_SHA256")
    if pinned and pinned != digest:
        raise RuntimeError("manifest does not match JOINT_TRANSITION_MANIFEST_SHA256")
    value = json.loads(path.read_text(encoding="utf-8"))
    if value.get("recovery") != settings.recovery:
        raise RuntimeError("manifest recovery source differs from configuration")
    if value["row_count"] != settings.row_count or value["cell_count"] != settings.cell_count or value["expected_row_ids"] != [r["row_id"] for r in expected_rows(settings)]:
        raise RuntimeError("manifest grid mismatch")
    return value


def manifest_sha256(settings):
    return sha256_file(settings.output_root / "input_manifest.json")


def verify_manifest(settings, manifest, *, validation_revision=None):
    load_manifest(settings)
    if validation_revision is not None:
        from .validation_revision import verify_validation_revision
        verify_validation_revision(settings, manifest, validation_revision)
        return
    for record in manifest["source_records"] + manifest["scientific_code_records"]:
        path = (ROOT / record["path"]).resolve()
        if not path.is_relative_to(ROOT) or path.stat().st_size != record["bytes"] or sha256_file(path) != record["sha256"]:
            raise RuntimeError(f"immutable manifest dependency changed: {record['path']}")
