"""Explicit configuration for the independent sequential experiment."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = ROOT / "config/experiments/sequential_vaccination_transition_v1.json"
RELEASE_CONFIG_SCHEMA = "2.0"
RELEASE_CONFIG = "config/experiments/sequential_vaccination_transition_v1_release_packed48_r2.json"
PROFILES = ("v5", "v6", "v7")
R0_VALUES = (2., 5., 8., 11.)
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
SEED_ROOT = "outputs/joint_vaccination_transition/v2_refinement"
LINEAGE_ROOT = "outputs/joint_vaccination_transition/v1_recovery1"


def owned(path, root=None):
    """Resolve a repository-owned path, including any symbolic links."""
    root = Path(root or ROOT).resolve()
    path = (root / path).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f"path escapes repository: {path}")
    return path


def sha256_file(path):
    with owned(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def valid_digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def load_config(path=None):
    path = owned(path or ROOT / "config/experiments/sequential_vaccination_transition_v1.json")
    raw = json.loads(path.read_text(encoding="utf-8"))
    version = raw.get("schema_version")
    if version not in ("1.0", RELEASE_CONFIG_SCHEMA) or (raw.get("study"), raw.get("version")) != ("sequential_vaccination_transition", "v1"):
        raise ValueError("unknown independent sequential configuration")
    if version == "1.0" and raw.get("production_ready") is not False:
        raise ValueError("production readiness requires a separate reviewed release")
    if version == RELEASE_CONFIG_SCHEMA:
        if path != owned(RELEASE_CONFIG) or type(raw.get("production_ready")) is not bool:
            raise ValueError("schema2 uses only its separate reviewed release configuration")
        # Parsing is not admission. Runtime independently authenticates the
        # scientific revision, resources and release before any scientific work.
        base = json.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))
        if set(raw) != set(base) or any(raw[k] != base[k] for k in base if k not in {"schema_version", "production_ready", "resources"}):
            raise ValueError("streaming release cannot change numerical/source/grid/seed configuration")
    for name, expected in (("output_root", "outputs/sequential_vaccination_transition/v1"), ("log_root", "logs/sequential_vaccination_transition/v1")):
        if raw["artifacts"][name] != expected or owned(expected) != ROOT / expected:
            raise ValueError("sequential artifacts must use their isolated owned root")
    expected_grid = {"profiles": list(PROFILES), "r0_values": list(R0_VALUES), "objectives": list(OBJECTIVES), "initial_indices": [0, 100], "budget_indices": [0, 100], "row_count": 3636, "cell_count": 367236, "shortage_cell_count": 77951}
    if raw.get("grid") != expected_grid:
        raise ValueError("sequential configuration must declare the complete fixed36 grid")
    source = raw["source"]
    if source.get("root") != SEED_ROOT or source.get("lineage_root") != LINEAGE_ROOT:
        raise ValueError("sequential source must be accepted v2 with original v1/r1 lineage")
    for group, keys in (("pins", {"manifest_sha256", "prepared_sha256", "validation_sha256", "summary_sha256"}), ("lineage_pins", {"generation_manifest_sha256", "validation_revision_sha256", "validation_sha256", "summary_sha256"})):
        if set(source[group]) != keys or not all(valid_digest(v) for v in source[group].values()):
            raise ValueError("explicit complete source SHA-256 pins required")
    for name, expected in (("frozen_dependencies", "outputs/joint_vaccination_transition/v3_refinement/input_manifest.json"), ("v2_source_snapshot", "logs/joint_vaccination_transition/v3_refinement/v2_source_snapshot.json")):
        item = source[name]
        if set(item) != {"path", "sha256"} or item["path"] != expected or not valid_digest(item["sha256"]):
            raise ValueError("invalid frozen dependency or historical source ledger")
        owned(item["path"])
    search = raw["search"]
    counts = {"de_repeats", "de_population", "de_maxiter", "local_maxiter"}
    floats = {"local_eps", "local_ftol", "de_tol", "de_atol", "acceptance_scaled_tolerance", "distinct_start_tolerance"}
    if set(search) != counts | floats or any(type(search[k]) is not int or search[k] <= 0 for k in counts) or search["de_population"] < 5:
        raise ValueError("search requires explicit positive finite iteration counts")
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v <= 0 for v in search.values()):
        raise ValueError("search parameters must be finite positive numbers")
    if search["de_repeats"] != 2 or search["acceptance_scaled_tolerance"] > 1e-6 or search["distinct_start_tolerance"] > 1e-6:
        raise ValueError("two DE repeats and unchanged audit tolerances are required")
    if type(raw.get("seed")) is not int or raw["seed"] < 0:
        raise ValueError("seed must be a nonnegative integer")
    resources = raw.get("resources")
    required = {"partition", "cpus_per_job", "memory_per_job", "wall_time_per_stage", "array_concurrency", "node_hours_upper_bound", "cpu_hours_upper_bound"}
    if version == "1.0":
        if not isinstance(resources, dict) or set(resources) != required or any(v is not None for v in resources.values()):
            raise ValueError("uncalibrated resource requests must remain null")
    else:
        if type(resources) is not dict or set(resources) != {"resource_plan_record"}:
            raise ValueError("schema2 requires a separately reviewed resource plan")
        record = resources["resource_plan_record"]
        if type(record) is not dict or set(record) != {"path", "sha256", "bytes"} or record["path"] != "logs/sequential_vaccination_transition/v1/releases/packed48_r2/resource_plan.json" or not valid_digest(record["sha256"]) or type(record["bytes"]) is not int or record["bytes"] <= 0:
            raise ValueError("schema2 resource plan record is not exact")
    return {**raw, "config_path": path.relative_to(ROOT).as_posix(), "config_sha256": sha256_file(path)}
