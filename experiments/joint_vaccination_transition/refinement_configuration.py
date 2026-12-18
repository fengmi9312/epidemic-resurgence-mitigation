"""Isolated continuation of validated final policies, with explicit seed identity."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path

from .configuration import ROOT, expected_rows, load_settings as load_seed_settings, safe_write_path
from .io import write_json_atomic
from .validation_revision import verify_validation_revision
from experiments.first_opt_screening_dynamics.io import sha256_file

DEFAULT_CONFIG = ROOT / "config/experiments/joint_vaccination_transition_v3_refinement.json"
NEW_EXECUTION_FILES = (
    "experiments/joint_vaccination_transition/refinement_configuration.py",
    "experiments/joint_vaccination_transition/refinement_run.py",
    "experiments/joint_vaccination_transition/grid_refinement.py",
    "experiments/joint_vaccination_transition/slurm/submit_refinement.py",
    "experiments/joint_vaccination_transition/slurm/refinement.sbatch",
    "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1",
    "analysis_pipeline/script_tmp/plot_joint_vaccination_transition_refined.py",
)


@dataclass(frozen=True)
class RefinementSettings:
    config_path: Path
    seed_config_path: Path
    seed_root: Path
    seed_revision_root: Path
    output_root: Path
    log_root: Path
    search: dict
    refinement: dict
    pins: dict
    version: str = "v2_refinement"
    lineage_pins: dict | None = None
    snapshot_record: dict | None = None
    profiles: tuple = ("v5", "v6", "v7")
    objectives: tuple = ("cumulative_infections", "deaths", "yll")
    r0_values: tuple = (2., 5., 8., 11.)
    budgets: tuple = tuple(i / 100 for i in range(101))
    intensities: tuple = tuple(i / 100 for i in range(101))
    row_count: int = 3636
    cell_count: int = 367236


def load_settings(path=DEFAULT_CONFIG):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("refinement configuration escapes repository")
    raw = json.loads(path.read_text(encoding="utf-8"))
    version = raw.get("version")
    if raw.get("schema_version") != "1.0" or version not in ("v2_refinement", "v3_refinement") or raw.get("study") != "joint_vaccination_transition":
        raise ValueError("unknown final-grid refinement configuration")
    seed_config = (ROOT / raw["seed_config"]).resolve()
    expected_seed_config = "joint_vaccination_transition_v1_recovery1.json" if version == "v2_refinement" else "joint_vaccination_transition_v2_refinement.json"
    if seed_config != ROOT / "config/experiments" / expected_seed_config:
        raise ValueError("refinement seed configuration must name the fixed predecessor")
    seed = load_seed_settings(seed_config) if version == "v2_refinement" else load_settings(seed_config)
    expected_seed_version = "v1_recovery1" if version == "v2_refinement" else "v2_refinement"
    if seed.output_root != ROOT / f"outputs/joint_vaccination_transition/{expected_seed_version}":
        raise ValueError("refinement must continue its declared completed predecessor")
    out = safe_write_path(ROOT / raw["artifacts"]["output_root"])
    log = safe_write_path(ROOT / raw["artifacts"]["log_root"])
    if out != ROOT / f"outputs/joint_vaccination_transition/{version}" or log != ROOT / f"logs/joint_vaccination_transition/{version}":
        raise ValueError("refinement requires its own output and log roots")
    pins = raw["seed_pins"]
    pin_names = {"generation_manifest_sha256", "validation_sha256", "summary_sha256"}
    if version == "v2_refinement": pin_names.add("validation_revision_sha256")
    if set(pins) != pin_names or not valid_digests(pins.values()):
        raise ValueError("explicit seed SHA-256 identities are required")
    lineage, snapshot = raw.get("lineage_pins"), raw.get("seed_source_snapshot")
    if version == "v3_refinement":
        if lineage != seed.pins:
            raise ValueError("v3 must retain the original v1/r1 lineage pins")
        if not isinstance(snapshot, dict) or set(snapshot) != {"path", "sha256"} or not valid_digests([snapshot["sha256"]]):
            raise ValueError("v3 requires the pinned v2 source snapshot ledger")
        snapshot_path = (ROOT / snapshot["path"]).resolve()
        if snapshot_path != log / "v2_source_snapshot.json":
            raise ValueError("v2 source snapshot ledger must be owned by v3 logs")
        if "local_improvement_trigger" in raw["refinement"]:
            raise ValueError("v3 local audit cannot use a conditional improvement trigger")
        if raw["refinement"].get("local_starts", 0) < 5 or raw["refinement"].get("strong_max_cells", 0) < 10201 or raw["refinement"].get("strong_min_separation") != 1:
            raise ValueError("v3 must audit all five local starts and strongly search every suspicious cell")
    for group in (raw["search"], raw["refinement"]):
        if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v <= 0 for v in group.values()):
            raise ValueError("search and refinement settings must be positive numbers")
    count_keys = {"seed", "de_repeats", "de_maxiter", "de_population", "local_starts", "local_maxiter", "retry_repeats", "retry_maxiter", "neighbor_local_starts", "budget_refinement_passes", "max_rounds", "polish_rounds", "rescue_rounds", "strong_max_cells", "strong_maxiter", "strong_repeats", "strong_min_separation"}
    if any(not isinstance(v, int) for group in (raw["search"], raw["refinement"]) for k, v in group.items() if k in count_keys):
        raise ValueError("search counts must be integers")
    revision_root = seed.output_root / "validation_revisions/r1" if version == "v2_refinement" else seed.output_root
    return RefinementSettings(path, seed_config, seed.output_root, revision_root, out, log, raw["search"], raw["refinement"], pins, version, lineage, snapshot)


def valid_digests(values):
    return all(isinstance(v, str) and len(v) == 64 and all(c in "0123456789abcdef" for c in v) for v in values)


def seed_binding(settings):
    if settings.version == "v3_refinement":
        return {**{"seed_" + k: v for k, v in settings.pins.items()}, "seed_source_snapshot_sha256": settings.snapshot_record["sha256"],
                **{"lineage_" + k: v for k, v in settings.lineage_pins.items()}}
    return {"seed_generation_manifest_sha256": settings.pins["generation_manifest_sha256"],
            "seed_validation_revision_sha256": settings.pins["validation_revision_sha256"],
            "seed_summary_sha256": settings.pins["summary_sha256"]}


def verify_seed(settings):
    if settings.version == "v3_refinement":
        return verify_refined_seed(settings)
    root, revision = settings.seed_root, settings.seed_revision_root
    paths = {"generation_manifest_sha256": root / "input_manifest.json", "validation_revision_sha256": revision / "revision.json", "validation_sha256": revision / "validation.json", "summary_sha256": revision / "summary.csv.gz"}
    for key, path in paths.items():
        if sha256_file(path) != settings.pins[key]:
            raise ValueError(f"validated seed identity changed: {key}")
    manifest = json.loads((root / "input_manifest.json").read_text(encoding="utf-8"))
    ledger = verify_validation_revision(load_seed_settings(settings.seed_config_path), manifest, "r1")
    final = json.loads((revision / "validation.json").read_text(encoding="utf-8"))
    cells = json.loads((revision / "cells_validation.json").read_text(encoding="utf-8"))
    for gate in (final, cells):
        if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or gate.get("manifest_sha256") != settings.pins["generation_manifest_sha256"] or gate.get("validation_revision_sha256") != settings.pins["validation_revision_sha256"] or gate.get("row_count") != 3636 or gate.get("cell_count") != 367236:
            raise ValueError("refinement seed lacks complete hard validation")
    if final["cells_validation_sha256"] != sha256_file(revision / "cells_validation.json") or final["summary_sha256"] != settings.pins["summary_sha256"] or final["prepared_sha256"] != sha256_file(root / "prepared.json.gz"):
        raise ValueError("seed validation links changed")
    expected = {r["row_id"] for r in expected_rows(settings)}
    if set(cells["row_digests"]) != expected:
        raise ValueError("seed validated row inventory is incomplete")
    return manifest, ledger, cells


def verify_source_snapshot(settings, manifest):
    """Check preserved v2 source bytes without treating current v3 code as v2."""
    path = ROOT / settings.snapshot_record["path"]
    if sha256_file(path) != settings.snapshot_record["sha256"]:
        raise ValueError("v2 source snapshot ledger changed")
    ledger = json.loads(path.read_text(encoding="utf-8"))
    original = {r["path"]: r for r in manifest["scientific_code_records"]}
    snapshots = {r["source"]: r for r in ledger["records"]}
    if ledger.get("manifest_sha256") != settings.pins["generation_manifest_sha256"] or len(snapshots) != len(ledger["records"]) or set(snapshots) != set(original):
        raise ValueError("v2 source snapshot inventory does not match its manifest")
    owner = settings.log_root / "source_snapshots/v2"
    for name, record in snapshots.items():
        saved = (ROOT / record["snapshot"]).resolve()
        expected = (owner / name).resolve()
        if not expected.is_relative_to(owner.resolve()) or saved != expected or record["sha256"] != original[name]["sha256"] or saved.stat().st_size != original[name]["bytes"] or sha256_file(saved) != record["sha256"]:
            raise ValueError(f"preserved v2 source changed: {name}")
    return ledger


def verify_refined_seed(settings):
    root = settings.seed_root
    for name, filename in (("generation_manifest_sha256", "input_manifest.json"), ("validation_sha256", "validation.json"), ("summary_sha256", "summary.csv.gz")):
        if sha256_file(root / filename) != settings.pins[name]:
            raise ValueError(f"validated v2 seed identity changed: {name}")
    seed_settings = load_settings(settings.seed_config_path)
    manifest = json.loads((root / "input_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("version") != "v2_refinement" or manifest.get("seed_binding") != seed_binding(seed_settings) or manifest.get("expected_row_ids") != [r["row_id"] for r in expected_rows(settings)]:
        raise ValueError("v2 seed manifest or original lineage changed")
    ledger = verify_source_snapshot(settings, manifest)
    verify_original_lineage(settings, seed_settings, manifest)
    old_config = next(r for r in manifest["scientific_code_records"] if r["path"] == settings.seed_config_path.relative_to(ROOT).as_posix())
    if sha256_file(settings.seed_config_path) != old_config["sha256"]:
        raise ValueError("v2 seed configuration changed")
    for item in manifest["source_records"] + manifest["seed_artifact_records"]:
        check_file_record(item)
    required_binding = {"manifest_sha256": settings.pins["generation_manifest_sha256"], **seed_binding(seed_settings)}
    gates = {name: json.loads((root / name).read_text(encoding="utf-8")) for name in ("adoption.json", "preflight.json", "cells_validation.json", "validation.json")}
    for name, gate in gates.items():
        if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or any(gate.get(k) != v for k, v in required_binding.items()) or gate.get("row_count") != 3636 or gate.get("cell_count") != 367236:
            raise ValueError(f"v2 seed lacks complete hard validation: {name}")
    final, cells, preflight, adoption = (gates[n] for n in ("validation.json", "cells_validation.json", "preflight.json", "adoption.json"))
    if final["cells_validation_sha256"] != sha256_file(root / "cells_validation.json") or final["summary_sha256"] != settings.pins["summary_sha256"] or final["prepared_sha256"] != sha256_file(root / "prepared.json.gz") or preflight["prepared_sha256"] != final["prepared_sha256"] or preflight["adoption_sha256"] != sha256_file(root / "adoption.json"):
        raise ValueError("v2 seed validation links changed")
    if adoption["seed_row_digests"] != manifest["seed_row_digests"] or set(cells["row_digests"]) != {r["row_id"] for r in expected_rows(settings)} or cells["max_neighbor_scaled_gap"] > seed_settings.refinement["acceptance_scaled_tolerance"]:
        raise ValueError("v2 seed adoption, row inventory or neighbor gate changed")
    metadata = json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))
    for key in ("summary_sha256", "cells_validation_sha256", "prepared_sha256", "row_count", "cell_count", "summary_rows"):
        if metadata.get(key) != final.get(key):
            raise ValueError("v2 seed aggregate metadata changed")
    if any(metadata.get(k) != v for k, v in required_binding.items()):
        raise ValueError("v2 seed aggregate metadata lineage changed")
    return manifest, ledger, cells


def verify_original_lineage(settings, seed_settings, manifest):
    """Validate original immutable receipts against preserved v2 code identity."""
    root, revision = seed_settings.seed_root, seed_settings.seed_revision_root
    paths = {"generation_manifest_sha256": root / "input_manifest.json", "validation_revision_sha256": revision / "revision.json", "validation_sha256": revision / "validation.json", "summary_sha256": revision / "summary.csv.gz"}
    for key, path in paths.items():
        if sha256_file(path) != settings.lineage_pins[key]:
            raise ValueError(f"original v1/r1 lineage changed: {key}")
    revision_record = json.loads((revision / "revision.json").read_text(encoding="utf-8"))
    preserved_code = {r["path"]: r for r in manifest["scientific_code_records"]}
    if revision_record.get("generation_manifest_sha256") != settings.lineage_pins["generation_manifest_sha256"] or revision_record.get("revision") != "r1":
        raise ValueError("original validation revision lineage mismatch")
    for record in revision_record["current_code_records"]:
        if preserved_code.get(record["path"]) != record:
            raise ValueError("original validation code was not preserved in the v2 snapshot")
    final = json.loads((revision / "validation.json").read_text(encoding="utf-8"))
    if final.get("status") not in ("valid", "valid_with_warnings") or final.get("error_count") != 0 or final.get("manifest_sha256") != settings.lineage_pins["generation_manifest_sha256"] or final.get("validation_revision_sha256") != settings.lineage_pins["validation_revision_sha256"] or final.get("row_count") != 3636 or final.get("cell_count") != 367236:
        raise ValueError("original v1/r1 validation no longer identifies complete valid results")
    if final["cells_validation_sha256"] != sha256_file(revision / "cells_validation.json") or final["summary_sha256"] != settings.lineage_pins["summary_sha256"] or final["prepared_sha256"] != sha256_file(root / "prepared.json.gz"):
        raise ValueError("original v1/r1 validation artifact links changed")


def file_record(path):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("manifest dependency escapes repository")
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha256_file(path), "bytes": path.stat().st_size}


def check_file_record(item):
    path = (ROOT / item["path"]).resolve()
    if not path.is_relative_to(ROOT) or path.stat().st_size != item["bytes"] or sha256_file(path) != item["sha256"]:
        raise ValueError(f"refinement input changed: {item['path']}")


def build_manifest(config=None, *, write=False):
    settings = load_settings(config or DEFAULT_CONFIG)
    old, ledger, cells = verify_seed(settings)
    code_records = ledger["current_code_records"] if settings.version == "v2_refinement" else old["scientific_code_records"]
    code_paths = {ROOT / r["path"] for r in code_records}
    code_paths.update(ROOT / name for name in NEW_EXECUTION_FILES)
    code_paths.add(settings.config_path)
    if settings.version == "v2_refinement":
        seed_paths = [settings.seed_root / name for name in ("input_manifest.json", "prepared.json.gz", "preflight.json", "recovery_adoption.json", "cells_validation.json")]
        seed_paths += [settings.seed_revision_root / name for name in ("revision.json", "cells_validation.json", "validation.json", "run_metadata.json", "summary.csv.gz")]
    else:
        seed_paths = [settings.seed_root / name for name in ("input_manifest.json", "prepared.json.gz", "preflight.json", "adoption.json", "cells_validation.json", "validation.json", "run_metadata.json", "summary.csv.gz")]
        seed_paths += [ROOT / r["path"] for r in old["seed_artifact_records"]]
        seed_paths += [ROOT / settings.snapshot_record["path"]] + [ROOT / r["snapshot"] for r in ledger["records"]]
    value = {"schema_version": "1.0", "study": "joint_vaccination_transition", "version": settings.version, "row_count": 3636, "cell_count": 367236,
             "expected_row_ids": [r["row_id"] for r in expected_rows(settings)], "seed_binding": seed_binding(settings),
             "seed_artifact_records": [file_record(p) for p in dict.fromkeys(seed_paths)], "source_records": old["source_records"],
             "scientific_code_records": [file_record(p) for p in sorted(code_paths, key=lambda p: p.relative_to(ROOT).as_posix())],
             "seed_row_digests": cells["row_digests"], "refinement": settings.refinement, "search": settings.search}
    serialized = json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
    digest = hashlib.sha256(serialized.encode()).hexdigest()
    path = safe_write_path(settings.output_root / "input_manifest.json")
    if path.exists() and sha256_file(path) != digest:
        raise RuntimeError("existing refinement manifest cannot be replaced")
    if write and not path.exists():
        write_json_atomic(path, value)
    return {"sha256": digest, "manifest": value, "path": path.relative_to(ROOT).as_posix()}


def manifest_sha256(settings):
    return sha256_file(settings.output_root / "input_manifest.json")


def load_manifest(settings):
    pin = os.environ.get("JOINT_REFINEMENT_MANIFEST_SHA256")
    if pin and manifest_sha256(settings) != pin:
        raise ValueError("refinement differs from submitted source fingerprint")
    value = json.loads((settings.output_root / "input_manifest.json").read_text(encoding="utf-8"))
    if value.get("version") != settings.version or value.get("seed_binding") != seed_binding(settings) or value.get("expected_row_ids") != [r["row_id"] for r in expected_rows(settings)] or value.get("row_count") != 3636 or value.get("cell_count") != 367236:
        raise ValueError("refinement manifest identity/grid mismatch")
    if value.get("search") != settings.search or value.get("refinement") != settings.refinement:
        raise ValueError("refinement settings changed after submission")
    return value


def verify_manifest(settings, manifest):
    if load_manifest(settings) != manifest:
        raise ValueError("provided refinement manifest differs from disk")
    for item in manifest["scientific_code_records"] + manifest["source_records"] + manifest["seed_artifact_records"]:
        check_file_record(item)
