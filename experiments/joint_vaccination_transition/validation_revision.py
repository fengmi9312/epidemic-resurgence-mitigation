"""Audited validation-only revisions of immutable joint-study results."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from pathlib import Path

from .configuration import ROOT, DEFAULT_CONFIG, load_manifest, load_settings, safe_write_path
from .io import write_json_atomic
from experiments.first_opt_screening_dynamics.io import sha256_file

PREFIX = "experiments/joint_vaccination_transition/"
ALLOWED_CHANGED_FILES = frozenset(PREFIX + name for name in ("configuration.py", "validation.py", "run.py", "sync_from_server.ps1"))
REVISION_EXECUTION_FILES = (PREFIX + "validation_revision.py", PREFIX + "slurm/submit_validation_retry.py", PREFIX + "slurm/validation_retry.sbatch", "analysis_pipeline/script_tmp/plot_joint_vaccination_transition.py")
PRESERVED_ARTIFACTS = ("input_manifest.json", "prepared.json.gz", "preflight.json", "recovery_adoption.json", "cells_validation.json")


def revision_root(settings, revision=None):
    if revision is None:
        return settings.output_root
    if not isinstance(revision, str) or not re.fullmatch(r"r[1-9][0-9]*", revision):
        raise ValueError("validation revision must be r followed by a positive integer")
    return safe_write_path(settings.output_root / "validation_revisions" / revision)


def _manifest_digest(manifest):
    payload = json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _file_record(path):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("revision code path escapes repository")
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha256_file(path), "bytes": path.stat().st_size}


def _check_file(record, root=None):
    root = ROOT if root is None else root
    relative = Path(record["path"])
    path = (root / relative).resolve()
    if relative.is_absolute() or not path.is_relative_to(root.resolve()) or path.stat().st_size != record["bytes"] or sha256_file(path) != record["sha256"]:
        raise ValueError(f"validation revision dependency changed: {record['path']}")


def verify_validation_revision_payload(settings, manifest, record):
    """Verify code/input provenance before result transfer, without result files."""
    if record.get("revision") is None:
        raise ValueError("validation revision name is required")
    revision_root(settings, record.get("revision"))
    if record.get("schema_version") != "1.0" or record.get("generation_manifest_sha256") != _manifest_digest(manifest) or record.get("generation_output_root") != settings.output_root.relative_to(ROOT).as_posix():
        raise ValueError("validation revision generation identity mismatch")
    original = {r["path"]: r for r in manifest["scientific_code_records"]}
    current = {r["path"]: r for r in record["current_code_records"]}
    if len(current) != len(record["current_code_records"]) or set(current) != set(original) | set(REVISION_EXECUTION_FILES):
        raise ValueError("validation revision execution-code inventory mismatch")
    changes = {r["path"]: r for r in record["code_changes"]}
    expected_changes = {path for path in original if current[path] != original[path]}
    if len(changes) != len(record["code_changes"]) or set(changes) != expected_changes or not expected_changes.issubset(ALLOWED_CHANGED_FILES):
        raise ValueError("validation revision contains an unauthorized code change")
    for path, change in changes.items():
        old, new = original[path], current[path]
        snapshot = settings.log_root / "validation_repair_sources" / Path(path).name
        expected = {"path": path, "old_sha256": old["sha256"], "old_bytes": old["bytes"], "new_sha256": new["sha256"], "new_bytes": new["bytes"], "original_snapshot": snapshot.relative_to(ROOT).as_posix()}
        if change != expected:
            raise ValueError("validation revision change ledger mismatch")
        _check_file({"path": change["original_snapshot"], "sha256": old["sha256"], "bytes": old["bytes"]})
    for item in manifest["source_records"] + list(current.values()):
        _check_file(item)
    artifacts = record.get("preserved_artifacts", [])
    if [r["path"] for r in artifacts] != list(PRESERVED_ARTIFACTS):
        raise ValueError("validation revision preserved-artifact inventory mismatch")
    if artifacts[0]["sha256"] != record["generation_manifest_sha256"]:
        raise ValueError("validation revision manifest artifact binding mismatch")
    return record


def verify_validation_revision(settings, manifest, revision):
    path = revision_root(settings, revision) / "revision.json"
    pinned = os.environ.get("JOINT_TRANSITION_VALIDATION_REVISION_SHA256")
    if pinned and pinned != sha256_file(path):
        raise ValueError("validation revision differs from submitted fingerprint")
    record = json.loads(path.read_text(encoding="utf-8"))
    if record.get("revision") != revision:
        raise ValueError("validation revision name mismatch")
    verify_validation_revision_payload(settings, manifest, record)
    for item in record["preserved_artifacts"]:
        _check_file(item, settings.output_root)
    return record


def revision_binding(settings, revision=None):
    if revision is None:
        return {}
    return {"validation_revision": revision, "validation_revision_sha256": sha256_file(revision_root(settings, revision) / "revision.json")}


def verify_revision_binding(settings, record, revision=None):
    binding = revision_binding(settings, revision)
    if any(record.get(key) != value for key, value in binding.items()) or (revision is None and any(key in record for key in ("validation_revision", "validation_revision_sha256"))):
        raise ValueError("validation revision receipt binding mismatch")


def prepare_validation_revision(settings, manifest, revision="r1"):
    """Create one immutable ledger; scientific rows and original gates stay intact."""
    path = revision_root(settings, revision) / "revision.json"
    if path.exists():
        raise FileExistsError("validation revision already exists; inspect it rather than overwrite it")
    current = [_file_record(ROOT / name) for name in sorted({r["path"] for r in manifest["scientific_code_records"]} | set(REVISION_EXECUTION_FILES))]
    by_path = {r["path"]: r for r in current}
    changes = []
    for old in manifest["scientific_code_records"]:
        new = by_path[old["path"]]
        if old != new:
            snapshot = settings.log_root / "validation_repair_sources" / Path(old["path"]).name
            changes.append({"path": old["path"], "old_sha256": old["sha256"], "old_bytes": old["bytes"], "new_sha256": new["sha256"], "new_bytes": new["bytes"], "original_snapshot": snapshot.relative_to(ROOT).as_posix()})
    artifacts = [{"path": name, "sha256": sha256_file(settings.output_root / name), "bytes": (settings.output_root / name).stat().st_size} for name in PRESERVED_ARTIFACTS]
    record = {"schema_version": "1.0", "revision": revision, "generation_manifest_sha256": _manifest_digest(manifest), "generation_output_root": settings.output_root.relative_to(ROOT).as_posix(), "current_code_records": current, "code_changes": changes, "preserved_artifacts": artifacts}
    verify_validation_revision_payload(settings, manifest, record)
    failed = json.loads((settings.output_root / "cells_validation.json").read_text(encoding="utf-8"))
    if failed.get("manifest_sha256") != record["generation_manifest_sha256"] or failed.get("status") != "invalid" or failed.get("error_count", 0) <= 0:
        raise ValueError("validation-only recovery requires the preserved failed gate")
    write_json_atomic(path, record)
    return revision_binding(settings, revision)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "verify"))
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--revision", required=True)
    args = parser.parse_args()
    settings = load_settings(args.config)
    manifest = load_manifest(settings)
    if args.action == "prepare":
        result = prepare_validation_revision(settings, manifest, args.revision)
    else:
        verify_validation_revision(settings, manifest, args.revision)
        result = revision_binding(settings, args.revision)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
