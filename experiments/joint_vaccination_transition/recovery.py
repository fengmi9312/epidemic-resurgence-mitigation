"""Audited, byte-preserving reuse of a pinned, immutable original run."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shutil

from experiments.first_opt_screening_dynamics.io import read_json_gz, sha256_file
from .configuration import ROOT, load_settings, manifest_sha256, safe_write_path
from .io import _cleanup, _paths, _replace, write_json_atomic


def _json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _digest(value):
    text = json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _copy_exact(source, destination):
    """Copy bytes atomically without rewriting an old row's scientific identity."""
    if destination.exists():
        if sha256_file(source) != sha256_file(destination):
            raise RuntimeError(f"recovery refuses to replace existing bytes: {destination}")
        return
    destination, temporary = _paths(destination)
    try:
        shutil.copyfile(source, safe_write_path(temporary))
        if sha256_file(source) != sha256_file(temporary):
            raise RuntimeError("original changed during adoption")
        _replace(temporary, destination)
    finally:
        _cleanup(temporary)


def original_manifest(settings):
    """Read the pinned manifest, accepting the local submission wrapper."""
    value = _json(ROOT / settings.recovery["original_manifest_path"])
    value = value.get("manifest", value)
    if _digest(value) != settings.recovery["original_manifest_sha256"]:
        raise ValueError("original manifest does not match the recovery pin")
    return value


def _relative_row(source, stage):
    if stage == "checkpoint":
        return f"provenance/checkpoints/{source['row_id']}.json.gz"
    folder = "rows_raw" if stage == "raw" else "rows"
    return f"{folder}/chunk_{source['chunk_index']:02d}/{source['row_id']}.json.gz"


def _validate_saved(record, source, budgets, digest, stage):
    from .validation import validate_cell_methods, validate_row

    if record.get("manifest_sha256") != digest or record.get("source") != source:
        raise ValueError("original source or manifest mismatch")
    if stage == "final":
        return validate_row(record, source, budgets, digest)
    if stage == "raw" and (record.get("schema_version") != "1.0" or record.get("row_id") != source["row_id"] or record.get("stage") != "raw"):
        raise ValueError("invalid original raw-row schema")
    cells = record["cells"]
    if stage == "checkpoint":
        if not 0 < len(cells) <= len(budgets):
            raise ValueError("checkpoint must contain a nonempty bounded budget prefix")
        budgets = budgets[:len(cells)]
    return validate_cell_methods(cells, source, budgets, require_monotonicity=stage != "checkpoint")


def _audit_worker(task):
    config, source, stage, neighbors = task
    settings = load_settings(config)
    relative = _relative_row(source, stage)
    original_relative = f"checkpoints/{source['row_id']}.json.gz" if stage == "checkpoint" else relative
    original_root = (ROOT / settings.recovery["original_output_root"]).resolve()
    original = (original_root / original_relative).resolve()
    if not original.is_relative_to(original_root):
        raise ValueError("original artifact escapes pinned output root")
    if not original.exists():
        return None
    try:
        record = read_json_gz(original)
        before = sha256_file(original)
        checks = _validate_saved(record, source, settings.budgets, settings.recovery["original_manifest_sha256"], stage)
        if stage == "final":
            raw = settings.output_root / _relative_row(source, "raw")
            neighbor_hashes = {other["row_id"]: sha256_file(settings.output_root / _relative_row(other, "raw")) for other in neighbors}
            if record.get("raw_sha256") != sha256_file(raw) or record.get("neighbor_raw_sha256") != neighbor_hashes:
                raise ValueError("original final lacks matching audited raw/neighbor rows")
        destination = safe_write_path(settings.output_root / relative)
        _copy_exact(original, destination)
        if sha256_file(destination) != before:
            raise RuntimeError("original changed while being replayed")
        return {"path": relative, "original_path": original_relative, "sha256": before, "bytes": destination.stat().st_size, "original_manifest_sha256": settings.recovery["original_manifest_sha256"], "row_id": source["row_id"], "stage": stage, "audit": checks}
    except (ValueError, KeyError, OSError, RuntimeError, TypeError) as exc:
        return {"rejected": original_relative, "reason": f"{type(exc).__name__}: {exc}"}


def adopt_original_outputs(settings, manifest, sources, workers):
    """Scheduled preflight audits raw/checkpoint rows before adopting final rows."""
    if not settings.recovery:
        return {}
    receipt_path = settings.output_root / "recovery_adoption.json"
    if receipt_path.exists():
        # A completed adoption is immutable; later compute may already have
        # created new rows. Never adopt over them on a repeated preflight.
        verify_adopted_files(settings)
        preflight = settings.output_root / "preflight.json"
        if preflight.exists():
            verify_recovery_binding(settings, _json(preflight))
        return recovery_binding(settings)
    original = original_manifest(settings)
    root = (ROOT / settings.recovery["original_output_root"]).resolve()
    pin = settings.recovery["original_manifest_sha256"]
    if sha256_file(root / "input_manifest.json") != pin:
        raise ValueError("original run manifest differs from submission snapshot")
    if original["source_records"] != manifest["source_records"]:
        raise ValueError("recovery scientific inputs differ from the original run")
    for key in ("row_count", "cell_count", "profiles", "objectives", "r0_values", "budgets", "expected_row_ids"):
        if original[key] != manifest[key]:
            raise ValueError(f"recovery changed the scientific grid: {key}")
    snapshot = (ROOT / settings.recovery["original_tree_root"]).resolve()
    current_code = {r["path"]: r for r in manifest["scientific_code_records"]}
    for record in original["scientific_code_records"]:
        path = (snapshot / record["path"]).resolve()
        if not path.is_relative_to(snapshot) or path.stat().st_size != record["bytes"] or sha256_file(path) != record["sha256"]:
            raise ValueError(f"original scientific snapshot changed: {record['path']}")
        if not record["path"].startswith("experiments/joint_vaccination_transition/") and record["path"] != "config/experiments/joint_vaccination_transition_v1.json" and current_code.get(record["path"]) != record:
            raise ValueError(f"recovery changed epidemiological/source code: {record['path']}")
    original_config = _json(snapshot / "config/experiments/joint_vaccination_transition_v1.json")
    if original_config["search"] != settings.search:
        raise ValueError("recovery must preserve the original finite search budget")
    old_preflight = _json(root / "preflight.json")
    old_prepared = read_json_gz(root / "prepared.json.gz")
    if old_preflight.get("status") not in ("valid", "valid_with_warnings") or old_preflight.get("error_count") != 0 or old_preflight.get("manifest_sha256") != pin or old_preflight.get("prepared_sha256") != sha256_file(root / "prepared.json.gz") or old_prepared.get("manifest_sha256") != pin or old_prepared.get("rows") != sources:
        raise ValueError("freshly regenerated sources differ from original validated sources")
    write_json_atomic(settings.output_root / "provenance/original_input_manifest.json", original)
    by_coordinate = {(s["chunk_index"], s["total_index"]): s for s in sources}
    adopted, rejected = {}, []
    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else None
    try:
        for stages in (("raw",), ("checkpoint",), ("final",)):
            tasks = []
            for source in sources:
                neighbors = [by_coordinate[(source["chunk_index"], i)] for i in (source["total_index"] - 1, source["total_index"] + 1) if (source["chunk_index"], i) in by_coordinate]
                for stage in stages:
                    if stage == "checkpoint" and _relative_row(source, "raw") in adopted:
                        continue
                    if stage == "final" and any(_relative_row(s, "raw") not in adopted for s in [source, *neighbors]):
                        continue
                    tasks.append((str(settings.config_path), source, stage, neighbors))
            results = pool.map(_audit_worker, tasks, chunksize=1) if pool else map(_audit_worker, tasks)
            for result in results:
                if result is None:
                    continue
                if "rejected" in result:
                    rejected.append(result)
                else:
                    adopted[result["path"]] = result
    finally:
        if pool:
            pool.shutdown()
    receipt = {"schema_version": "1.0", "status": "valid", "error_count": 0, "manifest_sha256": manifest_sha256(settings), "original_manifest_sha256": pin, "original_source_fingerprint": _digest(original["source_records"]), "original_scientific_code_fingerprint": _digest(original["scientific_code_records"]), "original_prepared_sha256": sha256_file(root / "prepared.json.gz"), "adopted": adopted, "rejected": rejected, "adopted_counts": {stage: sum(r["stage"] == stage for r in adopted.values()) for stage in ("raw", "checkpoint", "final")}}
    write_json_atomic(receipt_path, receipt)
    return recovery_binding(settings)


@lru_cache(maxsize=4)
def _read_recovery(receipt_path, receipt_mtime, original_path, original_mtime):
    return _json(receipt_path), _json(original_path), sha256_file(receipt_path), sha256_file(original_path)


def load_recovery(settings):
    path = settings.output_root / "recovery_adoption.json"
    original_path = settings.output_root / "provenance/original_input_manifest.json"
    receipt, original, digest, pin = _read_recovery(str(path), path.stat().st_mtime_ns, str(original_path), original_path.stat().st_mtime_ns)
    if receipt.get("status") != "valid" or receipt.get("error_count") != 0 or receipt.get("manifest_sha256") != manifest_sha256(settings) or pin != settings.recovery["original_manifest_sha256"] or receipt.get("original_manifest_sha256") != pin or receipt.get("original_source_fingerprint") != _digest(original["source_records"]) or receipt.get("original_scientific_code_fingerprint") != _digest(original["scientific_code_records"]):
        raise ValueError("invalid recovery adoption provenance")
    return receipt, digest


def recovery_binding(settings):
    if not getattr(settings, "recovery", None):
        return {}
    receipt, digest = load_recovery(settings)
    return {"recovery_adoption_sha256": digest, "original_manifest_sha256": receipt["original_manifest_sha256"], "original_source_fingerprint": receipt["original_source_fingerprint"]}


def verify_recovery_binding(settings, record):
    if any(record.get(key) != value for key, value in recovery_binding(settings).items()):
        raise ValueError("recovery adoption receipt differs from the pinned gate")


def verify_adopted_files(settings):
    if not getattr(settings, "recovery", None):
        return
    receipt, _ = load_recovery(settings)
    for relative, entry in receipt["adopted"].items():
        path = (settings.output_root / relative).resolve()
        if not path.is_relative_to(settings.output_root.resolve()) or entry["path"] != relative or entry["original_manifest_sha256"] != receipt["original_manifest_sha256"] or path.stat().st_size != entry["bytes"] or sha256_file(path) != entry["sha256"]:
            raise ValueError(f"adopted artifact changed: {relative}")


def recovery_lineage(settings, source, stage):
    if not getattr(settings, "recovery", None):
        return []
    receipt, _ = load_recovery(settings)
    paths = [_relative_row(source, "checkpoint")]
    if stage == "final":
        paths.append(_relative_row(source, "raw"))
    return [{key: receipt["adopted"][path][key] for key in ("path", "sha256", "original_manifest_sha256")} for path in paths if path in receipt["adopted"]]


def accepted_manifest(settings, path, record):
    """Authorize the old manifest only for the exact audited bytes and path."""
    current = manifest_sha256(settings)
    if not getattr(settings, "recovery", None):
        return current
    receipt, _ = load_recovery(settings)
    relative = Path(path).resolve().relative_to(settings.output_root.resolve()).as_posix()
    entry = receipt["adopted"].get(relative)
    if record.get("manifest_sha256") == current:
        if entry is not None:
            raise ValueError("adopted original artifact was relabeled")
        if record.get("recovery_lineage") != recovery_lineage(settings, record["source"], record.get("stage", "checkpoint")):
            raise ValueError("new recovery row lacks its original checkpoint/raw lineage")
        return current
    if entry is None or record.get("manifest_sha256") != receipt["original_manifest_sha256"] or sha256_file(path) != entry["sha256"]:
        raise ValueError("old manifest is not authorized by an exact adoption digest")
    return receipt["original_manifest_sha256"]


def adopted_checkpoint(settings, source):
    if not getattr(settings, "recovery", None):
        return None
    receipt, _ = load_recovery(settings)
    relative = _relative_row(source, "checkpoint")
    return settings.output_root / relative if relative in receipt["adopted"] else None
