"""Verified complete-v2 sources, with lazy hash-checked row access.

Loading metadata verifies provenance and frozen dependencies, not all 3,636
result rows. Full-grid row replay belongs to a future SLURM preflight stage.
The joint-v3 manifest identifies reused dependencies, never this experiment.
"""
from __future__ import annotations

from dataclasses import dataclass
import gzip
import hashlib
import json
import math

from . import configuration
from .configuration import LINEAGE_ROOT, OBJECTIVES, PROFILES, R0_VALUES, SEED_ROOT, owned, sha256_file, valid_digest


def read_json(path, expected=None):
    path = owned(path)
    payload = path.read_bytes()
    if expected is not None and hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError(f"source SHA-256 changed: {path}")
    return json.loads(gzip.decompress(payload) if path.suffix == ".gz" else payload)


def file_record(path):
    path = owned(path)
    return {"path": path.relative_to(configuration.ROOT).as_posix(), "sha256": sha256_file(path), "bytes": path.stat().st_size}


def verify_record(record):
    if set(record) != {"path", "sha256", "bytes"} or not valid_digest(record["sha256"]) or type(record["bytes"]) is not int:
        raise ValueError("malformed source file record")
    actual = file_record(record["path"])
    if actual != record:
        raise ValueError(f"source dependency changed: {record['path']}")
    return actual


def check_binding(value, binding):
    if any(value.get(k) != v for k, v in binding.items()):
        raise ValueError("source identity or original lineage binding changed")


def check_gate(gate, binding):
    check_binding(gate, binding)
    if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or gate.get("errors", []) or gate.get("row_count") != 3636 or gate.get("cell_count") != 367236:
        raise ValueError("source lacks complete zero-error validation")


def expected_sources():
    rows = []
    for profile in PROFILES:
        for r0_index, r0 in zip((10, 40, 70, 100), R0_VALUES):
            for objective in OBJECTIVES:
                chunk = len(rows) // 101
                for initial in range(101):
                    rows.append({"row_id": f"{profile}_{objective}_r{r0_index:03d}_i{initial:03d}", "chunk_index": chunk, "profile": profile, "r0": r0, "r0_index": r0_index, "objective": objective, "total_index": initial, "initial_intensity": initial / 100})
    return rows


@dataclass(frozen=True)
class Sources:
    config: dict
    prepared: dict
    manifest: dict
    rows: dict
    row_digests: dict
    identity: dict


def verify_lineage(source, manifest):
    pins = source["lineage_pins"]
    base = owned(LINEAGE_ROOT)
    revision = base / "validation_revisions/r1"
    paths = {"generation_manifest_sha256": base / "input_manifest.json", "validation_revision_sha256": revision / "revision.json", "validation_sha256": revision / "validation.json", "summary_sha256": revision / "summary.csv.gz"}
    for key, path in paths.items():
        if sha256_file(path) != pins[key]:
            raise ValueError(f"original v1/r1 source pin changed: {key}")
    ledger = read_json(paths["validation_revision_sha256"])
    if ledger.get("revision") != "r1" or ledger.get("generation_manifest_sha256") != pins["generation_manifest_sha256"]:
        raise ValueError("original r1 revision identity changed")
    old_code = {r["path"]: r for r in manifest["scientific_code_records"]}
    if any(old_code.get(r["path"]) != r for r in ledger["current_code_records"]):
        raise ValueError("original r1 code is not preserved in v2 provenance")
    final = read_json(paths["validation_sha256"])
    binding = {"manifest_sha256": pins["generation_manifest_sha256"], "validation_revision_sha256": pins["validation_revision_sha256"]}
    check_gate(final, binding)
    cells = read_json(revision / "cells_validation.json", final["cells_validation_sha256"])
    check_gate(cells, binding)
    if final["summary_sha256"] != pins["summary_sha256"] or final["prepared_sha256"] != sha256_file(base / "prepared.json.gz"):
        raise ValueError("original v1/r1 accepted artifact links changed")
    return [file_record(p) for p in paths.values()]


def verify_dependencies(source, manifest):
    frozen_pin = source["frozen_dependencies"]
    frozen = read_json(frozen_pin["path"], frozen_pin["sha256"])
    records = frozen["scientific_code_records"]
    if frozen.get("study") != "joint_vaccination_transition" or frozen.get("version") != "v3_refinement" or len(records) != 71 or len({r["path"] for r in records}) != 71:
        raise ValueError("expected the immutable 71-file reused dependency inventory")
    verified = [verify_record(r) for r in records]
    snapshot_pin = source["v2_source_snapshot"]
    ledger = read_json(snapshot_pin["path"], snapshot_pin["sha256"])
    old = {r["path"]: r for r in manifest["scientific_code_records"]}
    saved = {r["source"]: r for r in ledger["records"]}
    if ledger.get("manifest_sha256") != source["pins"]["manifest_sha256"] or len(saved) != len(ledger["records"]) or set(saved) != set(old):
        raise ValueError("historical v2 source snapshot inventory changed")
    snapshot_root = owned("logs/joint_vaccination_transition/v3_refinement/source_snapshots/v2")
    for name, record in saved.items():
        target = owned(record["snapshot"])
        expected = (snapshot_root / name).resolve()
        if not expected.is_relative_to(snapshot_root) or target != expected or record["sha256"] != old[name]["sha256"]:
            raise ValueError("historical source snapshot escaped its owner or changed")
        verify_record({"path": record["snapshot"], "sha256": record["sha256"], "bytes": old[name]["bytes"]})
    return verified


def load_sources(config):
    """Verify metadata and dependencies; do not scan the final result rows."""
    current = configuration.load_config(config["config_path"])
    if current != config:
        raise ValueError("configuration changed since loading")
    source, base = config["source"], owned(SEED_ROOT)
    pins = source["pins"]
    manifest = read_json(base / "input_manifest.json", pins["manifest_sha256"])
    if manifest.get("study") != "joint_vaccination_transition" or manifest.get("version") != "v2_refinement":
        raise ValueError("source manifest must identify accepted v2")
    lineage = source["lineage_pins"]
    seed_binding = {"seed_generation_manifest_sha256": lineage["generation_manifest_sha256"], "seed_summary_sha256": lineage["summary_sha256"], "seed_validation_revision_sha256": lineage["validation_revision_sha256"]}
    if manifest.get("seed_binding") != seed_binding or manifest.get("row_count") != 3636 or manifest.get("cell_count") != 367236:
        raise ValueError("v2 grid or lineage changed")
    binding = {"manifest_sha256": pins["manifest_sha256"], **seed_binding}
    final = read_json(base / "validation.json", pins["validation_sha256"])
    check_gate(final, binding)
    if final["summary_sha256"] != pins["summary_sha256"] or final["prepared_sha256"] != pins["prepared_sha256"] or sha256_file(base / "summary.csv.gz") != pins["summary_sha256"]:
        raise ValueError("accepted v2 summary/prepared links changed")
    cells = read_json(base / "cells_validation.json", final["cells_validation_sha256"])
    check_gate(cells, binding)
    if not math.isfinite(cells["max_neighbor_scaled_gap"]) or cells["max_neighbor_scaled_gap"] > 1e-6:
        raise ValueError("accepted v2 neighbor hard gate changed")
    preflight = read_json(base / "preflight.json")
    check_gate(preflight, binding)
    adoption = read_json(base / "adoption.json", preflight["adoption_sha256"])
    check_gate(adoption, binding)
    if preflight["prepared_sha256"] != pins["prepared_sha256"] or adoption["seed_row_digests"] != manifest["seed_row_digests"]:
        raise ValueError("v2 adoption/preflight links changed")
    metadata = read_json(base / "run_metadata.json")
    check_binding(metadata, binding)
    if any(metadata.get(k) != final.get(k) for k in ("prepared_sha256", "cells_validation_sha256", "summary_sha256", "summary_rows", "row_count", "cell_count")):
        raise ValueError("v2 aggregate metadata changed")
    prepared = read_json(base / "prepared.json.gz", pins["prepared_sha256"])
    check_binding(prepared, binding)
    expected = expected_sources()
    expected_ids = [r["row_id"] for r in expected]
    if manifest["expected_row_ids"] != expected_ids or set(cells["row_digests"]) != set(expected_ids) or not all(valid_digest(d) for d in cells["row_digests"].values()):
        raise ValueError("complete v2 final-row hash inventory required")
    if len(prepared["rows"]) != len(expected):
        raise ValueError("prepared source grid is incomplete")
    rows = {}
    shortage = 0
    for item, required in zip(prepared["rows"], expected):
        if any(item.get(k) != v for k, v in required.items()):
            raise ValueError("prepared coordinate identity differs from full36 grid")
        vmin = item["vmin"]
        if vmin is not None and (isinstance(vmin, bool) or not math.isfinite(vmin) or vmin < 0):
            raise ValueError("invalid prepared minimum-vaccine threshold")
        shortage += sum(vmin is None or b / 100 + 1e-12 < vmin for b in range(101))
        rows[(item["chunk_index"], item["total_index"])] = item
    if shortage != config["grid"]["shortage_cell_count"]:
        raise ValueError("prepared shortage-cell inventory changed")
    dependencies = verify_dependencies(source, manifest)
    lineage_records = verify_lineage(source, manifest)
    provenance = [verify_record(r) for r in manifest["source_records"] + manifest["seed_artifact_records"]]
    artifacts = [file_record(base / name) for name in ("input_manifest.json", "prepared.json.gz", "adoption.json", "preflight.json", "cells_validation.json", "validation.json", "run_metadata.json", "summary.csv.gz")]
    ledger_hash = hashlib.sha256(json.dumps(cells["row_digests"], sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    identity = {"study": config["study"], "version": config["version"], "config_sha256": config["config_sha256"], "new_scientific_manifest_sha256": None, "source_binding": binding, "source_artifacts": artifacts, "original_lineage_artifacts": lineage_records, "source_dependency_records": provenance, "reused_frozen_dependencies": dependencies, "reused_dependency_manifest": source["frozen_dependencies"], "historical_v2_snapshot": source["v2_source_snapshot"], "final_row_ledger_sha256": ledger_hash, "row_count": 3636, "cell_count": 367236, "shortage_cell_count": shortage, "full_row_scan_performed": False}
    return Sources(config, prepared, manifest, rows, cells["row_digests"], identity)


def load_row(sources, source):
    """Read exactly one accepted-v2 final row and verify its complete identity."""
    key = (source["chunk_index"], source["total_index"])
    if sources.rows.get(key) != source:
        raise ValueError("row source is not in the verified prepared grid")
    row_id = source["row_id"]
    path = owned(SEED_ROOT) / "rows" / f"chunk_{key[0]:02d}" / f"{row_id}.json.gz"
    row = read_json(path, sources.row_digests[row_id])
    check_binding(row, sources.identity["source_binding"])
    if row.get("schema_version") != "1.0" or row.get("stage") != "final" or row.get("row_id") != row_id or row.get("source") != source or row.get("seed_row_sha256") != sources.manifest["seed_row_digests"][row_id]:
        raise ValueError("final v2 row source or original-row binding changed")
    if len(row["cells"]) != 101:
        raise ValueError("final row must contain all 101 budgets")
    for budget, cell in enumerate(row["cells"]):
        if type(cell.get("budget_index")) is not int or cell["budget_index"] != budget or cell.get("vaccine_budget") != budget / 100:
            raise ValueError("final row budget coordinate changed")
        for method in ("vaccine_only", "sequential"):
            policy = cell[method]
            for field, count in (("coverage8", 8), ("screening4", 4)):
                values = policy[field]
                if len(values) != count or any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in values):
                    raise ValueError("source policy has invalid finite dimensions")
    return row


def load_case(sources, chunk_index, initial_index, budget_index):
    """Load a target and its four in-grid neighbors without loading other rows."""
    for name, value, maximum in (("chunk", chunk_index, 35), ("initial", initial_index, 100), ("budget", budget_index, 100)):
        if type(value) is not int or not 0 <= value <= maximum:
            raise ValueError(f"invalid {name} coordinate")
    coordinates = [(initial_index, budget_index)] + [(i, b) for i, b in ((initial_index - 1, budget_index), (initial_index + 1, budget_index), (initial_index, budget_index - 1), (initial_index, budget_index + 1)) if 0 <= i <= 100 and 0 <= b <= 100]
    loaded = {i: load_row(sources, sources.rows[(chunk_index, i)]) for i in dict.fromkeys(i for i, _ in coordinates)}
    def item(i, b):
        return {"source": sources.rows[(chunk_index, i)], "cell": loaded[i]["cells"][b], "coordinate": {"chunk_index": chunk_index, "initial_index": i, "budget_index": b}}
    target = item(initial_index, budget_index)
    return {**target, "neighbors": [item(i, b) for i, b in coordinates[1:]], "binding": {**sources.identity["source_binding"], "sequential_config_sha256": sources.config["config_sha256"], "loaded_row_sha256": {sources.rows[(chunk_index, i)]["row_id"]: sources.row_digests[sources.rows[(chunk_index, i)]["row_id"]] for i in loaded}}}
