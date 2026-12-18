"""Eight explicit stages for the unreleased full36 sequential experiment.

There is intentionally no submitter or release creator here. The currently
frozen configuration is production_ready=false, so this CLI refuses execution.
An independently reviewed release and measured stage resources are additionally
required; a kernel-calibration receipt cannot substitute for either.
"""
from __future__ import annotations

# Installed science enters through runtime's bounded stdlib bootstrap. Reject
# the old direct CLI before importing numerical libraries or loading payloads.
if __name__ == "__main__":
    raise SystemExit("direct science entry is disabled; use the authenticated runtime allocation supervisor")

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

from collections import Counter
from dataclasses import dataclass, field, replace
import gc
from pathlib import Path
import sys
import shutil
import time

import numpy as np

from . import artifacts, configuration, grid, optimization as opt, runtime as rt, sources as src

STAGES = ("preflight", "B_compute", "B_audit", "freeze_all_B", "C_compute", "C_audit", "aggregate", "validate_aggregate")
CHUNKS = 36
CODE = rt.CODE
OUTPUT = "outputs/sequential_vaccination_transition/v1"
LOG = "logs/sequential_vaccination_transition/v1"
SCHEDULER_CONTRACT_VERSION = "2.0"


@dataclass(frozen=True)
class Run:
    root: object
    logs: object
    manifest: dict
    manifest_record: dict
    sources: src.Sources
    bundle: dict | None = None
    stage_claim_record: dict | None = None
    runtime_identity: dict | None = None
    publication_policy: object | None = field(default=None, compare=False)
    resource_observations: list = field(default_factory=list, compare=False)

    @property
    def sha(self):
        return self.manifest_record["sha256"]


def _record(path):
    path = configuration.owned(path)
    return {"path": path.relative_to(configuration.ROOT).as_posix(), "sha256": configuration.sha256_file(path), "bytes": path.stat().st_size}


def verify_code(manifest):
    records = manifest["code_records"]
    if [r.get("path") for r in records] != list(CODE):
        raise ValueError("formal run requires its exact code and configuration inventory")
    for record in [*records, manifest["config_record"]]:
        if _record(record["path"]) != record:
            raise ValueError("frozen formal code/configuration changed")


def _local_bytes(path):
    return configuration.owned(path).read_bytes()


def validate_release(manifest, config, source_identity, logs, *, manifest_record=None, metadata_record=None):
    """Use the same schema2 admission as submission and installed runtime."""
    if config.get("production_ready") is not True:
        raise ValueError("production_ready=false: preparation cannot execute a formal scientific stage")
    if manifest.get("schema_version") != rt.SCHEMA or manifest_record is None or metadata_record is None:
        raise ValueError("formal execution requires schema2 manifest and explicit metadata pins")
    identity, core = rt.rebuild_scientific_identity(manifest_record, _local_bytes)
    if identity != source_identity:
        raise ValueError("source identity changed while admitting the formal invocation")
    bundle = rt.verify_release_records(manifest_record, metadata_record, _local_bytes, identity, core)
    if bundle["manifest"] != manifest:
        raise ValueError("verified manifest differs from requested stage")
    verify_code(manifest)
    return bundle


def load_run(manifest_path, manifest_sha, metadata_path, metadata_sha):
    root, logs = artifacts.artifact_root(OUTPUT), artifacts.artifact_root(LOG)
    if configuration.owned(manifest_path) != root / "run_manifest.json" or not configuration.valid_digest(manifest_sha) or not configuration.valid_digest(metadata_sha):
        raise ValueError("run requires explicit immutable manifest and metadata SHA pins")
    record = _record(manifest_path)
    metadata = _record(metadata_path)
    if record["sha256"] != manifest_sha or metadata["sha256"] != metadata_sha:
        raise ValueError("run manifest or metadata SHA changed")
    manifest = artifacts.read_record(root, record)
    config = configuration.load_config(manifest["config_record"]["path"])
    if config.get("production_ready") is not True:
        raise ValueError("production_ready=false: no formal stage is released")
    sources = src.load_sources(config)
    bundle = validate_release(manifest, config, sources.identity, logs, manifest_record=record, metadata_record=metadata)
    return Run(root, logs, manifest, record, sources, bundle)


def _gate_path(stage, chunk=None):
    if stage not in STAGES or ((stage in ("B_compute", "B_audit", "C_compute", "C_audit")) != (chunk is not None)) or (chunk is not None and (type(chunk) is not int or not 0 <= chunk < CHUNKS)):
        raise ValueError("stage/chunk selection is not in the exact eight-stage graph")
    return f"gates/{stage}" + (f"_{chunk:02d}" if chunk is not None else "") + ".json"


def _publish_checked(root, relative, value, *, policy=None):
    try:
        record, existing = grid.record_at(root, relative)
    except FileNotFoundError:
        return artifacts.publish_json(root, relative, value, policy=policy)
    if existing != value:
        raise ValueError("completed immutable artifact differs from exact current binding")
    return record


def _publish_gate(run, stage, result, prerequisites, chunk=None):
    verify_code(run.manifest)
    value = {"schema_version": rt.SCHEMA, "stage": stage, "chunk_index": chunk, "manifest_sha256": run.sha, "status": "valid_with_warnings", "error_count": 0, "errors": [], "prerequisites": prerequisites, "result": result, "global_optimality_certified": False, **_gate_identity(run, stage, chunk), "resource_observations": list(run.resource_observations)}
    return _publish_checked(run.logs, _gate_path(stage, chunk), value, policy=run.publication_policy)


def _gate_identity(run, stage, chunk):
    if run.bundle is None or run.stage_claim_record is None or run.runtime_identity is None:
        raise ValueError("scientific gate requires an admitted actual runtime and exclusive stage claim")
    identity = {"stage_claim_record": run.stage_claim_record, "runtime_identity": run.runtime_identity}
    _verify_gate_identity(run, identity, stage, chunk)
    return identity


def _verify_gate_identity(run, gate, stage, chunk):
    return rt.verify_stage_gate_identity(run.bundle, gate, stage, chunk, _local_bytes)


def _read_gate(run, stage, chunk=None):
    record, gate = grid.record_at(run.logs, _gate_path(stage, chunk))
    if set(gate) != {"schema_version", "stage", "chunk_index", "manifest_sha256", "status", "error_count", "errors", "prerequisites", "result", "global_optimality_certified", "stage_claim_record", "runtime_identity", "resource_observations"} or gate["schema_version"] != rt.SCHEMA or gate["stage"] != stage or gate["chunk_index"] != chunk or gate["manifest_sha256"] != run.sha or gate["status"] not in ("valid", "valid_with_warnings") or type(gate["error_count"]) is not int or gate["error_count"] != 0 or gate["errors"] != [] or gate["global_optimality_certified"] is not False:
        raise ValueError("missing, failed, foreign or incomplete prerequisite gate")
    _verify_gate_identity(run, gate, stage, chunk)
    for prerequisite in gate["prerequisites"]:
        artifacts.read_record(run.logs, prerequisite)
    return record, gate


def _memory_state():
    """Current OS observations, never a claimed process high-water mark."""
    if sys.platform == "linux":
        stat = Path("/proc/self/statm").read_text().split()
        rss = int(stat[1]) * os.sysconf("SC_PAGE_SIZE")
        mem = {line.split(":")[0]: int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines() if line.split(":")[0] in ("MemAvailable",)}
        available = mem["MemAvailable"]
    elif os.name == "nt":
        import ctypes
        from ctypes import wintypes
        class ProcessMemory(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [(name, ctypes.c_size_t) for name in ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage", "PrivateUsage")]
        class PhysicalMemory(ctypes.Structure):
            _fields_ = [("length", wintypes.DWORD), ("load", wintypes.DWORD)] + [(name, ctypes.c_ulonglong) for name in ("total", "available", "total_page", "available_page", "total_virtual", "available_virtual", "extended")]
        current, physical = ProcessMemory(), PhysicalMemory()
        current.cb, physical.length = ctypes.sizeof(current), ctypes.sizeof(physical)
        kernel = ctypes.windll.kernel32
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        process_memory = ctypes.windll.psapi.GetProcessMemoryInfo
        process_memory.argtypes = [wintypes.HANDLE, ctypes.POINTER(ProcessMemory), wintypes.DWORD]
        process_memory.restype = wintypes.BOOL
        kernel.GlobalMemoryStatusEx.argtypes = [ctypes.POINTER(PhysicalMemory)]
        kernel.GlobalMemoryStatusEx.restype = wintypes.BOOL
        if not process_memory(kernel.GetCurrentProcess(), ctypes.byref(current), current.cb) or not kernel.GlobalMemoryStatusEx(ctypes.byref(physical)):
            raise ValueError("OS memory observation unavailable")
        rss, available = current.WorkingSetSize, physical.available
    else:
        raise ValueError("OS memory observation unsupported; no unknown-to-zero fallback")
    return {"sampled_process_rss_bytes": int(rss), "available_physical_bytes": int(available), "measured_at_unix_seconds": time.time(), "os_peak_measured": False}


def _resource_admission(run, stage, *, operation="before_complete_freeze_allocation"):
    limit = rt.resource_ceiling(run.bundle, stage)
    state = _memory_state()
    peak, margin = limit["parent_freeze_peak_bytes"], limit["margin_bytes"]
    directory = Path(run.root)
    while not directory.exists():
        directory = directory.parent
    disk = shutil.disk_usage(directory).free
    run.resource_observations.append({"operation": operation, "stage": stage, "enforced_limits": limit, "available_disk_bytes": disk, **state})
    if state["sampled_process_rss_bytes"] > peak or peak + margin > limit["job_memory_bytes"] or max(0, peak - state["sampled_process_rss_bytes"]) + margin > state["available_physical_bytes"] or disk < limit["disk_bytes"]:
        raise ValueError("reviewed full-freeze graph/codec peak or disk envelope cannot be admitted")


def _released_memory(run, stage, *, operation="after_complete_freeze_released"):
    gc.collect()
    limit = rt.resource_ceiling(run.bundle, stage)
    state = _memory_state()
    workers = run.bundle["resources"][stage]["workers"]
    remaining = workers * limit["worker_peak_bytes"] + limit["margin_bytes"]
    run.resource_observations.append({"operation": operation, "stage": stage, **state})
    if state["sampled_process_rss_bytes"] > limit["parent_residual_bytes"] or state["sampled_process_rss_bytes"] + remaining > limit["job_memory_bytes"] or remaining > state["available_physical_bytes"]:
        raise ValueError("allocator-retained parent RSS leaves insufficient reviewed worker headroom")


def _source_inventory(run):
    return [{"chunk_index": chunk, "initial_index": i, "row_id": run.sources.rows[(chunk, i)]["row_id"], "sha256": run.sources.row_digests[run.sources.rows[(chunk, i)]["row_id"]]} for chunk in range(CHUNKS) for i in range(grid.SIDE)]


def preflight(run):
    if len(run.sources.rows) != CHUNKS * grid.SIDE or run.sources.identity["row_count"] != 3636 or run.sources.identity["cell_count"] != 367236:
        raise ValueError("preflight requires the entire fixed36 source grid")
    verified = _source_inventory(run)
    for chunk in range(CHUNKS):
        for i in range(grid.SIDE):
            source = run.sources.rows[(chunk, i)]
            row = src.load_row(run.sources, source)
            if len(row["cells"]) != grid.SIDE:
                raise ValueError("source preflight lacks a complete budget row")
    return _publish_gate(run, "preflight", {"row_count": len(verified), "cell_count": len(verified) * grid.SIDE, "full_source_rows_hash_verified": True, "source_identity_sha256": artifacts.json_sha256(run.sources.identity), "row_inventory_sha256": artifacts.json_sha256(verified)}, [])


def _preflight(run):
    record, value = _read_gate(run, "preflight")
    result = value["result"]
    if result.get("row_count") != CHUNKS * grid.SIDE or result.get("cell_count") != CHUNKS * grid.SIDE * grid.SIDE or result.get("full_source_rows_hash_verified") is not True or result.get("source_identity_sha256") != artifacts.json_sha256(run.sources.identity) or result.get("row_inventory_sha256") != artifacts.json_sha256(_source_inventory(run)):
        raise ValueError("preflight does not cover the current complete sources")
    return record


def _B_chain(run, chunk):
    compute_record, computed = _read_gate(run, "B_compute", chunk)
    audit_record, audited = _read_gate(run, "B_audit", chunk)
    if audited["prerequisites"] != [compute_record] or computed["prerequisites"] != [_preflight(run)] or any(g["result"]["cell_count"] != grid.SIDE * grid.SIDE or g["result"]["B_freeze_sha256"] is not None for g in (computed, audited)):
        raise ValueError("B stage prerequisite chain differs")
    return audit_record, computed["result"]["epoch_record"], audited["result"]["audit_record"]


def _B_inventory(run):
    chunks, gates = [], []
    for chunk in range(CHUNKS):
        audit_gate, epoch_record, audit_record = _B_chain(run, chunk)
        audit, rows = grid.read_audit(run.root, audit_record, epoch_record, run.sources, run.sha, "B", chunk)
        epoch = grid._epoch_header(run.root, epoch_record, run.sha, "B", chunk, None)
        inventory_rows = []
        for i, row in enumerate(rows):
            cells = [{"budget_index": b, "coverage8": list(cell["policy"]["coverage8"]), "coverage_sha256": opt.array_sha256(cell["policy"]["coverage8"]), "audit_kind": cell["kind"]} for b, cell in enumerate(row["cells"])]
            inventory_rows.append({"initial_index": i, "record": epoch["rows"][i]["record"], "cells": cells})
            del row
        chunks.append({"chunk_index": chunk, "epoch_record": epoch_record, "audit_record": audit_record, "audit": audit["summary"], "rows": inventory_rows})
        gates.append(audit_gate)
        del rows
    inventory = {"schema_version": "1.0", "kind": "B_freeze", "manifest_sha256": run.sha, "stage": "B", "chunks": chunks}
    artifacts.validate_B_freeze_inventory(inventory, run.sha)
    return inventory, gates


@dataclass(frozen=True)
class FrozenB:
    """Invocation-local compact own-B bytes, never the decoded full inventory."""
    gate_record: dict | None
    freeze_record: dict
    key: dict
    coverage: dict
    numerical: dict
    chunks: dict


def _compare_B_row(row, expected, compact=None, kinds=None):
    for b, cell in enumerate(row["cells"]):
        value = expected["cells"][b]
        if cell["kind"] != value["audit_kind"] or opt.array_sha256(cell["policy"]["coverage8"]) != value["coverage_sha256"]:
            raise ValueError("frozen B bytes or scientific branch changed")
        if compact is not None:
            compact[b] = value["coverage8"]
            kinds[b] = value["audit_kind"] == "numerical"


def _authenticate_freeze(run, freeze_record, gate_record, scopes, *, compare_all_rows=False):
    """Decode once, bind all36 headers, verify target rows, release the graph."""
    inventory = artifacts.validate_B_freeze_inventory(artifacts.read_record(run.root, freeze_record), run.sha)
    coverage, numerical, compact_chunks, gates = {}, {}, {}, []
    for chunk, selected in enumerate(inventory["chunks"]):
        audit_gate, epoch_record, audit_record = _B_chain(run, chunk)
        gates.append(audit_gate)
        if selected["audit_record"] != audit_record or selected["epoch_record"] != epoch_record:
            raise ValueError("frozen chunk differs from accepted B computation")
        epoch = grid._epoch_header(run.root, epoch_record, run.sha, "B", chunk, None)
        audited = grid.audit_header(run.root, audit_record, epoch_record, epoch, None)
        if selected["audit"] != audited["summary"] or [r["record"] for r in selected["rows"]] != [r["record"] for r in epoch["rows"]]:
            raise ValueError("full B freeze summary or ordered scientific row ledger changed")
        if chunk in scopes:
            values = np.empty((grid.SIDE, grid.SIDE, 8), dtype="<f8")
            kinds = np.empty((grid.SIDE, grid.SIDE), dtype=np.bool_)
            for i, expected in enumerate(selected["rows"]):
                for b, value in enumerate(expected["cells"]):
                    values[i, b] = value["coverage8"]
                    kinds[i, b] = value["audit_kind"] == "numerical"
            coverage[chunk], numerical[chunk] = values, kinds
            compact_chunks[chunk] = {"epoch_record": epoch_record, "audit_record": audit_record, "audit_summary": dict(audited["summary"]), "rows": [{"initial_index": i, "record": r["record"], "source_row_sha256": run.sources.row_digests[run.sources.rows[(chunk, i)]["row_id"]]} for i, r in enumerate(selected["rows"])]}
        if compare_all_rows or chunk in scopes:
            full_audit, rows = grid.read_audit(run.root, audit_record, epoch_record, run.sources, run.sha, "B", chunk)
            if full_audit["summary"] != selected["audit"]:
                raise ValueError("frozen B differs from independently reconstructed audit")
            for i, row in enumerate(rows):
                _compare_B_row(row, selected["rows"][i])
                del row
            del rows
    for chunk, values in coverage.items():
        coverage[chunk] = np.frombuffer(values.tobytes(order="C"), dtype="<f8").reshape(values.shape)
    for chunk, kinds in numerical.items():
        numerical[chunk] = np.frombuffer(kinds.tobytes(order="C"), dtype=np.bool_).reshape(kinds.shape)
    key = {"manifest_sha256": run.sha, "source_identity_sha256": artifacts.json_sha256(run.sources.identity), "numerical_core_sha256": artifacts.json_sha256(run.manifest["scientific_execution_core"]), "orchestration_revision_sha256": run.bundle["release"]["scientific_revision_record"]["sha256"], "code_inventory_sha256": artifacts.json_sha256(run.manifest["code_records"]), "freeze_sha256": freeze_record["sha256"], "freeze_gate_sha256": None if gate_record is None else gate_record["sha256"], "B_audit_gates_sha256": artifacts.json_sha256(gates), "target_chunks": sorted(scopes), "coverage_sha256": {str(k): opt.array_sha256(v) for k, v in coverage.items()}}
    # Nothing in the returned handle references inventory/selected/cell views.
    return FrozenB(gate_record, freeze_record, key, coverage, numerical, compact_chunks), gates


def freeze_all_B(run):
    _preflight(run)
    # All prerequisites must exist before allocating the monolithic inventory.
    gates = [_B_chain(run, k)[0] for k in range(CHUNKS)]
    _resource_admission(run, "freeze_all_B")
    path = artifacts._destination(run.root, "frozen_B.json.gz")
    if path.exists():
        record = _record(path)
        # Existing-artifact verification never builds a second full inventory.
        handle, actual = _authenticate_freeze(run, record, None, (), compare_all_rows=True)
        del handle
    else:
        inventory, actual = _B_inventory(run)
        record = artifacts.publish_json(run.root, "frozen_B.json.gz", inventory, policy=run.publication_policy)
        del inventory
    if actual != gates:
        raise ValueError("B audit gates changed while freezing")
    _released_memory(run, "freeze_all_B")
    return _publish_gate(run, "freeze_all_B", {"freeze_record": record, "row_count": CHUNKS * grid.SIDE, "cell_count": CHUNKS * grid.SIDE * grid.SIDE}, gates)


def _frozen_scope(run, scopes, stage):
    gate_record, gate = _read_gate(run, "freeze_all_B")
    expected = [_read_gate(run, "B_audit", k)[0] for k in range(CHUNKS)]
    if gate["prerequisites"] != expected or gate["result"]["cell_count"] != CHUNKS * grid.SIDE * grid.SIDE or gate["result"]["row_count"] != CHUNKS * grid.SIDE:
        raise ValueError("all-B barrier omitted a chunk or independent audit")
    _resource_admission(run, stage)
    handle, actual = _authenticate_freeze(run, gate["result"]["freeze_record"], gate_record, scopes)
    if actual != expected:
        raise ValueError("B gates changed during full freeze authentication")
    # _authenticate_freeze has returned; every complete graph/view is now gone.
    _released_memory(run, stage)
    return handle


def frozen_target_B(run, chunk, *, stage="C_compute"):
    if type(chunk) is not int or not 0 <= chunk < CHUNKS:
        raise ValueError("invalid frozen target chunk")
    handle = _frozen_scope(run, (chunk,), stage)
    return handle.gate_record, handle.freeze_record, handle.coverage[chunk]


def compute(run, stage, chunk, workers):
    prerequisite = _preflight(run)
    fixed = freeze_sha = frozen_rows = None
    prerequisites = [prerequisite]
    if stage == "C":
        handle = _frozen_scope(run, (chunk,), "C_compute")
        freeze_sha, fixed = handle.freeze_record["sha256"], handle.coverage[chunk]
        frozen_rows = handle.chunks[chunk]["rows"]
        prerequisites.append(handle.gate_record)
    epoch = grid.compute_chunk(run.root, run.sources, run.sha, stage, chunk, workers=workers, fixed_rows=fixed, freeze_sha=freeze_sha, frozen_B_rows=frozen_rows, publication_policy=run.publication_policy)
    return _publish_gate(run, stage + "_compute", {"epoch_record": epoch, "cell_count": grid.SIDE * grid.SIDE, "independent_audit_pending": True, "B_freeze_sha256": freeze_sha}, prerequisites, chunk)


def audit(run, stage, chunk, workers):
    prerequisite, computed = _read_gate(run, stage + "_compute", chunk)
    fixed = freeze_sha = frozen_rows = None
    if stage == "C":
        handle = _frozen_scope(run, (chunk,), "C_audit")
        freeze_sha, fixed = handle.freeze_record["sha256"], handle.coverage[chunk]
        frozen_rows = handle.chunks[chunk]["rows"]
        if computed["prerequisites"] != [_preflight(run), handle.gate_record] or computed["result"]["B_freeze_sha256"] != freeze_sha:
            raise ValueError("C computation lacks the exact all-B barrier")
    elif computed["prerequisites"] != [_preflight(run)]:
        raise ValueError("B computation lacks the complete source preflight")
    record = grid.audit_chunk(run.root, run.sources, run.sha, stage, chunk, computed["result"]["epoch_record"], workers=workers, fixed_rows=fixed, freeze_sha=freeze_sha, frozen_B_rows=frozen_rows, publication_policy=run.publication_policy)
    return _publish_gate(run, stage + "_audit", {"audit_record": record, "cell_count": grid.SIDE * grid.SIDE, "B_freeze_sha256": freeze_sha}, [prerequisite], chunk)


def _final_chunk(run, chunk, frozen):
    freeze_gate, freeze_record, fixed = frozen.gate_record, frozen.freeze_record, frozen.coverage[chunk]
    compute_record, computed = _read_gate(run, "C_compute", chunk)
    audit_record, audited = _read_gate(run, "C_audit", chunk)
    if computed["prerequisites"] != [_preflight(run), freeze_gate] or audited["prerequisites"] != [compute_record] or computed["result"]["B_freeze_sha256"] != freeze_record["sha256"] or audited["result"]["B_freeze_sha256"] != freeze_record["sha256"]:
        raise ValueError("C acceptance has an incomplete prerequisite chain")
    value, rows = grid.read_audit(run.root, audited["result"]["audit_record"], computed["result"]["epoch_record"], run.sources, run.sha, "C", chunk, fixed_rows=fixed, freeze_sha=freeze_record["sha256"])
    _, B_compute = _read_gate(run, "B_compute", chunk)
    _, B_rows = grid.read_grid(run.root, B_compute["result"]["epoch_record"], run.sources, run.sha, "B", chunk)
    if opt.array_sha256(B_rows.policy_index[:, :, :8]) != frozen.key["coverage_sha256"][str(chunk)] or not np.array_equal(B_rows.numerical_mask, frozen.numerical[chunk]):
        raise ValueError("paired aggregate B bytes or branches differ from the invocation freeze")
    _, B_audit_gate = _read_gate(run, "B_audit", chunk)
    B_audit = artifacts.read_record(run.root, B_audit_gate["result"]["audit_record"])
    stage_warnings = {"B|" + warning: count for warning, count in B_audit["warning_counts"].items()}
    stage_warnings.update({"C|" + warning: count for warning, count in value["warning_counts"].items()})
    return audit_record, value, B_rows, rows, freeze_record, stage_warnings


def _summary_row(run, chunk, initial, B_row, C_row, freeze_record):
    source = run.sources.rows[(chunk, initial)]
    original = src.load_row(run.sources, source)
    cells = []
    for budget, (B, C, old) in enumerate(zip(B_row["cells"], C_row["cells"], original["cells"], strict=True)):
        if opt.array_sha256(B["policy"]["coverage8"]) != opt.array_sha256(C["policy"]["coverage8"]):
            raise ValueError("aggregate C policy changed the frozen target vaccination")
        cells.append({"budget_index": budget, "vaccine_budget": budget / 100, "vaccination_first": B["policy"], "sequential": C["policy"], "original_vaccine_only": old["vaccine_only"], "original_sequential": old["sequential"], "B_audit_kind": B["kind"], "C_audit_kind": C["kind"]})
    return {"schema_version": "1.0", "stage": "aggregate", "manifest_sha256": run.sha, "chunk_index": chunk, "initial_index": initial, "source": source, "source_row_sha256": run.sources.row_digests[source["row_id"]], "B_freeze_record": freeze_record, "cells": cells}


def aggregate(run):
    # Resolve all 36 successful C-audit gates before creating any aggregate row.
    expected_prerequisites = [_read_gate(run, "C_audit", chunk)[0] for chunk in range(CHUNKS)]
    frozen = _frozen_scope(run, tuple(range(CHUNKS)), "aggregate")
    rows, prerequisites, warnings = [], [], Counter()
    for chunk in range(CHUNKS):
        gate, accepted, B_rows, C_rows, freeze, stage_warnings = _final_chunk(run, chunk, frozen)
        prerequisites.append(gate)
        warnings.update(stage_warnings)
        for i in range(grid.SIDE):
            value = _summary_row(run, chunk, i, B_rows[i], C_rows[i], freeze)
            record = _publish_checked(run.root, f"aggregate/chunk_{chunk:02d}/row_{i:03d}.json.gz", value, policy=run.publication_policy)
            rows.append({"chunk_index": chunk, "initial_index": i, "record": record})
    inventory = {"schema_version": "1.0", "kind": "sequential_aggregate", "manifest_sha256": run.sha, "row_count": len(rows), "cell_count": len(rows) * grid.SIDE, "rows": rows, "warning_counts": dict(sorted(warnings.items())), "warning_count_basis": "stage-qualified_number_of_cells_with_each_warning", "solver_trace_counts_computed": False, "global_optimality_certified": False}
    if prerequisites != expected_prerequisites:
        raise ValueError("C-audit prerequisite inventory changed during aggregation")
    record = _publish_checked(run.root, "aggregate/summary.json.gz", inventory, policy=run.publication_policy)
    return _publish_gate(run, "aggregate", {"summary_record": record, "row_count": len(rows), "cell_count": len(rows) * grid.SIDE}, prerequisites)


def validate_aggregate(run):
    aggregate_record, gate = _read_gate(run, "aggregate")
    expected_gates = [_read_gate(run, "C_audit", chunk)[0] for chunk in range(CHUNKS)]
    if gate["prerequisites"] != expected_gates:
        raise ValueError("aggregate omitted a C audit")
    summary = artifacts.read_record(run.root, gate["result"]["summary_record"])
    summary_keys = {"schema_version", "kind", "manifest_sha256", "row_count", "cell_count", "rows", "warning_counts", "warning_count_basis", "solver_trace_counts_computed", "global_optimality_certified"}
    if set(summary) != summary_keys or summary["schema_version"] != "1.0" or summary["global_optimality_certified"] is not False:
        raise ValueError("unknown aggregate summary schema or unproved global-optimality claim")
    coordinates = [(r["chunk_index"], r["initial_index"]) for r in summary["rows"]]
    if summary["manifest_sha256"] != run.sha or summary["kind"] != "sequential_aggregate" or coordinates != [(chunk, i) for chunk in range(CHUNKS) for i in range(grid.SIDE)] or summary["row_count"] != CHUNKS * grid.SIDE or summary["cell_count"] != CHUNKS * grid.SIDE * grid.SIDE:
        raise ValueError("aggregate lacks the exact full36 coordinate inventory")
    frozen = _frozen_scope(run, tuple(range(CHUNKS)), "validate_aggregate")
    warnings, count = Counter(), 0
    for chunk in range(CHUNKS):
        _, accepted, B_rows, C_rows, freeze, stage_warnings = _final_chunk(run, chunk, frozen)
        warnings.update(stage_warnings)
        for i in range(grid.SIDE):
            saved = artifacts.read_record(run.root, summary["rows"][count]["record"])
            if saved != _summary_row(run, chunk, i, B_rows[i], C_rows[i], freeze):
                raise ValueError("aggregate row differs from accepted scientific policies or baseline")
            count += 1
    if summary["warning_counts"] != dict(sorted(warnings.items())) or summary.get("warning_count_basis") != "stage-qualified_number_of_cells_with_each_warning" or summary.get("solver_trace_counts_computed") is not False:
        raise ValueError("aggregate omitted scientific warnings")
    verify_code(run.manifest)
    if src.load_sources(run.sources.config).identity != run.sources.identity:
        raise ValueError("source identity changed during the full chain")
    return _publish_gate(run, "validate_aggregate", {"row_count": count, "cell_count": count * grid.SIDE, "summary_record": gate["result"]["summary_record"], "warning_counts": dict(warnings), "warning_count_basis": summary["warning_count_basis"], "solver_trace_counts_computed": False, "scientific_gate_passed": True, "scheduler_accounting_acceptance_performed": False, "global_optimality_certified": False}, [aggregate_record])


def _execute_admitted_stage(run, stage, chunk):
    resource = run.bundle["resources"][stage]
    if stage in ("preflight", "B_compute", "B_audit"):
        _resource_admission(run, stage, operation="before_stage_parent_work")
        _released_memory(run, stage, operation="before_stage_worker_dispatch")
    if stage == "preflight":
        result = preflight(run)
    elif stage in ("B_compute", "C_compute"):
        result = compute(run, stage[0], chunk, resource["workers"])
    elif stage in ("B_audit", "C_audit"):
        result = audit(run, stage[0], chunk, resource["workers"])
    elif stage == "freeze_all_B":
        result = freeze_all_B(run)
    elif stage == "aggregate":
        result = aggregate(run)
    else:
        result = validate_aggregate(run)
    verify_code(run.manifest)
    return result


def execute_stage(run, stage, chunk=None, *, runtime_ops=None):
    _gate_path(stage, chunk)
    if run.bundle is None:
        raise ValueError("stage execution requires a complete schema2 release admission")
    identity = rt.enter_stage(run.bundle, stage, chunk, ops=runtime_ops)
    run = replace(run, **identity, resource_observations=[])
    saved_identity = {key: value for key, value in identity.items() if key != "publication_policy"}
    wall, cpu = time.perf_counter(), time.process_time()
    try:
        return _execute_admitted_stage(run, stage, chunk)
    except Exception as exc:
        value = {"schema_version": rt.SCHEMA, "kind": "sequential_failed_stage", "manifest_sha256": run.sha, "stage": stage, "chunk_index": chunk, **saved_identity, "status": "failed", "exception_type": type(exc).__name__, "message": str(exc), "resource_observations": run.resource_observations, "parent_wall_seconds": time.perf_counter() - wall, "parent_cpu_seconds": time.process_time() - cpu, "worker_cpu_included": False, "unknown_worker_cost_is_zero": False, "automatic_retry_permitted": False}
        path = Path(identity["stage_claim_record"]["path"]).relative_to(Path(LOG)).as_posix()
        try:
            artifacts.publish_json(run.logs, path.removesuffix(".json") + "_failure.json", value, policy=run.publication_policy)
        except Exception:
            # The supervisor records failure/unknown even when the diagnostic
            # itself cannot fit or the filesystem refuses it. Never retry.
            pass
        raise


