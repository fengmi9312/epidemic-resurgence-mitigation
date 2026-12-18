"""Freeze a bounded joint-restart coordinate plan from saved metadata only."""
from __future__ import annotations

import argparse
import base64
import gzip
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = "outputs/joint_vaccination_transition/v3_refinement"
LOG = "logs/joint_vaccination_transition/v3_refinement"
SNAPSHOT = "logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json"
SNAPSHOT_SHA256 = "0e7562af1ec7ad44ccf446f3294e2d5770553db72e52c33b67a0a712f48903f1"
MANIFEST_SHA256 = "a030652cc616db8d27373fc4e761e7e25a2bd3411d694066f5b31df4762db0fd"
PLAN = "config/experiments/joint_vaccination_transition_v4_targeted.plan_v2.json"
MISSING = (0, 3, 6)
REGIONS = {12: ((10, 100, 12, 25),), 16: ((45, 80, 15, 50),)}


def owned(relative):
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT) or path.relative_to(ROOT).parts[0] in {"AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp", ".git"}:
        raise ValueError("targeted plan path escapes its repository owner")
    return path


def record(path):
    raw = path.read_bytes()
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def verified_bytes(path, pin):
    raw = path.read_bytes()
    if len(raw) != pin["bytes"] or hashlib.sha256(raw).hexdigest() != pin["sha256"]:
        raise ValueError("saved metadata differs from its pinned bytes")
    return raw


def row_runs(coordinates):
    runs = []
    for x, budget in sorted(coordinates):
        if runs and runs[-1][0] == x and runs[-1][2] + 1 == budget:
            runs[-1][2] = budget
        else:
            runs.append([x, budget, budget])
    return runs


def select_coordinates(receipt, chunk_index):
    """Flag saved policy jumps and requested bands, with one orthogonal halo."""
    if receipt.get("chunk_index") != chunk_index or receipt.get("manifest_sha256") != MANIFEST_SHA256 or receipt.get("cell_count") != 10201 or receipt.get("row_count") != 101:
        raise ValueError("wrong historical chunk identity")
    audit = receipt["local_audit"]
    lookup = {}
    for cell in audit["cells"]:
        x, b = cell["row_index"], cell["budget_column"]
        if type(x) is not int or type(b) is not int or not 0 <= x <= 100 or not 0 <= b <= 100 or (x, b) in lookup:
            raise ValueError("invalid or duplicated saved audit coordinate")
        if cell.get("total_index") != x or cell.get("budget_index") != b:
            raise ValueError("saved audit coordinate aliases disagree")
        jump, gap = cell["policy_jump"], cell["scaled_gap"]
        if not math.isfinite(jump) or jump < 0 or not math.isfinite(gap) or not 0 <= gap <= 1e-6 or cell.get("evaluation_failure_count") != 0:
            raise ValueError("saved successful audit is invalid")
        if cell["local_starts_attempted"] != cell["local_expected_starts"]:
            raise ValueError("saved audit omitted required starts")
        lookup[x, b] = cell
    if len(lookup) != audit["coverage_count"] or audit.get("evaluation_failure_count") != 0:
        raise ValueError("saved successful audit coverage differs")
    jumps = {xy for xy, cell in lookup.items() if cell["policy_jump"] >= 0.2}
    explicit = {xy for xy in lookup if any(x0 <= xy[0] <= x1 and b0 <= xy[1] <= b1 for x0, x1, b0, b1 in REGIONS.get(chunk_index, ()))}
    core = jumps | explicit
    selected = {xy for x, b in core for xy in ((x, b), (x - 1, b), (x + 1, b), (x, b - 1), (x, b + 1)) if xy in lookup}
    return sorted(selected), {"numeric_cell_count": len(lookup), "jump_core_count": len(jumps), "explicit_region_count": len(explicit), "union_core_count": len(core), "selected_count": len(selected)}


def build_plan():
    snapshot_path = owned(SNAPSHOT)
    raw = snapshot_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SNAPSHOT_SHA256:
        raise ValueError("historical partial snapshot identity changed")
    snapshot = json.loads(raw)
    if snapshot["manifest_sha256"] != MANIFEST_SHA256 or snapshot["full_scientific_acceptance"] is not False:
        raise ValueError("historical partial snapshot scope changed")
    inventory = {item["path"]: item for item in snapshot["files"]}
    source_root = owned(snapshot["data_root"])
    prepared_raw = verified_bytes(source_root / "provenance/prepared.json.gz", inventory["provenance/prepared.json.gz"])
    sources = json.loads(gzip.decompress(prepared_raw))["rows"]
    if len(sources) != 3636 or {(s["chunk_index"], s["total_index"]) for s in sources} != {(c, x) for c in range(36) for x in range(101)}:
        raise ValueError("prepared source coordinates are not the complete frozen grid")
    receipts, witnesses, jobs = {}, {}, {}
    for chunk in snapshot["selected_chunks"]:
        i = chunk["chunk_index"]
        if i in MISSING or i in (9, 15) or chunk["state"] != "COMPLETED" or chunk["exit_code"] != "0:0" or chunk["job_id"] != f"38483358_{i}":
            raise ValueError("partial snapshot does not identify a successful original chunk")
        relative = f"receipts/chunk_{i:02d}.json"
        receipts[i] = json.loads(verified_bytes(source_root / relative, inventory[relative]))
        witnesses[i] = {"path": f"{LOG}/chunks/chunk_{i:02d}.json", "sha256": inventory[relative]["sha256"], "bytes": inventory[relative]["bytes"]}
        jobs[i] = chunk["job_id"]
    bundle_records = []
    for i in (9, 15):
        path = owned(f"{LOG}/continuations/c1/completion_38489090_{i}_evidence_bundle.json")
        bundle = json.loads(path.read_bytes())
        relative = f"{LOG}/chunks/chunk_{i:02d}.json"
        item = bundle["documents"][relative]
        raw = base64.b64decode(item["base64"], validate=True)
        if len(raw) != item["bytes"] or hashlib.sha256(raw).hexdigest() != item["sha256"]:
            raise ValueError("saved replacement receipt bytes differ")
        wrapper = bundle["documents"][f"{LOG}/continuations/c1/compute_{i:02d}.json"]
        wrapper_raw = base64.b64decode(wrapper["base64"], validate=True)
        if len(wrapper_raw) != wrapper["bytes"] or hashlib.sha256(wrapper_raw).hexdigest() != wrapper["sha256"]:
            raise ValueError("saved replacement wrapper bytes differ")
        completion = json.loads(wrapper_raw)
        if completion["logical_job_id"] != f"38489090_{i}" or completion.get("error_count") != 0:
            raise ValueError("saved replacement completion identity differs")
        matching = [line.split("|") for line in bundle["sacct"].splitlines() if line.split("|")[0] == f"38489090_{i}"]
        if len(matching) != 1 or matching[0][2:4] != ["COMPLETED", "0:0"]:
            raise ValueError("saved replacement accounting is not successful")
        receipts[i], jobs[i] = json.loads(raw), f"38489090_{i}"
        witnesses[i] = {"path": relative, "sha256": item["sha256"], "bytes": item["bytes"]}
        bundle_records.append(record(path))
    if set(receipts) != set(range(36)) - set(MISSING):
        raise ValueError("successful old mapping is not exactly 33 chunks")
    chunks = []
    for i in range(36):
        rows = sorted((s for s in sources if s["chunk_index"] == i), key=lambda s: s["total_index"])
        identity = {k: rows[0][k] for k in ("profile", "r0", "objective")}
        if any(any(s[k] != v for k, v in identity.items()) for s in rows):
            raise ValueError("chunk contains multiple scientific combinations")
        if i in MISSING:
            coords, counts = [], {"selected_count": 0, "numeric_cell_count": sum(s["vmin"] is None or b / 100 + 1e-12 < s["vmin"] for s in rows for b in range(101))}
            mode = "restart_numeric"
        else:
            coords, counts = select_coordinates(receipts[i], i)
            mode = "targeted" if coords else "reuse"
        chunks.append({"chunk_index": i, **identity, "mode": mode, "source_job_id": jobs.get(i), "source_receipt": witnesses.get(i), "selected_coordinates": [list(c) for c in coords], "row_runs": row_runs(coords), **counts})
    return {"schema_version": "1.0", "study": "joint_vaccination_transition", "version": "v4_targeted", "status": "frozen_metadata_plan_not_execution", "base_manifest_sha256": MANIFEST_SHA256,
            "source_config": "config/experiments/joint_vaccination_transition_v3_refinement.json", "source_output_root": BASE, "source_log_root": LOG,
            "historical_snapshot": record(snapshot_path), "replacement_evidence": bundle_records,
            "prepared_record": {"path": BASE + "/prepared.json.gz", "sha256": hashlib.sha256(prepared_raw).hexdigest(), "bytes": len(prepared_raw)},
            "missing_chunks": list(MISSING), "criteria": {"policy_jump_threshold": 0.2, "comparison": ">=", "halo": "one orthogonal grid step, numerical cells only", "explicit_regions": {str(i): [list(r) for r in regions] for i, regions in REGIONS.items()}, "donor_distances": [1, 2, 4, 8], "donor_directions": "orthogonal", "mask_implies_scientific_error": False},
            "chunks": chunks, "targeted_cell_count": sum(c["selected_count"] for c in chunks), "restart_numeric_cell_count_from_frozen_vmin": sum(c["numeric_cell_count"] for c in chunks if c["mode"] == "restart_numeric"),
            "completed_chunks_preserved": 33, "full_grid_cell_count": 367236, "new_numerical_execution_performed": False,
            "cost_note": "Saved policy-jump metadata defines scope, not runtime. Selected-cell elapsed times are not stored in these compact receipts; prior cumulative chunk times are not new-work estimates. Strict validation, preparation, I/O and all attempts must be accounted separately."}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=PLAN)
    args = parser.parse_args(argv)
    destination = owned(args.output)
    if destination.parent != ROOT / "config/experiments" or destination.suffix != ".json":
        raise ValueError("freeze plans only under config/experiments")
    result = build_plan()
    payload = (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    with destination.open("xb") as stream:
        stream.write(payload)
    print(json.dumps({"plan": record(destination), "targeted_cell_count": result["targeted_cell_count"], "restart_numeric_cell_count": result["restart_numeric_cell_count_from_frozen_vmin"], "numerical_execution_performed": False}))


if __name__ == "__main__":
    main()
