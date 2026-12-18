"""Review the 317 large restart differences in the v6 lower-bound ensemble."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
import math
import os
from pathlib import Path

if __package__:
    from . import free_screening_susceptible_critical_review as prior
else:
    import free_screening_susceptible_critical_review as prior
from experiments.closure_equal_settings.workflow import checked, directory, record


OWNER = Path("free_screening_susceptible_ensemble/lower_bound_review_v1")
ROOT = prior.ROOT
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
BASE = ROOT / "outputs" / OWNER.parent / "lower_bound_v1"
BASE_FILES = ("samples.csv", "manifest.json", "cells_validation.json", "results.csv.gz", "validation.json")
EXECUTION = LOG / "execution_manifest.json"
TARGETS = OUTPUT / "targets.json"
CELLS = OUTPUT / "cells_validation.json"
AUDIT = OUTPUT / "audit.csv.gz"
RESULTS = OUTPUT / "results.csv.gz"
VALIDATION = OUTPUT / "validation.json"
CUTS = {"cumulative_infections": ("final_infections", 100, 0.1, 200), "deaths": ("final_deaths", 100_000, 1.0, 117)}
TARGET_COUNT = sum(case[-1] for case in CUTS.values())
ROW_COUNT = prior.ROW_TOTAL


def publish(path, data):
    path = checked(path)
    if not path.is_relative_to(OUTPUT):
        raise ValueError(f"review artifact is outside its owner: {path}")
    if path.exists():
        if path.read_bytes() != data:
            raise FileExistsError(f"review artifact already exists with different contents: {path}")
        return
    directory(path.parent)
    pending = checked(path.with_suffix(path.suffix + ".tmp"))
    with pending.open("xb") as stream:
        stream.write(data)
    checked(pending).replace(checked(path))


def publish_json(path, data):
    publish(path, (json.dumps(data, indent=2, allow_nan=False) + "\n").encode())


def execution_identity():
    return record(EXECUTION)["sha256"]


def baseline_files():
    receipt = prior.original.read_json(EXECUTION)
    pins = {item["path"]: item for item in receipt["baseline_files"]}
    files = {name: record(BASE / name) for name in BASE_FILES}
    if receipt["target_count"] != TARGET_COUNT or any(pins.get(item["path"]) != item for item in files.values()):
        raise ValueError("accepted lower-bound input hashes differ from the frozen execution manifest")
    return files


def expected_coordinates():
    return [(objective, r0, sample) for objective, r0 in prior.original.TASKS for sample in range(prior.original.SAMPLE_COUNT)]


def read_samples():
    with checked(BASE / "samples.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [prior.coordinate(row) for row in rows] != expected_coordinates():
        raise ValueError("invalid objective/R0/sample roster in the archived initial states")
    return {prior.coordinate(row): {field: float(row[field]) for field in prior.original.SUSCEPTIBLE_FIELDS} for row in rows}


def archive():
    baseline = baseline_files()
    gate = prior.original.read_json(BASE / "validation.json")
    if (gate["status"], gate["error_count"], gate["rows"]) != ("valid", 0, ROW_COUNT) or gate["files"] != {
        name: baseline[name] for name in BASE_FILES[:-1]
    }:
        raise ValueError("original scientific gate disagrees with the accepted lower-bound files")
    with gzip.open(checked(BASE / "results.csv.gz"), "rt", encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [prior.coordinate(row) for row in rows] != expected_coordinates():
        raise ValueError("invalid objective/R0/sample roster in the archived lower-bound results")
    return baseline, {prior.coordinate(row): row for row in rows}


def selected_targets(rows):
    targets = []
    counts = Counter()
    for (objective, r0, sample_id), row in sorted(rows.items()):
        field, scale, cut, _ = CUTS[objective]
        scores = sorted(score for score in json.loads(row["run_best_scores"]) if score is not None)
        if len(scores) < 2 or scale * (scores[1] - scores[0]) <= cut:
            continue
        old = float(row[field])
        if row["search_agreement"] != "False" or not math.isclose(scores[0], old, rel_tol=0, abs_tol=1e-11):
            raise ValueError(f"restart gap does not match the accepted incumbent: {(objective, r0, sample_id)}")
        targets.append({"objective": objective, "r0": r0, "sample_id": sample_id,
                        "restart_gap_chart_units": scale * (scores[1] - scores[0]), "archive_objective": old,
                        "incumbent_rates": [float(row[field]) for field in prior.original.SCREENING_FIELDS]})
        counts[objective] += 1
    if counts != {objective: case[-1] for objective, case in CUTS.items()}:
        raise ValueError(f"restart gap thresholds do not recover the exact 200 + 117 cases: {counts}")
    return targets


def preflight():
    baseline, rows = archive()
    targets = selected_targets(rows)
    read_samples()
    publish_json(TARGETS, {"status": "complete", "target_count": len(targets), "baseline": baseline,
                            "execution_manifest_sha256": execution_identity(), "targets": targets})
    print(f"Pinned {len(targets)} lower-bound review targets.", flush=True)


def targets_for_run():
    plan = prior.original.read_json(TARGETS)
    if (plan["status"], plan["target_count"], plan["execution_manifest_sha256"]) != ("complete", TARGET_COUNT, execution_identity()):
        raise ValueError("target plan does not match the frozen run")
    if plan["baseline"] != baseline_files() or len(plan["targets"]) != TARGET_COUNT:
        raise ValueError("accepted lower-bound files or review roster changed")
    return plan, record(TARGETS)["sha256"]


def chunk_path(index):
    return OUTPUT / "chunks" / f"chunk_{index:03d}.json"


def checked_chunk(index, chunks, targets, targets_hash):
    path = chunk_path(index)
    payload = prior.original.read_json(path)
    matches = [{key: row[key] for key in target} for row, target in zip(payload["rows"], targets, strict=True)]
    if (payload["targets_sha256"], payload["chunks"], matches) != (targets_hash, chunks, targets):
        raise ValueError(f"review chunk does not match its exact coordinates: {index}")
    return payload["rows"], record(path)


def compute(index, chunks, workers):
    plan, targets_hash = targets_for_run()
    targets = plan["targets"][index::chunks]
    if checked(chunk_path(index)).exists():
        checked_chunk(index, chunks, targets, targets_hash)
        return
    samples = read_samples()
    tasks = [(target, samples[prior.coordinate(target)]) for target in targets]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        rows = list(pool.map(prior.review_case, tasks))
    publish_json(chunk_path(index), {"targets_sha256": targets_hash, "chunks": chunks, "rows": rows})
    print(f"Checked {len(rows)} cases in chunk {index}, improved {sum(row['outcome']['updated'] for row in rows)}.", flush=True)


def accepted_chunks(chunks):
    plan, targets_hash = targets_for_run()
    rows = []
    facts = []
    for index in range(chunks):
        shard, info = checked_chunk(index, chunks, plan["targets"][index::chunks], targets_hash)
        rows.extend(shard)
        facts.append(info)
    return plan, targets_hash, sorted(rows, key=prior.coordinate), facts


def cells_payload(plan, targets_hash, rows, facts, changed):
    return {"status": "valid", "error_count": 0, "target_count": len(rows), "changed_count": changed,
            "targets_sha256": targets_hash, "execution_manifest_sha256": plan["execution_manifest_sha256"], "chunks": facts}


def validate_cells(chunks, workers):
    plan, targets_hash, rows, facts = accepted_chunks(chunks)
    samples = read_samples()
    tasks = [(row, samples[prior.coordinate(row)]) for row in rows]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        changed = sum(pool.map(prior.validate_case, tasks))
    publish_json(CELLS, cells_payload(plan, targets_hash, rows, facts, changed))
    print(f"Strictly replayed all {len(rows)} decisions. Improved {changed}.", flush=True)


def review_tables(chunks):
    plan, targets_hash, decisions, facts = accepted_chunks(chunks)
    changed = sum(row["outcome"]["updated"] for row in decisions)
    cells = prior.original.read_json(CELLS)
    baseline, rows = archive()
    if cells != cells_payload(plan, targets_hash, decisions, facts, changed) or plan["targets"] != selected_targets(rows):
        raise ValueError("strict replay gate or review roster differs")
    audit = []
    for decision in decisions:
        key = prior.coordinate(decision)
        field = CUTS[key[0]][0]
        incumbent = rows[key]
        outcome = decision["outcome"]
        selected = outcome["selected"]
        if outcome["updated"]:
            if selected[field] >= float(incumbent[field]):
                raise ValueError(f"accepted update does not improve the archived objective: {key}")
            for name, value in selected.items():
                if name in ("initial_infections", "initial_deaths", "initial_reff"):
                    if not math.isclose(float(incumbent[name]), value, rel_tol=0, abs_tol=1e-12):
                        raise ValueError(f"review changed the archived initial state: {key}")
                elif name in incumbent:
                    incumbent[name] = value
                else:
                    raise ValueError(f"review introduces an unknown result field: {name}")
        audit.append({"objective": key[0], "r0": key[1], "sample_id": key[2], "updated": outcome["updated"],
                      "restart_gap_chart_units": decision["restart_gap_chart_units"], "archive_objective": decision["archive_objective"],
                      "strict_old_objective": outcome["incumbent"][field], "strict_selected_objective": selected[field],
                      "final_improvement": outcome["improvement"], "old_reff": outcome["incumbent"]["post_withdrawal_reff"],
                      "new_reff": selected["post_withdrawal_reff"], "old_rates": json.dumps(outcome["incumbent_rates"]),
                      "new_rates": json.dumps(outcome["selected_rates"]), "search": json.dumps(outcome["search"], allow_nan=False)})
    return baseline, cells, audit, list(rows.values())


def aggregate(chunks):
    _, _, audit, rows = review_tables(chunks)
    publish(AUDIT, prior.csv_bytes(audit))
    publish(RESULTS, prior.csv_bytes(rows))


def validate_aggregate(chunks):
    baseline, cells, audit, rows = review_tables(chunks)
    if checked(AUDIT).read_bytes() != prior.csv_bytes(audit) or checked(RESULTS).read_bytes() != prior.csv_bytes(rows):
        raise ValueError("review aggregates differ from validated decisions")
    publish_json(VALIDATION, {"status": "valid", "error_count": 0, "rows": len(rows), "target_count": len(audit),
                              "changed_count": cells["changed_count"], "baseline": baseline,
                              "execution_manifest_sha256": cells["execution_manifest_sha256"],
                              "targets_sha256": cells["targets_sha256"],
                              "files": {path.name: record(path) for path in (TARGETS, CELLS, AUDIT, RESULTS)}})
    print(f"Validated {len(rows)} rows with {cells['changed_count']} accepted updates.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"))
    parser.add_argument("--chunks", type=int, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--task-index", type=int)
    args = parser.parse_args()
    if not 1 <= args.chunks <= TARGET_COUNT or args.workers < 1:
        parser.error("invalid chunk count or worker count")
    if os.environ.get("SUSCEPTIBLE_LOWER_BOUND_REVIEW_EXECUTION_SHA256") != execution_identity():
        raise ValueError("worker is not bound to the verified execution manifest")
    if args.stage == "preflight":
        preflight()
    elif args.stage == "compute":
        if args.task_index is None or not 0 <= args.task_index < args.chunks:
            parser.error("compute requires a valid task index")
        compute(args.task_index, args.chunks, args.workers)
    elif args.stage == "validate-cells":
        validate_cells(args.chunks, args.workers)
    elif args.stage == "aggregate":
        aggregate(args.chunks)
    else:
        validate_aggregate(args.chunks)


if __name__ == "__main__":
    main()
