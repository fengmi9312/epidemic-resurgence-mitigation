"""Repeat the frozen critical-threshold review for 28 newly selected v6 cases."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
import gzip
import json
import math
from pathlib import Path

if __package__:
    from . import free_screening_susceptible_critical_review as prior
else:
    import free_screening_susceptible_critical_review as prior


OWNER = Path("free_screening_susceptible_ensemble/critical_review_v2")
LOG = prior.ROOT / "logs" / OWNER
OUTPUT = prior.ROOT / "outputs" / OWNER
EXECUTION = LOG / "execution_manifest.json"
TARGETS = OUTPUT / "targets.json"
CELLS = OUTPUT / "cells_validation.json"
AUDIT = OUTPUT / "audit.csv.gz"
RESULTS = OUTPUT / "results.csv.gz"
VALIDATION = OUTPUT / "validation.json"
PRIOR_FILES = (prior.TARGETS, prior.CELLS, prior.AUDIT, prior.RESULTS, prior.VALIDATION)
PRIOR_TOTAL = prior.TARGET_TOTAL
NEW_TOTAL = 28
TOTAL = PRIOR_TOTAL + NEW_TOTAL
CUTS = {"cumulative_infections": (0.1, 85), "deaths": (1.0, 70)}
NEW_COUNTS = {"cumulative_infections": 12, "deaths": 16}
INITIAL_FIELDS = ("initial_infections", "initial_deaths", "initial_reff")
coordinate = prior.coordinate
read_json = prior.original.read_json
record = prior.record
checked = prior.checked


@dataclass(frozen=True)
class ReviewInputs:
    plan: dict
    results: dict
    audit: dict


def output_path(path):
    resolved = checked(path)
    if not resolved.is_relative_to(OUTPUT):
        raise ValueError(f"extension write is outside its owner: {path}")
    return resolved


def publish_json(path, data):
    path = output_path(path)
    if path.exists():
        if read_json(path) != data:
            raise ValueError(f"extension JSON already exists with different contents: {path}")
        return
    prior.directory(output_path(path.parent))
    output_path(path.with_suffix(path.suffix + ".tmp"))
    prior.write_json_atomic(output_path(path), data)


def publish_table(path, rows):
    data = prior.csv_bytes(rows)
    path = output_path(path)
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"extension table already exists with different contents: {path}")
        return
    pending = output_path(path.with_suffix(path.suffix + ".tmp"))
    with pending.open("xb") as stream:
        stream.write(data)
    output_path(pending).replace(output_path(path))


def read_table(path):
    with gzip.open(checked(path), "rt", encoding="utf-8", newline="") as stream:
        records = list(csv.DictReader(stream))
    indexed = {coordinate(row): row for row in records}
    if len(indexed) != len(records):
        raise ValueError(f"duplicate case in {path}")
    return indexed


def frozen_standard(execution):
    previous = read_json(prior.EXECUTION)
    previous_files = {item["path"]: item for item in previous["runtime_files"]}
    original_files = {item["path"]: item for item in previous["baseline_files"]}
    pins = {item["path"]: item for item in execution["baseline_files"]}
    if (execution["schema_version"], execution["owner"], execution["target_count"], execution["new_target_count"]) != (
        1, OWNER.as_posix(), TOTAL, NEW_TOTAL
    ):
        raise ValueError("execution manifest does not describe the threshold extension")
    prior_manifest = record(prior.EXECUTION)
    sources = (*previous_files.values(), *original_files.values(), prior_manifest)
    if any(pins.get(item["path"]) != item for item in sources):
        raise ValueError("extension does not pin the accepted original and first-review runtimes")
    modules = (prior, prior.search, prior.original)
    baseline_experiments = prior.ROOT / "logs/free_screening_susceptible_ensemble/v1/runtime/experiments"
    baseline_runner = baseline_experiments / "free_screening_susceptible_ensemble.py"
    if not baseline_runner.is_file():
        baseline_runner = baseline_experiments / baseline_runner.stem / baseline_runner.name
    expected = (
        prior.LOG / "runtime" / "free_screening_susceptible_critical_review.py",
        prior.LOG / "runtime" / "free_screening_susceptible_critical_search.py",
        baseline_runner,
    )
    for module, path in zip(modules, expected, strict=True):
        source = record(Path(module.__file__).resolve())
        if Path(module.__file__).resolve() != checked(path) or pins.get(source["path"]) != source:
            raise ValueError(f"extension must use the exact frozen module: {module.__name__}")
    return {"prior_execution_manifest_sha256": prior_manifest["sha256"],
            "search_sha256": record(expected[1])["sha256"], "replay_ctol": list(prior.REPLAY_TOL)}


def select_new_targets(original_rows, old_targets):
    counts = dict.fromkeys(CUTS, 0)
    new_counts = dict.fromkeys(CUTS, 0)
    eligible_old = set()
    targets = []
    for (objective, r0, sample_id), row in sorted(original_rows.items()):
        field, scale, _, _ = prior.CUTS[objective]
        cut, _ = CUTS[objective]
        scores = sorted(score for score in json.loads(row["run_best_scores"]) if score is not None)
        if len(scores) < 2 or scale * (scores[1] - scores[0]) <= cut:
            continue
        if row["search_agreement"] != "False" or not math.isclose(scores[0], float(row[field]), rel_tol=0, abs_tol=1e-11):
            raise ValueError("restart gap does not match the original accepted objective")
        counts[objective] += 1
        if (objective, r0, sample_id) in old_targets:
            eligible_old.add((objective, r0, sample_id))
            continue
        new_counts[objective] += 1
        targets.append({"objective": objective, "r0": r0, "sample_id": sample_id,
                        "restart_gap_chart_units": scale * (scores[1] - scores[0]),
                        "archive_objective": float(row[field]),
                        "incumbent_rates": [float(row[name]) for name in prior.original.SCREENING_FIELDS]})
    if eligible_old != old_targets or counts != {obj: cut[1] for obj, cut in CUTS.items()} or new_counts != NEW_COUNTS:
        raise ValueError(f"unexpected expanded threshold selection: total={counts}, additional={new_counts}")
    return targets


def check_preservation(original_rows, reviewed, audit):
    if original_rows.keys() != reviewed.keys() or not audit.keys() <= original_rows.keys():
        raise ValueError("review changed the accepted ensemble coordinates")
    for key, original in original_rows.items():
        candidate = reviewed[key]
        if any(candidate[name] != original[name] for name in INITIAL_FIELDS):
            raise ValueError(f"review changed the initial state: {key}")
        item = audit.get(key)
        if item is None or item["updated"] in ("False", False):
            if candidate != original:
                raise ValueError(f"review modified a case without accepted improvement: {key}")
            continue
        field = prior.CUTS[key[0]][0]
        if (item["updated"] not in ("True", True)
                or float(candidate[field]) != float(item["strict_selected_objective"])
                or float(original[field]) != float(item["archive_objective"])
                or float(candidate[field]) >= float(original[field])):
            raise ValueError(f"review update differs from the accepted strict objective: {key}")


def read_inputs():
    execution = read_json(EXECUTION)
    standard = frozen_standard(execution)
    baseline, _, original_rows, prior_digest = prior.archive()
    prior_review = {path.name: record(path) for path in PRIOR_FILES}
    pins = {item["path"]: item for item in execution["baseline_files"]}
    if any(pins.get(item["path"]) != item for item in (*baseline.values(), *prior_review.values())):
        raise ValueError("accepted original or first-review files are not pinned")
    gate = read_json(prior.VALIDATION)
    cells = read_json(prior.CELLS)
    targets = read_json(prior.TARGETS)
    target_digest = prior_review[prior.TARGETS.name]["sha256"]
    for validated in (gate, cells):
        if (validated["status"], validated["error_count"], validated["target_count"], validated["changed_count"],
            validated["execution_manifest_sha256"], validated["targets_sha256"]) != (
            "valid", 0, PRIOR_TOTAL, PRIOR_TOTAL, prior_digest, target_digest
        ):
            raise ValueError("previous 127 cases do not have a passing strict review gate")
    if ((targets["status"], targets["target_count"], targets["execution_manifest_sha256"], targets["baseline"])
        != ("complete", PRIOR_TOTAL, prior_digest, baseline) or targets["targets"] != prior.selected_targets(original_rows)
            or gate["baseline"] != baseline or gate["rows"] != prior.ROW_TOTAL
            or gate["files"] != {key: value for key, value in prior_review.items() if key != prior.VALIDATION.name}):
        raise ValueError("previous review does not bind to the exact archived values and targets")
    old_targets = {coordinate(item) for item in targets["targets"]}
    audit = read_table(prior.AUDIT)
    reviewed = read_table(prior.RESULTS)
    if audit.keys() != old_targets or any(item["updated"] != "True" for item in audit.values()):
        raise ValueError("previous audit does not preserve 127 accepted update decisions")
    check_preservation(original_rows, reviewed, audit)
    plan = {"status": "complete", "execution_manifest_sha256": record(EXECUTION)["sha256"],
            "target_count": NEW_TOTAL, "combined_target_count": TOTAL, "baseline": baseline,
            "prior_review": prior_review, "review_standard": standard,
            "targets": select_new_targets(original_rows, old_targets)}
    return ReviewInputs(plan, reviewed, audit)


def preflight():
    inputs = read_inputs()
    publish_json(TARGETS, inputs.plan)
    print("Pinned 28 new cases and 127 accepted decisions from the identical review standard", flush=True)


def targets_for_run():
    plan = read_json(TARGETS)
    if (plan["status"], plan["target_count"], plan["combined_target_count"], plan["execution_manifest_sha256"]) != (
        "complete", NEW_TOTAL, TOTAL, record(EXECUTION)["sha256"]
    ) or plan["review_standard"] != frozen_standard(read_json(EXECUTION)):
        raise ValueError("extension target plan does not match the frozen runtime")
    for files in (plan["baseline"], plan["prior_review"]):
        if any(record(prior.ROOT / item["path"]) != item for item in files.values()):
            raise ValueError("accepted input changed after the extension preflight")
    samples = []
    with checked(prior.original.SAMPLES).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if int(row["sample_id"]) != len(samples):
                raise ValueError("susceptible sample IDs are out of order")
            samples.append({name: float(row[name]) for name in prior.original.SUSCEPTIBLE_FIELDS})
    return plan, samples, record(TARGETS)["sha256"]


def chunk_path(index):
    return OUTPUT / "chunks" / f"chunk_{index:03d}.json"


def checked_chunk(index, chunks, plan, targets_hash):
    path = chunk_path(index)
    chunk = read_json(path)
    targets = plan["targets"][index::chunks]
    if chunk["targets_sha256"] != targets_hash or chunk["chunks"] != chunks or [
        {key: row[key] for key in target} for row, target in zip(chunk["rows"], targets, strict=True)
    ] != targets:
        raise ValueError(f"extension chunk {index} differs from its frozen target list")
    return chunk["rows"], record(path)


def compute(index, chunks, workers):
    plan, samples, targets_hash = targets_for_run()
    path = chunk_path(index)
    if checked(path).exists():
        checked_chunk(index, chunks, plan, targets_hash)
        print(f"Chunk {index} already complete", flush=True)
        return
    tasks = [(target, samples[target["sample_id"]]) for target in plan["targets"][index::chunks]]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        rows = list(pool.map(prior.review_case, tasks))
    publish_json(path, {"targets_sha256": targets_hash, "chunks": chunks, "rows": rows})
    print(f"Checked {len(rows)} new cases in chunk {index}; improved {sum(row['outcome']['updated'] for row in rows)}", flush=True)


def accepted_chunks(chunks):
    plan, samples, targets_hash = targets_for_run()
    rows, facts = [], []
    for index in range(chunks):
        chunk, fact = checked_chunk(index, chunks, plan, targets_hash)
        rows.extend(chunk)
        facts.append(fact)
    return plan, samples, targets_hash, sorted(rows, key=coordinate), facts


def cells_payload(plan, targets_hash, changed, facts):
    return {"status": "valid", "error_count": 0, "target_count": NEW_TOTAL, "changed_count": changed,
            "targets_sha256": targets_hash, "execution_manifest_sha256": plan["execution_manifest_sha256"], "chunks": facts}


def validate_cells(chunks, workers):
    plan, samples, targets_hash, rows, facts = accepted_chunks(chunks)
    tasks = [(row, samples[row["sample_id"]]) for row in rows]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        changed = sum(pool.map(prior.validate_case, tasks))
    publish_json(CELLS, cells_payload(plan, targets_hash, changed, facts))
    print(f"Strictly replayed {len(rows)} new decisions; improved {changed}", flush=True)


def apply_review_rows(inputs, reviewed):
    audit = inputs.audit.copy()
    rows = inputs.results.copy()
    for row in reviewed:
        key = coordinate(row)
        if key in audit:
            raise ValueError(f"extension attempted to replace a prior review decision: {key}")
        field = prior.CUTS[key[0]][0]
        incumbent = rows[key]
        outcome = row["outcome"]
        selected = outcome["selected"]
        if float(incumbent[field]) != row["archive_objective"]:
            raise ValueError(f"extension incumbent differs from frozen original result: {key}")
        if outcome["updated"]:
            if selected[field] >= float(incumbent[field]):
                raise ValueError(f"extension aggregate objective did not decrease: {key}")
            for name in INITIAL_FIELDS:
                if not math.isclose(float(incumbent[name]), selected[name], rel_tol=0, abs_tol=1e-12):
                    raise ValueError(f"extension changed the initial state: {key}")
            rows[key] = {**incumbent, **{name: value for name, value in selected.items() if name not in INITIAL_FIELDS}}
        audit[key] = {"objective": key[0], "r0": key[1], "sample_id": key[2], "updated": outcome["updated"],
                      "restart_gap_chart_units": row["restart_gap_chart_units"], "archive_objective": row["archive_objective"],
                      "strict_old_objective": outcome["incumbent"][field], "strict_selected_objective": selected[field],
                      "final_improvement": outcome["improvement"], "old_reff": outcome["incumbent"]["post_withdrawal_reff"],
                      "new_reff": selected["post_withdrawal_reff"], "old_rates": json.dumps(outcome["incumbent_rates"]),
                      "new_rates": json.dumps(outcome["selected_rates"]), "search": json.dumps(outcome["search"], allow_nan=False)}
    return [audit[key] for key in sorted(audit)], list(rows.values())


def review_tables(chunks):
    plan, _, targets_hash, reviewed, facts = accepted_chunks(chunks)
    cells = read_json(CELLS)
    inputs = read_inputs()
    changed = sum(row["outcome"]["updated"] for row in reviewed)
    if plan != inputs.plan or cells != cells_payload(plan, targets_hash, changed, facts):
        raise ValueError("extension target plan or strict replay gate differs")
    audit, rows = apply_review_rows(inputs, reviewed)
    return plan, targets_hash, cells, audit, rows


def aggregate(chunks):
    _, _, _, audit, rows = review_tables(chunks)
    publish_table(AUDIT, audit)
    publish_table(RESULTS, rows)


def validate_aggregate(chunks):
    plan, targets_hash, cells, audit, rows = review_tables(chunks)
    if checked(AUDIT).read_bytes() != prior.csv_bytes(audit) or checked(RESULTS).read_bytes() != prior.csv_bytes(rows):
        raise ValueError("extension aggregates differ from the validated decisions")
    publish_json(VALIDATION, {"status": "valid", "error_count": 0, "rows": len(rows), "target_count": len(audit),
                              "new_target_count": NEW_TOTAL, "prior_changed_count": PRIOR_TOTAL,
                              "new_changed_count": cells["changed_count"], "changed_count": PRIOR_TOTAL + cells["changed_count"],
                              "execution_manifest_sha256": plan["execution_manifest_sha256"],
                              "targets_sha256": targets_hash, "baseline": plan["baseline"], "prior_review": plan["prior_review"],
                              "files": {path.name: record(path) for path in (TARGETS, CELLS, AUDIT, RESULTS)}})
    print(f"Validated {len(audit)} reviews and {len(rows)} rows; {cells['changed_count']} new improvements", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"))
    parser.add_argument("--task-index", type=int)
    parser.add_argument("--chunks", type=int, required=True)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    if not 1 <= args.chunks <= NEW_TOTAL or args.workers < 1:
        parser.error("invalid chunk or worker count")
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
