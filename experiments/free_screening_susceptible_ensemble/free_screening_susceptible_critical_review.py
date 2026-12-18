"""Review the 127 large v6 search disagreements and publish a separate ensemble."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import gzip
import io
import json
import math
from pathlib import Path

import numpy as np

from experiments.closure_equal_settings.workflow import checked, directory, record
from experiments import free_screening_susceptible_ensemble as original
if hasattr(original, "__path__"):
    from experiments.free_screening_susceptible_ensemble import free_screening_susceptible_ensemble as original

from experiments.free_screening_dynamics.run import write_json_atomic
if __package__:
    from . import free_screening_susceptible_critical_search as search
else:
    import free_screening_susceptible_critical_search as search


OWNER = Path("free_screening_susceptible_ensemble/critical_review_v1")
ROOT = original.ARTIFACT_ROOT
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
EXECUTION = LOG / "execution_manifest.json"
TARGETS = OUTPUT / "targets.json"
CELLS = OUTPUT / "cells_validation.json"
AUDIT = OUTPUT / "audit.csv.gz"
RESULTS = OUTPUT / "results.csv.gz"
VALIDATION = OUTPUT / "validation.json"
BASELINE = (original.SAMPLES, original.MANIFEST, original.CELL_VALIDATION, original.RESULTS, original.VALIDATION)
TARGET_TOTAL = 127
ROW_TOTAL = len(original.TASKS) * original.SAMPLE_COUNT
CUTS = {"cumulative_infections": ("final_infections", 100, 1.0, 73), "deaths": ("final_deaths", 100_000, 10.0, 54)}
REPLAY_TOL = (search.STRICT_CTOL, search.AUDIT_CTOL)


def output_path(path):
    resolved = checked(path)
    if not resolved.is_relative_to(OUTPUT):
        raise ValueError(f"review write is outside its owner: {path}")
    return resolved


def publish_json(path, data):
    if output_path(path).exists():
        if original.read_json(path) != data:
            raise ValueError(f"review artifact already exists with different contents: {path}")
        return
    directory(output_path(path.parent))
    output_path(path.with_suffix(path.suffix + ".tmp"))
    write_json_atomic(output_path(path), data)


def csv_bytes(rows):
    buffer = io.BytesIO()
    with ExitStack() as stack:
        gzip_stream = stack.enter_context(gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0))
        stream = stack.enter_context(io.TextIOWrapper(gzip_stream, encoding="utf-8", newline=""))
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return buffer.getvalue()


def publish_table(path, rows):
    data = csv_bytes(rows)
    if output_path(path).exists():
        if path.read_bytes() != data:
            raise ValueError(f"review table already exists with different contents: {path}")
        return
    pending = output_path(path.with_suffix(path.suffix + ".tmp"))
    with pending.open("xb") as stream:
        stream.write(data)
    output_path(pending).replace(output_path(path))


def coordinate(row):
    return (row["objective"], int(row["r0"]), int(row["sample_id"]))


def archive():
    execution = original.read_json(EXECUTION)
    files = {item["path"]: item for item in execution["baseline_files"]}
    baseline = {path.name: record(path) for path in BASELINE}
    if any(files.get(item["path"]) != item for item in baseline.values()):
        raise ValueError("v1 input hashes differ from the frozen execution manifest")
    validation = original.read_json(original.VALIDATION)
    if (validation["status"], validation["error_count"], validation["rows"]) != ("valid", 0, ROW_TOTAL) or validation["files"] != {
        key: value for key, value in baseline.items() if key != "validation.json"
    }:
        raise ValueError("v1 scientific gate does not match the accepted archive")
    _, samples, _ = original.inputs()
    with gzip.open(checked(original.RESULTS), "rt", encoding="utf-8", newline="") as stream:
        table = list(csv.DictReader(stream))
    rows = {coordinate(row): row for row in table}
    expected = {(objective, r0, sample) for objective, r0 in original.TASKS for sample in range(original.SAMPLE_COUNT)}
    if len(table) != ROW_TOTAL or rows.keys() != expected:
        raise ValueError("v1 table coordinates differ from the accepted ensemble")
    return baseline, samples, rows, record(EXECUTION)["sha256"]


def selected_targets(rows):
    targets = []
    counts = dict.fromkeys(CUTS, 0)
    for (objective, r0, sample_id), row in sorted(rows.items()):
        field, scale, cut, _ = CUTS[objective]
        scores = sorted(score for score in json.loads(row["run_best_scores"]) if score is not None)
        if len(scores) < 2 or scale * (scores[1] - scores[0]) <= cut:
            continue
        if row["search_agreement"] != "False" or not math.isclose(scores[0], float(row[field]), rel_tol=0, abs_tol=1e-11):
            raise ValueError("large restart gap does not match the v1 accepted objective")
        counts[objective] += 1
        targets.append({"objective": objective, "r0": r0, "sample_id": sample_id, "restart_gap_chart_units": scale * (scores[1] - scores[0]),
                        "archive_objective": float(row[field]), "incumbent_rates": [float(row[f]) for f in original.SCREENING_FIELDS]})
    if counts != {obj: fields[3] for obj, fields in CUTS.items()} or len(targets) != TARGET_TOTAL:
        raise ValueError(f"expected precisely 73 cumulative infection and 54 death cases: {counts}")
    return targets


def preflight():
    baseline, _, rows, digest = archive()
    targets = selected_targets(rows)
    publish_json(TARGETS, {"status": "complete", "execution_manifest_sha256": digest, "baseline": baseline, "target_count": len(targets), "targets": targets})
    print("Pinned 73 cumulative-infection and 54 death cases from the verified v1 archive", flush=True)


def targets_for_run():
    plan = original.read_json(TARGETS)
    if (plan["status"], plan["target_count"], plan["execution_manifest_sha256"]) != ("complete", TARGET_TOTAL, record(EXECUTION)["sha256"]):
        raise ValueError("review target plan does not match the execution manifest")
    if any(record(path) != plan["baseline"][path.name] for path in BASELINE):
        raise ValueError("accepted original assets changed after target selection")
    samples = []
    with checked(original.SAMPLES).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if int(row["sample_id"]) != len(samples):
                raise ValueError("susceptible sample IDs are out of order")
            samples.append({key: float(row[key]) for key in original.SUSCEPTIBLE_FIELDS})
    return plan, samples, record(TARGETS)["sha256"]


def context_for_case(target, sample):
    settings = original.load_settings(original.V6_CONFIG_PATH)
    context = original.sample_context(original.build_experiment_context(settings, target["r0"]), sample)
    return settings, context


def review_case(task):
    target, sample = task
    settings, context = context_for_case(target, sample)
    outcome = search.review_policy(context, settings, target["objective"], target["sample_id"], target["incumbent_rates"], target["archive_objective"])
    return {**target, "outcome": outcome}


def chunk_path(index):
    return OUTPUT / "chunks" / f"chunk_{index:03d}.json"


def checked_chunk(index, chunks, plan, targets_hash):
    path = chunk_path(index)
    chunk = original.read_json(path)
    targets = plan["targets"][index::chunks]
    if chunk["targets_sha256"] != targets_hash or chunk["chunks"] != chunks or [
        {key: row[key] for key in target} for row, target in zip(chunk["rows"], targets, strict=True)
    ] != targets:
        raise ValueError(f"chunk {index} does not match the frozen target list")
    return chunk["rows"], record(path)


def compute(index, chunks, workers):
    plan, samples, targets_hash = targets_for_run()
    if checked(chunk_path(index)).exists():
        checked_chunk(index, chunks, plan, targets_hash)
        print(f"Chunk {index} already complete", flush=True)
        return
    tasks = [(target, samples[target["sample_id"]]) for target in plan["targets"][index::chunks]]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        rows = list(pool.map(review_case, tasks))
    publish_json(chunk_path(index), {"targets_sha256": targets_hash, "chunks": chunks, "rows": rows})
    print(f"Checked {len(rows)} cases in chunk {index}; improved {sum(row['outcome']['updated'] for row in rows)}", flush=True)


def validate_case(task):
    row, sample = task
    settings, context = context_for_case(row, sample)
    outcome = row["outcome"]
    field = CUTS[row["objective"]][0]
    if outcome["incumbent_rates"] != row["incumbent_rates"] or not isinstance(outcome["updated"], bool):
        raise ValueError(f"review incumbent or decision differs: {coordinate(row)}")
    evidence = outcome["search"]
    seeds = [evidence["sobol_seed"]]
    for name, side in (("subcritical", -1), ("supercritical", 1)):
        branch = evidence["branches"][name]
        starts = [tuple(rates) for rates in branch["distinct_starts"]]
        runs = branch["global_runs"]
        seeds.extend(run["seed"] for run in runs)
        if (branch["side"] != side or len(starts) != search.LOCAL_STARTS or len(set(starts)) != len(starts)
                or len(branch["local_runs"]) != len(starts) or len(runs) != search.DE_REPEATS
                or not any(run["feasible"] for run in runs) or not branch["verified"]
                or any(side * (reff - 1) < search.BRANCH_GAP / 2 for candidate in branch["verified"] for reff in candidate["reffs"])):
            raise ValueError(f"insufficient strictly verified search evidence on {name} branch: {coordinate(row)}")
    if len(set(seeds)) != len(seeds) or tuple(evidence["replay_ctol"]) != REPLAY_TOL or evidence["branch_gap"] != search.BRANCH_GAP:
        raise ValueError(f"review search starts or replay tolerances differ: {coordinate(row)}")
    values = {}
    for label in ("incumbent", "selected"):
        rates = outcome[label + "_rates"]
        if len(rates) != len(original.SCREENING_FIELDS) or not all(math.isfinite(rate) and 0 <= rate <= 1 for rate in rates):
            raise ValueError(f"invalid v6 screening vector: {coordinate(row)}")
        replay = [search.replay_policy(context, settings, rates, ctol=tol) for tol in REPLAY_TOL]
        np.testing.assert_allclose([replay[-1][key] for key in outcome[label]], list(outcome[label].values()), rtol=0, atol=5e-14)
        values[label] = [evaluation[field] for evaluation in replay]
    old_scores, new_scores = values["incumbent"], values["selected"]
    margin = search.acceptance_margin(old_scores, new_scores)
    improvement = old_scores[-1] - new_scores[-1]
    better = max(new_scores) + margin < min(*old_scores, row["archive_objective"])
    if outcome["updated"] != better or not math.isclose(improvement, outcome["improvement"], rel_tol=0, abs_tol=5e-14):
        raise ValueError(f"review adoption decision fails strict replay: {coordinate(row)}")
    if not better and outcome["selected_rates"] != row["incumbent_rates"]:
        raise ValueError(f"non-improving review replaced incumbent: {coordinate(row)}")
    return better


def accepted_chunks(chunks):
    plan, samples, targets_hash = targets_for_run()
    rows, facts = [], []
    for index in range(chunks):
        chunk, fact = checked_chunk(index, chunks, plan, targets_hash)
        rows.extend(chunk)
        facts.append(fact)
    return plan, samples, targets_hash, sorted(rows, key=coordinate), facts


def validate_cells(chunks, workers):
    plan, samples, targets_hash, rows, facts = accepted_chunks(chunks)
    tasks = [(row, samples[row["sample_id"]]) for row in rows]
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        changed = sum(pool.map(validate_case, tasks))
    publish_json(CELLS, {"status": "valid", "error_count": 0, "target_count": len(rows), "changed_count": changed,
                         "targets_sha256": targets_hash, "execution_manifest_sha256": plan["execution_manifest_sha256"], "chunks": facts})
    print(f"Strictly replayed all {len(rows)} decisions. Improved {changed}.", flush=True)


def review_tables(chunks):
    plan, _, targets_hash, reviewed, facts = accepted_chunks(chunks)
    cells = original.read_json(CELLS)
    baseline, _, original_rows, digest = archive()
    if cells != {"status": "valid", "error_count": 0, "target_count": TARGET_TOTAL,
                 "changed_count": sum(row["outcome"]["updated"] for row in reviewed), "targets_sha256": targets_hash,
                 "execution_manifest_sha256": digest, "chunks": facts} or plan["targets"] != selected_targets(original_rows):
        raise ValueError("cell replay gate or target list differs")
    audit = []
    for row in reviewed:
        key = coordinate(row)
        field = CUTS[key[0]][0]
        incumbent = original_rows[key]
        outcome = row["outcome"]
        selected = outcome["selected"]
        if outcome["updated"]:
            if selected[field] >= float(incumbent[field]):
                raise ValueError(f"aggregate objective did not decrease: {key}")
            for name, value in selected.items():
                if name in ("initial_infections", "initial_deaths", "initial_reff"):
                    if not math.isclose(float(incumbent[name]), value, rel_tol=0, abs_tol=1e-12):
                        raise ValueError(f"review changed the initial state: {key}")
                else:
                    incumbent[name] = value
        audit.append({"objective": key[0], "r0": key[1], "sample_id": key[2], "updated": outcome["updated"],
                      "restart_gap_chart_units": row["restart_gap_chart_units"], "archive_objective": row["archive_objective"],
                      "strict_old_objective": outcome["incumbent"][field], "strict_selected_objective": selected[field],
                      "final_improvement": outcome["improvement"], "old_reff": outcome["incumbent"]["post_withdrawal_reff"],
                      "new_reff": selected["post_withdrawal_reff"], "old_rates": json.dumps(outcome["incumbent_rates"]),
                      "new_rates": json.dumps(outcome["selected_rates"]), "search": json.dumps(outcome["search"], allow_nan=False)})
    return baseline, digest, targets_hash, cells, audit, list(original_rows.values())


def aggregate(chunks):
    _, _, _, _, audit, rows = review_tables(chunks)
    publish_table(AUDIT, audit)
    publish_table(RESULTS, rows)


def validate_aggregate(chunks):
    baseline, digest, targets_hash, cells, audit, rows = review_tables(chunks)
    if checked(AUDIT).read_bytes() != csv_bytes(audit) or checked(RESULTS).read_bytes() != csv_bytes(rows):
        raise ValueError("review aggregates differ from validated decisions")
    publish_json(VALIDATION, {"status": "valid", "error_count": 0, "rows": len(rows), "target_count": len(audit),
                              "changed_count": cells["changed_count"], "execution_manifest_sha256": digest,
                              "targets_sha256": targets_hash, "baseline": baseline,
                              "files": {path.name: record(path) for path in (TARGETS, CELLS, AUDIT, RESULTS)}})
    print(f"Validated the separate {len(rows)}-row comparison with {cells['changed_count']} accepted updates", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"))
    parser.add_argument("--task-index", type=int)
    parser.add_argument("--chunks", type=int, required=True)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    if not 1 <= args.chunks <= TARGET_TOTAL or args.workers < 1:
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
