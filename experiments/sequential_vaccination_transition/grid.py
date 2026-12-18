"""Immutable row epochs for the finite vaccination-first grid.

This module performs no submission and has no unreviewed production CLI. A
caller must first validate the separate release and complete source manifest.
Every round reads a complete previous chunk, never partially updated neighbors.
"""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
from concurrent.futures import ProcessPoolExecutor
import hashlib
import math
from itertools import islice
import time

import numpy as np

from experiments.joint_vaccination_transition.engine import source_context
from . import artifacts, certificates, optimization as opt, rounds, sources as src, streamed_grid as streamed

SIDE = 101
ROUND_CONTRACT = {
    "propagation_rounds": 2, "polish_rounds": 1, "maximum_rescue_rounds": 1,
    "rescue_own_polish_improvement_gt": 1e-8, "rescue_direct_neighbor_gap_gt": 1e-6,
    "rescue_expansion": "one_orthogonal_hop_numerical_only",
    "rescue_seed_offset": 300000047, "initial_seed_offset": 0,
    "rescue_original_baseline": True, "post_rescue_audit_failure_stops": True,
}


def passed(result, *, audit=False):
    if result.get("status") not in ("valid", "valid_with_warnings") or type(result.get("error_count")) is not int or result["error_count"] != 0 or result.get("errors") != []:
        raise ValueError("scientific hard gate failed")
    if type(result.get("numerical_evaluation_failure_count")) is not int or result["numerical_evaluation_failure_count"] != 0 or result.get("numerical_failures", []) != []:
        raise ValueError("numerical evaluation failures cannot be accepted")
    if audit or "expected_distinct_starts" in result:
        expected, attempted = result.get("expected_distinct_starts"), result.get("attempted_distinct_starts")
        if type(expected) is not int or expected < 0 or type(attempted) is not int or expected != attempted:
            raise ValueError("distinct-start audit coverage differs")
    if "search_starts_expected" in result:
        expected, attempted = result["search_starts_expected"], result.get("search_starts_attempted")
        if type(expected) is not int or expected < 1 or type(attempted) is not int or attempted != expected:
            raise ValueError("distinct initial-search coverage differs")
    if audit:
        for key in ("scaled_gap", "direct_reuse_scaled_gap"):
            value = result.get(key)
            if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1e-6:
                raise ValueError("independent audit retains a hard-gap violation")


def record_at(root, relative):
    """Read a deterministic owner path; downstream parents retain this hash."""
    root = artifacts.artifact_root(root, allow_exploration=True)
    path = artifacts._destination(root, relative)
    raw = path.read_bytes()
    record = {"path": path.relative_to(src.configuration.ROOT.resolve()).as_posix(), "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    return record, artifacts.read_record(root, record)


def neighbors(initial, budget):
    return [(i, b) for i, b in ((initial - 1, budget), (initial + 1, budget), (initial, budget - 1), (initial, budget + 1)) if 0 <= i < SIDE and 0 <= b < SIDE]


def binding(manifest_sha, stage, chunk, epoch):
    if not src.configuration.valid_digest(manifest_sha) or stage not in ("B", "C") or type(chunk) is not int or not 0 <= chunk < 36 or type(epoch) is not int or not 0 <= epoch <= 4:
        raise ValueError("invalid stage epoch identity")
    return {"manifest_sha256": manifest_sha, "stage": stage, "chunk_index": chunk, "epoch_index": epoch}


def _source_rows(sources, chunk):
    return streamed.SourceRows(sources, chunk, SIDE)


def _identity(result, source, cell, stage, fixed):
    expected = {"row_id": source["row_id"], "chunk_index": source["chunk_index"], "initial_index": source["total_index"], "budget_index": cell["budget_index"]}
    if result.get("stage") != stage or result.get("source_coordinates") != expected or result.get("source_sha256") != rounds.payload_sha256(source) or result.get("vaccine_budget") != cell["vaccine_budget"]:
        raise ValueError("cell stage, source or coordinate binding changed")
    expected_fixed = None if fixed is None else opt.array_sha256(fixed)
    if result.get("fixed_coverage_sha256") != expected_fixed:
        raise ValueError("cell fixed target B identity changed")
    policy = result.get("policy")
    if policy is not None:
        p = opt.policy_vector(policy)
        if len(p) != 12 or not all(math.isfinite(float(v)) for v in p):
            raise ValueError("invalid finite policy")
        if stage == "B" and any(v != 0 for v in p[8:]):
            raise ValueError("B policy contains downstream NPI")
        if stage == "C" and opt.array_sha256(p[:8]) != expected_fixed:
            raise ValueError("C changed its own frozen B bytes")


def _cell_valid(value, source, cell, stage, fixed):
    if set(value) != {"budget_index", "kind", "initial", "rounds", "policy"} or type(value["budget_index"]) is not int or value["budget_index"] != cell["budget_index"] or value["kind"] not in ("analytical", "numerical"):
        raise ValueError("unknown grid-cell history schema")
    initial = value["initial"]
    passed(initial)
    _identity(initial, source, cell, stage, fixed)
    if value["kind"] == "analytical":
        if "certificate_kind" not in initial or value["rounds"]:
            raise ValueError("analytical cell has optimizer history")
    elif "certificate_kind" in initial:
        raise ValueError("numerical cell relabelled as certificate")
    prior = []
    for result in value["rounds"]:
        passed(result)
        _identity(result, source, cell, stage, fixed)
        if result.get("initial_search_sha256") != rounds.payload_sha256(initial) or result.get("prior_round_sha256") != [rounds.payload_sha256(r) for r in prior]:
            raise ValueError("grid cell discarded or changed earlier history")
        prior.append(result)
    expected = (prior[-1] if prior else initial)["policy"]
    if artifacts.json_sha256(value["policy"]) != artifacts.json_sha256(expected):
        raise ValueError("grid policy differs from retained strict winner")


def _row_valid(row, expected, sources, source_rows, fixed_rows, freeze_sha, previous):
    i, chunk = row.get("initial_index"), expected["chunk_index"]
    if type(i) is not int or not 0 <= i < SIDE or set(row) != {"schema_version", "kind", "binding", "initial_index", "source_sha256", "source_row_sha256", "B_freeze_sha256", "previous_epoch", "cells"}:
        raise ValueError("unknown row epoch schema")
    source = sources.rows[(chunk, i)]
    if row["schema_version"] != "1.0" or row["kind"] != "sequential_grid_row" or row["binding"] != expected or row["source_sha256"] != rounds.payload_sha256(source) or row["source_row_sha256"] != sources.row_digests[source["row_id"]] or row["B_freeze_sha256"] != freeze_sha or row["previous_epoch"] != previous:
        raise ValueError("row source, manifest, frozen B or previous epoch changed")
    if len(row["cells"]) != SIDE:
        raise ValueError("grid row is incomplete")
    for budget, value in enumerate(row["cells"]):
        fixed = None if fixed_rows is None else fixed_rows[i][budget]
        _cell_valid(value, source, source_rows[i]["cells"][budget], expected["stage"], fixed)
        if value["kind"] == "numerical":
            initial = value["initial"]
            method = "vaccine_only" if expected["stage"] == "B" else "sequential"
            baseline_neighbors = [opt.policy_vector(source_rows[x]["cells"][b][method]).tolist() for x, b in neighbors(i, budget)]
            if initial.get("seed") != _seed(sources.config, chunk, i, budget) or initial.get("search_limits") != sources.config["search"] or artifacts.json_sha256(initial.get("search_neighbor_policies")) != artifacts.json_sha256(baseline_neighbors):
                raise ValueError("initial search changed its declared seed, limits or accepted-v2 neighbors")
            phases = [(r["phase"], r["round_index"]) for r in value["rounds"]]
            prefix = [("propagation", 0), ("propagation", 1), ("polish", 0)]
            epoch = expected["epoch_index"]
            allowed = prefix[:min(epoch, 3)]
            if epoch == 4 and phases == prefix + [("rescue", 0)]:
                allowed = phases
            if phases != allowed:
                raise ValueError("cell round order or bounded round count changed")
            if phases and phases[-1][0] == "rescue" and value["rounds"][-1].get("seed") != _seed(sources.config, chunk, i, budget, rescue=True):
                raise ValueError("rescue seed changed from the fixed coordinate recipe")
        elif value["initial"].get("source_cell_sha256") != rounds.payload_sha256(source_rows[i]["cells"][budget]):
            raise ValueError("analytical certificate changed its source baseline")
    return row


def _fixed_grid(stage, fixed_rows, freeze_sha):
    if stage == "B" and (fixed_rows is not None or freeze_sha is not None):
        raise ValueError("B cannot consume a downstream frozen grid")
    if stage == "C" and (fixed_rows is None or not src.configuration.valid_digest(freeze_sha)):
        raise ValueError("C requires the complete authenticated B freeze")
    if fixed_rows is not None:
        if not isinstance(fixed_rows, np.ndarray) and any(type(v) not in (float, int) for row in fixed_rows for cell in row for v in cell):
            raise ValueError("frozen target B values must be explicit finite numbers")
        array = np.asarray(fixed_rows)
        if array.shape != (SIDE, SIDE, 8) or array.dtype.kind not in "fi" or not np.isfinite(array).all() or np.any(array < 0) or np.any(array > 1):
            raise ValueError("frozen target B grid is incomplete or non-finite")
        if isinstance(fixed_rows, np.ndarray) and (array.dtype != np.dtype("<f8") or array.flags.writeable):
            raise ValueError("frozen ndarray must be readonly little-endian float64")


def _epoch_header(root, record, manifest_sha, stage, chunk, freeze_sha):
    epoch = artifacts.read_record(root, record)
    keys = {"schema_version", "kind", "binding", "previous_epoch", "B_freeze_sha256", "rows", "row_records_sha256", "rescue_selection"}
    if set(epoch) != keys or epoch["schema_version"] != "1.0" or epoch["kind"] != "sequential_grid_epoch":
        raise ValueError("partial checkpoint is not a completed grid")
    expected = binding(manifest_sha, stage, chunk, epoch["binding"]["epoch_index"])
    if epoch["binding"] != expected or epoch["B_freeze_sha256"] != freeze_sha or epoch["row_records_sha256"] != artifacts.json_sha256(epoch["rows"]):
        raise ValueError("grid epoch identity or row ledger changed")
    if len(epoch["rows"]) != SIDE or any(set(e) != {"initial_index", "record"} for e in epoch["rows"]) or [e["initial_index"] for e in epoch["rows"]] != list(range(SIDE)):
        raise ValueError("grid epoch requires all ordered source rows")
    return epoch


def _validate_rescue(root, epoch, previous, old_rows, sources, source_rows, fixed_rows):
    selection = artifacts.read_record(root, epoch["rescue_selection"])
    if set(selection) != {"schema_version", "kind", "binding", "epoch_record", "round_contract", "numerical_count", "checks", "triggers", "selected"} or selection["schema_version"] != "1.0" or selection["kind"] != "bounded_rescue_selection" or selection.get("epoch_record") != epoch["previous_epoch"] or selection.get("binding") != previous["binding"] or selection.get("round_contract") != ROUND_CONTRACT:
        raise ValueError("rescue selection source epoch changed")
    numerical = {(int(i), int(b)) for i, b in np.argwhere(old_rows.numerical_mask)}
    if any(type(c.get("initial_index")) is not int or type(c.get("budget_index")) is not int for c in selection["checks"]):
        raise ValueError("rescue coordinates must be exact integers")
    checks = {(c["initial_index"], c["budget_index"]): c for c in selection["checks"]}
    if len(checks) != len(selection["checks"]) or set(checks) != numerical or selection["numerical_count"] != len(numerical):
        raise ValueError("rescue eligibility omits numerical cells")
    chunk, stage = previous["binding"]["chunk_index"], previous["binding"]["stage"]
    settings, context = source_context(sources.rows[(chunk, 0)]["profile"], sources.rows[(chunk, 0)]["r0"])
    triggers = set()
    for i in range(SIDE):
        source_rows.clear()
        old_row = old_rows[i]
        for b in range(SIDE):
            if (i, b) not in numerical:
                continue
            check = checks[(i, b)]
            improvement, gap = float(old_rows.polish_improvement[i, b]), check["scaled_gap"]
            if check["own_polish_scaled_improvement"] != improvement or type(gap) not in (int, float) or not math.isfinite(gap) or gap < 0 or check["numerical_evaluation_failure_count"] != 0 or len(check["neighbors"]) != len(neighbors(i, b)):
                raise ValueError("invalid saved rescue eligibility replay")
            view = neighborhood(epoch["previous_epoch"], previous, old_rows, i, b)
            policy = old_row["cells"][b]["policy"]
            replay = direct_check(context, settings, sources.rows[(chunk, i)], source_rows[i]["cells"][b], policy, [n["policy"] for n in view["neighbors"]], stage, None if fixed_rows is None else fixed_rows[i][b])
            saved_scores = [check["current_scaled_score"], *[n["strict_scaled_score"] for n in check["neighbors"]]]
            actual_scores = [replay["current_scaled_score"], *[n["strict_scaled_score"] for n in replay["neighbors"]]]
            if any(type(v) not in (int, float) or not math.isfinite(v) for v in saved_scores) or any(abs(a - b) > 1e-10 for a, b in zip(saved_scores, actual_scores, strict=True)) or artifacts.json_sha256([n["policy"] for n in check["neighbors"]]) != artifacts.json_sha256([n["policy"] for n in replay["neighbors"]]) or abs(gap - max(0., saved_scores[0] - min(saved_scores))) > 1e-12:
                raise ValueError("rescue direct reuse policy, strict score or gap does not replay")
            trigger = improvement > ROUND_CONTRACT["rescue_own_polish_improvement_gt"] or replay["scaled_gap"] > ROUND_CONTRACT["rescue_direct_neighbor_gap_gt"]
            if check["triggered"] is not trigger:
                raise ValueError("rescue trigger does not follow declared thresholds")
            if trigger:
                triggers.add((i, b))
    expanded = triggers | {pair for i, b in triggers for pair in neighbors(i, b)}
    selected = [list(p) for p in sorted(expanded & numerical)]
    if selection["triggers"] != [list(p) for p in sorted(triggers)] or selection["selected"] != selected:
        raise ValueError("rescue expansion is not exactly one numerical hop")
    return selected


def _transition_valid(row, old_row, previous_record, previous, previous_rows, selected):
    epoch_index, i = row["binding"]["epoch_index"], row["initial_index"]
    for b, cell in enumerate(row["cells"]):
        old = old_row["cells"][b]
        new_round = cell["kind"] == "numerical" and (epoch_index < 4 or [i, b] in selected)
        if cell["kind"] != old["kind"] or artifacts.json_sha256(cell["initial"]) != artifacts.json_sha256(old["initial"]) or artifacts.json_sha256(cell["rounds"][:len(old["rounds"])]) != artifacts.json_sha256(old["rounds"]) or len(cell["rounds"]) != len(old["rounds"]) + int(new_round):
            raise ValueError("epoch altered retained histories or rescue membership")
        if new_round:
            view = neighborhood(previous_record, previous, previous_rows, i, b)
            if artifacts.json_sha256(cell["rounds"][-1]["frozen_epoch"]) != artifacts.json_sha256(view) or cell["rounds"][-1]["epoch_sha256"] != rounds.payload_sha256(view):
                raise ValueError("round did not use the authenticated complete preceding grid")


def read_grid(root, record, sources, manifest_sha, stage, chunk, *, fixed_rows=None, freeze_sha=None):
    """Authenticate epoch0 onward with two compact indices and a row pair."""
    _fixed_grid(stage, fixed_rows, freeze_sha)
    chain, cursor = [], record
    while cursor is not None:
        epoch = _epoch_header(root, cursor, manifest_sha, stage, chunk, freeze_sha)
        if chain and epoch["binding"]["epoch_index"] != chain[-1][1]["binding"]["epoch_index"] - 1:
            raise ValueError("grid skips, cycles or crosses a previous epoch")
        chain.append((cursor, epoch))
        if len(chain) > 5:
            raise ValueError("grid cycles across a previous epoch")
        cursor = epoch["previous_epoch"]
    if chain[-1][1]["binding"]["epoch_index"] != 0:
        raise ValueError("grid is missing the complete initial epoch")
    source_rows = _source_rows(sources, chunk)
    previous_record = previous = previous_rows = None
    for current_record, epoch in reversed(chain):
        expected = epoch["binding"]
        if expected["epoch_index"] == 0:
            if epoch["rescue_selection"] is not None:
                raise ValueError("initial epoch unexpectedly depends on a later result")
            selected = []
        elif expected["epoch_index"] == 4:
            selected = _validate_rescue(root, epoch, previous, previous_rows, sources, source_rows, fixed_rows)
        else:
            if epoch["rescue_selection"] is not None:
                raise ValueError("rescue cannot be selected before polishing")
            selected = []
        builder = streamed.EpochBuilder(SIDE)
        for entry in epoch["rows"]:
            i = entry["initial_index"]
            source_rows.clear()
            row = artifacts.read_record(root, entry["record"])
            _row_valid(row, expected, sources, source_rows, fixed_rows, freeze_sha, previous_record)
            if row["initial_index"] != i:
                raise ValueError("row coordinate does not match ledger")
            if previous_rows is not None:
                old_row = previous_rows[i]
                _transition_valid(row, old_row, previous_record, previous, previous_rows, selected)
                del old_row
            builder.add(row)
            del row
        rows = builder.seal(root, current_record, epoch, sources.identity)
        del builder
        previous_record, previous, previous_rows = current_record, epoch, rows
    source_rows.clear()
    return previous, previous_rows


def neighborhood(epoch_record, epoch, rows, initial, budget):
    """Donors come only from a completely authenticated immutable index."""
    if not isinstance(rows, streamed.AuthenticatedRows):
        raise ValueError("neighborhood requires the exact authenticated epoch handle")
    key = rows.key
    if key["epoch_record"] != epoch_record or key["ordered_row_ledger_sha256"] != epoch["row_records_sha256"] or any(key[k] != epoch["binding"][k] for k in epoch["binding"]):
        raise ValueError("neighborhood requires the exact authenticated epoch handle")
    if type(initial) is not int or type(budget) is not int or not 0 <= initial < SIDE or not 0 <= budget < SIDE:
        raise ValueError("neighbor target coordinate lies outside the exact grid")
    stage, chunk = epoch["binding"]["stage"], epoch["binding"]["chunk_index"]
    def entry(i, b):
        policy = rows.policy(i, b)
        return {"coordinate": [chunk, i, b], "policy": policy.tolist(), "policy_sha256": opt.array_sha256(policy)}
    return {"epoch_id": epoch_record["path"], "grid_sha256": epoch_record["sha256"], "stage": stage, "neighbor_scope": "full_grid", "target": entry(initial, budget), "neighbors": [entry(i, b) for i, b in neighbors(initial, budget)]}


def _seed(config, chunk, initial, budget, *, rescue=False):
    return config["seed"] + (ROUND_CONTRACT["rescue_seed_offset"] if rescue else 0) + chunk * 1000000 + initial * 1000 + budget


def direct_check(context, settings, source, cell, current, neighbor_policies, stage, fixed):
    """Strict target repair and replay only; never adopt an audit candidate."""
    ev = opt.StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], stage, fixed)
    try:
        policy = ev.check_stage(opt.policy_vector(current))
        score = ev.evaluate(policy, strict=True)[0]
        checks = []
        for other in neighbor_policies:
            repaired = ev.repair(other)
            value = ev.evaluate(repaired, strict=True)[0]
            checks.append({"policy": repaired.tolist(), "strict_scaled_score": value})
        opt.validate_method(context, settings, source, cell["vaccine_budget"], current)
        if ev.numerical_failures:
            raise ValueError("rescue eligibility replay has numerical failures")
        return {"current_scaled_score": score, "neighbors": checks, "scaled_gap": max(0., score - min([score, *[r["strict_scaled_score"] for r in checks]])), "numerical_evaluation_failure_count": 0}
    finally:
        ev.cache.clear()


def _failure_evidence(value):
    """Diagnostic-only JSON encoding; never repair or accept scientific data."""
    if value is None or type(value) in (str, bool, int):
        return value
    if type(value) is float:
        return value if math.isfinite(value) else {"diagnostic_only_nonfinite": repr(value), "python_type": "float"}
    if type(value) is list:
        return [_failure_evidence(item) for item in value]
    if type(value) is dict and all(type(key) is str for key in value):
        return {key: _failure_evidence(item) for key, item in value.items()}
    return {"diagnostic_only_unsupported_type": type(value).__name__, "representation": repr(value)}


def select_rescue(root, epoch_record, epoch, rows, sources, source_rows, fixed_rows, *, publication_policy=None):
    chunk, stage = epoch["binding"]["chunk_index"], epoch["binding"]["stage"]
    if epoch["binding"]["epoch_index"] != 3:
        raise ValueError("rescue selection requires the complete post-polish grid")
    failure_path = f"{stage}/chunk_{chunk:02d}/epoch_04/rescue_selection_failed.json.gz"
    if artifacts._destination(root, failure_path).exists():
        raise ValueError("failed rescue selection exists; no automatic replay or retry")
    started = time.perf_counter(), time.process_time()
    numerical, triggers, checks = set(), set(), []
    coordinate = check = None
    try:
        settings, context = source_context(sources.rows[(chunk, 0)]["profile"], sources.rows[(chunk, 0)]["r0"])
        for i, row in enumerate(rows):
            source_rows.clear()
            for b, value in enumerate(row["cells"]):
                if value["kind"] == "analytical":
                    continue
                coordinate, check = [i, b], None
                numerical.add((i, b))
                view = neighborhood(epoch_record, epoch, rows, i, b)
                check = direct_check(context, settings, sources.rows[(chunk, i)], source_rows[i]["cells"][b], value["policy"], [n["policy"] for n in view["neighbors"]], stage, None if fixed_rows is None else fixed_rows[i][b])
                scores = [check["current_scaled_score"], check["scaled_gap"], *[item["strict_scaled_score"] for item in check["neighbors"]]]
                if set(check) != {"current_scaled_score", "neighbors", "scaled_gap", "numerical_evaluation_failure_count"} or type(check["numerical_evaluation_failure_count"]) is not int or check["numerical_evaluation_failure_count"] != 0 or any(type(v) not in (float, int) or not math.isfinite(v) for v in scores) or check["scaled_gap"] < 0 or len(check["neighbors"]) != len(neighbors(i, b)) or any(set(item) != {"policy", "strict_scaled_score"} or len(item["policy"]) != 12 or any(type(v) not in (float, int) or not math.isfinite(v) for v in item["policy"]) for item in check["neighbors"]):
                    raise ValueError("rescue eligibility contains invalid numerical replay")
                improvement = value["rounds"][-1]["scaled_improvement"]
                triggered = improvement > ROUND_CONTRACT["rescue_own_polish_improvement_gt"] or check["scaled_gap"] > ROUND_CONTRACT["rescue_direct_neighbor_gap_gt"]
                if triggered:
                    triggers.add((i, b))
                checks.append({"initial_index": i, "budget_index": b, "own_polish_scaled_improvement": improvement, "triggered": triggered, **check})
    except Exception as exc:
        artifacts.publish_json(root, failure_path, {"kind": "failed_rescue_selection", "binding": epoch["binding"], "epoch_record": epoch_record, "round_contract": ROUND_CONTRACT, "completed_checks": _failure_evidence(checks), "failed_coordinate": coordinate, "offending_result": _failure_evidence(check), "diagnostic": _failure_evidence(getattr(exc, "diagnostic", {"exception_type": type(exc).__name__, "message": str(exc)})), "measured_parent_wall_seconds": time.perf_counter() - started[0], "measured_parent_cpu_seconds": time.process_time() - started[1], "measurement_scope": "context and single-pass direct selection up to failure; unattempted work has no measured cost", "full_selection_complete": False, "new_search_attempted": False}, policy=publication_policy)
        raise ValueError("rescue selection failed; partial direct evidence retained without retry") from exc
    expanded = set(triggers)
    for i, b in triggers:
        expanded.update(neighbors(i, b))
    selected = sorted(expanded & numerical)
    return {"schema_version": "1.0", "kind": "bounded_rescue_selection", "binding": epoch["binding"], "epoch_record": epoch_record, "round_contract": ROUND_CONTRACT, "numerical_count": len(numerical), "checks": checks, "triggers": [list(c) for c in sorted(triggers)], "selected": [list(c) for c in selected]}


def _compute_row_impl(task, cells):
    source, source_row, source_digest, config, expected, fixed_row, freeze_sha, previous_record, previous_row, views, seed_neighbors, selected = task
    stage, chunk, i, epoch_index = expected["stage"], expected["chunk_index"], source["total_index"], expected["epoch_index"]
    settings, context = source_context(source["profile"], source["r0"])
    limits = opt.SearchLimits(**config["search"])
    for b, cell in enumerate(source_row["cells"]):
        fixed = None if fixed_row is None else fixed_row[b]
        if epoch_index == 0:
            certificate = certificates.try_certificate(context, settings, source, cell, stage, fixed)
            initial = certificate if certificate is not None else opt.solve_stage(context, settings, source, cell, seed_neighbors[b], stage, _seed(config, chunk, i, b), limits, fixed)
            _require_result(initial, source, cell, "initial")
            value = {"budget_index": b, "kind": "analytical" if certificate is not None else "numerical", "initial": initial, "rounds": [], "policy": initial["policy"]}
        else:
            value = deepcopy(previous_row["cells"][b])
            if value["kind"] == "numerical" and (epoch_index < 4 or [i, b] in selected):
                if epoch_index < 4:
                    phase, index = ("propagation", epoch_index - 1) if epoch_index < 3 else ("polish", 0)
                    result = rounds.local_round(context, settings, source, cell, value["initial"], value["rounds"], views[b], phase, index, limits, fixed)
                else:
                    result = rounds.rescue_round(context, settings, source, cell, value["initial"], value["rounds"], views[b], _seed(config, chunk, i, b, rescue=True), limits, fixed)
                _require_result(result, source, cell, "round")
                value["rounds"].append(result)
                value["policy"] = result["policy"]
        try:
            _cell_valid(value, source, cell, stage, fixed)
        except Exception as exc:
            raise opt.StageExecutionError({"status": "failed", "operation": "cell_binding", "source_coordinates": [chunk, i, b], "message": str(exc), "offending_cell": value}) from exc
        cells.append(value)
    return {"schema_version": "1.0", "kind": "sequential_grid_row", "binding": expected, "initial_index": i, "source_sha256": rounds.payload_sha256(source), "source_row_sha256": source_digest, "B_freeze_sha256": freeze_sha, "previous_epoch": previous_record, "cells": cells}


def _require_result(result, source, cell, phase):
    try:
        passed(result)
    except Exception as exc:
        raise opt.StageExecutionError({"status": "failed", "operation": phase, "source_coordinates": [source["chunk_index"], source["total_index"], cell["budget_index"]], "message": str(exc), "offending_result": result}) from exc


def _compute_row(task):
    completed = []
    try:
        return _compute_row_impl(task, completed)
    except Exception as exc:
        return {"kind": "failed_compute_row", "binding": task[4], "initial_index": task[0]["total_index"], "completed_cells": completed, "diagnostic": getattr(exc, "diagnostic", {"exception_type": type(exc).__name__, "message": str(exc)})}


def _row_batches(function, tasks, workers):
    if type(workers) is not int or workers < 1:
        raise ValueError("worker count must be a positive integer")
    if workers == 1:
        for task in tasks:
            try:
                yield [_checked_worker_return(function, task, function(task))]
            except Exception as exc:
                yield [_worker_failure(function, task, exc, "execution")]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            iterator = iter(tasks)
            while True:
                batch = list(islice(iterator, workers))
                if not batch:
                    break
                pending, completed = [], []
                for task in batch:
                    try:
                        pending.append((task, pool.submit(function, task)))
                    except Exception as exc:
                        completed.append(_worker_failure(function, task, exc, "submission"))
                        # Preserve diagnostics for tasks already assigned but
                        # not submitted. Never silently abandon an owner.
                        for unsubmitted in batch[len(pending) + 1:]:
                            completed.append(_worker_failure(function, unsubmitted, exc, "not_submitted"))
                        break
                for task, future in pending:
                    try:
                        completed.append(_checked_worker_return(function, task, future.result()))
                    except Exception as exc:
                        completed.append(_worker_failure(function, task, exc, "execution"))
                yield sorted(completed, key=lambda row: row["initial_index"])


def _checked_worker_return(function, task, result):
    if isinstance(task, dict) and (type(result) is not dict or type(result.get("initial_index")) is not int or result["initial_index"] != task["initial_index"] or result.get("binding") != task["binding"]):
        failed = _worker_failure(function, task, ValueError("worker returned a missing or foreign assigned-row identity"), "result_identity")
        failed["returned_descriptor"] = _failure_evidence(result)
        return failed
    return result


def _worker_failure(function, task, exc, phase):
    if isinstance(task, dict):
        root = artifacts.artifact_root(task["root"], allow_exploration=True)
        prefix = artifacts._record_path(root, task["task_record"]).parent.relative_to(root).as_posix()
        inventory = _assigned_inventory(root, prefix, task["binding"], task["initial_index"])
        result = {"atomic_inventory": inventory, "kind": "unpublished_worker_failure", "binding": task["binding"], "initial_index": task["initial_index"], "task_record": task["task_record"], "diagnostic": {"operation": "worker_" + phase, "exception_type": type(exc).__name__, "message": str(exc), "scientific_receipt_available": any(k in inventory["records"] for k in ("row", "failed_row")), "worker_cpu_seconds": inventory["clock"]["worker_cpu_seconds"], "worker_wall_seconds": inventory["clock"]["worker_wall_seconds"], "cost_note": "atomic artifacts retained; absent or unverifiable clock remains unknown"}}
        if isinstance(exc, artifacts.PublicationLimitError):
            result["publication_limit"] = {"path": exc.path, "cap": exc.cap, "proposed_bytes": exc.proposed_bytes, "reason": exc.reason}
        return result
    is_compute = function is _compute_row
    return {"kind": "failed_compute_row" if is_compute else "failed_audit_row", "binding": task[4] if is_compute else task[2]["binding"], "initial_index": task[0]["total_index"], "completed_cells": [], "diagnostic": {"operation": "worker_" + phase, "exception_type": type(exc).__name__, "message": str(exc), "scientific_receipt_available": False, "worker_cpu_seconds": None, "worker_wall_seconds": None, "cost_note": "worker failure prevents per-task timing; scheduler accounting remains required"}}


def _grid_publication_policy(root, sources, manifest_sha, stage, chunk, policy, *, audit):
    artifacts.require_publication_policy(root, policy)
    if policy is not None:
        identity = policy.identity
        if identity["manifest_sha256"] != manifest_sha or identity["source_identity_sha256"] != artifacts.json_sha256(sources.identity) or identity["stage"] != stage + ("_audit" if audit else "_compute") or identity["chunk_index"] != chunk or policy.owner is not None:
            raise ValueError("grid publication policy changed scientific task ownership")


def _worker_publication_paths(root, task, audit):
    fields = ("row_path", "clock_path") if audit else ("row_path", "clock_path", "failure_path")
    return [artifacts._destination(root, task[field]).relative_to(src.configuration.ROOT.resolve()).as_posix() for field in fields]


def _worker_publication_policy(root, descriptor, task, audit):
    policy = descriptor.get("publication_policy")
    if policy is None:
        return
    if descriptor.get("publication_policy_sha256") != policy.binding_sha256:
        raise ValueError("worker publication policy transport binding changed")
    e = task["binding"]
    identity = policy.identity
    owner = {"epoch_index": e["epoch_index"], "initial_index": task["initial_index"], "task_record": descriptor["task_record"]}
    if identity["manifest_sha256"] != e["manifest_sha256"] or identity["source_identity_sha256"] != task["source_bundle"]["source_identity_sha256"] or identity["stage"] != e["stage"] + ("_audit" if audit else "_compute") or identity["chunk_index"] != e["chunk_index"] or policy.owner != owner or set(policy.slots) != set(_worker_publication_paths(root, task, audit)):
        raise ValueError("worker publication policy changed task, source, epoch or row ownership")


def _row_task(root, sources, expected, i, fixed_rows, freeze_sha, previous_record, previous, previous_rows, selected, *, audit=False, frozen_B_rows=None, publication_policy=None):
    stage, chunk, epoch = expected["stage"], expected["chunk_index"], expected["epoch_index"]
    prefix = f"{stage}/chunk_{chunk:02d}/" + ("audit" if audit else f"epoch_{epoch:02d}")
    fixed = None if fixed_rows is None else np.asarray(fixed_rows[i], dtype="<f8").tolist()
    payload = {"schema_version": "1.0", "kind": "pinned_audit_row_task" if audit else "pinned_compute_row_task", "binding": expected, "initial_index": i,
               "source_bundle": streamed.source_bundle(sources, chunk, i, SIDE), "config": deepcopy(sources.config), "fixed_row": fixed, "fixed_row_sha256": None if fixed is None else opt.array_sha256(fixed), "B_freeze_sha256": freeze_sha,
               "frozen_B_row": None if frozen_B_rows is None else deepcopy(frozen_B_rows[i]), "previous_epoch": previous_record, "previous_row": None if previous_rows is None else previous_rows.record(i), "authenticated_epoch_key": None if previous_rows is None else previous_rows.key,
               "views": None if previous_rows is None else [neighborhood(previous_record, previous, previous_rows, i, b) for b in range(SIDE)], "selected": [pair for pair in selected if pair[0] == i], "row_path": prefix + f"/row_{i:03d}.json.gz", "failure_path": prefix + f"/failed_row_{i:03d}.json.gz", "clock_path": prefix + f"/clock_{i:03d}.json"}
    record = artifacts.publish_json(root, prefix + f"/task_{i:03d}.json", payload, policy=publication_policy)
    descriptor = {"root": str(root), "task_record": record, "binding": expected, "initial_index": i}
    if publication_policy is not None:
        paths = _worker_publication_paths(root, payload, audit)
        descriptor["publication_policy"] = publication_policy.derive(paths, owner={"epoch_index": epoch, "initial_index": i, "task_record": record})
        descriptor["publication_policy_sha256"] = descriptor["publication_policy"].binding_sha256
    return descriptor


def _read_task(descriptor):
    if type(descriptor) is not dict or set(descriptor) not in ({"root", "task_record", "binding", "initial_index"}, {"root", "task_record", "binding", "initial_index", "publication_policy", "publication_policy_sha256"}):
        raise ValueError("unknown lightweight worker descriptor or publication policy binding")
    root = artifacts.artifact_root(descriptor["root"], allow_exploration=True)
    artifacts.require_publication_policy(root, descriptor.get("publication_policy"))
    task = artifacts.read_record(root, descriptor["task_record"])
    fields = {"schema_version", "kind", "binding", "initial_index", "source_bundle", "config", "fixed_row", "fixed_row_sha256", "B_freeze_sha256", "frozen_B_row", "previous_epoch", "previous_row", "authenticated_epoch_key", "views", "selected", "row_path", "failure_path", "clock_path"}
    if set(task) != fields or task["schema_version"] != "1.0" or task["kind"] not in ("pinned_compute_row_task", "pinned_audit_row_task") or task["binding"] != descriptor["binding"] or task["initial_index"] != descriptor["initial_index"]:
        raise ValueError("worker task identity changed")
    e, i = task["binding"], task["initial_index"]
    if e != binding(e["manifest_sha256"], e["stage"], e["chunk_index"], e["epoch_index"]) or type(i) is not int or not 0 <= i < SIDE:
        raise ValueError("worker coordinate binding changed")
    audit = task["kind"] == "pinned_audit_row_task"
    prefix = f"{e['stage']}/chunk_{e['chunk_index']:02d}/" + ("audit" if audit else f"epoch_{e['epoch_index']:02d}")
    for field, suffix in (("row_path", f"row_{i:03d}.json.gz"), ("failure_path", f"failed_row_{i:03d}.json.gz"), ("clock_path", f"clock_{i:03d}.json")):
        if task[field] != prefix + "/" + suffix:
            raise ValueError("worker publication is outside its exact assigned row")
    if artifacts._record_path(root, descriptor["task_record"]) != artifacts._destination(root, prefix + f"/task_{i:03d}.json"):
        raise ValueError("worker task is outside its exact assigned owner")
    _worker_publication_policy(root, descriptor, task, audit)
    fixed = task["fixed_row"]
    if e["stage"] == "B":
        if fixed is not None or task["fixed_row_sha256"] is not None or task["B_freeze_sha256"] is not None or task["frozen_B_row"] is not None:
            raise ValueError("B task consumed downstream coverage")
    elif fixed is None or np.asarray(fixed).shape != (SIDE, 8) or not np.isfinite(np.asarray(fixed)).all() or np.any(np.asarray(fixed) < 0) or np.any(np.asarray(fixed) > 1) or task["fixed_row_sha256"] != opt.array_sha256(fixed) or not src.configuration.valid_digest(task["B_freeze_sha256"]):
        raise ValueError("C task changed its target B byte bridge")
    sources = streamed.bundle_sources(task["source_bundle"], task["config"])
    indices = set(range(max(0, i - 1), min(SIDE, i + 2)))
    if set(sources.rows) != {(e["chunk_index"], n) for n in indices}:
        raise ValueError("worker source row slice omits or substitutes a neighbor")
    if e["stage"] == "C":
        _verify_worker_B_row(root, task, sources)
    prior = None
    if audit or e["epoch_index"] > 0:
        prior_epoch = _epoch_header(root, task["previous_epoch"], e["manifest_sha256"], e["stage"], e["chunk_index"], task["B_freeze_sha256"])
        wanted = e["epoch_index"] if audit else e["epoch_index"] - 1
        key = task["authenticated_epoch_key"]
        if prior_epoch["binding"]["epoch_index"] != wanted or task["previous_row"] != prior_epoch["rows"][i]["record"] or key != {**prior_epoch["binding"], "epoch_record": task["previous_epoch"], "source_identity_sha256": task["source_bundle"]["source_identity_sha256"], "B_freeze_sha256": task["B_freeze_sha256"], "ordered_row_ledger_sha256": prior_epoch["row_records_sha256"]}:
            raise ValueError("worker history is not the authenticated complete prior epoch")
        prior = artifacts.read_record(root, task["previous_row"])
        if prior.get("binding") != prior_epoch["binding"] or prior.get("initial_index") != i or len(task["views"]) != SIDE:
            raise ValueError("worker history coordinate or neighborhood changed")
        for b, view in enumerate(task["views"]):
            pairs = [(i, b), *neighbors(i, b)]
            entries = [view["target"], *view["neighbors"]]
            if set(view) != {"epoch_id", "grid_sha256", "stage", "neighbor_scope", "target", "neighbors"} or (view["epoch_id"], view["grid_sha256"], view["stage"], view["neighbor_scope"]) != (task["previous_epoch"]["path"], task["previous_epoch"]["sha256"], e["stage"], "full_grid") or len(entries) != len(pairs):
                raise ValueError("worker neighborhood identity changed")
            for entry, pair in zip(entries, pairs, strict=True):
                if set(entry) != {"coordinate", "policy", "policy_sha256"} or entry["coordinate"] != [e["chunk_index"], *pair] or len(entry["policy"]) != 12 or not all(math.isfinite(v) for v in entry["policy"]) or entry["policy_sha256"] != opt.array_sha256(entry["policy"]):
                    raise ValueError("worker donor coordinate or policy bytes changed")
            if opt.array_sha256(view["target"]["policy"]) != opt.array_sha256(opt.policy_vector(prior["cells"][b]["policy"])):
                raise ValueError("worker target differs from its pinned history")
    elif any(task[k] is not None for k in ("previous_epoch", "previous_row", "authenticated_epoch_key", "views")):
        raise ValueError("initial search cannot inherit a later epoch")
    if task["selected"] != sorted(task["selected"]) or len({tuple(pair) for pair in task["selected"]}) != len(task["selected"]) or any(type(pair) is not list or len(pair) != 2 or pair[0] != i or type(pair[1]) is not int or not 0 <= pair[1] < SIDE for pair in task["selected"]) or (e["epoch_index"] != 4 and task["selected"]):
        raise ValueError("worker rescue scope changed")
    return root, task, sources, prior


def _frozen_B_ledger(root, sources, stage, chunk, frozen_B_rows):
    if stage == "B":
        if frozen_B_rows is not None:
            raise ValueError("B cannot consume frozen B worker prerequisites")
        return
    if frozen_B_rows is None or len(frozen_B_rows) != SIDE:
        raise ValueError("C workers require the complete target B row pin ledger")
    for i, entry in enumerate(frozen_B_rows):
        if set(entry) != {"initial_index", "record", "source_row_sha256"} or entry["initial_index"] != i or entry["source_row_sha256"] != sources.row_digests[sources.rows[(chunk, i)]["row_id"]]:
            raise ValueError("C worker B row ledger changed source/coordinate")
        if artifacts._record_path(root, entry["record"]) != artifacts._destination(root, f"B/chunk_{chunk:02d}/epoch_04/row_{i:03d}.json.gz"):
            raise ValueError("C assigned B row pin is outside its exact scientific row owner")


def _verify_worker_B_row(root, task, sources):
    e, i, entry = task["binding"], task["initial_index"], task["frozen_B_row"]
    source = sources.rows[(e["chunk_index"], i)]
    if type(entry) is not dict or set(entry) != {"initial_index", "record", "source_row_sha256"} or entry["initial_index"] != i or entry["source_row_sha256"] != sources.row_digests[source["row_id"]]:
        raise ValueError("C task lacks the assigned authenticated B row")
    if artifacts._record_path(root, entry["record"]) != artifacts._destination(root, f"B/chunk_{e['chunk_index']:02d}/epoch_04/row_{i:03d}.json.gz"):
        raise ValueError("C assigned B row pin must never decode a full freeze or other owner")
    row = artifacts.read_record(root, entry["record"])
    if row.get("schema_version") != "1.0" or row.get("kind") != "sequential_grid_row" or row.get("binding") != binding(e["manifest_sha256"], "B", e["chunk_index"], 4) or row.get("initial_index") != i or row.get("source_sha256") != rounds.payload_sha256(source) or row.get("source_row_sha256") != entry["source_row_sha256"] or row.get("B_freeze_sha256") is not None or len(row.get("cells", [])) != SIDE:
        raise ValueError("assigned B history is foreign, incomplete or cross-stage")
    for b, cell in enumerate(row["cells"]):
        if cell.get("budget_index") != b or cell.get("kind") not in ("analytical", "numerical") or opt.array_sha256(cell["policy"]["coverage8"]) != opt.array_sha256(task["fixed_row"][b]) or any(v != 0 for v in cell["policy"]["screening4"]):
            raise ValueError("C fixed B bytes differ from the authenticated assigned B row")
    # No full freeze or other B row remains in the worker after this function.


def _publish_row_task(descriptor):
    """The worker exclusively publishes its assigned row and returns pins only."""
    start = time.perf_counter(), time.process_time()
    root, task, sources, prior = _read_task(descriptor)
    publication_policy = descriptor.get("publication_policy")
    e, i = task["binding"], task["initial_index"]
    source = sources.rows[(e["chunk_index"], i)]
    source_rows = _source_rows(sources, e["chunk_index"])
    source_row = source_rows[i]
    source_before = artifacts.json_sha256(source_row)
    if task["kind"] == "pinned_compute_row_task":
        method = "vaccine_only" if e["stage"] == "B" else "sequential"
        seeds = [[opt.policy_vector(source_rows[x]["cells"][b][method]) for x, b in neighbors(i, budget)] for budget in range(SIDE)] if e["epoch_index"] == 0 else None
        value = _compute_row((source, source_row, sources.row_digests[source["row_id"]], task["config"], e, task["fixed_row"], task["B_freeze_sha256"], task["previous_epoch"], prior, task["views"], seeds, task["selected"]))
        failed = value.get("kind") == "failed_compute_row"
    else:
        value = _audit_row((source, source_row, prior, task["views"], task["config"], task["fixed_row"]))
        failed = value.get("kind") == "failed_audit_row"
    if artifacts.json_sha256(source_row) != source_before:
        value = {"kind": "failed_compute_row" if task["kind"] == "pinned_compute_row_task" else "failed_audit_row", "binding": e, "initial_index": i, "offending_result": value, "diagnostic": {"message": "source baseline mutated inside worker", "source_payload_sha256_before": source_before, "source_payload_sha256_after": artifacts.json_sha256(source_row)}}
        failed = True
    relative = task["failure_path"] if failed and task["kind"] == "pinned_compute_row_task" else task["row_path"]
    record = artifacts.publish_json(root, relative, value, policy=publication_policy)
    del value, prior, source_row
    source_rows.clear()
    clock = {"kind": "worker_row_clock", "binding": e, "initial_index": i, "task_record": descriptor["task_record"], "row_record": record, "worker_wall_seconds": time.perf_counter() - start[0], "worker_cpu_seconds": time.process_time() - start[1], "includes_row_serialization": True, "clock_publication_included": False}
    clock_record = artifacts.publish_json(root, task["clock_path"], clock, policy=publication_policy)
    return {"kind": "published_row", "binding": e, "initial_index": i, "task_record": descriptor["task_record"], "record": record, "clock_record": clock_record, "failed": failed}


def _assigned_inventory(root, prefix, expected, i):
    """Read only exact assigned paths, including corrupt bytes as pinned evidence."""
    records, errors = {}, []
    for name, suffix in (("row", ".json.gz"), ("failed_row", ".json.gz"), ("clock", ".json"), ("task", ".json")):
        path = artifacts._destination(root, prefix + f"/{name}_{i:03d}{suffix}")
        if path.exists():
            try:
                records[name] = {"path": path.relative_to(src.configuration.ROOT.resolve()).as_posix(), "sha256": src.configuration.sha256_file(path), "bytes": path.stat().st_size}
            except Exception as exc:
                errors.append({"path": str(path), "exception_type": type(exc).__name__, "message": str(exc)})
    clock = {"status": "unknown", "worker_cpu_seconds": None, "worker_wall_seconds": None}
    if "clock" in records:
        try:
            saved = artifacts.read_record(root, records["clock"])
            if saved["binding"] != expected or saved["initial_index"] != i or saved["task_record"] != records.get("task") or saved["row_record"] not in [records.get("row"), records.get("failed_row")] or any(type(saved.get(k)) not in (int, float) or not math.isfinite(saved[k]) or saved[k] < 0 for k in ("worker_cpu_seconds", "worker_wall_seconds")):
                raise ValueError("assigned clock does not bind available atomic records")
            clock = {"status": "known", "worker_cpu_seconds": saved["worker_cpu_seconds"], "worker_wall_seconds": saved["worker_wall_seconds"], "record": records["clock"]}
        except Exception as exc:
            clock["unavailable_reason"] = str(exc)
    return {"records": records, "clock": clock, "inventory_errors": errors}


def _result_failure(root, prefix, expected, result, exc, *, publication_policy=None):
    i = result["initial_index"]
    return artifacts.publish_json(root, prefix + f"/failed_protocol_{i:03d}.json", {"kind": "failed_worker_result_authentication", "binding": expected, "initial_index": i, "returned_descriptor": _failure_evidence(result), "diagnostic": {"exception_type": type(exc).__name__, "message": str(exc)}, "atomic_inventory": _assigned_inventory(root, prefix, expected, i)}, policy=publication_policy)


def _published_result(root, result, expected, prefix, *, audit=False, publication_policy=None):
    i = result["initial_index"]
    if result.get("binding") != expected or type(i) is not int or not 0 <= i < SIDE:
        raise ValueError("worker result changed assigned identity")
    if result.get("kind") == "unpublished_worker_failure":
        if "publication_limit" in result:
            limit = result["publication_limit"]
            if type(limit) is not dict or set(limit) != {"path", "cap", "proposed_bytes", "reason"} or type(limit["proposed_bytes"]) is not int or limit["proposed_bytes"] < 0 or (limit["cap"] is not None and (type(limit["cap"]) is not int or limit["cap"] <= 0)) or type(limit["reason"]) is not str:
                raise ValueError("worker resource refusal observation is invalid")
            artifacts._relative(limit["path"])
            raise artifacts.PublicationLimitError(limit["path"], limit["cap"], limit["proposed_bytes"], limit["reason"])
        record = artifacts.publish_json(root, prefix + f"/worker_failure_{i:03d}.json", result, policy=publication_policy)
        return record, None
    if set(result) != {"kind", "binding", "initial_index", "task_record", "record", "clock_record", "failed"} or result["kind"] != "published_row" or type(result["failed"]) is not bool:
        raise ValueError("worker returned a full or malformed result instead of pins")
    task = artifacts.read_record(root, result["task_record"])
    if artifacts._record_path(root, result["task_record"]) != artifacts._destination(root, prefix + f"/task_{i:03d}.json") or artifacts._record_path(root, result["clock_record"]) != artifacts._destination(root, prefix + f"/clock_{i:03d}.json"):
        raise ValueError("worker returned a foreign task or clock owner")
    wanted = task["failure_path"] if result["failed"] and not audit else task["row_path"]
    if artifacts._record_path(root, result["record"]) != artifacts._destination(root, wanted) or task["binding"] != expected or task["initial_index"] != i:
        raise ValueError("worker returned another row owner")
    clock = artifacts.read_record(root, result["clock_record"])
    if clock.get("binding") != expected or clock.get("initial_index") != i or clock.get("task_record") != result["task_record"] or clock.get("row_record") != result["record"] or any(type(clock.get(k)) not in (int, float) or not math.isfinite(clock[k]) or clock[k] < 0 for k in ("worker_wall_seconds", "worker_cpu_seconds")):
        raise ValueError("worker clock binding changed")
    return result["record"], artifacts.read_record(root, result["record"])


def compute_chunk(root, sources, manifest_sha, stage, chunk, *, workers=1, fixed_rows=None, freeze_sha=None, frozen_B_rows=None, publication_policy=None):
    """Bounded row dispatch; immutable rows survive failures, gaps never gate."""
    _grid_publication_policy(root, sources, manifest_sha, stage, chunk, publication_policy, audit=False)
    _fixed_grid(stage, fixed_rows, freeze_sha)
    _frozen_B_ledger(root, sources, stage, chunk, frozen_B_rows)
    source_rows = _source_rows(sources, chunk)
    previous_record = previous = previous_rows = None
    for epoch_index in range(5):
        expected = binding(manifest_sha, stage, chunk, epoch_index)
        prefix = f"{stage}/chunk_{chunk:02d}/epoch_{epoch_index:02d}"
        try:
            existing_record, _ = record_at(root, prefix + "/epoch.json")
        except FileNotFoundError:
            existing_record = None
        if existing_record is not None:
            existing, rows = read_grid(root, existing_record, sources, manifest_sha, stage, chunk, fixed_rows=fixed_rows, freeze_sha=freeze_sha)
            if existing["previous_epoch"] != previous_record:
                raise ValueError("resumed epoch has a different predecessor")
            previous_record, previous, previous_rows = existing_record, existing, rows
            continue
        selection_record, selected = None, []
        if epoch_index == 4:
            selection = select_rescue(root, previous_record, previous, previous_rows, sources, source_rows, fixed_rows, publication_policy=publication_policy)
            try:
                selection_record, saved = record_at(root, prefix + "/rescue_selection.json.gz")
                if artifacts.json_sha256(saved) != artifacts.json_sha256(selection):
                    raise ValueError("rescue eligibility or epoch binding changed")
            except FileNotFoundError:
                selection_record = artifacts.publish_json(root, prefix + "/rescue_selection.json.gz", selection, policy=publication_policy)
            selected = selection["selected"]
            del selection
        records, pending = [], []
        for i in range(SIDE):
            row_path, checkpoint_path = prefix + f"/row_{i:03d}.json.gz", prefix + f"/checkpoint_{i:03d}.json"
            try:
                _, checkpoint = record_at(root, checkpoint_path)
            except FileNotFoundError:
                checkpoint = None
            if checkpoint is not None:
                if checkpoint != {"kind": "partial_grid_checkpoint", "binding": expected, "previous_epoch": previous_record, "B_freeze_sha256": freeze_sha, "rescue_selection": selection_record, "completed_rows": [*records, checkpoint["completed_rows"][-1]]}:
                    raise ValueError("partial checkpoint binding or ordered coverage changed")
                entry = checkpoint["completed_rows"][-1]
                row = artifacts.read_record(root, entry["record"])
                source_rows.clear()
                _row_valid(row, expected, sources, source_rows, fixed_rows, freeze_sha, previous_record)
                if previous_rows is not None:
                    _transition_valid(row, previous_rows[i], previous_record, previous, previous_rows, selected)
                if row["initial_index"] != i or entry["initial_index"] != i or pending:
                    raise ValueError("checkpoint has a hole or wrong row coordinate")
                records.append(entry)
                del row
                continue
            if artifacts._destination(root, row_path).exists():
                raise ValueError("orphan row lacks an authenticated checkpoint; preserve it for diagnosis")
            if any(artifacts._destination(root, prefix + f"/{name}_{i:03d}{suffix}").exists() for name, suffix in (("failed_row", ".json.gz"), ("worker_failure", ".json"), ("failed_protocol", ".json"), ("task", ".json"))):
                raise ValueError("failed or previously assigned row exists; no automatic scientific retry")
            pending.append(i)
        tasks = (_row_task(root, sources, expected, i, fixed_rows, freeze_sha, previous_record, previous, previous_rows, selected, frozen_B_rows=frozen_B_rows, publication_policy=publication_policy) for i in pending)
        batches = _row_batches(_publish_row_task, tasks, workers)
        try:
            for batch in batches:
                failures, resource_failures = [], []
                for result in batch:
                    i = result["initial_index"]
                    try:
                        record, row = _published_result(root, result, expected, prefix, publication_policy=publication_policy)
                    except artifacts.PublicationLimitError as exc:
                        resource_failures.append(exc)
                        continue
                    except Exception as exc:
                        failures.append(_result_failure(root, prefix, expected, result, exc, publication_policy=publication_policy))
                        continue
                    if row is None or row.get("kind") == "failed_compute_row":
                        failures.append(record)
                        continue
                    try:
                        source_rows.clear()
                        _row_valid(row, expected, sources, source_rows, fixed_rows, freeze_sha, previous_record)
                        if previous_rows is not None:
                            _transition_valid(row, previous_rows[i], previous_record, previous, previous_rows, selected)
                        if row["initial_index"] != i:
                            raise ValueError("published worker row coordinate differs")
                    except Exception as exc:
                        failures.append(artifacts.publish_json(root, prefix + f"/failed_row_{i:03d}.json.gz", {"kind": "failed_compute_row", "binding": expected, "initial_index": i, "offending_row_record": record, "exception_type": type(exc).__name__, "message": str(exc)}, policy=publication_policy))
                        continue
                    records.append({"initial_index": i, "record": record})
                    if not failures and not resource_failures and [r["initial_index"] for r in records] == list(range(i + 1)):
                        artifacts.publish_json(root, prefix + f"/checkpoint_{i:03d}.json", {"kind": "partial_grid_checkpoint", "binding": expected, "previous_epoch": previous_record, "B_freeze_sha256": freeze_sha, "rescue_selection": selection_record, "completed_rows": records}, policy=publication_policy)
                    del row
                if resource_failures:
                    raise resource_failures[0]
                if failures:
                    artifacts.publish_json(root, prefix + "/failed_epoch.json", {"kind": "failed_grid_epoch", "binding": expected, "retained_valid_rows": records, "failures": failures, "drained_batch_results": _failure_evidence(batch), "further_rows_dispatched": False}, policy=publication_policy)
                    raise ValueError("grid compute failed; detailed row diagnostic retained and active batch drained")
        finally:
            batches.close()
        if [r["initial_index"] for r in records] != list(range(SIDE)):
            raise ValueError("partial results cannot publish a complete epoch")
        value = {"schema_version": "1.0", "kind": "sequential_grid_epoch", "binding": expected, "previous_epoch": previous_record, "B_freeze_sha256": freeze_sha, "rows": records, "row_records_sha256": artifacts.json_sha256(records), "rescue_selection": selection_record}
        previous_record = artifacts.publish_json(root, prefix + "/epoch.json", value, policy=publication_policy)
        previous, previous_rows = read_grid(root, previous_record, sources, manifest_sha, stage, chunk, fixed_rows=fixed_rows, freeze_sha=freeze_sha)
    source_rows.clear()
    return previous_record


def _audit_row_impl(task, checked):
    source, source_row, value, views, config, fixed_row = task
    settings, context = source_context(source["profile"], source["r0"])
    limits = opt.SearchLimits(**config["search"])
    for b, item in enumerate(value["cells"]):
        fixed = None if fixed_row is None else fixed_row[b]
        result = certificates.validate_certificate(context, settings, source, source_row["cells"][b], item["initial"], fixed) if item["kind"] == "analytical" else rounds.audit_final(context, settings, source, source_row["cells"][b], item["initial"], item["rounds"], views[b], limits, fixed)
        _identity(result, source, source_row["cells"][b], value["binding"]["stage"], fixed)
        checked.append({"budget_index": b, "kind": item["kind"], "result": result})
    return {"schema_version": "1.0", "kind": "independent_grid_audit_row", "binding": value["binding"], "initial_index": source["total_index"], "source_row_record_sha256": artifacts.json_sha256(value), "cells": checked}


def _audit_row(task):
    completed = []
    try:
        return _audit_row_impl(task, completed)
    except Exception as exc:
        return {"kind": "failed_audit_row", "binding": task[2]["binding"], "initial_index": task[0]["total_index"], "completed_cells": completed, "diagnostic": getattr(exc, "diagnostic", {"exception_type": type(exc).__name__, "message": str(exc)})}


def _audit_row_valid(row, epoch_record, epoch, rows, sources, chunk, fixed_rows):
    if set(row) != {"schema_version", "kind", "binding", "initial_index", "source_row_record_sha256", "cells"} or row["schema_version"] != "1.0" or row["kind"] != "independent_grid_audit_row" or row["binding"] != epoch["binding"]:
        raise ValueError("audit row has a foreign identity or failed diagnostic")
    i, stage = row["initial_index"], epoch["binding"]["stage"]
    if type(i) is not int or not 0 <= i < SIDE:
        raise ValueError("invalid audit row coordinate")
    scientific_row = rows[i]
    if row["source_row_record_sha256"] != artifacts.json_sha256(scientific_row) or len(row["cells"]) != SIDE:
        raise ValueError("audit refers to different final scientific history")
    for b, cell in enumerate(row["cells"]):
        if type(cell.get("budget_index")) is not int or cell["budget_index"] != b or cell["kind"] != scientific_row["cells"][b]["kind"]:
            raise ValueError("audit changed the scientific branch or coordinate")
        result = cell["result"]
        saved = scientific_row["cells"][b]
        final = saved["rounds"][-1] if saved["rounds"] else saved["initial"]
        score = result.get("final_strict_scaled_score")
        if type(score) not in (int, float) or not math.isfinite(score) or abs(score - final["final_strict_scaled_score"]) > 1e-10:
            raise ValueError("audit strict score differs from the selected scientific result")
        if result.get("global_optimality_certified") is not False or result.get("secondary_selection_applied") is not False:
            raise ValueError("audit made an unproved optimality or secondary-selection claim")
        if cell["kind"] == "numerical":
            view = neighborhood(epoch_record, epoch, rows, i, b)
            if result.get("final_epoch") != view or result.get("final_epoch_sha256") != rounds.payload_sha256(view):
                raise ValueError("audit used stale or incomplete final neighbors")
            if result.get("initial_search_sha256") != rounds.payload_sha256(saved["initial"]) or result.get("round_sha256") != [rounds.payload_sha256(r) for r in saved["rounds"]] or result.get("search_epoch_sha256") != [r["epoch_sha256"] for r in saved["rounds"]]:
                raise ValueError("audit belongs to different initial or round search history")
            if result.get("allow_initial_only") is not False or result.get("fresh_evaluator") is not True or result.get("candidate_adopted") is not False or result.get("expected_distinct_starts") != len(result.get("starts", [])) or result.get("attempted_distinct_starts") != len(result.get("trace", [])) or result.get("history_candidates_expected") != len(result.get("history_replay", [])) or result.get("history_candidates_replayed") != len(result.get("history_replay", [])):
                raise ValueError("audit coverage counts do not match saved starts or history")
        elif result.get("certificate_sha256") != rounds.payload_sha256(saved["initial"]) or result.get("certificate_kind") != saved["initial"]["certificate_kind"] or result.get("policy") != saved["initial"]["policy"]:
            raise ValueError("analytical audit belongs to a different certificate")
        _identity(result, sources.rows[(chunk, i)], {"budget_index": b, "vaccine_budget": b / 100}, stage, None if fixed_rows is None else fixed_rows[i][b])


def summarize_audits(audit_rows, manifest_sha, stage, chunk):
    numerical = analytical = attempted = expected = 0
    gaps, direct, warnings = [], [], Counter()
    row_count = 0
    for row in audit_rows:
        if row["initial_index"] != row_count:
            raise ValueError("independent audit misses a source row")
        row_count += 1
        if row["binding"] != binding(manifest_sha, stage, chunk, 4) or len(row["cells"]) != SIDE or [c["budget_index"] for c in row["cells"]] != list(range(SIDE)):
            raise ValueError("independent audit source/coordinate coverage changed")
        for cell in row["cells"]:
            result = cell["result"]
            passed(result, audit=True)
            if cell["kind"] == "analytical":
                if result.get("fresh_certificate_proof") is not True or result["expected_distinct_starts"] != 0:
                    raise ValueError("analytical audit lacks independent proof")
                analytical += 1
            elif cell["kind"] == "numerical":
                if result.get("fresh_evaluator") is not True or result.get("candidate_adopted") is not False or result["expected_distinct_starts"] < 1 or result["history_candidates_expected"] != result["history_candidates_replayed"]:
                    raise ValueError("numerical final audit is incomplete or adopted a candidate")
                numerical += 1
            else:
                raise ValueError("unknown audit branch")
            expected += result["expected_distinct_starts"]
            attempted += result["attempted_distinct_starts"]
            gaps.append(result["scaled_gap"])
            direct.append(result["direct_reuse_scaled_gap"])
            if type(result["warnings"]) is not list or any(type(w) is not str for w in result["warnings"]):
                raise ValueError("scientific warnings require an explicit string inventory")
            warnings.update(set(result["warnings"]))
    if row_count != SIDE:
        raise ValueError("independent audit misses a source row")
    summary = {"manifest_sha256": manifest_sha, "stage": stage, "chunk_index": chunk, "status": "valid_with_warnings", "error_count": 0, "errors": [], "coverage_count": SIDE * SIDE, "numerical_coverage_count": numerical, "analytical_coverage_count": analytical, "analytical_certificate_count": analytical, "expected_starts": expected, "attempted_starts": attempted, "evaluation_failure_count": 0, "max_scaled_gap": max(gaps), "max_direct_scaled_gap": max(direct)}
    return summary, dict(sorted(warnings.items()))


def audit_chunk(root, sources, manifest_sha, stage, chunk, epoch_record, *, workers=1, fixed_rows=None, freeze_sha=None, frozen_B_rows=None, publication_policy=None):
    """Independent workers receive pins/compact views and publish one row each."""
    _grid_publication_policy(root, sources, manifest_sha, stage, chunk, publication_policy, audit=True)
    _frozen_B_ledger(root, sources, stage, chunk, frozen_B_rows)
    epoch, rows = read_grid(root, epoch_record, sources, manifest_sha, stage, chunk, fixed_rows=fixed_rows, freeze_sha=freeze_sha)
    if epoch["binding"]["epoch_index"] != 4:
        raise ValueError("independent acceptance requires the final declared epoch")
    prefix, retained, pending = f"{stage}/chunk_{chunk:02d}/audit", {}, []
    try:
        existing, _ = record_at(root, prefix + "/audit.json")
    except FileNotFoundError:
        existing = None
    if existing is not None:
        read_audit(root, existing, epoch_record, sources, manifest_sha, stage, chunk, fixed_rows=fixed_rows, freeze_sha=freeze_sha)
        return existing
    for i in range(SIDE):
        try:
            record, row = record_at(root, prefix + f"/row_{i:03d}.json.gz")
        except FileNotFoundError:
            if any(artifacts._destination(root, prefix + f"/{name}_{i:03d}.json").exists() for name in ("task", "worker_failure", "failed_protocol")):
                raise ValueError("previously assigned audit row cannot be automatically retried")
            pending.append(i)
            continue
        _audit_row_valid(row, epoch_record, epoch, rows, sources, chunk, fixed_rows)
        if row["initial_index"] != i:
            raise ValueError("resumed audit row coordinate changed")
        for cell in row["cells"]:
            passed(cell["result"], audit=True)
        retained[i] = record
        del row
    tasks = (_row_task(root, sources, epoch["binding"], i, fixed_rows, freeze_sha, epoch_record, epoch, rows, [], audit=True, frozen_B_rows=frozen_B_rows, publication_policy=publication_policy) for i in pending)
    batches = _row_batches(_publish_row_task, tasks, workers)
    try:
        for batch in batches:
            failures, resource_failures = [], []
            for result in batch:
                i = result["initial_index"]
                try:
                    record, row = _published_result(root, result, epoch["binding"], prefix, audit=True, publication_policy=publication_policy)
                except artifacts.PublicationLimitError as exc:
                    resource_failures.append(exc)
                    continue
                except Exception as exc:
                    failure_record = _result_failure(root, prefix, epoch["binding"], result, exc, publication_policy=publication_policy)
                    failures.append({"record": failure_record, "exception_type": type(exc).__name__, "message": str(exc)})
                    continue
                retained[i] = record
                try:
                    if row is None:
                        raise ValueError("audit worker did not publish its scientific result")
                    _audit_row_valid(row, epoch_record, epoch, rows, sources, chunk, fixed_rows)
                    if row["initial_index"] != i:
                        raise ValueError("published audit row coordinate differs")
                    for cell in row["cells"]:
                        passed(cell["result"], audit=True)
                except Exception as exc:
                    failures.append({"record": record, "exception_type": type(exc).__name__, "message": str(exc)})
                del row
            if resource_failures:
                raise resource_failures[0]
            if failures:
                artifacts.publish_json(root, prefix + "/failed_audit.json", {"kind": "failed_independent_audit", "epoch_record": epoch_record, "failures": failures, "retained_rows": [v for _, v in sorted(retained.items())], "drained_batch_results": _failure_evidence(batch), "further_rows_dispatched": False}, policy=publication_policy)
                raise ValueError("independent audit hard gate failed; detailed active-batch results retained")
    finally:
        batches.close()
    if set(retained) != set(range(SIDE)):
        raise ValueError("partial audit cannot publish a complete acceptance record")
    records = [{"initial_index": i, "record": retained[i]} for i in range(SIDE)]
    summary, warnings = summarize_audits(streamed.RecordRows(root, records), manifest_sha, stage, chunk)
    value = {"schema_version": "1.0", "kind": "independent_grid_audit", "binding": epoch["binding"], "epoch_record": epoch_record, "B_freeze_sha256": freeze_sha, "rows": records, "summary": summary, "warning_counts": warnings, "warning_count_basis": "number_of_cells_with_each_warning", "full_grid_acceptance": False}
    return artifacts.publish_json(root, prefix + "/audit.json", value, policy=publication_policy)


def audit_header(root, audit_record, epoch_record, epoch, freeze_sha):
    """Check metadata/ledger binding only; this is not scientific acceptance."""
    value = artifacts.read_record(root, audit_record)
    if set(value) != {"schema_version", "kind", "binding", "epoch_record", "B_freeze_sha256", "rows", "summary", "warning_counts", "warning_count_basis", "full_grid_acceptance"} or value["kind"] != "independent_grid_audit" or value["schema_version"] != "1.0" or value["binding"] != epoch["binding"] or value["epoch_record"] != epoch_record or value["B_freeze_sha256"] != freeze_sha or value["full_grid_acceptance"] is not False or value["warning_count_basis"] != "number_of_cells_with_each_warning":
        raise ValueError("independent audit prerequisite binding changed")
    if epoch["binding"]["epoch_index"] != 4 or len(value["rows"]) != SIDE or [r["initial_index"] for r in value["rows"]] != list(range(SIDE)):
        raise ValueError("independent audit row ledger incomplete or nonfinal")
    for entry in value["rows"]:
        if set(entry) != {"initial_index", "record"} or type(entry["initial_index"]) is not int:
            raise ValueError("unknown audit row ledger schema")
        artifacts._record_path(root, entry["record"])
    return value


def read_audit(root, audit_record, epoch_record, sources, manifest_sha, stage, chunk, *, fixed_rows=None, freeze_sha=None):
    epoch, rows = read_grid(root, epoch_record, sources, manifest_sha, stage, chunk, fixed_rows=fixed_rows, freeze_sha=freeze_sha)
    value = audit_header(root, audit_record, epoch_record, epoch, freeze_sha)
    def checked_rows():
        for i, row in enumerate(streamed.RecordRows(root, value["rows"])):
            _audit_row_valid(row, epoch_record, epoch, rows, sources, chunk, fixed_rows)
            if row["initial_index"] != i:
                raise ValueError("audit row coordinate differs from ordered ledger")
            yield row
    summary, warnings = summarize_audits(checked_rows(), manifest_sha, stage, chunk)
    if value["summary"] != summary or value["warning_counts"] != warnings:
        raise ValueError("saved audit summary differs from its cells")
    return value, rows
