"""Continue final policies on the two-dimensional grid without rewriting seeds."""
from __future__ import annotations

import argparse
from copy import deepcopy
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from .configuration import expected_rows, safe_write_path
from .engine import source_context
from .io import write_csv_gz_atomic, write_json_atomic, write_json_gz_atomic
from .refinement_configuration import DEFAULT_CONFIG, ROOT, load_settings, load_manifest, manifest_sha256, seed_binding, verify_manifest
from .run import summary_record as original_summary_record
from .validation import validate_cell_methods, _close
from experiments.first_opt_screening_dynamics.io import sha256_file


def read_json(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def row_path(settings, source, *, seed=False):
    owner = settings.seed_root if seed else settings.output_root
    path = owner / "rows" / f"chunk_{source['chunk_index']:02d}" / f"{source['row_id']}.json.gz"
    return path if seed else safe_write_path(path)


def binding(settings):
    return {"manifest_sha256": manifest_sha256(settings), **seed_binding(settings)}


def check_binding(settings, record):
    if any(record.get(k) != v for k, v in binding(settings).items()):
        raise ValueError("refinement receipt has inconsistent provenance")


def require_gate(settings, name):
    result = read_json(settings.output_root / name)
    check_binding(settings, result)
    if result.get("error_count") != 0 or result.get("status") not in ("valid", "valid_with_warnings"):
        raise ValueError(f"refinement requires a passed {name}")
    return result


def load_prepared(settings):
    gate = require_gate(settings, "preflight.json")
    prepared_path = settings.output_root / "prepared.json.gz"
    if gate["prepared_sha256"] != sha256_file(prepared_path) or gate["adoption_sha256"] != sha256_file(settings.output_root / "adoption.json"):
        raise ValueError("prepared refinement sources or seed-adoption record changed")
    adoption = require_gate(settings, "adoption.json")
    if adoption["seed_row_digests"] != load_manifest(settings)["seed_row_digests"]:
        raise ValueError("seed-adoption digest map differs from the submitted manifest")
    prepared = read_json(prepared_path)
    check_binding(settings, prepared)
    if [x["row_id"] for x in prepared["rows"]] != [x["row_id"] for x in expected_rows(settings)] or set(adoption["seed_row_digests"]) != set(x["row_id"] for x in expected_rows(settings)):
        raise ValueError("refinement source grid is incomplete")
    return prepared


def _check_seed_row(task):
    path, source, digest = task
    if sha256_file(Path(path)) != digest:
        raise ValueError(f"validated seed row changed: {source['row_id']}")
    row = read_json(path)
    if row["source"] != source or row["row_id"] != source["row_id"] or row["stage"] != "final" or [c["budget_index"] for c in row["cells"]] != list(range(101)):
        raise ValueError("seed final-row identity mismatch")
    return source["row_id"], digest


def preflight(settings, manifest, workers=1):
    started = time.perf_counter()
    verify_manifest(settings, manifest)
    seed = read_json(settings.seed_root / "prepared.json.gz")
    if seed["manifest_sha256"] != settings.pins["generation_manifest_sha256"] or [x["row_id"] for x in seed["rows"]] != manifest["expected_row_ids"]:
        raise ValueError("seed prepared grid mismatch")
    tasks = [(str(row_path(settings, s, seed=True)), s, manifest["seed_row_digests"][s["row_id"]]) for s in seed["rows"]]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            checked = dict(pool.map(_check_seed_row, tasks, chunksize=1))
    else:
        checked = dict(map(_check_seed_row, tasks))
    adoption = {"schema_version": "1.0", "status": "valid", "error_count": 0, **binding(settings), "row_count": 3636, "cell_count": 367236,
                "seed_root": settings.seed_root.relative_to(ROOT).as_posix(), "seed_row_digests": checked,
                "contract": "Original validated final rows are immutable seeds, not products of the new refinement code."}
    prepared = {**binding(settings), "rows": seed["rows"], "source_warnings": seed.get("source_warnings", [])}
    write_json_atomic(settings.output_root / "adoption.json", adoption)
    write_json_gz_atomic(settings.output_root / "prepared.json.gz", prepared)
    gate = {"status": "valid_with_warnings", "error_count": 0, "errors": [], **binding(settings), "row_count": 3636, "cell_count": 367236,
            "prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz"), "adoption_sha256": sha256_file(settings.output_root / "adoption.json"),
            "source_warnings": prepared["source_warnings"], "elapsed_seconds": time.perf_counter() - started,
            "note": "Seed search-limit warnings remain historical; new local-neighbor stability is checked separately."}
    write_json_atomic(settings.output_root / "preflight.json", gate)
    return gate


def chunk_sources(settings, chunk_index):
    return [s for s in load_prepared(settings)["rows"] if s["chunk_index"] == chunk_index]


def read_seed_rows(settings, manifest, sources):
    result = []
    for source in sources:
        path = row_path(settings, source, seed=True)
        _check_seed_row((path, source, manifest["seed_row_digests"][source["row_id"]]))
        result.append(read_json(path))
    return result


def initialize_seed_cells(settings, seed_rows):
    """Start v3 accounting at the accepted v2 policy, retaining v2 diagnostics."""
    cells = deepcopy([row["cells"] for row in seed_rows])
    if settings.version == "v3_refinement":
        for row in cells:
            for cell in row:
                if "seed_refinement_diagnostics" in cell or "grid_refinement" not in cell:
                    raise ValueError("v3 requires an unmodified v2 refinement seed")
                cell["seed_refinement_diagnostics"] = {"version": "v2_refinement", "generation_manifest_sha256": settings.pins["generation_manifest_sha256"], "grid_refinement": cell.pop("grid_refinement")}
    return cells


def check_local_audit(audit, cells, acceptance_tolerance):
    from .grid_refinement import neighbor_coordinates

    expected = {(i, j) for i, row in enumerate(cells) for j, cell in enumerate(row) if cell["chosen_method"] != "analytic_sufficient"}
    lookup = {(item["row_index"], item["budget_column"]): item for item in audit["cells"]}
    total = sum(len(row) for row in cells)
    if audit.get("local_optimization") is not True or len(lookup) != len(audit["cells"]) or set(lookup) != expected or audit.get("coverage_count") != len(expected) or audit.get("skipped_sufficient_count") != total - len(expected):
        raise ValueError("unconditional local audit did not cover every shortage cell exactly once")
    for item in audit["cells"]:
        if item["comparisons"] != len(neighbor_coordinates(item["row_index"], item["budget_column"], len(cells), len(cells[0]))):
            raise ValueError("local audit omitted an adjacent policy start")
        gap = item["scaled_gap"]
        if not np.isfinite(gap) or gap < 0 or gap > acceptance_tolerance:
            raise ValueError("local audit retains an improving reoptimized policy")
        expected_starts = item.get("local_expected_starts")
        if isinstance(expected_starts, bool) or not isinstance(expected_starts, int) or not 1 <= expected_starts <= item["comparisons"] + 1:
            raise ValueError("local audit lacks the distinct-start coverage certificate")
        if isinstance(item.get("local_starts_attempted"), bool) or not isinstance(item.get("local_starts_attempted"), int) or item["local_starts_attempted"] != expected_starts or item.get("evaluation_failure_count") != 0:
            raise ValueError("local audit omitted optimization or encountered numerical failures")
        if not isinstance(item.get("local_unsuccessful_count"), int) or item["local_unsuccessful_count"] < 0:
            raise ValueError("local audit omitted unsuccessful-search diagnostics")
    maximum = max((x["scaled_gap"] for x in audit["cells"]), default=0.0)
    if not np.isfinite(audit.get("max_scaled_gap", np.nan)) or audit["max_scaled_gap"] != maximum or audit.get("evaluation_failure_count") != 0 or audit.get("comparison_count") != sum(x["comparisons"] for x in audit["cells"]):
        raise ValueError("local audit summary does not match its complete cell records")
    return lookup


def check_local_gate(gate, cell_count, acceptance_tolerance):
    gap = gate.get("max_local_scaled_gap", np.nan)
    if not np.isfinite(gap) or gap < 0 or gap > acceptance_tolerance:
        raise ValueError("unconditional local-search acceptance gap is invalid")
    names = ("coverage_count", "expected_count", "comparison_count", "skipped_sufficient_count", "unsuccessful_count", "evaluation_failure_count")
    for name in names:
        value = gate.get("local_audit_" + name)
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError("local-search acceptance counts are incomplete")
    if gate["local_audit_coverage_count"] != gate["local_audit_expected_count"] or gate["local_audit_coverage_count"] + gate["local_audit_skipped_sufficient_count"] != cell_count or gate["local_audit_comparison_count"] < gate["local_audit_coverage_count"] or gate["local_audit_evaluation_failure_count"] != 0:
        raise ValueError("local-search acceptance lacks complete numerical coverage")


def check_strong_coverage(diagnostics):
    coordinates = diagnostics.get("strong_search_coordinates", [])
    if diagnostics.get("strong_search_coverage_complete") is not True or len(coordinates) != diagnostics.get("suspicious_cell_count") or len({(c["row_index"], c["budget_column"]) for c in coordinates}) != len(coordinates):
        raise ValueError("v3 did not strongly search all suspicious cells")


def compute(settings, manifest, chunk_index, workers=1):
    from .grid_refinement import refine_grid, audit_grid_neighbors, audit_grid_local_search

    verify_manifest(settings, manifest)
    sources = chunk_sources(settings, chunk_index)
    if len(sources) != 101:
        raise ValueError("each refinement chunk must contain one complete intensity grid")
    receipt_path = settings.log_root / "chunks" / f"chunk_{chunk_index:02d}.json"
    if receipt_path.exists():
        receipt = read_json(receipt_path)
        check_binding(settings, receipt)
        if receipt.get("status") == "complete_pending_validation" and all(sha256_file(row_path(settings, s)) == receipt["row_digests"][s["row_id"]] for s in sources):
            if settings.version == "v3_refinement":
                check_strong_coverage(receipt["diagnostics"])
                check_local_audit(receipt["local_audit"], [read_json(row_path(settings, s))["cells"] for s in sources], settings.refinement["acceptance_scaled_tolerance"])
            return receipt
        raise ValueError("existing chunk receipt is inconsistent; diagnose before retry")
    started = time.perf_counter()
    seed_rows = read_seed_rows(settings, manifest, sources)
    cells = initialize_seed_cells(settings, seed_rows)
    seed_digests = {s["row_id"]: manifest["seed_row_digests"][s["row_id"]] for s in sources}
    checkpoint = settings.output_root / "checkpoints" / f"chunk_{chunk_index:02d}.json.gz"
    prior_elapsed = 0.0
    prior_invocations = []
    if checkpoint.exists():
        saved = read_json(checkpoint)
        check_binding(settings, saved)
        if saved["seed_row_digests"] != seed_digests or saved["chunk_index"] != chunk_index or len(saved["cells"]) != 101 or any(len(row) != 101 for row in saved["cells"]):
            raise ValueError("invalid refinement checkpoint")
        cells = saved["cells"]
        prior_elapsed = saved["elapsed_seconds"]
        prior_invocations = saved.get("prior_invocations", []) + [saved["diagnostics"]]
    source_settings, context = source_context(sources[0]["profile"], sources[0]["r0"])

    def save_progress(grid, diagnostics):
        write_json_gz_atomic(checkpoint, {**binding(settings), "chunk_index": chunk_index, "seed_row_digests": seed_digests, "cells": grid, "diagnostics": diagnostics, "prior_invocations": prior_invocations, "elapsed_seconds": prior_elapsed + time.perf_counter() - started})
        print(json.dumps({"chunk_index": chunk_index, "progress": diagnostics.get("stage", "round"), "elapsed_seconds": time.perf_counter() - started}), flush=True)

    cells, diagnostics = refine_grid(context, source_settings, sources, cells, settings.search, settings.refinement, workers=workers, checkpoint_callback=save_progress)
    diagnostics["prior_invocations"] = prior_invocations
    diagnostics["resume_count"] = len(prior_invocations)
    diagnostics["budget_scope"] = "Round and strong-cell limits are per invocation. Restarted work retains previous policies, per-cell diagnostics and elapsed work; all attempts remain in scheduler accounting."
    audit = audit_grid_neighbors(context, source_settings, sources, cells, settings.search, settings.refinement, workers=workers)
    lookup = {(c["row_index"], c["budget_column"]): c for c in audit["cells"]}
    local_audit = audit_grid_local_search(context, source_settings, sources, cells, settings.search, settings.refinement, workers=workers) if settings.version == "v3_refinement" else None
    local_lookup = {(c["row_index"], c["budget_column"]): c for c in local_audit["cells"]} if local_audit is not None else {}
    digests = {}
    for i, (source, row_cells) in enumerate(zip(sources, cells, strict=True)):
        for j, cell in enumerate(row_cells):
            detail = cell.setdefault("grid_refinement", {})
            detail["seed_objective_per_capita"] = seed_rows[i]["cells"][j]["joint"]["objective_per_capita"]
            detail["final_neighbor_scaled_gap"] = lookup.get((i, j), {}).get("scaled_gap", 0.0)
            detail["final_policy_jump"] = lookup.get((i, j), {}).get("policy_jump", 0.0)
            if local_audit is not None:
                local = local_lookup.get((i, j), {})
                detail["final_local_scaled_gap"] = local.get("scaled_gap", 0.0)
                detail["final_local_starts_attempted"] = local.get("local_starts_attempted", 0)
                detail["final_local_expected_starts"] = local.get("local_expected_starts", 0)
                detail["final_local_unsuccessful_count"] = local.get("local_unsuccessful_count", 0)
        record = {"schema_version": "1.0", "stage": "final", **binding(settings), "row_id": source["row_id"], "source": source,
                  "seed_row_sha256": seed_digests[source["row_id"]], "cells": row_cells}
        path = row_path(settings, source)
        write_json_gz_atomic(path, record)
        digests[source["row_id"]] = sha256_file(path)
    receipt = {"status": "complete_pending_validation", **binding(settings), "chunk_index": chunk_index, "row_count": 101, "cell_count": 10201,
               "row_digests": digests, "elapsed_seconds": prior_elapsed + time.perf_counter() - started, "workers": workers, "diagnostics": diagnostics, "neighbor_audit": audit}
    if local_audit is not None:
        receipt["local_audit"] = local_audit
    write_json_atomic(receipt_path, receipt)
    if local_audit is not None:
        check_strong_coverage(diagnostics)
        check_local_audit(local_audit, cells, settings.refinement["acceptance_scaled_tolerance"])
    return {k: v for k, v in receipt.items() if k not in ("row_digests", "neighbor_audit", "local_audit", "diagnostics")}


def check_seed_retention(cells, seed_cells, score_scale, seed_manifest=None):
    if len(cells) != len(seed_cells):
        raise ValueError("refinement changed the seed coordinate count")
    for cell, seed in zip(cells, seed_cells, strict=True):
        if cell["budget_index"] != seed["budget_index"] or cell["vaccine_budget"] != seed["vaccine_budget"]:
            raise ValueError("refinement changed a seed budget")
        for method in ("vaccine_only", "sequential"):
            if cell[method] != seed[method]:
                raise ValueError("refinement changed a fixed comparator")
        if cell["joint"]["objective_per_capita"] > seed["joint"]["objective_per_capita"] + 1e-10 * score_scale:
            raise ValueError("refinement worsened a validated seed policy")
        if seed["chosen_method"] == "analytic_sufficient" and cell["joint"] != seed["joint"]:
            raise ValueError("refinement changed the analytical sufficient-vaccine policy")
        for key in ("repeat_scaled_scores", "repeat_scaled_spread"):
            if cell[key] != seed[key]:
                raise ValueError("historical seed search diagnostics were rewritten")
        if not set(seed["search_warnings"]).issubset(cell["search_warnings"]):
            raise ValueError("historical search warnings were removed")
        _close(cell["grid_refinement"]["seed_objective_per_capita"], seed["joint"]["objective_per_capita"], "refinement seed burden", atol=1e-12)
        if "grid_refinement" in seed:
            historical = cell.get("seed_refinement_diagnostics", {})
            if historical.get("version") != "v2_refinement" or historical.get("grid_refinement") != seed["grid_refinement"] or (seed_manifest is not None and historical.get("generation_manifest_sha256") != seed_manifest):
                raise ValueError("historical v2 refinement diagnostics were rewritten")


def check_refinement_diagnostics(cell, score_scale, agreement_tolerance):
    detail = cell["grid_refinement"]
    if cell["chosen_method"] == "analytic_sufficient":
        return
    trace = detail["solver_trace"]
    limit_count = sum(t["mode"] == "joint_de" and not t["success"] for t in trace)
    local_count = sum(t["mode"] != "joint_de" and not t["success"] for t in trace)
    if detail["search_limit_count"] != limit_count or detail["local_unsuccessful_count"] != local_count or detail.get("global_optimality_certified") is not False:
        raise ValueError("refinement solver diagnostics are inconsistent")
    spreads = []
    for run in detail["strong_search_runs"]:
        scores = np.asarray(run["repeat_scaled_scores"], dtype=float)
        if scores.ndim != 1 or not np.isfinite(scores).all():
            raise ValueError("refinement repeat scores are not finite")
        spread = float(np.ptp(scores)) if scores.size else 0.0
        _close(run["repeat_scaled_spread"], spread, "refinement repeat spread", atol=1e-12)
        spreads.append(spread)
    spread = max(spreads, default=0.0)
    _close(detail["strong_repeat_scaled_spread"], spread, "refinement maximum repeat spread", atol=1e-12)
    expected = []
    for condition, warning in ((limit_count > 0, "grid_refinement_DE_search_limit"), (local_count > 0, "grid_refinement_local_search_unsuccessful"), (spread > agreement_tolerance, "grid_refinement_independent_repeat_disagreement"), (detail["evaluation_failure_count"] > 0, "grid_refinement_numerical_evaluation_failure")):
        if condition: expected.append(warning)
    if detail["warnings"] != expected or (detail["evaluation_failure_count"] > 0 and not detail["evaluation_failure_messages"]):
        raise ValueError("refinement search warnings were discarded or invented")
    _close(detail["total_scaled_improvement"] * score_scale, detail["seed_objective_per_capita"] - cell["joint"]["objective_per_capita"], "cumulative refinement improvement", atol=1e-10 * score_scale)


def _validate_chunk(task):
    from .grid_refinement import audit_grid_neighbors, audit_grid_local_search

    config, chunk_index = task
    settings = load_settings(config)
    manifest = load_manifest(settings)
    sources = chunk_sources(settings, chunk_index)
    source_settings, context = source_context(sources[0]["profile"], sources[0]["r0"])
    seed_rows = read_seed_rows(settings, manifest, sources)
    cells, checks, digests = [], [], {}
    for source, seed in zip(sources, seed_rows, strict=True):
        path = row_path(settings, source)
        row = read_json(path)
        check_binding(settings, row)
        if row["source"] != source or row["stage"] != "final" or row["row_id"] != source["row_id"] or row["seed_row_sha256"] != manifest["seed_row_digests"][source["row_id"]]:
            raise ValueError("refined row source/seed identity mismatch")
        checks.append(validate_cell_methods(row["cells"], source, settings.budgets))
        check_seed_retention(row["cells"], seed["cells"], float(sum(context.objective_weights[source["objective"]])), settings.pins["generation_manifest_sha256"])
        for cell in row["cells"]:
            check_refinement_diagnostics(cell, float(sum(context.objective_weights[source["objective"]])), settings.search["agreement_scaled_tolerance"])
        cells.append(row["cells"])
        digests[source["row_id"]] = sha256_file(path)
    audit = audit_grid_neighbors(context, source_settings, sources, cells, settings.search, settings.refinement, workers=1)
    for item in audit["cells"]:
        saved = cells[item["row_index"]][item["budget_column"]]["grid_refinement"]
        _close(saved["final_neighbor_scaled_gap"], item["scaled_gap"], "saved neighbor dominance audit", atol=1e-10)
        _close(saved["final_policy_jump"], item["policy_jump"], "saved neighbor policy jump", atol=1e-10)
    if audit["max_scaled_gap"] > settings.refinement["acceptance_scaled_tolerance"]:
        raise ValueError(f"chunk {chunk_index} retains a neighbor-dominated policy: scaled gap={audit['max_scaled_gap']}")
    result = {"chunk_index": chunk_index, "row_digests": digests, "checks": checks, "neighbor_audit": {k: v for k, v in audit.items() if k != "cells"},
              "refinement_warning_cells": sum(bool(c.get("grid_refinement", {}).get("warnings", [])) for row in cells for c in row)}
    if settings.version == "v3_refinement":
        receipt = read_json(settings.log_root / "chunks" / f"chunk_{chunk_index:02d}.json")
        check_binding(settings, receipt)
        if receipt["row_digests"] != digests or receipt["status"] != "complete_pending_validation":
            raise ValueError("v3 chunk receipt does not identify the validated rows")
        check_strong_coverage(receipt["diagnostics"])
        check_local_audit(receipt["local_audit"], cells, settings.refinement["acceptance_scaled_tolerance"])
        local_audit = audit_grid_local_search(context, source_settings, sources, cells, settings.search, settings.refinement, workers=1)
        checked = check_local_audit(local_audit, cells, settings.refinement["acceptance_scaled_tolerance"])
        for (i, j), item in checked.items():
            detail = cells[i][j]["grid_refinement"]
            _close(detail["final_local_scaled_gap"], item["scaled_gap"], "saved unconditional local audit", atol=1e-10)
            if detail["final_local_starts_attempted"] != item["local_starts_attempted"] or detail["final_local_expected_starts"] != item["local_expected_starts"] or detail["final_local_unsuccessful_count"] != item["local_unsuccessful_count"]:
                raise ValueError("saved local audit search diagnostics changed")
        result["local_audit"] = {k: v for k, v in local_audit.items() if k != "cells"}
        result["local_audit"]["local_unsuccessful_count"] = sum(x["local_unsuccessful_count"] for x in local_audit["cells"])
        result["local_audit_expected_count"] = sum(c["chosen_method"] != "analytic_sufficient" for row in cells for c in row)
    return result


def validate_cells(settings, manifest, workers=1):
    verify_manifest(settings, manifest)
    load_prepared(settings)
    result = {"status": "invalid", "error_count": 0, "errors": [], **binding(settings), "row_count": 0, "cell_count": 0, "row_digests": {},
              "maximum_replay_error": 0.0, "maximum_equation_residual": 0.0, "max_neighbor_scaled_gap": 0.0,
              "search_warning_count": 0, "refinement_warning_cells": 0, "chunks": []}
    if settings.version == "v3_refinement":
        result.update(max_local_scaled_gap=0.0, local_audit_coverage_count=0, local_audit_expected_count=0, local_audit_comparison_count=0, local_audit_skipped_sufficient_count=0, local_audit_unsuccessful_count=0, local_audit_evaluation_failure_count=0)
    tasks = [(str(settings.config_path), i) for i in range(36)]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = [(i, pool.submit(_validate_chunk, task)) for i, task in enumerate(tasks)]
        for index, future in futures:
            try:
                checked = future.result()
                result["row_digests"].update(checked["row_digests"])
                result["row_count"] += len(checked["checks"])
                result["cell_count"] += sum(x["cell_count"] for x in checked["checks"])
                result["search_warning_count"] += sum(x["warning_count"] for x in checked["checks"])
                result["refinement_warning_cells"] += checked["refinement_warning_cells"]
                result["max_neighbor_scaled_gap"] = max(result["max_neighbor_scaled_gap"], checked["neighbor_audit"]["max_scaled_gap"])
                for name in ("maximum_replay_error", "maximum_equation_residual"):
                    result[name] = max(result[name], max(x[name] for x in checked["checks"]))
                result["chunks"].append({"chunk_index": index, **checked["neighbor_audit"]})
                if settings.version == "v3_refinement":
                    local = checked["local_audit"]
                    result["max_local_scaled_gap"] = max(result["max_local_scaled_gap"], local["max_scaled_gap"])
                    result["local_audit_expected_count"] += checked["local_audit_expected_count"]
                    for key in ("coverage_count", "comparison_count", "skipped_sufficient_count", "evaluation_failure_count"):
                        result["local_audit_" + key] += local[key]
                    result["local_audit_unsuccessful_count"] += local.get("local_unsuccessful_count", 0)
                    result["chunks"][-1]["local_audit"] = local
            except Exception as exc:
                result["error_count"] += 1
                result["errors"].append(f"chunk {index}: {type(exc).__name__}: {exc}")
    if result["row_count"] != 3636 or result["cell_count"] != 367236:
        result["error_count"] += 1
        result["errors"].append("validated grid is incomplete")
    if settings.version == "v3_refinement":
        try:
            check_local_gate(result, 367236, settings.refinement["acceptance_scaled_tolerance"])
        except ValueError as exc:
            result["error_count"] += 1
            result["errors"].append(str(exc))
    result["status"] = "invalid" if result["error_count"] else "valid_with_warnings"
    result["quality_note"] = "Historical optimizer warnings remain. Final feasible neighbor dominance is independently bounded; global optimality and unique/smooth allocation are not certified."
    if settings.version == "v3_refinement":
        result["quality_note"] = "Historical v1/v2 warnings remain. All shortage cells pass independent unconditional incumbent-plus-neighbor local reoptimization and direct-neighbor gates; finite search does not certify global optimality or allocation uniqueness."
    write_json_atomic(settings.output_root / "cells_validation.json", result)
    if result["error_count"]:
        raise RuntimeError(f"refinement cell validation failed: {result['errors']}")
    return {k: v for k, v in result.items() if k not in ("row_digests", "chunks")}


def summary_record(source, cell):
    result = original_summary_record(source, cell)
    detail = cell["grid_refinement"]
    result.update(seed_joint_final=detail["seed_objective_per_capita"], refinement_gain=detail["seed_objective_per_capita"] - cell["joint"]["objective_per_capita"],
                  final_neighbor_scaled_gap=detail["final_neighbor_scaled_gap"], final_policy_jump=detail["final_policy_jump"],
                  refinement_warning_count=len(detail.get("warnings", [])))
    if "final_local_scaled_gap" in detail:
        result.update(final_local_scaled_gap=detail["final_local_scaled_gap"], final_local_starts_attempted=detail["final_local_starts_attempted"], final_local_expected_starts=detail["final_local_expected_starts"], final_local_unsuccessful_count=detail["final_local_unsuccessful_count"])
    return result


def validated_rows(settings, gate):
    for source in load_prepared(settings)["rows"]:
        path = row_path(settings, source)
        if gate["row_digests"].get(source["row_id"]) != sha256_file(path):
            raise ValueError("validated refinement row changed")
        record = read_json(path)
        check_binding(settings, record)
        yield source, record


def aggregate(settings, manifest):
    verify_manifest(settings, manifest)
    gate = require_gate(settings, "cells_validation.json")
    first_source, first_row = next(validated_rows(settings, gate))
    fields = list(summary_record(first_source, first_row["cells"][0]))
    def records():
        for source, row in validated_rows(settings, gate):
            yield from (summary_record(source, cell) for cell in row["cells"])
    summary = settings.output_root / "summary.csv.gz"
    count = write_csv_gz_atomic(summary, records(), fields)
    if count != 367236:
        raise ValueError("aggregate row count mismatch")
    metadata = {"status": "aggregated_pending_validation", **binding(settings), "row_count": 3636, "cell_count": count, "summary_rows": count,
                "summary_sha256": sha256_file(summary), "cells_validation_sha256": sha256_file(settings.output_root / "cells_validation.json"),
                "prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz"), "search": settings.search, "refinement": settings.refinement,
                "global_optimality_certified": False, "secondary_selection_applied": False}
    write_json_atomic(settings.output_root / "run_metadata.json", metadata)
    return metadata


def validate_aggregate(settings, manifest, *, check_only=False):
    verify_manifest(settings, manifest)
    gate = require_gate(settings, "cells_validation.json")
    if settings.version == "v3_refinement":
        check_local_gate(gate, 367236, settings.refinement["acceptance_scaled_tolerance"])
    require_gate(settings, "adoption.json")
    path = settings.output_root / "summary.csv.gz"
    metadata = read_json(settings.output_root / "run_metadata.json")
    check_binding(settings, metadata)
    expected = {"summary_sha256": sha256_file(path), "cells_validation_sha256": sha256_file(settings.output_root / "cells_validation.json"), "prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz"), "row_count": 3636, "cell_count": 367236, "summary_rows": 367236}
    if any(metadata.get(k) != v for k, v in expected.items()):
        raise ValueError("aggregate metadata changed")
    frame = pd.read_csv(path, keep_default_na=False)
    if len(frame) != 367236 or frame.duplicated(["row_id", "budget_index"]).any():
        raise ValueError("aggregate grid is incomplete or duplicated")
    frame = frame.set_index(["row_id", "budget_index"], drop=False)
    count = 0
    for source, row in validated_rows(settings, gate):
        values = pd.DataFrame([summary_record(source, cell) for cell in row["cells"]])
        actual = frame.loc[[(source["row_id"], c["budget_index"]) for c in row["cells"]]]
        if set(actual.columns) != set(values.columns):
            raise ValueError("refined aggregate schema changed")
        for field in values:
            if pd.api.types.is_numeric_dtype(values[field]):
                _close(actual[field].to_numpy(), values[field].to_numpy(), field, atol=1e-10, rtol=1e-10)
            elif not np.array_equal(actual[field].astype(str).to_numpy(), values[field].astype(str).to_numpy()):
                raise ValueError(f"aggregate value mismatch: {field}")
        count += len(row["cells"])
    if count != 367236:
        raise ValueError("aggregate source count mismatch")
    receipt = {"status": "valid_with_warnings", "error_count": 0, "errors": [], **binding(settings), **expected,
               "maximum_replay_error": gate["maximum_replay_error"], "maximum_equation_residual": gate["maximum_equation_residual"],
               "max_neighbor_scaled_gap": gate["max_neighbor_scaled_gap"], "search_warning_count": gate["search_warning_count"],
               "refinement_warning_cells": gate["refinement_warning_cells"], "quality_note": gate["quality_note"]}
    if settings.version == "v3_refinement":
        receipt.update({key: value for key, value in gate.items() if key == "max_local_scaled_gap" or key.startswith("local_audit_")})
    if check_only:
        if require_gate(settings, "validation.json") != receipt:
            raise ValueError("local check-only differs from saved final gate")
    else:
        write_json_atomic(settings.output_root / "validation.json", receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--stage", required=True, choices=("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--chunk-index", type=int)
    parser.add_argument("--chunk-count", type=int, default=36)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    if args.workers < 1 or args.chunk_count != 36 or (args.check_only and args.stage != "validate-aggregate"):
        parser.error("invalid worker/chunk/check-only settings")
    settings = load_settings(args.config)
    manifest = load_manifest(settings)
    if args.stage == "preflight": result = preflight(settings, manifest, args.workers)
    elif args.stage == "compute":
        if args.chunk_index is None or not 0 <= args.chunk_index < 36: parser.error("compute requires a chunk index 0..35")
        result = compute(settings, manifest, args.chunk_index, args.workers)
    elif args.stage == "validate-cells": result = validate_cells(settings, manifest, args.workers)
    elif args.stage == "aggregate": result = aggregate(settings, manifest)
    else: result = validate_aggregate(settings, manifest, check_only=args.check_only)
    print(json.dumps(result, ensure_ascii=False, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
