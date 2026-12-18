"""Manifest, bounded row execution, aggregation, and validation entry point."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import time

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.configuration import code_sha256 as source_code_sha256, runtime_versions
from experiments.first_opt_screening_dynamics.io import read_json_gz, sha256_file
from experiments.first_opt_screening_dynamics.model import evaluate_fixed_first_state, evaluate_vaccination_state
from src.prevaccination import prevaccination_coverage_upper_bounds
from .configuration import ROOT, DEFAULT_CONFIG, build_manifest, expected_rows, load_manifest, load_settings, manifest_sha256, safe_write_path, source_settings, verify_manifest
from .engine import enforce_budget_monotonicity, refine_cell, solve_cell, source_context
from .io import write_csv_gz_atomic, write_json_atomic, write_json_gz_atomic
from .recovery import accepted_manifest, adopted_checkpoint, adopt_original_outputs, recovery_binding, recovery_lineage, verify_recovery_binding

BANDS = ("0_19", "20_39", "40_59", "60_plus")


def _json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _write(path, record, *, compressed=False):
    path = safe_write_path(path)
    if compressed:
        write_json_gz_atomic(path, record)
    else:
        write_json_atomic(path, record)


def _source_receipts(profile):
    settings = source_settings(profile)
    metadata = _json(settings.output_root / settings.metadata_filename)
    receipt = _json(settings.output_root / settings.validation_filename)
    if receipt.get("error_count") != 0 or receipt.get("status") not in ("valid", "valid_with_warnings", "passed"):
        raise RuntimeError(f"source {profile} has not passed validation")
    if metadata["code_sha256"] != source_code_sha256(settings.config_path) or receipt["code_sha256"] != metadata["code_sha256"]:
        raise RuntimeError(f"source {profile} code/runtime fingerprint mismatch")
    if metadata["config_sha256"] != sha256_file(settings.config_path):
        raise RuntimeError(f"source {profile} configuration mismatch")
    for record in metadata["inputs"]:
        if sha256_file(ROOT / record["path"]) != record["sha256"]:
            raise RuntimeError(f"source {profile} epidemiological input mismatch")
    for artifact, filename in (("summary", settings.summary_filename), ("age_distributions", settings.age_distribution_filename)):
        if sha256_file(settings.output_root / filename) != metadata["artifacts"][artifact]["sha256"]:
            raise RuntimeError(f"source {profile} {artifact} hash mismatch")
    return settings, metadata


def prepare_sources(settings, selected=None):
    """Read each source table once and replay only the required initial states."""
    identities = expected_rows(settings) if selected is None else selected
    sources = []
    for profile in sorted({row["profile"] for row in identities}):
        source_config, metadata = _source_receipts(profile)
        wanted = [row for row in identities if row["profile"] == profile]
        keys = {(row["objective"], row["r0_index"], row["total_index"]) for row in wanted}
        summary = pd.read_csv(source_config.output_root / source_config.summary_filename)
        if summary.duplicated(["objective", "r0_index", "total_index"]).any():
            raise RuntimeError("duplicate source-summary coordinates")
        lookup = summary.set_index(["objective", "r0_index", "total_index"])
        coverage = {key: np.full(8, np.nan) for key in keys}
        columns = ["objective", "r0_index", "total_index", "pathway", "phase", "age_index", "vaccination_coverage_equivalent"]
        for chunk in pd.read_csv(source_config.output_root / source_config.age_distribution_filename, usecols=columns, chunksize=200000):
            rows = chunk.loc[(chunk.pathway == "minimum_vaccination") & (chunk.phase == "second_after_reopening") & chunk.r0_index.isin({key[1] for key in keys})]
            for row in rows.itertuples(index=False):
                key = (row.objective, row.r0_index, row.total_index)
                if key in coverage:
                    if not 0 <= row.age_index < 8 or np.isfinite(coverage[key][row.age_index]):
                        raise RuntimeError("duplicate/invalid source vaccination age coordinate")
                    coverage[key][row.age_index] = row.vaccination_coverage_equivalent
        for identity in wanted:
            key = (identity["objective"], identity["r0_index"], identity["total_index"])
            raw = lookup.loc[key]
            minimum = coverage[key]
            if not np.isfinite(minimum).all():
                raise RuntimeError("source vaccination allocations are incomplete")
            config, context = source_context(profile, identity["r0"])
            initial = raw[[f"first_opt_screening_{band}" for band in BANDS]].to_numpy(dtype=float)
            buffer = raw[[f"buffer_screening_{band}" for band in BANDS]].to_numpy(dtype=float)
            if abs(context.screening_resource_weights @ initial - identity["initial_intensity"]) > 1e-9:
                raise RuntimeError("source initial screening violates the prescribed intensity")
            first = evaluate_fixed_first_state(context, config, initial, strict=True)
            for objective in settings.objectives:
                if abs(context.objective_weights[objective] @ first - raw[f"first_opt_first_{objective}_normalized"]) > 1e-8 * sum(context.objective_weights[objective]):
                    raise RuntimeError("source first-state objective does not replay")
            upper = prevaccination_coverage_upper_bounds(np.asarray(context.initial_state.total) - first, config.vaccination.efficacy)
            post, rt, _ = evaluate_vaccination_state(context, config, first, minimum, config.vaccination.efficacy, strict=True)
            status = str(raw["vaccination_status"])
            if status == "infeasible_with_configured_efficacy":
                if not np.allclose(minimum, upper, atol=1e-10, rtol=0) or rt <= config.vaccination.rt_target:
                    raise RuntimeError("invalid infeasible vaccination certificate")
                vmin = None
            elif status in ("already_below_target", "validated_minimum"):
                vmin = float(context.population_weights @ minimum)
                if rt > config.vaccination.rt_target + config.vaccination.inequality_tolerance or np.max(np.abs(post - first)) > 1e-8:
                    raise RuntimeError("source minimum vaccination does not prevent resurgence")
                if abs(vmin - raw["vaccination_total_coverage_equivalent"]) > 1e-9:
                    raise RuntimeError("source minimum vaccine budget mismatch")
            else:
                raise RuntimeError("unknown source vaccination status")
            c8 = np.asarray(context.mixing.total_contact_rates).sum(axis=1)
            w8 = context.population_weights
            c4 = np.array([np.average(c8[2 * i:2 * i + 2], weights=w8[2 * i:2 * i + 2]) for i in range(4)])
            sources.append({**identity, "first8": first.tolist(), "initial_policy4": initial.tolist(), "buffer_policy4": buffer.tolist(), "vmin": vmin, "vmin_status": status, "minimum_coverage8": minimum.tolist(), "minimum_rt": float(rt), "eligible_upper8": upper.tolist(), "population_weights8": w8.tolist(), "screening_weights4": context.screening_resource_weights.tolist(), "contacts8": c8.tolist(), "contacts4": c4.tolist(), "total_population": context.total_population, "first_totals_per_capita": {name: float(weights @ first) for name, weights in context.objective_weights.items()}, "source_code_sha256": metadata["code_sha256"]})
    return sorted(sources, key=lambda row: (row["chunk_index"], row["total_index"]))


def preflight(settings, manifest, workers=1):
    started = time.perf_counter()
    verify_manifest(settings, manifest)
    sources = prepare_sources(settings)
    recovery = adopt_original_outputs(settings, manifest, sources, workers)
    digest = manifest_sha256(settings)
    prepared_path = settings.output_root / "prepared.json.gz"
    source_warnings = [{"profile": profile, "status": receipt["status"], "warning_count": receipt.get("warning_count", 0), "warnings": receipt.get("warnings", [])} for profile in settings.profiles if (receipt := _json(source_settings(profile).output_root / "validation.json")).get("warning_count", 0)]
    _write(prepared_path, {"schema_version": "1.0", "manifest_sha256": digest, "rows": sources, "source_warnings": source_warnings}, compressed=True)
    counts = {"analytic_sufficient": 0, "zero_budget": 0, "joint_search": 0}
    for source in sources:
        for i, budget in enumerate(settings.budgets):
            method = "analytic_sufficient" if source["vmin"] is not None and budget + 1e-12 >= source["vmin"] else ("zero_budget" if i == 0 else "joint_search")
            counts[method] += 1
    receipt = {"schema_version": "1.0", "status": "valid_with_warnings" if source_warnings else "valid", "source_warnings": source_warnings, "error_count": 0, "errors": [], "manifest_sha256": digest, "prepared_sha256": sha256_file(prepared_path), "row_count": len(sources), "cell_count": settings.cell_count, "branch_counts": counts, "runtime_versions": runtime_versions(), "elapsed_seconds": time.perf_counter() - started, "completed_at_utc": datetime.now(timezone.utc).isoformat()}
    receipt.update(recovery)
    _write(settings.output_root / "preflight.json", receipt)
    return receipt


def load_prepared(settings):
    receipt = _json(settings.output_root / "preflight.json")
    verify_recovery_binding(settings, receipt)
    path = settings.output_root / "prepared.json.gz"
    if receipt.get("status") not in ("valid", "valid_with_warnings") or receipt.get("error_count") != 0 or receipt["manifest_sha256"] != manifest_sha256(settings) or receipt["prepared_sha256"] != sha256_file(path):
        raise RuntimeError("prepared sources lack a matching successful preflight")
    prepared = read_json_gz(path)
    if prepared["manifest_sha256"] != receipt["manifest_sha256"] or [r["row_id"] for r in prepared["rows"]] != [r["row_id"] for r in expected_rows(settings)]:
        raise RuntimeError("prepared source grid mismatch")
    return prepared


def row_path(settings, source, raw=False):
    return safe_write_path(settings.output_root / ("rows_raw" if raw else "rows") / f"chunk_{source['chunk_index']:02d}" / f"{source['row_id']}.json.gz")


def _existing_row(path, source, digest, stage, study=None):
    if not path.exists():
        return None
    row = read_json_gz(path)
    if study is not None:
        digest = accepted_manifest(study, path, row)
    if row.get("manifest_sha256") != digest or row.get("source") != source or row.get("stage") != stage or [c["budget_index"] for c in row["cells"]] != list(range(101)):
        raise RuntimeError(f"existing {stage} row is stale or incomplete: {path}")
    return row


def _compute_row(task):
    config_path, source, digest = task
    study = load_settings(config_path)
    path = row_path(study, source, raw=True)
    existing = _existing_row(path, source, digest, "raw", study)
    if existing is not None:
        return source["row_id"]
    checkpoint = safe_write_path(study.output_root / "checkpoints" / f"{source['row_id']}.json.gz")
    cells = []
    restart = checkpoint if checkpoint.exists() else adopted_checkpoint(study, source)
    lineage = recovery_lineage(study, source, "raw")
    if restart is not None and restart.exists():
        saved = read_json_gz(restart)
        saved_digest = accepted_manifest(study, restart, saved)
        if saved.get("manifest_sha256") != saved_digest or saved.get("source") != source or not 0 < len(saved["cells"]) <= len(study.budgets) or [c["budget_index"] for c in saved["cells"]] != list(range(len(saved["cells"]))):
            raise RuntimeError("invalid row restart checkpoint")
        cells = saved["cells"]
        from .validation import validate_cell_methods
        validate_cell_methods(cells, source, study.budgets[:len(cells)], require_monotonicity=False)
    settings, context = source_context(source["profile"], source["r0"])
    for index in range(len(cells), len(study.budgets)):
        cells.append(solve_cell(context, settings, source, index, study.search, previous=cells[-1] if cells else None))
        if (index + 1) % 10 == 0:
            _write(checkpoint, {"manifest_sha256": digest, "source": source, "cells": cells, "recovery_lineage": lineage}, compressed=True)
    cells = enforce_budget_monotonicity(context, settings, source, cells, study.search)
    result = {"schema_version": "1.0", "manifest_sha256": digest, "row_id": source["row_id"], "source": source, "stage": "raw", "cells": cells, "elapsed_seconds": sum(c["elapsed_seconds"] for c in cells), "cpu_seconds": sum(c["cpu_seconds"] for c in cells)}
    if study.recovery:
        result["recovery_lineage"] = lineage
    _write(path, result, compressed=True)
    return source["row_id"]


def _refine_row(task):
    config_path, source, adjacent_sources, digest = task
    study = load_settings(config_path)
    output = row_path(study, source)
    existing = _existing_row(output, source, digest, "final", study)
    if existing is not None:
        return source["row_id"]
    raw_path = row_path(study, source, raw=True)
    row = _existing_row(raw_path, source, digest, "raw", study)
    neighbors = [_existing_row(row_path(study, other, raw=True), other, digest, "raw", study) for other in adjacent_sources]
    settings, context = source_context(source["profile"], source["r0"])
    cells = row["cells"]
    for pass_index in range(study.search["budget_refinement_passes"]):
        order = range(100, -1, -1) if pass_index % 2 == 0 else range(101)
        for index in order:
            candidates = [neighbor["cells"][index] for neighbor in neighbors]
            candidates += [cells[j] for j in (index - 1, index + 1) if 0 <= j < 101]
            cells[index] = refine_cell(context, settings, source, cells[index], candidates, study.search)
    cells = enforce_budget_monotonicity(context, settings, source, cells, study.search)
    row.update(stage="final", cells=cells, raw_sha256=sha256_file(raw_path), neighbor_raw_sha256={other["row_id"]: sha256_file(row_path(study, other, raw=True)) for other in adjacent_sources}, elapsed_seconds=sum(c["elapsed_seconds"] for c in cells), cpu_seconds=sum(c["cpu_seconds"] for c in cells))
    row["manifest_sha256"] = digest
    if study.recovery:
        row["recovery_lineage"] = recovery_lineage(study, source, "final")
    _write(output, row, compressed=True)
    return source["row_id"]


def compute(settings, manifest, chunk_index, chunk_count, workers):
    started = time.perf_counter()
    if chunk_count != 36 or not 0 <= chunk_index < 36 or workers < 1:
        raise ValueError("v1 requires exactly 36 profile/R0/objective chunks and positive workers")
    # Hash all scientific code here, but avoid reparsing every large CSV for each
    # worker. The immutable preflight and prepared digest cover source data.
    for record in manifest["scientific_code_records"]:
        if sha256_file(ROOT / record["path"]) != record["sha256"]:
            raise RuntimeError("scientific code changed after preflight")
    prepared = load_prepared(settings)
    rows = [r for r in prepared["rows"] if r["chunk_index"] == chunk_index]
    digest = manifest_sha256(settings)
    if len(rows) != 101:
        raise RuntimeError("chunk does not have 101 initial-intensity rows")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tasks = [pool.submit(_compute_row, (str(settings.config_path), row, digest)) for row in rows]
        for future in as_completed(tasks):
            print(f"raw completed {future.result()}", flush=True)
        tasks = [pool.submit(_refine_row, (str(settings.config_path), row, rows[max(0, i - 1):i] + rows[i + 1:i + 2], digest)) for i, row in enumerate(rows)]
        for future in as_completed(tasks):
            print(f"final completed {future.result()}", flush=True)
    receipt = {"status": "complete_pending_validation", "error_count": 0, "manifest_sha256": digest, "chunk_index": chunk_index, "chunk_count": chunk_count, "row_count": len(rows), "cell_count": len(rows) * 101, "elapsed_seconds": time.perf_counter() - started, "workers": workers, "runtime_versions": runtime_versions()}
    _write(settings.log_root / "chunks" / f"chunk_{chunk_index:02d}.json", receipt)
    return receipt


def _preference(allocation, contacts, weights):
    allocation, contacts, weights = (np.asarray(v) for v in (allocation, contacts, weights))
    result = 100 * ((allocation * weights) @ contacts / (weights @ contacts) - weights @ allocation)
    return 0.0 if abs(result) < 1e-10 else float(result)


def summary_record(source, cell):
    result = {key: source[key] for key in ("row_id", "profile", "objective", "r0_index", "r0", "total_index", "initial_intensity", "vmin", "vmin_status")}
    result.update({key: cell[key] for key in ("budget_index", "vaccine_budget", "chosen_method", "elapsed_seconds", "cpu_seconds", "evaluations")})
    result["first_final"] = source["first_totals_per_capita"][source["objective"]]
    result["first_final_absolute"] = result["first_final"] * source["total_population"]
    for method in ("joint", "vaccine_only", "sequential"):
        result[f"{method}_final"] = cell[method]["objective_per_capita"]
        result[f"{method}_final_absolute"] = cell[method]["objective_absolute"]
    joint = cell["joint"]
    for name in ("cumulative_infections", "deaths", "yll"):
        result[f"joint_{name}_per_capita"] = joint["totals_per_capita"][name]
        result[f"joint_{name}_absolute"] = joint["totals_absolute"][name]
    result.update(vaccine_used=joint["vaccine_used"], npi_total=joint["npi_total"], vaccine_preference_pp=_preference(joint["coverage8"], source["contacts8"], source["population_weights8"]), npi_preference_pp=_preference(joint["screening4"], source["contacts4"], source["screening_weights4"]), rt_after_transition=joint["rt_after_transition"], warning_count=len(cell["search_warnings"]), repeat_scaled_spread=cell["repeat_scaled_spread"])
    return result


def aggregate(settings, manifest, *, validation_revision=None):
    from .validation_revision import revision_root, revision_binding, verify_revision_binding

    started = time.perf_counter()
    if validation_revision is None:
        verify_manifest(settings, manifest)
    else:
        verify_manifest(settings, manifest, validation_revision=validation_revision)
    artifact_root = revision_root(settings, validation_revision)
    receipt = _json(artifact_root / "cells_validation.json")
    digest = manifest_sha256(settings)
    if receipt.get("status") not in ("valid", "valid_with_warnings") or receipt.get("error_count") != 0 or receipt.get("manifest_sha256") != digest:
        raise RuntimeError("aggregation requires a matching successful cells-validation receipt")
    verify_recovery_binding(settings, receipt)
    verify_revision_binding(settings, receipt, validation_revision)
    sources = load_prepared(settings)["rows"]
    timing = {"cell_elapsed_seconds_sum": 0.0, "cell_cpu_seconds_sum": 0.0, "evaluations": 0, "search_warning_cell_count": 0, "de_limit_count": 0}
    def records():
        for source in sources:
            path = row_path(settings, source)
            if receipt["row_digests"][source["row_id"]] != sha256_file(path):
                raise RuntimeError("validated row changed before aggregation")
            row = read_json_gz(path)
            for cell in row["cells"]:
                timing["cell_elapsed_seconds_sum"] += cell["elapsed_seconds"]
                timing["cell_cpu_seconds_sum"] += cell["cpu_seconds"]
                timing["evaluations"] += cell["evaluations"]
                timing["search_warning_cell_count"] += bool(cell["search_warnings"])
                timing["de_limit_count"] += sum(t["mode"] == "joint_de" and not t["success"] for t in cell["solver_trace"])
                yield summary_record(source, cell)
    first_row = read_json_gz(row_path(settings, sources[0]))
    fields = tuple(summary_record(sources[0], first_row["cells"][0]))
    path = safe_write_path(artifact_root / "summary.csv.gz")
    count = write_csv_gz_atomic(path, records(), fields)
    metadata = {"schema_version": "1.0", "status": "aggregated_pending_validation", "manifest_sha256": digest, "row_count": len(sources), "cell_count": count, "summary_rows": count, "summary_sha256": sha256_file(path), "prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz"), "cells_validation_sha256": sha256_file(artifact_root / "cells_validation.json"), "runtime_versions": runtime_versions(), "search": settings.search, "global_optimality_certified": False, "secondary_selection_applied": False, "budget_contract": "population-weighted susceptible-targeted vaccine coverage equivalent <= B; no requirement to use all supply", "optimization_contract": "joint objective-specific best-found vaccine/screening policy; selected burden includes initial and both later infection phases", "timing": timing, "elapsed_seconds": time.perf_counter() - started}
    metadata.update(recovery_binding(settings))
    metadata.update(revision_binding(settings, validation_revision))
    _write(artifact_root / "run_metadata.json", metadata)
    return metadata


def benchmark(settings, profile, objective, r0, initial_index, budget_index):
    wanted = [r for r in expected_rows(settings) if r["profile"] == profile and r["objective"] == objective and r["r0"] == r0 and r["total_index"] == initial_index]
    if len(wanted) != 1 or not 0 <= budget_index <= 100:
        raise ValueError("benchmark coordinates are outside the declared grid")
    started = time.perf_counter()
    source = prepare_sources(settings, wanted)[0]
    source_config, context = source_context(profile, r0)
    cell = solve_cell(context, source_config, source, budget_index, settings.search)
    from .validation import validate_method
    checks = {method: validate_method(context, source_config, source, cell["vaccine_budget"], cell[method]) for method in ("joint", "vaccine_only", "sequential")}
    record = {"status": "valid_with_warnings" if cell["search_warnings"] else "valid", "error_count": 0, "source": source, "cell": cell, "checks": checks, "wall_seconds_including_input_preparation": time.perf_counter() - started, "runtime_versions": runtime_versions(), "search": settings.search}
    _write(settings.log_root / "benchmarks" / f"{source['row_id']}_b{budget_index:03d}.json", record)
    return {"row_id": source["row_id"], "budget_index": budget_index, "first_final": source["first_totals_per_capita"][objective], "vmin": source["vmin"], **summary_record(source, cell), "wall_seconds_including_input_preparation": record["wall_seconds_including_input_preparation"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--stage", choices=("manifest", "preflight", "compute", "validate-cells", "aggregate", "validate-aggregate", "benchmark"), required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=36)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--validation-revision")
    parser.add_argument("--profile", choices=("v5", "v6", "v7"), default="v6")
    parser.add_argument("--objective", choices=("cumulative_infections", "deaths", "yll"), default="cumulative_infections")
    parser.add_argument("--r0", type=float, default=5)
    parser.add_argument("--initial-index", type=int, default=50)
    parser.add_argument("--budget-index", type=int, default=20)
    args = parser.parse_args()
    if args.validation_revision is not None and args.stage not in ("validate-cells", "aggregate", "validate-aggregate"):
        parser.error("--validation-revision is restricted to validation and aggregation; it cannot authorize scientific computation")
    settings = load_settings(args.config)
    if args.stage == "manifest":
        print(build_manifest(args.config, write=True)["sha256"])
        return
    if args.stage == "benchmark":
        print(json.dumps(benchmark(settings, args.profile, args.objective, args.r0, args.initial_index, args.budget_index), indent=2))
        return
    manifest = load_manifest(settings)
    if args.stage == "preflight":
        result = preflight(settings, manifest, args.workers)
    elif args.stage == "compute":
        result = compute(settings, manifest, args.chunk_index, args.chunk_count, args.workers)
    elif args.stage == "aggregate":
        result = aggregate(settings, manifest, validation_revision=args.validation_revision)
    else:
        from .validation import validate_aggregate, validate_cells
        result = validate_cells(settings, manifest, args.workers, validation_revision=args.validation_revision) if args.stage == "validate-cells" else validate_aggregate(settings, manifest, args.workers, check_only=args.check_only, validation_revision=args.validation_revision)
    print(json.dumps({k: v for k, v in result.items() if k not in ("row_digests", "errors")}, indent=2))
    if result.get("error_count", 0):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
