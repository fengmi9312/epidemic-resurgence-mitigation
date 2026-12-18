"""Additive targeted joint refinement with immutable baseline provenance."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from .configuration import ROOT, safe_write_path
from .io import write_csv_gz_atomic, write_json_atomic, write_json_gz_atomic
from .refinement_configuration import load_settings as old_settings, load_manifest as old_manifest, verify_manifest as verify_old_manifest, verify_refined_seed
from .refinement_run import read_json, load_prepared as old_prepared, check_binding as old_binding, check_local_audit, check_strong_coverage
from .run import summary_record as original_summary
from .targeted import refine_selected, audit_grid
from .validation import validate_cell_methods, _close
from experiments.first_opt_screening_dynamics.io import sha256_file


@dataclass(frozen=True)
class Run:
    config_path: Path
    manifest_path: Path
    config: dict
    manifest: dict
    plan: dict
    output: Path
    logs: Path
    digest: str


def repository_path(value):
    path = (ROOT / value).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("input path escapes repository")
    return path


def check_record(record):
    path = repository_path(record["path"])
    if path.stat().st_size != record["bytes"] or sha256_file(path) != record["sha256"]:
        raise ValueError(f"pinned file changed: {record['path']}")
    return path


def load_run(config, manifest):
    config_path, manifest_path = repository_path(config), repository_path(manifest)
    raw, frozen = read_json(config_path), read_json(manifest_path)
    if raw.get("version") != "v4_targeted" or raw.get("schema_version") != 1:
        raise ValueError("unknown targeted configuration")
    if check_record(frozen["config_record"]) != config_path or frozen["plan_record"] != raw["plan_record"]:
        raise ValueError("manifest does not bind this configuration and plan")
    records = frozen["code_records"]
    if len({x["path"] for x in records}) != len(records):
        raise ValueError("duplicate code record")
    for record in records:
        check_record(record)
    plan = read_json(check_record(raw["plan_record"]))
    if plan["base_manifest_sha256"] != raw["seed_manifest_sha256"] or plan["version"] != raw["version"]:
        raise ValueError("plan seed identity mismatch")
    seed_manifest = check_record(frozen["seed_manifest_record"])
    if sha256_file(seed_manifest) != raw["seed_manifest_sha256"]:
        raise ValueError("seed manifest identity mismatch")
    by_name = {record["path"]:record for record in records}
    for record in read_json(seed_manifest)["scientific_code_records"]:
        if by_name.get(record["path"]) != record:
            raise ValueError("frozen predecessor code inventory changed")
    if any(name not in by_name for name in ("experiments/joint_vaccination_transition/targeted.py", "experiments/joint_vaccination_transition/targeted_run.py")):
        raise ValueError("manifest omits targeted scientific implementation")
    output, logs = repository_path(raw["output_root"]), repository_path(raw["log_root"])
    if output != ROOT / "outputs/joint_vaccination_transition/v4_targeted" or logs != ROOT / "logs/joint_vaccination_transition/v4_targeted":
        raise ValueError("targeted execution requires its exclusive new owners")
    if raw["restart_chunks"] != [0, 3, 6] or sorted(raw["completed_chunks"] + raw["restart_chunks"]) != list(range(36)) or [x["chunk_index"] for x in plan["chunks"]] != list(range(36)):
        raise ValueError("targeted chunk inventory is incomplete")
    search = raw["search"]
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not np.isfinite(v) or v <= 0 for v in search.values()):
        raise ValueError("search budgets must be finite positive values")
    for name in ("seed", "de_population", "de_maxiter", "de_repeats", "local_maxiter"):
        if not isinstance(search[name], int):
            raise ValueError("search counts must be integers")
    if search["de_repeats"] != 2 or search["de_population"] < 24 or raw["donor_distances"] != [1, 2, 4, 8] or raw["audit"]["acceptance_scaled_tolerance"] != 1e-6:
        raise ValueError("targeted search/audit contract changed")
    return Run(config_path, manifest_path, raw, frozen, plan, output, logs, sha256_file(manifest_path))


def binding(run):
    return {"manifest_sha256": run.digest, "plan_sha256": run.config["plan_record"]["sha256"], "seed_manifest_sha256": run.config["seed_manifest_sha256"]}


def check_binding(run, record):
    if any(record.get(key) != value for key, value in binding(run).items()):
        raise ValueError("targeted artifact binding mismatch")


def owned(run, path):
    path = safe_write_path(path)
    if not path.is_relative_to(run.output) and not path.is_relative_to(run.logs):
        raise ValueError("write escapes targeted owner")
    return path


def publish(run, path, value, *, checkpoint=False):
    path = owned(run, path)
    if path.exists() and not checkpoint:
        raise FileExistsError(f"refusing to overwrite targeted final artifact: {path}")
    (write_json_gz_atomic if str(path).endswith(".gz") else write_json_atomic)(path, value)


def gate(run, name):
    result = read_json(run.output / name)
    check_binding(run, result)
    if result.get("status") not in ("valid", "valid_with_warnings") or result.get("error_count") != 0:
        raise ValueError(f"targeted execution needs passed {name}")
    return result


def prepared(run):
    receipt = gate(run, "preflight.json")
    path = run.output / "prepared.json.gz"
    if sha256_file(path) != receipt["prepared_sha256"]:
        raise ValueError("targeted prepared source changed")
    result = read_json(path)
    check_binding(run, result)
    if len(result["rows"]) != 3636 or len(result["baseline_rows"]) != 3636:
        raise ValueError("targeted prepared inventory incomplete")
    return result


def final_row(run, source):
    return run.output / "rows" / f"chunk_{source['chunk_index']:02d}" / f"{source['row_id']}.json.gz"


def row_cells(path, source):
    row = read_json(path)
    if row.get("source") != source or row.get("row_id") != source["row_id"] or row.get("stage") != "final" or [x["budget_index"] for x in row["cells"]] != list(range(101)):
        raise ValueError("baseline row source/coordinate mismatch")
    return row


def preflight(run):
    started = time.perf_counter()
    old = old_settings(repository_path(run.config["seed_config"]))
    manifest = old_manifest(old)
    if sha256_file(old.output_root / "input_manifest.json") != run.config["seed_manifest_sha256"]:
        raise ValueError("actual predecessor manifest differs from frozen identity")
    verify_old_manifest(old, manifest)
    verify_refined_seed(old)
    check_record(run.plan["prepared_record"])
    sources = old_prepared(old)["rows"]
    baseline, selections = {}, {}
    for chunk in run.plan["chunks"]:
        index = chunk["chunk_index"]
        current = [s for s in sources if s["chunk_index"] == index]
        if len(current) != 101 or any(s[k] != chunk[k] for s in current for k in ("profile", "r0", "objective")):
            raise ValueError("plan chunk identity mismatch")
        restarting = index in run.config["restart_chunks"]
        if restarting:
            if chunk["mode"] != "restart_numeric" or chunk["source_receipt"] is not None or chunk["selected_coordinates"]:
                raise ValueError("unfinished chunk must restart from accepted v2")
            digests = manifest["seed_row_digests"]
            owner = old.seed_root
        else:
            if chunk["source_job_id"] != run.config["completed_source_jobs"][str(index)]:
                raise ValueError("completed baseline scheduler identity mismatch")
            receipt = read_json(check_record(chunk["source_receipt"]))
            old_binding(old, receipt)
            if receipt["status"] != "complete_pending_validation" or receipt["chunk_index"] != index or receipt["row_count"] != 101 or receipt["cell_count"] != 10201:
                raise ValueError("completed baseline receipt shape mismatch")
            check_strong_coverage(receipt["diagnostics"])
            if receipt["neighbor_audit"]["evaluation_failure_count"] != 0 or receipt["neighbor_audit"]["max_scaled_gap"] > 1e-6:
                raise ValueError("completed baseline fails its neighbor gate")
            digests, owner = receipt["row_digests"], old.output_root
        grid = []
        for source in current:
            path = owner / "rows" / f"chunk_{index:02d}" / f"{source['row_id']}.json.gz"
            digest = sha256_file(path)
            if digest != digests[source["row_id"]]:
                raise ValueError("baseline row differs from accepted source")
            row = row_cells(path, source)
            grid.append(row["cells"])
            baseline[source["row_id"]] = {"path": path.relative_to(ROOT).as_posix(), "sha256": digest, "bytes": path.stat().st_size,
                                           "source_version": "v2_refinement" if restarting else "v3_refinement", "source_job_id": chunk["source_job_id"]}
        numeric = {(i,j) for i,row in enumerate(grid) for j,c in enumerate(row) if c["chosen_method"] != "analytic_sufficient"}
        if len(numeric) != chunk["numeric_cell_count"]:
            raise ValueError("baseline numerical mask differs from frozen plan")
        selected = sorted(numeric) if restarting else list(map(tuple, chunk["selected_coordinates"]))
        if len(set(selected)) != len(selected) or not set(selected).issubset(numeric) or (not restarting and len(selected) != chunk["selected_count"]):
            raise ValueError("selected target mask is invalid")
        if not restarting:
            check_local_audit(receipt["local_audit"], grid, 1e-6)
        selections[str(index)] = [list(pair) for pair in selected]
    payload = {**binding(run), "rows": sources, "baseline_rows": baseline, "selected_coordinates": selections,
               "source_warnings": old_prepared(old).get("source_warnings", []), "restart_source": "accepted v2 final rows; no failed v3 result promoted"}
    publish(run, run.output / "prepared.json.gz", payload)
    result = {**binding(run), "status": "valid_with_warnings", "error_count": 0, "errors": [], "row_count": 3636, "cell_count": 367236,
              "prepared_sha256": sha256_file(run.output / "prepared.json.gz"), "selected_cell_count": sum(map(len, selections.values())),
              "elapsed_seconds": time.perf_counter()-started, "completed_at_utc": datetime.now(timezone.utc).isoformat()}
    publish(run, run.output / "preflight.json", result)
    return result


def baseline_chunk(run, data, index):
    sources = [s for s in data["rows"] if s["chunk_index"] == index]
    rows = [row_cells(check_record(data["baseline_rows"][s["row_id"]]), s) for s in sources]
    return sources, rows


def check_retention(grid, baseline, selected, *, final=True):
    selected = set(map(tuple, selected))
    for i, (row, old) in enumerate(zip(grid, baseline, strict=True)):
        for j, (cell, seed) in enumerate(zip(row, old, strict=True)):
            if (i,j) not in selected:
                if cell != seed:
                    raise ValueError("unselected cell changed")
                continue
            for key, value in seed.items():
                if key not in ("joint", "elapsed_seconds", "cpu_seconds", "evaluations", "targeted_search") and cell.get(key) != value:
                    raise ValueError(f"targeted refinement changed immutable seed field: {key}")
            if cell["joint"]["objective_per_capita"] > seed["joint"]["objective_per_capita"]:
                raise ValueError("targeted incumbent objective worsened")
            history = cell.get("targeted_search", [])
            if (final and len(history) != 3) or not 0 <= len(history) <= 3:
                raise ValueError("targeted search pass coverage incomplete")
            for k, item in enumerate(history):
                if item["evaluation_failure_count"] != 0 or item["strong"] != (k == 0) or len(item["DE_repeats"]) != (2 if k == 0 else 0) or len(item["local_attempts"]) != item["distinct_branch_starts"] + (2 if k == 0 else 0):
                    raise ValueError("targeted bounded search coverage incomplete")
                if not np.isfinite([item["initial_strict_scaled_score"],item["final_strict_scaled_score"]]).all() or item["final_strict_scaled_score"] > item["initial_strict_scaled_score"] or item["secondary_selection_applied"] or item["global_optimality_certified"]:
                    raise ValueError("targeted scientific contract mismatch")


def compute(run, index, workers):
    started, consumed = time.perf_counter(), time.process_time()
    data = prepared(run)
    sources, rows = baseline_chunk(run, data, index)
    initial = [r["cells"] for r in rows]
    selected = data["selected_coordinates"][str(index)]
    checkpoint_path = run.logs / "checkpoints" / f"chunk_{index:02d}.json.gz"
    receipt_path = run.logs / "chunks" / f"chunk_{index:02d}.json"
    if receipt_path.exists() or any(final_row(run,s).exists() for s in sources):
        raise FileExistsError("targeted final chunk already exists; no implicit retry or overwrite")
    grid, passes = initial, 0
    if checkpoint_path.exists():
        saved = read_json(checkpoint_path)
        check_binding(run, saved)
        if saved["chunk_index"] != index or saved["selected_coordinates"] != selected or saved["baseline_digests"] != {s["row_id"]:data["baseline_rows"][s["row_id"]]["sha256"] for s in sources}:
            raise ValueError("checkpoint lineage/mask mismatch")
        grid, passes = saved["cells"], saved["completed_passes"]
        if isinstance(passes,bool) or not isinstance(passes, int) or not 1 <= passes <= 3:
            raise ValueError("invalid complete-pass checkpoint")
        check_retention(grid, initial, selected, final=passes==3)
    def save_checkpoint(cells, completed):
        publish(run, checkpoint_path, {**binding(run), "chunk_index": index, "selected_coordinates": selected, "completed_passes": completed, "cells": cells,
                                      "baseline_digests": {s["row_id"]:data["baseline_rows"][s["row_id"]]["sha256"] for s in sources}}, checkpoint=True)
    if selected:
        grid = refine_selected(sources, grid, selected, run.config["search"], workers, save_checkpoint, passes)
    check_retention(grid, initial, selected)
    try:
        neighbor, local = audit_grid(sources, grid, run.config["search"], workers, run.config["audit"]["local_maxiter"])
    except Exception as exc:
        publish(run, run.logs / "failures" / f"chunk_{index:02d}.json", {**binding(run), "status":"failed", "chunk_index":index, "error":f"{type(exc).__name__}: {exc}", "scope_expanded":False, "audits":getattr(exc,"audits",None)})
        raise
    digests = {}
    for source, cells in zip(sources, grid, strict=True):
        path = final_row(run, source)
        publish(run, path, {"schema_version":"1.0", **binding(run), "row_id":source["row_id"], "source":source, "stage":"final", "cells":cells,
                            "baseline_record":data["baseline_rows"][source["row_id"]]})
        digests[source["row_id"]] = sha256_file(path)
    result = {**binding(run), "status":"complete_pending_validation", "chunk_index":index, "row_count":101, "cell_count":10201,
              "row_digests":digests, "selected_cell_count":len(selected), "neighbor_audit":neighbor, "local_audit":local,
              "elapsed_seconds":time.perf_counter()-started, "parent_cpu_seconds":time.process_time()-consumed,
              "new_search_cpu_seconds":sum(h["cpu_seconds"] for row in grid for c in row for h in c.get("targeted_search",[])),
              "secondary_selection_applied":False, "global_optimality_certified":False}
    publish(run, receipt_path, result)
    return {k:v for k,v in result.items() if k not in ("row_digests","neighbor_audit","local_audit")}


def checked_chunk(task):
    config, manifest, index, audit_workers = task
    run = load_run(config, manifest)
    data = prepared(run)
    sources, baseline = baseline_chunk(run, data, index)
    receipt = read_json(run.logs / "chunks" / f"chunk_{index:02d}.json")
    check_binding(run, receipt)
    if receipt["status"] != "complete_pending_validation" or receipt["chunk_index"] != index or receipt["row_count"] != 101 or receipt["cell_count"] != 10201 or receipt["selected_cell_count"] != len(data["selected_coordinates"][str(index)]):
        raise ValueError("targeted chunk receipt incomplete")
    grid, digests, checks = [], {}, []
    for source in sources:
        path = final_row(run, source)
        row = row_cells(path, source)
        check_binding(run, row)
        if row["baseline_record"] != data["baseline_rows"][source["row_id"]]:
            raise ValueError("targeted row baseline identity changed")
        if any(cell.get("evaluation_failure_count") != 0 or cell.get("grid_refinement",{}).get("evaluation_failure_count",0) != 0 or cell.get("seed_refinement_diagnostics",{}).get("grid_refinement",{}).get("evaluation_failure_count",0) != 0 for cell in row["cells"]):
            raise ValueError("targeted final row retains numerical evaluation failures")
        digests[source["row_id"]] = sha256_file(path)
        checks.append(validate_cell_methods(row["cells"], source, tuple(i/100 for i in range(101))))
        grid.append(row["cells"])
    if receipt["row_digests"] != digests:
        raise ValueError("targeted chunk digest mismatch")
    check_retention(grid, [r["cells"] for r in baseline], data["selected_coordinates"][str(index)])
    check_local_audit(receipt["local_audit"], grid, 1e-6)
    neighbor, local = audit_grid(sources, grid, run.config["search"], audit_workers, run.config["audit"]["local_maxiter"])
    return {"chunk_index":index, "row_digests":digests, "cell_count":sum(c["cell_count"] for c in checks),
            "maximum_replay_error":max(c["maximum_replay_error"] for c in checks), "maximum_equation_residual":max(c["maximum_equation_residual"] for c in checks),
            "search_warning_count":sum(c["warning_count"] for c in checks), "targeted_warning_count":sum(len(h["warnings"]) for row in grid for cell in row for h in cell.get("targeted_search",[])),
            "neighbor_audit":{k:v for k,v in neighbor.items() if k!="cells"}, "local_audit":{k:v for k,v in local.items() if k!="cells"}}


def validate_cells(run, workers):
    started = time.perf_counter()
    result = {**binding(run), "status":"invalid", "error_count":0, "errors":[], "row_digests":{}, "chunks":[], "row_count":0, "cell_count":0}
    # A few historical grids share the allocation; audit children receive its CPU budget.
    concurrent_chunks = max(1,min(8,workers//4))
    audit_workers = max(1,min(4,workers//concurrent_chunks))
    result.update(concurrent_chunks=concurrent_chunks,audit_workers_per_chunk=audit_workers)
    with ProcessPoolExecutor(max_workers=concurrent_chunks) as pool:
        futures = [pool.submit(checked_chunk, (str(run.config_path),str(run.manifest_path),i,audit_workers)) for i in range(36)]
        for index, future in enumerate(futures):
            try:
                checked = future.result()
                result["row_digests"].update(checked.pop("row_digests"))
                result["chunks"].append(checked)
                result["cell_count"] += checked["cell_count"]
            except Exception as exc:
                result["errors"].append(f"chunk {index}: {type(exc).__name__}: {exc}")
    result["row_count"] = len(result["row_digests"])
    if result["row_count"] != 3636 or result["cell_count"] != 367236:
        result["errors"].append("validated grid incomplete")
    result["error_count"] = len(result["errors"])
    result["status"] = "invalid" if result["error_count"] else "valid_with_warnings"
    result["elapsed_seconds"] = time.perf_counter()-started
    publish(run, run.output / "cells_validation.json", result)
    if result["error_count"]:
        raise RuntimeError(str(result["errors"]))
    return {k:v for k,v in result.items() if k not in ("chunks","row_digests")}


def validated_rows(run):
    valid = gate(run, "cells_validation.json")
    for source in prepared(run)["rows"]:
        path = final_row(run, source)
        if sha256_file(path) != valid["row_digests"][source["row_id"]]:
            raise ValueError("validated final row changed")
        row = row_cells(path, source)
        check_binding(run, row)
        yield source, row


def summary_record(source, cell):
    result = original_summary(source,cell)
    history = cell.get("targeted_search",[])
    result.update(targeted_search_passes=len(history), targeted_search_cpu_seconds=sum(h["cpu_seconds"] for h in history),
                  targeted_search_warning_count=sum(len(h["warnings"]) for h in history))
    return result


def aggregate(run):
    source, row = next(validated_rows(run))
    fields = list(summary_record(source,row["cells"][0]))
    def records():
        for source,row in validated_rows(run):
            yield from (summary_record(source,c) for c in row["cells"])
    path = owned(run, run.output / "summary.csv.gz")
    if path.exists():
        raise FileExistsError("targeted aggregate already exists")
    count = write_csv_gz_atomic(path,records(),fields)
    if count != 367236:
        raise ValueError("aggregate grid incomplete")
    result = {**binding(run), "status":"aggregated_pending_validation", "row_count":3636, "cell_count":count, "summary_rows":count,
              "summary_sha256":sha256_file(path), "cells_validation_sha256":sha256_file(run.output / "cells_validation.json"),
              "prepared_sha256":sha256_file(run.output / "prepared.json.gz"), "global_optimality_certified":False, "secondary_selection_applied":False}
    publish(run,run.output / "run_metadata.json",result)
    return result


def validate_aggregate(run, check_only=False):
    gate(run,"cells_validation.json")
    metadata = read_json(run.output / "run_metadata.json")
    check_binding(run,metadata)
    expected = {"summary_sha256":sha256_file(run.output / "summary.csv.gz"), "cells_validation_sha256":sha256_file(run.output / "cells_validation.json"),
                "prepared_sha256":sha256_file(run.output / "prepared.json.gz"), "row_count":3636, "cell_count":367236, "summary_rows":367236}
    if any(metadata.get(k)!=v for k,v in expected.items()):
        raise ValueError("aggregate metadata mismatch")
    frame = pd.read_csv(run.output / "summary.csv.gz",keep_default_na=False)
    if len(frame)!=367236 or frame.duplicated(["row_id","budget_index"]).any():
        raise ValueError("aggregate grid incomplete or duplicated")
    frame = frame.set_index(["row_id","budget_index"],drop=False)
    count = 0
    for source,row in validated_rows(run):
        values = pd.DataFrame([summary_record(source,c) for c in row["cells"]])
        actual = frame.loc[[(source["row_id"],c["budget_index"]) for c in row["cells"]]]
        if set(actual.columns)!=set(values.columns):
            raise ValueError("aggregate schema mismatch")
        for field in values:
            if pd.api.types.is_numeric_dtype(values[field]):
                _close(actual[field].to_numpy(),values[field].to_numpy(),field,atol=1e-10,rtol=1e-10)
            elif not np.array_equal(actual[field].astype(str).to_numpy(),values[field].astype(str).to_numpy()):
                raise ValueError(f"aggregate mismatch: {field}")
        count += len(row["cells"])
    if count!=367236:
        raise ValueError("aggregate source count mismatch")
    result = {**binding(run),**expected,"status":"valid_with_warnings","error_count":0,"errors":[],
              "quality_note":"Finite competing-branch search and independent full-grid strict/local/neighbor checks; no global-optimality, uniqueness or smoothness claim."}
    if check_only:
        if gate(run,"validation.json")!=result:
            raise ValueError("check-only differs from saved final validation")
    else:
        publish(run,run.output / "validation.json",result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config",required=True)
    parser.add_argument("--manifest",required=True)
    parser.add_argument("--stage",required=True,choices=("preflight","compute","validate-cells","aggregate","validate-aggregate"))
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--chunk-index",type=int)
    parser.add_argument("--check-only",action="store_true")
    args = parser.parse_args()
    if not 1<=args.workers<=192 or (args.check_only and args.stage!="validate-aggregate"):
        parser.error("invalid workers/check-only")
    run = load_run(args.config,args.manifest)
    if args.stage=="preflight": result=preflight(run)
    elif args.stage=="compute":
        if args.chunk_index is None or not 0<=args.chunk_index<36: parser.error("compute needs chunk-index 0..35")
        result=compute(run,args.chunk_index,args.workers)
    elif args.stage=="validate-cells": result=validate_cells(run,args.workers)
    elif args.stage=="aggregate": result=aggregate(run)
    else: result=validate_aggregate(run,args.check_only)
    print(json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
