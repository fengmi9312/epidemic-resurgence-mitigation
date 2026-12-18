"""Independently replay and promote four objective-specific transition patches."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import time

for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_variable] = "1"

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.configuration import load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record
from exploration_pipeline.prototypes.screening_transition_objective_refinement import BANDS, CASES, GAIN_TOLERANCE, load_case, pilot_rows, select_scope, write_exact
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, predict_final_state, predict_final_state_sequence

ROOT = Path(__file__).resolve().parents[2]
WARNING = "objective_threshold_refinement_has_no_global_optimum_search_consensus_or_minimum_total_certificate"


def revision_path(case):
    _, version, objective = next(item for item in CASES if item[0] == case)
    return owned(f"outputs/first_opt_screening_dynamics/{version}/transition_refinement_{objective}_v1")


@lru_cache(maxsize=12)
def replay_context(version, r0):
    settings = load_settings(ROOT / f"config/experiments/first_opt_screening_dynamics_{version}.json")
    return settings, build_experiment_context(settings, r0)


def _replay(job):
    row, cell = job
    case = cell["case"]
    _, version, objective = next(item for item in CASES if item[0] == case)
    settings, context = replay_context(version, float(row["r0"]))
    population = np.asarray(context.population_counts, float)
    p = population / population.sum()
    metric_weights = {"cumulative_infections": p, "deaths": p * np.asarray(context.ifr), "yll": p * np.asarray(context.yll_per_infection)}
    initial = np.array([row[f"first_opt_screening_{band}"] for band in BANDS])
    old = np.array([row[f"buffer_screening_{band}"] for band in BANDS])
    policy = np.asarray(cell["policy"], float)
    if cell["objective"] != objective or not np.array_equal(initial, cell["initial_policy"]) or not np.array_equal(old, cell["old_policy"]):
        raise ValueError("wrong objective or modified initial/incumbent policy")
    if policy.shape != (4,) or not np.isfinite(policy).all() or np.any((policy < 0) | (policy > 1)):
        raise ValueError("candidate screening violates bounds")
    parameters = context.open_parameters

    def controlled(rates):
        return parameters.updated(effective_infectiousness=context.model.effective_infectiousness_for_screening(rates))

    first = np.asarray(predict_final_state(context.initial_state, controlled(initial), ctol=settings.model.strict_ctol, max_iter=settings.model.max_final_state_iterations))
    after_first = EpidemicState(total=context.initial_state.total, susceptible=np.asarray(context.initial_state.total) - first, removed=first)

    def later(rates):
        prediction = predict_final_state_sequence(after_first, (controlled(rates), parameters), ctol=settings.model.strict_ctol, max_iter=settings.model.max_final_state_iterations)
        return tuple(np.asarray(value) for value in prediction.cumulative)

    second, third = later(policy)
    _, old_third = later(old)
    states = (first, second, third)
    replay_error = max(float(np.max(abs(state - np.asarray(cell[f"{phase}_by_age"])))) for phase, state in zip(("first", "second", "third"), states))
    if replay_error > 1e-9 or any(not np.isfinite(state).all() or np.any((state < -1e-12) | (state > 1 + 1e-12)) for state in states):
        raise ValueError("independent terminal replay failed")
    if np.any(second < first - 1e-12) or np.any(third < second - 1e-12):
        raise ValueError("cumulative age states decrease")
    totals = {phase: {metric: float(weights @ state) for metric, weights in metric_weights.items()} for phase, state in zip(("first", "second", "third"), states)}
    for metric, value in totals["first"].items():
        if not np.isclose(value, row[f"first_opt_first_{metric}_normalized"], atol=1e-10, rtol=1e-10):
            raise ValueError("fixed initial outcome differs from original source")
    weights = metric_weights[objective]
    old_score, score = float(weights @ old_third), totals["third"][objective]
    tolerance = max(1e-12, float(weights.sum()) * 1e-9)
    if abs(score - cell["new_objective_normalized"]) > tolerance or abs(old_score - cell["old_objective_normalized"]) > tolerance or score > old_score + tolerance:
        raise ValueError("objective does not reproduce or worsens incumbent")
    if cell["adopted"] and not (old_score - score > GAIN_TOLERANCE * weights.sum()):
        raise ValueError("adoption lacks an independently reproduced gain")
    rt = []
    for state in (first, second):
        rt.append(float(effective_reproduction_number(np.asarray(context.initial_state.total) - state, parameters.transmission_matrix, parameters.effective_infectiousness)))
    if not np.allclose(rt, [cell["rt_before"], cell["rt_after"]], atol=1e-8, rtol=1e-10):
        raise ValueError("reopened reproduction number does not reproduce")
    total = float(p.reshape(4, 2).sum(axis=1) @ policy)
    if abs(total - cell["new_total"]) > 1e-10:
        raise ValueError("weighted screening total does not reproduce")
    source_score = float(row[f"buffer_third_{objective}_normalized"])
    accepted = bool(cell["adopted"] and source_score - score > GAIN_TOLERANCE * weights.sum())
    return {"case": case, "r0_index": int(row["r0_index"]), "total_index": int(row["total_index"]), "accepted": accepted, "replay_error": replay_error, "score": score, "improvement_display_units": (100 if objective == "cumulative_infections" else 100000) * (source_score - score), "total": total, "rt_before": rt[0], "rt_after": rt[1], "totals": totals, "population": float(population.sum())}


def _patch_row(row, cell, replay):
    values = {"r0_index": replay["r0_index"], "total_index": replay["total_index"]}
    values.update({f"buffer_screening_{band}": value for band, value in zip(BANDS, cell["policy"])})
    values.update(buffer_screening_total=replay["total"], buffer_rt_before=replay["rt_before"], buffer_rt_after=replay["rt_after"], buffer_search_agreement=False, buffer_secondary_selection_agreement=False, buffer_selection_agreement=False, buffer_retry_used=False, buffer_selected_primary_gap_normalized=np.nan, buffer_method="objective_threshold_ray_multistart_refinement", buffer_elapsed_seconds=cell["elapsed_seconds"], qc_passed=False)
    warnings = json.loads(row["qc_warnings"]) if isinstance(row["qc_warnings"], str) else []
    values["qc_warnings"] = json.dumps([f"original_aggregate: {warning}" for warning in warnings] + [WARNING])
    for phase in ("second", "third"):
        for metric, value in replay["totals"][phase].items():
            values[f"buffer_{phase}_{metric}_normalized"] = value
            values[f"buffer_{phase}_{metric}_absolute"] = value * replay["population"]
    return values


def audit_run(run_name="v1", pilot=False, workers=8):
    started = time.perf_counter()
    output = owned(f"exploration_pipeline/outputs/screening_transition_objective_refinement/{run_name}")
    log = owned(f"exploration_pipeline/logs/screening_transition_objective_refinement/{run_name}")
    request = json.loads((log / "request.json").read_text(encoding="utf-8"))
    complete = json.loads((log / ("pilot.json" if pilot else "completion.json")).read_text(encoding="utf-8"))
    if complete["status"] != "complete" or complete["fingerprint"] != request["fingerprint"]:
        raise ValueError("search has no complete matching receipt")
    for source in (request["algorithm"], request["directions_source"]):
        if record(source["path"]) != source:
            raise ValueError("search source changed after computation")
    cases, jobs, cells_by_key, rows_by_key, manifests = [], [], {}, {}, {}
    for case, _, _ in CASES:
        rows, info = load_case(case)
        expected_info = next(item for item in request["cases"] if item["case"] == case)
        if info["sources"] != expected_info["sources"]:
            raise ValueError("source identities changed after search")
        selected = select_scope(rows)
        if pilot:
            selected = pilot_rows(selected)
        manifests[case] = []
        expected_names = set()
        for row in selected.to_dict("records"):
            path = owned(output / case / "cells" / f"r{row['r0_index']:03d}_i{row['total_index']:03d}.json")
            expected_names.add(path.name)
            cell = json.loads(path.read_text(encoding="utf-8"))
            # The raw trace remains hash-bound on disk; terminal replay needs
            # only selected/incumbent policies and their saved age states.
            cell.pop("candidates", None)
            key = (case, int(row["r0_index"]), int(row["total_index"]))
            if cell["fingerprint"] != request["fingerprint"] or (cell["case"], cell["r0_index"], cell["total_index"]) != key or cell["region"] != row["region"]:
                raise ValueError("checkpoint source/scope mismatch")
            if cell["global_optimality_certified"] is not False or cell["search_consensus_established"] is not False:
                raise ValueError("finite search incorrectly claims a certificate")
            jobs.append((row, cell))
            cells_by_key[key], rows_by_key[key] = cell, row
            manifests[case].append(record(path))
        actual_names = {p.name for p in (output / case / "cells").iterdir()}
        if (not pilot and actual_names != expected_names) or not expected_names.issubset(actual_names):
            raise ValueError("cell evidence is incomplete or contains unexpected entries")
        cases.append({**info, "selected_cells": len(selected), "core_cells": int(selected.region.eq("core").sum()), "boundary_cells": int(selected.region.eq("boundary").sum())})
    if len(jobs) != complete["selected_cells"]:
        raise ValueError("complete search count differs from exact scope")
    jobs.sort(key=lambda job: (job[1]["case"], int(job[0]["r0_index"]), int(job[0]["total_index"])))
    replays = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(_replay, jobs, chunksize=8):
            replays.append(result)
            if len(replays) % 500 == 0:
                print(json.dumps({"independent_replays": len(replays), "of": len(jobs)}), flush=True)
    reports, patches = [], {}
    for info in cases:
        case = info["case"]
        replayed = [r for r in replays if r["case"] == case]
        accepted = [r for r in replayed if r["accepted"]]
        sample = replayed[0]
        sample_key = (case, sample["r0_index"], sample["total_index"])
        columns = list(_patch_row(rows_by_key[sample_key], cells_by_key[sample_key], sample))
        patches[case] = pd.DataFrame([_patch_row(rows_by_key[(case, r["r0_index"], r["total_index"])], cells_by_key[(case, r["r0_index"], r["total_index"])], r) for r in accepted], columns=columns).sort_values(["total_index", "r0_index"])
        reports.append({**info, "accepted_cells": len(accepted), "maximum_replay_error": max(r["replay_error"] for r in replayed), "maximum_improvement_display_units": max((r["improvement_display_units"] for r in accepted), default=0.0), "global_optimality_certified": False, "search_consensus_established": False})
    report = {"status": "passed", "error_count": 0, "mode": "pilot" if pilot else "full", "fingerprint": request["fingerprint"], "replayed_cells": len(replays), "wall_seconds": time.perf_counter() - started, "checks": ["exact scope and source identities", "independent initial/second/third terminal replay", "eight-age mass bounds and cumulative ordering", "objective-specific population/IFR/YLL weights", "non-worsening versus replayed incumbent", "strict improvement versus original source before promotion", "reproduction numbers", "weighted resource totals"], "cases": reports}
    report_path = log / ("pilot_independent_review.json" if pilot else "independent_review.json")
    if report_path.exists():
        previous = json.loads(report_path.read_text(encoding="utf-8"))
        if {k: v for k, v in report.items() if k != "wall_seconds"} != {k: v for k, v in previous.items() if k != "wall_seconds"}:
            raise ValueError("independent replay differs from preceding immutable review")
        write_exact(log / f"review_repeat_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.json", {"review": record(report_path), "fresh_replay_wall_seconds": report["wall_seconds"], "replayed_cells": len(replays)})
        report = previous
    else:
        write_exact(report_path, report)
    return report, patches, manifests


def promote(run_name="v1", workers=8):
    if all((revision_path(case) / "validation.json").is_file() for case, _, _ in CASES):
        fingerprint = json.loads(owned(f"exploration_pipeline/logs/screening_transition_objective_refinement/{run_name}/request.json").read_text())["fingerprint"]
        checked = []
        for case, _, _ in CASES:
            rows, _ = load_case(case)
            _, info = apply_refinement(rows, case)
            if info["source_fingerprint"] != fingerprint:
                raise ValueError("existing companion belongs to another search run")
            checked.append({"case": case, "patch_rows": info["patch_rows"]})
        return {"status": "passed", "mode": "existing", "cases": checked}
    report, patches, manifests = audit_run(run_name, workers=workers)
    for case, _, _ in CASES:
        root = revision_path(case)
        info = next(item for item in report["cases"] if item["case"] == case)
        csv = patches[case].to_csv(index=False, lineterminator="\n").encode()
        path = owned(root / "summary.csv")
        if path.exists() and path.read_bytes() != csv:
            raise ValueError("refusing to replace an incompatible promoted patch")
        owned(root).mkdir(parents=True, exist_ok=True)
        if not path.exists():
            temporary = owned(path.with_suffix(".csv.tmp"))
            with temporary.open("xb") as stream:
                stream.write(csv)
            if owned(path).exists():
                raise ValueError("companion CSV appeared during publication")
            temporary.replace(owned(path))
        write_exact(root / "cell_manifest.json", manifests[case])
        write_exact(root / "independent_review.json", info)
        metadata = {"schema_version": "1.0", "case": case, "objective": info["objective"], "version": info["version"], "scope": "1 + 1e-10 < initial reopened Rt <= 1.6, plus one eight-neighbor grid ring", "base_grid_cells": 10201, "selected_cells": info["selected_cells"], "core_cells": info["core_cells"], "boundary_cells": info["boundary_cells"], "patch_rows": len(patches[case]), "source_fingerprint": report["fingerprint"], "sources": info["sources"], "scientific_code_sha256": info["scientific_code_sha256"], "source_search_warnings": info["source_warnings"], "quality_warning": WARNING, "unreplaced_original_search_diagnostics": "historical source diagnostics; not certificates for the refined policy", "global_optimality_certified": False, "search_consensus_established": False, "minimum_total_secondary_selection_certified": False, "auditor": record(Path(__file__)), "search_request": record(f"exploration_pipeline/logs/screening_transition_objective_refinement/{run_name}/request.json"), "search_completion": record(f"exploration_pipeline/logs/screening_transition_objective_refinement/{run_name}/completion.json"), "independent_review": record(f"exploration_pipeline/logs/screening_transition_objective_refinement/{run_name}/independent_review.json"), "artifacts": [record(root / name) for name in ("summary.csv", "cell_manifest.json", "independent_review.json")]}
        write_exact(root / "run_metadata.json", metadata)
        write_exact(root / "validation.json", {"status": "passed", "error_count": 0, "case": case, "validated_cells": info["selected_cells"], "accepted_cells": len(patches[case]), "run_metadata_sha256": record(root / "run_metadata.json")["sha256"], "global_optimality_certified": False, "search_consensus_established": False})
    return report


def apply_refinement(rows, case):
    root = revision_path(case)
    metadata = json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))
    validation = json.loads((root / "validation.json").read_text(encoding="utf-8"))
    if validation["status"] != "passed" or validation["error_count"] != 0 or validation["case"] != case or validation["run_metadata_sha256"] != record(root / "run_metadata.json")["sha256"]:
        raise ValueError("promoted objective-specific revision is invalid")
    for item in metadata["artifacts"] + metadata["sources"]:
        if record(item["path"]) != item:
            raise ValueError("promoted revision or original source changed")
    if not rows.objective.eq(metadata["objective"]).all():
        raise ValueError("wrong objective supplied to revision loader")
    base, _ = load_case(case)
    pd.testing.assert_frame_equal(rows.reset_index(drop=True), base, check_exact=False, rtol=1e-12, atol=1e-12)
    patch = pd.read_csv(root / "summary.csv")
    if len(patch) != metadata["patch_rows"] or len(patch) != validation["accepted_cells"] or patch.duplicated(["r0_index", "total_index"]).any():
        raise ValueError("promoted patch coverage differs from its validation")
    fields = [name for name in patch if name.startswith("buffer_") or name in ("qc_passed", "qc_warnings")]
    if set(patch) != set(fields) | {"r0_index", "total_index"} or set(fields) - set(rows):
        raise ValueError("patch attempts to modify an initial/vaccination or unknown field")
    updated = rows.copy().set_index(["r0_index", "total_index"])
    patch = patch.set_index(["r0_index", "total_index"])
    if not set(patch.index).issubset(set(updated.index)):
        raise ValueError("patch contains out-of-grid coordinates")
    updated.loc[patch.index, fields] = patch[fields]
    updated = updated.reset_index()[rows.columns]
    updated.index = rows.index
    return updated, {**metadata, "revision_path": root.relative_to(ROOT).as_posix(), "summary_sha256": record(root / "summary.csv")["sha256"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pilot-check", action="store_true")
    mode.add_argument("--promote", action="store_true")
    mode.add_argument("--check-only", action="store_true")
    parser.add_argument("--run-name", default="v1")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    if not 1 <= args.workers <= 16 or not re.fullmatch(r"[A-Za-z0-9_-]{1,48}", args.run_name):
        raise ValueError("invalid finite worker count or run name")
    if args.pilot_check:
        report = audit_run(args.run_name, pilot=True, workers=args.workers)[0]
    elif args.promote:
        report = promote(args.run_name, args.workers)
    else:
        report = {"status": "passed", "cases": []}
        for case, _, _ in CASES:
            rows, _ = load_case(case)
            _, info = apply_refinement(rows, case)
            report["cases"].append({"case": case, "patch_rows": info["patch_rows"]})
    brief = {key: report[key] for key in ("status", "mode", "replayed_cells", "wall_seconds") if key in report}
    brief["cases"] = [{key: info[key] for key in ("case", "selected_cells", "accepted_cells", "patch_rows", "maximum_replay_error", "maximum_improvement_display_units") if key in info} for info in report["cases"]]
    print(json.dumps(brief, indent=2), flush=True)


if __name__ == "__main__":
    main()
