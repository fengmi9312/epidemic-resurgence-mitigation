"""Locally refine the transition threshold band for v5_c/v7_c/v6_d/v6_y."""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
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
from scipy.optimize import brentq, minimize

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context, evaluate_buffer_states, evaluate_fixed_first_state, reopened_rt_after_first, terminal_state_payload
from experiments.screening_transition_examples.run import owned, record
from exploration_pipeline.prototypes.screening_transition_threshold_refinement import _directions
from src.epidemiology import effective_reproduction_number

ROOT = Path(__file__).resolve().parents[2]
CASES = (("v5_c", "v5", "cumulative_infections"), ("v7_c", "v7", "cumulative_infections"), ("v6_d", "v6", "deaths"), ("v6_y", "v6", "yll"))
BANDS = ("0_19", "20_39", "40_59", "60_plus")
SEED = 20261107
RT_MAX = 1.6
GAIN_TOLERANCE = 1e-9  # Objective divided by the sum of its positive risk weights.


def write_exact(path, value):
    path = owned(path)
    content = (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()
    if path.exists():
        if path.read_bytes() != content:
            raise ValueError(f"refusing to overwrite different evidence: {path}")
        return
    owned(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = owned(path.with_suffix(path.suffix + ".tmp"))
    with temporary.open("xb") as stream:
        stream.write(content)
    if owned(path).exists():
        raise ValueError("destination appeared during atomic publication")
    temporary.replace(owned(path))


def load_case(case):
    _, version, objective = next(item for item in CASES if item[0] == case)
    folder = owned(f"outputs/first_opt_screening_dynamics/{version}")
    config = owned(f"config/experiments/first_opt_screening_dynamics_{version}.json")
    metadata = json.loads((folder / "run_metadata.json").read_text(encoding="utf-8"))
    validation = json.loads((folder / "validation.json").read_text(encoding="utf-8"))
    if validation["error_count"] != 0 or validation["status"] not in ("valid", "valid_with_warnings"):
        raise ValueError("source validation failed")
    if (metadata["study"], metadata["version"]) != ("first_opt_screening_dynamics", version):
        raise ValueError("wrong source identity")
    if code_sha256(config) != metadata["code_sha256"] or record(config)["sha256"] != metadata["config_sha256"]:
        raise ValueError("scientific code or configuration differs from accepted source")
    paths = [config, folder / "run_metadata.json", folder / "validation.json"]
    for item in [*metadata["inputs"], *metadata["artifacts"].values()]:
        path = owned(item["path"])
        if record(path)["sha256"] != item["sha256"]:
            raise ValueError(f"source artifact differs: {path}")
        paths.append(path)
    for stage, gate in metadata["validation_gates"].items():
        path = owned(folder / gate["path"])
        evidence = json.loads(path.read_text(encoding="utf-8"))
        if record(path)["sha256"] != gate["sha256"] or evidence["error_count"] != 0:
            raise ValueError(f"source {stage} gate differs or failed")
        paths.append(path)
    rows = pd.read_csv(folder / "summary.csv.gz")
    rows = rows[rows.objective.eq(objective)].sort_values(["total_index", "r0_index"]).reset_index(drop=True)
    if len(rows) != 10201 or not np.array_equal(rows.total_index, np.repeat(np.arange(101), 101)) or not np.array_equal(rows.r0_index, np.tile(np.arange(101), 101)):
        raise ValueError("source is not the complete objective-specific grid")
    return rows, {"case": case, "version": version, "objective": objective, "sources": [record(p) for p in sorted(set(paths))], "source_warnings": validation.get("warnings", []), "scientific_code_sha256": metadata["code_sha256"]}


def select_scope(rows):
    rt = rows.buffer_rt_before.to_numpy(float).reshape(101, 101)
    core = (rt > 1 + 1e-10) & (rt <= RT_MAX)
    padded = np.pad(core, 1)
    expanded = np.logical_or.reduce([padded[i:i + 101, j:j + 101] for i in range(3) for j in range(3)])
    selected = rows.loc[expanded.ravel()].copy()
    selected["region"] = np.where(core.ravel()[expanded.ravel()], "core", "boundary")
    return selected


def pilot_rows(selected):
    chosen = []
    core = selected[selected.region.eq("core")]
    for r0, rt in ((1.3, 1.01), (3, 1.02), (3, 1.5), (7, 1.02), (7, 1.5), (11, 1.3)):
        ordered = ((core.r0 - r0).abs() + (core.buffer_rt_before - rt).abs()).sort_values().index
        chosen.append(next(index for index in ordered if index not in chosen))
    for mask in (selected.buffer_rt_before > RT_MAX, selected.buffer_rt_before <= 1 + 1e-10):
        candidates = selected[mask & selected.region.eq("boundary")]
        if len(candidates):
            chosen.append(candidates.index[len(candidates) // 2])
    return selected.loc[chosen]


@lru_cache(maxsize=3)
def settings_for(version):
    return load_settings(ROOT / f"config/experiments/first_opt_screening_dynamics_{version}.json")


@lru_cache(maxsize=12)
def context_for(version, r0):
    return build_experiment_context(settings_for(version), r0)


def refine_cell(row, extra_directions=0, seed_offset=0):
    started = time.perf_counter()
    cpu_started = time.process_time()
    case = row["case"]
    case_index, (_, version, objective) = next((i, item) for i, item in enumerate(CASES) if item[0] == case)
    context, settings = context_for(version, float(row["r0"])), settings_for(version)
    weights = np.asarray(context.objective_weights[objective], float)
    weight_sum = float(weights.sum())
    initial = np.array([row[f"first_opt_screening_{band}"] for band in BANDS])
    old = np.array([row[f"buffer_screening_{band}"] for band in BANDS])
    first = evaluate_fixed_first_state(context, settings, initial, strict=True)
    payload = terminal_state_payload(context, first)
    for metric, value in payload["normalized_totals"].items():
        if not np.isclose(value, row[f"first_opt_first_{metric}_normalized"], rtol=1e-10, atol=1e-10):
            raise ValueError("fixed initial terminal replay differs from source")
    rt_before = reopened_rt_after_first(context, first)
    if abs(rt_before - row["buffer_rt_before"]) > 1e-8:
        raise ValueError("initial withdrawal Rt differs from source")
    cache, candidates, local_records = {}, [], []

    def evaluate(policy):
        policy = np.asarray(policy, float)
        if policy.shape != (4,) or not np.isfinite(policy).all() or np.any((policy < -1e-10) | (policy > 1 + 1e-10)):
            raise ValueError("search policy outside screening box")
        policy = np.clip(policy, 0, 1)
        key = policy.tobytes()
        if key not in cache:
            second, third = evaluate_buffer_states(context, settings, first, policy, strict=True)
            cache[key] = (float(weights @ third), second, third, reopened_rt_after_first(context, second))
        return cache[key]

    def retain(policy, method):
        policy = np.clip(np.asarray(policy, float), 0, 1)
        result = evaluate(policy)
        candidates.append((result[0], policy.copy(), method))
        return result

    old_score = retain(old, "saved_incumbent")[0]
    source_score = float(row[f"buffer_third_{objective}_normalized"])
    if abs(old_score - source_score) > max(1e-12, weight_sum * 1e-8):
        raise ValueError("saved transition replay differs from source objective")
    zero_result = retain(np.zeros(4), "direct_withdrawal")
    susceptible = np.asarray(context.initial_state.total) - first

    def onset_rt(policy):
        return effective_reproduction_number(susceptible, context.open_parameters.transmission_matrix, context.model.effective_infectiousness_for_screening(policy))

    seed = SEED + case_index * 1_000_000 + int(row["r0_index"]) * 101 + int(row["total_index"]) + seed_offset
    directions = _directions(old, initial, seed)
    if extra_directions:
        rng = np.random.default_rng(seed + 100_000_000)
        directions += [x / x.max() for x in rng.uniform(0.01, 1, size=(extra_directions, 4))]
    roots = 0
    if rt_before > 1 + 1e-10:
        for direction in directions:
            limit = 1.0
            if onset_rt(direction) < 1:
                limit = brentq(lambda alpha: onset_rt(alpha * direction) - 1, 0, 1, xtol=1e-12)
            for fraction in (0.0001, 0.001, 0.01, 0.05, 0.2, 0.5, 0.8, 0.98, 1.0):
                retain(fraction * limit * direction, "ray_sample")
            if zero_result[3] < 1 and evaluate(limit * direction)[3] > 1:
                alpha = brentq(lambda a: evaluate(a * direction)[3] - 1, 0, limit, xtol=1e-12)
                for value in (max(0.0, alpha - 1e-5 * max(alpha, 1e-3)), alpha, min(limit, alpha + 1e-5 * max(alpha, 1e-3))):
                    retain(value * direction, "reopening_threshold_neighborhood")
                roots += 1
        starts = []
        for _, policy, _ in sorted(candidates, key=lambda item: item[0]):
            if not any(np.max(abs(policy - previous)) < 1e-5 for previous in starts):
                starts.append(policy)
            if len(starts) == 4:
                break
        for start in starts:
            result = minimize(lambda policy: evaluate(policy)[0] / weight_sum, start, method="SLSQP", bounds=[(0, 1)] * 4, options={"maxiter": 100, "ftol": 1e-11, "eps": 1e-7})
            if np.isfinite(result.x).all() and np.all((result.x >= -1e-10) & (result.x <= 1 + 1e-10)):
                retain(result.x, "slsqp_candidate")
            local_records.append({"success": bool(result.success), "status": int(result.status), "iterations": int(result.nit), "message": str(result.message)})
    score, policy, method = min(candidates, key=lambda item: item[0])
    adopted = bool((old_score - score) / weight_sum > GAIN_TOLERANCE and rt_before > 1 + 1e-10)
    if not adopted:
        score, policy, method = old_score, old.copy(), "saved_incumbent"
    _, second, third, rt_after = evaluate(policy)
    if score > old_score or np.any(second < first - 1e-12) or np.any(third < second - 1e-12):
        raise ValueError("candidate worsens objective or reverses cumulative state")
    return {"case": case, "objective": objective, "r0_index": int(row["r0_index"]), "total_index": int(row["total_index"]), "r0": float(row["r0"]), "initial_intensity": float(row["target_screening_total"]), "region": row["region"],
            "old_objective_normalized": old_score, "source_objective_normalized": source_score, "new_objective_normalized": score, "adopted": adopted,
            "improvement_display_units": (100 if objective == "cumulative_infections" else 100000) * (old_score - score),
            "initial_policy": initial.tolist(), "old_policy": old.tolist(), "policy": policy.tolist(),
            "first_by_age": first.tolist(), "second_by_age": second.tolist(), "third_by_age": third.tolist(),
            "rt_before": rt_before, "rt_after": rt_after, "new_total": float(context.screening_resource_weights @ policy),
            "selected_method": method, "threshold_roots": roots, "evaluations": len(cache), "directions": len(directions), "local_searches": local_records,
            "candidates": [{"objective_normalized": value, "policy": control.tolist(), "method": label} for value, control, label in candidates],
            "seed": seed, "elapsed_seconds": time.perf_counter() - started, "cpu_seconds": time.process_time() - cpu_started, "global_optimality_certified": False, "search_consensus_established": False}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--run-name", default="v1")
    args = parser.parse_args(argv)
    if not 1 <= args.workers <= 16 or not re.fullmatch(r"[A-Za-z0-9_-]{1,48}", args.run_name):
        raise ValueError("invalid finite worker count or run name")
    started = time.perf_counter()
    output = owned(f"exploration_pipeline/outputs/screening_transition_objective_refinement/{args.run_name}")
    log = owned(f"exploration_pipeline/logs/screening_transition_objective_refinement/{args.run_name}")
    case_sources, selected_rows, pilot_keys = [], [], set()
    for case, _, _ in CASES:
        rows, info = load_case(case)
        selected = select_scope(rows)
        case_sources.append({**info, "core_cells": int(selected.region.eq("core").sum()), "boundary_cells": int(selected.region.eq("boundary").sum()), "selected_cells": len(selected)})
        pilot = pilot_rows(selected)
        pilot_keys.update((case, int(r.r0_index), int(r.total_index)) for r in pilot.itertuples())
        chosen = pilot if args.pilot else selected
        selected_rows += [{**row, "case": case} for row in chosen.sort_values(["r0_index", "total_index"]).to_dict("records")]
    request = {"algorithm": record(Path(__file__)), "directions_source": record(ROOT / "exploration_pipeline/prototypes/screening_transition_threshold_refinement.py"), "cases": case_sources, "rt_max": RT_MAX, "boundary_ring": 1, "seed": SEED, "scaled_gain_tolerance": GAIN_TOLERANCE}
    fingerprint = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()
    write_exact(log / "request.json", {**request, "fingerprint": fingerprint})
    completion_path = log / ("pilot.json" if args.pilot else "completion.json")
    if completion_path.exists():
        complete = json.loads(completion_path.read_text())
        if complete["fingerprint"] != fingerprint or complete["status"] != "complete":
            raise ValueError("existing completion is incompatible")
        print(json.dumps({"status": "already_complete", "receipt": str(completion_path.relative_to(ROOT))}), flush=True)
        return
    results, jobs = [], []
    new_cpu_seconds = 0.0
    for row in selected_rows:
        path = output / row["case"] / "cells" / f"r{row['r0_index']:03d}_i{row['total_index']:03d}.json"
        if path.exists():
            saved = json.loads(path.read_text())
            if saved["fingerprint"] != fingerprint:
                raise ValueError("checkpoint belongs to a different computation")
            results.append(saved)
        else:
            jobs.append((row, path))
    print(json.dumps({"mode": "pilot" if args.pilot else "full", "selected": len(selected_rows), "cached": len(results), "workers": args.workers}), flush=True)
    pool = ProcessPoolExecutor(max_workers=args.workers)
    pending, iterator = {}, iter(jobs)

    def dispatch():
        item = next(iterator, None)
        if item is not None:
            row, path = item
            key = (row["case"], row["r0_index"], row["total_index"])
            pending[pool.submit(refine_cell, row, 32 if key in pilot_keys else 0)] = (row, path)

    try:
        for _ in range(min(2 * args.workers, len(jobs))):
            dispatch()
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                row, path = pending.pop(future)
                result = future.result()
                result["fingerprint"] = fingerprint
                write_exact(path, result)
                results.append(result)
                new_cpu_seconds += result["cpu_seconds"]
                dispatch()
                if args.pilot or len(results) % 50 == 0:
                    print(json.dumps({"completed": len(results), "of": len(selected_rows), "last_case": row["case"], "last_seconds": result["elapsed_seconds"], "wall_seconds": time.perf_counter() - started}), flush=True)
    except BaseException as error:
        for future in pending:
            future.cancel()
        write_exact(log / f"failure_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.json", {"status": "failed", "error": repr(error), "completed": len(results), "job": {key: row.get(key) for key in ("case", "r0_index", "total_index")}, "fingerprint": fingerprint})
        raise
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
    for info in case_sources:
        for source in info["sources"]:
            if record(source["path"]) != source:
                raise ValueError("source changed during search")
    summary = []
    for case, _, objective in CASES:
        cells = [item for item in results if item["case"] == case]
        summary.append({"case": case, "objective": objective, "cells": len(cells), "adopted": sum(item["adopted"] for item in cells), "max_improvement_display_units": max(item["improvement_display_units"] for item in cells), "median_cell_seconds": float(np.median([item["elapsed_seconds"] for item in cells])), "local_search_warnings": sum(not search["success"] for item in cells for search in item["local_searches"])})
    complete = {"status": "complete", "mode": "pilot" if args.pilot else "full", "fingerprint": fingerprint, "selected_cells": len(results), "workers": args.workers, "wall_seconds": time.perf_counter() - started, "new_worker_cpu_seconds": new_cpu_seconds, "cached_cells": len(results) - len(jobs), "completed_at_utc": datetime.now(timezone.utc).isoformat(), "cases": summary, "global_optimality_certified": False, "search_consensus_established": False}
    write_exact(completion_path, complete)
    print(json.dumps(complete), flush=True)


if __name__ == "__main__":
    main()
