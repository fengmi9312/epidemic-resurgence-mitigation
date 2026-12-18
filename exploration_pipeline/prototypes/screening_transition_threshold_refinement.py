"""Refine saved v6 transitional screening near the initial withdrawal threshold."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import time

for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_variable] = "1"

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize

from experiments.first_opt_screening_dynamics.configuration import load_settings, code_sha256
from experiments.first_opt_screening_dynamics.model import build_experiment_context, evaluate_fixed_first_state, evaluate_buffer_states, reopened_rt_after_first
from src.epidemiology import effective_reproduction_number


ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config/experiments/first_opt_screening_dynamics_v6.json"
SOURCE = ROOT / "outputs/first_opt_screening_dynamics/v6"
OUTPUT = ROOT / "exploration_pipeline/outputs/screening_transition_threshold_refinement/v1"
LOG = ROOT / "exploration_pipeline/logs/screening_transition_threshold_refinement/v1"
BANDS = ("0_19", "20_39", "40_59", "60_plus")
RT_MAX = 1.6
SEED = 20261031


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _destination(path, owner):
    path, owner = path.resolve(), owner.resolve()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner):
        raise ValueError("diagnostic write escapes its repository owner")
    return path


def _json_write(path, record, owner):
    path = _destination(path, owner)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = _destination(path.with_suffix(path.suffix + ".tmp"), owner)
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


@lru_cache(maxsize=1)
def _settings():
    return load_settings(CONFIG)


@lru_cache(maxsize=16)
def _context(r0):
    return build_experiment_context(_settings(), r0)


def _directions(old, initial, seed):
    directions = [np.array([(mask >> group) & 1 for group in range(4)], dtype=float) for mask in range(1, 16)]
    directions += [old, initial]
    rng = np.random.default_rng(seed)
    directions += list(rng.uniform(0.05, 1, size=(4, 4)))
    unique = []
    for direction in directions:
        if np.max(direction) <= 0:
            continue
        direction = direction / np.max(direction)
        if not any(np.allclose(direction, previous, rtol=0, atol=1e-12) for previous in unique):
            unique.append(direction)
    return unique


def _refine(row):
    started = time.perf_counter()
    r0 = float(row["r0"])
    context, settings = _context(r0), _settings()
    weights = context.population_counts / context.population_counts.sum()
    initial = np.array([row[f"first_opt_screening_{band}"] for band in BANDS])
    old = np.array([row[f"buffer_screening_{band}"] for band in BANDS])
    first = evaluate_fixed_first_state(context, settings, initial, strict=True)
    if abs(float(weights @ first) - row["first_opt_first_cumulative_infections_normalized"]) > 1e-9:
        raise ValueError("first-terminal replay disagrees with saved source")
    rt_before = reopened_rt_after_first(context, first)
    if abs(rt_before - row["buffer_rt_before"]) > 1e-8:
        raise ValueError("initial withdrawal Rt disagrees with saved source")
    cache, candidates, local_records = {}, [], []

    def evaluate(policy):
        policy = np.asarray(policy, dtype=float)
        key = policy.tobytes()
        if key not in cache:
            second, third = evaluate_buffer_states(context, settings, first, policy, strict=True)
            cache[key] = (float(weights @ third), second, third, reopened_rt_after_first(context, second))
        return cache[key]

    def retain(policy, method):
        policy = np.clip(np.asarray(policy, dtype=float), 0, 1)
        result = evaluate(policy)
        candidates.append((result[0], policy.copy(), method))
        return result

    old_score = retain(old, "saved_incumbent")[0]
    if abs(old_score - row["buffer_third_cumulative_infections_normalized"]) > 1e-8:
        raise ValueError("saved transition replay disagrees with source")
    zero_result = retain(np.zeros(4), "direct_withdrawal")
    susceptible = np.asarray(context.initial_state.total) - first

    def onset_rt(policy):
        return effective_reproduction_number(susceptible, context.open_parameters.transmission_matrix, context.model.effective_infectiousness_for_screening(policy))

    directions = _directions(old, initial, SEED + int(row["r0_index"]) * 101 + int(row["total_index"]))
    root_count = 0
    for direction in directions:
        limit = 1.0
        if onset_rt(direction) < 1:
            limit = brentq(lambda alpha: onset_rt(alpha * direction) - 1, 0, 1, xtol=1e-12)
        for fraction in (0.05, 0.2, 0.5, 0.8, 0.98, 1.0):
            retain(fraction * limit * direction, "ray_sample")
        upper_result = evaluate(limit * direction)
        if zero_result[3] < 1 and upper_result[3] > 1:
            alpha = brentq(lambda value: evaluate(value * direction)[3] - 1, 0, limit, xtol=1e-12)
            retain(alpha * direction, "reopening_threshold_root")
            root_count += 1
    starts = []
    for _, candidate, _ in sorted(candidates, key=lambda item: item[0]):
        if not any(np.max(np.abs(candidate - previous)) < 1e-5 for previous in starts):
            starts.append(candidate)
        if len(starts) == 4:
            break
    for start in starts:
        result = minimize(lambda policy: evaluate(policy)[0], start, method="SLSQP", bounds=[(0, 1)] * 4,
                          options={"maxiter": 100, "ftol": 1e-11, "eps": 1e-7})
        if np.isfinite(result.x).all() and np.all(result.x >= -1e-10) and np.all(result.x <= 1 + 1e-10):
            retain(result.x, "slsqp_candidate")
        local_records.append({"success": bool(result.success), "status": int(result.status), "iterations": int(result.nit), "message": str(result.message)})
    score, policy, method = min(candidates, key=lambda item: item[0])
    _, second, third, rt_after = evaluate(policy)
    if score > old_score + 1e-12 or np.any(second < first - 1e-12) or np.any(third < second - 1e-12):
        raise ValueError("refinement violates improvement or cumulative-state ordering")
    return {"r0_index": int(row["r0_index"]), "total_index": int(row["total_index"]), "r0": r0,
            "initial_intensity": float(row["target_screening_total"]), "rt_before": rt_before,
            "first_final": float(weights @ first), "old_final": old_score, "new_final": score,
            "improvement_pp": 100 * (old_score - score), "old_total": float(context.screening_resource_weights @ old),
            "new_total": float(context.screening_resource_weights @ policy), "second_final": float(weights @ second), "rt_after": rt_after,
            **{f"screening_{band}": float(value) for band, value in zip(BANDS, policy)},
            "elapsed_seconds": time.perf_counter() - started, "evaluations": len(cache), "direction_count": len(directions), "threshold_roots": root_count,
            "selected_method": method, "local_searches": local_records, "global_optimality_certified": False,
            "first_by_age": first.tolist(), "second_by_age": second.tolist(), "third_by_age": third.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        raise ValueError("workers must be between 1 and 16")
    started = time.perf_counter()
    metadata = json.loads((SOURCE / "run_metadata.json").read_text())
    validation = json.loads((SOURCE / "validation.json").read_text())
    if validation.get("error_count", 0) or not str(validation.get("status", "")).startswith("valid"):
        raise ValueError("source aggregate validation failed")
    if code_sha256(CONFIG) != metadata["code_sha256"] or _sha(CONFIG) != metadata["config_sha256"]:
        raise ValueError("source model/config fingerprint differs")
    source_hashes = {str(p.relative_to(ROOT)): _sha(p) for p in (CONFIG, SOURCE / "summary.csv.gz", SOURCE / "run_metadata.json", SOURCE / "validation.json")}
    for item in metadata["inputs"]:
        if item.get("name") == "mixing_dataset":
            path = ROOT / item["path"]
            if _sha(path) != item["sha256"]:
                raise ValueError("contact source differs")
            source_hashes[str(path.relative_to(ROOT))] = _sha(path)
    curated = {str(p.relative_to(ROOT)): _sha(p) for p in (ROOT / "figures/plots").rglob("*.png")}
    fingerprint = hashlib.sha256(json.dumps({"source": source_hashes, "script": _sha(Path(__file__)), "rt_max": RT_MAX}, sort_keys=True).encode()).hexdigest()
    source = pd.read_csv(SOURCE / "summary.csv.gz")
    source = source[source.objective.eq("cumulative_infections")].copy()
    selected = source[(source.buffer_rt_before > 1 + 1e-10) & (source.buffer_rt_before <= RT_MAX)]
    if args.pilot:
        selected = pd.concat([selected.loc[((selected.r0 - r0).abs() + (selected.buffer_rt_before - rt).abs()).idxmin():].iloc[:1] for r0, rt in [(3, 1.001), (3, 1.06), (3, 1.27), (3, 1.5), (7, 1.1), (7, 1.4), (11, 1.17), (11, 1.53)]]).drop_duplicates(["r0_index", "total_index"])
    jobs, results = [], []
    for row in selected.to_dict("records"):
        path = OUTPUT / "cells" / f"r{int(row['r0_index']):03d}_i{int(row['total_index']):03d}.json"
        if path.exists():
            saved = json.loads(path.read_text())
            if saved.get("fingerprint") != fingerprint:
                raise ValueError("existing checkpoint belongs to a different diagnostic; use a new version")
            results.append(saved)
        else:
            jobs.append(row)
    print(json.dumps({"mode": "pilot" if args.pilot else "band", "selected": len(selected), "cached": len(results), "workers": args.workers}), flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(_refine, row): row for row in jobs}
        for future in as_completed(futures):
            result = future.result()
            result["fingerprint"] = fingerprint
            path = OUTPUT / "cells" / f"r{result['r0_index']:03d}_i{result['total_index']:03d}.json"
            _json_write(path, result, ROOT / "exploration_pipeline/outputs")
            results.append(result)
            if args.pilot or len(results) % 100 == 0:
                print(json.dumps({"completed": len(results), "of": len(selected), "last_seconds": result["elapsed_seconds"], "last_improvement_pp": result["improvement_pp"], "wall_seconds": time.perf_counter() - started}), flush=True)
    results.sort(key=lambda row: (row["total_index"], row["r0_index"]))
    scalar_keys = [key for key, value in results[0].items() if not isinstance(value, (dict, list))]
    csv_path = _destination(OUTPUT / ("pilot.csv" if args.pilot else "summary.csv"), ROOT / "exploration_pipeline/outputs")
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=scalar_keys)
        writer.writeheader()
        writer.writerows({key: row[key] for key in scalar_keys} for row in results)
    for relative, digest in {**source_hashes, **curated}.items():
        if _sha(ROOT / relative) != digest:
            raise ValueError(f"source/curated artifact changed: {relative}")
    record = {"status": "passed", "mode": "pilot" if args.pilot else "band", "selected_cells": len(selected), "fingerprint": fingerprint,
              "rt_band": [1, RT_MAX], "workers": args.workers, "wall_seconds": time.perf_counter() - started,
              "summed_cell_seconds": sum(row["elapsed_seconds"] for row in results),
              "improved_cells_gt_1e_6_pp": sum(row["improvement_pp"] > 1e-6 for row in results),
              "max_improvement_pp": max(row["improvement_pp"] for row in results),
              "median_cell_seconds": float(np.median([row["elapsed_seconds"] for row in results])),
              "sources": source_hashes, "source_validation": validation, "unchanged_curated_png_count": len(curated),
              "global_optimality_certified": False, "csv_sha256": _sha(csv_path), "csv": str(csv_path.relative_to(ROOT))}
    _json_write(LOG / ("pilot.json" if args.pilot else "validation.json"), record, ROOT / "exploration_pipeline/logs")
    print(json.dumps({key: record[key] for key in ("status", "selected_cells", "wall_seconds", "median_cell_seconds", "max_improvement_pp")}), flush=True)


if __name__ == "__main__":
    main()
