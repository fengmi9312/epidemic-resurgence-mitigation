"""Scan both strict closure endpoints on the complete School/Work/Other grids."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np

from src.epidemiology import effective_reproduction_number

from .science import CAPS, LOG, OBJECTIVES, OUTPUT, SETTINGS, atomic_path, build_evaluator, checked, load_study, read_json, record, save_json


SCAN_R0 = (3, 9)
GRID = 101
RATES = np.arange(GRID, dtype=float) / (GRID - 1)
GRID_SHAPE = (GRID,) * len(SETTINGS)
CELLS_PER_R0 = GRID ** len(SETTINGS)
POINTS = len(SCAN_R0) * CELLS_PER_R0
SHARDS = OUTPUT / "scan_shards"
GRID_FILE = OUTPUT / "grid.npz"
CANDIDATES_FILE = OUTPUT / "grid_candidates.json"
VALIDATION_FILE = OUTPUT / "scan_validation.json"
_EVALUATORS = {}


def _utc():
    return datetime.now(timezone.utc).isoformat()


def _write_grid(path: Path, **values) -> None:
    with atomic_path(path) as temporary, checked(temporary).open("xb") as stream:
        np.savez_compressed(stream, **values)


def _point(evaluator, closure):
    result = evaluator.evaluate(np.asarray(closure, dtype=float), strict=True)
    on, post = np.asarray([result.normalized_totals[objective] for objective in OBJECTIVES]).T
    return on, post, 1 - result.cumulative_states[0]


def _reopened_rt(context, susceptible):
    opened = context.open_parameters
    return effective_reproduction_number(susceptible, opened.transmission_matrix, opened.effective_infectiousness)


def pilot(manifest_sha: str) -> dict:
    """Strictly replay a bounded spread and both sides of the reopened threshold."""
    study = load_study()
    random = np.random.default_rng(20261204)
    samples = []
    for r0 in SCAN_R0:
        context, evaluator = build_evaluator(study, r0)
        coordinates = {(i, j, k) for i in (0, 50, 100) for j in (0, 50, 100) for k in (0, 50, 100)}
        coordinates.update(tuple(point) for point in random.integers(0, GRID, size=(64, len(SETTINGS))))
        low, high = 0, GRID - 1
        while high - low > 1:
            middle = (low + high) // 2
            coordinate = (middle,) * len(SETTINGS)
            coordinates.add(coordinate)
            _, _, susceptible = _point(evaluator, RATES[list(coordinate)])
            if _reopened_rt(context, susceptible) < 1:
                low = middle
            else:
                high = middle
        for site in (low, high):
            coordinates.add((site,) * len(SETTINGS))
        evaluator._cache.clear()
        for coordinate in sorted(coordinates):
            started = time.perf_counter()
            on, post, susceptible = _point(evaluator, RATES[list(coordinate)])
            elapsed = time.perf_counter() - started
            if not np.isfinite(on).all() or not np.isfinite(post).all() or np.any(post < on - 1e-12):
                raise ValueError("pilot returned invalid strict phase outcomes")
            samples.append({"r0": r0, "indices": [int(i) for i in coordinate], "seconds": elapsed,
                            "reopened_rt": _reopened_rt(context, susceptible)})
    times = np.asarray([item["seconds"] for item in samples])
    return {"manifest_sha256": manifest_sha, "points": len(samples), "seconds_per_point_mean": float(times.mean()),
            "seconds_per_point_p95": float(np.percentile(times, 95)), "seconds_per_point_max": float(times.max()),
            "samples": samples}


def _initialize_evaluators():
    global _EVALUATORS
    study = load_study()
    _EVALUATORS = {r0: build_evaluator(study, r0)[1] for r0 in SCAN_R0}


def _row(coordinate):
    r0, school, work = coordinate
    evaluator = _EVALUATORS[r0]
    on = np.empty((GRID, len(OBJECTIVES)))
    post = np.empty_like(on)
    susceptible = np.empty((GRID, len(evaluator.context.mixing.age_labels)))
    closure = np.array([RATES[school], RATES[work], 0.0])
    for other, rate in enumerate(RATES):
        closure[2] = rate
        on[other], post[other], susceptible[other] = _point(evaluator, closure)
    # Prefix rows are disjoint, so retaining their per-policy cache provides no benefit.
    evaluator._cache.clear()
    return work, on, post, susceptible


def _shard(r0, school):
    return SHARDS / f"r0_{r0}_school_{school:03d}.npz"


def _read_shard(r0, school, manifest_sha):
    path = checked(_shard(r0, school))
    with np.load(path, allow_pickle=False) as grid:
        if (int(grid["r0"]), int(grid["school"]), str(grid["manifest_sha256"])) != (r0, school, manifest_sha):
            raise ValueError(f"scan prefix has the wrong identity: {path}")
        arrays = tuple(grid[key] for key in ("on", "post", "susceptible_on"))
    if tuple(array.shape for array in arrays) != ((GRID, GRID, len(OBJECTIVES)),) * 2 + ((GRID, GRID, 8),):
        raise ValueError(f"scan prefix has the wrong array shape: {path}")
    if any(array.dtype != np.dtype("float64") or not np.isfinite(array).all() for array in arrays):
        raise ValueError(f"scan prefix has invalid values: {path}")
    return arrays


def _complete_shard(r0, school, manifest_sha, pool):
    path = checked(_shard(r0, school))
    started = time.monotonic()
    if not path.exists():
        on = np.empty((GRID, GRID, len(OBJECTIVES)))
        post = np.empty_like(on)
        susceptible = np.empty((GRID, GRID, 8))
        seen = np.zeros(GRID, dtype=bool)
        rows = ((r0, school, work) for work in range(GRID))
        for work, on_row, post_row, susceptible_row in pool.imap_unordered(_row, rows, chunksize=1):
            if seen[work]:
                raise ValueError("repeated work coordinate in a scan prefix")
            seen[work] = True
            on[work], post[work], susceptible[work] = on_row, post_row, susceptible_row
        if not seen.all():
            raise ValueError("missing work coordinate in a scan prefix")
        _write_grid(path, r0=r0, school=school, manifest_sha256=manifest_sha, on=on, post=post, susceptible_on=susceptible)
    _read_shard(r0, school, manifest_sha)
    return {**record(path), "r0": r0, "school": school, "points": GRID**2, "seconds": time.monotonic() - started}


def compute(manifest_sha: str, chunk_index: int, chunk_count: int, workers: int) -> dict:
    """Compute the assigned R0/School prefixes, distributing Work rows within each prefix."""
    if not 0 <= chunk_index < chunk_count <= len(SCAN_R0) * GRID or not 1 <= workers <= GRID:
        raise ValueError("invalid scan array allocation")
    started = _utc()
    indices = [(r0, index) for i, r0 in enumerate(SCAN_R0) for index in range(GRID) if (i * GRID + index) % chunk_count == chunk_index]
    _initialize_evaluators()
    with multiprocessing.get_context("fork").Pool(workers) as pool:
        prefixes = [_complete_shard(r0, index, manifest_sha, pool) for r0, index in indices]
    receipt = {"status": "complete", "manifest_sha256": manifest_sha, "chunk_index": chunk_index, "chunk_count": chunk_count,
               "workers": workers, "points": len(indices) * GRID**2, "prefixes": prefixes, "started_utc": started, "finished_utc": _utc()}
    save_json(LOG / "scan_receipts" / f"chunk_{chunk_index:03d}.json", receipt)
    return receipt


def _load_grid(expected: dict, manifest_sha: str):
    if record(GRID_FILE) != expected:
        raise ValueError("closure grid digest differs from its accepted aggregate")
    with np.load(checked(GRID_FILE), allow_pickle=False) as grid:
        if (str(grid["manifest_sha256"]) != manifest_sha or tuple(grid["r0"]) != SCAN_R0 or not np.array_equal(grid["rates"], RATES)
                or tuple(grid["objectives"]) != OBJECTIVES or tuple(grid["settings"]) != SETTINGS):
            raise ValueError("closure grid coordinates or source identity differ")
        on, post, susceptible = (grid[name] for name in ("on", "post", "susceptible_on"))
    return on, post, susceptible


def _verify_states(on, post, susceptible, context):
    if any(np.any((values < 0) | (values > 1)) for values in (on, post, susceptible)) or np.any(post < on - 1e-12):
        raise ValueError("grid contains an invalid cumulative state or phase ordering")
    weights = np.asarray([context.objective_weights[objective] for objective in OBJECTIVES])
    np.testing.assert_allclose(on, (1 - susceptible) @ weights.T, rtol=0, atol=5e-15)
    if np.any(post > weights.sum(axis=1) + 1e-12):
        raise ValueError("grid exceeds the population or age-weighted death bound")


def _replay(coordinate, evaluator, on, post, susceptible):
    actual_on, actual_post, actual_susceptible = _point(evaluator, RATES[list(coordinate)])
    for values, expected in ((actual_on, on[coordinate]), (actual_post, post[coordinate]),
                             (actual_susceptible, susceptible[coordinate])):
        np.testing.assert_allclose(values, expected, rtol=0, atol=2e-12)
    return actual_on, actual_post, actual_susceptible


def _threshold_coordinates(context, susceptible, r0):
    random = np.random.default_rng(20261204 + r0)
    indices = random.choice(CELLS_PER_R0, size=8192, replace=False)
    data = susceptible.reshape(-1, susceptible.shape[-1])[indices]
    opened = context.open_parameters
    matrix = opened.transmission_matrix * opened.effective_infectiousness[None, :]
    reproduction = np.linalg.eigvals(data[:, :, None] * matrix).real.max(axis=-1)
    order = np.argsort(np.abs(reproduction - 1), kind="stable")
    selected = np.concatenate((order[reproduction[order] < 1][:12], order[reproduction[order] >= 1][:12]))
    return {tuple(int(x) for x in coordinate) for coordinate in zip(*np.unravel_index(indices[selected], GRID_SHAPE), strict=True)}


def aggregate(manifest_sha: str, workers: int = 1) -> dict:
    """Validate every prefix and publish the complete grid and four strict reference candidates."""
    if workers < 1:
        raise ValueError("aggregate requires a positive worker allocation")
    started = _utc()
    expected = {_shard(r0, school).name for r0 in SCAN_R0 for school in range(GRID)}
    if {path.name for path in checked(SHARDS).iterdir()} != expected:
        raise ValueError("scan shard inventory differs from the 202 expected prefixes")
    study = load_study()
    on = np.empty((len(SCAN_R0), *GRID_SHAPE, len(OBJECTIVES)))
    post = np.empty_like(on)
    susceptible = np.empty((len(SCAN_R0), *GRID_SHAPE, 8))
    prefixes, candidates, audits = [], [], []
    for i, r0 in enumerate(SCAN_R0):
        context, evaluator = build_evaluator(study, r0)
        for school in range(GRID):
            actual = _read_shard(r0, school, manifest_sha)
            _verify_states(*actual, context)
            on[i, school], post[i, school], susceptible[i, school] = actual
            prefixes.append(record(_shard(r0, school)))
        coordinates = _threshold_coordinates(context, susceptible[i], r0)
        threshold_count = len(coordinates)
        for school in range(GRID):
            coordinates.update(((school, 0, GRID - 1), (school, GRID // 2, GRID // 2), (school, GRID - 1, 0),
                                (school, school * 37 % GRID, school * 61 % GRID)))
        for coordinate in sorted(coordinates):
            _replay(coordinate, evaluator, on[i], post[i], susceptible[i])
        audits.append({"r0": r0, "replay_points": len(coordinates), "near_threshold_points": threshold_count})
        for o, objective in enumerate(OBJECTIVES):
            index = tuple(int(k) for k in np.unravel_index(np.argmin(post[i, ..., o]), GRID_SHAPE))
            actual_on, actual_post, actual_s = _replay(index, evaluator, on[i], post[i], susceptible[i])
            candidates.append({"r0": r0, "objective": objective, "indices": list(index), "closure": RATES[list(index)].tolist(),
                               "on": float(actual_on[o]), "post": float(actual_post[o]), "susceptible_on": actual_s.tolist()})
    _write_grid(GRID_FILE, r0=SCAN_R0, rates=RATES, settings=SETTINGS, objectives=OBJECTIVES, on=on, post=post,
                susceptible_on=susceptible, age_labels=context.mixing.age_labels, contact_weights=context.resource_weights,
                manifest_sha256=manifest_sha)
    receipt = {"status": "valid", "error_count": 0, "manifest_sha256": manifest_sha, "points": POINTS, "points_per_r0": CELLS_PER_R0,
               "grid": record(GRID_FILE), "prefixes": prefixes, "cases": candidates, "audits": audits,
               "started_utc": started, "finished_utc": _utc()}
    save_json(CANDIDATES_FILE, receipt)
    return receipt


def _reference_rows(sweep_path):
    with gzip.open(checked(sweep_path), "rt", encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["penalty"] == "reference" and float(row["r0"]) in SCAN_R0]
    result = {(int(float(row["r0"])), row["objective"]): row for row in rows}
    expected = {(r0, objective) for r0 in SCAN_R0 for objective in OBJECTIVES}
    if len(rows) != len(expected) or set(result) != expected:
        raise ValueError("sweep does not contain exactly four grid-case reference policies")
    return result


def _near_cap_indices(values, threshold):
    flat = values.ravel()
    mask = flat <= threshold
    for side in (mask, ~mask):
        indices = np.flatnonzero(side)
        if len(indices) > 8:
            indices = indices[np.argpartition(np.abs(flat[indices] - threshold), 7)[:8]]
        for coordinate in zip(*np.unravel_index(indices, GRID_SHAPE), strict=True):
            yield tuple(int(x) for x in coordinate)


def finalize(manifest_sha: str, workers: int = 1) -> dict:
    """Bind exact grid eligibility to the final continuous sweep reference and replay the caps."""
    if workers < 1:
        raise ValueError("finalization requires a positive worker allocation")
    started = _utc()
    candidate = read_json(CANDIDATES_FILE)
    if (candidate["status"], candidate["error_count"], candidate["manifest_sha256"], candidate["points"]) != ("valid", 0, manifest_sha, POINTS):
        raise ValueError("the complete grid candidate receipt did not pass")
    sweep_path = OUTPUT / "summary.csv.gz"
    sweep_gate_path = OUTPUT / "sweep_validation.json"
    sweep_gate = read_json(sweep_gate_path)
    sweep_record = record(sweep_path)
    if (sweep_gate["status"] not in ("valid", "valid_with_warnings") or sweep_gate["error_count"] != 0
            or sweep_gate["manifest_sha256"] != manifest_sha or sweep_gate["artifacts"]["summary"] != sweep_record):
        raise ValueError("the frozen continuous sweep did not pass")
    on, post, susceptible = _load_grid(candidate["grid"], manifest_sha)
    references = _reference_rows(sweep_path)
    study = load_study()
    baseline_post = np.empty((len(SCAN_R0), len(OBJECTIVES)))
    baseline_on = np.empty_like(baseline_post)
    baseline_closure = np.empty((*baseline_post.shape, len(SETTINGS)))
    baseline_susceptible = np.empty((*baseline_post.shape, susceptible.shape[-1]))
    eligible = np.empty((*baseline_post.shape, len(CAPS)), dtype=int)
    caps_audit = []
    for i, r0 in enumerate(SCAN_R0):
        _, evaluator = build_evaluator(study, r0)
        for o, objective in enumerate(OBJECTIVES):
            row = references[r0, objective]
            closure = np.asarray([float(row[f"closure_{setting}"]) for setting in SETTINGS])
            actual_on, actual_post, actual_susceptible = _point(evaluator, closure)
            base = float(row[f"post_{objective}"])
            np.testing.assert_allclose((actual_on[o], actual_post[o]), (float(row[f"on_{objective}"]), base), rtol=0, atol=2e-12)
            if base <= 0 or np.min(post[i, ..., o]) < base - 2e-12:
                raise ValueError(f"the sweep reference does not cover the strict grid minimum at R0={r0}, {objective}")
            baseline_on[i, o], baseline_post[i, o] = actual_on[o], base
            baseline_closure[i, o], baseline_susceptible[i, o] = closure, actual_susceptible
            for c, cap in enumerate(CAPS):
                threshold = base * (1 + cap)
                values = post[i, ..., o]
                eligible[i, o, c] = np.count_nonzero(values <= threshold)
                replay_count = 0
                for coordinate in _near_cap_indices(values, threshold):
                    _, replayed, _ = _replay(coordinate, evaluator, on[i], post[i], susceptible[i])
                    if (replayed[o] <= threshold) != (values[coordinate] <= threshold):
                        raise ValueError(f"strict cap classification differs at R0={r0}, {objective}, {cap}, {coordinate}")
                    replay_count += 1
                caps_audit.append({"r0": r0, "objective": objective, "cap": cap, "threshold": threshold, "replay_points": replay_count})
    receipt = {"status": "valid", "error_count": 0, "manifest_sha256": manifest_sha, "points": POINTS, "points_per_r0": CELLS_PER_R0,
               "grid": candidate["grid"], "grid_candidates": record(CANDIDATES_FILE), "sweep": sweep_record, "sweep_validation": record(sweep_gate_path),
               "caps": list(CAPS), "eligible_counts": eligible.tolist(), "baseline_post": baseline_post.tolist(), "baseline_on": baseline_on.tolist(),
               "baseline_closure": baseline_closure.tolist(), "baseline_susceptible_on": baseline_susceptible.tolist(), "caps_audit": caps_audit,
               "started_utc": started, "finished_utc": _utc()}
    save_json(VALIDATION_FILE, receipt)
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("pilot", "compute", "aggregate", "finalize"))
    parser.add_argument("--manifest-sha", required=True)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    if args.stage == "pilot":
        result = pilot(args.manifest_sha)
    elif args.stage == "compute":
        result = compute(args.manifest_sha, args.chunk_index, args.chunk_count, args.workers)
    elif args.stage == "aggregate":
        result = aggregate(args.manifest_sha, args.workers)
    else:
        result = finalize(args.manifest_sha, args.workers)
    print(json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
