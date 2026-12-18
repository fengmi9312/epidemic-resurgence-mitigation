"""Exhaustive v6 screening tolerance sets for deaths at R0=3 and both objectives at R0=9."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import time

from .full_space import CAPS, REMOTE, ROOT, checked, now, publish_json, publish_npz, read_json, record
from .full_space import MANIFEST as PREVIOUS_MANIFEST, verify_manifest as verify_previous_manifest
from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context

import numpy as np


OWNER = "screening_boundary_grid/v6_penalty_tolerances_v1"
OUTPUT = ROOT / "outputs" / OWNER
LOG = ROOT / "logs" / OWNER
MANIFEST = ROOT / "config/experiments/screening_penalty_v6_tolerances_v1.manifest.json"
MODULE = "experiments/screening_boundary_grid"
SCHEDULER_FILES = ("penalty_tolerances.py", "penalty_tolerance_submit.py", "penalty_tolerance.sbatch")
SCANS = {3: ("deaths",), 9: ("cumulative_infections", "deaths")}
GRID = 101
_CONTEXT = None
_SETTINGS = None
_OBJECTIVES = None
_CUTOFFS = None


def prepare():
    if MANIFEST.is_file():
        manifest = verify_manifest()
    else:
        source = verify_previous_manifest(PREVIOUS_MANIFEST)
        sweep = ROOT / "outputs/screening_penalty_r0_sweep/v6"
        metadata = read_json(sweep / "run_metadata.json")
        validation = read_json(sweep / "validation.json")
        if validation["status"] not in ("valid", "valid_with_warnings") or validation["error_count"] or validation["cells"] != metadata["cells"]:
            raise ValueError("the saved screening penalty sweep requires zero-error validation")
        config = record(ROOT / source["base_config"])
        if metadata["input_manifest"]["base_configuration"] != {key: config[key] for key in ("path", "sha256")}:
            raise ValueError("the saved sweep and full-space scan use different configurations")
        references = {}
        reference_sources = [record(sweep / name) for name in ("run_metadata.json", "validation.json")]
        for r0, objectives in SCANS.items():
            cell_path = sweep / f"cells/r0_{10*r0:03d}/cell.json"
            item = record(cell_path)
            if {key: item[key] for key in ("bytes", "sha256")} != metadata["cells"][cell_path.relative_to(sweep).as_posix()]:
                raise ValueError(f"R0={r0} reference does not match its accepted aggregate")
            cell = read_json(cell_path)
            if cell["context"]["age_labels"] != source["age_labels"] or cell["context"]["population_weights"] != source["population_weights"]:
                raise ValueError("baseline age or population differs from the validated v6 configuration")
            reference_sources.append(item)
            references[str(r0)] = {}
            for objective in objectives:
                baseline, = [policy for policy in cell["result"]["policies"] if policy["kind"] == "baseline" and policy["objective"] == objective]
                on = baseline["evaluation"]["phases"]["first"]
                post = baseline["evaluation"]["phases"]["second"]
                references[str(r0)][objective] = {
                    "rates": baseline["screening_rates"], "s_on": (1 - np.asarray(on["cumulative_infection_fraction_by_age"])).tolist(),
                    "on": on["normalized_totals"][objective], "post": post["normalized_totals"][objective],
                }
        settings = load_settings(ROOT / source["base_config"])
        context = build_experiment_context(settings, 3)
        manifest = {
            "study": "screening_penalty_v6_tolerances", "version": "v1", "grid_count": GRID, "points_per_r0": GRID**4,
            "base_config": source["base_config"], "population_weights": source["population_weights"], "age_labels": source["age_labels"],
            "objective_weights": {objective: context.objective_weights[objective].tolist() for objective in SCANS[9]},
            "tolerances": list(CAPS), "references": references, "reference_sources": reference_sources,
            "reference_sweep_validation_warning_count": validation["warning_count"], "created_utc": now(),
            "source_records": [*source["source_records"], *[record(ROOT / MODULE / name) for name in SCHEDULER_FILES]],
        }
        check_reference(manifest)
        publish_json(MANIFEST, manifest)
    for item in manifest["reference_sources"]:
        if record(ROOT / item["path"]) != item:
            raise ValueError("local reference evidence changed")
    request = LOG / "deployment_request.json"
    publish_json(request, {"schema_version": 2, "scope": "screening_penalty_v6_tolerances_v1",
                           "files": [record(MANIFEST), *[record(ROOT / MODULE / name) for name in SCHEDULER_FILES]]})
    print(json.dumps({"manifest": record(MANIFEST), "deployment_request": record(request)}), flush=True)


def verify_manifest(check_sources=True):
    manifest = read_json(MANIFEST)
    if (manifest["study"], manifest["version"], manifest["grid_count"], manifest["points_per_r0"]) != ("screening_penalty_v6_tolerances", "v1", GRID, GRID**4):
        raise ValueError("unexpected tolerance-scan identity")
    if manifest["tolerances"] != list(CAPS) or manifest["references"].keys() != {str(r0) for r0 in SCANS} or any(
        manifest["references"][str(r0)].keys() != set(objectives) for r0, objectives in SCANS.items()
    ):
        raise ValueError("tolerance scan cases differ from the frozen design")
    if check_sources:
        for item in manifest["source_records"]:
            if record(ROOT / item["path"]) != item:
                raise ValueError(f"scan source differs: {item['path']}")
    return manifest


def check_reference(manifest):
    settings = load_settings(ROOT / manifest["base_config"])
    for r0, objectives in SCANS.items():
        context = build_experiment_context(settings, r0)
        evaluator = PolicyEvaluator(context, settings)
        if list(context.mixing.age_labels) != manifest["age_labels"]:
            raise ValueError("model age order differs from the saved baseline")
        np.testing.assert_allclose(context.population_weights, manifest["population_weights"], atol=1e-14, rtol=0)
        for objective in objectives:
            reference = manifest["references"][str(r0)][objective]
            np.testing.assert_allclose(context.objective_weights[objective], manifest["objective_weights"][objective], atol=1e-14, rtol=0)
            result = evaluator.evaluate(reference["rates"], strict=True)
            np.testing.assert_allclose(1 - result.cumulative_states[0], reference["s_on"], rtol=0, atol=1e-10)
            np.testing.assert_allclose(result.normalized_totals[objective], (reference["on"], reference["post"]), rtol=0, atol=1e-10)
            if not 0 < reference["post"] <= sum(context.objective_weights[objective]):
                raise ValueError("baseline outcome is outside its physical bounds")


def _thresholds(manifest, r0, cap):
    return np.array([manifest["references"][str(r0)][objective]["post"] * (1 + cap) for objective in SCANS[r0]])


def _initialize_worker(manifest, r0):
    global _CONTEXT, _SETTINGS, _OBJECTIVES, _CUTOFFS
    _SETTINGS = load_settings(ROOT / manifest["base_config"])
    _CONTEXT = build_experiment_context(_SETTINGS, r0)
    _OBJECTIVES = SCANS[r0]
    _CUTOFFS = _thresholds(manifest, r0, CAPS[-1])


def _evaluate_row(coordinate):
    i0, i1, i2 = coordinate
    evaluator = PolicyEvaluator(_CONTEXT, _SETTINGS)
    post = np.empty((GRID, len(_OBJECTIVES)))
    eligible, profiles = [], []
    rates = np.array((i0, i1, i2, 0), dtype=float) / (GRID - 1)
    for i3 in range(GRID):
        rates[3] = i3 / (GRID - 1)
        result = evaluator.evaluate(rates, strict=True)
        post[i3] = [result.normalized_totals[objective][1] for objective in _OBJECTIVES]
        if np.any(post[i3] <= _CUTOFFS):
            eligible.append((i1, i2, i3))
            profiles.append(1 - result.cumulative_states[0])
    return i1, i2, post, np.array(eligible, dtype=np.uint8).reshape(-1, 3), np.array(profiles, dtype=float).reshape(-1, 8)


def _prefix_path(r0, index):
    return OUTPUT / f"r0_{r0}/prefixes/u0_{index:03d}.npz"


def _inspect_prefix(r0, index, manifest, digest, replay=None):
    path = _prefix_path(r0, index)
    objectives = SCANS[r0]
    with np.load(path, allow_pickle=False) as data:
        if int(data["r0"]) != r0 or int(data["prefix"]) != index or str(data["manifest_sha256"]) != digest:
            raise ValueError(f"prefix identity mismatch: {path}")
        post, ids, age = (data[field] for field in ("post", "eligible_indices", "susceptible"))
        maxima = np.array([sum(manifest["objective_weights"][objective]) for objective in objectives])
        if post.shape != (GRID, GRID, GRID, len(objectives)) or not np.isfinite(post).all() or np.any((post < 0) | (post > maxima + 1e-12)):
            raise ValueError(f"invalid complete prefix scores: {path}")
        expected = np.argwhere(np.any(post <= _thresholds(manifest, r0, CAPS[-1]), axis=-1))
        np.testing.assert_array_equal(ids, expected)
        if age.shape != (len(ids), 8) or not np.isfinite(age).all() or np.any((age < 0) | (age > 1)):
            raise ValueError(f"invalid eligible susceptible profiles: {path}")
        eligible_scores = post[tuple(ids.T)]
        weights = np.array([manifest["objective_weights"][objective] for objective in objectives])
        if np.any(eligible_scores < (1 - age) @ weights.T - 1e-12):
            raise ValueError("post-withdrawal burden is below the on-intervention burden")
        if replay is not None:
            count = GRID - 1
            for coordinate in ((0, 0, 0), (count // 2,) * 3, (count,) * 3):
                result = replay.evaluate(np.array((index, *coordinate), dtype=float) / count, strict=True)
                np.testing.assert_allclose(post[coordinate], [result.normalized_totals[obj][1] for obj in objectives], rtol=0, atol=1e-10)
                match = np.flatnonzero(np.all(ids == coordinate, axis=1))
                if match.size:
                    np.testing.assert_allclose(age[match[0]], 1 - result.cumulative_states[0], rtol=0, atol=1e-10)
        return {**record(path), "r0": r0, "index": index, "points": GRID**3,
                "eligible_counts": {objective: [int(np.count_nonzero(eligible_scores[:, k] <= _thresholds(manifest, r0, cap)[k]))
                                               for cap in CAPS] for k, objective in enumerate(objectives)}}


def _compute_prefix(r0, index, manifest, digest, pool):
    path = checked(_prefix_path(r0, index))
    if not path.exists():
        started = time.monotonic()
        post = np.empty((GRID, GRID, GRID, len(SCANS[r0])))
        seen = np.zeros((GRID, GRID), dtype=bool)
        indices, profiles = [], []
        coordinates = ((index, i1, i2) for i1 in range(GRID) for i2 in range(GRID))
        for i1, i2, final, ids, age in pool.imap_unordered(_evaluate_row, coordinates, chunksize=4):
            if seen[i1, i2]:
                raise ValueError("duplicate grid row")
            seen[i1, i2] = True
            post[i1, i2] = final
            indices.append(ids)
            profiles.append(age)
        if not seen.all():
            raise ValueError("incomplete prefix")
        ids = np.concatenate(indices)
        order = np.lexsort((ids[:, 2], ids[:, 1], ids[:, 0]))
        publish_npz(path, r0=r0, prefix=index, manifest_sha256=digest, post=post, eligible_indices=ids[order],
                    susceptible=np.concatenate(profiles)[order], elapsed_seconds=time.monotonic() - started)
    summary = _inspect_prefix(r0, index, manifest, digest)
    print(json.dumps(summary), flush=True)
    return summary


def _validate_block(r0, indices, manifest, digest):
    settings = load_settings(ROOT / manifest["base_config"])
    evaluator = PolicyEvaluator(build_experiment_context(settings, r0), settings)
    return [_inspect_prefix(r0, i, manifest, digest, replay=evaluator) for i in indices]


def _aggregate_case(r0, manifest, digest, prefixes):
    objectives = SCANS[r0]
    columns = {objective: ([], [], []) for objective in objectives}
    limits = _thresholds(manifest, r0, CAPS[-1])
    for item in prefixes:
        index = item["index"]
        path = _prefix_path(r0, index)
        if any(item[key] != value for key, value in record(path).items()):
            raise ValueError("validated prefix changed before aggregation")
        with np.load(path, allow_pickle=False) as archive:
            subset, age = archive["eligible_indices"], archive["susceptible"]
            values = archive["post"][tuple(subset.T)]
            ids = np.column_stack((np.full(len(subset), index, dtype=np.uint8), subset))
            for k, objective in enumerate(objectives):
                mask = values[:, k] <= limits[k]
                for output, array in zip(columns[objective], (ids, age, values[:, k]), strict=True):
                    output.append(array[mask])
    cases = []
    for objective, arrays in columns.items():
        path = checked(OUTPUT / f"r0_{r0}/{objective}.npz")
        indices, susceptible, post_final = (np.concatenate(parts) for parts in arrays)
        if not path.exists():
            publish_npz(path, r0=r0, objective=objective, manifest_sha256=digest, indices=indices,
                        susceptible_on_by_age=susceptible, post_final=post_final)
        with np.load(path, allow_pickle=False) as saved:
            for name, value in (("indices", indices), ("susceptible_on_by_age", susceptible), ("post_final", post_final)):
                np.testing.assert_array_equal(saved[name], value)
        counts = np.sum([item["eligible_counts"][objective] for item in prefixes], axis=0).tolist()
        cases.append({"r0": r0, "objective": objective, "counts": counts, "feasible": record(path)})
    return cases


def load_case(manifest, digest, item):
    r0, objective = item["r0"], item["objective"]
    if objective not in SCANS[r0]:
        raise ValueError("undesignated tolerance case")
    path = OUTPUT / f"r0_{r0}/{objective}.npz"
    if record(path) != item["feasible"]:
        raise ValueError("eligible aggregate differs from the validated hash")
    with np.load(path, allow_pickle=False) as data:
        ids, age, post = (data[key] for key in ("indices", "susceptible_on_by_age", "post_final"))
        if (int(data["r0"]), str(data["objective"]), str(data["manifest_sha256"])) != (r0, objective, digest):
            raise ValueError("eligible aggregate identity mismatch")
    if ids.shape != (len(post), 4) or age.shape != (len(post), 8) or not np.isfinite(age).all() or not np.isfinite(post).all() or np.any((age < 0) | (age > 1)):
        raise ValueError("invalid eligible population or coordinate shapes")
    coordinates = np.ravel_multi_index(ids.T, (GRID,) * 4)
    if np.any(coordinates[1:] <= coordinates[:-1]):
        raise ValueError("unordered or duplicated eligible configurations")
    reference = manifest["references"][str(r0)][objective]["post"]
    masks = [post <= reference * (1 + cap) for cap in CAPS]
    if [int(mask.sum()) for mask in masks] != item["counts"] or int(masks[-1].sum()) != len(post) or np.any(post < (1 - age) @ manifest["objective_weights"][objective] - 1e-12):
        raise ValueError("eligible aggregate counts or phase ordering disagree")
    return ids, age, post, masks


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("prepare", "preflight", "compute", "validate", "aggregate", "validate-aggregate"), required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    args = parser.parse_args(argv)
    if args.stage == "prepare":
        prepare()
        return
    if ROOT != REMOTE:
        raise ValueError("production stages are restricted to the authorized remote project")
    manifest, digest = verify_manifest(), record(MANIFEST)["sha256"]
    started = now()
    identity = {"manifest_sha256": digest, "points_per_r0": GRID**4, "error_count": 0, "started_utc": started}
    if args.stage == "preflight":
        check_reference(manifest)
        publish_json(OUTPUT / "preflight.json", {**identity, "status": "valid", "finished_utc": now()})
        return
    preflight = read_json(OUTPUT / "preflight.json")
    if preflight["status"] != "valid" or preflight["error_count"] or preflight["manifest_sha256"] != digest:
        raise ValueError("preflight did not accept this manifest")
    if args.stage == "compute":
        if not 0 <= args.chunk_index < args.chunk_count <= GRID or args.workers < 1:
            raise ValueError("invalid compute-array allocation")
        results = []
        for offset, r0 in enumerate(SCANS):
            indices = [i for i in range(GRID) if (offset * GRID + i) % args.chunk_count == args.chunk_index]
            with multiprocessing.get_context("fork").Pool(args.workers, initializer=_initialize_worker, initargs=(manifest, r0)) as pool:
                results.extend(_compute_prefix(r0, i, manifest, digest, pool) for i in indices)
        publish_json(LOG / "compute" / f"chunk_{args.chunk_index:03d}.json",
                     {**identity, "status": "complete", "prefixes": results, "workers": args.workers, "finished_utc": now()})
    elif args.stage == "validate":
        workers = min(max(args.workers, 1), GRID)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            blocks = [pool.submit(_validate_block, r0, range(i, GRID, workers), manifest, digest) for r0 in SCANS for i in range(workers)]
            prefixes = sorted((item for block in blocks for item in block.result()), key=lambda item: (item["r0"], item["index"]))
        if [(item["r0"], item["index"]) for item in prefixes] != [(r0, i) for r0 in SCANS for i in range(GRID)] or any(item["points"] != GRID**3 for item in prefixes):
            raise ValueError("complete validated prefix coverage is required")
        publish_json(OUTPUT / "cells_validation.json", {**identity, "status": "valid", "prefixes": prefixes, "finished_utc": now()})
    elif args.stage == "aggregate":
        validation_path = OUTPUT / "cells_validation.json"
        validation = read_json(validation_path)
        if validation["status"] != "valid" or validation["error_count"] or validation["manifest_sha256"] != digest:
            raise ValueError("prefix validation has not passed")
        cases = [case for r0 in SCANS for case in _aggregate_case(r0, manifest, digest, [item for item in validation["prefixes"] if item["r0"] == r0])]
        publish_json(OUTPUT / "aggregate.json", {**identity, "status": "complete", "cases": cases,
                                                "cells_validation": record(validation_path), "finished_utc": now()})
    else:
        aggregate_path = OUTPUT / "aggregate.json"
        aggregate = read_json(aggregate_path)
        if aggregate["status"] != "complete" or aggregate["manifest_sha256"] != digest or aggregate["cells_validation"] != record(OUTPUT / "cells_validation.json"):
            raise ValueError("aggregate provenance differs")
        if [(item["r0"], item["objective"]) for item in aggregate["cases"]] != [(r0, obj) for r0 in SCANS for obj in SCANS[r0]]:
            raise ValueError("aggregate omits a requested tolerance case")
        for item in aggregate["cases"]:
            load_case(manifest, digest, item)
        publish_json(OUTPUT / "validation.json", {**identity, "status": "valid", "aggregate": record(aggregate_path),
                                                  "cases": aggregate["cases"], "finished_utc": now()})
    print(json.dumps({"stage": args.stage, "status": "complete", "finished_utc": now()}), flush=True)


if __name__ == "__main__":
    main()
