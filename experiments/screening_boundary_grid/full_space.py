"""Strict, resumable four-dimensional v6/R0=3 susceptibility scan."""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing
from pathlib import Path
import subprocess
import time

import numpy as np

from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context

ROOT = Path(__file__).resolve().parents[2]
REMOTE = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
OUTPUT = ROOT / "outputs/screening_boundary_grid/v6_r0_3_full_space_v1"
LOG = ROOT / "logs/screening_boundary_grid/v6_r0_3_full_space_v1"
MANIFEST = ROOT / "config/experiments/screening_full_space_v6_r0_3.manifest.json"
CAPS = (.01, .02, .05)
_CONTEXT = None
_SETTINGS = None
_SCORE = None
_COUNT = None


def now():
    return datetime.now(timezone.utc).isoformat()


def checked(path):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT) or any(path.is_relative_to(ROOT / name) for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp")):
        raise ValueError(f"write outside project ownership: {path}")
    if os.name != "nt":
        resolved = Path(subprocess.run(["realpath", "-m", str(path)], check=True, capture_output=True, text=True, timeout=10).stdout.strip())
        if ROOT != REMOTE or resolved != path or not resolved.is_relative_to(REMOTE):
            raise ValueError("remote write failed the exact authorized-root check")
    return path


def record(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def publish_temporary(temporary, path):
    checked(temporary)
    checked(path)
    if os.name == "nt":
        os.rename(temporary, path)
    else:
        os.link(temporary, path)
        checked(temporary).unlink()


def publish_json(path, value):
    path = checked(path)
    if path.exists():
        previous = read_json(path)
        stable = lambda item: {key: entry for key, entry in item.items() if key not in ("started_utc", "finished_utc")}
        if stable(previous) != stable(value):
            raise ValueError(f"existing receipt has conflicting content: {path}")
        return
    checked(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = checked(path.with_name(path.name + f".part_{os.getpid()}"))
    with temporary.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    publish_temporary(temporary, path)


def publish_npz(path, **arrays):
    path = checked(path)
    checked(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = checked(path.with_name(path.name + f".part_{os.getpid()}"))
    with temporary.open("xb") as stream:
        np.savez_compressed(stream, **arrays)
        stream.flush()
        os.fsync(stream.fileno())
    publish_temporary(temporary, path)


def prepare_manifest():
    boundary = ROOT / "outputs/screening_boundary_grid/v6_r0_3"
    sweep = ROOT / "outputs/screening_penalty_r0_sweep/v6"
    meta, valid = read_json(sweep / "run_metadata.json"), read_json(sweep / "validation.json")
    if valid["error_count"] != 0 or valid["status"] not in ("valid", "valid_with_warnings"):
        raise ValueError("reference sweep must have a zero-error accepted receipt")
    cell_path = sweep / "cells/r0_030/cell.json"
    cell_record = record(cell_path)
    if {k: cell_record[k] for k in ("bytes", "sha256")} != meta["cells"]["cells/r0_030/cell.json"] or meta["cells"] != valid["cells"]:
        raise ValueError("reference cell is outside its accepted aggregate")
    cell = read_json(cell_path)
    reference = next(p for p in cell["result"]["policies"] if p["kind"] == "baseline" and p["objective"] == "cumulative_infections")
    samples = [{"rates": reference["screening_rates"], "s_on": (1 - np.asarray(reference["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"])).tolist(), "post_final": reference["evaluation"]["phases"]["second"]["normalized_totals"]["cumulative_infections"]}]
    boundary_metadata, boundary_validation = read_json(boundary / "run_metadata.json"), read_json(boundary / "validation.json")
    if boundary_validation["status"] != "valid" or boundary_validation["error_count"] or boundary_metadata["provenance"]["config_sha256"] != meta["input_manifest"]["base_configuration"]["sha256"]:
        raise ValueError("reference boundary dynamics identity differs")
    boundary_cases = {item["case_id"]: item for item in boundary_metadata["cases"]}
    for case_id, coordinate in ((20, (22, 90)), (21, (18, 79)), (22, (17, 7)), (23, (12, 8)), (23, (0, 0)), (20, (100, 100))):
        if record(boundary / f"case_{case_id:02d}.npz")["sha256"] != boundary_cases[case_id]["sha256"]:
            raise ValueError("reference boundary sample digest differs")
        with np.load(boundary / f"case_{case_id:02d}.npz", allow_pickle=False) as a:
            samples.append({"rates": a["screening_rates"][coordinate].tolist(), "s_on": (1 - a["cumulative_fraction"][coordinate][0]).tolist(), "post_final": float(a["normalized_totals"][coordinate][1, 0])})
    files = set((ROOT / "src").rglob("*.py"))
    files.update(ROOT / name for name in ("experiments/free_screening_dynamics/model.py", "experiments/free_screening_dynamics/configuration.py", "experiments/second_wave_dynamics/configuration.py", "experiments/screening_profiles.py", "experiments/screening_boundary_grid/full_space.py", "experiments/screening_boundary_grid/full_space_submit.py", "experiments/screening_boundary_grid/full_space.sbatch"))
    files.update(ROOT / item["path"] for item in meta["input_manifest"].values())
    payload = {"study": "screening_full_space_susceptible", "version": "v1", "r0": 3., "grid_count": 101, "point_count": 101 ** 4, "base_config": "config/experiments/free_screening_dynamics_v6.json", "reference_score": samples[0]["post_final"], "reference_s_on": samples[0]["s_on"], "reference_rates": samples[0]["rates"], "reference_global_optimality_certified": False, "tolerances": list(CAPS), "population_weights": cell["context"]["population_weights"], "age_labels": cell["context"]["age_labels"], "samples": samples, "reference_sources": [cell_record, record(sweep / "run_metadata.json"), record(sweep / "validation.json"), record(boundary / "run_metadata.json"), record(boundary / "validation.json")], "source_records": [record(p) for p in sorted(files)], "storage_contract": "All coordinates retain float64 population susceptibility and post-withdrawal final size. Every point within the 5% cap additionally retains its eight float64 pre-withdrawal susceptible fractions and exact integer indices.", "selection_rule": "post_final <= (1 + tolerance) * immutable saved reference_score", "created_utc": now()}
    publish_json(MANIFEST, payload)
    return payload


def verify_manifest(path):
    manifest = read_json(path)
    if (manifest["study"], manifest["r0"], manifest["grid_count"], manifest["point_count"]) != ("screening_full_space_susceptible", 3., 101, 101 ** 4):
        raise ValueError("unexpected full-space scientific identity")
    for item in manifest["source_records"]:
        if record(ROOT / item["path"]) != item:
            raise ValueError(f"source digest differs: {item['path']}")
    return manifest


def initialize_worker(base_config, score, count):
    global _SETTINGS, _CONTEXT, _SCORE, _COUNT
    _SETTINGS = load_settings(ROOT / base_config)
    _CONTEXT = build_experiment_context(_SETTINGS, 3.)
    _SCORE, _COUNT = score, count


def evaluate_row(coordinate):
    i0, i1, i2 = coordinate
    evaluator = PolicyEvaluator(_CONTEXT, _SETTINGS)
    susceptibility, post = np.empty(_COUNT), np.empty(_COUNT)
    accepted_indices, accepted_s = [], []
    for i3 in range(_COUNT):
        rates = np.asarray((i0, i1, i2, i3), dtype=float) / (_COUNT - 1)
        value = evaluator.evaluate(rates, strict=True)
        s = 1 - value.cumulative_states[0]
        f = value.normalized_totals["cumulative_infections"][1]
        total = float(s @ _CONTEXT.population_weights)
        if not np.isfinite(s).all() or not np.isfinite(f) or np.any(s < 0) or np.any(s > 1) or f < 1 - total - 1e-10 or f > 1:
            raise ValueError(f"invalid strict final state at {(i0, i1, i2, i3)}")
        susceptibility[i3], post[i3] = total, f
        if f <= 1.05 * _SCORE:
            accepted_indices.append((i1, i2, i3))
            accepted_s.append(s)
    return i1, i2, susceptibility, post, np.asarray(accepted_indices, dtype=np.uint8).reshape(-1, 3), np.asarray(accepted_s, dtype=float).reshape(-1, 8)


def compute_prefix(index, manifest, manifest_hash, workers, output=OUTPUT, count=101):
    path = checked(output / "prefixes" / f"u0_{index:03d}.npz")
    if path.exists():
        return inspect_prefix(path, manifest, manifest_hash, count=count)
    started = time.monotonic()
    on_total, post = np.empty((count, count, count)), np.empty((count, count, count))
    seen = np.zeros((count, count), dtype=bool)
    indices, profiles = [], []
    rows = ((index, i1, i2) for i1 in range(count) for i2 in range(count))
    arguments = (manifest["base_config"], manifest["reference_score"], count)
    context = multiprocessing.get_context("spawn" if os.name == "nt" else "fork")
    pool = context.Pool(workers, initializer=initialize_worker, initargs=arguments) if workers > 1 else None
    if pool is None:
        initialize_worker(*arguments)
    try:
        results = pool.imap_unordered(evaluate_row, rows, chunksize=4) if pool else map(evaluate_row, rows)
        attempted = 0
        for i1, i2, total, final, selected_indices, selected_s in results:
            if not 0 <= i1 < count or not 0 <= i2 < count or seen[i1, i2]:
                raise ValueError("duplicate or out-of-range prefix row")
            seen[i1, i2] = True
            on_total[i1, i2], post[i1, i2] = total, final
            indices.append(selected_indices)
            profiles.append(selected_s)
            attempted += count
        if attempted != count ** 3 or not seen.all():
            raise ValueError("prefix coordinate coverage is incomplete")
    except BaseException:
        if pool:
            pool.terminate()
        raise
    else:
        if pool:
            pool.close()
    finally:
        if pool:
            pool.join()
    indices, profiles = np.concatenate(indices), np.concatenate(profiles)
    order = np.lexsort((indices[:, 2], indices[:, 1], indices[:, 0]))
    publish_npz(path, grid_count=count, prefix_index=index, manifest_sha256=manifest_hash, susceptible_on_total=on_total, post_final=post, feasible_indices=indices[order], susceptible_on_by_age=profiles[order], elapsed_seconds=time.monotonic() - started)
    result = inspect_prefix(path, manifest, manifest_hash, count=count)
    print(json.dumps({"prefix": index, "points": count ** 3, "counts": result["counts"], "elapsed_seconds": time.monotonic() - started}), flush=True)
    return result


def inspect_prefix(path, manifest, manifest_hash, replay=False, count=101):
    with np.load(path, allow_pickle=False) as a:
        index = int(a["prefix_index"])
        if Path(path).name != f"u0_{index:03d}.npz" or int(a["grid_count"]) != count or str(a["manifest_sha256"].item()) != manifest_hash:
            raise ValueError("prefix identity mismatch")
        s, f, ids, age = a["susceptible_on_total"], a["post_final"], a["feasible_indices"], a["susceptible_on_by_age"]
        if s.shape != (count,) * 3 or f.shape != s.shape or not np.isfinite(s).all() or not np.isfinite(f).all() or np.any((s < 0) | (s > 1) | (f < 1 - s - 1e-10) | (f > 1)):
            raise ValueError("prefix has invalid or incomplete final states")
        expected = np.argwhere(f <= 1.05 * manifest["reference_score"])
        np.testing.assert_array_equal(ids, expected)
        if age.shape != (len(ids), 8) or not np.isfinite(age).all() or np.any((age < 0) | (age > 1)):
            raise ValueError("eligible age profiles are invalid")
        selected = tuple(ids[:, i] for i in range(3))
        np.testing.assert_allclose(age @ np.asarray(manifest["population_weights"]), s[selected], atol=1e-12, rtol=0)
        if replay:
            settings = load_settings(ROOT / manifest["base_config"])
            evaluator = PolicyEvaluator(build_experiment_context(settings, 3.), settings)
            for row in ((0, 0, 0), (count // 2,) * 3, (count - 1,) * 3):
                rates = np.asarray((index, *row), dtype=float) / (count - 1)
                value = evaluator.evaluate(rates, strict=True)
                np.testing.assert_allclose(f[row], value.normalized_totals["cumulative_infections"][1], rtol=0, atol=1e-10)
                np.testing.assert_allclose(s[row], (1 - value.cumulative_states[0]) @ np.asarray(manifest["population_weights"]), rtol=0, atol=1e-10)
        return {**record(path), "prefix_index": index, "points": count ** 3, "counts": [int((f <= (1 + cap) * manifest["reference_score"]).sum()) for cap in CAPS], "minimum_post_final": float(f.min()), "error_count": 0}


def inspect_argument(argument):
    return inspect_prefix(*argument, replay=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("prepare", "preflight", "compute", "validate", "aggregate", "validate-aggregate"), required=True)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare_manifest()
        print(json.dumps(record(MANIFEST)))
        return
    manifest = verify_manifest(args.manifest)
    digest = record(args.manifest)["sha256"]
    started = now()
    if args.stage == "preflight":
        initialize_worker(manifest["base_config"], manifest["reference_score"], 101)
        evaluator = PolicyEvaluator(_CONTEXT, _SETTINGS)
        for sample in manifest["samples"]:
            value = evaluator.evaluate(sample["rates"], strict=True)
            np.testing.assert_allclose(1 - value.cumulative_states[0], sample["s_on"], atol=1e-10, rtol=0)
            np.testing.assert_allclose(value.normalized_totals["cumulative_infections"][1], sample["post_final"], atol=1e-10, rtol=0)
        publish_json(OUTPUT / "preflight.json", {"status": "valid", "error_count": 0, "manifest_sha256": digest, "samples": len(manifest["samples"]), "started_utc": started, "finished_utc": now()})
    elif args.stage == "compute":
        if read_json(OUTPUT / "preflight.json")["manifest_sha256"] != digest:
            raise ValueError("preflight identity differs")
        if not 0 <= args.chunk_index < args.chunk_count <= 101 or args.workers < 1:
            raise ValueError("invalid finite chunk/worker request")
        items = [compute_prefix(i, manifest, digest, args.workers) for i in range(args.chunk_index, 101, args.chunk_count)]
        publish_json(LOG / "compute" / f"chunk_{args.chunk_index:03d}.json", {"status": "complete", "manifest_sha256": digest, "chunk_index": args.chunk_index, "chunk_count": args.chunk_count, "workers": args.workers, "prefixes": items, "started_utc": started, "finished_utc": now()})
    elif args.stage == "validate":
        arguments = [(OUTPUT / "prefixes" / f"u0_{i:03d}.npz", manifest, digest) for i in range(101)]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            records = list(pool.map(inspect_argument, arguments))
        if [r["prefix_index"] for r in records] != list(range(101)) or sum(r["points"] for r in records) != 101 ** 4:
            raise ValueError("full four-dimensional coverage failed")
        publish_json(OUTPUT / "cells_validation.json", {"status": "valid", "error_count": 0, "manifest_sha256": digest, "point_count": 101 ** 4, "prefixes": records, "counts": np.asarray([r["counts"] for r in records], dtype=np.int64).sum(axis=0).tolist(), "started_utc": started, "finished_utc": now()})
    elif args.stage == "aggregate":
        validation = read_json(OUTPUT / "cells_validation.json")
        if validation["status"] != "valid" or validation["error_count"] or validation["manifest_sha256"] != digest:
            raise ValueError("hard prefix validation has not passed")
        indices, profiles, totals, finals = [], [], [], []
        for item in validation["prefixes"]:
            path = ROOT / item["path"]
            current = record(path)
            if any(current[key] != item[key] for key in ("path", "bytes", "sha256")):
                raise ValueError("validated prefix changed")
            with np.load(path, allow_pickle=False) as a:
                ids = a["feasible_indices"]
                indices.append(np.column_stack((np.full(len(ids), int(a["prefix_index"]), dtype=np.uint8), ids)))
                profiles.append(a["susceptible_on_by_age"])
                selected = tuple(ids[:, i] for i in range(3))
                totals.append(a["susceptible_on_total"][selected])
                finals.append(a["post_final"][selected])
        path = checked(OUTPUT / "feasible.npz")
        if not path.exists():
            publish_npz(path, indices=np.concatenate(indices), susceptible_on_by_age=np.concatenate(profiles), susceptible_on_total=np.concatenate(totals), post_final=np.concatenate(finals), manifest_sha256=digest, population_weights=manifest["population_weights"], age_labels=manifest["age_labels"])
        publish_json(OUTPUT / "aggregate.json", {"status": "complete", "manifest_sha256": digest, "counts": validation["counts"], "point_count": 101 ** 4, "prefixes": validation["prefixes"], "feasible": record(path), "cells_validation": record(OUTPUT / "cells_validation.json"), "started_utc": started, "finished_utc": now()})
    else:
        aggregate = read_json(OUTPUT / "aggregate.json")
        if aggregate["manifest_sha256"] != digest or aggregate["point_count"] != 101 ** 4 or record(OUTPUT / "feasible.npz") != aggregate["feasible"] or record(OUTPUT / "cells_validation.json") != aggregate["cells_validation"]:
            raise ValueError("aggregate provenance or digest differs")
        with np.load(OUTPUT / "feasible.npz", allow_pickle=False) as a:
            ids, s, f = a["indices"], a["susceptible_on_by_age"], a["post_final"]
            if ids.shape != (len(f), 4) or s.shape != (len(f), 8) or np.any(ids > 100) or len(np.unique(ids, axis=0)) != len(ids) or not np.isfinite(s).all() or not np.isfinite(f).all():
                raise ValueError("aggregate eligible points are incomplete or duplicated")
            counts = [int((f <= (1 + cap) * manifest["reference_score"]).sum()) for cap in CAPS]
            if counts != aggregate["counts"] or counts[-1] != len(f):
                raise ValueError("aggregate tolerance counts differ")
            np.testing.assert_allclose(s @ np.asarray(manifest["population_weights"]), a["susceptible_on_total"], atol=1e-12, rtol=0)
        publish_json(OUTPUT / "validation.json", {"status": "valid", "error_count": 0, "manifest_sha256": digest, "point_count": 101 ** 4, "counts": counts, "aggregate": record(OUTPUT / "aggregate.json"), "feasible": record(OUTPUT / "feasible.npz"), "started_utc": started, "finished_utc": now()})
    print(json.dumps({"stage": args.stage, "status": "complete", "finished_utc": now()}), flush=True)


if __name__ == "__main__":
    main()
