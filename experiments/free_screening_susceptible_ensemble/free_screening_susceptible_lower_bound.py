"""Run the v6 susceptible ensemble above the observed post-withdrawal bounds."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import io
import json
import os
from pathlib import Path

from experiments import free_screening_susceptible_ensemble as original
if hasattr(original, "__path__"):
    from experiments.free_screening_susceptible_ensemble import free_screening_susceptible_ensemble as original

from experiments.closure_equal_settings.workflow import checked, directory
from src.optimizers import deterministic_cell_seed

import numpy as np


OWNER = Path("free_screening_susceptible_ensemble/lower_bound_v1")
ROOT = original.ARTIFACT_ROOT
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
REFERENCES = LOG / "reference_bounds.json"
EXECUTION = LOG / "execution_manifest.json"
SAMPLES = OUTPUT / "samples.csv"
MANIFEST = OUTPUT / "manifest.json"
CELLS = OUTPUT / "cells_validation.json"
RESULTS = OUTPUT / "results.csv.gz"
VALIDATION = OUTPUT / "validation.json"
TASKS = original.TASKS
SEED = original.SEED
SAMPLE_COUNT = original.SAMPLE_COUNT
FIELDS = original.SUSCEPTIBLE_FIELDS
MAX_DRAWS = 1_000_000


def output_path(path):
    if not path.is_relative_to(OUTPUT):
        raise ValueError(f"artifact is outside the lower-bound run owner: {path}")
    return checked(path)


def publish(path, data):
    destination = output_path(path)
    if destination.exists():
        if destination.read_bytes() != data:
            raise FileExistsError(f"previous output differs: {destination}")
        return
    directory(output_path(destination.parent))
    temporary = output_path(destination.with_suffix(destination.suffix + ".tmp"))
    with temporary.open("xb") as stream:
        stream.write(data)
    output_path(temporary).replace(output_path(destination))


def publish_json(path, payload):
    publish(path, (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode())


def publish_csv(path, rows):
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    data = output.getvalue().encode()
    publish(path, gzip.compress(data, mtime=0) if path == RESULTS else data)


def coordinate(row):
    return (row["objective"], int(row["r0"]), int(row["sample_id"]))


def bounds():
    source = original.read_json(REFERENCES)
    cases = source["cases"]
    values = np.asarray([row["susceptible"] for row in cases], dtype=float)
    if source["status"] != "complete" or [(row["objective"], row["r0"]) for row in cases] != list(TASKS):
        raise ValueError("invalid reference case inventory")
    if values.shape != (len(TASKS), original.AGE_COUNT) or not np.all(np.isfinite(values) & (values >= 0) & (values <= 1)):
        raise ValueError("invalid eight-age post-withdrawal reference")
    return values


def draw_samples(context, objective, bound):
    r0 = int(context.target_r0)
    rng = np.random.default_rng(np.random.SeedSequence([SEED, r0, original.OBJECTIVES.index(objective)]))
    if np.all(bound == 1) or original.initial_reff(context, np.ones(original.AGE_COUNT)) <= 1:
        raise ValueError(f"sampling box cannot contain {SAMPLE_COUNT} distinct admissible states for {objective}, R0={r0}")
    samples, seen = [], set()
    for draw in range(1, MAX_DRAWS + 1):
        profile = rng.uniform(bound, 1.0)
        reff = original.initial_reff(context, profile)
        if reff <= 1 or tuple(profile) in seen:
            continue
        seen.add(tuple(profile))
        removed = 1.0 - profile
        samples.append({"objective": objective, "r0": r0, "sample_id": len(samples), "draw_index": draw,
                        "initial_reff": reff, "initial_infections": float(context.population_weights @ removed),
                        "initial_deaths": float(context.objective_weights["deaths"] @ removed),
                        **dict(zip(FIELDS, profile.tolist(), strict=True))})
        if len(samples) == SAMPLE_COUNT:
            return samples
    raise RuntimeError(f"sampling candidate limit reached for {objective}, R0={r0}")


def source_records():
    execution = original.record(EXECUTION)
    if execution["sha256"] != os.environ.get("SUSCEPTIBLE_LOWER_BOUND_EXECUTION_SHA256"):
        raise ValueError("worker is not bound to the verified execution manifest")
    return {"execution": execution, "references": original.record(REFERENCES), "runner": original.record(Path(__file__).resolve()),
            "baseline": original.source_records(original.load_settings(original.V6_CONFIG_PATH))}


def preflight():
    sources = source_records()
    settings = original.load_settings(original.V6_CONFIG_PATH)
    rows = [
        sample for (objective, r0), bound in zip(TASKS, bounds(), strict=True)
        for sample in draw_samples(original.build_experiment_context(settings, r0), objective, bound)
    ]
    publish_csv(SAMPLES, rows)
    publish_json(MANIFEST, {"status": "complete", "screening_version": "v6", "sample_seed": SEED, "sample_count": SAMPLE_COUNT,
                            "sampler": "Independent uniform coordinates on [post-withdrawal reference, 1], conditioned on initial unscreened Reff>1; PCG64 SeedSequence(seed, R0, objective index)",
                            "objectives": list(original.OBJECTIVES), "r0_values": list(original.R0_VALUES),
                            "sample_table": original.record(SAMPLES), "checkpoint_size": original.CHECKPOINT_SIZE, **sources})
    print(f"accepted {len(rows)} susceptible states in {len(TASKS)} groups", flush=True)


def inputs():
    manifest = original.read_json(MANIFEST)
    sources = source_records()
    if (manifest["status"], manifest["sample_seed"], manifest["sample_count"], manifest["sample_table"]) != (
        "complete", SEED, SAMPLE_COUNT, original.record(SAMPLES)
    ) or any(manifest[name] != item for name, item in sources.items()):
        raise ValueError("sample manifest does not match the frozen run")
    with SAMPLES.open(encoding="utf-8", newline="") as stream:
        samples = [{key: value if key == "objective" else int(value) if key in ("r0", "sample_id", "draw_index") else float(value)
                    for key, value in row.items()} for row in csv.DictReader(stream)]
    if [coordinate(row) for row in samples] != [(obj, r0, i) for obj, r0 in TASKS for i in range(SAMPLE_COUNT)]:
        raise ValueError("sample table has an invalid group or sample roster")
    return samples, original.record(MANIFEST)["sha256"]


def checkpoint_path(task, start):
    return OUTPUT / "chunks" / f"task_{task:02d}_sample_{start:04d}.json"


def read_checkpoint(task, start, digest):
    payload = original.read_json(checkpoint_path(task, start))
    objective, r0 = TASKS[task]
    end = min(SAMPLE_COUNT, start + original.CHECKPOINT_SIZE)
    if payload["manifest_sha256"] != digest or [coordinate(row) for row in payload["rows"]] != [
        (objective, r0, i) for i in range(start, end)
    ]:
        raise ValueError(f"invalid checkpoint for task {task}, sample {start}")
    return payload["rows"]


def compute(task, workers):
    all_samples, digest = inputs()
    samples = all_samples[task * SAMPLE_COUNT:(task + 1) * SAMPLE_COUNT]
    objective, r0 = TASKS[task]
    pending = []
    for start in original.checkpoint_starts():
        if checkpoint_path(task, start).exists():
            read_checkpoint(task, start, digest)
        else:
            pending.append(start)
    if not pending:
        return
    active_samples = [sample for start in pending for sample in samples[start:start + original.CHECKPOINT_SIZE]]
    with ProcessPoolExecutor(max_workers=workers, initializer=original._initialize_worker, initargs=(r0, objective)) as pool:
        results = iter(pool.map(original._optimize_sample, active_samples))
        for start in pending:
            rows = [next(results) for _ in samples[start:start + original.CHECKPOINT_SIZE]]
            publish_json(checkpoint_path(task, start), {"manifest_sha256": digest, "rows": rows})
            print(f"{objective}, R0={r0}: accepted samples {start}–{rows[-1]['sample_id']}", flush=True)


def replay(context, settings, row, sample):
    scoring_context = original.sample_context(context, sample)
    rates = np.array([row[field] for field in original.SCREENING_FIELDS])
    terminal = original.PolicyEvaluator(scoring_context, settings).evaluate(rates, strict=True)
    values = original.result_values(scoring_context, terminal)
    np.testing.assert_allclose([row[key] for key in values], list(values.values()), rtol=0, atol=1e-10)
    np.testing.assert_allclose([row[key] for key in ("initial_reff", "initial_infections", "initial_deaths")],
                               [sample[key] for key in ("initial_reff", "initial_infections", "initial_deaths")], rtol=0, atol=1e-12)
    objective, r0, sample_id = coordinate(row)
    key = original.cell_key(settings, r0, objective, sample_id)
    seeds = [deterministic_cell_seed(key, "free-second-screening-de", base_seed=settings.search.base_seed + repeat)
             for repeat in range(settings.search.de_repeats)]
    scores = json.loads(row["run_best_scores"])
    warnings = json.loads(row["search_diagnostics"])
    valid_scores = [score for score in scores if score is not None]
    if json.loads(row["optimizer_seeds"]) != seeds or len(set(seeds)) != len(seeds) or len(scores) != len(seeds) or len(warnings) != len(seeds) or not valid_scores or not np.isfinite(valid_scores).all():
        raise ValueError(f"invalid optimizer records for {key}")
    best = min(valid_scores)
    score_field = "final_infections" if objective == "cumulative_infections" else "final_deaths"
    np.testing.assert_allclose(row[score_field], best, rtol=0, atol=1e-11)
    tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
    agreed = sum(value <= best + tolerance for value in valid_scores) >= 2
    if row["search_agreement"] is not agreed:
        raise ValueError(f"restart agreement differs from strict restart scores for {key}")
    return int(not agreed), int(any(warning is not None for warning in warnings))


def validate_case(args):
    task, samples, bound, digest = args
    objective, r0 = TASKS[task]
    settings = original.load_settings(original.V6_CONFIG_PATH)
    context = original.build_experiment_context(settings, r0)
    regenerated = draw_samples(context, objective, bound)
    exact_fields = ("draw_index", *FIELDS)
    if any(any(actual[field] != expected[field] for field in exact_fields)
           for actual, expected in zip(samples, regenerated, strict=True)):
        raise ValueError(f"sample stream differs from the frozen seed and rules for {objective}, R0={r0}")
    computed_fields = ("initial_reff", "initial_infections", "initial_deaths")
    np.testing.assert_allclose([[row[field] for field in computed_fields] for row in samples],
                               [[row[field] for field in computed_fields] for row in regenerated], rtol=0, atol=1e-12)
    profiles = np.asarray([[row[field] for field in FIELDS] for row in samples])
    if np.any(profiles < bound) or np.any(profiles > 1) or min(row["initial_reff"] for row in samples) <= 1:
        raise ValueError(f"sample lies outside the allowed initial states for {objective}, R0={r0}")
    disagreement = diagnostics = 0
    chunks = []
    for start in original.checkpoint_starts():
        path = checkpoint_path(task, start)
        source = original.record(path)
        for row in read_checkpoint(task, start, digest):
            warning, diagnostic = replay(context, settings, row, samples[row["sample_id"]])
            disagreement += warning
            diagnostics += diagnostic
        if original.record(path) != source:
            raise ValueError(f"checkpoint changed during replay: {path}")
        chunks.append(source)
    return {"objective": objective, "r0": r0, "rows": SAMPLE_COUNT, "chunks": chunks,
            "search_disagreement_count": disagreement, "search_diagnostic_count": diagnostics}


def validate_cells(workers):
    samples, digest = inputs()
    arguments = [(i, samples[i * SAMPLE_COUNT:(i + 1) * SAMPLE_COUNT], bound, digest) for i, bound in enumerate(bounds())]
    with ProcessPoolExecutor(max_workers=min(workers, len(TASKS))) as pool:
        cases = list(pool.map(validate_case, arguments))
    publish_json(CELLS, {"status": "valid", "error_count": 0, "manifest_sha256": digest,
                         "rows": sum(case["rows"] for case in cases), "cases": cases})


def validated_rows():
    _, digest = inputs()
    gate = original.read_json(CELLS)
    if (gate["status"], gate["error_count"], gate["manifest_sha256"], gate["rows"]) != ("valid", 0, digest, len(TASKS) * SAMPLE_COUNT):
        raise ValueError("cell replay gate is incomplete")
    if [(row["objective"], row["r0"]) for row in gate["cases"]] != list(TASKS):
        raise ValueError("cell replay gate has incorrect cases")
    rows = []
    for task, case in enumerate(gate["cases"]):
        starts = original.checkpoint_starts()
        if case["rows"] != SAMPLE_COUNT or case["chunks"] != [original.record(checkpoint_path(task, start)) for start in starts]:
            raise ValueError(f"validated chunks changed for task {task}")
        for start in starts:
            rows.extend(read_checkpoint(task, start, digest))
    return gate, rows


def aggregate():
    _, rows = validated_rows()
    publish_csv(RESULTS, rows)


def validate_aggregate():
    gate, rows = validated_rows()
    with gzip.open(RESULTS, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != list(rows[0]) or any(
            actual != {name: str(value) for name, value in expected.items()}
            for expected, actual in zip(rows, reader, strict=True)
        ):
            raise ValueError("aggregate differs from strictly replayed results")
    publish_json(VALIDATION, {"status": "valid", "error_count": 0, "rows": len(rows), "sample_count": SAMPLE_COUNT,
                              "manifest_sha256": gate["manifest_sha256"], "r0_values": list(original.R0_VALUES),
                              "objectives": list(original.OBJECTIVES), "files": {path.name: original.record(path) for path in (SAMPLES, MANIFEST, RESULTS, CELLS)},
                              "search_disagreement_count": sum(case["search_disagreement_count"] for case in gate["cases"]),
                              "search_diagnostic_count": sum(case["search_diagnostic_count"] for case in gate["cases"])})
    print(f"accepted aggregate: {len(rows)} rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("preflight", "compute", "validate-cells", "aggregate", "validate"), required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--task-index", type=int, choices=range(len(TASKS)))
    args = parser.parse_args()
    if args.workers < 1 or (args.stage == "compute") != (args.task_index is not None):
        parser.error("--workers must be positive and --task-index is required only for compute")
    if args.stage == "preflight":
        preflight()
    elif args.stage == "compute":
        compute(args.task_index, args.workers)
    elif args.stage == "validate-cells":
        validate_cells(args.workers)
    elif args.stage == "aggregate":
        aggregate()
    else:
        validate_aggregate()


if __name__ == "__main__":
    main()
