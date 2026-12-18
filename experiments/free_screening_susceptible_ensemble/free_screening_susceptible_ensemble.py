"""Run free v6 second-opt on a paired ensemble of initial susceptible states."""

from __future__ import annotations

import os

for _thread_env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_env] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
import csv
from dataclasses import replace
import gzip
import io
import json
from pathlib import Path
import subprocess

import numpy as np

from experiments.free_screening_dynamics.configuration import PROJECT_ROOT, code_sha256, load_settings, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.free_screening_dynamics.optimization import optimize_free_second
from experiments.free_screening_dynamics.run import write_json_atomic
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, reproduction_number_after_terminal
from src.optimizers import deterministic_cell_seed


SEED = 20261206
SAMPLE_COUNT = 1000
SAMPLE_R0 = 2
AGE_COUNT = 8
CHECKPOINT_SIZE = 25
R0_VALUES = tuple(range(2, 12))
OBJECTIVES = ("cumulative_infections", "deaths")
TASKS = tuple((objective, r0) for objective in OBJECTIVES for r0 in R0_VALUES)
V6_CONFIG_PATH = PROJECT_ROOT / "config/experiments/free_screening_dynamics_v6.json"
ARTIFACT_ROOT = Path(os.environ.get("FIRST_OPT_PROJECT_ROOT", str(PROJECT_ROOT)))
if ARTIFACT_ROOT.resolve() != ARTIFACT_ROOT or (
    PROJECT_ROOT != ARTIFACT_ROOT and PROJECT_ROOT != ARTIFACT_ROOT / "logs/free_screening_susceptible_ensemble/v1/runtime"
):
    raise ValueError("the project root must own this ensemble's isolated runtime")
OUTPUT = ARTIFACT_ROOT / "outputs/free_screening_susceptible_ensemble/v1"
SAMPLES = OUTPUT / "samples.csv"
MANIFEST = OUTPUT / "manifest.json"
CELL_VALIDATION = OUTPUT / "cells_validation.json"
RESULTS = OUTPUT / "results.csv.gz"
VALIDATION = OUTPUT / "validation.json"
SUSCEPTIBLE_FIELDS = tuple(f"susceptible_{age}" for age in range(AGE_COUNT))
SCREENING_FIELDS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")


def checked(path: Path) -> Path:
    if not path.is_relative_to(ARTIFACT_ROOT) or path.resolve() != path:
        raise ValueError(f"path escapes the canonical project path: {path}")
    return path


def write_path(path: Path) -> Path:
    checked(path)
    if not path.is_relative_to(OUTPUT):
        raise ValueError(f"path escapes the ensemble artifact owner: {path}")
    if os.name == "posix" and ARTIFACT_ROOT.as_posix().startswith("/public5/"):
        canonical = Path(subprocess.check_output(["realpath", "-m", "--", str(path)], text=True).strip())
        if canonical != path or not canonical.is_relative_to(ARTIFACT_ROOT):
            raise ValueError(f"remote write path is outside the canonical project: {canonical}")
    return path


def record(path: Path) -> dict:
    checked(path)
    return {"path": path.relative_to(ARTIFACT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def read_json(path: Path) -> dict:
    with checked(path).open(encoding="utf-8") as stream:
        return json.load(stream)


def publish_json(path: Path, payload: dict) -> None:
    if checked(path).exists():
        if read_json(path) != payload:
            raise FileExistsError(f"existing receipt differs from requested content: {path}")
        return
    write_path(path.parent).mkdir(parents=True, exist_ok=True)
    write_path(path.with_suffix(path.suffix + ".tmp"))
    write_json_atomic(write_path(path), payload)


def write_csv(path: Path, rows: list[dict], *, compress: bool = False) -> None:
    write_path(path.parent).mkdir(parents=True, exist_ok=True)
    pending = write_path(path.with_suffix(path.suffix + ".tmp"))
    with pending.open("xb") as raw, ExitStack() as stack:
        binary = stack.enter_context(gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)) if compress else raw
        stream = stack.enter_context(io.TextIOWrapper(binary, encoding="utf-8", newline=""))
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if checked(path).exists():
        matches = sha256_file(path) == sha256_file(pending)
        write_path(pending).unlink()
        if not matches:
            raise FileExistsError(f"existing output differs from the reconstructed data: {path}")
        return
    write_path(pending).replace(write_path(path))


def initial_reff(context, susceptible) -> float:
    opened = context.open_parameters
    return effective_reproduction_number(susceptible, opened.transmission_matrix, opened.effective_infectiousness)


def sample_states(context) -> tuple[list[dict], int]:
    rng = np.random.default_rng(SEED)
    rows = []
    draw = 0
    while len(rows) < SAMPLE_COUNT:
        susceptible = rng.random(AGE_COUNT)
        draw += 1
        reff = initial_reff(context, susceptible)
        if reff > 1.0:
            removed = 1.0 - susceptible
            rows.append({"sample_id": len(rows), "draw_index": draw, "initial_reff_at_r0_2": reff,
                         "initial_infections": float(context.population_weights @ removed),
                         "initial_deaths": float(context.objective_weights["deaths"] @ removed),
                         **dict(zip(SUSCEPTIBLE_FIELDS, susceptible.tolist(), strict=True))})
    return rows, draw


def source_records(settings) -> dict:
    model_inputs = [{"name": name, **record(path)} for name, path in settings.input_paths.items()]
    return {"config": record(V6_CONFIG_PATH), "runner": record(Path(__file__).resolve()),
            "baseline_code_sha256": code_sha256(V6_CONFIG_PATH), "inputs": model_inputs,
            "numpy_version": np.__version__}


def preflight() -> None:
    settings = load_settings(V6_CONFIG_PATH)
    if settings.version != "v6" or not set(OBJECTIVES).issubset(settings.objectives):
        raise ValueError("the ensemble requires both v6 cumulative-infection and death objectives")
    reference = build_experiment_context(settings, SAMPLE_R0)
    rows, draws = sample_states(reference)
    write_csv(SAMPLES, rows)
    publish_json(MANIFEST, {"status": "complete", "screening_version": "v6", "sample_seed": SEED,
                            "sampler": "numpy.default_rng PCG64, eight iid Uniform[0,1) fractions, accepted at unscreened Reff>1 for R0=2",
                            "sample_count": SAMPLE_COUNT, "candidate_draws": draws, "sample_r0": SAMPLE_R0,
                            "r0_values": list(R0_VALUES), "objectives": list(OBJECTIVES), "checkpoint_size": CHECKPOINT_SIZE,
                            "sample_table": record(SAMPLES), "sources": source_records(settings),
                            "phase_contract": "initial S+R=1 and I=0, existing terminal model major-outbreak branch under infinitesimal introduction",
                            "burden_contract": "population-weighted cumulative infections include initial removed, death weights multiply its age-specific IFR"})
    print(f"accepted {len(rows)} paired initial states in {draws} draws", flush=True)


def inputs() -> tuple[dict, list[dict], str]:
    manifest = read_json(MANIFEST)
    settings = load_settings(V6_CONFIG_PATH)
    if (manifest["status"], manifest["sample_seed"], manifest["sample_count"], manifest["r0_values"], manifest["objectives"]) != (
        "complete", SEED, SAMPLE_COUNT, list(R0_VALUES), list(OBJECTIVES)
    ) or manifest["sources"] != source_records(settings) or manifest["sample_table"] != record(SAMPLES):
        raise ValueError("preflight manifest or pinned sources differ from this run")
    with checked(SAMPLES).open(encoding="utf-8", newline="") as stream:
        samples = [{key: int(value) if key in ("sample_id", "draw_index") else float(value) for key, value in row.items()}
                   for row in csv.DictReader(stream)]
    if [row["sample_id"] for row in samples] != list(range(SAMPLE_COUNT)):
        raise ValueError("invalid sample ID roster")
    return manifest, samples, sha256_file(MANIFEST)


def sample_context(context, sample):
    susceptible = np.array([sample[field] for field in SUSCEPTIBLE_FIELDS])
    if not np.all(np.isfinite(susceptible) & (susceptible >= 0.0) & (susceptible <= 1.0)):
        raise ValueError("an initial age susceptibility is out of bounds")
    return replace(context, initial_state=EpidemicState(np.ones(AGE_COUNT), susceptible, 1.0 - susceptible))


def cell_key(settings, r0, objective, sample_id) -> dict:
    return {"study": "free_screening_susceptible_ensemble", "version": settings.version, "sample_seed": SEED,
            "sample_id": sample_id, "r0": r0, "objective": objective}


def result_values(context, evaluation) -> dict:
    original = context.initial_state.removed
    on, final = evaluation.cumulative_states
    if any(not np.isfinite(state).all() or np.any(state < original - 1e-11) or np.any(state > 1 + 1e-11) for state in (on, final)):
        raise ValueError("terminal age states are not physically valid")
    np.testing.assert_array_less(on - 1e-11, final)
    return {"initial_reff": initial_reff(context, context.initial_state.susceptible),
            "post_withdrawal_reff": reproduction_number_after_terminal(context.initial_state, on, context.open_parameters),
            "screening_total": float(context.screening_resource_weights @ evaluation.screening_rates),
            "initial_infections": float(context.population_weights @ original),
            "initial_deaths": float(context.objective_weights["deaths"] @ original),
            "on_infections": float(context.population_weights @ on), "final_infections": float(context.population_weights @ final),
            "on_deaths": float(context.objective_weights["deaths"] @ on), "final_deaths": float(context.objective_weights["deaths"] @ final),
            **dict(zip(SCREENING_FIELDS, evaluation.screening_rates.tolist(), strict=True))}


def _initialize_worker(r0, objective) -> None:
    global _SETTINGS, _CONTEXT, _OBJECTIVE
    _SETTINGS = load_settings(V6_CONFIG_PATH)
    _CONTEXT = build_experiment_context(_SETTINGS, r0)
    _OBJECTIVE = objective


def _optimize_sample(sample) -> dict:
    context = sample_context(_CONTEXT, sample)
    evaluator = PolicyEvaluator(context, _SETTINGS)
    key = cell_key(_SETTINGS, int(context.target_r0), _OBJECTIVE, sample["sample_id"])
    result = optimize_free_second(context, evaluator, _SETTINGS, _OBJECTIVE, key)
    accepted = evaluator.evaluate(result["evaluation"]["screening_rates"], strict=True)
    values = result_values(context, accepted)
    score_key = "final_infections" if _OBJECTIVE == "cumulative_infections" else "final_deaths"
    if values["initial_reff"] <= 1 or not np.isclose(values[score_key], result["normalized_objective"], rtol=0, atol=1e-12):
        raise ValueError(f"invalid strict second-opt evaluation: {key}")
    return {"sample_id": sample["sample_id"], "r0": int(context.target_r0), "objective": _OBJECTIVE, **values,
            "search_agreement": result["search_agreement"], "optimizer_seeds": json.dumps(result["seeds"]),
            "run_best_scores": json.dumps(result["run_best_scores"], allow_nan=False),
            "search_diagnostics": json.dumps(result["errors"], ensure_ascii=False), "elapsed_seconds": result["elapsed_seconds"]}


def checkpoint_path(task_index: int, start: int) -> Path:
    return OUTPUT / "chunks" / f"task_{task_index:02d}_sample_{start:04d}.json"


def checkpoint_starts() -> range:
    return range(0, SAMPLE_COUNT, CHECKPOINT_SIZE)


def load_checkpoint(task_index: int, start: int, manifest_sha256: str) -> list[dict]:
    payload = read_json(checkpoint_path(task_index, start))
    objective, r0 = TASKS[task_index]
    expected = [(objective, r0, index) for index in range(start, min(SAMPLE_COUNT, start + CHECKPOINT_SIZE))]
    rows = payload["rows"]
    if payload["manifest_sha256"] != manifest_sha256 or [(r["objective"], r["r0"], r["sample_id"]) for r in rows] != expected:
        raise ValueError(f"checkpoint coordinates or provenance differ for task {task_index}, sample {start}")
    return rows


def compute(task_index: int, workers: int) -> None:
    _, samples, manifest_sha256 = inputs()
    objective, r0 = TASKS[task_index]
    pending = set(checkpoint_starts())
    for start in tuple(pending):
        if checked(checkpoint_path(task_index, start)).exists():
            load_checkpoint(task_index, start, manifest_sha256)
            pending.remove(start)
    if not pending:
        print(f"{objective}, R0={r0}: all checkpoints already complete", flush=True)
        return

    buffers = {start: [] for start in pending}
    with ProcessPoolExecutor(max_workers=workers, initializer=_initialize_worker, initargs=(r0, objective)) as pool:
        futures = [pool.submit(_optimize_sample, sample) for sample in samples if sample["sample_id"] // CHECKPOINT_SIZE * CHECKPOINT_SIZE in pending]
        for future in as_completed(futures):
            row = future.result()
            start = row["sample_id"] // CHECKPOINT_SIZE * CHECKPOINT_SIZE
            batch = buffers[start]
            batch.append(row)
            if len(batch) == min(CHECKPOINT_SIZE, SAMPLE_COUNT - start):
                batch.sort(key=lambda item: item["sample_id"])
                publish_json(checkpoint_path(task_index, start), {"manifest_sha256": manifest_sha256, "rows": batch})
                del buffers[start]
                print(f"{objective}, R0={r0}: saved checkpoint for samples {start}–{batch[-1]['sample_id']}", flush=True)
    if buffers:
        raise RuntimeError(f"incomplete checkpoint buffers for {objective}, R0={r0}")


def _validate_task(arguments) -> dict:
    task_index, samples, manifest_sha256 = arguments
    objective, r0 = TASKS[task_index]
    settings = load_settings(V6_CONFIG_PATH)
    base = build_experiment_context(settings, r0)
    files = []
    disagree = diagnostics = 0
    for start in checkpoint_starts():
        path = checkpoint_path(task_index, start)
        before = record(path)
        for row in load_checkpoint(task_index, start, manifest_sha256):
            sample = samples[row["sample_id"]]
            context = sample_context(base, sample)
            rates = np.array([row[field] for field in SCREENING_FIELDS])
            replay = PolicyEvaluator(context, settings).evaluate(rates, strict=True)
            values = result_values(context, replay)
            np.testing.assert_allclose([row[key] for key in values], list(values.values()), rtol=0, atol=1e-10)
            np.testing.assert_allclose(row["initial_reff"], sample["initial_reff_at_r0_2"] * r0 / SAMPLE_R0, rtol=0, atol=1e-12)
            np.testing.assert_allclose([row["initial_infections"], row["initial_deaths"]],
                                       [sample["initial_infections"], sample["initial_deaths"]], rtol=0, atol=1e-12)
            key = cell_key(settings, r0, objective, sample["sample_id"])
            seeds = [deterministic_cell_seed(key, "free-second-screening-de", base_seed=settings.search.base_seed + repeat)
                     for repeat in range(settings.search.de_repeats)]
            scores = json.loads(row["run_best_scores"])
            warnings = json.loads(row["search_diagnostics"])
            valid_scores = [score for score in scores if score is not None]
            if json.loads(row["optimizer_seeds"]) != seeds or len(set(seeds)) != len(seeds) or len(scores) != len(seeds) or len(warnings) != len(seeds) or not valid_scores or not np.isfinite(valid_scores).all():
                raise ValueError(f"invalid optimizer records for {key}")
            score = row["final_infections" if objective == "cumulative_infections" else "final_deaths"]
            np.testing.assert_allclose(min(valid_scores), score, rtol=0, atol=1e-11)
            tolerance = settings.search.normalized_agreement_tolerance(objective, context.total_population)
            agreement = sum(value <= min(valid_scores) + tolerance for value in valid_scores) >= 2
            if row["search_agreement"] is not agreement:
                raise ValueError(f"search agreement flag differs from strict restart scores for {key}")
            disagree += not agreement
            diagnostics += bool(any(warning is not None for warning in warnings))
        if record(path) != before:
            raise ValueError(f"checkpoint changed during replay: {path}")
        files.append(before)
    return {"r0": r0, "objective": objective, "rows": SAMPLE_COUNT, "chunks": files,
            "search_disagreement_count": disagree, "search_diagnostic_count": diagnostics}


def validate_cells(workers: int) -> None:
    manifest, samples, manifest_sha256 = inputs()
    settings = load_settings(V6_CONFIG_PATH)
    regenerated, draws = sample_states(build_experiment_context(settings, SAMPLE_R0))
    exact_fields = ("sample_id", "draw_index", *SUSCEPTIBLE_FIELDS)
    computed_fields = ("initial_reff_at_r0_2", "initial_infections", "initial_deaths")
    if draws != manifest["candidate_draws"] or any(
        any(actual[field] != expected[field] for field in exact_fields)
        for actual, expected in zip(samples, regenerated, strict=True)
    ):
        raise ValueError("sample table does not reproduce the seed and acceptance rule")
    for actual, expected in zip(samples, regenerated, strict=True):
        np.testing.assert_allclose([actual[field] for field in computed_fields], [expected[field] for field in computed_fields], rtol=0, atol=1e-12)
    arguments = [(index, samples, manifest_sha256) for index in range(len(TASKS))]
    with ProcessPoolExecutor(max_workers=min(workers, len(TASKS))) as pool:
        cases = list(pool.map(_validate_task, arguments))
    publish_json(CELL_VALIDATION, {"status": "valid", "error_count": 0, "manifest_sha256": manifest_sha256,
                                   "rows": sum(case["rows"] for case in cases), "cases": cases})
    print(f"strictly replayed {len(TASKS) * SAMPLE_COUNT} optimization results", flush=True)


def validated_rows() -> tuple[dict, list[dict]]:
    _, _, digest = inputs()
    validation = read_json(CELL_VALIDATION)
    cases = validation["cases"]
    if (validation["status"], validation["error_count"], validation["manifest_sha256"], validation["rows"]) != (
        "valid", 0, digest, len(TASKS) * SAMPLE_COUNT
    ) or [(case["objective"], case["r0"]) for case in cases] != list(TASKS):
        raise ValueError("invalid cell validation gate")
    rows = []
    for task_index, case in enumerate(cases):
        expected = [record(checkpoint_path(task_index, start)) for start in checkpoint_starts()]
        if case["rows"] != SAMPLE_COUNT or case["chunks"] != expected:
            raise ValueError(f"validated checkpoint files changed for task {task_index}")
        for start in checkpoint_starts():
            rows.extend(load_checkpoint(task_index, start, digest))
    return validation, rows


def aggregate() -> None:
    _, rows = validated_rows()
    write_csv(RESULTS, rows, compress=True)
    print(f"aggregated {len(rows)} rows", flush=True)


def validate_aggregate() -> None:
    validation, rows = validated_rows()
    fields = list(rows[0])
    with gzip.open(checked(RESULTS), "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != fields:
            raise ValueError("aggregate column identities differ from replayed chunks")
        for expected, actual in zip(rows, reader, strict=True):
            if actual != {name: str(value) for name, value in expected.items()}:
                raise ValueError(f"aggregate row differs for {expected['objective']}, R0={expected['r0']}, sample {expected['sample_id']}")
    publish_json(VALIDATION, {"status": "valid", "error_count": 0, "rows": len(rows), "sample_count": SAMPLE_COUNT,
                              "manifest_sha256": validation["manifest_sha256"], "r0_values": list(R0_VALUES), "objectives": list(OBJECTIVES),
                              "files": {path.name: record(path) for path in (SAMPLES, MANIFEST, RESULTS, CELL_VALIDATION)},
                              "search_disagreement_count": sum(case["search_disagreement_count"] for case in validation["cases"]),
                              "search_diagnostic_count": sum(case["search_diagnostic_count"] for case in validation["cases"])})
    print(f"accepted aggregate: {len(rows)} rows", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("preflight", "compute", "validate-cells", "aggregate", "validate"), required=True)
    parser.add_argument("--task-index", type=int, choices=range(len(TASKS)))
    parser.add_argument("--workers", type=int, default=1)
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
