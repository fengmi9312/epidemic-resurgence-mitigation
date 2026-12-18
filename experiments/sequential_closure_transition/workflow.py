"""Submit and run the validated sequential vaccination and closure grid."""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import multiprocessing
import os
from pathlib import Path
import time

from experiments.closure_equal_settings import workflow as scheduler


ROOT = scheduler.ROOT
REMOTE = scheduler.REMOTE
VERSION = "r0_2_v1"
OWNER = Path("sequential_closure_transition") / VERSION
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
RUNTIME = LOG / "runtime"
MANIFEST = RUNTIME / "execution_manifest.json"
CONFIG = ROOT / "config/experiments/sequential_closure_transition_r0_2.json"
BASE_CONFIG = ROOT / "config/experiments/first_opt_dynamics_v2.json"
SOURCE = ROOT / "outputs/first_opt_dynamics/v2"
SOURCE_NAMES = ("summary.csv.gz", "age_distributions.csv.gz", "run_metadata.json", "fixed_validation.json",
                "continuation_validation.json", "validation.json")
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")
ARTIFACTS = ("grid.csv.gz", "grid_validation.json", "trajectories.csv.gz", "trajectory_metadata.json")
CELLS = 2 * 101 ** 2
BLOCKS_PER_CHUNK = 4


def read(path):
    return json.loads(scheduler.checked(path).read_text(encoding="utf-8"))


def verify_manifest(digest):
    manifest = read(MANIFEST)
    if manifest["version"] != VERSION or scheduler.record(MANIFEST)["sha256"] != digest:
        raise ValueError("sequential closure execution manifest differs")
    for record in manifest["files"] + manifest["inputs"]:
        if scheduler.record(ROOT / record["path"]) != record:
            raise ValueError(f"frozen sequential closure source differs: {record['path']}")
    if read(CONFIG) != {"version": VERSION, "r0": 2, "initial_indices": [0, 100], "budget_indices": [0, 100],
                        "objectives": ["cumulative_infections", "deaths"], "closure_resource": "contact_weighted_nonhome",
                        "example": {"initial_index": 60, "budget_index": 10}, "scaled_gap_max": 1e-6}:
        raise ValueError("wrong sequential closure configuration")
    return {"manifest_sha256": digest, "config": scheduler.record(CONFIG), "cells": CELLS}


def submit(digest):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission must run in the authorized project")
    manifest = verify_manifest(digest)
    resources = scheduler.capacity(30, workload_cells=3336, serial_stages=4)
    chunks = resources["chunks"]
    cpu = resources["cpu_per_chunk"]
    serial = {"preflight": (8, 24, 60), "validate-cells": (48, 96, 180), "aggregate": (8, 24, 90),
              "validate-aggregate": (4, 24, 30)}
    resources.update(wall_minutes=720, compute_memory_gib=2 * cpu, physical_tasks=chunks + 4,
                     max_simultaneous_nodes=chunks, planning_basis="Planning case of 3,336 below-threshold cells at 30 worker-seconds each, informed by bounded 6–16 second local checks. Scheduled preflight measures representative cells. Excludes queue and imbalance.",
                     allocation_node_hours_upper=(chunks * 720 + sum(request[2] for request in serial.values())) / 60,
                     output_files_upper=chunks * BLOCKS_PER_CHUNK * 2 + 5,
                     result_size_planning_mib=128)
    for path in (OUTPUT, LOG / "slurm", LOG / "submissions", LOG / "receipts", LOG / "diagnostics"):
        scheduler.directory(path)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{os.getpid()}"
    scheduler.save(LOG / "submission_claim.json", {"manifest": manifest, "owner": stamp, "created_utc": scheduler.now()})
    jobs = []
    try:
        for stage in STAGES:
            count = chunks if stage == "compute" else 0
            cpus, memory, minutes = (cpu, resources["compute_memory_gib"], resources["wall_minutes"]) if count else serial[stage]
            dep = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(scheduler.checked(Path(f"{prefix}{ext}"))) for ext in (".out", ".err"))
            args = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}",
                    "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                    f"--job-name=sequential-closure-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            args += [f"--dependency=afterok:{dep}", "--kill-on-invalid-dep=yes"] if dep else ["--hold"]
            if count:
                args.append(f"--array=0-{count - 1}%{count}")
            script = scheduler.checked(RUNTIME / "experiments/sequential_closure_transition/job.sbatch")
            job_id = scheduler.command(*args, str(script), stage, str(chunks), digest).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous sbatch response")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dep, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        contents = {"manifest": manifest, "resources": resources, "jobs": jobs}
        evidence = scheduler.verify_accepted(jobs, resources, log_root=LOG)
        accepted = LOG / "submissions" / f"submission_{stamp}_accepted.json"
        scheduler.save(accepted, {"status": "accepted_held", **contents, "evidence": evidence})
        scheduler.command("scontrol", "release", jobs[0]["id"])
        released = LOG / "submissions" / f"submission_{stamp}_released.json"
        scheduler.save(released, {"status": "released", **contents, "accepted_receipt": scheduler.record(accepted),
                                  "released_utc": scheduler.now()})
        print(json.dumps({"receipt": scheduler.record(released), **contents}), flush=True)
    except Exception as error:
        scheduler.save(LOG / "submissions" / f"submission_{stamp}_failure.json",
                       {"status": "failed_or_ambiguous", "manifest": manifest, "jobs": jobs, "resources": resources, "error": str(error)})
        raise


def atomic_gzip(path, writer):
    scheduler.directory(path.parent)
    temp = scheduler.checked(path.with_name(f".{path.name}.{os.getpid()}.pending"))
    with gzip.open(temp, "xt", encoding="utf-8", newline="") as stream:
        writer(stream)
    # A hard link publishes exclusively, even if two writers try the same owner.
    os.link(scheduler.checked(temp), scheduler.checked(path))
    scheduler.checked(temp).unlink()


def data(digest, prepare=False):
    from . import science

    settings, context = science.load_context(BASE_CONFIG)
    path = LOG / "prepared_sources.json"
    if prepare and not path.exists():
        rows = science.load_sources(settings, context, SOURCE)
        scheduler.save(path, {"manifest_sha256": digest, "rows": rows})
    prepared = read(path)
    expected = [(name, initial) for name in science.OBJECTIVES for initial in range(101)]
    if prepared["manifest_sha256"] != digest or [(item["objective"], item["initial_index"]) for item in prepared["rows"]] != expected:
        raise ValueError("prepared source provenance or coordinates differ")
    return settings, context, prepared["rows"]


# This state is inherited by the POSIX worker pool. It holds no open file handles.
_WORK = None


def cell(coordinate):
    from . import science

    settings, context, sources = _WORK
    source_index, budget = divmod(coordinate, 101)
    try:
        return science.solve_cell(settings, context, sources[source_index], budget)
    except science.ScientificGateError as error:
        scheduler.save(LOG / "diagnostics" / f"cell_{coordinate}_{os.getpid()}.json",
                       {"coordinate": coordinate, "source_index": source_index, "budget_index": budget, "diagnostic": error.diagnostic})
        raise


def check_cell(item):
    from . import science

    coordinate, row = item
    settings, context, sources = _WORK
    source_index, budget = divmod(coordinate, 101)
    if row["budget_index"] != budget:
        raise ValueError(f"wrong budget index at coordinate {coordinate}")
    return science.validate_cell(settings, context, sources[source_index], row)


def frames(index, chunks):
    # Stride across objectives and initial intensities to balance numerical cells.
    for block in range(BLOCKS_PER_CHUNK):
        residue = index + chunks * block
        path = OUTPUT / "shards" / f"chunk_{index:02d}_block_{block:02d}.jsonl.gz"
        yield path, range(residue, CELLS, chunks * BLOCKS_PER_CHUNK)


def checked_rows(path, coordinates, digest):
    receipt = read(path.with_suffix(".json"))
    if receipt != {"manifest_sha256": digest, "rows": len(coordinates), "file": scheduler.record(path)}:
        raise ValueError(f"checkpoint receipt differs for {path.name}")
    with gzip.open(scheduler.checked(path), "rt", encoding="utf-8") as stream:
        for coordinate, line in zip(coordinates, stream, strict=True):
            item = json.loads(line)
            if item["coordinate"] != coordinate:
                raise ValueError(f"checkpoint coordinate differs for {path.name}")
            yield coordinate, item["row"]


def compute(index, chunks, workers, digest):
    global _WORK
    _WORK = data(digest)
    with multiprocessing.get_context("fork").Pool(workers) as pool:
        for path, coordinates in frames(index, chunks):
            if path.with_suffix(".json").exists():
                for _ in checked_rows(path, coordinates, digest):
                    pass
                continue
            if path.exists():
                raise ValueError(f"checkpoint exists without a complete receipt: {path.name}")

            def emit(stream):
                for coordinate, row in zip(coordinates, pool.imap(cell, coordinates), strict=True):
                    stream.write(json.dumps({"coordinate": coordinate, "row": row}, allow_nan=False) + "\n")

            atomic_gzip(path, emit)
            scheduler.save(path.with_suffix(".json"), {"manifest_sha256": digest, "rows": len(coordinates), "file": scheduler.record(path)})
            print(f"{path.name}: {len(coordinates)} cells complete", flush=True)


def all_rows(chunks, digest):
    return (item for index in range(chunks) for path, coordinates in frames(index, chunks) for item in checked_rows(path, coordinates, digest))


def validate_cells(chunks, workers, digest):
    global _WORK
    _WORK = data(digest)
    count = 0
    maxima = {"maximum_equation_residual": 0.0, "maximum_scaled_gap": 0.0}
    with multiprocessing.get_context("fork").Pool(workers) as pool:
        for result in pool.imap_unordered(check_cell, all_rows(chunks, digest), chunksize=8):
            count += 1
            for key in maxima:
                maxima[key] = max(maxima[key], result[key])
    if count != CELLS:
        raise ValueError("incomplete strict grid replay")
    scheduler.save(LOG / "cells_validation.json", {"status": "valid", "error_count": 0, "cells": count, "manifest_sha256": digest, **maxima,
                                                    "prepared_sources": scheduler.record(LOG / "prepared_sources.json")})


def aggregate(chunks, digest):
    from . import science, trajectory

    validated = read(LOG / "cells_validation.json")
    if (validated["manifest_sha256"] != digest or validated["cells"] != CELLS or validated["error_count"] != 0
            or validated["prepared_sources"] != scheduler.record(LOG / "prepared_sources.json")):
        raise ValueError("accepted strict replay is missing")
    rows = [row for _, row in sorted(all_rows(chunks, digest))]
    settings, context, _ = data(digest)
    example = read(CONFIG)["example"]
    selected = [row for row in rows if all(row[key] == value for key, value in example.items())]
    trajectory.write_trajectories(settings, context, selected, OUTPUT)

    def emit(stream):
        writer = csv.DictWriter(stream, fieldnames=science.GRID_COLUMNS)
        writer.writeheader()
        for row in rows:
            values = {key: row[key] for key in science.GRID_COLUMNS}
            writer.writerow({key: json.dumps(value, allow_nan=False) if isinstance(value, (tuple, list, dict)) else value
                             for key, value in values.items()})

    atomic_gzip(OUTPUT / "grid.csv.gz", emit)
    scheduler.save(OUTPUT / "grid_validation.json", {**validated, "grid": scheduler.record(OUTPUT / "grid.csv.gz")})


def check_aggregate(digest, gate=None):
    from . import science, trajectory

    grid_gate = read(OUTPUT / "grid_validation.json")
    if (grid_gate["status"], grid_gate["error_count"], grid_gate["cells"], grid_gate["manifest_sha256"]) != ("valid", 0, CELLS, digest):
        raise ValueError("wrong grid validation provenance")
    if grid_gate["grid"] != scheduler.record(OUTPUT / "grid.csv.gz"):
        raise ValueError("accepted grid hash differs")
    with gzip.open(scheduler.checked(OUTPUT / "grid.csv.gz"), "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        example = read(CONFIG)["example"]
        coordinates, selected = [], []
        array_columns = ("initial_closure", "vaccine_coverage", "transitional_closure")
        scalar_columns = ("direct_withdrawal_final", "vaccine_only_final", "sequential_final")
        for row in reader:
            coordinates.append((row["objective"], int(row["initial_index"]), int(row["budget_index"])))
            if all(int(row[key]) == value for key, value in example.items()):
                selected.append({"objective": row["objective"], **{key: json.loads(row[key]) for key in array_columns},
                                 **{key: float(row[key]) for key in scalar_columns}})
    expected = [(name, initial, budget) for name in science.OBJECTIVES for initial in range(101) for budget in range(101)]
    if coordinates != expected or tuple(reader.fieldnames) != tuple(science.GRID_COLUMNS):
        raise ValueError("aggregate grid has an incorrect coordinate or field sequence")
    trajectory.validate_trajectories(OUTPUT, selected)
    result = {"status": "valid", "error_count": 0, "cells": CELLS, "manifest_sha256": digest,
              "artifacts": {name: scheduler.record(OUTPUT / name) for name in ARTIFACTS}}
    if gate is not None and any(gate.get(key) != value for key, value in result.items()):
        raise ValueError("synchronized final gate differs from verified local results")
    return result


def worker(stage, chunks, digest):
    global _WORK
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("worker must run inside the remote project")
    started = time.monotonic()
    workers = int(os.environ["SLURM_CPUS_PER_TASK"])
    token = os.environ["SLURM_JOB_ID"]
    receipt = {"status": "complete", "stage": stage, "manifest_sha256": digest, "workers": workers}
    if stage == "preflight":
        verify_manifest(digest)
        _WORK = data(digest, prepare=True)
        examples = [15 * 101 + 10, 60 * 101 + 10, (101 + 60) * 101 + 10, (101 + 75) * 101 + 20]
        started_pilot = time.monotonic()
        with multiprocessing.get_context("fork").Pool(len(examples)) as pool:
            for coordinate, row in zip(examples, pool.imap(cell, examples), strict=True):
                check_cell((coordinate, row))
        receipt["pilot"] = {"coordinates": examples, "elapsed_seconds": time.monotonic() - started_pilot}
    elif stage == "compute":
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        token = f"{int(os.environ['SLURM_ARRAY_JOB_ID'])}_{index}"
        compute(index, chunks, workers, digest)
    elif stage == "validate-cells":
        validate_cells(chunks, workers, digest)
    elif stage == "aggregate":
        aggregate(chunks, digest)
    else:
        scheduler.save(OUTPUT / "validation.json", {**check_aggregate(digest), "validated_utc": scheduler.now()})
    receipt.update(job_token=token, elapsed_seconds=time.monotonic() - started, completed_utc=scheduler.now())
    scheduler.save(LOG / "receipts" / f"{stage}_{token}.json", receipt)
    print(json.dumps(receipt), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("submit").add_argument("digest")
    job = commands.add_parser("worker")
    job.add_argument("stage", choices=STAGES)
    job.add_argument("chunks", type=int)
    job.add_argument("digest")
    args = parser.parse_args()
    if args.action == "submit":
        submit(args.digest)
    else:
        worker(args.stage, args.chunks, args.digest)


if __name__ == "__main__":
    main()
