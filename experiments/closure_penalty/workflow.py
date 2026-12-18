"""Run a held graph for the contact-weighted closure penalty experiment."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import time

from experiments.closure_equal_settings import workflow as scheduler


REMOTE = scheduler.REMOTE
ROOT = Path(os.environ.get("CLOSURE_PENALTY_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
VERSION = "contact_v1"
LOG = ROOT / "logs/closure_penalty" / VERSION
OUTPUT = ROOT / "outputs/closure_penalty" / VERSION
RUNTIME = LOG / "runtime"
CONFIG = ROOT / "config/experiments/closure_penalty_contact_v1.json"
BASE_CONFIG = ROOT / "config/experiments/second_wave_dynamics.json"
MANIFEST = RUNTIME / "execution_manifest.json"
STAGES = ("preflight", "scan", "scan-aggregate", "sweep", "sweep-aggregate", "validate")
COMPUTE = ("scan", "sweep")
GRID_POINTS = 2 * 101**3
SWEEP_ROWS = 101 * 2 * (1 + 3 * 3)
ARTIFACTS = ("summary.csv.gz", "grid.npz", "grid_candidates.json", "scan_validation.json", "sweep_validation.json")


def verify_manifest(digest):
    manifest = json.loads(scheduler.checked(MANIFEST).read_text(encoding="utf-8"))
    if scheduler.record(MANIFEST)["sha256"] != digest or manifest["version"] != VERSION:
        raise ValueError("the frozen closure penalty manifest differs")
    for expected in manifest["files"] + manifest["inputs"]:
        if scheduler.record(ROOT / expected["path"]) != expected:
            raise ValueError(f"closure penalty runtime or input differs: {expected['path']}")
    from experiments.closure_penalty import science

    if science.ROOT != ROOT or science.OUTPUT != OUTPUT or science.LOG != LOG:
        raise ValueError("scientific and scheduler artifact ownership differ")
    return {"manifest_sha256": digest, "config": scheduler.record(CONFIG), "grid_points": GRID_POINTS, "sweep_rows": SWEEP_ROWS}


def submit(digest):
    if ROOT != REMOTE or scheduler.ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission requires the authorized project root")
    manifest = verify_manifest(digest)
    resources = scheduler.capacity(0.05, workload_cells=GRID_POINTS, serial_stages=4, minimum_minutes=90)
    resources["planning_basis"] = "Pre-submission scan worker estimate uses 0.05 seconds per point as a planning scenario; scheduled preflight measures representative scan and sweep strata. Queue and process startup are excluded from the extrapolation."
    chunks = resources["chunks"]
    resources["sweep_wall_minutes"] = 120
    resources["sweep_cpu_per_chunk"] = math.ceil(101 / chunks)
    resources["concurrent_sweep_cpus"] = chunks * resources["sweep_cpu_per_chunk"]
    resources["full_graph_allocation_node_hours_upper"] = chunks * (resources["wall_minutes"] + 120) / 60 + (20 + 45 + 40 + 50) / 60
    for path in (OUTPUT, LOG / "slurm", LOG / "submissions", LOG / "receipts"):
        scheduler.directory(path)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{os.getpid()}"
    owner = LOG / "submissions"
    scheduler.save(LOG / "submission_claim.json", {"manifest": manifest, "owner": stamp, "created_utc": scheduler.now()})
    jobs = []
    try:
        for stage in STAGES:
            count = chunks if stage in COMPUTE else 0
            if count:
                cpus = resources["cpu_per_chunk"] if stage == "scan" else resources["sweep_cpu_per_chunk"]
                memory = max(32, cpus) if stage == "scan" else 24
                minutes = resources["wall_minutes"] if stage == "scan" else resources["sweep_wall_minutes"]
            else:
                cpus, memory, minutes = {"preflight": (4, 12, 20), "scan-aggregate": (4, 48, 45),
                                         "sweep-aggregate": (8, 24, 40), "validate": (4, 48, 50)}[stage]
            dep = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(scheduler.checked(Path(f"{prefix}{ext}"))) for ext in (".out", ".err"))
            argv = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}",
                    "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                    f"--job-name=closure-penalty-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            argv += [f"--dependency=afterok:{dep}", "--kill-on-invalid-dep=yes"] if dep else ["--hold"]
            if count:
                argv.append(f"--array=0-{count - 1}%{count}")
            job_id = scheduler.command(*argv, str(scheduler.checked(RUNTIME / "experiments/closure_penalty/job.sbatch")), stage, str(chunks), digest).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous sbatch response")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dep, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        evidence = scheduler.verify_accepted(jobs, resources, log_root=LOG)
        contents = {"manifest": manifest, "resources": resources, "jobs": jobs}
        accepted = owner / f"submission_{stamp}_accepted.json"
        scheduler.save(accepted, {"status": "accepted_held", **contents, "evidence": evidence})
        scheduler.command("scontrol", "release", jobs[0]["id"])
        released = owner / f"submission_{stamp}_released.json"
        scheduler.save(released, {"status": "released", **contents, "accepted_receipt": scheduler.record(accepted), "released_utc": scheduler.now()})
        print(json.dumps({"receipt": scheduler.record(released), **contents}), flush=True)
    except Exception as exc:
        scheduler.save(owner / f"submission_{stamp}_failure.json", {"status": "failed_or_ambiguous", "jobs": jobs,
                       "resources": resources, "manifest": manifest, "error": str(exc)})
        raise


def aggregate_gate(digest):
    gates = {}
    for name in ("grid_candidates.json", "scan_validation.json", "sweep_validation.json"):
        path = scheduler.checked(OUTPUT / name)
        gate = json.loads(path.read_text(encoding="utf-8"))
        if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or gate.get("manifest_sha256") != digest:
            raise ValueError(f"closure penalty scientific gate failed: {name}")
        gates[name] = gate
    scan = gates["scan_validation.json"]
    sweep = gates["sweep_validation.json"]
    artifacts = {name: scheduler.record(OUTPUT / name) for name in ARTIFACTS}
    if (scan["grid"] != artifacts["grid.npz"] or scan["sweep"] != artifacts["summary.csv.gz"]
        or sweep["artifacts"]["summary"] != artifacts["summary.csv.gz"] or scan["grid_candidates"] != artifacts["grid_candidates.json"]
        or scan["sweep_validation"] != artifacts["sweep_validation.json"]):
        raise ValueError("accepted scientific artifact hashes differ")
    if scan["points"] != GRID_POINTS or sweep["row_count"] != SWEEP_ROWS:
        raise ValueError("closure penalty aggregate size differs")
    warning_count = sum(gate.get("warning_count", 0) for gate in gates.values())
    result = {"status": "valid_with_warnings" if warning_count else "valid", "error_count": 0, "warning_count": warning_count,
              "manifest_sha256": digest, "grid_points": GRID_POINTS, "sweep_rows": SWEEP_ROWS,
              "artifacts": artifacts, "validated_utc": scheduler.now()}
    scheduler.save(OUTPUT / "validation.json", result)
    return result


def worker(stage, chunks, digest):
    if ROOT != REMOTE or scheduler.ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("worker is outside the authorized project root")
    from experiments.closure_penalty import scan, sweep

    started = time.monotonic()
    token = os.environ["SLURM_JOB_ID"]
    workers = int(os.environ["SLURM_CPUS_PER_TASK"])
    if stage in COMPUTE:
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        token = f"{int(os.environ['SLURM_ARRAY_JOB_ID'])}_{index}"
        result = scan.compute(digest, index, chunks, workers) if stage == "scan" else sweep.compute(index, chunks, workers)
    elif stage == "preflight":
        result = {"manifest": verify_manifest(digest), "scan_pilot": scan.pilot(digest), "sweep_pilot": sweep.pilot()}
    elif stage == "scan-aggregate":
        result = scan.aggregate(digest, workers)
    elif stage == "sweep-aggregate":
        result = sweep.aggregate(workers)
    else:
        scan.finalize(digest, workers)
        result = aggregate_gate(digest)
    elapsed = time.monotonic() - started
    receipt = {"status": "complete", "stage": stage, "job_token": token, "manifest_sha256": digest,
               "workers": workers, "elapsed_seconds": elapsed, "completed_utc": scheduler.now()}
    if stage == "preflight":
        receipt["pilot"] = result
    scheduler.save(LOG / "receipts" / f"{stage}_{token}.json", receipt)
    print(json.dumps(receipt), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    submission = commands.add_parser("submit")
    submission.add_argument("digest")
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
