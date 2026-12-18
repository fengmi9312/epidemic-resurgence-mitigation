"""Submit the complete independent age-contact dynamics validation DAG on BSCC."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
LOG_RELATIVE = Path("logs/age_contact_scale_rebound/dynamics_v1")


def command(*arguments: str) -> str:
    return subprocess.check_output(arguments, text=True).strip()


def checked(path: Path) -> Path:
    resolved = Path(command("realpath", "-m", str(path)))
    if resolved != ROOT and ROOT not in resolved.parents:
        raise ValueError(f"Remote path escapes authorized root: {path} -> {resolved}")
    return resolved


def save_receipt(path: Path, record: dict) -> None:
    checked(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = checked(path.with_suffix(".tmp"))
    temporary.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(checked(path))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chunks", type=int, default=8)
    parser.add_argument("--workers", type=int, default=24)
    parser.add_argument("--compute-hours", type=int, default=4)
    parser.add_argument("--seconds-per-cell", type=float, required=True)
    args = parser.parse_args()
    if not 1 <= args.chunks <= 32 or not 1 <= args.workers <= 96 or not 1 <= args.compute_hours <= 24 or args.seconds_per_cell <= 0:
        parser.error("invalid chunk, worker, wall-time or benchmark estimate")
    if checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or command("id", "-un") != "t6s009077":
        raise RuntimeError("Run from the authorized project root as t6s009077")
    sys.path.insert(0, str(ROOT))
    from experiments.age_contact_scale_rebound.dynamics_run import build_manifest

    manifest = build_manifest()
    manifest_hash = manifest["sha256"]
    partitions = [line.split("|") for line in command("sinfo", "-h", "-o", "%P|%a|%c|%m").splitlines()]
    usable = [p for p in partitions if p[1] == "up" and int(re.match(r"\d+", p[2])[0]) >= args.workers and int(p[3]) >= 65536]
    if not usable:
        raise RuntimeError("No active partition can admit the requested workers and 64G memory")
    partition = next((p for p in usable if p[0].endswith("*")), usable[0])[0].rstrip("*")
    associations = command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs")
    rows = [line.split("|") for line in associations.splitlines()]
    association = next((r for r in rows if r[3] == partition), next((r for r in rows if not r[3]), None))
    if association is None or not association[4].isdigit() or not association[5].isdigit():
        raise RuntimeError("Cannot establish current account CPU and submission limits")
    account, cpu_limit, submit_limit = association[1], int(association[4]), int(association[5])
    current_jobs = command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i").splitlines()
    running_cpus = sum(int(x) for x in command("squeue", "-h", "-r", "-A", account, "-t", "RUNNING", "-o", "%C").splitlines())
    if len(current_jobs) + args.chunks + 4 > submit_limit:
        raise RuntimeError("Complete DAG would exceed MaxSubmit; no jobs submitted")
    active_chunks = min(args.chunks, (cpu_limit - running_cpus) // args.workers)
    if active_chunks < 1:
        raise RuntimeError("No account CPU capacity for one compute element")
    log_root = checked(ROOT / LOG_RELATIVE)
    scheduler_logs = checked(log_root / "slurm")
    scheduler_logs.mkdir(parents=True, exist_ok=True)
    script = checked(ROOT / "experiments/age_contact_scale_rebound/slurm/dynamics.sbatch")
    if not script.is_file():
        raise RuntimeError("SLURM job script missing")
    command("bash", "-n", str(script))
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    receipt_path = checked(log_root / "submissions" / f"submission_{stamp}_{os.getpid()}.json")
    estimate_seconds = 10201 * args.seconds_per_cell / (active_chunks * args.workers)
    record = {
        "study": "age_contact_scale_rebound", "version": "dynamics_v1", "status": "submitting",
        "submitted_at_utc": datetime.now(timezone.utc).isoformat(), "remote_root": str(ROOT),
        "partition": partition, "account": account, "account_limits": {"cpus": cpu_limit, "max_submit": submit_limit},
        "chunk_count": args.chunks, "workers_per_chunk": args.workers, "max_active_chunks": active_chunks,
        "manifest_sha256": manifest_hash, "manifest": manifest,
        "dependency_graph": "preflight -> compute array -> validate-cells -> aggregate -> validate-aggregate",
        "jobs": [], "automatic_completion_and_local_sync": True,
        "output_root": "outputs/age_contact_scale_rebound/dynamics_v1", "log_root": LOG_RELATIVE.as_posix(),
        "estimate": {"seconds_per_cell": args.seconds_per_cell, "compute_array_seconds": estimate_seconds,
                     "basis": "local representative-pair timing extrapolation; excludes queue and slow critical tails",
                     "critical_path_requested_hours_upper_bound": math.ceil(args.chunks / active_chunks) * args.compute_hours + 2.5,
                     "allocated_node_hours_upper_bound": args.chunks * args.compute_hours + 2.5,
                     "allocated_cpu_hours_upper_bound": args.chunks * args.workers * args.compute_hours + 4,
                     "max_simultaneous_node_allocations": active_chunks, "output_file_count_approximate": 10210,
                     "output_size_bytes_upper_bound": 268435456, "io": "one atomic JSON per coordinate; no full history trees"},
        "acceptance_gate": "all required scheduler records COMPLETED 0:0, hard gates valid, local check-only validation and plotting",
    }
    save_receipt(receipt_path, record)
    dependency = None
    try:
        for stage in ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"):
            compute = stage == "compute"
            cpus = args.workers if compute else (1 if stage == "preflight" else 2)
            memory = "64G" if compute else "8G"
            walltime = f"{args.compute_hours:02d}:00:00" if compute else ("01:00:00" if stage == "preflight" else "00:30:00")
            stdout = checked(scheduler_logs / f"{stage}_%A_%a.out")
            stderr = checked(scheduler_logs / f"{stage}_%A_%a.err")
            exports = f"ALL,AGE_DYNAMICS_STAGE={stage},AGE_DYNAMICS_CHUNKS={args.chunks},AGE_DYNAMICS_MANIFEST_SHA256={manifest_hash}"
            arguments = ["sbatch", "--parsable", f"--job-name=age-dyn-{stage}", f"--partition={partition}",
                         f"--account={account}", "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}",
                         f"--mem={memory}", f"--time={walltime}", f"--chdir={ROOT}",
                         f"--output={stdout}", f"--error={stderr}", f"--export={exports}"]
            if dependency:
                arguments.extend((f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"))
            if compute:
                arguments.append(f"--array=0-{args.chunks - 1}%{active_chunks}")
            identifier = command(*arguments, str(script)).split(";")[0]
            if not identifier.isdigit():
                raise RuntimeError(f"sbatch did not return a numeric ID: {identifier}")
            record["jobs"].append({"stage": stage, "id": identifier, "depends_on": dependency,
                                   "cpus": cpus, "memory": memory, "time": walltime,
                                   "stdout": str(stdout), "stderr": str(stderr)})
            save_receipt(receipt_path, record)
            dependency = identifier
        identifiers = ",".join(j["id"] for j in record["jobs"])
        record["acceptance_snapshot"] = command("squeue", "-h", "-r", "-j", identifiers, "-o", "%i|%T|%R|%E|%C|%m|%Z")
        accepted = {line.split("|")[0]: line.split("|") for line in record["acceptance_snapshot"].splitlines()}
        for job in record["jobs"]:
            expected_ids = [f"{job['id']}_{index}" for index in range(args.chunks)] if job["stage"] == "compute" else [job["id"]]
            for expected_id in expected_ids:
                row = accepted.get(expected_id)
                if row is None or len(row) != 7 or Path(row[6]).resolve() != ROOT or int(row[4]) != job["cpus"]:
                    raise RuntimeError(f"Scheduler acceptance snapshot missing or inconsistent: {expected_id}")
                if job["depends_on"] and f"afterok:{job['depends_on']}" not in row[3]:
                    raise RuntimeError(f"Scheduler dependency missing: {expected_id}")
        record["status"] = "submitted"
        save_receipt(receipt_path, record)
    except Exception as error:
        record["status"] = "submission_failed"
        record["error"] = str(error)
        save_receipt(receipt_path, record)
        raise
    print(json.dumps({"receipt": str(receipt_path), "jobs": record["jobs"], "estimate": record["estimate"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
