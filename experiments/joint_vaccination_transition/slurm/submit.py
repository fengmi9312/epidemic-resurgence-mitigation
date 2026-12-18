"""Submit the complete limited-vaccine/transition grid and its hard gates."""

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
DEFAULT_CONFIG = "config/experiments/joint_vaccination_transition_v1.json"
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")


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
    checked(temporary).replace(checked(path))


def resources(stage: str, workers: int, compute_hours: int, compute_memory_gib: int = 64, recovery: bool = False) -> tuple[int, int, int]:
    """Return requested CPUs, memory in GiB, and wall-time hours."""
    return {"preflight": (24, 64, 2) if recovery else (1, 8, 1), "compute": (workers, compute_memory_gib, compute_hours),
            "validate-cells": (24, 64, 2), "aggregate": (4, 64, 1),
            "validate-aggregate": (8, 64, 1)}[stage]


def scheduler_capacity(workers: int, requested_partition: str | None, compute_memory_gib: int = 64) -> dict:
    partition_snapshot = command("sinfo", "-N", "-h", "-o", "%P|%a|%c|%m")
    usable = []
    for line in partition_snapshot.splitlines():
        fields = line.split("|")
        if len(fields) != 4 or fields[1] != "up" or not fields[2].isdigit() or not fields[3].isdigit():
            continue
        if int(fields[2]) >= max(workers, 24) and int(fields[3]) >= max(compute_memory_gib, 64) * 1024:
            usable.append(fields)
    if requested_partition:
        usable = [row for row in usable if row[0].rstrip("*") == requested_partition]
    if not usable:
        raise RuntimeError("No active partition admits all requested CPU/memory shapes")
    chosen = next((row for row in usable if row[0].endswith("*")), usable[0])
    partition = chosen[0].rstrip("*")
    associations = command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs")
    rows = [line.split("|") for line in associations.splitlines()]
    rows = [row for row in rows if len(row) >= 6]
    association = next((row for row in rows if row[3] == partition), next((row for row in rows if not row[3]), None))
    if association is None or not association[4].isdigit() or not association[5].isdigit():
        raise RuntimeError("Cannot establish current account CPU and submission limits")
    account, cpu_limit, submit_limit = association[1], int(association[4]), int(association[5])
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", account):
        raise RuntimeError("Unsafe or missing scheduler account")
    submitted = command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i").splitlines()
    running_cpus = sum(int(value) for value in command("squeue", "-h", "-r", "-A", account, "-t", "RUNNING", "-o", "%C").splitlines())
    if len(submitted) + 40 > submit_limit:
        raise RuntimeError("Complete 40-record DAG would exceed MaxSubmit; no jobs submitted")
    accounting_cpus = int(chosen[2])
    if cpu_limit < accounting_cpus:
        raise RuntimeError("Current account CPU limit cannot admit a required stage")
    active = min(36, (cpu_limit - running_cpus) // accounting_cpus)
    if active < 1:
        raise RuntimeError("No current account CPU headroom for a compute element")
    return {"partition": partition, "account": account, "cpu_limit": cpu_limit,
            "max_submit": submit_limit, "current_submitted": len(submitted),
            "current_account_running_cpus": running_cpus, "max_active_chunks": active,
            "planning_cpus_per_chunk": accounting_cpus, "allocation_assumption": "conservative full-node CPU count for account quota; requested workers remain explicit",
            "partition_node_shape": {"cpus": int(chosen[2]), "memory_mib": int(chosen[3])},
            "partition_snapshot": partition_snapshot, "association_snapshot": associations}


def verify_acceptance(jobs: list[dict], snapshot: str) -> None:
    """Keep the scheduler's actual allocations; CPU rounding may only increase requests."""
    accepted = {line.split("|")[0]: line.split("|") for line in snapshot.splitlines()}
    for job in jobs:
        expected = [f"{job['id']}_{index}" for index in range(36)] if job["stage"] == "compute" else [job["id"]]
        job["accepted_allocations"] = []
        for identifier in expected:
            row = accepted.get(identifier)
            if row is None or len(row) != 7 or Path(row[6]).resolve() != ROOT or not row[4].isdigit() or int(row[4]) < job["cpus"]:
                raise RuntimeError(f"Scheduler acceptance missing or inconsistent: {identifier}")
            memory = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGT]?)", row[5])
            memory_mib = float(memory[1]) * {"K": 1 / 1024, "": 1, "M": 1, "G": 1024, "T": 1024**2}[memory[2]] if memory else 0
            if memory_mib < job["memory_gib"] * 1024:
                raise RuntimeError(f"Scheduler memory allocation is insufficient: {identifier}")
            if job["depends_on"] and not re.search(rf"(?:^|[,?])afterok:{re.escape(job['depends_on'])}(?:_\*)?(?=[:(,?]|$)", row[3]):
                raise RuntimeError(f"Scheduler dependency missing: {identifier}")
            job["accepted_allocations"].append({"id": identifier, "state": row[1], "cpus": int(row[4]), "memory_mib": memory_mib, "dependency": row[3]})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=DEFAULT_CONFIG)
    parser.add_argument("--chunks", type=int, default=36)
    parser.add_argument("--workers", type=int)
    parser.add_argument("--compute-memory-gib", type=int)
    parser.add_argument("--compute-hours", type=int, default=8)
    parser.add_argument("--partition")
    parser.add_argument("--max-active", type=int)
    parser.add_argument("--expected-manifest", help="Frozen local scientific SHA-256 required before any submission write")
    parser.add_argument("--estimated-cpu-hours-min", type=float, default=700)
    parser.add_argument("--estimated-cpu-hours-max", type=float, default=1700)
    args = parser.parse_args()
    if args.chunks != 36 or (args.workers is not None and not 1 <= args.workers <= 96) or not 1 <= args.compute_hours <= 24:
        parser.error("production requires 36 chunks, 1..96 workers, and 1..24 compute hours")
    if args.partition and not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition):
        parser.error("invalid partition name")
    if args.expected_manifest is not None and not re.fullmatch(r"[0-9a-f]{64}", args.expected_manifest):
        parser.error("--expected-manifest must be 64 lowercase hexadecimal characters")
    if not 0 < args.estimated_cpu_hours_min <= args.estimated_cpu_hours_max:
        parser.error("invalid extrapolated CPU-hour interval")
    if args.compute_memory_gib is not None and not 1 <= args.compute_memory_gib <= 375:
        parser.error("--compute-memory-gib must be 1..375")
    if checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or command("id", "-un") != "t6s009077":
        raise RuntimeError("Run from the authorized project root as t6s009077")
    if Path(sys.executable).resolve() != (ROOT / ".conda-env/bin/python").resolve():
        raise RuntimeError("Use the existing project-local Python environment")
    sys.path.insert(0, str(ROOT))
    from experiments.joint_vaccination_transition.configuration import load_settings
    from experiments.joint_vaccination_transition.run import build_manifest

    config_path = checked(ROOT / args.config)
    config_relative = config_path.relative_to(ROOT).as_posix()
    if not re.fullmatch(r"config/experiments/[A-Za-z0-9_.-]+\.json", config_relative):
        parser.error("--config must select a JSON file in config/experiments")
    settings = load_settings(config_path)
    args.workers = args.workers or (24 if settings.recovery else 48)
    args.compute_memory_gib = args.compute_memory_gib or (96 if settings.recovery else 64)
    log_relative = settings.log_root.relative_to(ROOT)
    output_relative = settings.output_root.relative_to(ROOT)
    for owner, relative in (("logs", log_relative), ("outputs", output_relative)):
        if relative.parent.as_posix() != f"{owner}/joint_vaccination_transition" or not re.fullmatch(r"v1(?:_recovery[1-9][0-9]*)?", relative.name):
            raise RuntimeError("Configuration artifacts must use owned joint-transition run roots")
    if log_relative.name != output_relative.name or bool(settings.recovery) != (log_relative.name != "v1"):
        raise RuntimeError("Recovery requires matching isolated output and log roots")
    claim_path = checked(settings.log_root / "submission_claim.json")
    if claim_path.exists():
        raise RuntimeError(f"Submission already claimed at {claim_path}; inspect its jobs instead of submitting a duplicate")
    manifest = build_manifest(config_path, write=False)
    digest = manifest["sha256"]
    if not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise RuntimeError("Scientific manifest has no valid SHA-256")
    if args.expected_manifest is not None and digest != args.expected_manifest:
        raise RuntimeError("Deployed scientific manifest differs from the frozen local SHA-256; no jobs submitted or submission files written")
    capacity = scheduler_capacity(args.workers, args.partition, args.compute_memory_gib)
    active = capacity["max_active_chunks"]
    if args.max_active is not None:
        if not 1 <= args.max_active <= active:
            parser.error("--max-active may only reduce the current quota-compatible concurrency")
        active = args.max_active
    script = checked(ROOT / "experiments/joint_vaccination_transition/slurm/run.sbatch")
    if not script.is_file():
        raise RuntimeError("SLURM job script missing")
    command("bash", "-n", str(script))
    log_root = checked(settings.log_root)
    scheduler_logs = checked(log_root / "slurm")
    scheduler_logs.mkdir(parents=True, exist_ok=True)
    checked(settings.output_root)
    checked(log_root / "runtime")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    receipt_path = checked(log_root / "submissions" / f"submission_{stamp}_{os.getpid()}.json")
    serial = [resources(stage, args.workers, args.compute_hours, args.compute_memory_gib, bool(settings.recovery)) for stage in STAGES if stage != "compute"]
    record = {
        "study": "joint_vaccination_transition", "version": "v1", "status": "submitting",
        "submitted_at_utc": datetime.now(timezone.utc).isoformat(), "remote_root": str(ROOT),
        "launcher": "experiments/joint_vaccination_transition/slurm/submit.py",
        "partition": capacity["partition"], "account": capacity["account"], "scheduler_capacity": capacity,
        "chunk_count": 36, "workers_per_chunk": args.workers, "max_active_chunks": active,
        "chunk_assignment": "one profile/R0/objective combination per chunk; 101 initial-intensity rows; sequential budgets and immutable neighbor refinement",
        "manifest_sha256": digest, "expected_local_manifest_sha256": args.expected_manifest, "manifest": manifest,
        "dependency_graph": "preflight -> compute array -> validate-cells -> aggregate -> validate-aggregate",
        "jobs": [], "automatic_completion_and_local_sync": True,
        "config": config_relative, "output_root": output_relative.as_posix(), "log_root": log_relative.as_posix(), "recovery": settings.recovery,
        "expected_outputs": {"row_count": 3636, "cell_count": 367236, "summary_rows": 367236,
                             "row_bundle_files_upper_bound": 7272, "output_size_bytes_planning_upper_bound": 12 * 1024**3},
        "estimate": {"scientific_cpu_hours_extrapolated": [args.estimated_cpu_hours_min, args.estimated_cpu_hours_max],
                     "ideal_parallel_compute_hours_extrapolated": [value / (active * args.workers) for value in (args.estimated_cpu_hours_min, args.estimated_cpu_hours_max)],
                     "basis": "stronger-search extrapolation from local pilot; not measured server accounting; excludes queue and load imbalance",
                     "critical_path_requested_hours_upper_bound": math.ceil(36 / active) * args.compute_hours + sum(item[2] for item in serial),
                     "allocated_node_hours_upper_bound": 36 * args.compute_hours + sum(item[2] for item in serial),
                     "requested_cpu_hours_limit": 36 * args.workers * args.compute_hours + sum(item[0] * item[2] for item in serial),
                     "max_simultaneous_node_allocations": active,
                     "io": "atomic initial-intensity row bundles; no infection histories or per-candidate files"},
        "acceptance_gate": "all serial jobs and all 36 compute elements COMPLETED 0:0; zero-error preflight, cell and aggregate gates; result-only sync, local check-only and temporary plotting",
        "post_completion": {"sync_launcher": "experiments/joint_vaccination_transition/sync_from_server.ps1",
                            "local_validation": f"python -B -m experiments.joint_vaccination_transition.run --config {config_relative} --stage validate-aggregate --check-only"},
    }
    with os.fdopen(os.open(checked(claim_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w", encoding="utf-8") as handle:
        json.dump({"receipt": str(receipt_path), "manifest_sha256": digest, "submitted_at_utc": record["submitted_at_utc"]}, handle, indent=2)
        handle.write("\n")
    save_receipt(receipt_path, record)
    dependency = None
    try:
        if build_manifest(config_path, write=True)["sha256"] != digest:
            raise RuntimeError("Scientific inputs changed while preparing submission")
        for stage in STAGES:
            cpus, memory_gib, hours = resources(stage, args.workers, args.compute_hours, args.compute_memory_gib, bool(settings.recovery))
            stdout = checked(scheduler_logs / f"{stage}_%A_%a.out")
            stderr = checked(scheduler_logs / f"{stage}_%A_%a.err")
            exports = f"ALL,JOINT_TRANSITION_STAGE={stage},JOINT_TRANSITION_CHUNKS=36,JOINT_TRANSITION_MANIFEST_SHA256={digest},JOINT_TRANSITION_CONFIG={config_relative},JOINT_TRANSITION_WORKERS={cpus}"
            arguments = ["sbatch", "--parsable", f"--job-name=joint-{log_relative.name}-{stage}", f"--partition={capacity['partition']}",
                         f"--account={capacity['account']}", "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}",
                         f"--mem={memory_gib}G", f"--time={hours:02d}:00:00", f"--chdir={ROOT}",
                         f"--output={stdout}", f"--error={stderr}", f"--export={exports}"]
            if dependency:
                arguments.extend((f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"))
            if stage == "compute":
                arguments.append(f"--array=0-35%{active}")
            identifier = command(*arguments, str(script)).split(";")[0]
            if not identifier.isdigit():
                raise RuntimeError(f"sbatch did not return a numeric ID: {identifier}")
            record["jobs"].append({"stage": stage, "id": identifier, "depends_on": dependency,
                                   "cpus": cpus, "memory_gib": memory_gib, "time_hours": hours,
                                   "stdout": str(stdout), "stderr": str(stderr)})
            save_receipt(receipt_path, record)
            dependency = identifier
        identifiers = ",".join(job["id"] for job in record["jobs"])
        snapshot = command("squeue", "-h", "-r", "-j", identifiers, "-o", "%i|%T|%R|%E|%C|%m|%Z")
        record["acceptance_snapshot"] = snapshot
        verify_acceptance(record["jobs"], snapshot)
        record["estimate"]["accepted_allocated_cpu_hours_limit"] = sum(allocation["cpus"] * job["time_hours"] for job in record["jobs"] for allocation in job["accepted_allocations"])
        compute = next(job for job in record["jobs"] if job["stage"] == "compute")
        allocation_cpus = max(row["cpus"] for row in compute["accepted_allocations"])
        quota_active = min(active, capacity["cpu_limit"] // allocation_cpus)
        if quota_active < 1 or any(row["cpus"] > capacity["cpu_limit"] for job in record["jobs"] for row in job["accepted_allocations"]):
            raise RuntimeError("Accepted CPU allocation exceeds the verified account limit")
        headroom_active = min(quota_active, max(0, capacity["cpu_limit"] - capacity["current_account_running_cpus"]) // allocation_cpus)
        record["accepted_resource_plan"] = {"compute_allocation_cpus_max": allocation_cpus,
                                            "compute_allocation_memory_mib_max": max(row["memory_mib"] for row in compute["accepted_allocations"]),
                                            "array_concurrency_limit": active, "account_cpu_limit_concurrency": quota_active,
                                            "current_cpu_headroom_concurrency": headroom_active,
                                            "compute_allocated_cpus_at_account_limit": quota_active * allocation_cpus}
        record["estimate"]["max_simultaneous_node_allocations"] = quota_active
        record["estimate"]["ideal_parallel_compute_hours_extrapolated"] = [value / (quota_active * args.workers) for value in (args.estimated_cpu_hours_min, args.estimated_cpu_hours_max)] if quota_active else None
        record["estimate"]["critical_path_requested_hours_upper_bound"] = math.ceil(36 / quota_active) * args.compute_hours + sum(item[2] for item in serial) if quota_active else None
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
