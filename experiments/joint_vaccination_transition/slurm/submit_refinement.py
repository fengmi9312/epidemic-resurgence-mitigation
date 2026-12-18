"""Submit isolated refinement of validated final policies and all hard gates."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys

ROOT = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
from experiments.joint_vaccination_transition.slurm.submit import checked, command, save_receipt, scheduler_capacity, verify_acceptance

DEFAULT_CONFIG = "config/experiments/joint_vaccination_transition_v3_refinement.json"
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")


def resources(stage: str, workers: int, compute_hours: int, compute_memory_gib: int, validation_workers: int = 24, validation_hours: int = 8, validation_memory_gib: int = 64) -> tuple[int, int, int]:
    return {"preflight": (24, 64, 2), "compute": (workers, compute_memory_gib, compute_hours),
            "validate-cells": (validation_workers, validation_memory_gib, validation_hours), "aggregate": (4, 64, 1),
            "validate-aggregate": (8, 64, 1)}[stage]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=DEFAULT_CONFIG)
    parser.add_argument("--chunks", type=int, default=36)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--compute-memory-gib", type=int, default=64)
    parser.add_argument("--compute-hours", type=int, default=8)
    parser.add_argument("--validation-workers", type=int, default=24)
    parser.add_argument("--validation-memory-gib", type=int, default=64)
    parser.add_argument("--validation-hours", type=int, default=8, help="Wall-time limit for the independent full-grid local-search audit")
    parser.add_argument("--partition")
    parser.add_argument("--max-active", type=int)
    parser.add_argument("--expected-manifest", required=True, help="Frozen local scientific SHA-256 required before any submission write")
    parser.add_argument("--estimated-cpu-hours-min", type=float, required=True)
    parser.add_argument("--estimated-cpu-hours-max", type=float, required=True)
    args = parser.parse_args()
    if args.chunks != 36 or (args.workers is not None and not 1 <= args.workers <= 96) or not 1 <= args.compute_hours <= 24:
        parser.error("production requires 36 chunks, 1..96 workers, and 1..24 compute hours")
    if not 1 <= args.validation_workers <= 96 or not 1 <= args.validation_hours <= 24 or not 1 <= args.validation_memory_gib <= 375:
        parser.error("validation requires 1..96 workers, 1..24 hours, and 1..375 GiB")
    if args.partition and not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition):
        parser.error("invalid partition name")
    if args.expected_manifest is not None and not re.fullmatch(r"[0-9a-f]{64}", args.expected_manifest):
        parser.error("--expected-manifest must be 64 lowercase hexadecimal characters")
    if not all(math.isfinite(value) for value in (args.estimated_cpu_hours_min, args.estimated_cpu_hours_max)) or not 0 < args.estimated_cpu_hours_min <= args.estimated_cpu_hours_max:
        parser.error("invalid extrapolated CPU-hour interval")
    if args.compute_memory_gib is not None and not 1 <= args.compute_memory_gib <= 375:
        parser.error("--compute-memory-gib must be 1..375")
    if checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or command("id", "-un") != "t6s009077":
        raise RuntimeError("Run from the authorized project root as t6s009077")
    if Path(sys.executable).resolve() != (ROOT / ".conda-env/bin/python").resolve():
        raise RuntimeError("Use the existing project-local Python environment")
    sys.path.insert(0, str(ROOT))
    from experiments.joint_vaccination_transition.refinement_configuration import load_settings, build_manifest

    config_path = checked(ROOT / args.config)
    config_relative = config_path.relative_to(ROOT).as_posix()
    if not re.fullmatch(r"config/experiments/[A-Za-z0-9_.-]+\.json", config_relative):
        parser.error("--config must select a JSON file in config/experiments")
    settings = load_settings(config_path)
    log_relative = settings.log_root.relative_to(ROOT)
    output_relative = settings.output_root.relative_to(ROOT)
    for owner, relative in (("logs", log_relative), ("outputs", output_relative)):
        if relative.parent.as_posix() != f"{owner}/joint_vaccination_transition" or relative.name != settings.version or settings.version not in ("v2_refinement", "v3_refinement"):
            raise RuntimeError("Configuration artifacts must use owned joint-transition run roots")
    if log_relative.name != output_relative.name:
        raise RuntimeError("Refinement requires matching isolated output and log roots")
    claim_path = checked(settings.log_root / "submission_claim.json")
    if claim_path.exists():
        raise RuntimeError(f"Submission already claimed at {claim_path}; inspect its jobs instead of submitting a duplicate")
    manifest = build_manifest(config_path, write=False)
    digest = manifest["sha256"]
    if not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise RuntimeError("Scientific manifest has no valid SHA-256")
    if args.expected_manifest is not None and digest != args.expected_manifest:
        raise RuntimeError("Deployed scientific manifest differs from the frozen local SHA-256; no jobs submitted or submission files written")
    capacity = scheduler_capacity(max(args.workers, args.validation_workers), args.partition, max(args.compute_memory_gib, args.validation_memory_gib))
    active = capacity["max_active_chunks"]
    if args.max_active is not None:
        if not 1 <= args.max_active <= active:
            parser.error("--max-active may only reduce the current quota-compatible concurrency")
        active = args.max_active
    script = checked(ROOT / "experiments/joint_vaccination_transition/slurm/refinement.sbatch")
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
    stage_resources = {stage: resources(stage, args.workers, args.compute_hours, args.compute_memory_gib, args.validation_workers, args.validation_hours, args.validation_memory_gib) for stage in STAGES}
    serial = [stage_resources[stage] for stage in STAGES if stage != "compute"]
    record = {
        "study": "joint_vaccination_transition", "version": settings.version, "status": "submitting",
        "submitted_at_utc": datetime.now(timezone.utc).isoformat(), "remote_root": str(ROOT),
        "launcher": "experiments/joint_vaccination_transition/slurm/submit_refinement.py",
        "partition": capacity["partition"], "account": capacity["account"], "scheduler_capacity": capacity,
        "chunk_count": 36, "workers_per_chunk": args.workers, "max_active_chunks": active,
        "validation_workers": args.validation_workers, "validation_hours": args.validation_hours, "validation_memory_gib": args.validation_memory_gib,
        "chunk_assignment": "one complete profile/R0/objective combination per chunk; iterative bidirectional propagation of final policies",
        "manifest_sha256": digest, "expected_local_manifest_sha256": args.expected_manifest, "manifest": manifest,
        "dependency_graph": "preflight -> compute array -> validate-cells -> aggregate -> validate-aggregate",
        "jobs": [], "automatic_completion_and_local_sync": True,
        "config": config_relative, "output_root": output_relative.as_posix(), "log_root": log_relative.as_posix(),
        "expected_outputs": {"row_count": 3636, "cell_count": 367236, "summary_rows": 367236,
                             "row_bundle_files_upper_bound": 3636, "output_size_bytes_planning_upper_bound": 12 * 1024**3},
        "estimate": {"scientific_cpu_hours_extrapolated": [args.estimated_cpu_hours_min, args.estimated_cpu_hours_max],
                     "ideal_parallel_compute_hours_extrapolated": [value / (active * args.workers) for value in (args.estimated_cpu_hours_min, args.estimated_cpu_hours_max)],
                     "basis": "bounded refinement benchmark extrapolation; not measured server accounting; excludes queue and load imbalance",
                     "critical_path_requested_hours_upper_bound": math.ceil(36 / active) * args.compute_hours + sum(item[2] for item in serial),
                     "allocated_node_hours_upper_bound": 36 * args.compute_hours + sum(item[2] for item in serial),
                     "requested_cpu_hours_limit": 36 * args.workers * args.compute_hours + sum(item[0] * item[2] for item in serial),
                     "max_simultaneous_node_allocations": active,
                     "io": "atomic refined row bundles and bounded pass checkpoints; immutable seed results; no infection histories"},
        "acceptance_gate": "all serial jobs and all 36 compute elements COMPLETED 0:0; zero-error preflight, complete independent neighbor and configured local-search audits, cell and aggregate gates; result-only sync, local check-only and temporary plotting",
        "post_completion": {"sync_launcher": "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1",
                            "local_validation": f"python -B -m experiments.joint_vaccination_transition.refinement_run --config {config_relative} --stage validate-aggregate --check-only"},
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
            cpus, memory_gib, hours = stage_resources[stage]
            suffix = "%A_%a" if stage == "compute" else "%A_serial"
            stdout = checked(scheduler_logs / f"{stage}_{suffix}.out")
            stderr = checked(scheduler_logs / f"{stage}_{suffix}.err")
            exports = f"ALL,JOINT_REFINEMENT_STAGE={stage},JOINT_REFINEMENT_CHUNKS=36,JOINT_REFINEMENT_MANIFEST_SHA256={digest},JOINT_REFINEMENT_CONFIG={config_relative},JOINT_REFINEMENT_WORKERS={cpus}"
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
