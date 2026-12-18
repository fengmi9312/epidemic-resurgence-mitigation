"""Submit the independent v2_restart chain; keep preflight held until verification."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import time


ROOT = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
CONFIG = "config/experiments/sequential_vaccination_transition_v2_restart.json"
MANIFEST = "config/experiments/sequential_vaccination_transition_v2_restart.manifest.json"
LOG = "logs/sequential_vaccination_transition/v2_restart"
OUTPUT = "outputs/sequential_vaccination_transition/v2_restart"
SCRIPT = "experiments/sequential_vaccination_transition/slurm/run_simple.sbatch"
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")
COMMANDS: list[dict] = []


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def command(*arguments: str) -> str:
    """Bound each scheduler call and retain its raw outcome, including uncertainty."""
    record = {"argv": list(arguments), "started_at_utc": now()}
    started = time.monotonic()
    try:
        result = subprocess.run(arguments, text=True, capture_output=True, timeout=45, check=False)
        record.update(stdout=result.stdout, stderr=result.stderr, returncode=result.returncode)
        if result.returncode:
            raise RuntimeError(f"Command failed: {arguments[0]} (exit {result.returncode})")
        return result.stdout.strip()
    except subprocess.TimeoutExpired as error:
        record.update(stdout=(error.stdout or b"").decode() if isinstance(error.stdout, bytes) else error.stdout or "",
                      stderr=(error.stderr or b"").decode() if isinstance(error.stderr, bytes) else error.stderr or "",
                      returncode=None, outcome="unknown_timeout_no_retry")
        raise RuntimeError(f"Command timed out; outcome unknown, do not retry: {arguments[0]}") from error
    finally:
        record["elapsed_seconds"] = time.monotonic() - started
        if arguments[0] != "realpath":
            COMMANDS.append(record)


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


def verify_manifest(expected: str) -> dict:
    payload = checked(ROOT / MANIFEST).read_bytes()
    if hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError("Deployed manifest differs from the local raw-byte SHA256")
    manifest = json.loads(payload)
    if manifest.get("version") != "v2_restart" or manifest.get("study") != "sequential_vaccination_transition":
        raise ValueError("Wrong restart manifest identity")
    records = [manifest["config_record"], manifest["source_recipe_record"], *manifest["code_records"]]
    seen = set()
    for item in records:
        relative = PurePosixPath(item["path"])
        if relative.is_absolute() or ".." in relative.parts or str(relative) != item["path"] or "\\" in str(relative) or str(relative) in seen:
            raise ValueError("Manifest paths must be unique canonical relative paths")
        seen.add(str(relative))
        data = checked(ROOT / str(relative)).read_bytes()
        if len(data) != item["bytes"] or hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"Deployed manifest file mismatch: {relative}")
    required = {CONFIG, SCRIPT, "experiments/sequential_vaccination_transition/slurm/submit_simple.py", "experiments/sequential_vaccination_transition/simple_run.py", "experiments/sequential_vaccination_transition/simple_grid.py"}
    if not required <= seen or manifest["config_record"]["path"] != CONFIG:
        raise ValueError("Manifest omits a required restart runtime file")
    return manifest


def seconds(value: str) -> int:
    match = re.fullmatch(r"(?:(\d+)-)?(\d+):(\d{2}):(\d{2})", value)
    if not match or int(match[3]) >= 60 or int(match[4]) >= 60:
        raise ValueError(f"Invalid finite wall limit: {value}")
    return int(match[1] or 0) * 86400 + int(match[2]) * 3600 + int(match[3]) * 60 + int(match[4])


def memory_mib(value: str) -> float:
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGT]?)", value)
    if not match:
        raise ValueError(f"Invalid memory: {value}")
    return float(match[1]) * {"K": 1 / 1024, "": 1, "M": 1, "G": 1024, "T": 1024**2}[match[2]]


def fields(line: str) -> dict:
    return dict(re.findall(r"(?:^|\s)([A-Za-z][A-Za-z0-9_]*)=(\S+)", line))


def scheduler_capacity(config: dict) -> dict:
    partition = config["partition"]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", partition):
        raise ValueError("Invalid partition")
    shapes = command("sinfo", "-N", "-h", "-p", partition, "-o", "%P|%a|%c|%m")
    usable = [row.split("|") for row in shapes.splitlines() if len(row.split("|")) == 4]
    usable = [row for row in usable if row[0].rstrip("*") == partition and row[1] == "up" and row[2].isdigit() and row[3].isdigit()]
    if not usable:
        raise RuntimeError("Requested partition is not active")
    cpus, memory = min(int(row[2]) for row in usable), min(int(row[3]) for row in usable)
    partition_raw = command("scontrol", "show", "partition", partition, "-o")
    limits = fields(partition_raw)
    if limits.get("PartitionName") != partition or limits.get("State") != "UP":
        raise RuntimeError("Partition state/identity mismatch")
    for request in config["resources"].values():
        if request["cpus"] > cpus or request["memory_gib"] * 1024 > memory:
            raise RuntimeError("A stage exceeds the physical node shape")
        max_memory = limits.get("MaxMemPerCPU")
        if max_memory not in (None, "UNLIMITED") and request["memory_gib"] * 1024 > int(max_memory) * request["cpus"]:
            raise RuntimeError("A stage exceeds partition MaxMemPerCPU")
        max_time = limits.get("MaxTime")
        if max_time is None or (max_time != "UNLIMITED" and request["hours"] * 3600 > seconds(max_time)):
            raise RuntimeError("A stage exceeds the partition time limit")
    raw_associations = command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs")
    rows = [line.rstrip("|").split("|") for line in raw_associations.splitlines()]
    rows = [row for row in rows if len(row) == 6 and row[0] == "bscc-t6" and row[2] == "t6s009077" and row[3] in ("", partition)]
    specific = [row for row in rows if row[3] == partition]
    rows = specific or rows
    if len(rows) != 1:
        raise RuntimeError("Expected one direct user association")
    association = rows[0]
    tres = dict(part.split("=", 1) for part in association[4].split(",") if "=" in part)
    if not tres.get("cpu", "").isdigit() or not association[5].isdigit() or not re.fullmatch(r"[A-Za-z0-9_.-]+", association[1]):
        raise RuntimeError("Direct association has no finite CPU/MaxSubmit limits")
    cpu_limit, submit_limit = int(tres["cpu"]), int(association[5])
    queue = command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i")
    running = command("squeue", "-h", "-r", "-A", association[1], "-t", "RUNNING,COMPLETING", "-o", "%C")
    current_cpus = sum(int(value) for value in running.splitlines())
    active = config["array_concurrency"]
    if len(queue.splitlines()) + 40 > submit_limit or active * cpus + current_cpus > cpu_limit:
        raise RuntimeError("Insufficient direct-association submission/CPU headroom")
    return {"partition": partition, "account": association[1], "cpu_limit": cpu_limit, "max_submit": submit_limit,
            "current_submitted": len(queue.splitlines()), "current_account_running_cpus": current_cpus,
            "node_cpus": cpus, "node_memory_mib": memory, "max_active_chunks": active,
            "partition_snapshot": shapes, "partition_details": partition_raw, "association_snapshot": raw_associations,
            "user_queue_snapshot": queue, "account_running_cpu_snapshot": running,
            "limit_scope": "observed direct user association; inherited limits remain unknown; scheduler acceptance is mandatory",
            "cpu_planning_basis": "conservative full-node CPU count, not requested worker count"}


def verify_acceptance(jobs: list[dict], queue: str, details: dict[str, str], capacity: dict) -> None:
    accepted = {}
    for line in queue.splitlines():
        row = line.split("|")
        if len(row) != 9 or row[0] in accepted:
            raise RuntimeError("Malformed/duplicate scheduler acceptance row")
        accepted[row[0]] = row
    expected_ids = {f"{job['id']}_{i}" if job["stage"] == "compute" else job["id"] for job in jobs for i in (range(36) if job["stage"] == "compute" else [0])}
    if set(accepted) != expected_ids:
        raise RuntimeError("Scheduler acceptance must contain exactly all 40 tasks")
    for job in jobs:
        allocations = []
        ids = [f"{job['id']}_{i}" for i in range(36)] if job["stage"] == "compute" else [job["id"]]
        for identifier in ids:
            row = accepted[identifier]
            if row[1] != "PENDING" or row[6] != str(ROOT) or not row[4].isdigit() or not job["cpus"] <= int(row[4]) <= capacity["node_cpus"]:
                raise RuntimeError(f"Scheduler state/path/CPU mismatch: {identifier}")
            memory = memory_mib(row[5])
            if not job["memory_gib"] * 1024 <= memory <= capacity["node_memory_mib"] or seconds(row[7]) != job["time_hours"] * 3600 or row[8] != capacity["partition"]:
                raise RuntimeError(f"Scheduler memory/time/partition mismatch: {identifier}")
            if job["depends_on"]:
                pattern = rf"afterok:{re.escape(job['depends_on'])}(?:_\*)?(?:\(unfulfilled\))?"
                if not re.fullmatch(pattern, row[3]):
                    raise RuntimeError(f"Scheduler dependency mismatch: {identifier}")
            elif row[2] != "JobHeldUser" or row[3] not in ("", "(null)", "N/A"):
                raise RuntimeError("Preflight must remain user-held without dependencies")
            allocations.append({"id": identifier, "cpus": int(row[4]), "memory_mib": memory, "time_hours": job["time_hours"], "dependency": row[3]})
        records = [fields(line) for line in details[job["id"]].splitlines() if line.strip()]
        if not records:
            raise RuntimeError("Missing scheduler job detail")
        array_indices = set()
        throttle_seen = False
        for record in records:
            if record.get("WorkDir") != str(ROOT) or record.get("Command") != str(ROOT / SCRIPT) or record.get("Account") != capacity["account"] or record.get("JobName") != job["name"]:
                raise RuntimeError("Scheduler command/workdir/account/name mismatch")
            if record.get("JobState") != "PENDING" or record.get("NumNodes") != "1" or record.get("NumTasks") != "1":
                raise RuntimeError("Scheduler allocation shape/state mismatch")
            if job["stage"] == "compute":
                task_spec = record.get("ArrayTaskId", "")
                if record.get("ArrayJobId") != job["id"] or not re.fullmatch(r"\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*(?:%\d+)?", task_spec):
                    raise RuntimeError("Scheduler array identity mismatch")
                spec, _, throttle = task_spec.partition("%")
                throttle = throttle or record.get("ArrayTaskThrottle", "")
                if throttle:
                    if throttle != str(capacity["max_active_chunks"]):
                        raise RuntimeError("Scheduler array concurrency mismatch")
                    throttle_seen = True
                for part in spec.split(","):
                    bounds = [int(value) for value in part.split("-")]
                    lower, upper = bounds[0], bounds[-1]
                    if not 0 <= lower <= upper < 36:
                        raise RuntimeError("Scheduler array index outside 0..35")
                    array_indices.update(range(lower, upper + 1))
            elif record.get("JobId") != job["id"]:
                raise RuntimeError("Scheduler serial job identity mismatch")
            for key, destination in (("StdOut", job["stdout"]), ("StdErr", job["stderr"])):
                options = {destination, destination.replace("%A", job["id"])}
                options |= {destination.replace("%A", job["id"]).replace("%a", str(i)) for i in range(36)}
                options |= {destination.replace("%j", job["id"])}
                if record.get(key) not in options:
                    raise RuntimeError(f"Scheduler {key} path mismatch")
            if job["stage"] == "preflight" and record.get("Reason") != "JobHeldUser":
                raise RuntimeError("Preflight hold missing in scheduler detail")
        if job["stage"] == "compute" and (array_indices != set(range(36)) or not throttle_seen):
            raise RuntimeError("Scheduler array coverage/concurrency incomplete")
        job["accepted_allocations"] = allocations
    compute = next(job for job in jobs if job["stage"] == "compute")
    if max(item["cpus"] for item in compute["accepted_allocations"]) * capacity["max_active_chunks"] + capacity["current_account_running_cpus"] > capacity["cpu_limit"]:
        raise RuntimeError("Actual compute allocations exceed observed CPU headroom")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-sha256", required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9a-f]{64}", args.manifest_sha256):
        parser.error("--manifest-sha256 must be a lowercase SHA256")
    if checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or command("id", "-un") != "t6s009077":
        raise RuntimeError("Run from the authorized project root as t6s009077")
    if Path(sys.executable).resolve() != checked(ROOT / ".conda-env/bin/python"):
        raise RuntimeError("Use the existing project-local Python")
    manifest = verify_manifest(args.manifest_sha256)
    config = json.loads(checked(ROOT / CONFIG).read_text(encoding="utf-8"))
    if config.get("version") != "v2_restart" or set(config["resources"]) != set(STAGES) or not 1 <= config["array_concurrency"] <= 36:
        raise ValueError("Invalid restart configuration")
    for request in config["resources"].values():
        if set(request) != {"cpus", "memory_gib", "hours"} or any(type(value) is not int or value <= 0 for value in request.values()):
            raise ValueError("Every resource request must be a finite positive integer")
    policy_path = checked(ROOT / "docs/ServerSubmissionPolicy.md")
    policy = policy_path.read_bytes()
    capacity = scheduler_capacity(config)
    script = checked(ROOT / SCRIPT)
    command("bash", "-n", str(script))
    claim = checked(ROOT / LOG / "submission_claim.json")
    if claim.exists():
        raise RuntimeError("Submission already claimed; inspect its jobs, do not retry")
    checked(ROOT / OUTPUT)
    checked(ROOT / LOG / "runtime")
    scheduler_logs = checked(ROOT / LOG / "slurm")
    scheduler_logs.mkdir(parents=True, exist_ok=True)
    receipt = checked(ROOT / LOG / "submissions" / f"submission_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}_{os.getpid()}.json")
    serial = [value for key, value in config["resources"].items() if key != "compute"]
    compute = config["resources"]["compute"]
    record = {"study": "sequential_vaccination_transition", "version": "v2_restart", "status": "submitting_held", "created_at_utc": now(),
              "remote_root": str(ROOT), "manifest_sha256": args.manifest_sha256, "manifest": manifest, "config": CONFIG,
              "output_root": OUTPUT, "log_root": LOG, "policy_sha256": hashlib.sha256(policy).hexdigest(), "scheduler_capacity": capacity,
              "jobs": [], "commands": COMMANDS, "terminal_outcome": "end-to-end completion with local figures/tmp",
              "automatic_completion_and_local_sync": True, "dependency_graph": "held preflight -> compute[0-35] -> validate-cells -> aggregate -> validate-aggregate",
              "expected_outputs": {"combinations": 36, "rows": 3636, "cells": 367236, "successful_chunk_files": 47880,
                                   "file_count_scope": "1330 per combination, excluding top-level gates, aggregates, scheduler logs and runtime scratch",
                                   "size_evidence": "retained historical single-cell gzip examples: B initial 11295 bytes, C patch 44023 bytes",
                                   "illustrative_five_epoch_bytes": {"77951_numerical_cells": 5 * 77951 * (11295 + 44023), "367236_numerical_cells": 5 * 367236 * (11295 + 44023)},
                                   "size_limitations": "Illustrative subtotals, not bounds or measurements of this run; exclude audits, certificates, final rows, rescue growth and logs. Full-run bytes remain unmeasured."},
              "estimate": {"basis": "finite allocation ceilings, not measured runtime or a completion guarantee; excludes queue delay",
                           "max_simultaneous_node_allocations": config["array_concurrency"],
                           "critical_path_hours_at_full_concurrency": math.ceil(36 / config["array_concurrency"]) * compute["hours"] + sum(item["hours"] for item in serial),
                           "node_hours_limit": 36 * compute["hours"] + sum(item["hours"] for item in serial),
                           "requested_cpu_hours_limit": 36 * compute["cpus"] * compute["hours"] + sum(item["cpus"] * item["hours"] for item in serial),
                           "io": "row bundles and stage receipts, no per-candidate files; final B and C audits remain mandatory"},
              "acceptance_gate": "all 40 tasks COMPLETED/0:0, zero-error cell and aggregate validation, result-only sync and local validation before plotting"}
    with os.fdopen(os.open(checked(claim), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "w", encoding="utf-8") as handle:
        json.dump({"receipt": str(receipt), "manifest_sha256": args.manifest_sha256, "created_at_utc": record["created_at_utc"]}, handle)
        handle.write("\n")
    save_receipt(receipt, record)
    dependency = None
    try:
        for stage in STAGES:
            request = config["resources"][stage]
            cpus, memory, hours = request["cpus"], request["memory_gib"], request["hours"]
            token = "%A_%a" if stage == "compute" else "%j"
            stdout, stderr = [checked(scheduler_logs / f"{stage}_{token}.{suffix}") for suffix in ("out", "err")]
            name = f"seq-v2-restart-{stage}"
            arguments = ["sbatch", "--parsable", f"--job-name={name}", f"--partition={capacity['partition']}", f"--account={capacity['account']}",
                         "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={hours}:00:00", f"--chdir={ROOT}",
                         f"--output={stdout}", f"--error={stderr}",
                         f"--export=ALL,SEQUENTIAL_SIMPLE_STAGE={stage},SEQUENTIAL_SIMPLE_WORKERS={cpus},SEQUENTIAL_SIMPLE_MANIFEST_SHA256={args.manifest_sha256}"]
            if dependency:
                arguments.extend((f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"))
            else:
                arguments.append("--hold")
            if stage == "compute":
                arguments.append(f"--array=0-35%{config['array_concurrency']}")
            # Re-read the mandatory policy immediately before each sbatch.
            if policy_path.read_bytes() != policy:
                raise RuntimeError("Submission policy changed during submission")
            identifier = command(*arguments, str(script)).split(";")[0]
            if not identifier.isdigit():
                raise RuntimeError("Unrecognized sbatch response; outcome unknown, do not retry")
            record["jobs"].append({"id": identifier, "stage": stage, "name": name, "depends_on": dependency,
                                   "cpus": cpus, "memory_gib": memory, "time_hours": hours, "stdout": str(stdout), "stderr": str(stderr)})
            save_receipt(receipt, record)
            dependency = identifier
        identifiers = ",".join(job["id"] for job in record["jobs"])
        queue = command("squeue", "-h", "-r", "-j", identifiers, "-o", "%i|%T|%r|%E|%C|%m|%Z|%l|%P")
        details = {job["id"]: command("scontrol", "show", "job", job["id"], "-o") for job in record["jobs"]}
        record["acceptance_snapshot"] = {"queue": queue, "details": details}
        verify_acceptance(record["jobs"], queue, details, capacity)
        # Slurm expands these names only when jobs start. Validate the concrete
        # destinations too, while preflight still prevents every allocation.
        for job in record["jobs"]:
            for allocation in job["accepted_allocations"]:
                index = allocation["id"].partition("_")[2]
                allocation["resolved_log_paths"] = {
                    key: str(checked(Path(job[key].replace("%A", job["id"]).replace("%a", index).replace("%j", job["id"]))))
                    for key in ("stdout", "stderr")
                }
        record["estimate"]["accepted_allocated_cpu_hours_limit"] = sum(item["cpus"] * job["time_hours"] for job in record["jobs"] for item in job["accepted_allocations"])
        record["status"] = "held_verified"
        save_receipt(receipt, record)
        command("scontrol", "release", record["jobs"][0]["id"])
        record["status"] = "released"
        record["released_at_utc"] = now()
        save_receipt(receipt, record)
    except Exception as error:
        record["status"] = "stopped_no_retry"
        record["error"] = str(error)
        save_receipt(receipt, record)
        raise
    print(json.dumps({"receipt": str(receipt), "status": record["status"], "jobs": record["jobs"], "estimate": record["estimate"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
