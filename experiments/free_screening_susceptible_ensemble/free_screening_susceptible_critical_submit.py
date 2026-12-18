"""Submit the held BSCC workflow for the 127 critical v6 screening reviews."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re

from experiments.closure_equal_settings import workflow as scheduler


ROOT = scheduler.ROOT
REMOTE = scheduler.REMOTE
OWNER = Path("free_screening_susceptible_ensemble/critical_review_v1")
BASE_OWNER = OWNER.parent / "v1"
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
RUNTIME = LOG / "runtime"
MANIFEST = LOG / "execution_manifest.json"
BASE_OUTPUT = ROOT / "outputs" / BASE_OWNER
BASE_MANIFEST = ROOT / "logs" / BASE_OWNER / "execution_manifest_runtime.json"
BASE_NAMES = ("samples.csv", "manifest.json", "cells_validation.json", "results.csv.gz", "validation.json")
SCRIPT = RUNTIME / "free_screening_susceptible_critical_review.sbatch"
RUNTIME_NAMES = ("free_screening_susceptible_critical_review.py", "free_screening_susceptible_critical_search.py",
                 "free_screening_susceptible_critical_submit.py", SCRIPT.name)
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")
TARGET_COUNT = 127
RESULT_ROWS = 20_000


def manifest_value():
    baseline = json.loads(scheduler.checked(BASE_MANIFEST).read_text(encoding="utf-8"))
    pins = [*baseline["files"], *baseline["inputs"]]
    if any(scheduler.record(ROOT / pin["path"]) != pin for pin in pins):
        raise ValueError("the original frozen v6 runtime or a scientific input has changed")
    pins.extend(scheduler.record(path) for path in (BASE_MANIFEST, *(BASE_OUTPUT / name for name in BASE_NAMES)))
    return {"schema_version": 1, "owner": OWNER.as_posix(), "target_count": TARGET_COUNT,
            "runtime_files": [scheduler.record(RUNTIME / name) for name in sorted(RUNTIME_NAMES)],
            "baseline_files": sorted(pins, key=lambda item: item["path"])}


def verify_manifest(digest):
    frozen = scheduler.record(MANIFEST)
    if frozen["sha256"] != digest or json.loads(MANIFEST.read_text(encoding="utf-8")) != manifest_value():
        raise ValueError("execution manifest or one of its exact inputs differs")
    gate = json.loads(scheduler.checked(BASE_OUTPUT / "validation.json").read_text(encoding="utf-8"))
    if ((gate["status"], gate["error_count"], gate["rows"]) != ("valid", 0, RESULT_ROWS)
            or gate["files"] != {name: scheduler.record(BASE_OUTPUT / name) for name in BASE_NAMES[:-1]}):
        raise ValueError("the original 20,000 accepted results no longer match their scientific gate")
    return frozen


def capacity(partition, pilot_seconds):
    partitions = [line.split("|") for line in scheduler.command("sinfo", "-h", "-p", partition, "-o", "%P|%a").splitlines()]
    if not any(state == "up" for _, state in partitions):
        raise ValueError("requested partition is unavailable")
    rows = [line.rstrip("|").split("|") for line in scheduler.command(
        "sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077",
        "format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs").splitlines()]
    eligible = [row for row in rows if len(row) == 6 and row[0] == "bscc-t6" and row[2] == "t6s009077" and row[3] in ("", partition)]
    limits = [row for row in eligible if row[3] == partition] or eligible
    if len(limits) != 1:
        raise ValueError("expected one direct partition/account association")
    _, account, _, _, tres, max_submit = limits[0]
    cpu_limit = dict(value.split("=", 1) for value in tres.split(",") if "=" in value).get("cpu", "")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", account) or not (cpu_limit.isdecimal() and max_submit.isdecimal()):
        raise ValueError("scheduler association lacks finite CPU and submission limits")
    cpu_cap, job_cap = int(cpu_limit), int(max_submit)
    if scheduler.command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i"):
        raise ValueError("the user queue changed after the empty-queue deployment guard")
    busy_cpus = sum(map(int, scheduler.command("squeue", "-h", "-r", "-A", account,
                       "-t", "RUNNING,COMPLETING", "-o", "%C").splitlines()))
    details = scheduler.command("scontrol", "show", "partition", partition, "-o")
    fields = dict(re.findall(r"(\b\w+)=(\S+)", details))
    if fields.get("State") != "UP":
        raise ValueError("requested partition is not UP")
    memory_per_cpu = fields.get("MaxMemPerCPU", "UNLIMITED")
    if memory_per_cpu != "UNLIMITED" and int(memory_per_cpu) < 2048:
        raise ValueError("partition cannot allocate 2 GiB per worker")

    nodes = {}
    for line in scheduler.command("sinfo", "-h", "-N", "-p", partition, "-t", "mix,idle", "-o", "%N|%C|%m").splitlines():
        name, cpus, memory = line.split("|")
        nodes[name] = (int(cpus.split("/")[1]), int(memory))
    candidates = []
    for chunks in range(1, min(24, job_cap - 4) + 1):
        cells = math.ceil(TARGET_COUNT / chunks)
        for cpus in range(1, min(16, cells) + 1):
            slots = sum(min(free // cpus, memory // (cpus * 2048)) for free, memory in nodes.values())
            concurrency = min(chunks, slots, max(0, (cpu_cap - busy_cpus) // cpus))
            if concurrency:
                waves = math.ceil(chunks / concurrency) * math.ceil(cells / cpus)
                candidates.append((waves, abs(chunks - 16), abs(cpus * concurrency - TARGET_COUNT), chunks, cpus, concurrency))
    if not candidates:
        raise ValueError("no idle compute-node capacity or submission headroom")
    waves, _, _, chunks, cpus, concurrency = min(candidates)
    cells = math.ceil(TARGET_COUNT / chunks)
    wall_minutes = max(20, math.ceil(10 + 4 * math.ceil(cells / cpus) * pilot_seconds / 60))
    serial = {"preflight": (2, 4, 20), "validate-cells": (16, 32, 40), "aggregate": (2, 4, 20), "validate-aggregate": (2, 4, 20)}
    max_time = fields["MaxTime"]
    if max_time != "UNLIMITED":
        limit = re.fullmatch(r"(?:(\d+)-)?(\d+):(\d+):(\d+)", max_time)
        if not limit:
            raise ValueError("cannot verify the partition wall time limit")
        days, hours, minutes, seconds = (int(value or 0) for value in limit.groups())
        if 60 * max(wall_minutes, *(request[2] for request in serial.values())) > 86400 * days + 3600 * hours + 60 * minutes + seconds:
            raise ValueError("a stage exceeds the partition wall time limit")
    return {"partition": partition, "account": account, "cpu_cap": cpu_cap, "job_cap": job_cap,
            "idle_cores_observed": sum(cpus for cpus, _ in nodes.values()), "account_running_cpus": busy_cpus,
            "chunks": chunks, "cpu_per_chunk": cpus, "compute_memory_gib": 2 * cpus, "concurrency": concurrency,
            "wall_minutes": wall_minutes, "serial_requests": serial, "concurrent_compute_cpus": concurrency * cpus,
            "max_simultaneous_nodes": concurrency, "physical_tasks": chunks + 4, "reviewed_rows": TARGET_COUNT,
            "result_rows": RESULT_ROWS, "planning_pilot_seconds_per_review": pilot_seconds,
            "planning_worker_hours": TARGET_COUNT * pilot_seconds / 3600, "planning_ideal_compute_minutes": waves * pilot_seconds / 60,
            "planning_basis": "Local pilot extrapolation, including per-chunk waves. Queue and case variation are separate.",
            "allocation_node_hours_upper": (chunks * wall_minutes + sum(request[2] for request in serial.values())) / 60}


def submit(digest, partition, pilot_seconds):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission requires the authorized BSCC project root")
    manifest = verify_manifest(digest)
    scheduler.command("bash", "-n", str(scheduler.checked(SCRIPT)))
    resources = capacity(partition, pilot_seconds)
    for path in (OUTPUT, LOG / "slurm", LOG / "submissions", LOG / "scratch"):
        scheduler.directory(path)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{os.getpid()}"
    scheduler.save(LOG / "submission_claim.json", {"manifest": manifest, "owner": stamp, "created_utc": scheduler.now()})
    jobs = []
    try:
        for stage in STAGES:
            count = resources["chunks"] if stage == "compute" else 0
            cpus, memory, minutes = ((resources["cpu_per_chunk"], resources["compute_memory_gib"], resources["wall_minutes"])
                                    if count else resources["serial_requests"][stage])
            dependency = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(scheduler.checked(Path(f"{prefix}{ext}"))) for ext in (".out", ".err"))
            arguments = ["sbatch", "--parsable", f"--partition={partition}", f"--account={resources['account']}",
                         "--nodes=1", "--ntasks=1", "--no-requeue", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                         f"--job-name=v6-critical-review-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            arguments += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"] if dependency else ["--hold"]
            if count:
                arguments.append(f"--array=0-{count - 1}%{resources['concurrency']}")
            job_id = scheduler.command(*arguments, str(scheduler.checked(SCRIPT)), stage, digest, str(resources["chunks"])).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous scheduler job ID")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dependency, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        evidence = scheduler.verify_accepted(jobs, resources, log_root=LOG)
        details = {stage: dict(re.findall(r"(\b\w+)=(\S+)", raw)) for stage, raw in evidence["details"].items()}
        if any(fields.get("Command") != str(SCRIPT) or fields.get("Requeue") != "0" for fields in details.values()):
            raise ValueError("accepted command or requeue setting differs")
        compute = details["compute"]
        throttle = compute.get("ArrayTaskId", "").partition("%")[2] or compute.get("ArrayTaskThrottle", "")
        if throttle != str(resources["concurrency"]) and (throttle or resources["concurrency"] < resources["chunks"]):
            raise ValueError("accepted array concurrency differs")
        facts = {"manifest": manifest, "resources": resources, "jobs": jobs}
        accepted = LOG / "submissions" / f"submission_{stamp}_accepted.json"
        scheduler.save(accepted, {"status": "accepted_held", **facts, "evidence": evidence})
        scheduler.command("scontrol", "release", jobs[0]["id"])
        released = LOG / "submissions" / f"submission_{stamp}_released.json"
        scheduler.save(released, {"status": "released", **facts, "accepted_receipt": scheduler.record(accepted), "released_utc": scheduler.now()})
        print(json.dumps({"receipt": scheduler.record(released), **facts}), flush=True)
    except Exception as error:
        scheduler.save(LOG / "submissions" / f"submission_{stamp}_failure.json", {"status": "failed_or_ambiguous", "manifest": manifest,
                       "jobs": jobs, "resources": resources, "error": str(error)})
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-sha256", required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify-only", action="store_true")
    mode.add_argument("--plan-only", action="store_true")
    parser.add_argument("--partition", default="v6_384")
    parser.add_argument("--pilot-seconds", type=float)
    args = parser.parse_args()
    if not re.fullmatch(r"[a-f0-9]{64}", args.manifest_sha256) or not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition):
        parser.error("require the exact execution manifest SHA-256 and a named partition")
    if args.verify_only:
        print(json.dumps(verify_manifest(args.manifest_sha256)), flush=True)
        return
    if args.pilot_seconds is None or not math.isfinite(args.pilot_seconds) or args.pilot_seconds <= 0:
        parser.error("supply a measured positive --pilot-seconds")
    if args.plan_only:
        verify_manifest(args.manifest_sha256)
        print(json.dumps(capacity(args.partition, args.pilot_seconds)), flush=True)
        return
    submit(args.manifest_sha256, args.partition, args.pilot_seconds)


if __name__ == "__main__":
    main()
