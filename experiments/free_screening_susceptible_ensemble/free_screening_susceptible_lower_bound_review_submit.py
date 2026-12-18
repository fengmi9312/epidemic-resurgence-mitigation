"""Freeze and submit the held workflow for the v6 lower-bound search review."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys

from experiments.closure_equal_settings import workflow as scheduler


ROOT = scheduler.ROOT
REMOTE = scheduler.REMOTE
OWNER = Path("free_screening_susceptible_ensemble/lower_bound_review_v1")
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
RUNTIME = LOG / "runtime"
MANIFEST = LOG / "execution_manifest.json"
REQUEST = LOG / "deployment_request.json"
BASE_MANIFEST = LOG.parent / "v1/execution_manifest_runtime.json"
METHOD_MANIFEST = LOG.parent / "critical_review_v1/execution_manifest.json"
LOWER_LOG = LOG.parent / "lower_bound_v1"
LOWER_MANIFEST = LOWER_LOG / "execution_manifest.json"
LOWER_OUTPUT = OUTPUT.parent / "lower_bound_v1"
LOWER_NAMES = ("samples.csv", "manifest.json", "cells_validation.json", "results.csv.gz", "validation.json")
SCRIPT = RUNTIME / "free_screening_susceptible_lower_bound_review.sbatch"
RUNTIME_NAMES = ("free_screening_susceptible_lower_bound_review.py", SCRIPT.name, Path(__file__).name)
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")
TARGET_COUNT = 317
RESULT_ROWS = 20_000


def manifest_contents():
    original = json.loads(scheduler.checked(BASE_MANIFEST).read_text(encoding="utf-8"))
    baseline = sorted([*original["files"], *original["inputs"], scheduler.record(BASE_MANIFEST)], key=lambda item: item["path"])
    method = json.loads(scheduler.checked(METHOD_MANIFEST).read_text(encoding="utf-8"))
    lower = json.loads(scheduler.checked(LOWER_MANIFEST).read_text(encoding="utf-8"))
    if ((method["schema_version"], method["owner"], method["target_count"]) != (1, (OWNER.parent / "critical_review_v1").as_posix(), 127)
            or any(item not in method["baseline_files"] for item in baseline)
            or (lower["schema_version"], lower["owner"], lower["cases"], lower["samples"]) != (1, (OWNER.parent / "lower_bound_v1").as_posix(), 20, 1000)
            or lower["baseline_files"] != baseline):
        raise ValueError("the frozen method or lower-bound run does not use the exact v6 baseline")
    method_runtime = {(METHOD_MANIFEST.parent / "runtime" / name).relative_to(ROOT).as_posix() for name in (
        "free_screening_susceptible_critical_review.py", "free_screening_susceptible_critical_search.py",
        "free_screening_susceptible_critical_submit.py", "free_screening_susceptible_critical_review.sbatch",
    )}
    lower_runtime = {(LOWER_LOG / "runtime" / name).relative_to(ROOT).as_posix() for name in (
        "free_screening_susceptible_lower_bound.py", "free_screening_susceptible_lower_bound_submit.py",
        "free_screening_susceptible_lower_bound.sbatch",
    )}
    if ({item["path"] for item in method["runtime_files"]} != method_runtime
            or {item["path"] for item in lower["runtime_files"]} != lower_runtime
            or lower["reference_bounds"] != scheduler.record(LOWER_LOG / "reference_bounds.json")):
        raise ValueError("the pinned runtime or reference inventory differs")
    lower_files = {name: scheduler.record(LOWER_OUTPUT / name) for name in LOWER_NAMES}
    gate = json.loads(scheduler.checked(LOWER_OUTPUT / "validation.json").read_text(encoding="utf-8"))
    lower_inputs = json.loads(scheduler.checked(LOWER_OUTPUT / "manifest.json").read_text(encoding="utf-8"))
    lower_manifest = scheduler.record(LOWER_MANIFEST)
    if ((gate["status"], gate["error_count"], gate["rows"]) != ("valid", 0, RESULT_ROWS)
            or gate["files"] != {name: lower_files[name] for name in LOWER_NAMES[:-1]}
            or gate["manifest_sha256"] != lower_files["manifest.json"]["sha256"]
            or lower_inputs["execution"] != lower_manifest or lower_inputs["references"] != lower["reference_bounds"]):
        raise ValueError("the accepted lower-bound result differs from the validation gate and run manifest")
    pins = sorted([*baseline, scheduler.record(METHOD_MANIFEST), *method["runtime_files"], lower_manifest,
                   *lower["runtime_files"], lower["reference_bounds"], *lower_files.values()], key=lambda item: item["path"])
    if len({item["path"] for item in pins}) != len(pins) or any(scheduler.record(ROOT / item["path"]) != item for item in pins):
        raise ValueError("one of the pinned review prerequisites has changed")
    return {"schema_version": 1, "owner": OWNER.as_posix(), "target_count": TARGET_COUNT,
            "runtime_files": [scheduler.record(RUNTIME / name) for name in sorted(RUNTIME_NAMES)], "baseline_files": pins}


def stage_manifest():
    if MANIFEST.exists():
        verify_manifest(scheduler.record(MANIFEST)["sha256"])
        contents = json.loads(scheduler.checked(MANIFEST).read_text(encoding="utf-8"))
    else:
        for name in RUNTIME_NAMES:
            source = scheduler.checked(Path(__file__).parent / name)
            target = scheduler.checked(RUNTIME / name)
            data = source.read_bytes()
            if target.exists():
                if target.read_bytes() != data:
                    raise FileExistsError(f"frozen runtime copy differs from {source.relative_to(ROOT)}")
            else:
                scheduler.directory(target.parent)
                with scheduler.checked(target).open("xb") as stream:
                    stream.write(data)
        contents = manifest_contents()
        scheduler.save(MANIFEST, contents)
    manifest = scheduler.record(MANIFEST)
    request = {"schema_version": 2, "scope": "free_screening_susceptible_lower_bound_review_v1",
               "files": [*contents["runtime_files"], manifest]}
    if REQUEST.exists():
        if json.loads(scheduler.checked(REQUEST).read_text(encoding="utf-8")) != request:
            raise FileExistsError("existing lower-bound review deployment request differs")
    else:
        scheduler.save(REQUEST, request)
    return {"manifest": manifest, "deployment_request": scheduler.record(REQUEST)}


def verify_manifest(digest):
    frozen = scheduler.record(MANIFEST)
    if frozen["sha256"] != digest or json.loads(scheduler.checked(MANIFEST).read_text(encoding="utf-8")) != manifest_contents():
        raise ValueError("the lower-bound review execution manifest or a pinned prerequisite differs")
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
    for chunks in range(1, min(40, job_cap - 4) + 1):
        cells = math.ceil(TARGET_COUNT / chunks)
        for cpus in range(1, min(32, cells) + 1):
            slots = sum(min(free // cpus, memory // (cpus * 2048)) for free, memory in nodes.values())
            concurrency = min(chunks, slots, max(0, (cpu_cap - busy_cpus) // cpus))
            if concurrency:
                waves = math.ceil(chunks / concurrency) * math.ceil(cells / cpus)
                candidates.append((waves, chunks * cpus, chunks, cpus, concurrency))
    if not candidates:
        raise ValueError("no idle compute-node capacity or submission headroom")
    waves, _, chunks, cpus, concurrency = min(candidates)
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
            "planning_basis": "Measured local pilot extrapolated using the planned worker waves. Queue time and variation by case are separate.",
            "allocation_node_hours_upper": (chunks * wall_minutes + sum(request[2] for request in serial.values())) / 60}


def submit(digest, partition, pilot_seconds):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission requires the authorized BSCC project root")
    executable = Path(sys.executable).resolve()
    if executable != (ROOT / ".conda-env/bin/python").resolve() or not executable.is_relative_to(ROOT / ".conda-env"):
        raise ValueError("submission requires the project-local Python interpreter")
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
                         f"--job-name=v6-lb-review-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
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
    parser.add_argument("digest", nargs="?")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stage-manifest", action="store_true")
    mode.add_argument("--verify-only", action="store_true")
    mode.add_argument("--plan-only", action="store_true")
    parser.add_argument("--partition", default="v6_384")
    parser.add_argument("--pilot-seconds", type=float)
    args = parser.parse_args()
    if args.stage_manifest:
        if ROOT == REMOTE:
            parser.error("create the execution manifest in the local checkout")
        print(json.dumps(stage_manifest()), flush=True)
        return
    if not args.digest or not re.fullmatch(r"[a-f0-9]{64}", args.digest):
        parser.error("supply the verified execution manifest SHA-256")
    if args.verify_only:
        print(json.dumps(verify_manifest(args.digest)), flush=True)
        return
    if args.pilot_seconds is None or not math.isfinite(args.pilot_seconds) or args.pilot_seconds <= 0:
        parser.error("supply a measured positive --pilot-seconds")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition):
        parser.error("invalid partition")
    if args.plan_only:
        verify_manifest(args.digest)
        print(json.dumps(capacity(args.partition, args.pilot_seconds)), flush=True)
        return
    submit(args.digest, args.partition, args.pilot_seconds)


if __name__ == "__main__":
    main()
