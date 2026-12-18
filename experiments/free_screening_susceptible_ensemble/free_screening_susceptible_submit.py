"""Freeze the v6 susceptible ensemble runtime and submit its held BSCC graph."""

from __future__ import annotations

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
OWNER = Path("free_screening_susceptible_ensemble/v1")
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
RUNTIME = LOG / "runtime"
MANIFEST = LOG / "execution_manifest_runtime.json"
CONFIG = Path("config/experiments/free_screening_dynamics_v6.json")
PACKAGE = Path("experiments/free_screening_susceptible_ensemble")
RUNNER = "free_screening_susceptible_ensemble.py"
SCRIPT_NAME = "free_screening_susceptible_ensemble.sbatch"
STAGES = ("preflight", "compute", "validate-cells", "aggregate", "validate-aggregate")
CASES = 20
SAMPLES = 1000


def runtime_files(root):
    code = [*(root / "src").rglob("*.py"), *(root / "experiments/free_screening_dynamics").glob("*.py")]
    code += [root / "experiments" / name for name in (
        "__init__.py", "screening_profiles.py", "closure_equal_settings/workflow.py",
        "second_wave_dynamics/__init__.py", "second_wave_dynamics/configuration.py")]
    # The accepted v1 snapshot predates the package layout and retains its path inventory.
    legacy = root != ROOT and (root / "experiments" / RUNNER).is_file()
    entry_root = root / "experiments" if legacy else root / PACKAGE
    entries = (RUNNER, Path(__file__).name, SCRIPT_NAME)
    if not legacy:
        entries += ("__init__.py",)
    code.extend(entry_root / name for name in entries)
    config = json.loads(scheduler.checked(root / CONFIG).read_text(encoding="utf-8"))
    return sorted({*code, root / CONFIG}), sorted({root / value for value in config["inputs"].values()})


def manifest_contents():
    code, inputs = runtime_files(RUNTIME)
    return {
        "version": "v1", "cases": CASES, "samples": SAMPLES,
        "files": [scheduler.record(path) for path in code],
        "inputs": [scheduler.record(path) for path in inputs],
    }


def stage_manifest():
    if MANIFEST.exists():
        return verify_manifest(scheduler.record(MANIFEST)["sha256"])
    if (RUNTIME / "experiments" / RUNNER).exists():
        raise FileExistsError("the historical runtime requires its original execution manifest")
    code, inputs = runtime_files(ROOT)
    for source in (*code, *inputs):
        target = scheduler.checked(RUNTIME / source.relative_to(ROOT))
        data = scheduler.checked(source).read_bytes()
        if target.exists():
            if target.read_bytes() != data:
                raise ValueError(f"frozen ensemble runtime differs: {source.relative_to(ROOT)}")
        else:
            scheduler.directory(target.parent)
            with target.open("xb") as stream:
                stream.write(data)
    contents = manifest_contents()
    if MANIFEST.exists():
        if json.loads(scheduler.checked(MANIFEST).read_text(encoding="utf-8")) != contents:
            raise ValueError("existing execution manifest differs")
    else:
        scheduler.save(MANIFEST, contents)
    return scheduler.record(MANIFEST)


def verify_manifest(expected_sha):
    frozen = scheduler.record(MANIFEST)
    if frozen["sha256"] != expected_sha:
        raise ValueError("deployed execution manifest differs from the verified digest")
    if json.loads(MANIFEST.read_text(encoding="utf-8")) != manifest_contents():
        raise ValueError("deployed v6 code or scientific inputs differ from the frozen manifest")
    return frozen


def capacity(partition, pilot_seconds):
    if not any(state == "up" for _, state in (line.split("|") for line in
               scheduler.command("sinfo", "-h", "-p", partition, "-o", "%P|%a").splitlines())):
        raise ValueError("requested BSCC partition is unavailable")
    rows = [line.rstrip("|").split("|") for line in scheduler.command(
        "sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077",
        "format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs").splitlines()]
    eligible = [row for row in rows if len(row) == 6 and row[0] == "bscc-t6" and row[2] == "t6s009077" and row[3] in ("", partition)]
    limits = [row for row in eligible if row[3] == partition] or eligible
    if len(limits) != 1:
        raise ValueError("expected one direct scheduler association for the requested partition")
    _, account, _, _, tres, max_submit = limits[0]
    cpu_field = dict(field.split("=", 1) for field in tres.split(",") if "=" in field).get("cpu", "")
    if not cpu_field.isdecimal() or not max_submit.isdecimal():
        raise ValueError("scheduler association lacks finite CPU and submission limits")
    cpu_cap, job_cap = int(cpu_field), int(max_submit)
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", account) or job_cap < CASES + 4:
        raise ValueError("scheduler association cannot accept the complete held chain")
    if scheduler.command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i"):
        raise ValueError("the owner queue changed after verified deployment")
    busy_cpus = sum(int(value) for value in scheduler.command(
        "squeue", "-h", "-r", "-A", account, "-t", "RUNNING,COMPLETING", "-o", "%C").splitlines())

    partition_info = scheduler.command("scontrol", "show", "partition", partition, "-o")
    partition_fields = dict(re.findall(r"(\b\w+)=(\S+)", partition_info))
    if partition_fields.get("State") != "UP":
        raise ValueError("requested partition is not UP")
    max_mem_per_cpu = partition_fields.get("MaxMemPerCPU", "UNLIMITED")
    max_time = partition_fields["MaxTime"]

    raw = scheduler.command("sinfo", "-h", "-N", "-p", partition, "-t", "mix,idle", "-o", "%N|%C|%m")
    available = {}
    for line in raw.splitlines():
        name, cpu_fields, memory_mib = line.split("|")
        available[name] = (int(cpu_fields.split("/")[1]), int(memory_mib))
    candidates = []
    for cpus in (16, 24, 32, 40, 48, 56, 64, 72, 80, 88, 96):
        memory_gib = max(32, 2 * cpus)
        slots = sum(idle // cpus for idle, memory in available.values() if memory >= memory_gib * 1024)
        concurrent = min(CASES, cpu_cap // cpus, slots)
        concurrent = min(concurrent, max(0, (cpu_cap - busy_cpus) // cpus))
        if concurrent and (max_mem_per_cpu == "UNLIMITED" or memory_gib * 1024 <= int(max_mem_per_cpu) * cpus):
            candidates.append((cpus * concurrent, concurrent, cpus, memory_gib))
    if not candidates:
        raise ValueError("no compute-node capacity for a feasible ensemble allocation")
    allocated, concurrent, cpus, memory_gib = max(candidates)
    worker_hours = CASES * SAMPLES * pilot_seconds / 3600
    serial = {"preflight": (4, 16, 30), "validate-cells": (min(cpus, 32), 64, 90),
              "aggregate": (4, 16, 30), "validate-aggregate": (8, 24, 60)}
    wall_minutes = max(45, min(720, math.ceil(15 + 4 * SAMPLES * pilot_seconds / (60 * cpus))))
    requests = [(cpus, memory_gib, wall_minutes), *serial.values()]
    if max_mem_per_cpu != "UNLIMITED" and any(mem * 1024 > int(max_mem_per_cpu) * cores for cores, mem, _ in requests):
        raise ValueError("a serial stage exceeds the partition memory per CPU limit")
    if max_time != "UNLIMITED":
        match = re.fullmatch(r"(?:(\d+)-)?(\d+):(\d+):(\d+)", max_time)
        if not match:
            raise ValueError("could not verify the partition wall time limit")
        days, hours, minutes, seconds = (int(value or 0) for value in match.groups())
        if max(request[2] for request in requests) * 60 > 86400 * days + 3600 * hours + 60 * minutes + seconds:
            raise ValueError("a stage exceeds the partition wall time limit")
    return {
        "partition": partition, "account": account, "cpu_cap": cpu_cap, "job_cap": job_cap,
        "idle_cores_observed": sum(idle for idle, _ in available.values()), "account_running_cpus": busy_cpus,
        "partition_details": partition_info, "association_snapshot": limits[0],
        "cpu_per_chunk": cpus, "concurrency": concurrent, "compute_memory_gib": memory_gib,
        "wall_minutes": wall_minutes, "serial_requests": serial, "max_simultaneous_nodes": concurrent,
        "concurrent_compute_cpus": allocated, "physical_tasks": CASES + 4,
        "planning_pilot_seconds_per_sample": pilot_seconds, "planning_worker_hours": worker_hours,
        "planning_ideal_compute_minutes": 60 * worker_hours / allocated,
        "planning_basis": "Measured local pilot extrapolation. Compute ceiling includes a fourfold planning factor and excludes queue time.",
        "allocation_node_hours_upper": (CASES * wall_minutes + sum(request[2] for request in serial.values())) / 60,
        "result_rows": CASES * SAMPLES,
    }


def submit(digest, partition, pilot_seconds):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission requires the authorized BSCC project root")
    manifest = verify_manifest(digest)
    code, _ = runtime_files(RUNTIME)
    script, = (path for path in code if path.name == SCRIPT_NAME)
    resources = capacity(partition, pilot_seconds)
    for path in (OUTPUT, LOG / "slurm", LOG / "submissions", LOG / "scratch"):
        scheduler.directory(path)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{os.getpid()}"
    scheduler.save(LOG / "submission_claim.json", {"manifest": manifest, "owner": stamp, "created_utc": scheduler.now()})
    jobs = []
    try:
        for stage in STAGES:
            count = CASES if stage == "compute" else 0
            cpus, memory, minutes = (resources["cpu_per_chunk"], resources["compute_memory_gib"], resources["wall_minutes"]) if count else resources["serial_requests"][stage]
            dependency = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(scheduler.checked(Path(f"{prefix}{ext}"))) for ext in (".out", ".err"))
            arguments = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}",
                         "--nodes=1", "--ntasks=1", "--no-requeue", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                         f"--job-name=v6-susceptible-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            arguments += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"] if dependency else ["--hold"]
            if count:
                arguments.append(f"--array=0-{count - 1}%{resources['concurrency']}")
            worker_stage = "validate" if stage == "validate-aggregate" else stage
            job_id = scheduler.command(*arguments, str(scheduler.checked(script)), worker_stage, digest).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous scheduler job ID")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dependency, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        evidence = scheduler.verify_accepted(jobs, resources, log_root=LOG)
        detail = {stage: dict(re.findall(r"(\b\w+)=(\S+)", raw)) for stage, raw in evidence["details"].items()}
        if any(fields.get("Command") != str(script) or fields.get("Requeue") != "0" for fields in detail.values()):
            raise ValueError("accepted scheduler execution identity differs")
        compute = detail["compute"]
        requested_concurrency = str(resources["concurrency"])
        throttle = compute.get("ArrayTaskId", "").partition("%")[2] or compute.get("ArrayTaskThrottle", "")
        if throttle != requested_concurrency and (throttle or resources["concurrency"] < CASES):
            raise ValueError("accepted array concurrency differs")
        details = {"manifest": manifest, "resources": resources, "jobs": jobs}
        accepted = LOG / "submissions" / f"submission_{stamp}_accepted.json"
        scheduler.save(accepted, {"status": "accepted_held", **details, "evidence": evidence})
        scheduler.command("scontrol", "release", jobs[0]["id"])
        released = LOG / "submissions" / f"submission_{stamp}_released.json"
        scheduler.save(released, {"status": "released", **details, "accepted_receipt": scheduler.record(accepted),
                                  "released_utc": scheduler.now()})
        print(json.dumps({"receipt": scheduler.record(released), **details}), flush=True)
    except Exception as error:
        scheduler.save(LOG / "submissions" / f"submission_{stamp}_failure.json",
                       {"status": "failed_or_ambiguous", "manifest": manifest, "jobs": jobs, "resources": resources,
                        "error": str(error)})
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("digest", nargs="?")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--stage-manifest", action="store_true")
    modes.add_argument("--verify-only", action="store_true")
    parser.add_argument("--partition", default="v6_384")
    parser.add_argument("--pilot-seconds", type=float)
    args = parser.parse_args()
    if args.stage_manifest:
        if ROOT == REMOTE:
            parser.error("create the execution manifest in the local checkout")
        print(json.dumps(stage_manifest()), flush=True)
        return
    if not args.digest or not re.fullmatch(r"[a-f0-9]{64}", args.digest):
        parser.error("supply the verified manifest SHA-256")
    if args.verify_only:
        print(json.dumps(verify_manifest(args.digest)), flush=True)
        return
    if args.pilot_seconds is None or not math.isfinite(args.pilot_seconds) or args.pilot_seconds <= 0:
        parser.error("provide a measured positive per-sample --pilot-seconds")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition):
        parser.error("invalid partition")
    submit(args.digest, args.partition, args.pilot_seconds)


if __name__ == "__main__":
    main()
