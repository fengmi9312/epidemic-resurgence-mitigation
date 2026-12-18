"""Held Slurm graph and immutable inputs for the equal-setting closure grids."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


REMOTE = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
ROOT = Path(os.environ.get("FIRST_OPT_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
VERSION = "v2_equal_settings"
LOG = ROOT / "logs/first_opt_dynamics" / VERSION
OUTPUT = ROOT / "outputs/first_opt_dynamics" / VERSION
RUNTIME = LOG / "runtime"
CONFIG = ROOT / "config/experiments/first_opt_dynamics_v2_equal_settings.json"
MANIFEST = RUNTIME / "execution_manifest.json"
STAGES = ("preflight", "fixed", "fixed-validation", "continuation", "continuation-validation", "aggregate", "aggregate-validation")
COMPUTE = ("fixed", "continuation")


def now():
    return datetime.now(timezone.utc).isoformat()


def command(*arguments, timeout=35):
    result = subprocess.run(arguments, capture_output=True, text=True, timeout=timeout)
    if result.returncode:
        raise RuntimeError(f"{arguments[0]} exited {result.returncode}: {result.stderr.strip()}")
    return result.stdout.strip()


def checked(path):
    path = Path(path)
    resolved = Path(command("realpath", "-m", "--", str(path), timeout=8)) if ROOT == REMOTE else path.resolve()
    if path != resolved or not resolved.is_relative_to(ROOT):
        raise ValueError(f"unexpected project path: {path}")
    return resolved


def directory(path):
    path = checked(path)
    if not path.is_dir():
        directory(path.parent)
        checked(path).mkdir(exist_ok=True)
    return path


def record(path):
    path = checked(path)
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": digest}


def save(path, data):
    directory(path.parent)
    with checked(path).open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())


def verify_manifest(expected_sha):
    manifest = json.loads(checked(MANIFEST).read_text(encoding="utf-8"))
    if record(MANIFEST)["sha256"] != expected_sha or manifest["version"] != VERSION:
        raise ValueError("the frozen execution manifest differs")
    for expected in manifest["files"] + manifest["inputs"]:
        if record(ROOT / expected["path"]) != expected:
            raise ValueError(f"frozen runtime or input differs: {expected['path']}")
    from experiments.first_opt_dynamics.configuration import code_sha256, load_settings, runtime_versions

    settings = load_settings(CONFIG)
    if (settings.version, settings.closure_resource_basis, settings.expected_cell_count) != (VERSION, "equal_settings", 20402):
        raise ValueError("wrong equal-setting scientific configuration")
    if settings.output_root != checked(OUTPUT) or settings.log_root != checked(LOG):
        raise ValueError("wrong equal-setting artifact owner")
    return {"manifest_sha256": expected_sha, "config_sha256": record(CONFIG)["sha256"],
            "code_sha256": code_sha256(CONFIG), "versions": runtime_versions(), "expected_cells": settings.expected_cell_count}


def capacity(pilot_seconds, *, workload_cells=20402, serial_stages=5, minimum_minutes=35):
    partition = "v6_384"
    if not any(row.split("|")[1] == "up" for row in command("sinfo", "-h", "-p", partition, "-o", "%P|%a").splitlines()):
        raise ValueError("the expected compute partition is unavailable")
    rows = [row.split("|") for row in command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077",
            "format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs").splitlines()]
    eligible = [row for row in rows if len(row) == 6 and row[2] == "t6s009077" and row[3] in ("", partition)]
    account, cpu_cap, job_cap = [(row[1], int(row[4]), int(row[5])) for row in sorted(eligible, key=lambda row: not row[3])][0]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", account):
        raise ValueError("invalid scheduler association")
    if command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i"):
        raise ValueError("the user queue changed after the fresh-owner deployment")
    raw = command("sinfo", "-h", "-N", "-p", partition, "-t", "mix,idle", "-o", "%N|%C|%m")
    available = {}
    for row in raw.splitlines():
        name, state, memory = row.split("|")
        if int(memory) >= 131072:
            available[name] = int(state.split("/")[1])
    candidates = []
    for cpus in (16, 24, 32, 40, 48, 56, 64, 72, 80, 88, 96):
        chunks = min((job_cap - serial_stages) // 2, cpu_cap // cpus, sum(free // cpus for free in available.values()))
        if chunks > 0:
            candidates.append((cpus * chunks, chunks, cpus))
    if not candidates:
        raise ValueError("no available CPU and job capacity for both arrays")
    compute_cpus, chunks, cpus = max(candidates)
    estimated_worker_hours = workload_cells * pilot_seconds / 3600
    ideal_minutes = 60 * estimated_worker_hours / compute_cpus
    wall_minutes = min(120, max(minimum_minutes, int(5 * ideal_minutes + 15)))
    return {"partition": partition, "account": account, "cpu_cap": cpu_cap, "job_cap": job_cap,
            "idle_cores_observed": sum(available.values()), "cpu_per_chunk": cpus, "chunks": chunks,
            "concurrent_compute_cpus": compute_cpus, "wall_minutes": wall_minutes,
            "planning_pilot_continuation_seconds_per_cell": pilot_seconds, "planning_worker_hours": estimated_worker_hours,
            "planning_ideal_continuation_minutes": ideal_minutes, "planning_basis": "pilot extrapolation, excludes scheduler queue and workload variation"}


def stream_path(job, extension, index=None, *, log_root=LOG):
    value = job[extension].replace("%j", job["id"]).replace("%A", job["id"]).replace("%a", str(index))
    if Path(value).parent != log_root / "slurm":
        raise ValueError("invalid Slurm stream owner")
    return checked(Path(value))


def physical(jobs):
    return {f"{job['id']}_{i}" if i is not None else job["id"]: (job, i)
            for job in jobs for i in (range(job["count"]) if job["count"] else (None,))}


def verify_accepted(jobs, resources, *, log_root=LOG):
    queue = command("squeue", "-h", "-r", "-j", ",".join(job["id"] for job in jobs), "-o", "%i|%T")
    actual = dict(line.split("|") for line in queue.splitlines())
    if actual != dict.fromkeys(physical(jobs), "PENDING"):
        raise ValueError("incomplete held scheduler graph")
    evidence = {}
    for job in jobs:
        raw = command("scontrol", "show", "job", job["id"], "-o")
        values = dict(re.findall(r"(\b\w+)=(\S+)", raw))
        expected = {"JobId": job["id"], "WorkDir": str(ROOT), "Partition": resources["partition"],
                    "Account": resources["account"], "JobState": "PENDING", "NumCPUs": str(job["cpus"]), "NumTasks": "1"}
        if any(values.get(key) != value for key, value in expected.items()) or values.get("NumNodes") not in ("1", "1-1"):
            raise ValueError(f"invalid accepted allocation for {job['stage']}")
        memory = re.fullmatch(r"(\d+)([MG])", values["MinMemoryNode"])
        hours, minutes, seconds = map(int, values["TimeLimit"].split(":"))
        if not memory or int(memory[1]) * (1024 if memory[2] == "G" else 1) != job["memory_gib"] * 1024 or 60 * hours + minutes + seconds / 60 != job["wall_minutes"]:
            raise ValueError("accepted memory or time differs")
        if job["count"] and values.get("ArrayTaskId", "").split("%", 1)[0] != f"0-{job['count'] - 1}":
            raise ValueError("accepted array range differs")
        if job["dependency"] is None:
            if values.get("Reason") != "JobHeldUser":
                raise ValueError("preflight is not held")
        elif not re.fullmatch(rf"afterok:{job['dependency']}(?:_\*)?(?:\(unfulfilled\))?", values.get("Dependency", "")):
            raise ValueError("accepted afterok edge differs")
        for key, name in (("StdOut", "stdout"), ("StdErr", "stderr")):
            if values.get(key) not in (job[name], str(stream_path(job, name, 0, log_root=log_root)), str(stream_path(job, name, 4294967294, log_root=log_root))):
                raise ValueError("accepted stream path differs")
            if any(stream_path(job, name, i, log_root=log_root).exists() for i in (range(job["count"]) if job["count"] else (None,))):
                raise ValueError("fresh scheduler stream already exists")
        evidence[job["stage"]] = raw
    return {"queue": queue, "details": evidence}


def submit(digest, pilot_seconds):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("submission requires the authorized project root")
    manifest = verify_manifest(digest)
    resources = capacity(pilot_seconds)
    directory(OUTPUT)
    directory(LOG / "slurm")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_{os.getpid()}"
    owner = directory(LOG / "submissions")
    save(LOG / "submission_claim.json", {"manifest": manifest, "owner": stamp, "created_utc": now()})
    jobs = []
    try:
        for stage in STAGES:
            count = resources["chunks"] if stage in COMPUTE else 0
            cpus = resources["cpu_per_chunk"] if count else (32 if stage.endswith("validation") else 4)
            memory = max(24, cpus) if count else (48 if stage != "preflight" else 8)
            minutes = resources["wall_minutes"] if count else (45 if stage != "preflight" else 10)
            dep = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(checked(Path(f"{prefix}{extension}"))) for extension in (".out", ".err"))
            argv = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}",
                    "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                    f"--job-name=closure-eq-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            argv += [f"--dependency=afterok:{dep}", "--kill-on-invalid-dep=yes"] if dep else ["--hold"]
            if count:
                argv.append(f"--array=0-{count - 1}%{count}")
            job_id = command(*argv, str(checked(RUNTIME / "experiments/closure_equal_settings/job.sbatch")), stage, str(resources["chunks"]), digest).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous sbatch response")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dep, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        evidence = verify_accepted(jobs, resources)
        contents = {"manifest": manifest, "resources": resources, "jobs": jobs}
        accepted = owner / f"submission_{stamp}_accepted.json"
        save(accepted, {"status": "accepted_held", **contents, "evidence": evidence})
        command("scontrol", "release", jobs[0]["id"])
        released = owner / f"submission_{stamp}_released.json"
        save(released, {"status": "released", **contents, "accepted_receipt": record(accepted), "released_utc": now()})
        print(json.dumps({"receipt": record(released), **contents}), flush=True)
    except Exception as error:
        save(owner / f"submission_{stamp}_failure.json", {"status": "failed_or_ambiguous", "jobs": jobs,
             "resources": resources, "manifest": manifest, "error": str(error)})
        raise


def worker(stage, chunks, digest):
    if ROOT != REMOTE or Path.cwd() != REMOTE:
        raise ValueError("job is outside the authorized project root")
    if stage == "preflight":
        print(json.dumps(verify_manifest(digest)), flush=True)
        return 0
    workers = os.environ["SLURM_CPUS_PER_TASK"]
    base = ["--config", str(checked(CONFIG))]
    if stage in COMPUTE:
        from experiments.first_opt_dynamics.run import main

        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        array_id = int(os.environ["SLURM_ARRAY_JOB_ID"])
        receipt = checked(LOG / "receipts" / f"{stage}_{array_id}_{index}.json")
        return main([*base, "--stage", stage, "--workers", workers, "--block-size", "1" if stage == "continuation" else "4",
                     "--chunk-index", str(index), "--chunk-count", str(chunks), "--receipt", str(receipt)])
    if stage == "aggregate":
        from experiments.first_opt_dynamics.aggregate import main

        return main(base)
    from experiments.first_opt_dynamics.validation import main

    return main([*base, "--stage", stage.removesuffix("-validation"), "--workers", workers])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="action", required=True)
    submit_parser = subparsers.add_parser("submit")
    submit_parser.add_argument("digest")
    submit_parser.add_argument("pilot_seconds", type=float)
    worker_parser = subparsers.add_parser("worker")
    worker_parser.add_argument("stage", choices=STAGES)
    worker_parser.add_argument("chunks", type=int)
    worker_parser.add_argument("digest")
    args = parser.parse_args()
    if args.action == "worker":
        return worker(args.stage, args.chunks, args.digest)
    submit(args.digest, args.pilot_seconds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
