"""Freeze and submit the held v6 susceptible lower-bound ensemble."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys

from experiments.closure_equal_settings import workflow as scheduler
from experiments import free_screening_susceptible_ensemble

if hasattr(free_screening_susceptible_ensemble, "__path__"):
    from experiments.free_screening_susceptible_ensemble.free_screening_susceptible_submit import CASES, SAMPLES, STAGES, capacity
else:
    from experiments.free_screening_susceptible_submit import CASES, SAMPLES, STAGES, capacity


ROOT = scheduler.ROOT
OWNER = Path("free_screening_susceptible_ensemble/lower_bound_v1")
LOG = ROOT / "logs" / OWNER
OUTPUT = ROOT / "outputs" / OWNER
RUNTIME = LOG / "runtime"
MANIFEST = LOG / "execution_manifest.json"
REFERENCE = LOG / "reference_bounds.json"
REQUEST = LOG / "deployment_request.json"
BASE_MANIFEST = LOG.parent / "v1/execution_manifest_runtime.json"
SCRIPT = RUNTIME / "free_screening_susceptible_lower_bound.sbatch"
RUNTIME_NAMES = ("free_screening_susceptible_lower_bound.py", SCRIPT.name, Path(__file__).name)


def manifest_contents():
    baseline = json.loads(scheduler.checked(BASE_MANIFEST).read_text(encoding="utf-8"))
    pins = sorted([*baseline["files"], *baseline["inputs"], scheduler.record(BASE_MANIFEST)], key=lambda item: item["path"])
    if (len({item["path"] for item in pins}) != len(pins)
            or any(scheduler.record(ROOT / item["path"]) != item for item in pins)):
        raise ValueError("the original frozen v6 runtime or scientific inputs differ")
    return {
        "schema_version": 1,
        "owner": OWNER.as_posix(),
        "cases": CASES,
        "samples": SAMPLES,
        "runtime_files": [scheduler.record(RUNTIME / name) for name in sorted(RUNTIME_NAMES)],
        "reference_bounds": scheduler.record(REFERENCE),
        "baseline_files": pins,
    }


def stage_manifest():
    reference = json.loads(scheduler.checked(REFERENCE).read_text(encoding="utf-8"))
    if reference.get("status") != "complete" or len(reference["cases"]) != CASES:
        raise ValueError("expected twenty verified reference bounds")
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
    request = {
        "schema_version": 2,
        "scope": "free_screening_susceptible_lower_bound_v1",
        "files": [*contents["runtime_files"], contents["reference_bounds"], manifest],
    }
    if REQUEST.exists():
        if json.loads(scheduler.checked(REQUEST).read_text(encoding="utf-8")) != request:
            raise FileExistsError("existing lower-bound deployment request differs")
    else:
        scheduler.save(REQUEST, request)
    return {"manifest": manifest, "deployment_request": scheduler.record(REQUEST)}


def verify_manifest(digest):
    frozen = scheduler.record(MANIFEST)
    if frozen["sha256"] != digest or json.loads(MANIFEST.read_text(encoding="utf-8")) != manifest_contents():
        raise ValueError("lower-bound manifest or one of its pinned inputs differs")
    return frozen


def submit(digest, partition, pilot_seconds):
    if ROOT != scheduler.REMOTE or Path.cwd() != ROOT:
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
            count = CASES if stage == "compute" else 0
            compute_request = (resources["cpu_per_chunk"], resources["compute_memory_gib"], resources["wall_minutes"])
            cpus, memory, minutes = compute_request if count else resources["serial_requests"][stage]
            dependency = jobs[-1]["id"] if jobs else None
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if count else f"{stage}_%j")
            stdout, stderr = (str(scheduler.checked(Path(f"{prefix}{ext}"))) for ext in (".out", ".err"))
            arguments = ["sbatch", "--parsable", f"--partition={partition}", f"--account={resources['account']}",
                         "--nodes=1", "--ntasks=1", "--no-requeue", f"--cpus-per-task={cpus}", f"--mem={memory}G",
                         f"--time={minutes}", f"--job-name=v6-susceptible-lb-{stage}", f"--chdir={ROOT}",
                         f"--output={stdout}", f"--error={stderr}"]
            arguments += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"] if dependency else ["--hold"]
            if count:
                arguments.append(f"--array=0-{count - 1}%{resources['concurrency']}")
            worker_stage = "validate" if stage == "validate-aggregate" else stage
            job_id = scheduler.command(*arguments, str(scheduler.checked(SCRIPT)), worker_stage, digest).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous scheduler job ID")
            jobs.append({"id": job_id, "stage": stage, "count": count, "dependency": dependency, "cpus": cpus,
                         "memory_gib": memory, "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        evidence = scheduler.verify_accepted(jobs, resources, log_root=LOG)
        details = {stage: dict(re.findall(r"(\b\w+)=(\S+)", raw)) for stage, raw in evidence["details"].items()}
        if any(fields.get("Command") != str(SCRIPT) or fields.get("Requeue") != "0" for fields in details.values()):
            raise ValueError("accepted scheduler execution identity differs")
        compute = details["compute"]
        throttle = compute.get("ArrayTaskId", "").partition("%")[2] or compute.get("ArrayTaskThrottle", "")
        if throttle != str(resources["concurrency"]) and (throttle or resources["concurrency"] < CASES):
            raise ValueError("accepted array concurrency differs")
        facts = {"manifest": manifest, "resources": resources, "jobs": jobs}
        accepted = LOG / "submissions" / f"submission_{stamp}_accepted.json"
        scheduler.save(accepted, {"status": "accepted_held", **facts, "evidence": evidence})
        scheduler.command("scontrol", "release", jobs[0]["id"])
        released = LOG / "submissions" / f"submission_{stamp}_released.json"
        scheduler.save(released, {"status": "released", **facts, "accepted_receipt": scheduler.record(accepted),
                                  "released_utc": scheduler.now()})
        print(json.dumps({"receipt": scheduler.record(released), **facts}), flush=True)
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
    modes.add_argument("--plan-only", action="store_true")
    parser.add_argument("--partition", default="v6_384")
    parser.add_argument("--pilot-seconds", type=float)
    args = parser.parse_args()
    if args.stage_manifest:
        if ROOT == scheduler.REMOTE:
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
    if args.plan_only:
        verify_manifest(args.digest)
        print(json.dumps(capacity(args.partition, args.pilot_seconds)), flush=True)
        return
    submit(args.digest, args.partition, args.pilot_seconds)


if __name__ == "__main__":
    main()
