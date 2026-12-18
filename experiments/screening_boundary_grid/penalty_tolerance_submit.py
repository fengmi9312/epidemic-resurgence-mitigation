"""Hold, verify and release the v6 penalty tolerance Slurm graph."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil

from .full_space_submit import capacity, command
from .penalty_tolerances import LOG, MANIFEST, MODULE, OUTPUT, REMOTE, ROOT, checked, now, publish_json, record, verify_manifest


STAGES = ("preflight", "compute", "validate", "aggregate", "validate-aggregate")


def _verify(jobs, resources):
    ids = ",".join(job["id"] for job in jobs)
    queue = command("squeue", "-h", "-r", "-j", ids, "-o", "%i|%T|%R|%C")
    checks = [line.split("|") for line in queue.splitlines()]
    expected = {job["id"] for job in jobs if job["stage"] != "compute"}
    expected.update(f"{jobs[1]['id']}_{index}" for index in range(resources["chunks"]))
    if len(checks) != len(expected) or {row[0] for row in checks} != expected or any(row[1] != "PENDING" for row in checks):
        raise ValueError("scheduler did not accept the complete held graph")
    details = {}
    for job in jobs:
        summary = command("scontrol", "show", "job", job["id"], "-o")
        tokens = dict(re.findall(r"(\b\w+)=([^\s]+)", summary))
        if any(tokens.get(key) != expected for key, expected in {
            "JobId": job["id"], "WorkDir": str(ROOT), "Partition": resources["partition"], "Account": resources["account"],
            "NumTasks": "1",
        }.items()) or tokens.get("NumNodes") not in ("1", "1-1") or int(tokens["NumCPUs"]) < job["cpus"]:
            raise ValueError("scheduler accepted a different task shape, project directory or account")
        memory = re.fullmatch(r"(\d+)([MG])", tokens["MinMemoryNode"])
        hours, minutes, seconds = (int(n) for n in tokens["TimeLimit"].split(":"))
        if memory is None or int(memory[1]) * (1024 if memory[2] == "G" else 1) < 1024 * job["memory_gib"]:
            raise ValueError("scheduler accepted insufficient memory")
        if 3600 * hours + 60 * minutes + seconds != job["wall_minutes"] * 60:
            raise ValueError("scheduler accepted a different wall limit")
        for key, stream in (("StdOut", "stdout"), ("StdErr", "stderr")):
            path = tokens[key]
            template = job[stream]
            expanded = template.replace("%j", job["id"]).replace("%A", job["id"])
            # The array-parent view can print Slurm's NO_VAL for the task index.
            if path not in (template, expanded.replace("%a", "0"), expanded.replace("%a", "4294967294")) or not Path(path).is_relative_to(LOG / "slurm"):
                raise ValueError("scheduler stream path differs from the validated template")
            checked(path)
        if job["dependency"] is not None and f"afterok:{job['dependency']}" not in tokens.get("Dependency", ""):
            raise ValueError("scheduler dependency differs")
        if job["stage"] == "compute":
            if tokens.get("ArrayTaskId", "").split("%")[0] != f"0-{resources['chunks'] - 1}":
                raise ValueError("scheduler compute array identity differs")
            if int(tokens["NumCPUs"]) * resources["chunks"] + resources["current_user_association_cpus"] > resources["cpu_cap"]:
                raise ValueError("compute array exceeds association CPU capacity")
        details[job["stage"]] = summary
    return queue, details


def main():
    if ROOT != REMOTE:
        raise ValueError("submission requires the authorized remote project")
    os.chdir(checked(ROOT))
    verify_manifest()
    digest = record(MANIFEST)["sha256"]
    resources = capacity()
    resources.update(planning_single_core_equivalent_hours=88.7,
                     planning_wall_hours_ideal=88.7 / (resources["workers"] * resources["chunks"]),
                     planning_basis="Extrapolation of 1300 strict 1%-grid evaluations at each R0 on the local workstation",
                     writable_filesystem_free_bytes=shutil.disk_usage(ROOT).free)
    for folder in (OUTPUT, LOG / "slurm", LOG / "submissions"):
        checked(folder).mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    with checked(LOG / "submission_claim.json").open("x", encoding="utf-8") as stream:
        json.dump({"manifest_sha256": digest, "created_utc": now()}, stream)
    receipt = LOG / "submissions" / f"submission_{stamp}_{os.getpid()}.json"
    jobs = []
    script = checked(ROOT / MODULE / "penalty_tolerance.sbatch")
    try:
        for stage in STAGES:
            cpus, memory, minutes = (resources["workers"], 64, 240) if stage == "compute" else (16, 64, 120) if stage != "preflight" else (2, 8, 20)
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if stage == "compute" else f"{stage}_%j")
            stdout, stderr = (str(checked(Path(str(prefix) + ext))) for ext in (".out", ".err"))
            dependency = jobs[-1]["id"] if jobs else None
            argv = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}",
                    "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}",
                    f"--job-name=sv6tol-{stage}", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}"]
            argv.extend(["--hold"] if dependency is None else [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"])
            if stage == "compute":
                argv.append(f"--array=0-{resources['chunks'] - 1}%{resources['chunks']}")
            job_id = command(*argv, str(script), stage, str(resources["chunks"])).split(";")[0]
            if not job_id.isdecimal():
                raise ValueError("ambiguous sbatch response")
            jobs.append({"stage": stage, "id": job_id, "dependency": dependency, "cpus": cpus, "memory_gib": memory,
                         "wall_minutes": minutes, "stdout": stdout, "stderr": stderr})
        queue, details = _verify(jobs, resources)
        publish_json(receipt, {"status": "accepted_held", "manifest_sha256": digest, "jobs": jobs, "resources": resources,
                               "acceptance_queue": queue, "acceptance_details": details})
        command("scontrol", "release", jobs[0]["id"])
        released = receipt.with_name(receipt.stem + "_released.json")
        publish_json(released, {"status": "released", "manifest_sha256": digest, "jobs": jobs, "resources": resources,
                                "accepted_receipt": record(receipt), "released_utc": now()})
        print(json.dumps({"status": "released", "receipt": record(released), "jobs": jobs, "resources": resources}), flush=True)
    except Exception as error:
        publish_json(receipt.with_name(receipt.stem + "_failure.json"),
                     {"status": "failed_or_ambiguous_no_retry", "error": str(error), "jobs": jobs, "manifest_sha256": digest})
        raise


if __name__ == "__main__":
    main()
