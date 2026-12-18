"""Submit and verify one complete, held full-space screening scan."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import time

from experiments.screening_boundary_grid.full_space import LOG, MANIFEST, OUTPUT, REMOTE, ROOT, checked, publish_json, read_json, record, verify_manifest

STAGES = ("preflight", "compute", "validate", "aggregate", "validate-aggregate")


def command(*argv, timeout=20):
    result = subprocess.run(argv, capture_output=True, text=True, timeout=timeout)
    if result.returncode:
        raise RuntimeError(f"command failed ({result.returncode}): {argv}: {result.stderr}")
    return result.stdout.strip()


def capacity():
    snapshot = command("sinfo", "-h", "-p", "v6_384", "-o", "%P|%a|%c|%m", timeout=45)
    usable = [line.split("|") for line in snapshot.splitlines()]
    usable = [row for row in usable if len(row) == 4 and row[1] == "up" and row[2].isdigit() and row[3].isdigit() and int(row[2]) >= 16 and int(row[3]) >= 65536]
    if not usable:
        raise RuntimeError("no active partition admits this workload")
    chosen = next((row for row in usable if row[0].endswith("*")), usable[0])
    partition, node_cpus = chosen[0].rstrip("*"), int(chosen[2])
    associations = command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs")
    rows = [line.split("|") for line in associations.splitlines()]
    association = next((row for row in rows if len(row) >= 6 and row[3] == partition), next((row for row in rows if len(row) >= 6 and not row[3]), None))
    if association is None or not association[4].isdigit() or not association[5].isdigit():
        raise RuntimeError("current direct CPU/submission limits were not returned")
    account, cpu_cap, job_cap = association[1], int(association[4]), int(association[5])
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", account):
        raise ValueError("unsafe scheduler account")
    queue = command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i")
    running = command("squeue", "-h", "-r", "-u", "t6s009077", "-A", account, "-t", "RUNNING", "-o", "%C")
    current = len(queue.splitlines()) if queue else 0
    used = sum(int(item) for item in running.splitlines())
    workers = min(node_cpus, 96)
    chunks = min(20, (cpu_cap - used) // node_cpus, job_cap - current - 4)
    if chunks < 1:
        raise RuntimeError("no headroom for the complete graph")
    return {"partition": partition, "account": account, "node_cpus": node_cpus, "workers": workers, "chunks": chunks, "cpu_cap": cpu_cap, "job_cap": job_cap, "current_submitted": current, "current_user_association_cpus": used, "partition_raw": snapshot, "associations_raw": associations, "planning_single_core_equivalent_hours": 73.4119, "planning_wall_hours_ideal": 73.4119 / (workers * chunks), "limits_scope": "ordinary direct user-association limits and actual acceptance, not a proof of every inherited cluster policy"}


def verify_jobs(jobs, details, resources):
    for job in jobs:
        text = details[job["stage"]]
        if f"JobId={job['id']}" not in text or f"WorkDir={ROOT}" not in text or f"Partition={resources['partition']}" not in text:
            raise ValueError("scheduler accepted a different job identity or directory")
        if not re.search(r"NumCPUs=\d+\b", text) or f"Account={resources['account']}" not in text:
            raise ValueError("scheduler resources/account differ")
        cpu = int(re.search(r"NumCPUs=(\d+)", text).group(1))
        if cpu < job["cpus"]:
            raise ValueError("accepted CPU allocation is too small")
        if "NumNodes=1" not in text or "NumTasks=1" not in text:
            raise ValueError("accepted node/task shape differs")
        if job["stage"] == "compute" and cpu * resources["chunks"] + resources["current_user_association_cpus"] > resources["cpu_cap"]:
            raise ValueError("accepted compute allocation exceeds direct CPU headroom")
        memory = re.search(r"MinMemoryNode=(\d+)([MG])\b", text)
        if not memory or int(memory.group(1)) * (1024 if memory.group(2) == "G" else 1) < job["memory_gib"] * 1024:
            raise ValueError("accepted node memory is below the request")
        limit = re.search(r"TimeLimit=(\d+):(\d+):(\d+)\b", text)
        if not limit or int(limit.group(1)) * 3600 + int(limit.group(2)) * 60 + int(limit.group(3)) != job["wall_minutes"] * 60:
            raise ValueError("accepted finite wall limit differs")
        for key in ("StdOut", "StdErr"):
            value = re.search(key + r"=(\S+)", text)
            if not value or not value.group(1).startswith(str(LOG / "slurm") + "/"):
                raise ValueError("accepted scheduler log path leaves its owner")
        if job.get("dependency") and f"afterok:{job['dependency']}" not in text:
            raise ValueError("scheduler dependency differs")
        if job["stage"] == "compute" and f"ArrayTaskId=0-{resources['chunks'] - 1}" not in text:
            raise ValueError("compute array is incomplete")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inspect", action="store_true")
    args = parser.parse_args()
    if ROOT != REMOTE:
        raise ValueError("submission is restricted to the authorized remote root")
    checked(ROOT)
    os.chdir(ROOT)
    resources = capacity()
    if args.inspect:
        print(json.dumps(resources), flush=True)
        return
    manifest = verify_manifest(MANIFEST)
    digest = record(MANIFEST)["sha256"]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    for path in (OUTPUT, LOG / "slurm", LOG / "submissions"):
        checked(path).mkdir(parents=True, exist_ok=True)
    claim = checked(LOG / "submission_claim.json")
    with claim.open("x", encoding="utf-8") as stream:
        json.dump({"manifest_sha256": digest, "created_utc": stamp}, stream)
    receipt = LOG / "submissions" / f"submission_{stamp}_{os.getpid()}.json"
    jobs, details = [], {}
    started = time.monotonic()
    try:
        for stage in STAGES:
            cpus, memory, minutes = (resources["workers"], 64, 240) if stage == "compute" else (16, 64, 120) if stage in ("validate", "aggregate", "validate-aggregate") else (2, 8, 20)
            prefix = LOG / "slurm" / (f"{stage}_%A_%a" if stage == "compute" else f"{stage}_%j")
            checked(Path(str(prefix) + ".out")); checked(Path(str(prefix) + ".err"))
            argv = ["sbatch", "--parsable", f"--partition={resources['partition']}", f"--account={resources['account']}", "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={minutes}", f"--job-name=sfull-{stage}", f"--chdir={ROOT}", f"--output={prefix}.out", f"--error={prefix}.err", "--export=ALL"]
            dependency = jobs[-1]["id"] if jobs else None
            if dependency:
                argv += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"]
            else:
                argv += ["--hold"]
            if stage == "compute":
                argv += [f"--array=0-{resources['chunks'] - 1}%{resources['chunks']}"]
            argv += [str(ROOT / "experiments/screening_boundary_grid/full_space.sbatch"), stage, str(MANIFEST), str(resources["chunks"])]
            response = command(*argv)
            job_id = response.split(";")[0]
            if not job_id.isdigit():
                raise ValueError("ambiguous submission response; do not retry")
            jobs.append({"stage": stage, "id": job_id, "dependency": dependency, "cpus": cpus, "memory_gib": memory, "wall_minutes": minutes, "stdout": str(prefix) + ".out", "stderr": str(prefix) + ".err"})
        queue = command("squeue", "-h", "-r", "-j", ",".join(j["id"] for j in jobs), "-o", "%i|%T|%R|%C")
        expected_ids = {j["id"] for j in jobs if j["stage"] != "compute"}
        compute_id = next(j["id"] for j in jobs if j["stage"] == "compute")
        expected_ids.update(compute_id + f"_{i}" for i in range(resources["chunks"]))
        if len(queue.splitlines()) != resources["chunks"] + 4 or {line.split("|")[0] for line in queue.splitlines()} != expected_ids:
            raise ValueError("complete graph was not accepted")
        for job in jobs:
            details[job["stage"]] = command("scontrol", "show", "job", job["id"], "-o")
        verify_jobs(jobs, details, resources)
        publish_json(receipt, {"status": "accepted_held", "manifest_sha256": digest, "resources": resources, "jobs": jobs, "acceptance_queue": queue, "acceptance_details": details, "submission_elapsed_seconds": time.monotonic() - started})
        command("scontrol", "release", jobs[0]["id"])
        released = receipt.with_name(receipt.stem + "_released.json")
        publish_json(released, {"status": "released", "manifest_sha256": digest, "accepted_receipt": record(receipt), "resources": resources, "jobs": jobs, "released_utc": datetime.now(timezone.utc).isoformat()})
        print(json.dumps({"status": "released", "receipt": record(released), "jobs": jobs}), flush=True)
    except Exception as error:
        publish_json(receipt.with_name(receipt.stem + "_failure.json"), {"status": "failed_or_ambiguous_no_retry", "error": str(error), "manifest_sha256": digest, "jobs": jobs, "resources": resources})
        raise


if __name__ == "__main__":
    main()
