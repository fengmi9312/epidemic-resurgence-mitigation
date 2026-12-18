"""Submit only revised validation/aggregation for an immutable completed grid."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
from experiments.joint_vaccination_transition.slurm.submit import checked, command, resources, save_receipt

STAGES = ("validate-cells", "aggregate", "validate-aggregate")


def scheduler_capacity(partition=None):
    snapshot = command("sinfo", "-N", "-h", "-o", "%P|%a|%c|%m")
    candidates = [line.split("|") for line in snapshot.splitlines()]
    candidates = [r for r in candidates if len(r) == 4 and r[1] == "up" and r[2].isdigit() and r[3].isdigit() and int(r[2]) >= 24 and int(r[3]) >= 65536 and (not partition or r[0].rstrip("*") == partition)]
    if not candidates:
        raise RuntimeError("No active partition admits validation resources")
    selected = next((r for r in candidates if r[0].endswith("*")), candidates[0])
    partition = selected[0].rstrip("*")
    associations = command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs")
    rows = [line.split("|") for line in associations.splitlines()]
    rows = [r for r in rows if len(r) >= 6]
    assoc = next((r for r in rows if r[3] == partition), next((r for r in rows if not r[3]), None))
    if assoc is None or not assoc[4].isdigit() or not assoc[5].isdigit() or not re.fullmatch(r"[A-Za-z0-9_.-]+", assoc[1]):
        raise RuntimeError("Cannot establish current account limits")
    submitted = command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i").splitlines()
    running = sum(int(x) for x in command("squeue", "-h", "-r", "-A", assoc[1], "-t", "RUNNING", "-o", "%C").splitlines())
    if len(submitted) + 3 > int(assoc[5]):
        raise RuntimeError("Three-stage validation retry exceeds MaxSubmit")
    if int(assoc[4]) - running < int(selected[2]):
        raise RuntimeError("Insufficient current CPU headroom for validation")
    return {"partition": partition, "account": assoc[1], "cpu_limit": int(assoc[4]), "max_submit": int(assoc[5]), "current_submitted": len(submitted), "current_account_running_cpus": running, "planning_cpus_per_job": int(selected[2]), "partition_snapshot": snapshot, "association_snapshot": associations}


def verify_generation_jobs(receipt, snapshot):
    jobs = receipt.get("jobs", [])
    if receipt.get("status") != "submitted" or [j["stage"] for j in jobs] != ["preflight", "compute", *STAGES]:
        raise ValueError("Original accepted five-stage receipt is required")
    if len({j["id"] for j in jobs}) != 5 or any(not re.fullmatch(r"[0-9]+", j["id"]) for j in jobs):
        raise ValueError("Original job identifiers are invalid")
    if jobs[0].get("depends_on") is not None or any(jobs[i].get("depends_on") != jobs[i - 1]["id"] for i in range(1, 5)):
        raise ValueError("Original dependency chain is inconsistent")
    records = {r[0]: r for line in snapshot.splitlines() if len(r := line.split("|")) >= 3}
    parent = jobs[1]["id"]
    children = {f"{parent}_{i}" for i in range(36)}
    if {key for key in records if re.fullmatch(rf"{parent}_[0-9]+", key)} != children:
        raise RuntimeError("Original compute array is incomplete")
    required = children | {jobs[0]["id"]} | ({parent} if parent in records else set())
    if any(records.get(key, [None, None, None])[1:3] != ["COMPLETED", "0:0"] for key in required):
        raise RuntimeError("Every inherited preflight/compute allocation must be COMPLETED 0:0")
    terminal = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "BOOT_FAIL", "PREEMPTED", "DEADLINE"}
    if any(j["id"] not in records or not records[j["id"]][1] or records[j["id"]][1].split()[0] not in terminal for j in jobs[2:]):
        raise RuntimeError("Original downstream jobs must all be terminal before retry")
    return {"preflight": jobs[0]["id"], "compute": parent}


def verify_acceptance(jobs, snapshot):
    records = {r[0]: r for line in snapshot.splitlines() if len(r := line.split("|")) == 7}
    for job in jobs:
        row = records.get(job["id"])
        if row is None or Path(row[6]).resolve() != ROOT or not row[4].isdigit() or int(row[4]) < job["cpus"]:
            raise RuntimeError("Validation retry acceptance/resource mismatch")
        memory = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGT]?)", row[5])
        mib = float(memory[1]) * {"K": 1 / 1024, "": 1, "M": 1, "G": 1024, "T": 1024**2}[memory[2]] if memory else 0
        if mib < job["memory_gib"] * 1024:
            raise RuntimeError("Validation retry memory allocation is insufficient")
        dependency = job["depends_on"]
        independent = job["stage"] == "validate-cells" and dependency is None and row[3] in ("", "(null)", "None")
        if not independent and (dependency is None or job["stage"] == "validate-cells" or not re.search(rf"(?:^|[,?])afterok:{re.escape(dependency)}(?=[:(,?]|$)", row[3])):
            raise RuntimeError("Validation retry dependency mismatch")
        job["accepted_allocations"] = [{"id": job["id"], "state": row[1], "cpus": int(row[4]), "memory_mib": mib, "dependency": row[3]}]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--validation-revision", required=True, choices=("r1",))
    parser.add_argument("--expected-generation-manifest", required=True)
    parser.add_argument("--expected-validation-revision", required=True)
    parser.add_argument("--partition")
    args = parser.parse_args()
    if any(not re.fullmatch(r"[0-9a-f]{64}", v) for v in (args.expected_generation_manifest, args.expected_validation_revision)) or (args.partition and not re.fullmatch(r"[A-Za-z0-9_.-]+", args.partition)):
        parser.error("Invalid pinned digest or partition")
    if checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or command("id", "-un") != "t6s009077" or Path(sys.executable).resolve() != (ROOT / ".conda-env/bin/python").resolve():
        raise RuntimeError("Use the existing project environment from the authorized root")
    from experiments.joint_vaccination_transition.configuration import load_settings, load_manifest
    from experiments.joint_vaccination_transition.validation_revision import verify_validation_revision, revision_binding
    if not re.fullmatch(r"config/experiments/[A-Za-z0-9_.-]+\.json", args.config):
        parser.error("Configuration must be a repository experiment JSON")
    settings = load_settings(checked(ROOT / args.config))
    revision = args.validation_revision
    logs = checked(settings.log_root / "validation_revisions" / revision)
    claim_path = checked(logs / "submission_claim.json")
    if claim_path.exists():
        raise RuntimeError("Validation retry already claimed; do not submit duplicate jobs")
    manifest = load_manifest(settings)
    verify_validation_revision(settings, manifest, revision)
    binding = revision_binding(settings, revision)
    digest = hashlib.sha256((settings.output_root / "input_manifest.json").read_bytes()).hexdigest()
    if digest != args.expected_generation_manifest or binding["validation_revision_sha256"] != args.expected_validation_revision:
        raise RuntimeError("Deployed validation revision differs from frozen local pins")
    original_claim = json.loads(checked(settings.log_root / "submission_claim.json").read_text())
    original_path = checked(Path(original_claim["receipt"]))
    original = json.loads(original_path.read_text())
    if original.get("manifest_sha256") != digest or original_claim.get("manifest_sha256") != digest or original.get("config") != args.config or original.get("output_root") != settings.output_root.relative_to(ROOT).as_posix() or original.get("log_root") != settings.log_root.relative_to(ROOT).as_posix():
        raise RuntimeError("Original accepted receipt does not match selected generation")
    accounting = command("sacct", "-X", "-n", "-P", "-j", ",".join(j["id"] for j in original["jobs"]), "-o", "JobID,State,ExitCode,ElapsedRaw,AllocCPUS,NNodes,Submit,Start,End")
    inherited = verify_generation_jobs(original, accounting)
    capacity = scheduler_capacity(args.partition)
    script = checked(ROOT / "experiments/joint_vaccination_transition/slurm/validation_retry.sbatch")
    command("bash", "-n", str(script))
    scheduler_logs = checked(logs / "slurm")
    scheduler_logs.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    receipt_path = checked(logs / "submissions" / f"submission_{stamp}_{os.getpid()}.json")
    record = {"status": "submitting", "submitted_at_utc": datetime.now(timezone.utc).isoformat(), "config": args.config, "remote_root": str(ROOT), "manifest_sha256": digest, **binding, "output_root": settings.output_root.relative_to(ROOT).as_posix(), "log_root": settings.log_root.relative_to(ROOT).as_posix(), "generation_submission_receipt": str(original_path), "generation_submission_sha256": hashlib.sha256(original_path.read_bytes()).hexdigest(), "inherited_jobs": inherited, "generation_accounting": accounting, "jobs": [], "scheduler_capacity": capacity, "dependency_graph": "historical preflight/compute success is a verified sacct prerequisite; revised validate-cells -> revised aggregate -> revised validate-aggregate", "estimate": {"basis": "requested scheduler upper bounds; no scientific recomputation", "critical_path_hours_upper_bound": 4, "node_hours_upper_bound": 4, "requested_cpu_hours_limit": 60}, "chunk_count": 36}
    with os.fdopen(os.open(checked(claim_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w", encoding="utf-8") as stream:
        json.dump({"receipt": str(receipt_path), "manifest_sha256": digest, **binding}, stream, indent=2)
    save_receipt(receipt_path, record)
    dependency = None
    try:
        for stage in STAGES:
            cpus, memory, hours = resources(stage, 24, 8)
            stdout, stderr = (checked(scheduler_logs / f"{stage}_%A_serial.{suffix}") for suffix in ("out", "err"))
            exports = f"ALL,JOINT_TRANSITION_STAGE={stage},JOINT_TRANSITION_CONFIG={args.config},JOINT_TRANSITION_WORKERS={cpus},JOINT_TRANSITION_MANIFEST_SHA256={digest},JOINT_TRANSITION_VALIDATION_REVISION={revision},JOINT_TRANSITION_VALIDATION_REVISION_SHA256={binding['validation_revision_sha256']}"
            arguments = ["sbatch", "--parsable", f"--job-name=joint-{settings.output_root.name}-{revision}-{stage}", f"--partition={capacity['partition']}", f"--account={capacity['account']}", "--nodes=1", "--ntasks=1", f"--cpus-per-task={cpus}", f"--mem={memory}G", f"--time={hours:02d}:00:00", f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}", f"--export={exports}"]
            if dependency is not None:
                arguments.extend((f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"))
            identifier = command(*arguments, str(script)).split(";")[0]
            if not identifier.isdigit():
                raise RuntimeError("sbatch did not return a numeric ID")
            record["jobs"].append({"stage": stage, "id": identifier, "depends_on": dependency, "cpus": cpus, "memory_gib": memory, "time_hours": hours, "stdout": str(stdout), "stderr": str(stderr)})
            save_receipt(receipt_path, record)
            dependency = identifier
        snapshot = command("squeue", "-h", "-r", "-j", ",".join(j["id"] for j in record["jobs"]), "-o", "%i|%T|%R|%E|%C|%m|%Z")
        record["acceptance_snapshot"] = snapshot
        verify_acceptance(record["jobs"], snapshot)
        if any(j["accepted_allocations"][0]["cpus"] > capacity["cpu_limit"] for j in record["jobs"]):
            raise RuntimeError("Accepted retry allocation exceeds account CPU limit")
        record["estimate"]["accepted_cpu_hours_limit"] = sum(j["accepted_allocations"][0]["cpus"] * j["time_hours"] for j in record["jobs"])
        record["status"] = "submitted"
    except Exception as exc:
        record.update(status="submission_failed", error=str(exc))
        save_receipt(receipt_path, record)
        raise
    save_receipt(receipt_path, record)
    print(json.dumps({"receipt": str(receipt_path), "jobs": record["jobs"], "estimate": record["estimate"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
