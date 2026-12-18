"""Submit the complete held 40-task chunk-16 targeted repair chain once."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

from experiments.joint_vaccination_transition.slurm import targeted_submit as ops


ROOT = ops.ROOT
VERSION = "v2_restart_repair16_spots_r1"
CONFIG = f"config/experiments/sequential_vaccination_transition_{VERSION}.json"
MANIFEST = f"config/experiments/sequential_vaccination_transition_{VERSION}.manifest.json"
LOG = f"logs/sequential_vaccination_transition/{VERSION}"
OUTPUT = f"outputs/sequential_vaccination_transition/{VERSION}"
SCRIPT = "experiments/sequential_vaccination_transition/slurm/run_repair16_spots.sbatch"
POLICY = "docs/SequentialRepair16Spots.md"
STAGES = ("preflight", "search", "freeze-search", "propagate", "freeze-propagate", "audit", "validate")
ARRAY_STAGES = frozenset(("search", "propagate", "audit"))
ARRAY_SIZE = 12
TASK_COUNT = 40
KNOWN_TASKS = (
    {str(value) for value in (38504770, 38504771, 38504772, 38504773, 38504774, 38517402, 38517403, 38517404, 38517405, 38517406)}
    | {f"38504771_{i}" for i in range(36)} | {f"38517403_{i}" for i in range(13)}
    | {str(value) for value in range(38540141, 38540146)} | {str(value) for value in range(38551099, 38551105)}
)


def validate_scheduler(settings):
    if settings.get("partition") != "v6_384" or settings.get("array_concurrency") != 12 or set(settings.get("resources", {})) != set(STAGES):
        raise ValueError("targeted scheduler requires the fixed seven-stage graph")
    for stage, resource in settings["resources"].items():
        if set(resource) != {"cpus", "memory_gib", "hours"} or any(type(value) is not int or value <= 0 for value in resource.values()):
            raise ValueError("finite integer resources required")
        maximum_cpu = 48 if stage in ARRAY_STAGES else 16
        if resource["cpus"] > maximum_cpu or resource["memory_gib"] > 180 or resource["hours"] > 48:
            raise ValueError("targeted resource request exceeds the reviewed envelope")


def scheduler_capacity(settings):
    validate_scheduler(settings)
    partition = settings["partition"]
    shapes = ops.command("sinfo", "-N", "-h", "-p", partition, "-o", "%P|%a|%c|%m")
    nodes = [line.split("|") for line in shapes.splitlines()]
    nodes = [row for row in nodes if len(row) == 4 and row[0].rstrip("*") == partition and row[1] == "up" and row[2].isdigit() and row[3].isdigit()]
    if not nodes:
        raise RuntimeError("target partition has no UP node shape")
    node_cpus, node_memory = min(int(row[2]) for row in nodes), min(int(row[3]) for row in nodes)
    details = ops.command("scontrol", "show", "partition", partition, "-o")
    fields = ops.fields(details)
    if fields.get("PartitionName") != partition or fields.get("State") != "UP":
        raise RuntimeError("target partition identity/state mismatch")
    for resource in settings["resources"].values():
        if resource["cpus"] > node_cpus or resource["memory_gib"] * 1024 > node_memory:
            raise RuntimeError("targeted stage exceeds node shape")
        per_cpu = fields.get("MaxMemPerCPU")
        if per_cpu not in (None, "UNLIMITED") and resource["memory_gib"] * 1024 > int(per_cpu) * resource["cpus"]:
            raise RuntimeError("targeted stage exceeds MaxMemPerCPU")
        maximum_time = fields.get("MaxTime")
        if maximum_time is None or (maximum_time != "UNLIMITED" and resource["hours"] * 3600 > ops.seconds(maximum_time)):
            raise RuntimeError("targeted stage exceeds partition MaxTime")
    raw_assoc = ops.command("sacctmgr", "-nP", "show", "assoc", "where", "user=t6s009077", "format=Cluster,Account,User,Partition,GrpTRES,MaxSubmitJobs")
    rows = [line.rstrip("|").split("|") for line in raw_assoc.splitlines()]
    rows = [row for row in rows if len(row) == 6 and row[0] == "bscc-t6" and row[2] == "t6s009077" and row[3] in ("", partition)]
    rows = [row for row in rows if row[3] == partition] or rows
    if len(rows) != 1:
        raise RuntimeError("expected one applicable direct user association")
    association = rows[0]
    tres = dict(item.split("=", 1) for item in association[4].split(",") if "=" in item)
    if not tres.get("cpu", "").isdigit() or not association[5].isdigit() or not re.fullmatch(r"[A-Za-z0-9_.-]+", association[1]):
        raise RuntimeError("finite direct CPU/MaxSubmit limits are required")
    queue = ops.command("squeue", "-h", "-r", "-u", "t6s009077", "-o", "%i")
    identifiers = queue.splitlines()
    if len(set(identifiers)) != len(identifiers) or not set(identifiers) <= KNOWN_TASKS:
        raise RuntimeError("unknown or duplicate active task blocks targeted submission")
    running = ops.command("squeue", "-h", "-r", "-u", "t6s009077", "-t", "RUNNING,COMPLETING", "-o", "%C")
    if any(not value.isdigit() for value in running.splitlines()):
        raise RuntimeError("invalid running CPU snapshot")
    current_cpus = sum(int(value) for value in running.splitlines())
    cpu_limit, submit_limit = int(tres["cpu"]), int(association[5])
    peak = settings["array_concurrency"] * max(settings["resources"][stage]["cpus"] for stage in ARRAY_STAGES)
    if len(identifiers) + TASK_COUNT > submit_limit:
        raise RuntimeError("insufficient MaxSubmit headroom for the complete held graph")
    if current_cpus + peak > cpu_limit:
        raise RuntimeError("insufficient observed CPU headroom for 12 concurrent shards")
    return {"partition": partition, "account": association[1], "cpu_limit": cpu_limit, "max_submit": submit_limit,
            "current_submitted": len(identifiers), "current_user_running_cpus": current_cpus, "node_cpus": node_cpus,
            "node_memory_mib": node_memory, "new_peak_cpus": peak, "partition_snapshot": shapes, "partition_details": details,
            "observed_user_assoc": raw_assoc, "user_queue_snapshot": queue, "user_running_cpu_snapshot": running,
            "limit_scope": "observed direct user association; inherited limits unknown; actual scheduler acceptance required"}


def inspect_source():
    raw = ops.command("sacct", "-nP", "-X", "-S", "2026-11-02T00:00:00", "-j", "38504770,38504771_16", "--format=JobID%40,State%30,ExitCode")
    rows = {}
    for line in raw.splitlines():
        fields = line.rstrip("|").split("|")
        if len(fields) != 3 or fields[0] in rows or fields[0] not in {"38504770", "38504771_16"}:
            raise RuntimeError("malformed chunk16 source accounting")
        rows[fields[0]] = {"state": fields[1], "exit_code": fields[2]}
    expected = {"38504770": {"state": "COMPLETED", "exit_code": "0:0"}, "38504771_16": {"state": "COMPLETED", "exit_code": "0:0"}}
    if rows != expected:
        raise RuntimeError("accepted original preflight/chunk16 allocation is not successful")
    return {"snapshot": raw, "allocations": rows}


def policy_hashes(manifest_sha):
    payload = ops.checked(ROOT / MANIFEST).read_bytes()
    if hashlib.sha256(payload).hexdigest() != manifest_sha:
        raise RuntimeError("targeted manifest changed before sbatch")
    manifest = json.loads(payload)
    records = [item for item in manifest["dependency_records"] if item["path"] == POLICY]
    if len(records) != 1:
        raise RuntimeError("targeted policy supplement must be pinned exactly once")
    result = {}
    for path in ("docs/ServerSubmissionPolicy.md", POLICY):
        data = ops.checked(ROOT / path).read_bytes()
        if not data.strip():
            raise RuntimeError("submission policy is empty")
        result[path] = hashlib.sha256(data).hexdigest()
    if len(ops.checked(ROOT / POLICY).read_bytes()) != records[0]["bytes"] or result[POLICY] != records[0]["sha256"]:
        raise RuntimeError("targeted policy supplement changed")
    return result


def _dependency(value):
    if value in ("", "(null)", "N/A"):
        return set()
    result = set()
    for part in value.split(","):
        match = re.fullmatch(r"afterok:(\d+)(?:_\*)?(?:\((?:unfulfilled|fulfilled)\))?", part)
        if not match or match.group(1) in result:
            raise RuntimeError("unexpected scheduler dependency expression")
        result.add(match.group(1))
    return result


def verify_acceptance(jobs, queue, details, capacity):
    accepted = {}
    for line in queue.splitlines():
        row = line.split("|")
        if len(row) != 9 or row[0] in accepted:
            raise RuntimeError("malformed or duplicate scheduler acceptance row")
        accepted[row[0]] = row
    expected = {f"{job['id']}_{index}" if job["stage"] in ARRAY_STAGES else job["id"] for job in jobs for index in (range(ARRAY_SIZE) if job["stage"] in ARRAY_STAGES else [0])}
    if set(accepted) != expected or len(expected) != TASK_COUNT:
        raise RuntimeError("scheduler acceptance must contain exactly all 40 physical tasks")
    accepted_cpus = {}
    for job in jobs:
        identifiers = [f"{job['id']}_{index}" for index in range(ARRAY_SIZE)] if job["stage"] in ARRAY_STAGES else [job["id"]]
        allocations = []
        for identifier in identifiers:
            row = accepted[identifier]
            if row[1] != "PENDING" or row[6] != str(ROOT) or not row[4].isdigit() or int(row[4]) < job["cpus"] or int(row[4]) > capacity["node_cpus"]:
                raise RuntimeError("accepted state/path/CPU mismatch: " + identifier)
            if not job["memory_gib"] * 1024 <= ops.memory_mib(row[5]) <= capacity["node_memory_mib"] or ops.seconds(row[7]) != job["time_hours"] * 3600 or row[8] != capacity["partition"]:
                raise RuntimeError("accepted memory/time/partition mismatch: " + identifier)
            if job["dependency_ids"]:
                if _dependency(row[3]) != set(job["dependency_ids"]):
                    raise RuntimeError("accepted dependency mismatch: " + identifier)
            elif row[2] not in ("JobHeldUser", "(JobHeldUser)") or _dependency(row[3]):
                raise RuntimeError("preflight must remain held without dependencies")
            allocations.append({"id": identifier, "cpus": int(row[4]), "memory_mib": ops.memory_mib(row[5]), "time_hours": job["time_hours"], "dependency": row[3]})
        records = [ops.fields(line) for line in details[job["id"]].splitlines() if line.strip()]
        if not records:
            raise RuntimeError("missing scheduler detail for " + job["id"])
        array_indices, throttle_seen = set(), False
        for detail in records:
            if detail.get("WorkDir") != str(ROOT) or detail.get("Command") != str(ROOT / SCRIPT) or detail.get("Account") != capacity["account"] or detail.get("JobName") != job["name"] or detail.get("JobState") != "PENDING" or detail.get("NumTasks") != "1" or detail.get("Requeue") != "0":
                raise RuntimeError("scheduler execution identity differs")
            if job["stage"] in ARRAY_STAGES:
                task_spec = detail.get("ArrayTaskId", "")
                if detail.get("ArrayJobId") != job["id"] or not re.fullmatch(r"\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*(?:%\d+)?", task_spec):
                    raise RuntimeError("scheduler array identity differs")
                spec, _, throttle = task_spec.partition("%")
                throttle = throttle or detail.get("ArrayTaskThrottle", "")
                if throttle:
                    if throttle != "12":
                        raise RuntimeError("scheduler array throttle changed")
                    throttle_seen = True
                for part in spec.split(","):
                    bounds = [int(value) for value in part.split("-")]
                    lower, upper = bounds[0], bounds[-1]
                    if not 0 <= lower <= upper < ARRAY_SIZE:
                        raise RuntimeError("scheduler array index outside0..11")
                    array_indices.update(range(lower, upper + 1))
            elif detail.get("JobId") != job["id"]:
                raise RuntimeError("scheduler serial identity differs")
            for key, destination in (("StdOut", job["stdout"]), ("StdErr", job["stderr"])):
                options = {destination, destination.replace("%A", job["id"]), destination.replace("%j", job["id"])}
                options |= {destination.replace("%A", job["id"]).replace("%a", str(index)) for index in range(ARRAY_SIZE)}
                if detail.get(key) not in options:
                    raise RuntimeError("scheduler log path changed")
        if job["stage"] in ARRAY_STAGES and (array_indices != set(range(ARRAY_SIZE)) or not throttle_seen):
            raise RuntimeError("scheduler array coverage/throttle incomplete")
        job["accepted_allocations"] = allocations
        accepted_cpus[job["id"]] = max(item["cpus"] for item in allocations)
    peak = max(ARRAY_SIZE * accepted_cpus[job["id"]] if job["stage"] in ARRAY_STAGES else accepted_cpus[job["id"]] for job in jobs)
    if peak + capacity["current_user_running_cpus"] > capacity["cpu_limit"]:
        raise RuntimeError("accepted targeted CPU peak exceeds observed headroom")


def submit_chain(config, digest, capacity, source, receipt_path, receipt):
    from experiments.sequential_vaccination_transition.repair16_spots_run import verify_manifest
    dependency = None
    try:
        for stage in STAGES:
            resource = config["scheduler"]["resources"][stage]
            token = "%A_%a" if stage in ARRAY_STAGES else "%j"
            stdout = ops.checked(ROOT / LOG / "slurm" / f"{stage}_{token}.out")
            stderr = ops.checked(ROOT / LOG / "slurm" / f"{stage}_{token}.err")
            name = "seq-r16-spots-r1-" + stage
            exports = f"ALL,SEQUENTIAL_SPOT_STAGE={stage},SEQUENTIAL_SPOT_WORKERS={resource['cpus']},SEQUENTIAL_SPOT_MANIFEST_SHA256={digest}"
            arguments = ["sbatch", "--parsable", "--no-requeue", f"--job-name={name}", f"--partition={capacity['partition']}", f"--account={capacity['account']}",
                         "--nodes=1", "--ntasks=1", f"--cpus-per-task={resource['cpus']}", f"--mem={resource['memory_gib']}G", f"--time={resource['hours']}:00:00",
                         f"--chdir={ROOT}", f"--output={stdout}", f"--error={stderr}", "--export=" + exports]
            if dependency is None:
                arguments.append("--hold")
                dependencies = []
            else:
                arguments += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"]
                dependencies = [dependency]
            if stage in ARRAY_STAGES:
                arguments.append("--array=0-11%12")
            policies = policy_hashes(digest)
            response = ops.command(*arguments, str(ROOT / SCRIPT))
            match = re.fullmatch(r"([0-9]+)(?:;[A-Za-z0-9_.-]+)?", response)
            if not match:
                raise RuntimeError("unparsable sbatch response; outcome unknown, do not retry")
            identifier = match.group(1)
            if identifier in KNOWN_TASKS or any(job["id"] == identifier for job in receipt["jobs"]):
                raise RuntimeError("unexpected reused scheduler job ID")
            receipt["jobs"].append({"stage": stage, "id": identifier, "name": name, "dependency_ids": dependencies,
                                    "cpus": resource["cpus"], "memory_gib": resource["memory_gib"], "time_hours": resource["hours"],
                                    "stdout": str(stdout), "stderr": str(stderr), "submission_policy_sha256": policies})
            receipt["commands"] = ops.COMMANDS.copy()
            ops.save(receipt_path, receipt)
            dependency = identifier
        ids = ",".join(job["id"] for job in receipt["jobs"])
        queue = ops.command("squeue", "-h", "-r", "-j", ids, "-o", "%i|%T|%R|%E|%C|%m|%Z|%l|%P")
        details = {job["id"]: ops.command("scontrol", "show", "job", job["id"], "-o") for job in receipt["jobs"]}
        latest_source = inspect_source()
        receipt.update(acceptance_snapshot=queue, acceptance_details=details, source_snapshot=latest_source)
        verify_acceptance(receipt["jobs"], queue, details, capacity)
        verify_manifest(config, digest, manifest_path=ROOT / MANIFEST)
        receipt.update(status="accepted_held", commands=ops.COMMANDS.copy())
        ops.save(receipt_path, receipt)
        ops.command("scontrol", "release", receipt["jobs"][0]["id"])
        receipt.update(status="released", released_at_utc=ops.now(), commands=ops.COMMANDS.copy())
        ops.save(receipt_path, receipt)
    except Exception as error:
        receipt.update(status="stopped_no_retry", error=str(error), commands=ops.COMMANDS.copy())
        ops.save(receipt_path, receipt)
        raise


def main():
    from experiments.sequential_vaccination_transition.repair16_spots_run import load_config, verify_manifest
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=CONFIG)
    parser.add_argument("--manifest", default=MANIFEST)
    parser.add_argument("--manifest-sha256", required=True)
    args = parser.parse_args()
    if args.config != CONFIG or args.manifest != MANIFEST or not re.fullmatch(r"[0-9a-f]{64}", args.manifest_sha256):
        parser.error("exact targeted config/manifest and lowercase SHA256 required")
    expected_python = Path(ops.command("realpath", "-m", str(ROOT / ".conda-env/bin/python")))
    if ops.checked(ROOT) != ROOT or Path.cwd().resolve() != ROOT or ops.command("id", "-un") != "t6s009077" or ROOT not in expected_python.parents or Path(sys.executable).resolve() != expected_python:
        raise RuntimeError("wrong project root/user/Python")
    config = load_config(ROOT / CONFIG)
    verify_manifest(config, args.manifest_sha256, manifest_path=ROOT / MANIFEST)
    if config.get("version") != VERSION or config.get("output_root") != OUTPUT or config.get("log_root") != LOG:
        raise ValueError("wrong targeted output/log owner")
    claim = ops.checked(ROOT / LOG / "submission_claim.json")
    if claim.exists():
        raise FileExistsError("targeted submission already claimed; inspect it, do not retry")
    source = inspect_source()
    capacity = scheduler_capacity(config["scheduler"])
    ops.command("bash", "-n", str(ops.checked(ROOT / SCRIPT)))
    ops.mkdir(ROOT / LOG / "slurm")
    ops.mkdir(ROOT / LOG / "submissions")
    ops.checked(ROOT / OUTPUT)
    receipt_path = ops.checked(ROOT / LOG / "submissions" / ("submission_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_" + str(os.getpid()) + ".json"))
    resources = config["scheduler"]["resources"]
    serial_hours = sum(resources[stage]["hours"] for stage in STAGES if stage not in ARRAY_STAGES)
    receipt = {"study": "sequential_vaccination_transition", "version": VERSION, "status": "submitting_held", "created_at_utc": ops.now(),
               "config": CONFIG, "manifest": MANIFEST, "manifest_sha256": args.manifest_sha256, "output_root": OUTPUT, "log_root": LOG,
               "scheduler_capacity": capacity, "source_snapshot": source, "scheduler_task_count": TASK_COUNT, "target_cell_count": 552,
               "dependency_graph": "held preflight -> search[0-11] -> freeze-search -> propagate[0-11] -> freeze-propagate -> audit[0-11] -> validate",
               "jobs": [], "commands": ops.COMMANDS.copy(), "automatic_retry": False, "automatic_cancel": False,
               "terminal_outcome": "isolated accepted repaired chunk16 for later explicit mixed integration",
               "estimate": {"basis": "finite scheduler ceilings, not a measured ETA; queue delay excluded", "max_simultaneous_nodes": 12,
                            "max_simultaneous_new_cpus": 576, "max_simultaneous_cell_workers": 552,
                            "critical_path_requested_hours_limit": serial_hours + sum(resources[stage]["hours"] for stage in ARRAY_STAGES),
                            "allocated_node_hours_limit": serial_hours + ARRAY_SIZE * sum(resources[stage]["hours"] for stage in ARRAY_STAGES),
                            "requested_cpu_hours_limit": sum(resources[stage]["cpus"] * resources[stage]["hours"] * (ARRAY_SIZE if stage in ARRAY_STAGES else 1) for stage in STAGES),
                            "expected_runtime_hours": None, "io": "three 552-cell evidence rounds plus one complete compact chunk; detailed finite histories retained remotely"}}
    with ops.checked(claim).open("x", encoding="utf-8") as stream:
        json.dump({"receipt": str(receipt_path), "manifest_sha256": args.manifest_sha256, "created_at_utc": receipt["created_at_utc"]}, stream)
        stream.write("\n")
    ops.save(receipt_path, receipt)
    submit_chain(config, args.manifest_sha256, capacity, source, receipt_path, receipt)
    print(json.dumps({"receipt": str(receipt_path), "status": receipt["status"], "jobs": receipt["jobs"], "estimate": receipt["estimate"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
