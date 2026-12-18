"""Single complete schema2 SLURM attempt on the authorized installed target.

No release is created here. Immutable reviewed resources, scientific revision,
ordinary guarded deployment and metadata transfer must already be accepted.
Unknown/partial submission outcomes preserve their claim; no retry or cancel.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
from pathlib import PurePosixPath
import re
import time

from experiments.sequential_vaccination_transition import artifacts, runtime as rt


class SubmissionStopped(RuntimeError):
    def __init__(self, message, failure_record):
        super().__init__(message)
        self.failure_record = failure_record


def now():
    return datetime.now(timezone.utc).isoformat()


def publish(relative, value, ops, timeout=30):
    """Only attempt metadata, never release/code/source/result mutation."""
    rt.relative_path(relative)
    if relative not in (rt.LOG + "/submission_claim.json", rt.LOG + "/submission_admission_claim.json") and not relative.startswith(rt.LOG + "/submissions/"):
        raise ValueError("submission cannot publish outside its owned records")
    destination = rt.REMOTE_ROOT + "/" + relative
    temporary = destination + ".publishing"
    parent = str(PurePosixPath(destination).parent)
    payload = artifacts.canonical_json_bytes(value)
    policy = getattr(ops, "publication_policy", None)
    if not isinstance(policy, artifacts.PublicationPolicy):
        raise ValueError("submission publication requires an authenticated finite policy")
    policy.admit(relative, len(payload))
    deadline = time.monotonic() + timeout
    def left():
        value = deadline - time.monotonic()
        if value <= 0:
            raise TimeoutError("bounded metadata publication timed out")
        return value
    def command(args, timeout):
        return ops.command(args, timeout=min(timeout, left()))
    if ops.exists(relative, timeout=left()) or ops.exists(relative + ".publishing", timeout=left()):
        raise FileExistsError("exclusive submission evidence already exists: " + relative)
    rt.checked_remote_path(parent, command)
    result = command(["mkdir", "-p", "--", parent], timeout=30)
    if result["returncode"] != 0:
        raise RuntimeError("cannot prepare owned evidence directory")
    rt.checked_remote_path(temporary, command)
    ops.write_exclusive(temporary, payload, timeout=left())
    rt.checked_remote_path(temporary, command)
    rt.checked_remote_path(destination, command)
    ops.link_exclusive(temporary, destination, timeout=left())
    record = {"path": relative, "sha256": hashlib.sha256(payload).hexdigest(), "bytes": len(payload)}
    rt.load_bytes(record, lambda path: ops.read_bytes(path, timeout=left()))
    return record


def build_job(stage, previous_id, attempt, bundle, capacity, claim_record):
    resources = bundle["resources"][stage]
    array = stage in rt.ARRAY_STAGES
    log = rt.REMOTE_ROOT + "/" + rt.LOG + "/slurm/" + attempt + "/" + stage
    suffix = "_%A_%a" if array else "_%j_serial"
    stdout, stderr = log + suffix + ".out", log + suffix + ".err"
    exports = {"SEQ_ATTEMPT_ID": attempt, "SEQ_STAGE": stage, "SEQ_MANIFEST_PATH": bundle["manifest_record"]["path"], "SEQ_MANIFEST_SHA256": bundle["manifest_record"]["sha256"], "SEQ_CLAIM_SHA256": claim_record["sha256"], "SEQ_METADATA_PATH": bundle["metadata_record"]["path"], "SEQ_METADATA_SHA256": bundle["metadata_record"]["sha256"], "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
    exports.update(SEQ_ENFORCEMENT_PATH=bundle["enforcement_record"]["path"], SEQ_ENFORCEMENT_SHA256=bundle["enforcement_record"]["sha256"], SEQ_BOOTSTRAP_AS_BYTES=str(bundle["enforcement"]["stage_limits"][stage]["bootstrap_address_space_bytes"]))
    args = ["sbatch", "--parsable", "--no-requeue", "--account=" + capacity["account"], "--qos=" + capacity["qos"], "--partition=" + resources["partition"], "--nodes=1", "--ntasks=1", "--cpus-per-task=" + str(resources["requested_cpus_per_task"]), "--mem=" + str(resources["memory_mib"]) + "M", "--time=" + str(resources["wall_seconds"] // 60), "--chdir=" + rt.REMOTE_ROOT, "--job-name=seq_v1_" + stage, "--output=" + stdout, "--error=" + stderr, "--export=" + ",".join(k + "=" + v for k, v in exports.items())]
    if resources["exclusive_node"]:
        args.append("--exclusive")
    if array:
        args.append("--array=0-" + str(rt.task_count(stage) - 1) + "%" + str(resources["array_concurrency"]))
    args += ["--dependency=afterok:" + previous_id, "--kill-on-invalid-dep=yes"] if previous_id else ["--hold"]
    script = next(r for r in bundle["manifest"]["code_records"] if r["path"] == rt.CODE[-1])
    args.append(rt.REMOTE_ROOT + "/" + script["path"])
    return {"stage": stage, "submission_job_id": None, "array_task_ids": list(range(rt.task_count(stage))) if array else [], "logical_task_ids": [], "dependency_job_ids": [previous_id] if previous_id else [], "dependency_kind": "afterok" if previous_id else None, "job_name": "seq_v1_" + stage, "requested_resources": resources, "command_arguments": args, "script_record": script, "work_dir": rt.REMOTE_ROOT, "stdout_template": stdout, "stderr_template": stderr, "exported_contract": exports, "account": capacity["account"], "partition": resources["partition"], "acceptance_records": []}


def verify_acceptance(jobs, snapshots, capacity, read_bytes):
    if len(jobs) != len(rt.STAGES) or [j["stage"] for j in jobs] != list(rt.STAGES) or len({j["submission_job_id"] for j in jobs}) != 8:
        raise ValueError("complete distinct eight-stage DAG was not accepted")
    expected = {key: job for job in jobs for key in rt.logical_tasks(job["stage"], job["submission_job_id"])}
    if len(snapshots) != rt.TASK_SLOTS or {s["logical_job_id"] for s in snapshots} != set(expected):
        raise ValueError("scheduler evidence does not cover exact 48 scheduler tasks")
    for snapshot in snapshots:
        job = expected[snapshot["logical_job_id"]]
        rt.check_task_snapshot(snapshot, job, capacity)
        rt.load_bytes(snapshot["raw_evidence_record"], read_bytes)
    return rt.allocation_bounds({j["stage"]: j["requested_resources"] for j in jobs}, snapshots)


def submit_full_dag(manifest_record, metadata_record, attempt_id, ops):
    """Single attempt, no retry/cancel; reviewed release proof precedes admission."""
    rt.ensure_integrated()
    if not isinstance(attempt_id, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", attempt_id):
        raise ValueError("unsafe attempt identifier")
    started = time.monotonic()
    def remaining(limit):
        left = 900 - (time.monotonic() - started)
        if left <= 0:
            raise TimeoutError("whole submission exceeded 900 seconds")
        return min(limit, left)
    def read(path):
        return ops.read_bytes(path, timeout=remaining(30))
    def command(arguments, timeout):
        return ops.command(arguments, timeout=remaining(timeout))
    claim_path = rt.LOG + "/submission_claim.json"
    if ops.exists(claim_path, timeout=remaining(30)) or ops.exists(claim_path + ".publishing", timeout=remaining(30)):
        raise FileExistsError("existing global claim prohibits another submission")
    ops.claim_bootstrap_budget(manifest_record, metadata_record, role="submission")
    identity, core = ops.rebuild_scientific_identity(manifest_record, timeout=remaining(30))
    bundle = rt.verify_release_records(manifest_record, metadata_record, read, identity, core)
    rt.configure_installed_ops(ops, bundle, role="submission", attempt_id=attempt_id)
    # This fixed owner closes the formerly unclaimed admission-observation
    # interval. A failed attempt preserves it and may never silently retry.
    admission_path = rt.LOG + "/submission_admission_claim.json"
    admission = {"schema_version": rt.SCHEMA, "kind": "sequential_submission_admission_claim", "attempt_id": attempt_id, "manifest_record": manifest_record, "enforcement_record": bundle["enforcement_record"], "created_at_utc": now(), "automatic_retry_permitted": False}
    publish(admission_path, admission, ops, timeout=remaining(30))
    capacity = rt.validate_capacity(ops.inspect_capacity(timeout=remaining(30)), bundle["resources"])
    if any(capacity[k] != bundle["environment"]["scheduler_" + k] for k in ("account", "qos", "cluster")):
        raise ValueError("observed scheduler identity differs from reviewed environment")
    if not capacity["evidence_records"]:
        raise ValueError("resolved quotas lack raw scheduler evidence")
    for record in capacity["evidence_records"]:
        rt.load_bytes(record, read)
    root = rt.LOG + "/submissions/" + attempt_id
    for path in (root + "/submission.json", root + "/accepted.json", root + "/release_authorization.json"):
        if ops.exists(path, timeout=remaining(30)):
            raise FileExistsError("attempt artifact already exists")
    # Actual Slurm log directories must exist before sbatch opens their files.
    log_parent = rt.REMOTE_ROOT + "/" + rt.LOG + "/slurm/" + attempt_id
    rt.checked_remote_path(log_parent, command)
    if command(["mkdir", "-p", "--", log_parent], timeout=30)["returncode"] != 0:
        raise RuntimeError("cannot prepare owned scheduler logs")
    release = bundle["release"]
    claim = {"schema_version": rt.SCHEMA, "kind": "sequential_submission_claim", "attempt_id": attempt_id, "created_at_utc": now(), "remote_target": rt.TARGET, "remote_root": rt.REMOTE_ROOT, "manifest_record": manifest_record, "release_record": bundle["manifest"]["release_record"], "resource_plan_record": release["resource_plan_record"], "code_records_sha256": bundle["code_records_sha256"], "environment_record": release["environment_record"], "deployment_receipt_record": release["deployment_receipt_record"], "stage_graph_sha256": artifacts.json_sha256(rt.stage_graph()), "stage_names": list(rt.STAGES), "task_slots": rt.TASK_SLOTS, "submission_receipt_path": root + "/submission.json", "accepted_marker_path": root + "/accepted.json", "release_authorization_path": root + "/release_authorization.json", "submission_events_root": root + "/events", "submitter_record": next(r for r in bundle["manifest"]["code_records"] if r["path"] == rt.CODE[-2]), "release_metadata_transfer_receipt_record": metadata_record}
    claim_record = publish(claim_path, claim, ops, timeout=remaining(30))
    jobs, events, snapshots = [], [], []
    accepted = None
    last_result = None
    stage, phase, unknown, released = "preflight", "before_sbatch", False, False
    def event(kind, arguments, result=None, parsed=None, error=None):
        value = {"schema_version": rt.SCHEMA, "attempt_id": attempt_id, "claim_record": claim_record, "event_index": len(events), "phase": kind, "stage": stage, "created_at_utc": now(), "arguments": arguments, "stdout": None if result is None else result["stdout"], "stderr": None if result is None else result["stderr"], "returncode": None if result is None else result["returncode"], "parsed_job_id": parsed, "previous_event_record": events[-1] if events else None, "error": error}
        record = publish(root + "/events/" + f"{len(events):03d}_{kind}_{stage}.json", value, ops, timeout=remaining(30))
        events.append(record)
    try:
        for stage in rt.STAGES:
            phase = "sbatch"
            job = build_job(stage, jobs[-1]["submission_job_id"] if jobs else None, attempt_id, bundle, capacity, claim_record)
            for path in (job["work_dir"], job["stdout_template"], job["stderr_template"]):
                rt.checked_remote_path(path, command)
            event("invoke", job["command_arguments"])
            unknown = True
            last_result = None
            result = ops.command(job["command_arguments"], timeout=remaining(60))
            last_result = result
            match = re.fullmatch(r"([1-9][0-9]*)(?:;([A-Za-z0-9_.-]+))?\s*", result["stdout"])
            parsed = match.group(1) if match else None
            event("result", job["command_arguments"], result, parsed)
            if result["returncode"] != 0 or not match or (match.group(2) is not None and match.group(2) != capacity["cluster"]) or parsed in {j["submission_job_id"] for j in jobs}:
                raise RuntimeError("sbatch outcome is failed/ambiguous/foreign/duplicate; diagnose without retry")
            unknown = False
            job["submission_job_id"] = parsed
            job["logical_task_ids"] = rt.logical_tasks(stage, parsed)
            jobs.append(job)
        phase = "acceptance"
        remaining(30)
        snapshots = ops.inspect_tasks(jobs, timeout=remaining(300))
        bounds = verify_acceptance(jobs, snapshots, capacity, read)
        for job in jobs:
            job["acceptance_records"] = [s["raw_evidence_record"] for s in snapshots if s["logical_job_id"] in job["logical_task_ids"]]
        evidence = [s["raw_evidence_record"] for s in snapshots]
        receipt = {"schema_version": rt.SCHEMA, "kind": "sequential_submission_receipt", "attempt_id": attempt_id, "status": "accepted_held", "claim_record": claim_record, "manifest_record": manifest_record, "release_record": claim["release_record"], "resource_plan_record": claim["resource_plan_record"], "code_records_sha256": claim["code_records_sha256"], "environment_record": claim["environment_record"], "deployment_receipt_record": claim["deployment_receipt_record"], "cluster": capacity["cluster"], "quota_snapshot_records": capacity["evidence_records"], "stage_graph": rt.stage_graph(), "jobs": jobs, "submission_event_records": events.copy(), "acceptance_evidence_records": evidence, "task_slots": rt.TASK_SLOTS, "allocation_upper_bounds": bounds, "created_at_utc": now(), "automatic_followup": "scheduler_resident_dependencies_only", "completion_contract": f"all_{rt.TASK_SLOTS}_scheduler_tasks_and_separately_visible_array_parents_COMPLETED_0:0_plus_all_{rt.LOGICAL_WORK_UNITS}_scientific_gates_and_all_{rt.TASK_SLOTS}_allocation_final_receipts"}
        receipt_record = publish(claim["submission_receipt_path"], receipt, ops, timeout=remaining(30))
        marker = {"schema_version": rt.SCHEMA, "kind": "sequential_submission_accepted", "status": "accepted_held", "attempt_id": attempt_id, "claim_record": claim_record, "submission_receipt_record": receipt_record, "manifest_record": manifest_record, "release_record": claim["release_record"], "code_records_sha256": claim["code_records_sha256"], "stage_job_ids": {j["stage"]: j["submission_job_id"] for j in jobs}, "task_slots": rt.TASK_SLOTS, "created_at_utc": now()}
        accepted = publish(claim["accepted_marker_path"], marker, ops, timeout=remaining(30))
        phase = "release_admission"
        remaining(30)
        fresh = rt.validate_capacity(ops.inspect_capacity(timeout=remaining(30)), bundle["resources"], already_submitted=rt.TASK_SLOTS)
        if any(fresh[k] != capacity[k] for k in ("user", "account", "cluster", "qos")) or not fresh["evidence_records"]:
            raise ValueError("scheduler identity changed before release")
        for record in fresh["evidence_records"]:
            rt.load_bytes(record, read)
        # Re-check bytes after submission; no sync/deployment occurs in this API.
        rt.verify_release_records(manifest_record, metadata_record, read, identity, core)
        snapshots = ops.inspect_tasks(jobs, timeout=remaining(300))
        verify_acceptance(jobs, snapshots, fresh, read)
        arguments = ["scontrol", "release", jobs[0]["submission_job_id"]]
        authorization = {"schema_version": rt.SCHEMA, "kind": "sequential_release_authorization", "attempt_id": attempt_id, "accepted_marker_record": accepted, "submission_receipt_record": receipt_record, "claim_record": claim_record, "manifest_record": manifest_record, "preflight_job_id": jobs[0]["submission_job_id"], "command_arguments": arguments, "revalidated_admission_records": fresh["evidence_records"] + [s["raw_evidence_record"] for s in snapshots], "created_at_utc": now()}
        authorization_record = publish(claim["release_authorization_path"], authorization, ops, timeout=remaining(30))
        phase, stage = "release", "preflight"
        event("release_invoke", arguments)
        unknown = True
        last_result = None
        result = ops.command(arguments, timeout=remaining(30))
        last_result = result
        event("release_result", arguments, result)
        if result["returncode"] != 0:
            raise RuntimeError("release outcome failed/unknown; do not repeat release")
        unknown, released = False, True
        outcome = publish(root + "/release_outcome.json", {"schema_version": rt.SCHEMA, "status": "release_command_succeeded", "release_authorization_record": authorization_record, "event_record": events[-1], "scientific_completion": False, "created_at_utc": now()}, ops, timeout=remaining(30))
        return {"status": "released_unvalidated", "claim_record": claim_record, "submission_receipt_record": receipt_record, "accepted_marker_record": accepted, "release_authorization_record": authorization_record, "release_outcome_record": outcome, "jobs": jobs}
    except Exception as exc:
        held = next((s for s in snapshots if jobs and s["logical_job_id"] == jobs[0]["submission_job_id"]), None)
        scientific_started = False if held and held["state"] == "PENDING" and held["reason"] == "JobHeldUser" and not released and phase != "release" else None
        raw = {}
        if last_result is not None:
            for stream in ("stdout", "stderr"):
                try:
                    raw[stream] = publish(root + "/failure_" + str(len(events)) + "_" + stream + ".json", {"text": last_result[stream]}, ops)
                except Exception:
                    raw[stream] = None
        failure = {"schema_version": rt.SCHEMA, "attempt_id": attempt_id, "failure_phase": phase, "stage": stage, "claim_record": claim_record, "known_submission_events": events, "known_jobs": jobs, "unknown_job_outcome": unknown, "accepted_marker_record": accepted, "preflight_hold_observation": held, "scientific_started": scientific_started, "stdout_record": raw.get("stdout"), "stderr_record": raw.get("stderr"), "error": type(exc).__name__ + ": " + str(exc), "timings": {"elapsed_wall_seconds": time.monotonic() - started, "cpu_seconds": None}, "no_retry": True, "no_cancel": True, "created_at_utc": now()}
        try:
            failure_record = publish(root + "/failure_" + f"{len(events):03d}.json", failure, ops)
        except Exception:
            # Never hide an unknown sbatch outcome by retrying a publication.
            failure_record = None
        raise SubmissionStopped(failure["error"], failure_record) from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-integration", action="store_true")
    parser.add_argument("--manifest", default=rt.MANIFEST_PATH)
    parser.add_argument("--manifest-sha256")
    parser.add_argument("--metadata", default=rt.RELEASE_ROOT + "/M1.json")
    parser.add_argument("--metadata-sha256")
    parser.add_argument("--attempt-id")
    parser.add_argument("--account")
    parser.add_argument("--qos")
    parser.add_argument("--cluster")
    parser.add_argument("--enforcement", default=rt.RELEASE_ROOT + "/enforcement.json")
    parser.add_argument("--enforcement-sha256")
    args = parser.parse_args()
    rt.ensure_integrated()
    if args.check_integration:
        return
    if not all((args.manifest_sha256, args.metadata_sha256, args.attempt_id, args.account, args.qos, args.cluster, args.enforcement_sha256)):
        parser.error("submission requires exact immutable pins and explicit scheduler identity")
    bootstrap = rt.submission_bootstrap(args.enforcement, args.enforcement_sha256)
    ops = rt.InstalledSchedulerOps(args.account, args.qos, args.cluster, args.attempt_id, bootstrap=bootstrap)
    manifest = rt.read_local_record(args.manifest, args.manifest_sha256)
    metadata = rt.read_local_record(args.metadata, args.metadata_sha256)
    result = submit_full_dag(manifest, metadata, args.attempt_id, ops)
    print(artifacts.canonical_json_bytes(result).decode("utf-8"))


if __name__ == "__main__":
    main()
