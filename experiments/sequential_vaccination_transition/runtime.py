"""Reviewed schema2 admission and bounded installed-SLURM execution boundaries.

Code integration is never scientific, resource, deployment or release approval.
Preparation stays unreleased; immutable reviewed evidence must pre-exist.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import math
import json
import os
import socket
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
import re
import selectors
import signal

from . import artifacts, configuration

REMOTE_ROOT = "/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
TARGET = "t6s009077@bscc-t6"
LOG = "logs/sequential_vaccination_transition/v1"
OUTPUT = "outputs/sequential_vaccination_transition/v1"
SCHEMA = "2.0"
RELEASE_ID = "packed48_r2"
RELEASE_ROOT = LOG + "/releases/" + RELEASE_ID
STAGES = ("preflight", "B_compute", "B_audit", "freeze_all_B", "C_compute", "C_audit", "aggregate", "validate_aggregate")
ARRAY_STAGES = frozenset(("B_compute", "B_audit", "C_compute", "C_audit"))
CHUNKS = 36
TASK_SLOTS = 48
LOGICAL_WORK_UNITS = 148
RUNTIME_ENVIRONMENT_KEYS = ("SLURM_JOB_ID", "SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID", "SEQ_ATTEMPT_ID", "SEQ_STAGE", "SEQ_CLAIM_SHA256", "SEQ_MANIFEST_PATH", "SEQ_MANIFEST_SHA256", "SEQ_METADATA_PATH", "SEQ_METADATA_SHA256", "SEQ_ENFORCEMENT_PATH", "SEQ_ENFORCEMENT_SHA256", "SEQ_BOOTSTRAP_AS_BYTES", "SEQ_BOOTSTRAP_RECORD_PATH", "SEQ_BOOTSTRAP_RECORD_SHA256")
BASE_CODE = tuple("experiments/sequential_vaccination_transition/" + n + ".py" for n in ("__init__", "configuration", "sources", "optimization", "certificates", "artifacts", "rounds", "grid", "run", "runtime")) + ("experiments/sequential_vaccination_transition/slurm/submit.py", "experiments/sequential_vaccination_transition/slurm/run.sbatch")
CODE = BASE_CODE[:8] + ("experiments/sequential_vaccination_transition/streamed_grid.py",) + BASE_CODE[8:]
UNCHANGED_CODE = tuple(p for p in BASE_CODE if Path(p).name in ("__init__.py", "sources.py", "optimization.py", "certificates.py", "rounds.py"))
SNAPSHOT_PATH = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/pre_streaming_revision_snapshot/snapshot.json"
SNAPSHOT_SHA = "f8fb0bc0b3768690854a3edcad933b6b360c2e9cdfaacbd7a5e6ea8f64d8037e"
BASE_CONFIG = "config/experiments/sequential_vaccination_transition_v1.json"
RELEASE_CONFIG = configuration.RELEASE_CONFIG
MANIFEST_PATH = OUTPUT + "/run_manifest.json"


def exact(value, names, label):
    if type(value) is not dict or set(value) != set(names.split()):
        raise ValueError("unexpected " + label + " schema")
    return value


def positive(value, label, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError("invalid integer " + label)
    return value


def finite(value, label):
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError("invalid finite " + label)
    return value


def relative_path(value):
    if not isinstance(value, str) or not value or "\\" in value or ":" in value or "%" in value or "~" in value:
        raise ValueError("ambiguous repository path")
    p = PurePosixPath(value)
    if p.is_absolute() or any(x in ("", ".", "..") for x in value.split("/")):
        raise ValueError("path must be explicit repository-relative")
    return value


def record_shape(record):
    exact(record, "path sha256 bytes", "record")
    relative_path(record["path"])
    if not configuration.valid_digest(record["sha256"]):
        raise ValueError("invalid record SHA")
    positive(record["bytes"], "record bytes", 0)
    return record


def load_bytes(record, read_bytes):
    record_shape(record)
    payload = read_bytes(record["path"])
    if type(payload) is not bytes or len(payload) != record["bytes"] or hashlib.sha256(payload).hexdigest() != record["sha256"]:
        raise ValueError("changed bytes: " + record["path"])
    return payload


def load_record(record, read_bytes):
    return artifacts._decode(load_bytes(record, read_bytes))


def checked_remote_path(path, command):
    """The caller must invoke this immediately before EACH remote mutation."""
    if not isinstance(path, str) or not path.startswith(REMOTE_ROOT + "/") or any(t in path for t in ("~", "$", "*", "?", "\\", "\n", "\r", "\x00")) or any(p in (".", "..") for p in path.split("/")):
        if path != REMOTE_ROOT:
            raise ValueError("non-owned or ambiguous remote destination")
    result = command(["realpath", "-m", path], timeout=30)
    if result["returncode"] != 0:
        raise ValueError("remote realpath failed")
    resolved = result["stdout"].strip()
    if resolved != REMOTE_ROOT and not resolved.startswith(REMOTE_ROOT + "/"):
        raise ValueError("remote path escapes exact authorized boundary")
    return resolved


def ensure_integrated():
    """Require both real consumers; these markers do not approve any release."""
    for name, marker in (("run.py", "SCHEDULER_CONTRACT_VERSION"), ("configuration.py", "RELEASE_CONFIG_SCHEMA")):
        module = ast.parse((Path(__file__).parent / name).read_text(encoding="utf-8"))
        values = [n.value.value for n in module.body if isinstance(n, ast.Assign) and isinstance(n.value, ast.Constant) and any(isinstance(t, ast.Name) and t.id == marker for t in n.targets)]
        if values != [SCHEMA]:
            raise RuntimeError("unintegrated scheduler candidate: " + name + " has no schema2 integration")


WRAPPERS = {
    "scientific_revision": (SCHEMA, "sequential_reviewed_scientific_revision", "sequential_scientific_revision_candidate", "revision_id base_snapshot_manifest_record base_code_records code_records unchanged_code_records changed_code_records source_identity_without_config_sha256 scientific_execution_core_sha256 round_contract regression_records streaming_contract_records"),
    "transferability": (SCHEMA, "sequential_reviewed_transferability", "sequential_transferability_candidate", "scientific_revision_record scientific_execution_core_sha256 decisions"),
    "resource_plan": (SCHEMA, "sequential_reviewed_resource_plan", "sequential_resource_plan_candidate", "scientific_revision_record transferability_record scientific_execution_core_sha256 enforcement_record measurement_records stages node_hours_requested_upper_bound cpu_hours_requested_upper_bound cpu_hours_accepted_ceiling output_bytes_upper_bound file_count_upper_bound io_pressure_assessment capacity_limitations"),
    "resource_assessment": (SCHEMA, "sequential_reviewed_resource_assessment", "sequential_resource_assessment_candidate", "error_count full_stage_actual_measured resources_approved scientific_execution_core_sha256 final_code_records_sha256 release_config_record scientific_revision_record transferability_record resource_plan_record observations structural_bounds estimates unresolved_components component_coverage seed_compatibility_record enforcement_record"),
    "RELEASE": (SCHEMA, "sequential_production_release", "sequential_production_release_candidate", "release_id requested_production_ready config_record source_identity_sha256 scientific_execution_core_sha256 code_records_sha256 round_contract resource_plan_record resource_assessment_record scientific_revision_record transferability_record environment_record deployment_receipt_record"),
}
REVIEW_CHECKS = {
    "scientific_revision": {"identity", "preserved_base_bytes", "complete_before_after", "scientific_invariants", "source_seed_lineage", "streaming_barriers", "parent_only_freeze", "regression"},
    "transferability": {"identity", "original_measurement_lineage", "transfer_limits", "seed_offsets"},
    "resource_plan": {"identity", "measurement_scope", "resource_limits", "full_history_memory_io"},
    "resource_assessment": {"identity", "observations_vs_bounds", "production_seed_compatibility", "full_history_memory_io", "unknown_disposition", "enforced_ceilings"},
    "RELEASE": {"identity", "code_review", "resources", "environment", "guarded_deployment"},
}


def contained_records(value):
    if type(value) is dict:
        if set(value) == {"path", "sha256", "bytes"}:
            yield record_shape(value)
        else:
            for item in value.values():
                yield from contained_records(item)
    elif type(value) is list:
        for item in value:
            yield from contained_records(item)


def forbid_later_records(value, forbidden):
    for record in contained_records(value):
        path = record["path"]
        if path in forbidden or path == MANIFEST_PATH or path in (LOG + "/submission_claim.json", LOG + "/submission_admission_claim.json", LOG + "/submission_bootstrap_claim.json") or path.startswith(LOG + "/submissions/"):
            raise ValueError("evidence graph references itself or a future submission/release object")


def reviewed_candidate(wrapper_record, kind, read_bytes, prior_records=()):
    """Review subject is whole candidate bytes, never the wrapper being built."""
    version, wrapper_kind, candidate_kind, extra = WRAPPERS[kind]
    if wrapper_record["path"] != RELEASE_ROOT + "/" + kind + ".json":
        raise ValueError("foreign reviewed-wrapper owner")
    wrapper = exact(load_record(wrapper_record, read_bytes), "schema_version kind candidate_record review_record", "accepted wrapper")
    if (wrapper["schema_version"], wrapper["kind"]) != (version, wrapper_kind):
        raise ValueError("wrong accepted wrapper")
    candidate_record, review_record = wrapper["candidate_record"], wrapper["review_record"]
    if candidate_record["path"] != RELEASE_ROOT + "/" + kind + ".candidate.json" or review_record["path"] != RELEASE_ROOT + "/" + kind + ".review.json":
        raise ValueError("candidate/review owner changed")
    candidate = exact(load_record(candidate_record, read_bytes), "schema_version kind " + extra, "candidate")
    ordered = tuple(WRAPPERS)
    forbidden_candidates = {RELEASE_ROOT + "/" + k + suffix for k in ordered[ordered.index(kind):] for suffix in (".json", ".candidate.json", ".review.json")}
    forbid_later_records(candidate, forbidden_candidates)
    review = exact(load_record(review_record, read_bytes), "schema_version kind subject_kind subject_record reviewer_role check_contract_version status error_count errors checks evidence_records created_at_utc", "independent review")
    if (candidate["schema_version"], candidate["kind"]) != (version, candidate_kind) or review["schema_version"] != SCHEMA or review["kind"] != "sequential_candidate_review" or review["subject_kind"] != candidate_kind or review["subject_record"] != candidate_record:
        raise ValueError("review subject does not bind whole candidate")
    if review["status"] != "pass" or type(review["error_count"]) is not int or review["error_count"] != 0 or review["errors"] != [] or not review["reviewer_role"] or review["check_contract_version"] != SCHEMA:
        raise ValueError("independent review did not pass")
    if type(review["checks"]) is not dict or set(review["checks"]) != REVIEW_CHECKS[kind] or any(x is not True for x in review["checks"].values()):
        raise ValueError("review omitted a mandatory named check")
    allowed = [candidate_record, *contained_records(candidate), *prior_records]
    forbidden = {wrapper_record["path"], review_record["path"]}
    if type(review["evidence_records"]) is not list:
        raise ValueError("review evidence must be explicit")
    for item in review["evidence_records"]:
        if item["path"] in forbidden or item not in allowed:
            raise ValueError("review references self, wrapper or non-ancestor evidence")
        load_bytes(item, read_bytes)
    return candidate


def verify_base_snapshot(revision, read_bytes):
    record = revision["base_snapshot_manifest_record"]
    if record["path"] != SNAPSHOT_PATH or record["sha256"] != SNAPSHOT_SHA:
        raise ValueError("scientific revision must preserve the independently pinned 16-file snapshot")
    snapshot = load_record(record, read_bytes)
    if snapshot["unique_preserved_file_count"] != 16 or len(snapshot["entries"]) != 16 or snapshot["original_files_modified"] is not False or snapshot["base_code_records"] != revision["base_code_records"]:
        raise ValueError("base snapshot inventory changed")
    if [r["path"] for r in revision["base_code_records"]] != list(BASE_CODE):
        raise ValueError("all twelve pre-revision modules must be preserved")
    old = {}
    for entry in snapshot["entries"]:
        original, saved = entry["original"], entry["preserved"]
        record_shape(original); record_shape(saved)
        if original["path"] in old or saved["path"] != str(PurePosixPath(SNAPSHOT_PATH).parent) + "/files/" + original["path"] or any(saved[k] != original[k] for k in ("sha256", "bytes")):
            raise ValueError("original-to-preserved-byte mapping changed")
        old[original["path"]] = load_bytes(saved, read_bytes)
    if any(r["path"] not in old or hashlib.sha256(old[r["path"]]).hexdigest() != r["sha256"] for r in revision["base_code_records"] + [snapshot["base_config_record"]]):
        raise ValueError("snapshot does not preserve every declared original")
    for path in UNCHANGED_CODE:
        if read_bytes(path) != old[path]:
            raise ValueError("unchanged numerical/source module modified: " + path)
    if read_bytes(BASE_CONFIG) != old[BASE_CONFIG]:
        raise ValueError("preparation configuration must stay byte-identical")
    config = artifacts._decode(old[BASE_CONFIG])
    pin = config["source"]["frozen_dependencies"]
    raw = read_bytes(pin["path"])
    if hashlib.sha256(raw).hexdigest() != pin["sha256"]:
        raise ValueError("frozen71 manifest changed")
    dependencies = artifacts._decode(raw)["scientific_code_records"]
    if len(dependencies) != 71 or len({r["path"] for r in dependencies}) != 71:
        raise ValueError("frozen71 inventory changed")
    for record in dependencies:
        load_bytes(record, read_bytes)
    return old


def validate_resources(resources):
    if type(resources) is not dict or set(resources) != set(STAGES):
        raise ValueError("resources require exact eight stages")
    for stage, value in resources.items():
        exact(value, "workers requested_cpus_per_task accepted_cpus_min accepted_cpus_max nodes ntasks memory_mib wall_seconds partition array_concurrency exclusive_node requeue", "stage resources")
        for key in ("workers", "requested_cpus_per_task", "accepted_cpus_min", "accepted_cpus_max", "nodes", "ntasks", "memory_mib", "wall_seconds"):
            positive(value[key], key)
        if not value["workers"] <= value["requested_cpus_per_task"] <= value["accepted_cpus_min"] <= value["accepted_cpus_max"] or value["nodes"] != 1 or value["ntasks"] != 1 or value["wall_seconds"] % 60 or type(value["exclusive_node"]) is not bool or value["requeue"] is not False:
            raise ValueError("unreviewed resource shape or time rounding")
        if not isinstance(value["partition"], str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", value["partition"]):
            raise ValueError("unsafe partition")
        if stage in ARRAY_STAGES:
            if positive(value["array_concurrency"], "array concurrency") > task_count(stage):
                raise ValueError("array concurrency exceeds packed task count")
        elif value["array_concurrency"] is not None:
            raise ValueError("serial stage has an array concurrency")
    return resources


def validate_capacity(capacity, resources, already_submitted=0):
    """Use fully resolved user/account/QOS limits, not historical defaults."""
    validate_resources(resources)
    exact(capacity, "user account cluster qos effective_limits_resolved quota_scopes running_account_cpus account_cpu_limit running_account_nodes account_node_limit running_account_jobs account_job_limit partitions evidence_records", "capacity")
    if capacity["user"] != "t6s009077" or capacity["effective_limits_resolved"] is not True or not capacity["quota_scopes"]:
        raise ValueError("current effective quotas are unresolved")
    for key in ("account", "cluster", "qos"):
        if not isinstance(capacity[key], str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", capacity[key]):
            raise ValueError("scheduler identity is not explicit")
    positive(already_submitted, "already submitted", 0)
    if already_submitted not in (0, TASK_SLOTS):
        raise ValueError("only complete held DAG may be revalidated")
    for scope in capacity["quota_scopes"]:
        exact(scope, "scope current_submitted max_submit", "quota scope")
        positive(scope["current_submitted"], "current submissions", 0)
        if scope["current_submitted"] < already_submitted or scope["current_submitted"] + TASK_SLOTS - already_submitted > positive(scope["max_submit"], "MaxSubmit"):
            raise ValueError("complete 48-task chain exceeds MaxSubmit")
    headroom = positive(capacity["account_cpu_limit"], "account CPU limit") - positive(capacity["running_account_cpus"], "running CPUs", 0)
    node_room = positive(capacity["account_node_limit"], "account node limit") - positive(capacity["running_account_nodes"], "running nodes", 0)
    job_room = positive(capacity["account_job_limit"], "account job limit") - positive(capacity["running_account_jobs"], "running jobs", 0)
    for stage, request in resources.items():
        partition = capacity["partitions"].get(request["partition"])
        exact(partition, "active node_cpus node_memory_mib memory_limit max_time_state max_time_seconds account_allowed qos_allowed", "partition admission")
        if any(partition[k] is not True for k in ("active", "account_allowed", "qos_allowed")):
            raise ValueError("inactive or unauthorized partition")
        for field in ("node_cpus", "node_memory_mib"):
            positive(partition[field], field)
        if partition["max_time_state"] == "finite":
            positive(partition["max_time_seconds"], "effective wall limit")
            if request["wall_seconds"] > partition["max_time_seconds"]:
                raise ValueError("stage wall time exceeds current resource headroom")
        elif partition["max_time_state"] != "unlimited" or partition["max_time_seconds"] is not None:
            raise ValueError("effective wall limit is unknown or inconsistent")
        memory_limit = exact(partition["memory_limit"], "scope state mib", "partition memory limit")
        if memory_limit["scope"] not in ("cpu", "node"):
            raise ValueError("partition memory scope is unknown")
        if memory_limit["state"] == "finite":
            cap = positive(memory_limit["mib"], "partition memory cap")
            # An accepted CPU ceiling is not permission for silent CPU rounding.
            allowed_memory = cap * (request["requested_cpus_per_task"] if memory_limit["scope"] == "cpu" else 1)
            if request["memory_mib"] > allowed_memory:
                raise ValueError("memory request exceeds explicit CPU/node memory cap")
        elif memory_limit["state"] != "unlimited" or memory_limit["mib"] is not None:
            raise ValueError("partition memory limit is unknown or inconsistent")
        count = request["array_concurrency"] if stage in ARRAY_STAGES else 1
        if request["accepted_cpus_max"] > partition["node_cpus"] or request["memory_mib"] > partition["node_memory_mib"] or request["accepted_cpus_max"] * count > headroom or count > min(node_room, job_room):
            raise ValueError("stage allocation/concurrency exceeds current resource headroom")
    return capacity


def task_count(stage):
    """Physical scheduler slots, separate from the unchanged 36 scientific chunks."""
    if stage not in STAGES:
        raise ValueError("invalid stage")
    if stage in ("B_compute", "C_compute"):
        return 12
    return 10 if stage in ARRAY_STAGES else 1


def assigned_chunks(stage, array_task_id):
    if stage not in ARRAY_STAGES or type(array_task_id) is not int or not 0 <= array_task_id < task_count(stage):
        raise ValueError("invalid packed array task")
    return list(range(array_task_id, CHUNKS, task_count(stage)))


def task_for_chunk(stage, chunk):
    if stage not in ARRAY_STAGES or type(chunk) is not int or not 0 <= chunk < CHUNKS:
        raise ValueError("invalid scientific stage/chunk")
    return chunk % task_count(stage)


def logical_tasks(stage, job_id):
    """Slurm array identities, not the more numerous scientific work units."""
    if stage not in STAGES or not isinstance(job_id, str) or not re.fullmatch(r"[1-9][0-9]*", job_id):
        raise ValueError("invalid actual stage/JobId")
    return [job_id + "_" + str(i) for i in range(task_count(stage))] if stage in ARRAY_STAGES else [job_id]


def stage_graph():
    return [{"stage": stage, "kind": "array" if stage in ARRAY_STAGES else "serial", "task_count": task_count(stage), "logical_work_count": CHUNKS if stage in ARRAY_STAGES else 1, "array_task_ids": list(range(task_count(stage))) if stage in ARRAY_STAGES else [], "chunk_groups": [assigned_chunks(stage, j) for j in range(task_count(stage))] if stage in ARRAY_STAGES else [], "afterok_stage": STAGES[i - 1] if i else None, "submit_held": i == 0, "kill_on_invalid_dependency": i > 0} for i, stage in enumerate(STAGES)]


def check_task_snapshot(snapshot, job, capacity, *, running=False):
    """Normalized scheduler evidence retains actual physical and logical IDs."""
    exact(snapshot, "logical_job_id physical_job_id array_job_id array_task_id user account partition qos state reason num_nodes num_tasks cpus_per_task total_cpus memory_value memory_unit memory_scope normalized_memory_mib time_limit_seconds work_dir stdout_path stderr_path command_path dependency_raw dependency_ids requeue restart_count batch_host node_list observed_at_utc raw_evidence_record", "scheduler task")
    stage, identifier = job["stage"], job["submission_job_id"]
    tasks = logical_tasks(stage, identifier)
    if snapshot["logical_job_id"] not in tasks or snapshot["user"] != "t6s009077" or snapshot["account"] != capacity["account"] or snapshot["qos"] != capacity["qos"]:
        raise ValueError("actual scheduler task/account identity differs")
    array = stage in ARRAY_STAGES
    if array:
        index = positive(snapshot["array_task_id"], "array index", 0)
        if index >= task_count(stage) or snapshot["array_job_id"] != identifier or snapshot["logical_job_id"] != identifier + "_" + str(index):
            raise ValueError("wrong ArrayJobId/ArrayTaskId")
    elif snapshot["array_job_id"] is not None or snapshot["array_task_id"] is not None:
        raise ValueError("serial allocation has array identity")
    physical = snapshot["physical_job_id"]
    if physical is not None and (not isinstance(physical, str) or not re.fullmatch(r"[1-9][0-9]*", physical)):
        raise ValueError("invalid physical JobId")
    if not array and physical != identifier:
        raise ValueError("serial physical JobId changed")
    if running and (physical is None or snapshot["state"] != "RUNNING"):
        raise ValueError("runtime requires real running allocation")
    if not running and snapshot["state"] != "PENDING":
        raise ValueError("held DAG must not run before acceptance")
    if not running and stage == "preflight" and snapshot["reason"] != "JobHeldUser":
        raise ValueError("preflight is not demonstrably user-held")
    req = job["requested_resources"]
    for key in ("num_nodes", "num_tasks", "cpus_per_task", "total_cpus", "normalized_memory_mib", "time_limit_seconds"):
        positive(snapshot[key], key)
    if snapshot["partition"] != req["partition"] or snapshot["num_nodes"] != 1 or snapshot["num_tasks"] != 1 or snapshot["cpus_per_task"] != req["requested_cpus_per_task"] or not req["accepted_cpus_min"] <= snapshot["total_cpus"] <= req["accepted_cpus_max"] or snapshot["normalized_memory_mib"] != req["memory_mib"] or snapshot["time_limit_seconds"] != req["wall_seconds"]:
        raise ValueError("actual CPU/memory/time/node allocation differs")
    if snapshot["memory_scope"] != "node" or snapshot["memory_unit"] != "MiB" or snapshot["memory_value"] != req["memory_mib"]:
        raise ValueError("unsupported/ambiguous scheduler memory normalization")
    if snapshot["work_dir"] != REMOTE_ROOT or snapshot["command_path"] != REMOTE_ROOT + "/" + CODE[-1] or snapshot["requeue"] is not False or type(snapshot["restart_count"]) is not int or snapshot["restart_count"] != 0:
        raise ValueError("scheduler workdir/script/requeue changed")
    replacements = {"%A": identifier, "%a": str(snapshot["array_task_id"]), "%j": physical or identifier}
    for key, template in (("stdout_path", job["stdout_template"]), ("stderr_path", job["stderr_template"])):
        for a, b in replacements.items():
            template = template.replace(a, b)
        if snapshot[key] != template:
            raise ValueError("scheduler log path changed")
    if not running and snapshot["dependency_ids"] != job["dependency_job_ids"]:
        raise ValueError("scheduler did not accept exact afterok dependencies")
    if type(snapshot["dependency_ids"]) is not list or len(set(snapshot["dependency_ids"])) != len(snapshot["dependency_ids"]) or not set(snapshot["dependency_ids"]).issubset(job["dependency_job_ids"]):
        raise ValueError("foreign or repeated runtime dependency")
    if snapshot["dependency_ids"] and not snapshot["dependency_raw"].startswith("afterok:"):
        raise ValueError("non-afterok dependency")
    record_shape(snapshot["raw_evidence_record"])
    return snapshot


def require_scheduler_prerequisites(jobs, stage, accounting):
    index = STAGES.index(stage)
    if index == 0:
        return []
    previous = jobs[index - 1]
    expected = logical_tasks(previous["stage"], previous["submission_job_id"])
    rows = {r["logical_job_id"]: r for r in accounting}
    if len(rows) != len(accounting):
        raise ValueError("duplicate accounting record")
    parent = previous["submission_job_id"]
    if previous["stage"] in ARRAY_STAGES and parent in rows:
        expected = expected + [parent]
    for identifier in expected:
        row = rows.get(identifier)
        if row is None or row.get("state") != "COMPLETED" or row.get("exit_code") != "0:0":
            raise ValueError("missing successful scheduler prerequisite " + identifier)
    return [rows[i] for i in expected]


def allocation_bounds(resources, snapshots=None):
    """Requested ceilings are not measured costs or an ETA."""
    validate_resources(resources)
    counts = {s: task_count(s) for s in STAGES}
    node = sum(counts[s] * resources[s]["wall_seconds"] for s in STAGES) / 3600
    requested = sum(counts[s] * resources[s]["wall_seconds"] * resources[s]["requested_cpus_per_task"] for s in STAGES) / 3600
    ceiling = sum(counts[s] * resources[s]["wall_seconds"] * resources[s]["accepted_cpus_max"] for s in STAGES) / 3600
    actual = None if snapshots is None else sum(x["total_cpus"] * x["time_limit_seconds"] for x in snapshots) / 3600
    return {"node_hours_requested_upper_bound": node, "cpu_hours_requested_upper_bound": requested, "cpu_hours_accepted_ceiling": ceiling, "accepted_allocation_cpu_hours_upper_bound": actual}


def verify_runtime_identity(bundle, claim_record, receipt_record, accepted_record, authorization_record, current, accounting, environment, stage, chunk, read_bytes):
    """Scheduler identity only; run.py ALSO checks scientific gates.

    Returns fields for enter_stage's exclusive stage claim. This verifier itself
    performs no publication or numerical work and cannot substitute scheduler
    success for B/C scientific acceptance.
    """
    if stage not in STAGES or (stage in ARRAY_STAGES and (type(chunk) is not int or not 0 <= chunk < CHUNKS)) or (stage not in ARRAY_STAGES and chunk is not None):
        raise ValueError("invalid runtime stage/chunk")
    if claim_record["path"] != LOG + "/submission_claim.json":
        raise ValueError("not the global exclusive submission claim")
    claim = exact(load_record(claim_record, read_bytes), "schema_version kind attempt_id created_at_utc remote_target remote_root manifest_record release_record resource_plan_record code_records_sha256 environment_record deployment_receipt_record stage_graph_sha256 stage_names task_slots submission_receipt_path accepted_marker_path release_authorization_path submission_events_root submitter_record release_metadata_transfer_receipt_record", "submission claim")
    if claim["schema_version"] != SCHEMA or claim["kind"] != "sequential_submission_claim" or not isinstance(claim["attempt_id"], str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", claim["attempt_id"]) or claim["remote_target"] != TARGET or claim["remote_root"] != REMOTE_ROOT or claim["stage_names"] != list(STAGES) or type(claim["task_slots"]) is not int or claim["task_slots"] != TASK_SLOTS:
        raise ValueError("claim identity/topology differs")
    attempt = LOG + "/submissions/" + claim["attempt_id"]
    for record, key, name in ((receipt_record, "submission_receipt_path", "submission.json"), (accepted_record, "accepted_marker_path", "accepted.json"), (authorization_record, "release_authorization_path", "release_authorization.json")):
        if record["path"] != attempt + "/" + name or claim[key] != record["path"]:
            raise ValueError("runtime attempt records do not have declared immutable owners")
    if claim["submission_events_root"] != attempt + "/events" or claim["manifest_record"] != bundle["manifest_record"] or claim["release_record"] != bundle["manifest"]["release_record"] or claim["code_records_sha256"] != bundle["code_records_sha256"] or claim["release_metadata_transfer_receipt_record"] != bundle["metadata_record"]:
        raise ValueError("claim not bound to the verified release/manifest/M1")
    for key in ("resource_plan_record", "environment_record", "deployment_receipt_record"):
        if claim[key] != bundle["release"][key]:
            raise ValueError("claim changed a release prerequisite")
    receipt = exact(load_record(receipt_record, read_bytes), "schema_version kind attempt_id status claim_record manifest_record release_record resource_plan_record code_records_sha256 environment_record deployment_receipt_record cluster quota_snapshot_records stage_graph jobs submission_event_records acceptance_evidence_records task_slots allocation_upper_bounds created_at_utc automatic_followup completion_contract", "submission receipt")
    marker = exact(load_record(accepted_record, read_bytes), "schema_version kind status attempt_id claim_record submission_receipt_record manifest_record release_record code_records_sha256 stage_job_ids task_slots created_at_utc", "accepted marker")
    authorization = exact(load_record(authorization_record, read_bytes), "schema_version kind attempt_id accepted_marker_record submission_receipt_record claim_record manifest_record preflight_job_id command_arguments revalidated_admission_records created_at_utc", "release authorization")
    for record in (receipt, marker, authorization):
        if record["schema_version"] != SCHEMA or record["attempt_id"] != claim["attempt_id"] or record["claim_record"] != claim_record or record["manifest_record"] != bundle["manifest_record"]:
            raise ValueError("accepted attempt binding changed")
    if receipt["kind"] != "sequential_submission_receipt" or marker["kind"] != "sequential_submission_accepted" or authorization["kind"] != "sequential_release_authorization" or receipt["status"] != "accepted_held" or marker["status"] != "accepted_held" or marker["submission_receipt_record"] != receipt_record or authorization["submission_receipt_record"] != receipt_record or authorization["accepted_marker_record"] != accepted_record:
        raise ValueError("missing complete accepted-held receipt and release authority")
    for record in (receipt, marker):
        if record["release_record"] != claim["release_record"] or record["code_records_sha256"] != claim["code_records_sha256"] or type(record["task_slots"]) is not int or record["task_slots"] != TASK_SLOTS:
            raise ValueError("accepted marker/receipt changed release or task count")
    if receipt["stage_graph"] != stage_graph() or artifacts.json_sha256(receipt["stage_graph"]) != claim["stage_graph_sha256"]:
        raise ValueError("submitted stage graph changed")
    jobs = receipt["jobs"]
    if receipt["cluster"] != bundle["environment"]["scheduler_cluster"] or any(j["account"] != bundle["environment"]["scheduler_account"] for j in jobs):
        raise ValueError("runtime cluster/account differs from reviewed environment")
    if [j["stage"] for j in jobs] != list(STAGES) or len({j["submission_job_id"] for j in jobs}) != 8 or marker["stage_job_ids"] != {j["stage"]: j["submission_job_id"] for j in jobs}:
        raise ValueError("incomplete or changed eight-stage identity map")
    for index, job in enumerate(jobs):
        exact(job, "stage submission_job_id array_task_ids logical_task_ids dependency_job_ids dependency_kind job_name requested_resources command_arguments script_record work_dir stdout_template stderr_template exported_contract account partition acceptance_records", "submitted job")
        if job["logical_task_ids"] != logical_tasks(job["stage"], job["submission_job_id"]) or job["array_task_ids"] != (list(range(task_count(job["stage"]))) if job["stage"] in ARRAY_STAGES else []) or job["dependency_job_ids"] != ([jobs[index - 1]["submission_job_id"]] if index else []) or job["dependency_kind"] != ("afterok" if index else None) or job["requested_resources"] != bundle["resources"][job["stage"]]:
            raise ValueError("accepted job has incomplete array/edge/resource mapping")
    first = jobs[0]["submission_job_id"]
    if authorization["preflight_job_id"] != first or authorization["command_arguments"] != ["scontrol", "release", first] or not authorization["revalidated_admission_records"]:
        raise ValueError("authorization does not release exactly the held preflight")
    for item in receipt["quota_snapshot_records"] + receipt["acceptance_evidence_records"] + authorization["revalidated_admission_records"]:
        load_bytes(item, read_bytes)
    job = jobs[STAGES.index(stage)]
    qos = [a[len("--qos="):] for a in job["command_arguments"] if a.startswith("--qos=")]
    if len(qos) != 1:
        raise ValueError("accepted command has no unique QOS")
    if qos[0] != bundle["environment"]["scheduler_qos"]:
        raise ValueError("runtime QOS differs from reviewed environment")
    array_task = task_for_chunk(stage, chunk) if chunk is not None else None
    expected_logical = job["submission_job_id"] + ("_" + str(array_task) if chunk is not None else "")
    if current["logical_job_id"] != expected_logical:
        raise ValueError("allocation belongs to a different stage/chunk")
    check_task_snapshot(current, job, {"account": job["account"], "qos": qos[0]}, running=True)
    load_bytes(current["raw_evidence_record"], read_bytes)
    if environment.get("SLURM_JOB_ID") != current["physical_job_id"] or environment.get("SEQ_ATTEMPT_ID") != claim["attempt_id"] or environment.get("SEQ_STAGE") != stage or environment.get("SEQ_CLAIM_SHA256") != claim_record["sha256"] or environment.get("SEQ_MANIFEST_SHA256") != bundle["manifest_record"]["sha256"] or environment.get("SEQ_MANIFEST_PATH") != bundle["manifest_record"]["path"]:
        raise ValueError("environment and actual allocation/accepted export disagree")
    if environment.get("SEQ_METADATA_PATH") != bundle["metadata_record"]["path"] or environment.get("SEQ_METADATA_SHA256") != bundle["metadata_record"]["sha256"]:
        raise ValueError("environment metadata transfer identity differs")
    if chunk is None:
        if any(environment.get(k) is not None for k in ("SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID")):
            raise ValueError("serial task contains array environment")
    elif environment.get("SLURM_ARRAY_JOB_ID") != job["submission_job_id"] or environment.get("SLURM_ARRAY_TASK_ID") != str(array_task):
        raise ValueError("physical/logical array identity differs")
    prerequisites = require_scheduler_prerequisites(jobs, stage, accounting)
    for row in prerequisites:
        if row.get("user") != "t6s009077" or row.get("account") != job["account"]:
            raise ValueError("predecessor accounting belongs to another owner/account")
        load_bytes(row["raw_evidence_record"], read_bytes)
    if environment.get("SEQ_ENFORCEMENT_PATH") != bundle["enforcement_record"]["path"] or environment.get("SEQ_ENFORCEMENT_SHA256") != bundle["enforcement_record"]["sha256"] or environment.get("SEQ_BOOTSTRAP_AS_BYTES") != str(bundle["enforcement"]["stage_limits"][stage]["bootstrap_address_space_bytes"]):
        raise ValueError("runtime enforcement export differs from immutable release")
    bootstrap_record, _ = _read_named_record(environment.get("SEQ_BOOTSTRAP_RECORD_PATH"), read_bytes)
    if bootstrap_record["sha256"] != environment.get("SEQ_BOOTSTRAP_RECORD_SHA256"):
        raise ValueError("bootstrap receipt export changed")
    bootstrap = verify_bootstrap_receipt(bundle, bootstrap_record, stage, array_task, read_bytes, physical_job_id=current["physical_job_id"])
    if bootstrap["attempt_id"] != claim["attempt_id"] or bootstrap["logical_job_id"] != expected_logical:
        raise ValueError("bootstrap belongs to a different accepted attempt/allocation")
    check_task_snapshot(bootstrap["current_allocation"], job, {"account": job["account"], "qos": qos[0]}, running=True)
    return {"attempt_id": claim["attempt_id"], "stage": stage, "chunk_index": chunk, "logical_job_id": expected_logical, "physical_job_id": current["physical_job_id"], "array_job_id": current["array_job_id"], "array_task_id": current["array_task_id"], "manifest_record": bundle["manifest_record"], "release_record": claim["release_record"], "submission_receipt_record": receipt_record, "accepted_marker_record": accepted_record, "release_authorization_record": authorization_record, "runtime_snapshot_record": current["raw_evidence_record"], "code_records_sha256": claim["code_records_sha256"], "expected_prerequisites": [r["logical_job_id"] for r in prerequisites], "enforcement_record": bundle["enforcement_record"], "bootstrap_record": bootstrap_record}


RESOURCE_COMPONENTS = frozenset(("B_initial", "B_rounds", "B_audit", "C_initial", "C_rounds", "C_audit", "rescue", "complete_history_memory_io", "row_checkpoint_io", "freeze_aggregate_io", "parent_freeze_residency"))

ENFORCEMENT_SCHEMA = "1.0"
PUBLICATION_CLASSES = ("scientific_success", "scientific_failure", "stage_claim", "stage_gate", "submission_guard_and_claim", "submission_events_and_outcome", "raw_scheduler_observations", "allocation_control_and_final_receipt", "application_streams", "bootstrap_budget_claims", "retained_failure_temporary")
BASE_STAGE_LIMITS = "job_memory_bytes parent_freeze_peak_bytes parent_residual_bytes worker_peak_bytes margin_bytes disk_bytes wall_seconds"
STAGE_LIMITS = BASE_STAGE_LIMITS + " bootstrap_address_space_bytes science_address_space_bytes supervisor_address_space_bytes effective_tree_memory_bytes effective_tree_swap_bytes application_stdout_bytes application_stderr_bytes control_bytes shutdown_grace_seconds role_process_count_premise memory_overshoot_bytes swap_overshoot_bytes cgroup_coverage_evidence_records"
SUBMISSION_LIMITS = "bootstrap_address_space_bytes command_stdout_bytes command_stderr_bytes read_bytes_max write_bytes_max command_count_max raw_observation_count_max partition_rows_max accounting_rows_max shutdown_grace_seconds wall_seconds"


class ResourceBoundaryError(RuntimeError):
    """A terminal owned resource failure; never a clipped successful result."""
    def __init__(self, message, observations=None):
        super().__init__(message)
        self.observations = observations or {}
        self.original_diagnostic_published = False
        self.scheduler_outcome_unknown = True


def validate_enforcement_shape(value):
    exact(value, "schema_version scientific_revision_record scientific_execution_core_sha256 transferability_record stage_limits publication_slots submission_limits failure_disposition external_storage_evidence_records", "enforcement")
    if value["schema_version"] != ENFORCEMENT_SCHEMA or not configuration.valid_digest(value["scientific_execution_core_sha256"]):
        raise ValueError("unsupported enforcement identity")
    record_shape(value["scientific_revision_record"]); record_shape(value["transferability_record"])
    if value["failure_disposition"] != "terminal_preserve_partial_unknown_no_retry":
        raise ValueError("resource failure disposition must remain explicit")
    exact(value["submission_limits"], SUBMISSION_LIMITS, "submission limits")
    for name, limit in value["submission_limits"].items():
        positive(limit, name)
    exact(value["publication_slots"], " ".join(PUBLICATION_CLASSES), "publication slot classes")
    for name, item in value["publication_slots"].items():
        exact(item, "max_count max_payload_bytes", name)
        positive(item["max_count"], name + " count"); positive(item["max_payload_bytes"], name + " bytes")
    exact(value["stage_limits"], " ".join(STAGES), "enforced stages")
    for stage, limits in value["stage_limits"].items():
        exact(limits, STAGE_LIMITS, "stage enforcement")
        for key, limit in limits.items():
            if key not in ("role_process_count_premise", "cgroup_coverage_evidence_records"):
                positive(limit, key, 0 if key in ("effective_tree_swap_bytes", "memory_overshoot_bytes", "swap_overshoot_bytes") else 1)
        roles = exact(limits["role_process_count_premise"], "supervisors science_parents workers helpers reserve total", "process count premise")
        for name, count in roles.items():
            positive(count, name, 0 if name in ("workers", "helpers", "reserve") else 1)
        if roles["supervisors"] != 1 or roles["science_parents"] != 1 or roles["total"] != sum(roles[k] for k in roles if k != "total"):
            raise ValueError("process/tree coverage premise is incomplete")
        if limits["supervisor_address_space_bytes"] != limits["bootstrap_address_space_bytes"] or limits["science_address_space_bytes"] > limits["bootstrap_address_space_bytes"]:
            raise ValueError("hard AS inheritance cannot be raised or restored")
        if limits["effective_tree_memory_bytes"] + limits["memory_overshoot_bytes"] > limits["job_memory_bytes"]:
            raise ValueError("memory containment exceeds requested memory")
        for key in ("cgroup_coverage_evidence_records",):
            if type(limits[key]) is not list or not limits[key]:
                raise ValueError("actual tree containment needs prior coverage evidence")
            for record in limits[key]:
                record_shape(record)
    if type(value["external_storage_evidence_records"]) is not list or not value["external_storage_evidence_records"]:
        raise ValueError("external scheduler streams and storage backstop are unresolved")
    for record in value["external_storage_evidence_records"]:
        record_shape(record)
    needed = {"scientific_success": 171398, "scientific_failure": 124276, "stage_claim": 148, "stage_gate": 148, "submission_guard_and_claim": 2, "submission_events_and_outcome": 79, "raw_scheduler_observations": 449 + 2 * value["submission_limits"]["partition_rows_max"], "allocation_control_and_final_receipt": 144, "application_streams": 96, "bootstrap_budget_claims": 197}
    if any(value["publication_slots"][name]["max_count"] < count for name, count in needed.items()):
        raise ValueError("reviewed count omits possible publication owners")
    temporary = value["publication_slots"]["retained_failure_temporary"]
    if temporary["max_count"] < sum(needed.values()) or temporary["max_payload_bytes"] < max(v["max_payload_bytes"] for k, v in value["publication_slots"].items() if k != "retained_failure_temporary"):
        raise ValueError("retained temporary reserve omits an admitted publication")
    return value


def validate_enforcement(record, value, revision_record, transfer_record, core_sha, resources, read):
    if record["path"] != RELEASE_ROOT + "/enforcement.json":
        raise ValueError("enforcement has no exact immutable release owner")
    validate_enforcement_shape(value)
    if value["scientific_revision_record"] != revision_record or value["transferability_record"] != transfer_record or value["scientific_execution_core_sha256"] != core_sha:
        raise ValueError("enforcement revision/transfer/core differs")
    forbidden = {record["path"], RELEASE_CONFIG, *(RELEASE_ROOT + "/" + name + suffix for name in ("resource_plan", "resource_assessment", "RELEASE") for suffix in (".json", ".candidate.json", ".review.json")), RELEASE_ROOT + "/D1.json", RELEASE_ROOT + "/M1.json"}
    forbid_later_records(value, forbidden)
    for stage in STAGES:
        limits = value["stage_limits"][stage]
        validate_stage_ceiling(limits, resources[stage])
        if limits["role_process_count_premise"]["workers"] < resources[stage]["workers"]:
            raise ValueError("declared process coverage omits workers")
        for item in limits["cgroup_coverage_evidence_records"]:
            proof = load_record(item, read)
            if proof.get("kind") != "sequential_tree_containment_evidence" or proof.get("status") != "pass" or type(proof.get("error_count")) is not int or proof["error_count"] != 0 or proof.get("controller") != "cgroup_v2" or proof.get("covers_supervisor_science_workers_helpers") is not True or proof.get("covers_threads_and_helper_tids") is not True or proof.get("no_uncontrolled_migration_or_limit_changes") is not True or proof.get("effective_tree_memory_bytes") != limits["effective_tree_memory_bytes"] or proof.get("effective_tree_swap_bytes") != limits["effective_tree_swap_bytes"] or proof.get("role_process_count_premise") != limits["role_process_count_premise"] or proof.get("memory_overshoot_bytes") != limits["memory_overshoot_bytes"] or proof.get("swap_overshoot_bytes") != limits["swap_overshoot_bytes"] or not proof.get("evidence_records"):
                raise ValueError("tree memory/swap coverage is not independently established")
            forbid_later_records(proof, forbidden)
            for evidence in proof["evidence_records"]:
                load_bytes(evidence, read)
    for item in value["external_storage_evidence_records"]:
        proof = load_record(item, read)
        if proof.get("kind") != "sequential_external_storage_evidence" or proof.get("status") != "pass" or type(proof.get("error_count")) is not int or proof["error_count"] != 0 or any(proof.get(k) is not True for k in ("scheduler_streams_bounded", "project_storage_bounded", "quota_charge_scope_verified", "covers_owned_runtime_scratch", "covers_allocated_space_and_directory_overhead")) or not proof.get("evidence_records"):
            raise ValueError("scheduler-owned streams/project storage are not contained")
        for key in ("capacity_bytes", "capacity_inodes", "external_usage_bytes_upper_bound", "external_usage_inodes_upper_bound"):
            positive(proof.get(key), key)
        forbid_later_records(proof, forbidden)
        for evidence in proof["evidence_records"]:
            load_bytes(evidence, read)
    return value


def allocation_owner(attempt, stage, task):
    if not isinstance(attempt, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", attempt):
        raise ValueError("invalid allocation attempt")
    if stage in ARRAY_STAGES:
        assigned_chunks(stage, task)
        suffix = str(task)
    elif stage in STAGES and task is None:
        suffix = "serial"
    else:
        raise ValueError("invalid allocation owner")
    return LOG + "/submissions/" + attempt + "/allocations/" + stage + "_" + suffix


def observation_owner(attempt, role, stage=None, chunk=None, allocation=None):
    if role == "submission" and stage is None and chunk is None and allocation is None:
        owner = "submission"
    elif role == "allocation":
        owner = allocation_owner(attempt, stage, allocation).rsplit("/", 1)[1]
        owner = "allocation_" + owner
    elif role == "stage":
        if stage in ARRAY_STAGES:
            task_for_chunk(stage, chunk)
        elif stage not in STAGES or chunk is not None:
            raise ValueError("invalid observation stage")
        owner = "stage_" + stage + "_" + (str(chunk) if chunk is not None else "serial")
    else:
        raise ValueError("unknown observation owner")
    return LOG + "/submissions/" + attempt + "/scheduler_evidence/" + owner


def publication_policy(bundle, attempt_id, *, role, stage=None, chunk=None, allocation=None):
    """Enumerate exact destinations from a verified release, never a subtree glob."""
    enforcement = validate_enforcement_shape(bundle["enforcement"])
    record_shape(bundle["enforcement_record"])
    classes, slots, counts = enforcement["publication_slots"], {}, {}
    def add(path, category, cap=None):
        relative_path(path)
        if path in slots:
            raise ValueError("duplicate publication destination")
        cap = classes[category]["max_payload_bytes"] if cap is None else cap
        if cap > classes[category]["max_payload_bytes"]:
            raise ValueError("owner byte cap exceeds reviewed publication class")
        slots[path] = positive(cap, "publication byte cap")
        counts[category] = counts.get(category, 0) + 1
    root = LOG + "/submissions/" + attempt_id
    if role == "submission":
        allocation_owner(attempt_id, "preflight", None)
        add(LOG + "/submission_admission_claim.json", "submission_guard_and_claim")
        add(LOG + "/submission_claim.json", "submission_guard_and_claim")
        for index, name in enumerate(STAGES):
            for offset, kind in enumerate(("invoke", "result")):
                add(root + "/events/" + f"{2*index+offset:03d}_{kind}_{name}.json", "submission_events_and_outcome")
        for index, kind in ((16, "release_invoke"), (17, "release_result")):
            add(root + "/events/" + f"{index:03d}_{kind}_preflight.json", "submission_events_and_outcome")
        for name in ("submission", "accepted", "release_authorization", "release_outcome"):
            add(root + "/" + name + ".json", "submission_events_and_outcome")
        for index in range(19):
            for suffix in (str(index) + "_stdout", str(index) + "_stderr", f"{index:03d}"):
                add(root + "/failure_" + suffix + ".json", "submission_events_and_outcome")
        raw_count = 106 + 2 * enforcement["submission_limits"]["partition_rows_max"]
    elif role == "allocation":
        owner = allocation_owner(attempt_id, stage, allocation)
        limits = enforcement["stage_limits"][stage]
        for name in ("bootstrap", "final", "overflow"):
            add(owner + "/" + name + ".json", "allocation_control_and_final_receipt", limits["control_bytes"])
        for stream in ("stdout", "stderr"):
            add(owner + "/application." + stream, "application_streams", limits["application_" + stream + "_bytes"])
        raw_count = 1
    elif role == "stage":
        observation_owner(attempt_id, role, stage, chunk)
        suffix = "_" + str(chunk) if chunk is not None else ""
        add(root + "/stage_claims/" + stage + suffix + ".json", "stage_claim")
        add(root + "/stage_claims/" + stage + suffix + "_failure.json", "scientific_failure")
        add(LOG + "/gates/" + stage + (f"_{chunk:02d}" if chunk is not None else "") + ".json", "stage_gate")
        if stage in ("B_compute", "C_compute", "B_audit", "C_audit"):
            base = OUTPUT + "/" + stage[0] + f"/chunk_{chunk:02d}"
            epochs = range(5) if stage.endswith("compute") else (None,)
            for epoch in epochs:
                prefix = base + (f"/epoch_{epoch:02d}" if epoch is not None else "/audit")
                for row in range(101):
                    for name, ext in (("row", ".json.gz"), ("task", ".json"), ("clock", ".json")):
                        add(prefix + f"/{name}_{row:03d}" + ext, "scientific_success")
                    for name in ("worker_failure", "failed_protocol"):
                        add(prefix + f"/{name}_{row:03d}.json", "scientific_failure")
                    if epoch is not None:
                        add(prefix + f"/checkpoint_{row:03d}.json", "scientific_success")
                        add(prefix + f"/failed_row_{row:03d}.json.gz", "scientific_failure")
                add(prefix + ("/epoch.json" if epoch is not None else "/audit.json"), "scientific_success")
                add(prefix + ("/failed_epoch.json" if epoch is not None else "/failed_audit.json"), "scientific_failure")
            if stage.endswith("compute"):
                add(base + "/epoch_04/rescue_selection.json.gz", "scientific_success")
                add(base + "/epoch_04/rescue_selection_failed.json.gz", "scientific_failure")
        elif stage == "freeze_all_B":
            add(OUTPUT + "/frozen_B.json.gz", "scientific_success")
        elif stage == "aggregate":
            for k in range(36):
                for row in range(101):
                    add(OUTPUT + f"/aggregate/chunk_{k:02d}/row_{row:03d}.json.gz", "scientific_success")
            add(OUTPUT + "/aggregate/summary.json.gz", "scientific_success")
        raw_count = 1 if stage == "preflight" else 2
    else:
        raise ValueError("unsupported publication role")
    raw_root = observation_owner(attempt_id, role, stage, chunk, allocation)
    if raw_count > enforcement["submission_limits"]["raw_observation_count_max"]:
        raise ValueError("raw observation count exceeds reviewed budget")
    for index in range(raw_count):
        add(raw_root + f"/{index:05d}.json", "raw_scheduler_observations")
    if any(count > classes[name]["max_count"] for name, count in counts.items()) or len(slots) > classes["retained_failure_temporary"]["max_count"]:
        raise ValueError("explicit publication owners exceed reviewed slot counts")
    identity = {"manifest_sha256": bundle["manifest_record"]["sha256"], "scientific_execution_core_sha256": artifacts.json_sha256(bundle["manifest"]["scientific_execution_core"]), "source_identity_sha256": artifacts.json_sha256(bundle["manifest"]["source_identity"]), "enforcement_record": bundle["enforcement_record"], "attempt_id": attempt_id, "stage": stage, "chunk_index": chunk}
    return artifacts.PublicationPolicy(identity, slots)


def require_address_space(expected=None, *, lower_to=None):
    if sys.platform != "linux":
        raise ResourceBoundaryError("hard address-space enforcement requires Linux")
    import resource
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    if type(soft) is not int or type(hard) is not int or soft <= 0 or hard <= 0 or soft > hard:
        raise ResourceBoundaryError("finite inherited soft/hard AS is missing")
    if expected is not None and (soft != positive(expected, "expected AS") or hard != expected):
        raise ResourceBoundaryError("inherited AS differs from immutable enforcement")
    if lower_to is not None:
        positive(lower_to, "child AS")
        if lower_to > hard:
            raise ResourceBoundaryError("child cannot raise inherited hard AS")
        resource.setrlimit(resource.RLIMIT_AS, (lower_to, lower_to))
        soft, hard = resource.getrlimit(resource.RLIMIT_AS)
        if (soft, hard) != (lower_to, lower_to):
            raise ResourceBoundaryError("child AS lowering was not applied")
    core = resource.getrlimit(resource.RLIMIT_CORE)
    if core != (0, 0):
        raise ResourceBoundaryError("core-file writes are not disabled by bootstrap")
    return {"soft_bytes": soft, "hard_bytes": hard, "core_soft_bytes": core[0], "core_hard_bytes": core[1]}


def _bounded_local_bytes(path, limit):
    positive(limit, "local read byte cap")
    with Path(path).open("rb") as stream:
        data = bytearray()
        while True:
            part = stream.read(min(65536, limit - len(data) + 1))
            if not part:
                return bytes(data)
            if len(data) + len(part) > limit:
                raise ResourceBoundaryError("local read byte cap exceeded")
            data.extend(part)


def submission_bootstrap(enforcement_path, sha, *, stage=None, science=False):
    """Pre-import stdlib admission; shell must already impose the finite hard limit."""
    if enforcement_path != RELEASE_ROOT + "/enforcement.json" or not configuration.valid_digest(sha):
        raise ValueError("exact enforcement path/SHA are required before capture")
    observed = require_address_space()
    path = artifacts._repo_path(configuration.ROOT / enforcement_path)
    raw = _bounded_local_bytes(path, observed["hard_bytes"])
    if hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError("bootstrap enforcement bytes differ")
    value = validate_enforcement_shape(artifacts._decode(raw))
    expected = value["submission_limits"]["bootstrap_address_space_bytes"] if stage is None else value["stage_limits"][stage]["science_address_space_bytes" if science else "bootstrap_address_space_bytes"]
    require_address_space(expected)
    return {"record": {"path": enforcement_path, "sha256": sha, "bytes": len(raw)}, "enforcement": value, "address_space": observed}


def _owned_group_exists(process):
    try:
        os.killpg(process.pid, 0)
    except ProcessLookupError:
        return False
    return True


def _stop_owned_group(process, grace):
    """Only the session created for this exact Popen object; never scheduler cancellation."""
    positive(grace, "shutdown grace")
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            pass
        try:
            process.wait(timeout=grace)
        except subprocess.TimeoutExpired:
            # The child is still unreaped: its PID cannot yet be reused.
            continue
        deadline = time.monotonic() + grace
        while _owned_group_exists(process):
            if time.monotonic() >= deadline:
                raise ResourceBoundaryError("leader reaped with descendant closure unknown; no further signals", {"pid": process.pid, "termination_complete": False})
            time.sleep(min(0.01, max(0, deadline - time.monotonic())))
        else:
            return
    raise ResourceBoundaryError("owned process group did not close within bounded grace", {"pid": process.pid, "termination_complete": False})


def bounded_process(arguments, *, timeout, stdout_bytes, stderr_bytes, grace, input_bytes=None, sinks=None, counters=None, environment=None, memory_check=None):
    """Finite streaming pipes; incomplete/oversize output never returns a success result."""
    finite(timeout, "process timeout")
    limits = {"stdout": positive(stdout_bytes, "stdout cap"), "stderr": positive(stderr_bytes, "stderr cap")}
    positive(grace, "shutdown grace")
    if input_bytes is not None and type(input_bytes) is not bytes:
        raise TypeError("helper input must be complete bytes")
    counters = {"stdout": 0, "stderr": 0} if counters is None else counters
    if set(counters) != set(limits) or any(type(counters[k]) is not int or not 0 <= counters[k] <= limits[k] for k in limits):
        raise ValueError("invalid allocation-wide stream counters")
    deadline = time.monotonic() + timeout
    data = {"stdout": bytearray(), "stderr": bytearray()}
    process = subprocess.Popen(arguments, cwd=REMOTE_ROOT, stdin=subprocess.PIPE if input_bytes is not None else subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True, env=environment)
    selector, written, closure_confirmed, leader_reaped = None, 0, False, False
    try:
        selector = selectors.DefaultSelector()
        for name in limits:
            pipe = getattr(process, name)
            os.set_blocking(pipe.fileno(), False)
            selector.register(pipe, selectors.EVENT_READ, name)
        if input_bytes is not None:
            os.set_blocking(process.stdin.fileno(), False)
            selector.register(process.stdin, selectors.EVENT_WRITE, "stdin")
        while selector.get_map():
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise ResourceBoundaryError("owned process or descendant-held pipe exceeded deadline")
            if memory_check is not None:
                memory_check()
            for key, _ in selector.select(min(remaining, 0.1)):
                name, pipe = key.data, key.fileobj
                if name == "stdin":
                    if written == len(input_bytes):
                        selector.unregister(pipe); pipe.close(); continue
                    try:
                        count = os.write(pipe.fileno(), input_bytes[written:written + 65536])
                    except BlockingIOError:
                        continue
                    if count <= 0:
                        raise ResourceBoundaryError("helper input short write")
                    written += count
                    continue
                try:
                    part = os.read(pipe.fileno(), min(65536, limits[name] - counters[name] + 1))
                except BlockingIOError:
                    continue
                if not part:
                    selector.unregister(pipe); pipe.close(); continue
                allowed = limits[name] - counters[name]
                kept = part[:allowed]
                if sinks is None:
                    data[name].extend(kept)
                elif kept:
                    if sinks[name].write(kept) != len(kept):
                        raise ResourceBoundaryError("application stream short write")
                counters[name] += len(kept)
                if len(part) > allowed:
                    raise ResourceBoundaryError("allocation stream byte limit exceeded", {"stream": name, "published_prefix_bytes": counters[name], "observed_discarded_bytes_lower_bound": len(part) - allowed, "unseen_suffix_bytes": None})
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise ResourceBoundaryError("owned process exceeded deadline at EOF")
        returncode = process.wait(timeout=remaining)
        leader_reaped = True
        if _owned_group_exists(process):
            raise ResourceBoundaryError("leader exited but owned descendant group remains")
        closure_confirmed = True
        if memory_check is not None:
            memory_check()
        return {"returncode": returncode, "stdout": bytes(data["stdout"]), "stderr": bytes(data["stderr"]), "stream_bytes": dict(counters), "streams_complete": True, "pid": process.pid}
    except BaseException:
        if not closure_confirmed and not leader_reaped:
            _stop_owned_group(process, grace)
        raise
    finally:
        if selector is not None:
            selector.close()
        for pipe in (process.stdin, process.stdout, process.stderr):
            if pipe is not None and not pipe.closed:
                pipe.close()


def actual_tree_boundary(limits, environment=None, read_file=None):
    """Read-only cgroup-v2 job-root proof, distinct from login RSS or Slurm --mem."""
    env = os.environ if environment is None else environment
    read = (lambda path: _bounded_local_bytes(path, 65536).decode("ascii")) if read_file is None else read_file
    job = env.get("SLURM_JOB_ID", "")
    if not re.fullmatch(r"[1-9][0-9]*", job):
        raise ResourceBoundaryError("actual job identity is missing")
    rows = [line.split(":", 2) for line in read("/proc/self/cgroup").splitlines()]
    if len(rows) != 1 or rows[0][:2] != ["0", ""]:
        raise ResourceBoundaryError("unsupported/mixed cgroup hierarchy")
    relative = PurePosixPath(rows[0][2])
    if not relative.is_absolute() or ".." in relative.parts:
        raise ResourceBoundaryError("unsafe cgroup membership")
    matches = [i for i, part in enumerate(relative.parts) if part in ("job_" + job, "job_" + job + ".scope")]
    if len(matches) != 1:
        raise ResourceBoundaryError("actual cgroup does not identify one exact Slurm job root")
    mounts = [line for line in read("/proc/self/mountinfo").splitlines() if " - cgroup2 " in line and line.split()[4] == "/sys/fs/cgroup"]
    if len(mounts) != 1 or mounts[0].split()[3] != "/":
        raise ResourceBoundaryError("cgroup mount/controller coverage is unresolved")
    root = "/sys/fs/cgroup/" + "/".join(relative.parts[1:matches[0]+1])
    def number(name, *, zero=False):
        text = read(root + "/" + name).strip()
        if not re.fullmatch(r"[0-9]+", text):
            raise ResourceBoundaryError("finite job cgroup limit missing: " + name)
        return positive(int(text), name, 0 if zero else 1)
    memory, swap, pids = number("memory.max"), number("memory.swap.max", zero=True), number("pids.max")
    if memory > limits["effective_tree_memory_bytes"] or swap > limits["effective_tree_swap_bytes"] or pids > limits["role_process_count_premise"]["total"]:
        raise ResourceBoundaryError("actual job-tree containment exceeds reviewed ceilings")
    current, swapped, tasks = number("memory.current", zero=True), number("memory.swap.current", zero=True), number("pids.current", zero=True)
    if current > memory + limits["memory_overshoot_bytes"] or swapped > swap + limits["swap_overshoot_bytes"] or tasks > pids:
        raise ResourceBoundaryError("actual job-tree usage exceeded enforced bound")
    events = {}
    for line in read(root + "/memory.events").splitlines():
        parts = line.split()
        if len(parts) != 2 or parts[0] in events or not parts[1].isdigit():
            raise ResourceBoundaryError("cgroup memory event evidence malformed")
        events[parts[0]] = int(parts[1])
    if "oom_kill" not in events:
        raise ResourceBoundaryError("cgroup OOM-kill evidence unavailable")
    return {"controller": "cgroup_v2", "job_id": job, "membership": str(relative), "job_root": root, "memory_max_bytes": memory, "swap_max_bytes": swap, "pids_max": pids, "pids_count_basis": "kernel_tasks_including_threads", "sampled_kernel_tasks": tasks, "sampled_memory_bytes": current, "sampled_swap_bytes": swapped, "oom_kill_count": events["oom_kill"], "scope": "supervisor_and_inherited_science_workers_helpers"}


def validate_resource_evidence(assessment, observations, resource, core_sha, read):
    """Missing whole-stage observations stay missing; bounds need separate proof."""
    declared = assessment["observations"]
    if not declared or len({r["path"] for r in declared}) != len(declared) or any(r["path"] not in observations or r != observations[r["path"]][0] for r in declared) or resource["measurement_records"] != declared:
        raise ValueError("observations do not match unchanged measurement transfer")
    bounds = {}
    for record in assessment["structural_bounds"]:
        proof = load_record(record, read)
        if proof.get("kind") != "sequential_structural_resource_bound" or proof.get("status") != "pass" or type(proof.get("error_count")) is not int or proof["error_count"] != 0 or proof.get("scientific_execution_core_sha256") != core_sha or not proof.get("assumptions") or not proof.get("evidence_records") or not proof.get("components"):
            raise ValueError("structural bound lacks finite reviewed evidence")
        for key in ("peak_bytes_upper_bound", "disk_bytes_upper_bound", "wall_seconds_ceiling"):
            positive(proof.get(key), key)
        for item in proof["evidence_records"]:
            load_bytes(item, read)
        if record["path"] in bounds:
            raise ValueError("duplicate structural bound")
        bounds[record["path"]] = (record, proof)
    for record in assessment["estimates"]:
        estimate = load_record(record, read)
        if estimate.get("kind") != "sequential_resource_estimate" or estimate.get("is_observation") is not False or not estimate.get("assumptions") or not estimate.get("source_records"):
            raise ValueError("an estimate cannot masquerade as observation")
        for item in estimate["source_records"]:
            load_bytes(item, read)
    unknowns = {}
    for item in assessment["unresolved_components"]:
        exact(item, "component unknown consequence disposition allowance_bound_record", "unresolved component")
        if item["component"] in unknowns or not item["unknown"] or not item["consequence"] or item["disposition"] != "accepted_conservative_allowance":
            raise ValueError("blocking or unexplained resource unknown")
        record = item["allowance_bound_record"]
        if record["path"] not in bounds or bounds[record["path"]][0] != record or item["component"] not in bounds[record["path"]][1]["components"]:
            raise ValueError("resource unknown has no reviewed conservative allowance")
        unknowns[item["component"]] = item
    coverage = assessment["component_coverage"]
    if type(coverage) is not dict or set(coverage) != RESOURCE_COMPONENTS:
        raise ValueError("resource components missing instead of explicitly unresolved")
    for component, item in coverage.items():
        exact(item, "basis evidence_record", "component coverage")
        record = item["evidence_record"]
        if item["basis"] == "observation":
            if record["path"] not in observations or record != observations[record["path"]][0] or component not in observations[record["path"]][1]["transferable_components"]:
                raise ValueError("component was not measured/transferable")
        elif item["basis"] in ("structural_bound", "unresolved_allowance"):
            if record["path"] not in bounds or record != bounds[record["path"]][0] or component not in bounds[record["path"]][1]["components"] or (item["basis"] == "unresolved_allowance") != (component in unknowns):
                raise ValueError("component bound/unknown disposition inconsistent")
        else:
            raise ValueError("unknown resource evidence category")
    actually_full = any(v[2].get("scope") == "actual_full36_stage" for v in observations.values())
    if assessment["full_stage_actual_measured"] is not actually_full:
        raise ValueError("whole-stage measurement flag contradicts actual evidence")
    seed = load_record(assessment["seed_compatibility_record"], read)
    if seed.get("status") != "pass" or type(seed.get("error_count")) is not int or seed["error_count"] != 0 or seed.get("scientific_execution_core_sha256") != core_sha or type(seed.get("production_initial_seed_offset")) is not int or seed["production_initial_seed_offset"] != 0 or not seed.get("evidence_records"):
        raise ValueError("missing production seed mechanics/lineage review")
    if seed.get("basis") == "structural_review":
        if seed.get("measured_production_seed_compatible") is not False or not seed.get("workload_assumptions"):
            raise ValueError("structural seed proof is not a seed0 measurement")
    elif seed.get("basis") == "measured":
        if seed.get("measured_production_seed_compatible") is not True or not any(v[2].get("seed_offsets") == {"initial": 0} for v in observations.values()):
            raise ValueError("offset samples cannot become a seed0 observation")
    else:
        raise ValueError("seed evidence category missing")
    for item in seed["evidence_records"]:
        load_bytes(item, read)
    if assessment["enforcement_record"] != resource["enforcement_record"]:
        raise ValueError("plan and assessment must bind the same earlier enforcement record")
    validate_enforcement(assessment["enforcement_record"], load_record(assessment["enforcement_record"], read), resource["scientific_revision_record"], resource["transferability_record"], core_sha, resource["stages"], read)


def validate_stage_ceiling(limits, request):
    exact(limits, STAGE_LIMITS, "enforced stage ceilings")
    for key in BASE_STAGE_LIMITS.split():
        positive(limits[key], key)
    if limits["job_memory_bytes"] != request["memory_mib"] * 1024 ** 2 or limits["wall_seconds"] != request["wall_seconds"] or limits["parent_freeze_peak_bytes"] + limits["margin_bytes"] > limits["job_memory_bytes"] or limits["parent_residual_bytes"] + request["workers"] * limits["worker_peak_bytes"] + limits["margin_bytes"] > limits["job_memory_bytes"]:
        raise ValueError("parent/allocator/worker bounds exceed actual stage ceilings")
    return limits


def resource_ceiling(bundle, stage):
    if stage not in STAGES:
        raise ValueError("unknown resource stage")
    return {**validate_stage_ceiling(bundle["enforcement"]["stage_limits"][stage], bundle["resources"][stage]), "workers": bundle["resources"][stage]["workers"]}


def rebuild_scientific_identity(manifest_record, read_bytes):
    """Reconstruct from accepted source metadata and actual numerical modules."""
    from . import sources, grid
    manifest = load_record(manifest_record, read_bytes)
    config_record = manifest["config_record"]
    load_bytes(config_record, read_bytes)
    config = configuration.load_config(config_record["path"])
    source = sources.load_sources(config)
    identity = source.identity
    records = [sources.file_record(p) for p in UNCHANGED_CODE]
    core = {"schema_version": "1.0", "study": config["study"], "version": config["version"], "source_record_set_sha256": artifacts.json_sha256(identity["source_artifacts"] + identity["original_lineage_artifacts"]), "final_row_ledger_sha256": identity["final_row_ledger_sha256"], "source_dependency_records_sha256": artifacts.json_sha256(identity["reused_frozen_dependencies"]), "grid": config["grid"], "seed_recipe": {"seed": config["seed"], "initial_seed_offset": grid.ROUND_CONTRACT["initial_seed_offset"], "rescue_seed_offset": grid.ROUND_CONTRACT["rescue_seed_offset"]}, "search_limits": config["search"], "round_contract": grid.ROUND_CONTRACT, "model_input_records_sha256": artifacts.json_sha256(identity["source_dependency_records"]), "numerical_module_records": records}
    return identity, core


def verify_release_records(manifest_record, metadata_record, read_bytes, observed_identity, observed_core):
    """Read-only admission contract for the integrated source loader.

    observed_identity/core must be freshly rebuilt by that loader, not copied
    from this manifest. The CLI does not publish or approve a release. The
    independent wrappers, resource evidence and deployment/package
    bytes must already exist; this function never manufactures missing proof.
    """
    reads = {}
    def read(path):
        relative_path(path)
        raw = read_bytes(path)
        if path in reads and reads[path] != raw:
            raise ValueError("metadata changed during admission")
        reads[path] = raw
        return raw
    if manifest_record["path"] != MANIFEST_PATH:
        raise ValueError("foreign manifest owner")
    manifest = exact(load_record(manifest_record, read), "schema_version study version config_record source_identity scientific_execution_core code_records round_contract release_record resource_assessment_record", "manifest")
    if manifest["schema_version"] != SCHEMA or manifest["study"] != "sequential_vaccination_transition" or manifest["version"] != "v1" or manifest["source_identity"] != observed_identity or manifest["scientific_execution_core"] != observed_core:
        raise ValueError("manifest does not match independently rebuilt scientific identity")
    exact(observed_core, "schema_version study version source_record_set_sha256 final_row_ledger_sha256 source_dependency_records_sha256 grid seed_recipe search_limits round_contract model_input_records_sha256 numerical_module_records", "scientific core")
    if observed_core["schema_version"] != "1.0" or observed_core["study"] != manifest["study"] or observed_core["version"] != manifest["version"] or observed_core["round_contract"] != manifest["round_contract"]:
        raise ValueError("scientific core round contract changed")
    if [r["path"] for r in manifest["code_records"]] != list(CODE):
        raise ValueError("final thirteen-file code inventory is not exact")
    for record in manifest["code_records"]:
        load_bytes(record, read)
    if manifest["config_record"]["path"] != RELEASE_CONFIG:
        raise ValueError("production config must be separate from preparation config")
    config = load_record(manifest["config_record"], read)
    core_sha = artifacts.json_sha256(observed_core)
    code_sha = artifacts.json_sha256(manifest["code_records"])
    release = reviewed_candidate(manifest["release_record"], "RELEASE", read)
    revision_record = release["scientific_revision_record"]
    revision = reviewed_candidate(revision_record, "scientific_revision", read)
    old_bytes = verify_base_snapshot(revision, read)
    old_config = artifacts._decode(old_bytes[BASE_CONFIG])
    if revision["revision_id"] != "streamed_epochs_parent_freeze_v2" or revision["code_records"] != manifest["code_records"] or revision["round_contract"] != manifest["round_contract"]:
        raise ValueError("wrong scientific orchestration revision")
    base_code = revision["base_code_records"]
    changed = [{"path": r["path"], "before": next((b for b in base_code if b["path"] == r["path"]), None), "after": r} for r in manifest["code_records"] if r not in base_code]
    if revision["changed_code_records"] != changed or revision["unchanged_code_records"] != [r for r in base_code if r["path"] in UNCHANGED_CODE]:
        raise ValueError("scientific revision omitted exact changed/new/unchanged code")
    if {r["path"] for r in changed} != set(CODE) - set(UNCHANGED_CODE):
        raise ValueError("revision must bind every changed orchestration/writer file exactly")
    identity_without_config = {k: v for k, v in observed_identity.items() if k != "config_sha256"}
    if revision["source_identity_without_config_sha256"] != artifacts.json_sha256(identity_without_config):
        raise ValueError("scientific revision changed accepted source identity")
    for name in ("regression_records", "streaming_contract_records"):
        if not revision[name]:
            raise ValueError("scientific revision lacks regression/streaming evidence")
        for record in revision[name]:
            load_bytes(record, read)
    transfer = reviewed_candidate(release["transferability_record"], "transferability", read)
    if transfer["scientific_revision_record"] != revision_record or not transfer["decisions"]:
        raise ValueError("measurement transfer lacks exact scientific revision")
    observations = {}
    for item in transfer["decisions"]:
        exact(item, "observation_record original_code_records_sha256 original_scientific_core_sha256 original_seed_offsets transferable_components nontransferable_components rationale evidence_records", "transferability decision")
        record = item["observation_record"]
        if record["path"] in observations or not item["rationale"] or not item["evidence_records"]:
            raise ValueError("duplicate or unexplained measurement transfer")
        measured = load_record(record, read)
        if not configuration.valid_digest(item["original_code_records_sha256"]) or not configuration.valid_digest(item["original_scientific_core_sha256"]) or type(item["original_seed_offsets"]) is not dict or not item["original_seed_offsets"] or any(type(v) is not int or v < 0 for v in item["original_seed_offsets"].values()):
            raise ValueError("original measurement lineage is incomplete")
        for field, original in (("code_records_sha256", "original_code_records_sha256"), ("scientific_execution_core_sha256", "original_scientific_core_sha256"), ("seed_offsets", "original_seed_offsets")):
            if measured.get(field) != item[original]:
                raise ValueError("old measurement identity or seed was relabelled")
        if measured.get("kind") != "sequential_resource_observation" or measured.get("status") not in ("valid", "valid_with_warnings") or type(measured.get("error_count")) is not int or measured["error_count"] != 0 or not measured.get("scope"):
            raise ValueError("not a scoped actual resource observation")
        if not measured.get("raw_measurement_records"):
            raise ValueError("observation lacks preserved actual measurement bytes")
        for raw_record in measured["raw_measurement_records"]:
            load_bytes(raw_record, read)
        for clock in ("cpu_seconds", "wall_seconds"):
            if measured.get(clock) is not None:
                finite(measured[clock], clock)
        if set(item["transferable_components"]) & set(item["nontransferable_components"]):
            raise ValueError("contradictory component transfer")
        for evidence in item["evidence_records"]:
            load_bytes(evidence, read)
        observations[record["path"]] = (record, item, measured)
    resource_record = release["resource_plan_record"]
    resource = reviewed_candidate(resource_record, "resource_plan", read)
    if resource["scientific_revision_record"] != revision_record or resource["transferability_record"] != release["transferability_record"]:
        raise ValueError("resource plan omits revision/transferability")
    expected_config = {**old_config, "schema_version": SCHEMA, "production_ready": True, "resources": {"resource_plan_record": resource_record}}
    if config != expected_config or observed_identity["config_sha256"] != manifest["config_record"]["sha256"]:
        raise ValueError("release changes a scientific config leaf or is not independently ready")
    if observed_core["grid"] != config["grid"] or observed_core["search_limits"] != config["search"] or observed_core["seed_recipe"]["seed"] != config["seed"] or observed_core["seed_recipe"]["initial_seed_offset"] != 0:
        raise ValueError("scientific seed/grid/limits differ")
    assessment = reviewed_candidate(release["resource_assessment_record"], "resource_assessment", read)
    if release["resource_assessment_record"] != manifest["resource_assessment_record"] or type(assessment["error_count"]) is not int or assessment["error_count"] != 0 or type(assessment["full_stage_actual_measured"]) is not bool or assessment["resources_approved"] is not True:
        raise ValueError("resource assessment is not independently approved")
    if assessment["scientific_revision_record"] != revision_record or assessment["transferability_record"] != release["transferability_record"] or assessment["resource_plan_record"] != resource_record or assessment["release_config_record"] != manifest["config_record"] or assessment["final_code_records_sha256"] != code_sha:
        raise ValueError("resource assessment identity differs")
    validate_resource_evidence(assessment, observations, resource, core_sha, read)
    for item in (revision, transfer, resource, assessment, release):
        if item["scientific_execution_core_sha256"] != core_sha:
            raise ValueError("scientific core differs across release evidence")
    if release["release_id"] != RELEASE_ID or release["requested_production_ready"] is not True or release["config_record"] != manifest["config_record"] or release["source_identity_sha256"] != artifacts.json_sha256(observed_identity) or release["code_records_sha256"] != code_sha or release["round_contract"] != manifest["round_contract"]:
        raise ValueError("release wrapper does not approve this exact manifest")
    resources = validate_resources(resource["stages"])
    bounds = allocation_bounds(resources)
    if any(resource[k] != bounds[k] for k in ("node_hours_requested_upper_bound", "cpu_hours_requested_upper_bound", "cpu_hours_accepted_ceiling")):
        raise ValueError("reviewed allocation ceilings were not recomputed exactly")
    for key in ("output_bytes_upper_bound", "file_count_upper_bound"):
        positive(resource[key], key)
    enforcement = load_record(assessment["enforcement_record"], read)
    allowance_bytes = sum(item["max_count"] * item["max_payload_bytes"] for item in enforcement["publication_slots"].values())
    allowance_names = sum(item["max_count"] for item in enforcement["publication_slots"].values())
    storage_proofs = [load_record(evidence, read) for evidence in enforcement["external_storage_evidence_records"]]
    # Each proof covers the complete external usage; multiple proofs cannot reduce it.
    allowance_bytes += max(proof["external_usage_bytes_upper_bound"] for proof in storage_proofs)
    allowance_names += max(proof["external_usage_inodes_upper_bound"] for proof in storage_proofs)
    if resource["output_bytes_upper_bound"] < allowance_bytes or resource["file_count_upper_bound"] < allowance_names or any(limits["disk_bytes"] < allowance_bytes for limits in enforcement["stage_limits"].values()):
        raise ValueError("resource plan/disk envelope omits complete admitted publication allowances")
    for storage in storage_proofs:
        if resource["output_bytes_upper_bound"] > storage["capacity_bytes"] or resource["file_count_upper_bound"] > storage["capacity_inodes"]:
            raise ValueError("reviewed publication envelope exceeds external storage backstop")
    if not resource["measurement_records"] or not resource["io_pressure_assessment"]:
        raise ValueError("resource plan lacks measured IO evidence")
    for item in resource["measurement_records"] + assessment["observations"]:
        load_bytes(item, read)
    environment = exact(load_record(release["environment_record"], read), "schema_version kind created_at_utc status error_count remote_target remote_root python_executable python_version scheduler_cluster scheduler_account scheduler_qos package_records evidence_records", "environment evidence")
    if any(not isinstance(environment[k], str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", environment[k]) for k in ("scheduler_cluster", "scheduler_account", "scheduler_qos")):
        raise ValueError("environment has no exact scheduler identity")
    executable = environment["python_executable"]
    if not isinstance(executable, str) or not executable.startswith(REMOTE_ROOT + "/") or any(ord(c) < 32 for c in executable):
        raise ValueError("environment interpreter is not an explicit owned POSIX path")
    # Lexical validation is not remote realpath/symlink verification. The latter
    # remains mandatory evidence for the future integrated environment adapter.
    relative_path(executable[len(REMOTE_ROOT) + 1:])
    if executable != REMOTE_ROOT + "/.conda-env/bin/python":
        raise ValueError("reviewed interpreter must match the actual sbatch executable")
    deployment = exact(load_record(release["deployment_receipt_record"], read), "schema_version kind created_at_utc status error_count remote_target remote_root code_records config_record environment_record unchanged_queue_guard_passed preview_records remote_verification_records", "guarded deployment D1")
    descendants = {manifest_record["path"], metadata_record["path"], release["deployment_receipt_record"]["path"], *(RELEASE_ROOT + "/RELEASE" + s for s in (".json", ".candidate.json", ".review.json"))}
    forbid_later_records(environment, descendants | {release["environment_record"]["path"]})
    forbid_later_records(deployment, descendants)
    # These are evidence predicates, not requests to create/repair an environment.
    if environment["schema_version"] != "1.0" or environment["kind"] != "sequential_environment_validation" or environment.get("status") != "valid" or type(environment.get("error_count")) is not int or environment.get("error_count") != 0 or environment.get("remote_target") != TARGET or environment.get("remote_root") != REMOTE_ROOT or not environment["python_version"] or not environment["package_records"] or not environment["evidence_records"]:
        raise ValueError("environment evidence is absent/foreign/invalid")
    if deployment["schema_version"] != SCHEMA or deployment["kind"] != "sequential_guarded_deployment" or deployment.get("status") != "completed" or type(deployment.get("error_count")) is not int or deployment.get("error_count") != 0 or deployment.get("remote_target") != TARGET or deployment.get("remote_root") != REMOTE_ROOT or deployment.get("code_records") != manifest["code_records"] or deployment.get("config_record") != manifest["config_record"] or deployment.get("environment_record") != release["environment_record"] or deployment.get("unchanged_queue_guard_passed") is not True or not deployment.get("preview_records") or not deployment.get("remote_verification_records"):
        raise ValueError("actual guarded code deployment D1 is missing")
    for item in environment["package_records"] + environment["evidence_records"] + deployment["preview_records"] + deployment["remote_verification_records"]:
        load_bytes(item, read)
    metadata = exact(load_record(metadata_record, read), "schema_version kind created_at_utc remote_target remote_root deployment_receipt_record package_records transfer_preview_records remote_verification_records status error_count", "metadata transfer M1")
    if not metadata_record["path"].startswith(RELEASE_ROOT + "/"):
        raise ValueError("M1 is outside the owned release metadata directory")
    if metadata["schema_version"] != SCHEMA or metadata["kind"] != "sequential_release_metadata_transfer" or metadata["status"] != "valid" or type(metadata["error_count"]) is not int or metadata["error_count"] != 0 or metadata["remote_target"] != TARGET or metadata["remote_root"] != REMOTE_ROOT or metadata["deployment_receipt_record"] != release["deployment_receipt_record"]:
        raise ValueError("release metadata was not verified remotely before submission")
    records = metadata["package_records"]
    for item in records + metadata["transfer_preview_records"] + metadata["remote_verification_records"]:
        if item["path"] == MANIFEST_PATH:
            continue
        forbid_later_records(item, {metadata_record["path"]})
    if len({r["path"] for r in records}) != len(records) or metadata_record["path"] in {r["path"] for r in records}:
        raise ValueError("metadata package has duplicate/self record")
    # Every prerequisite actually read must be present; code bytes are covered by
    # D1 and retained original 71 dependencies remain at their established paths.
    package = {r["path"]: r for r in records}
    for path, payload in list(reads.items()):
        if path == metadata_record["path"] or path in CODE or path == RELEASE_CONFIG or path.startswith(("models/", "experiments/joint_vaccination_transition/", "config/")):
            continue
        if path not in package or package[path]["sha256"] != hashlib.sha256(payload).hexdigest() or package[path]["bytes"] != len(payload):
            raise ValueError("M1 omits previously required metadata: " + path)
    if manifest_record not in records or manifest["release_record"] not in records or not metadata["transfer_preview_records"] or not metadata["remote_verification_records"]:
        raise ValueError("M1 lacks final manifest/release or transfer evidence")
    for item in records + metadata["transfer_preview_records"] + metadata["remote_verification_records"]:
        load_bytes(item, read)
    return {"manifest": manifest, "manifest_record": manifest_record, "release": release, "resource_plan": resource, "metadata_record": metadata_record, "code_records_sha256": code_sha, "resources": resources, "allocation_upper_bounds": bounds, "config": config, "scientific_revision": revision, "resource_assessment": assessment, "enforcement_record": assessment["enforcement_record"], "enforcement": load_record(assessment["enforcement_record"], read), "environment": environment}


def read_local_record(path, expected_sha=None):
    relative_path(path)
    target = artifacts._repo_path(configuration.ROOT / path)
    raw = target.read_bytes()
    record = {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    if expected_sha is not None and record["sha256"] != expected_sha:
        raise ValueError("explicit record SHA mismatch")
    return record


def duration_seconds(value):
    if not isinstance(value, str) or not re.fullmatch(r"(?:[0-9]+-)?[0-9]+:[0-9]{2}:[0-9]{2}", value):
        raise ValueError("unknown/nonfinite Slurm time")
    day, clock = value.split("-", 1) if "-" in value else ("0", value)
    h, m, sec = map(int, clock.split(":"))
    if m >= 60 or sec >= 60:
        raise ValueError("invalid Slurm time")
    return int(day) * 86400 + h * 3600 + m * 60 + sec


def capacity_wall_seconds(value):
    """Only an explicit capacity UNLIMITED is nonfinite; actual jobs use duration_seconds."""
    if value == "UNLIMITED":
        return None
    return positive(duration_seconds(value), "capacity wall limit")


def key_values(text):
    parts = re.split(r"\s+(?=[A-Za-z][A-Za-z0-9_/]*=)", text.strip())
    values = {}
    for part in parts:
        key, sep, value = part.partition("=")
        if not sep or key in values:
            raise ValueError("ambiguous scontrol fields")
        values[key] = value
    return values


def normalize_task(text, logical, evidence):
    value = key_values(text)
    def integer(key):
        if not re.fullmatch(r"[0-9]+", value.get(key, "")):
            raise ValueError("missing integer scheduler field " + key)
        return int(value[key])
    array = value.get("ArrayJobId")
    task = integer("ArrayTaskId") if array else None
    if array and logical != array + "_" + str(task):
        raise ValueError("scheduler did not expand requested individual array element")
    physical = value["JobId"] if re.fullmatch(r"[1-9][0-9]*", value["JobId"]) else None
    if not array and logical != physical:
        raise ValueError("serial scheduler identity changed")
    # Only node memory is supported; per-CPU units are never guessed.
    memory = value.get("MinMemoryNode", "")
    match = re.fullmatch(r"([0-9]+)([KMGTP]?)", memory)
    if match is None or "MinMemoryCPU" in value:
        raise ValueError("unsupported memory scope/unit")
    factor = {"": 1, "K": 1 / 1024, "M": 1, "G": 1024, "T": 1024 ** 2, "P": 1024 ** 3}[match[2]]
    mib = int(match[1]) * factor
    if int(mib) != mib:
        raise ValueError("fractional MiB allocation")
    dependencies = value.get("Dependency", "(null)")
    ids = []
    if dependencies not in ("", "(null)", "None"):
        for group in dependencies.split(","):
            if not group.startswith("afterok:"):
                raise ValueError("unsupported dependency kind")
            ids += [re.sub(r"\([^)]*\)$", "", item) for item in group[len("afterok:"):].split(":")]
        if not all(re.fullmatch(r"[1-9][0-9]*", item) for item in ids):
            raise ValueError("ambiguous dependency JobId")
    return {"logical_job_id": logical, "physical_job_id": physical, "array_job_id": array, "array_task_id": task, "user": value["UserId"].split("(")[0], "account": value["Account"], "partition": value["Partition"], "qos": value["QOS"], "state": value["JobState"], "reason": value.get("Reason", ""), "num_nodes": integer("NumNodes"), "num_tasks": integer("NumTasks"), "cpus_per_task": integer("CPUs/Task") if "CPUs/Task" in value else integer("CPUsPerTask"), "total_cpus": integer("NumCPUs"), "memory_value": int(mib), "memory_unit": "MiB", "memory_scope": "node", "normalized_memory_mib": int(mib), "time_limit_seconds": duration_seconds(value["TimeLimit"]), "work_dir": value["WorkDir"], "stdout_path": value["StdOut"], "stderr_path": value["StdErr"], "command_path": value["Command"], "dependency_raw": "" if not ids else dependencies, "dependency_ids": ids, "requeue": bool(integer("Requeue")), "restart_count": integer("Restarts"), "batch_host": value.get("BatchHost"), "node_list": value.get("NodeList"), "observed_at_utc": datetime.now(timezone.utc).isoformat(), "raw_evidence_record": evidence}


def pipe_rows(text, fields):
    result = []
    for line in text.splitlines():
        if not line.strip():
            continue
        values = line.split("|")
        if len(values) == len(fields) + 1 and values[-1] == "":
            values.pop()
        if len(values) != len(fields):
            raise ValueError("unexpected parsable scheduler columns")
        result.append(dict(zip(fields, values)))
    return result


class InstalledSchedulerOps:
    """Runs installed commands ONLY inside the actual authorized remote project.

    No SSH, login, client installation, credential changes, retry or cancellation.
    Construction and every command reject a local workstation or a foreign root.
    """
    def __init__(self, account, qos, cluster, attempt_id, *, bootstrap=None):
        for value in (account, qos, cluster, attempt_id):
            if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", value):
                raise ValueError("explicit scheduler identity required")
        self.account, self.qos, self.cluster = account, qos, cluster
        self.attempt_id = attempt_id
        if type(bootstrap) is not dict or set(bootstrap) != {"record", "enforcement", "address_space"}:
            raise ResourceBoundaryError("installed operations require an enforced bootstrap")
        record_shape(bootstrap["record"])
        validate_enforcement_shape(bootstrap["enforcement"])
        require_address_space(bootstrap["address_space"]["hard_bytes"])
        self.bootstrap = bootstrap
        self.limits = bootstrap["enforcement"]["submission_limits"]
        self.command_count = 0
        self.started = time.monotonic()
        self.deadline = self.started + self.limits["wall_seconds"]
        self.publication_policy = None
        self.evidence_root = None
        self.evidence_index = 0
        self.scratch_path = REMOTE_ROOT + "/" + LOG + "/submissions/" + attempt_id + "/submission_scratch"
        self.scratch_ready = False
        self.bootstrap_claim = None
        self._guard()

    def claim_bootstrap_budget(self, manifest_record, metadata_record, *, role="submission", stage=None, chunk=None, allocation=None):
        """One fixed budget lock before helper writes; never full-release admission."""
        if self.bootstrap_claim is not None:
            raise ValueError("bootstrap budget cannot be claimed twice by one adapter")
        manifest = load_record(manifest_record, self.read_bytes)
        load_bytes(metadata_record, self.read_bytes)
        if manifest_record["path"] != MANIFEST_PATH or artifacts.json_sha256(manifest["scientific_execution_core"]) != self.bootstrap["enforcement"]["scientific_execution_core_sha256"]:
            raise ValueError("bootstrap budget manifest/core differs from pinned earlier enforcement")
        authorization = []
        if role == "submission":
            if stage is not None or chunk is not None or allocation is not None:
                raise ValueError("submission bootstrap has no task identity")
            path = LOG + "/submission_bootstrap_claim.json"
        elif role in ("allocation", "science"):
            claim_record = _ops_record(LOG + "/submission_claim.json", self, os.environ.get("SEQ_CLAIM_SHA256"))
            claim = load_record(claim_record, self.read_bytes)
            attempt = claim.get("attempt_id")
            root = LOG + "/submissions/" + str(attempt)
            allocation_owner(attempt, stage, allocation)
            if attempt != self.attempt_id or os.environ.get("SEQ_ATTEMPT_ID") != attempt or claim.get("manifest_record") != manifest_record or claim.get("release_metadata_transfer_receipt_record") != metadata_record or claim.get("stage_graph_sha256") != artifacts.json_sha256(stage_graph()) or claim.get("task_slots") != TASK_SLOTS:
                raise ValueError("bootstrap owner is not the fixed accepted attempt")
            receipt_record = _ops_record(root + "/submission.json", self)
            marker_record = _ops_record(root + "/accepted.json", self)
            receipt, marker = load_record(receipt_record, self.read_bytes), load_record(marker_record, self.read_bytes)
            if claim.get("submission_receipt_path") != receipt_record["path"] or claim.get("accepted_marker_path") != marker_record["path"] or receipt.get("claim_record") != claim_record or marker.get("claim_record") != claim_record or marker.get("submission_receipt_record") != receipt_record or any(v.get("manifest_record") != manifest_record or v.get("attempt_id") != attempt or v.get("status") != "accepted_held" or v.get("task_slots") != TASK_SLOTS for v in (receipt, marker)) or receipt.get("stage_graph") != stage_graph():
                raise ValueError("bootstrap lacks the immutable accepted graph")
            jobs = receipt["jobs"]
            if [job["stage"] for job in jobs] != list(STAGES) or len({job["submission_job_id"] for job in jobs}) != 8 or marker.get("stage_job_ids") != {job["stage"]: job["submission_job_id"] for job in jobs}:
                raise ValueError("bootstrap graph has changed stage identities")
            for job in jobs:
                if job["logical_task_ids"] != logical_tasks(job["stage"], job["submission_job_id"]):
                    raise ValueError("bootstrap graph has missing physical task owners")
            job = jobs[STAGES.index(stage)]
            if os.environ.get("SEQ_STAGE") != stage:
                raise ValueError("bootstrap stage environment differs")
            if stage in ARRAY_STAGES:
                if os.environ.get("SLURM_ARRAY_JOB_ID") != job["submission_job_id"] or os.environ.get("SLURM_ARRAY_TASK_ID") != str(allocation):
                    raise ValueError("bootstrap array does not belong to accepted owner")
                if role == "science" and task_for_chunk(stage, chunk) != allocation:
                    raise ValueError("bootstrap scientific chunk belongs to another allocation")
            elif chunk is not None or os.environ.get("SLURM_JOB_ID") != job["submission_job_id"] or any(os.environ.get(k) is not None for k in ("SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID")):
                raise ValueError("bootstrap serial task does not belong to accepted owner")
            actual_tree_boundary(self.bootstrap["enforcement"]["stage_limits"][stage])
            if role == "allocation":
                if chunk is not None:
                    raise ValueError("allocation bootstrap cannot claim a scientific chunk")
                path = allocation_owner(attempt, stage, allocation) + "/bootstrap_budget_claim.json"
            else:
                path = root + "/stage_claims/" + stage + ("_" + str(chunk) if chunk is not None else "") + "_bootstrap_budget_claim.json"
            self.scratch_path = REMOTE_ROOT + "/" + allocation_owner(attempt, stage, allocation) + "/scratch"
            authorization = [claim_record, receipt_record, marker_record]
        else:
            raise ValueError("unsupported bootstrap budget role")
        value = {"schema_version": ENFORCEMENT_SCHEMA, "kind": "sequential_bootstrap_budget_claim", "status": "bounded_bootstrap_only", "full_release_accepted": False, "role": role, "attempt_id": self.attempt_id, "stage": stage, "array_task_id": allocation, "chunk_index": chunk, "manifest_record": manifest_record, "metadata_record": metadata_record, "enforcement_record": self.bootstrap["record"], "accepted_owner_records": authorization, "automatic_retry_permitted": False}
        payload = artifacts.canonical_json_bytes(value)
        cap = self.bootstrap["enforcement"]["publication_slots"]["bootstrap_budget_claims"]["max_payload_bytes"]
        if len(payload) > cap:
            raise ResourceBoundaryError("complete bootstrap budget claim exceeds admitted cap")
        absolute = checked_remote_path(REMOTE_ROOT + "/" + path, self.command)
        parent = str(PurePosixPath(absolute).parent)
        temp = parent + "/." + PurePosixPath(absolute).name + ".publishing.tmp"
        checked_remote_path(temp, self.command)
        if self.exists(path) or self.exists(temp[len(REMOTE_ROOT)+1:]):
            raise FileExistsError("fixed bootstrap budget already consumed; no retry")
        checked_remote_path(parent, self.command)
        if self.command(["mkdir", "-p", "--", parent], timeout=30)["returncode"] != 0:
            raise ResourceBoundaryError("cannot create finite bootstrap owner directory")
        self.write_exclusive(temp, payload, timeout=30)
        self.link_exclusive(temp, absolute, timeout=30)
        record = {"path": path, "sha256": hashlib.sha256(payload).hexdigest(), "bytes": len(payload)}
        load_bytes(record, self.read_bytes)
        self.bootstrap_claim = {"record": record, "manifest_record": manifest_record, "metadata_record": metadata_record, "role": role}
        return self.bootstrap_claim["record"]

    def _capture(self, arguments, timeout, *, input_bytes=None, output_limit=None):
        self._guard()
        require_address_space(self.bootstrap["address_space"]["hard_bytes"])
        self.command_count += 1
        if self.command_count > self.limits["command_count_max"]:
            raise ResourceBoundaryError("owned helper/command count exhausted")
        remaining = self.deadline - time.monotonic()
        if remaining <= 0:
            raise ResourceBoundaryError("owned command lifetime exhausted")
        if input_bytes is not None and len(input_bytes) > self.limits["write_bytes_max"]:
            raise ResourceBoundaryError("complete helper input exceeds byte limit")
        environment = {**os.environ, "LC_ALL": "C", "PYTHONDONTWRITEBYTECODE": "1"}
        environment.update({key: self.scratch_path for key in ("TMPDIR", "TMP", "TEMP", "XDG_CACHE_HOME", "MPLCONFIGDIR")})
        return bounded_process(arguments, timeout=min(timeout, remaining), stdout_bytes=output_limit or self.limits["command_stdout_bytes"], stderr_bytes=self.limits["command_stderr_bytes"], grace=self.limits["shutdown_grace_seconds"], input_bytes=input_bytes, environment=environment)

    def _guard(self):
        if sys.platform != "linux":
            raise RuntimeError("installed scheduler operations require Linux on the authorized target")
        import pwd
        if sys.platform != "linux" or configuration.ROOT.resolve().as_posix() != REMOTE_ROOT or Path.cwd().resolve().as_posix() != REMOTE_ROOT or pwd.getpwuid(os.getuid()).pw_name != "t6s009077":
            raise RuntimeError("installed scheduler operations require the authorized remote project/user")
        # Cluster membership is verified by sacctmgr/scontrol evidence below;
        # compute hostnames need not equal the login alias bscc-t6.

    def command(self, arguments, timeout):
        self._guard()
        if type(arguments) is not list or not arguments or any(not isinstance(a, str) or "\x00" in a for a in arguments) or arguments[0] not in {"realpath", "mkdir", "scontrol", "sacct", "squeue", "sacctmgr", "sinfo", "sbatch"}:
            raise ValueError("unsupported installed scheduler command")
        if arguments[0] == "scontrol" and arguments[1] not in {"show", "release"}:
            raise ValueError("scheduler mutation is restricted to accepted preflight release")
        finite(timeout, "command timeout")
        result = self._capture(arguments, timeout)
        return {"returncode": result["returncode"], "stdout": result["stdout"].decode("utf-8", errors="strict"), "stderr": result["stderr"].decode("utf-8", errors="strict")}

    def _file(self, path):
        relative_path(path)
        return artifacts._repo_path(Path(REMOTE_ROOT) / path)

    def read_bytes(self, path, timeout=30):
        self._guard(); finite(timeout, "read timeout")
        target = self._file(path)
        # Timeout covers the actual read, not merely a check before synchronous IO.
        result = self._capture([sys.executable, "-I", "-S", "-B", "-c", "import shutil,sys;f=open(sys.argv[1],'rb');shutil.copyfileobj(f,sys.stdout.buffer,65536)", str(target)], timeout, output_limit=self.limits["read_bytes_max"])
        if result["returncode"] != 0:
            raise ResourceBoundaryError("bounded read helper failed")
        return result["stdout"]

    def exists(self, path, timeout=30):
        self._guard(); finite(timeout, "exists timeout")
        target = self._file(path)
        result = self._capture([sys.executable, "-I", "-S", "-B", "-c", "import os,sys;sys.stdout.write(str(int(os.path.lexists(sys.argv[1]))))", str(target)], timeout, output_limit=1)
        if result["returncode"] != 0 or result["stdout"] not in (b"0", b"1"):
            raise ResourceBoundaryError("bounded exists helper failed")
        return result["stdout"] == b"1"

    def write_exclusive(self, absolute, raw, timeout=30):
        self._guard(); deadline = time.monotonic() + timeout
        def bounded(argv, timeout):
            return self.command(argv, min(timeout, deadline - time.monotonic()))
        checked_remote_path(absolute, bounded)
        if not absolute.startswith(REMOTE_ROOT + "/" + LOG + "/"):
            raise ValueError("scheduler adapter writes only owned operation evidence")
        left = deadline - time.monotonic(); finite(left, "remaining write time")
        code = "import os,sys;raw=sys.stdin.buffer.read();f=open(sys.argv[1],'xb');n=f.write(raw);assert n==len(raw),'shortwrite';f.flush();os.fsync(f.fileno());f.close()"
        result = self._capture([sys.executable, "-I", "-S", "-B", "-c", code, absolute], left, input_bytes=raw)
        if result["returncode"] != 0:
            raise ResourceBoundaryError("bounded exclusive write failed; retain temporary")

    def link_exclusive(self, source, destination, timeout=30):
        self._guard(); deadline = time.monotonic() + timeout
        def bounded(argv, timeout):
            return self.command(argv, min(timeout, deadline - time.monotonic()))
        checked_remote_path(source, bounded); checked_remote_path(destination, bounded)
        if not all(p.startswith(REMOTE_ROOT + "/" + LOG + "/") for p in (source, destination)):
            raise ValueError("scheduler adapter cannot publish foreign data")
        left = deadline - time.monotonic(); finite(left, "remaining link time")
        result = self._capture([sys.executable, "-I", "-S", "-B", "-c", "import os,sys;os.link(sys.argv[1],sys.argv[2]);fd=os.open(os.path.dirname(sys.argv[2]),os.O_DIRECTORY);os.fsync(fd);os.close(fd)", source, destination], left)
        if result["returncode"] != 0:
            raise ResourceBoundaryError("bounded link/readback failed; retain owned names")

    def _observe(self, argv, timeout):
        from .slurm.submit import publish
        deadline = time.monotonic() + timeout
        if self.publication_policy is None or self.evidence_root is None:
            raise ResourceBoundaryError("observation has no authenticated publication owner")
        if self.evidence_root.endswith("/submission"):
            guard = artifacts._decode(self.read_bytes(LOG + "/submission_admission_claim.json"))
            if guard.get("kind") != "sequential_submission_admission_claim" or guard.get("attempt_id") != self.attempt_id or guard.get("enforcement_record") != self.bootstrap["record"]:
                raise ResourceBoundaryError("persisted observations require exclusive admission budget claim")
        path = self.evidence_root + f"/{self.evidence_index:05d}.json"
        if path not in self.publication_policy.slots or self.evidence_index >= self.limits["raw_observation_count_max"]:
            raise ResourceBoundaryError("scheduler observation owner/count exhausted")
        self.evidence_index += 1
        result = self.command(argv, timeout)
        left = deadline - time.monotonic(); finite(left, "remaining observation time")
        record = publish(path, {"command_arguments": argv, **result, "observed_at_utc": datetime.now(timezone.utc).isoformat()}, self, timeout=min(left, 30))
        if result["returncode"] != 0:
            raise RuntimeError("installed scheduler observation failed: " + argv[0])
        return result["stdout"], record

    def rebuild_scientific_identity(self, manifest_record, timeout=30):
        # Source metadata only: no full-grid rows, optimization or terminal solve.
        self._guard()
        if self.bootstrap_claim is None or self.bootstrap_claim["manifest_record"] != manifest_record:
            raise ResourceBoundaryError("persistent helper work requires a new fixed bootstrap budget claim")
        if not self.scratch_ready:
            checked_remote_path(self.scratch_path, self.command)
            if self.command(["mkdir", "-p", "--", self.scratch_path], timeout=timeout)["returncode"] != 0:
                raise ResourceBoundaryError("cannot establish exact owned helper scratch")
            self.scratch_ready = True
        code = "import json,sys;from experiments.sequential_vaccination_transition import runtime as r;m=json.loads(sys.argv[1]);v=r.rebuild_scientific_identity(m,lambda p:r.artifacts._repo_path(r.configuration.ROOT/p).read_bytes());print(json.dumps(v))"
        result = self._capture([sys.executable, "-B", "-c", code, json.dumps(manifest_record)], timeout, output_limit=self.limits["read_bytes_max"])
        if result["returncode"] != 0:
            raise ResourceBoundaryError("scientific identity helper failed within enforced boundary")
        identity, core = artifacts._decode(result["stdout"])
        return identity, core

    def inspect_tasks(self, jobs, timeout=30):
        deadline = time.monotonic() + timeout
        rows = []
        for job in jobs:
            for logical in job["logical_task_ids"]:
                left = deadline - time.monotonic()
                if left <= 0:
                    raise TimeoutError("bounded task inspection exceeded deadline")
                text, record = self._observe(["scontrol", "show", "job", "-o", logical], left)
                rows.append(normalize_task(text, logical, record))
        return rows

    def inspect_accounting(self, job, timeout=30):
        fields = ["JobID", "JobIDRaw", "User", "Account", "State", "ExitCode"]
        text, record = self._observe(["sacct", "-n", "-P", "-X", "-j", job["submission_job_id"], "--format=" + ",".join(fields)], timeout)
        result = []
        for row in pipe_rows(text, fields):
            if "." in row["JobID"]:
                continue
            if not re.fullmatch(r"[1-9][0-9]*(?:_[0-9]+)?", row["JobID"]):
                raise ValueError("accounting must expose individual logical tasks")
            result.append({"logical_job_id": row["JobID"], "physical_job_id": row["JobIDRaw"], "user": row["User"], "account": row["Account"], "state": row["State"], "exit_code": row["ExitCode"], "raw_evidence_record": record})
            if len(result) > self.limits["accounting_rows_max"]:
                raise ResourceBoundaryError("accounting row cardinality exceeds reviewed maximum")
        return result

    def inspect_capacity(self, timeout=30):
        """Conservative resolved quotas; unsupported inheritance fails closed.

        Requires explicit finite account/user/QOS limits. Empty/unlimited values
        are never replaced by historical assumptions or workstation defaults.
        """
        deadline = time.monotonic() + timeout
        evidence = []
        def observe(argv):
            left = deadline - time.monotonic()
            if left <= 0:
                raise TimeoutError("bounded capacity inspection exceeded deadline")
            text, record = self._observe(argv, left); evidence.append(record)
            return text
        cluster_config = observe(["scontrol", "show", "config"])
        cluster_match = re.findall(r"(?m)^ClusterName\s*=\s*([A-Za-z0-9_.-]+)\s*$", cluster_config)
        if cluster_match != [self.cluster]:
            raise ValueError("installed scheduler cluster differs from reviewed target")
        visibility = re.findall(r"(?m)^PrivateData[ \t]*=[ \t]*([^\r\n]+)$", cluster_config)
        if len(visibility) != 1 or visibility[0].strip().lower() != "none":
            raise ValueError("scheduler queue visibility is restricted or unresolved")
        assoc_fields = ["Cluster", "Account", "User", "Partition", "QOS", "MaxSubmitJobs", "MaxJobs", "GrpSubmitJobs", "GrpJobs", "GrpTRES", "ParentName", "MaxTRESPerJob", "MaxWall", "MaxTRESMinsPerJob", "GrpTRESMins", "GrpTRESRunMins"]
        associations = pipe_rows(observe(["sacctmgr", "-n", "-P", "show", "assoc", "where", "cluster=" + self.cluster, "format=" + ",".join(assoc_fields)]), assoc_fields)
        users = [r for r in associations if r["User"] == "t6s009077" and r["Account"] == self.account and r["Partition"] == ""]
        if len(users) != 1 or self.qos not in users[0]["QOS"].split(","):
            raise ValueError("user association/QOS inheritance is ambiguous")
        if any(r["Cluster"] != self.cluster for r in associations):
            raise ValueError("foreign scheduler association returned")
        if any(r["User"] == "t6s009077" and r["Account"] == self.account and r["Partition"] for r in associations):
            raise ValueError("partition-specific associations require explicit supported normalization")
        ancestors, seen, name = [], set(), self.account
        while name:
            if name in seen:
                raise ValueError("association hierarchy is cyclic")
            seen.add(name)
            matches = [r for r in associations if r["Account"] == name and r["User"] == "" and r["Partition"] == ""]
            if len(matches) != 1:
                raise ValueError("complete account ancestry is not visible")
            ancestors.append(matches[0]); name = matches[0]["ParentName"]
        if any(row[key] for row in [users[0], *ancestors] for key in ("MaxTRESPerJob", "MaxWall", "MaxTRESMinsPerJob", "GrpTRESMins", "GrpTRESRunMins")):
            raise ValueError("association per-job/cumulative limits require additional supported normalization")
        qos_fields = ["Name", "MaxSubmitJobsPU", "MaxSubmitJobsPA", "MaxJobsPU", "MaxJobsPA", "MaxTRESPU", "MaxTRESPA", "GrpTRES", "GrpJobs", "GrpSubmitJobs", "MaxWall", "MaxTRESPerJob", "MaxTRESPerNode", "Flags", "MinTRESPerJob", "MaxTRESMinsPerJob", "GrpTRESMins", "GrpTRESRunMins"]
        qos_rows = pipe_rows(observe(["sacctmgr", "-n", "-P", "show", "qos", "where", "name=" + self.qos, "format=" + ",".join(qos_fields)]), qos_fields)
        if len(qos_rows) != 1 or qos_rows[0]["Name"] != self.qos:
            raise ValueError("current QOS limits unresolved")
        qos = qos_rows[0]
        if any(qos[k] for k in ("Flags", "MinTRESPerJob", "MaxTRESPerNode", "MaxTRESMinsPerJob", "GrpTRESMins", "GrpTRESRunMins")):
            raise ValueError("QOS flags/minimum/cumulative-TRES limits require explicit supported normalization")
        segments = qos["MaxTRESPerJob"].split(",") if qos["MaxTRESPerJob"] else []
        if any(segment.count("=") != 1 for segment in segments):
            raise ValueError("malformed per-job TRES limits")
        per_job = dict(segment.split("=", 1) for segment in segments)
        if len(per_job) != len(segments):
            raise ValueError("duplicate per-job TRES limit")
        if any(k not in {"cpu", "node", "mem"} for k in per_job) or any(not v.isdigit() or int(v) < 1 for v in per_job.values()):
            raise ValueError("unsupported per-job TRES units")
        queue = pipe_rows(observe(["squeue", "-r", "-h", "-o", "%i|%u|%a|%q|%T|%C|%D"]), ["JobID", "User", "Account", "QOS", "State", "CPUs", "Nodes"])
        if any(not re.fullmatch(r"[1-9][0-9]*(?:_[0-9]+)?", r["JobID"]) for r in queue):
            raise ValueError("queue is not expanded into individual logical slots")
        def limit(value):
            if value in (None, "", "UNLIMITED", "None"):
                return None
            if not isinstance(value, str) or not re.fullmatch(r"[1-9][0-9]*", value):
                raise ValueError("unknown effective scheduler limit")
            return int(value)
        scopes, cpu_limits, node_limits, job_limits = [], [], [], []
        def add_scope(label, rows, submitted, jobs, tres):
            cap = limit(submitted)
            if cap is not None:
                scopes.append({"scope": label, "current_submitted": len(rows), "max_submit": cap})
            jcap = limit(jobs)
            if jcap is not None:
                job_limits.append(jcap)
            parsed = dict(x.split("=", 1) for x in tres.split(",") if "=" in x)
            if any(key not in {"cpu", "node"} for key in parsed) or (tres and len(parsed) != len(tres.split(","))):
                raise ValueError("group memory/other TRES headroom requires supported normalization")
            if limit(parsed.get("cpu")) is not None:
                cpu_limits.append(int(parsed["cpu"]))
            if limit(parsed.get("node")) is not None:
                node_limits.append(int(parsed["node"]))
        user_rows = [r for r in queue if r["User"] == "t6s009077"]
        account_rows = [r for r in queue if r["Account"] == self.account]
        user = users[0]
        add_scope("user-association", user_rows, user["MaxSubmitJobs"], user["MaxJobs"], user["GrpTRES"])
        add_scope("user-association-group", user_rows, user["GrpSubmitJobs"], user["GrpJobs"], "")
        for ancestor in ancestors:
            # Parent group counts include every descendant account, not only ours.
            descendants = {ancestor["Account"]}
            for _ in associations:
                descendants |= {r["Account"] for r in associations if r["ParentName"] in descendants}
            rows = [r for r in queue if r["Account"] in descendants]
            add_scope("account:" + ancestor["Account"], rows, ancestor["GrpSubmitJobs"], ancestor["GrpJobs"], ancestor["GrpTRES"])
            if ancestor["MaxSubmitJobs"] or ancestor["MaxJobs"]:
                add_scope("inherited-user:" + ancestor["Account"], user_rows, ancestor["MaxSubmitJobs"], ancestor["MaxJobs"], "")
        qrows = [r for r in queue if r["QOS"] == self.qos]
        add_scope("qos-user", [r for r in qrows if r["User"] == "t6s009077"], qos["MaxSubmitJobsPU"], qos["MaxJobsPU"], qos["MaxTRESPU"])
        add_scope("qos-account", [r for r in qrows if r["Account"] == self.account], qos["MaxSubmitJobsPA"], qos["MaxJobsPA"], qos["MaxTRESPA"])
        add_scope("qos-group", qrows, qos["GrpSubmitJobs"], qos["GrpJobs"], qos["GrpTRES"])
        if not scopes or not cpu_limits or not node_limits or not job_limits:
            raise ValueError("finite effective submit/CPU/node/job limits require explicit evidence")
        partitions = {}
        partition_lines = observe(["scontrol", "show", "partition", "-o"]).splitlines()
        if len(partition_lines) > self.limits["partition_rows_max"]:
            raise ResourceBoundaryError("partition row cardinality exceeds reviewed maximum")
        for line in partition_lines:
            value = key_values(line); pname = value["PartitionName"]
            if value.get("State") != "UP":
                continue
            if value.get("AllowGroups") != "ALL":
                raise ValueError("partition group membership is restricted or unresolved")
            if value.get("QoS") != "N/A":
                raise ValueError("partition QOS requires separate supported normalization")
            max_nodes = value.get("MaxNodes", "")
            if value.get("MinNodes") not in ("0", "1") or max_nodes != "UNLIMITED" and (not max_nodes.isdigit() or int(max_nodes) < 1):
                raise ValueError("partition node-count limits unresolved")
            nodes = [key_values(s) for s in observe(["scontrol", "show", "node", value["Nodes"], "-o"]).splitlines()]
            if not nodes or any("ThreadsPerCore" not in n or not n.get("CPUTot", "").isdigit() or not n.get("RealMemory", "").isdigit() for n in nodes):
                raise ValueError("partition node shape is unresolved")
            allow_accounts = value.get("AllowAccounts", "").split(",")
            allow_qos = value.get("AllowQos", "").split(",")
            node_cpus = min(int(n["CPUTot"]) for n in nodes)
            node_memory = min(int(n["RealMemory"]) for n in nodes)
            memory_fields = [key for key in ("MaxMemPerCPU", "MaxMemPerNode") if key in value]
            if len(memory_fields) != 1:
                raise ValueError("partition memory cap scope is missing or ambiguous")
            memory_field = memory_fields[0]
            memory_value = value[memory_field]
            memory_limit = {"scope": "cpu" if memory_field == "MaxMemPerCPU" else "node", "state": "unlimited", "mib": None}
            if memory_value != "UNLIMITED":
                if not memory_value.isdigit() or int(memory_value) <= 0:
                    raise ValueError("partition memory cap has unsupported units")
                memory_limit.update(state="finite", mib=int(memory_value))
                if memory_limit["scope"] == "node":
                    node_memory = min(node_memory, int(memory_value))
            wall = capacity_wall_seconds(value.get("MaxTime"))
            # Blank QOS wall is unset at this already-verified complete scope;
            # blank/missing partition wall is never treated as unlimited.
            qos_wall = capacity_wall_seconds(qos["MaxWall"]) if qos["MaxWall"] else None
            finite_walls = [v for v in (wall, qos_wall) if v is not None]
            effective_wall = min(finite_walls) if finite_walls else None
            partitions[pname] = {"active": True, "node_cpus": min(node_cpus, int(per_job.get("cpu", node_cpus))), "node_memory_mib": min(node_memory, int(per_job.get("mem", node_memory))), "memory_limit": memory_limit, "max_time_state": "finite" if effective_wall is not None else "unlimited", "max_time_seconds": effective_wall, "account_allowed": ("ALL" in allow_accounts or self.account in allow_accounts) and self.account not in value.get("DenyAccounts", "").split(","), "qos_allowed": ("ALL" in allow_qos or self.qos in allow_qos) and self.qos not in value.get("DenyQos", "").split(",")}
        # Counting all visible running work is conservative for every collected
        # hierarchy/QOS scope; it cannot understate their usage.
        running = [r for r in queue if r["State"] != "PENDING"]
        return {"user": "t6s009077", "account": self.account, "cluster": self.cluster, "qos": self.qos, "effective_limits_resolved": True, "quota_scopes": scopes, "running_account_cpus": sum(int(r["CPUs"]) for r in running), "account_cpu_limit": min(cpu_limits), "running_account_nodes": sum(int(r["Nodes"]) for r in running), "account_node_limit": min(node_limits), "running_account_jobs": len(running), "account_job_limit": min(job_limits), "partitions": partitions, "evidence_records": evidence}


def configure_installed_ops(ops, bundle, role, stage=None, allocation=None, chunk=None, attempt_id=None):
    """Install one immutable invocation owner after release verification; never reset counters."""
    attempt = attempt_id or getattr(ops, "attempt_id", None)
    allocation_owner(attempt, "preflight", None)
    if isinstance(ops, InstalledSchedulerOps):
        if ops.bootstrap["record"] != bundle["enforcement_record"] or ops.bootstrap["enforcement"] != bundle["enforcement"] or ops.attempt_id != attempt:
            raise ResourceBoundaryError("bootstrap and reviewed enforcement differ")
        if ops.publication_policy is not None:
            raise ResourceBoundaryError("installed owner cannot be reset or reused")
    elif getattr(ops, "is_test_adapter", False) is not True or configuration.ROOT.resolve().as_posix() == REMOTE_ROOT:
        raise ValueError("only explicit non-installed test adapters bypass OS bootstrap")
    policy = publication_policy(bundle, attempt, role=role, stage=stage, chunk=chunk, allocation=allocation)
    ops.publication_policy = policy
    ops.attempt_id = attempt
    ops.evidence_root = observation_owner(attempt, role, stage, chunk, allocation)
    if isinstance(ops, InstalledSchedulerOps) and stage is not None:
        ops.deadline = ops.started + bundle["enforcement"]["stage_limits"][stage]["wall_seconds"]
    return policy


def _ops_record(path, ops, expected_sha=None):
    relative_path(path)
    raw = ops.read_bytes(path, timeout=30)
    record = {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    if expected_sha is not None and expected_sha != record["sha256"]:
        raise ValueError("accepted environment SHA changed")
    return record


def _read_named_record(path, read):
    relative_path(path)
    raw = read(path)
    return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}, artifacts._decode(raw)


def verify_bootstrap_receipt(bundle, record, stage, task, read, *, physical_job_id=None):
    value = exact(load_record(record, read), "schema_version kind enforcement_record manifest_record attempt_id stage array_task_id physical_job_id logical_job_id address_space tree_boundary current_allocation created_at_utc", "allocation bootstrap")
    expected = allocation_owner(value["attempt_id"], stage, task) + "/bootstrap.json"
    limits = bundle["enforcement"]["stage_limits"][stage]
    if record["path"] != expected or value["schema_version"] != ENFORCEMENT_SCHEMA or value["kind"] != "sequential_allocation_bootstrap" or value["enforcement_record"] != bundle["enforcement_record"] or value["manifest_record"] != bundle["manifest_record"] or value["stage"] != stage or value["array_task_id"] != task:
        raise ValueError("foreign/missing allocation bootstrap")
    if physical_job_id is not None and value["physical_job_id"] != physical_job_id:
        raise ValueError("allocation bootstrap belongs to another physical job")
    address = exact(value["address_space"], "soft_bytes hard_bytes core_soft_bytes core_hard_bytes", "observed address space")
    if address != {"soft_bytes": limits["bootstrap_address_space_bytes"], "hard_bytes": limits["bootstrap_address_space_bytes"], "core_soft_bytes": 0, "core_hard_bytes": 0}:
        raise ValueError("bootstrap did not retain reviewed inherited hard AS")
    tree = value["tree_boundary"]
    if tree.get("controller") != "cgroup_v2" or tree.get("job_id") != value["physical_job_id"] or tree.get("scope") != "supervisor_and_inherited_science_workers_helpers":
        raise ValueError("bootstrap lacks actual job-tree coverage")
    for key, cap in (("memory_max_bytes", limits["effective_tree_memory_bytes"]), ("swap_max_bytes", limits["effective_tree_swap_bytes"]), ("pids_max", limits["role_process_count_premise"]["total"])):
        positive(tree.get(key), key, 0 if key == "swap_max_bytes" else 1)
        if tree[key] > cap:
            raise ValueError("bootstrap tree bound exceeds release")
    for key, cap in (("sampled_kernel_tasks", tree["pids_max"]), ("sampled_memory_bytes", tree["memory_max_bytes"] + limits["memory_overshoot_bytes"]), ("sampled_swap_bytes", tree["swap_max_bytes"] + limits["swap_overshoot_bytes"])):
        if positive(tree.get(key), key, 0) > cap:
            raise ValueError("bootstrap observed tree usage exceeds release")
    if tree.get("pids_count_basis") != "kernel_tasks_including_threads":
        raise ValueError("bootstrap task-count coverage is unknown")
    raw = load_record(value["current_allocation"]["raw_evidence_record"], read)
    if raw.get("returncode") != 0 or raw.get("command_arguments") != ["scontrol", "show", "job", "-o", value["logical_job_id"]]:
        raise ValueError("bootstrap has no actual allocation evidence")
    actual = normalize_task(raw["stdout"], value["logical_job_id"], value["current_allocation"]["raw_evidence_record"])
    if actual["physical_job_id"] != value["physical_job_id"] or any(actual[k] != value["current_allocation"][k] for k in actual if k != "observed_at_utc"):
        raise ValueError("bootstrap allocation differs from raw scheduler evidence")
    return value


def verify_allocation_final(bundle, record, stage, task, read, *, physical_job_id=None):
    value = exact(load_record(record, read), "schema_version kind status enforcement_record manifest_record bootstrap_record attempt_id stage array_task_id physical_job_id logical_job_id assigned_chunks completed_chunks not_attempted_chunks gate_records application_stream_records stream_bytes streams_complete resource_failure error created_at_utc", "allocation final receipt")
    if record["path"] != allocation_owner(value["attempt_id"], stage, task) + "/final.json" or value["schema_version"] != ENFORCEMENT_SCHEMA or value["kind"] != "sequential_allocation_final" or value["status"] != "completed" or value["resource_failure"] is not False or value["error"] is not None or value["streams_complete"] is not True or value["enforcement_record"] != bundle["enforcement_record"] or value["manifest_record"] != bundle["manifest_record"] or value["stage"] != stage or value["array_task_id"] != task:
        raise ValueError("missing/failed/foreign allocation final receipt")
    bootstrap = verify_bootstrap_receipt(bundle, value["bootstrap_record"], stage, task, read, physical_job_id=physical_job_id)
    if any(value[k] != bootstrap[k] for k in ("attempt_id", "physical_job_id", "logical_job_id")):
        raise ValueError("final receipt changed bootstrap allocation")
    chunks = assigned_chunks(stage, task) if stage in ARRAY_STAGES else [None]
    if value["assigned_chunks"] != chunks or value["completed_chunks"] != chunks or value["not_attempted_chunks"] != [] or len(value["gate_records"]) != len(chunks):
        raise ValueError("final receipt lacks all assigned scientific work")
    for chunk, gate_record in zip(chunks, value["gate_records"], strict=True):
        path = LOG + "/gates/" + stage + (f"_{chunk:02d}" if chunk is not None else "") + ".json"
        gate = load_record(gate_record, read)
        identity = gate.get("runtime_identity", {})
        if gate_record["path"] != path or gate.get("schema_version") != SCHEMA or gate.get("stage") != stage or gate.get("chunk_index") != chunk or gate.get("status") not in ("valid", "valid_with_warnings") or type(gate.get("error_count")) is not int or gate["error_count"] != 0 or gate.get("errors") != [] or gate.get("global_optimality_certified") is not False or gate.get("manifest_sha256") != bundle["manifest_record"]["sha256"] or identity.get("bootstrap_record") != value["bootstrap_record"]:
            raise ValueError("final receipt gate identity changed")
        if any(identity.get(key) != value[key] for key in ("attempt_id", "stage", "array_task_id", "physical_job_id", "logical_job_id", "enforcement_record", "manifest_record")) or identity.get("chunk_index") != chunk:
            raise ValueError("final receipt gate belongs to another allocation")
    exact(value["application_stream_records"], "stdout stderr", "application streams")
    exact(value["stream_bytes"], "stdout stderr", "application byte counts")
    for stream in ("stdout", "stderr"):
        stream_record = value["application_stream_records"][stream]
        if stream_record["path"] != allocation_owner(value["attempt_id"], stage, task) + "/application." + stream or stream_record["bytes"] != value["stream_bytes"][stream] or stream_record["bytes"] > bundle["enforcement"]["stage_limits"][stage]["application_" + stream + "_bytes"]:
            raise ValueError("application stream receipt exceeds allocation budget")
        load_bytes(stream_record, read)
    return value


def completed_predecessor_receipts(bundle, receipt, stage, accounting, read):
    """Only completed predecessor allocations; never the current group's future final."""
    if stage == "preflight":
        return []
    previous = receipt["jobs"][STAGES.index(stage) - 1]
    rows = {row["logical_job_id"]: row for row in require_scheduler_prerequisites(receipt["jobs"], stage, accounting)}
    records = []
    for task in (range(task_count(previous["stage"])) if previous["stage"] in ARRAY_STAGES else (None,)):
        logical = previous["submission_job_id"] + ("_" + str(task) if task is not None else "")
        record, _ = _read_named_record(allocation_owner(receipt["attempt_id"], previous["stage"], task) + "/final.json", read)
        verify_allocation_final(bundle, record, previous["stage"], task, read, physical_job_id=rows[logical]["physical_job_id"])
        records.append(record)
    return records


def verify_all_allocation_receipts(bundle, receipt, accounting, read):
    """After scheduler completion, including validate_aggregate's now-existing final."""
    jobs = receipt["jobs"]
    if [job["stage"] for job in jobs] != list(STAGES) or len({job["submission_job_id"] for job in jobs}) != 8 or receipt.get("manifest_record") != bundle["manifest_record"] or receipt.get("stage_graph") != stage_graph() or receipt.get("task_slots") != TASK_SLOTS:
        raise ValueError("final acceptance lacks the exact accepted eight-stage graph")
    rows = {row["logical_job_id"]: row for row in accounting}
    if len(rows) != len(accounting):
        raise ValueError("duplicate final accounting")
    records = []
    for job in jobs:
        if job["account"] != bundle["environment"]["scheduler_account"] or job["requested_resources"] != bundle["resources"][job["stage"]] or job["logical_task_ids"] != logical_tasks(job["stage"], job["submission_job_id"]):
            raise ValueError("final acceptance job resource/owner mapping differs")
        required = logical_tasks(job["stage"], job["submission_job_id"])
        if job["stage"] in ARRAY_STAGES and job["submission_job_id"] in rows:
            required += [job["submission_job_id"]]
        if any(key not in rows or rows[key].get("state") != "COMPLETED" or rows[key].get("exit_code") != "0:0" for key in required):
            raise ValueError("whole allocation accounting is not completed")
        for key in required:
            if rows[key].get("user") != "t6s009077" or rows[key].get("account") != job["account"]:
                raise ValueError("final accounting belongs to another owner")
            verify_saved_accounting(rows[key], read)
        for task in (range(task_count(job["stage"])) if job["stage"] in ARRAY_STAGES else (None,)):
            logical = job["submission_job_id"] + ("_" + str(task) if task is not None else "")
            record, _ = _read_named_record(allocation_owner(receipt["attempt_id"], job["stage"], task) + "/final.json", read)
            verify_allocation_final(bundle, record, job["stage"], task, read, physical_job_id=rows[logical]["physical_job_id"])
            records.append(record)
    if len(records) != TASK_SLOTS:
        raise ValueError("final acceptance omitted an allocation")
    return records


def _bootstrap_bundle(args, bootstrap, attempt, role):
    cap = bootstrap["enforcement"]["submission_limits"]["read_bytes_max"]
    def read(path):
        relative_path(path)
        return _bounded_local_bytes(artifacts._repo_path(configuration.ROOT / path), cap)
    manifest_record, manifest = _read_named_record(args.manifest, read)
    metadata_record, _ = _read_named_record(args.metadata, read)
    if manifest_record["sha256"] != args.manifest_sha256 or metadata_record["sha256"] != args.metadata_sha256:
        raise ValueError("bootstrap manifest/M1 pins differ")
    wrapper = load_record(manifest["release_record"], read)
    release = load_record(wrapper["candidate_record"], read)
    environment = load_record(release["environment_record"], read)
    ops = InstalledSchedulerOps(environment["scheduler_account"], environment["scheduler_qos"], environment["scheduler_cluster"], attempt, bootstrap=bootstrap)
    task = task_for_chunk(args.stage, args.chunk_index) if args.chunk_index is not None else (int(os.environ["SLURM_ARRAY_TASK_ID"]) if args.stage in ARRAY_STAGES else None)
    ops.claim_bootstrap_budget(manifest_record, metadata_record, role=role, stage=args.stage, chunk=args.chunk_index if role == "science" else None, allocation=task)
    identity, core = ops.rebuild_scientific_identity(manifest_record, timeout=30)
    bundle = verify_release_records(manifest_record, metadata_record, ops.read_bytes, identity, core)
    if bundle["enforcement_record"] != bootstrap["record"] or bundle["enforcement"] != bootstrap["enforcement"]:
        raise ValueError("bootstrap enforcement is not the released contract")
    return bundle, ops


def _application_record(path):
    target = artifacts._repo_path(configuration.ROOT / path)
    with target.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path, "sha256": digest, "bytes": target.stat().st_size}


def allocation_supervisor(args):
    """One bounded supervisor, fresh science children, and one backward-pointing final."""
    from .slurm.submit import publish
    started = time.monotonic()
    env = dict(os.environ)
    stage, attempt = args.stage, env.get("SEQ_ATTEMPT_ID")
    if stage not in STAGES or env.get("SEQ_STAGE") != stage:
        raise ValueError("supervisor stage export differs")
    task = None
    if stage in ARRAY_STAGES:
        text = env.get("SLURM_ARRAY_TASK_ID", "")
        if not re.fullmatch(r"0|[1-9][0-9]?", text):
            raise ValueError("invalid packed array identity")
        task = int(text)
        chunks = assigned_chunks(stage, task)
    else:
        if env.get("SLURM_ARRAY_TASK_ID") is not None:
            raise ValueError("serial allocation has array identity")
        chunks = [None]
    owner = allocation_owner(attempt, stage, task)
    bootstrap = submission_bootstrap(env.get("SEQ_ENFORCEMENT_PATH"), env.get("SEQ_ENFORCEMENT_SHA256"), stage=stage)
    limits = bootstrap["enforcement"]["stage_limits"][stage]
    if env.get("SEQ_BOOTSTRAP_AS_BYTES") != str(limits["bootstrap_address_space_bytes"]):
        raise ResourceBoundaryError("shell AS export does not match release")
    initial_tree = actual_tree_boundary(limits, env)
    bundle, ops = _bootstrap_bundle(args, bootstrap, attempt, "allocation")
    policy = configure_installed_ops(ops, bundle, role="allocation", stage=stage, allocation=task)
    claim_record = _ops_record(LOG + "/submission_claim.json", ops, env.get("SEQ_CLAIM_SHA256"))
    claim = load_record(claim_record, ops.read_bytes)
    receipt = artifacts._decode(ops.read_bytes(claim["submission_receipt_path"]))
    job = receipt["jobs"][STAGES.index(stage)]
    logical = job["submission_job_id"] + ("_" + str(task) if task is not None else "")
    current = ops.inspect_tasks([{**job, "logical_task_ids": [logical]}], timeout=30)
    if len(current) != 1 or current[0]["physical_job_id"] != env.get("SLURM_JOB_ID") or claim["attempt_id"] != attempt or claim["manifest_record"] != bundle["manifest_record"]:
        raise ValueError("supervisor does not own the accepted physical allocation")
    check_task_snapshot(current[0], job, {"account": ops.account, "qos": ops.qos}, running=True)
    value = {"schema_version": ENFORCEMENT_SCHEMA, "kind": "sequential_allocation_bootstrap", "enforcement_record": bundle["enforcement_record"], "manifest_record": bundle["manifest_record"], "attempt_id": attempt, "stage": stage, "array_task_id": task, "physical_job_id": current[0]["physical_job_id"], "logical_job_id": logical, "address_space": bootstrap["address_space"], "tree_boundary": initial_tree, "current_allocation": current[0], "created_at_utc": datetime.now(timezone.utc).isoformat()}
    bootstrap_record = publish(owner + "/bootstrap.json", value, ops)
    env.update(SEQ_BOOTSTRAP_RECORD_PATH=bootstrap_record["path"], SEQ_BOOTSTRAP_RECORD_SHA256=bootstrap_record["sha256"], PYTHONDONTWRITEBYTECODE="1")
    scratch = REMOTE_ROOT + "/" + owner + "/scratch"
    checked_remote_path(scratch, ops.command)
    if ops.command(["mkdir", "-p", "--", scratch], timeout=30)["returncode"] != 0:
        raise ResourceBoundaryError("cannot create exact owned runtime scratch")
    for key in ("TMPDIR", "TMP", "TEMP", "XDG_CACHE_HOME", "MPLCONFIGDIR"):
        env[key] = scratch
    streams, stream_records, gates, completed = {}, {}, [], []
    counters = {"stdout": 0, "stderr": 0}
    error, resource_failure, streams_complete, exit_code = None, False, False, 1
    attempted = []
    def memory_check():
        actual = actual_tree_boundary(limits, env)
        if actual["job_root"] != initial_tree["job_root"] or actual["oom_kill_count"] != initial_tree["oom_kill_count"]:
            raise ResourceBoundaryError("job memory controller changed or recorded OOM kill")
    try:
        for name in ("stdout", "stderr"):
            path = owner + "/application." + name
            policy.admit(path, limits["application_" + name + "_bytes"])
            absolute = checked_remote_path(REMOTE_ROOT + "/" + path, ops.command)
            streams[name] = open(absolute, "xb")
        for chunk in chunks:
            remaining = limits["wall_seconds"] - (time.monotonic() - started)
            if remaining <= 0:
                raise ResourceBoundaryError("allocation-wide deadline exhausted before next chunk")
            attempted.append(chunk)
            command = [sys.executable, "-B", "-m", "experiments.sequential_vaccination_transition.runtime", "--science-child", "--manifest", args.manifest, "--manifest-sha256", args.manifest_sha256, "--metadata", args.metadata, "--metadata-sha256", args.metadata_sha256, "--stage", stage]
            if chunk is not None:
                command += ["--chunk-index", str(chunk)]
            result = bounded_process(command, timeout=remaining, stdout_bytes=limits["application_stdout_bytes"], stderr_bytes=limits["application_stderr_bytes"], grace=limits["shutdown_grace_seconds"], sinks=streams, counters=counters, environment=env, memory_check=memory_check)
            if result["returncode"] == 78:
                raise ResourceBoundaryError("science child refused a hard resource boundary", {"chunk_index": chunk})
            if result["returncode"] != 0:
                error = {"kind": "scientific_or_process_failure", "child_returncode": result["returncode"], "chunk_index": chunk, "unfinished_work": "unknown", "worker_cost_unknown_is_zero": False}
                break
            path = LOG + "/gates/" + stage + (f"_{chunk:02d}" if chunk is not None else "") + ".json"
            record, gate = _read_named_record(path, ops.read_bytes)
            verify_stage_gate_identity(bundle, gate, stage, chunk, ops.read_bytes)
            if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or gate.get("errors") != []:
                raise ValueError("child exited without its successful scientific gate")
            gates.append(record); completed.append(chunk)
        streams_complete = True
        if completed == chunks:
            exit_code = 0
    except (ResourceBoundaryError, artifacts.PublicationLimitError, MemoryError) as exc:
        resource_failure = True
        error = {"kind": "hard_resource_failure", "exception_type": type(exc).__name__, "message": str(exc), "original_diagnostic_published": False, "unfinished_work": "unknown", "unseen_stream_suffix_bytes": None}
        try:
            publish(owner + "/overflow.json", {"schema_version": ENFORCEMENT_SCHEMA, "kind": "sequential_resource_overflow", "enforcement_record": bundle["enforcement_record"], "bootstrap_record": bootstrap_record, "attempted_chunks": attempted, "completed_chunks": completed, "stream_bytes": counters, "error": error}, ops)
        except Exception:
            pass
    except Exception as exc:
        error = {"kind": "supervisor_failure", "exception_type": type(exc).__name__, "message": str(exc), "unfinished_work": "unknown"}
    finally:
        for name, stream in streams.items():
            try:
                stream.flush(); os.fsync(stream.fileno()); stream.close()
                stream_records[name] = _application_record(owner + "/application." + name)
                if stream_records[name]["bytes"] != counters[name]:
                    raise ResourceBoundaryError("application byte ledger differs")
            except Exception:
                exit_code, streams_complete = 1, False
                error = {"kind": "application_stream_finalize_failed", "original_diagnostic_published": False}
                if not stream.closed:
                    try:
                        stream.close()
                    except Exception:
                        pass
    if error is not None or set(stream_records) != {"stdout", "stderr"} or not streams_complete:
        exit_code = 1
    final = {"schema_version": ENFORCEMENT_SCHEMA, "kind": "sequential_allocation_final", "status": "completed" if exit_code == 0 else "failed", "enforcement_record": bundle["enforcement_record"], "manifest_record": bundle["manifest_record"], "bootstrap_record": bootstrap_record, "attempt_id": attempt, "stage": stage, "array_task_id": task, "physical_job_id": current[0]["physical_job_id"], "logical_job_id": logical, "assigned_chunks": chunks, "completed_chunks": completed, "not_attempted_chunks": [c for c in chunks if c not in attempted], "gate_records": gates, "application_stream_records": stream_records, "stream_bytes": counters, "streams_complete": streams_complete, "resource_failure": resource_failure, "error": error, "created_at_utc": datetime.now(timezone.utc).isoformat()}
    publish(owner + "/final.json", final, ops)
    return exit_code


def science_child(args):
    stage = args.stage
    bootstrap = submission_bootstrap(os.environ.get("SEQ_ENFORCEMENT_PATH"), os.environ.get("SEQ_ENFORCEMENT_SHA256"), stage=stage)
    bootstrap["address_space"] = require_address_space(bootstrap["enforcement"]["stage_limits"][stage]["bootstrap_address_space_bytes"], lower_to=bootstrap["enforcement"]["stage_limits"][stage]["science_address_space_bytes"])
    actual_tree_boundary(bootstrap["enforcement"]["stage_limits"][stage])
    bundle, ops = _bootstrap_bundle(args, bootstrap, os.environ.get("SEQ_ATTEMPT_ID"), "science")
    task = task_for_chunk(stage, args.chunk_index) if stage in ARRAY_STAGES else None
    receipt_record, _ = _read_named_record(os.environ.get("SEQ_BOOTSTRAP_RECORD_PATH"), ops.read_bytes)
    if receipt_record["sha256"] != os.environ.get("SEQ_BOOTSTRAP_RECORD_SHA256"):
        raise ValueError("science child bootstrap pin differs")
    receipt = verify_bootstrap_receipt(bundle, receipt_record, stage, task, ops.read_bytes, physical_job_id=os.environ.get("SLURM_JOB_ID"))
    if receipt["attempt_id"] != os.environ.get("SEQ_ATTEMPT_ID") or os.environ.get("SEQ_STAGE") != stage:
        raise ValueError("science child belongs to another bootstrap owner")
    # The first science import follows the complete release and inherited-bound checks.
    from . import run
    try:
        run.execute_stage(run.load_run(args.manifest, args.manifest_sha256, args.metadata, args.metadata_sha256), stage, args.chunk_index, runtime_ops=ops)
    except (ResourceBoundaryError, artifacts.PublicationLimitError):
        return 78
    return 0


def group_prefix_records(bundle, stage, chunk, identity, read_bytes):
    """Require successful earlier chunks in this allocation before advancing.

    This checks saved gate/claim identities only; it never replays science.
    All gates retain their original per-chunk owners and must come from this
    exact physical allocation, so a partial allocation cannot be resumed.
    """
    if chunk is None:
        if stage in ARRAY_STAGES or stage not in STAGES:
            raise ValueError("invalid serial group prefix")
        return []
    records = []
    for earlier in assigned_chunks(stage, task_for_chunk(stage, chunk)):
        if earlier >= chunk:
            break
        path = LOG + "/gates/" + stage + f"_{earlier:02d}.json"
        raw = read_bytes(path)
        record = {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
        gate = artifacts._decode(raw)
        if gate.get("schema_version") != SCHEMA or gate.get("stage") != stage or type(gate.get("chunk_index")) is not int or gate["chunk_index"] != earlier or gate.get("manifest_sha256") != bundle["manifest_record"]["sha256"] or gate.get("status") not in ("valid", "valid_with_warnings") or type(gate.get("error_count")) is not int or gate["error_count"] != 0 or gate.get("errors") != [] or gate.get("global_optimality_certified") is not False:
            raise ValueError("earlier packed chunk has no successful scientific gate")
        previous = verify_stage_gate_identity(bundle, gate, stage, earlier, read_bytes)
        if any(previous[key] != identity[key] for key in ("attempt_id", "logical_job_id", "physical_job_id", "array_job_id", "array_task_id")):
            raise ValueError("packed chunk prefix belongs to another allocation")
        records.append(record)
    return records


def enter_stage(bundle, stage, chunk, ops=None, environment=None):
    """Authenticate actual scheduler identity, then create one exclusive claim."""
    from .slurm.submit import publish
    ensure_integrated()
    supplied = os.environ if environment is None else environment
    # Scheduler prefixes may also contain credentials such as SLURM_JWT.
    # Retain only the exact identity fields this boundary actually consumes.
    env = {key: supplied[key] for key in RUNTIME_ENVIRONMENT_KEYS if key in supplied}
    for key, expected in (("SEQ_METADATA_PATH", bundle["metadata_record"]["path"]), ("SEQ_METADATA_SHA256", bundle["metadata_record"]["sha256"])):
        if env.get(key) != expected:
            raise ValueError("runtime metadata export differs")
    if ops is None:
        raise ResourceBoundaryError("stage entry requires the already guarded in-process science adapter")
    identity, core = ops.rebuild_scientific_identity(bundle["manifest_record"], timeout=30)
    fresh = verify_release_records(bundle["manifest_record"], bundle["metadata_record"], lambda p: ops.read_bytes(p, timeout=30), identity, core)
    if fresh != bundle:
        raise ValueError("release changed before runtime entry")
    policy = configure_installed_ops(ops, bundle, role="stage", stage=stage, chunk=chunk, attempt_id=env.get("SEQ_ATTEMPT_ID"))
    claim_record = _ops_record(LOG + "/submission_claim.json", ops, env.get("SEQ_CLAIM_SHA256"))
    claim = load_record(claim_record, ops.read_bytes)
    receipt_record = _ops_record(claim["submission_receipt_path"], ops)
    accepted_record = _ops_record(claim["accepted_marker_path"], ops)
    authorization_record = _ops_record(claim["release_authorization_path"], ops)
    receipt = load_record(receipt_record, ops.read_bytes)
    job = receipt["jobs"][STAGES.index(stage)]
    logical = job["submission_job_id"] + ("_" + str(task_for_chunk(stage, chunk)) if chunk is not None else "")
    current = ops.inspect_tasks([{**job, "logical_task_ids": [logical]}], timeout=30)
    if len(current) != 1:
        raise ValueError("runtime inspection did not identify exactly one task")
    previous = receipt["jobs"][STAGES.index(stage) - 1] if stage != "preflight" else None
    accounting = ops.inspect_accounting(previous, timeout=30) if previous else []
    runtime_identity = verify_runtime_identity(bundle, claim_record, receipt_record, accepted_record, authorization_record, current[0], accounting, env, stage, chunk, ops.read_bytes)
    predecessor_records = completed_predecessor_receipts(bundle, receipt, stage, accounting, ops.read_bytes)
    prefix = group_prefix_records(bundle, stage, chunk, runtime_identity, ops.read_bytes)
    path = LOG + "/submissions/" + claim["attempt_id"] + "/stage_claims/" + stage + ("_" + str(chunk) if chunk is not None else "") + ".json"
    value = {"schema_version": SCHEMA, "kind": "sequential_stage_claim", "runtime_identity": runtime_identity, "current_allocation": current[0], "prerequisite_accounting": accounting, "predecessor_final_records": predecessor_records, "prior_group_gate_records": prefix, "runtime_environment": env, "submission_claim_record": claim_record, "created_at_utc": datetime.now(timezone.utc).isoformat()}
    record = publish(path, value, ops)
    return {"stage_claim_record": record, "runtime_identity": runtime_identity, "publication_policy": policy}


def verify_stage_gate_identity(bundle, gate, stage, chunk, read_bytes):
    """Gate must bind the exact saved runtime claim, not a copied JobId string."""
    record = gate["stage_claim_record"]
    claim = exact(load_record(record, read_bytes), "schema_version kind runtime_identity current_allocation prerequisite_accounting predecessor_final_records prior_group_gate_records runtime_environment submission_claim_record created_at_utc", "stage claim")
    saved = claim["runtime_identity"]
    expected = LOG + "/submissions/" + saved["attempt_id"] + "/stage_claims/" + stage + ("_" + str(chunk) if chunk is not None else "") + ".json"
    if claim["schema_version"] != SCHEMA or claim["kind"] != "sequential_stage_claim" or record["path"] != expected:
        raise ValueError("stage gate points at another stage claim")
    allocation = claim["current_allocation"]
    raw = load_record(allocation["raw_evidence_record"], read_bytes)
    if raw.get("returncode") != 0 or raw.get("command_arguments") != ["scontrol", "show", "job", "-o", allocation["logical_job_id"]]:
        raise ValueError("stage claim lacks actual scoped scontrol output")
    normalized = normalize_task(raw["stdout"], allocation["logical_job_id"], allocation["raw_evidence_record"])
    if any(normalized[k] != allocation[k] for k in normalized if k != "observed_at_utc"):
        raise ValueError("stored allocation differs from raw scheduler evidence")
    for row in claim["prerequisite_accounting"]:
        verify_saved_accounting(row, read_bytes)
    identity = verify_runtime_identity(bundle, claim["submission_claim_record"], saved["submission_receipt_record"], saved["accepted_marker_record"], saved["release_authorization_record"], claim["current_allocation"], claim["prerequisite_accounting"], claim["runtime_environment"], stage, chunk, read_bytes)
    if saved != identity or gate["runtime_identity"] != identity:
        raise ValueError("scientific gate runtime identity was not independently reconstructed")
    receipt = load_record(saved["submission_receipt_record"], read_bytes)
    if claim["predecessor_final_records"] != completed_predecessor_receipts(bundle, receipt, stage, claim["prerequisite_accounting"], read_bytes):
        raise ValueError("completed predecessor final receipts changed")
    if claim["prior_group_gate_records"] != group_prefix_records(bundle, stage, chunk, identity, read_bytes):
        raise ValueError("packed chunk prefix gates changed after stage admission")
    return identity


def verify_saved_accounting(row, read):
    evidence = load_record(row["raw_evidence_record"], read)
    if evidence.get("returncode") != 0 or evidence.get("command_arguments", [])[:4] != ["sacct", "-n", "-P", "-X"]:
        raise ValueError("stage claim lacks raw accounting evidence")
    fields = ["JobID", "JobIDRaw", "User", "Account", "State", "ExitCode"]
    matches = [r for r in pipe_rows(evidence["stdout"], fields) if r["JobID"] == row["logical_job_id"]]
    if len(matches) != 1 or any(matches[0][key] != row[name] for key, name in (("JobIDRaw", "physical_job_id"), ("User", "user"), ("Account", "account"), ("State", "state"), ("ExitCode", "exit_code"))):
        raise ValueError("stored prerequisite differs from raw accounting")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check-integration", action="store_true")
    mode.add_argument("--allocation-supervisor", action="store_true")
    mode.add_argument("--science-child", action="store_true")
    parser.add_argument("--manifest")
    parser.add_argument("--manifest-sha256")
    parser.add_argument("--metadata")
    parser.add_argument("--metadata-sha256")
    parser.add_argument("--stage", choices=STAGES)
    parser.add_argument("--chunk-index", type=int)
    args = parser.parse_args()
    ensure_integrated()
    if args.check_integration:
        return 0
    if not all((args.manifest, args.manifest_sha256, args.metadata, args.metadata_sha256, args.stage)):
        parser.error("resource entry requires exact manifest/M1 pins and stage")
    try:
        return allocation_supervisor(args) if args.allocation_supervisor else science_child(args)
    except (ResourceBoundaryError, artifacts.PublicationLimitError, MemoryError):
        return 78


if __name__ == "__main__":
    raise SystemExit(main())
