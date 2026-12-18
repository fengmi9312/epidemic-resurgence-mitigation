"""In-memory contract tests. No live adapter, filesystem claim or science run."""
from copy import deepcopy
import hashlib

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from experiments.sequential_vaccination_transition.slurm import submit


def resource_table():
    return {s: {"workers": 1, "requested_cpus_per_task": 2, "accepted_cpus_min": 2, "accepted_cpus_max": 4, "nodes": 1, "ntasks": 1, "memory_mib": 256, "wall_seconds": 120, "partition": "test_partition", "array_concurrency": 2 if s in rt.ARRAY_STAGES else None, "exclusive_node": False, "requeue": False} for s in rt.STAGES}


def capacity_value():
    return {"user": "t6s009077", "account": "test_account", "cluster": "test_cluster", "qos": "test_qos", "effective_limits_resolved": True, "quota_scopes": [{"scope": "account", "current_submitted": 0, "max_submit": 300}], "running_account_cpus": 0, "account_cpu_limit": 100, "running_account_nodes": 0, "account_node_limit": 10, "running_account_jobs": 0, "account_job_limit": 10, "partitions": {"test_partition": {"active": True, "node_cpus": 64, "node_memory_mib": 2048, "memory_limit": {"scope": "node", "state": "unlimited", "mib": None}, "max_time_state": "finite", "max_time_seconds": 3600, "account_allowed": True, "qos_allowed": True}}, "evidence_records": []}


class MemoryOps:
    def __init__(self):
        self.is_test_adapter = True
        self.attempt_id = "mock_attempt"
        self.files, self.commands, self.published = {}, [], []
        self.capacity = capacity_value()
        self.capacity_calls = 0
        self.submit_calls = 0
        self.fail_sbatch = None
        self.bad_stdout = None
        self.fail_release = False
        self.snapshot_mutator = None
        self.escape = None
        self.fail_result_publication = False
        self.identity_calls = 0
        records = [self.put(p, b"mock-code") for p in rt.CODE]
        self.bundle = {"manifest_record": self.put(rt.MANIFEST_PATH, {}), "metadata_record": self.put(rt.RELEASE_ROOT + "/M1.json", {}), "manifest": {"code_records": records, "release_record": self.put(rt.RELEASE_ROOT + "/RELEASE.json", {})}, "release": {"resource_plan_record": self.put(rt.RELEASE_ROOT + "/resource_plan.json", {}), "environment_record": self.put(rt.RELEASE_ROOT + "/environment.json", {}), "deployment_receipt_record": self.put(rt.RELEASE_ROOT + "/D1.json", {})}, "environment": {"scheduler_account": "test_account", "scheduler_qos": "test_qos", "scheduler_cluster": "test_cluster"}, "resource_plan": {}, "resources": resource_table(), "code_records_sha256": artifacts.json_sha256(records), "allocation_upper_bounds": rt.allocation_bounds(resource_table())}
        # Explicit in-memory software evidence; never a production admission.
        from tests.experiments.test_sequential_enforcement_runtime import enforcement_value
        self.bundle["manifest"].update(scientific_execution_core={"fixture": "core"}, source_identity={"fixture": "source"})
        self.bundle["enforcement"] = enforcement_value(resource_table(), self.put)
        self.bundle["enforcement_record"] = self.put(rt.RELEASE_ROOT + "/enforcement.json", self.bundle["enforcement"])

    def put(self, path, value):
        raw = value if type(value) is bytes else artifacts.canonical_json_bytes(value)
        self.files[path] = raw
        return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}

    def read_bytes(self, path, timeout=None):
        return self.files[path]

    def exists(self, path, timeout=None):
        return path in self.files

    def write_exclusive(self, absolute, raw, timeout):
        assert 0 < timeout <= 30
        relative = absolute.removeprefix(rt.REMOTE_ROOT + "/")
        assert relative not in self.files
        if self.fail_result_publication and "001_result_preflight" in relative:
            raise OSError("injected publication failure")
        self.files[relative] = raw

    def link_exclusive(self, source, destination, timeout):
        assert 0 < timeout <= 30
        relative = destination.removeprefix(rt.REMOTE_ROOT + "/")
        assert relative not in self.files
        self.files[relative] = self.files[source.removeprefix(rt.REMOTE_ROOT + "/")]
        self.published.append((relative, self.submit_calls))

    def command(self, arguments, timeout):
        assert 0 < timeout <= 60
        self.commands.append(arguments)
        result = {"returncode": 0, "stdout": "", "stderr": ""}
        if arguments[0] == "realpath":
            result["stdout"] = self.escape or arguments[-1]
        elif arguments[0] == "sbatch":
            self.submit_calls += 1
            if self.fail_sbatch == self.submit_calls:
                raise TimeoutError("lost sbatch response")
            result["stdout"] = self.bad_stdout or str(1000 + self.submit_calls) + ";test_cluster\n"
        elif arguments[:2] == ["scontrol", "release"]:
            assert self.submit_calls == 8
            assert any(p.endswith("/accepted.json") for p in self.files)
            assert any(p.endswith("/release_authorization.json") for p in self.files)
            if self.fail_release:
                raise TimeoutError("lost release response")
        elif arguments[:3] != ["mkdir", "-p", "--"]:
            raise AssertionError("unexpected command " + repr(arguments))
        return result

    def rebuild_scientific_identity(self, record, timeout):
        self.identity_calls += 1
        return {"mock": "identity"}, {"mock": "core"}

    def claim_bootstrap_budget(self, manifest_record, metadata_record, *, role):
        # In-memory model of the early, unreviewed budget lock. It is separate
        # from submission.publish and from release/scientific acceptance.
        assert role == "submission"
        path = rt.LOG + "/submission_bootstrap_claim.json"
        if path in self.files or path + ".publishing.tmp" in self.files:
            raise FileExistsError("bootstrap budget already owned")
        value = {"fixture_only": True, "kind": "bootstrap_budget_lock_not_acceptance", "manifest_record": manifest_record, "metadata_record": metadata_record, "enforcement_record": self.bundle["enforcement_record"]}
        self.put(path + ".publishing.tmp", value)
        self.bootstrap_claim = self.put(path, value)
        return self.bootstrap_claim

    def inspect_capacity(self, timeout):
        self.capacity_calls += 1
        value = deepcopy(self.capacity)
        if self.capacity_calls > 1:
            value["quota_scopes"][0]["current_submitted"] += rt.TASK_SLOTS
        value["evidence_records"] = [self.put(rt.LOG + "/evidence/capacity" + str(self.capacity_calls) + ".json", value)]
        return value

    def inspect_tasks(self, jobs, timeout):
        records = []
        for job in jobs:
            for task in job["logical_task_ids"]:
                index = int(task.split("_")[1]) if "_" in task else None
                parent, request = job["submission_job_id"], job["requested_resources"]
                physical = None if index is not None else parent
                def log(key):
                    return job[key].replace("%A", parent).replace("%a", str(index)).replace("%j", physical or parent)
                value = {"logical_job_id": task, "physical_job_id": physical, "array_job_id": parent if index is not None else None, "array_task_id": index, "user": "t6s009077", "account": "test_account", "partition": "test_partition", "qos": "test_qos", "state": "PENDING", "reason": "JobHeldUser" if job["stage"] == "preflight" else "Dependency", "num_nodes": 1, "num_tasks": 1, "cpus_per_task": 2, "total_cpus": 4, "memory_value": 256, "memory_unit": "MiB", "memory_scope": "node", "normalized_memory_mib": 256, "time_limit_seconds": 120, "work_dir": rt.REMOTE_ROOT, "stdout_path": log("stdout_template"), "stderr_path": log("stderr_template"), "command_path": rt.REMOTE_ROOT + "/" + rt.CODE[-1], "dependency_raw": "afterok:" + ":".join(job["dependency_job_ids"]) if job["dependency_job_ids"] else "", "dependency_ids": job["dependency_job_ids"].copy(), "requeue": False, "restart_count": 0, "batch_host": None, "node_list": None, "observed_at_utc": "2026-11-02T00:00:00Z"}
                value["raw_evidence_record"] = self.put(rt.LOG + "/evidence/task_" + task + ".json", value)
                records.append(value)
        if self.snapshot_mutator:
            self.snapshot_mutator(records)
        return records


@pytest.fixture
def fake(monkeypatch):
    ops = MemoryOps()
    # These two mocks represent FUTURE integration; production still refuses.
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    return ops


def invoke(ops):
    return submit.submit_full_dag(ops.bundle["manifest_record"], ops.bundle["metadata_record"], "mock_attempt", ops)


def failure(ops, caught):
    return artifacts._decode(ops.read_bytes(caught.value.failure_record["path"]))


def test_missing_integration_marker_rejects_before_any_io(monkeypatch):
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: (_ for _ in ()).throw(RuntimeError("unintegrated")))
    with pytest.raises(RuntimeError, match="unintegrated"):
        invoke(ops)
    assert ops.commands == [] and ops.published == [] and ops.identity_calls == 0


def test_complete_chain_held_until_all_48_scheduler_tasks_accepted(fake):
    value = invoke(fake)
    assert value["status"] == "released_unvalidated"
    assert fake.submit_calls == 8
    calls = [x for x in fake.commands if x[0] == "sbatch"]
    assert "--hold" in calls[0] and all("--hold" not in c for c in calls[1:])
    assert [next(v for v in c if v.startswith("--array=")) for c in calls if any(v.startswith("--array=") for v in c)] == ["--array=0-11%2", "--array=0-9%2", "--array=0-11%2", "--array=0-9%2"]
    assert sum(len(j["logical_task_ids"]) for j in value["jobs"]) == 48
    for index, command in enumerate(calls[1:], 1):
        assert "--dependency=afterok:" + str(1000 + index) in command
        assert "--kill-on-invalid-dep=yes" in command
    assert all(n == 8 for p, n in fake.published if p.endswith(("/accepted.json", "/submission.json", "/release_authorization.json")))
    assert len([c for c in fake.commands if c[:2] == ["scontrol", "release"]]) == 1
    receipt = artifacts._decode(fake.read_bytes(value["submission_receipt_record"]["path"]))
    assert receipt["status"] == "accepted_held"
    assert receipt["allocation_upper_bounds"]["accepted_allocation_cpu_hours_upper_bound"] == 48 * 4 * 120 / 3600


def test_duplicate_global_claim_prohibits_other_attempt(fake):
    invoke(fake)
    before = len(fake.commands)
    with pytest.raises(FileExistsError, match="global claim"):
        submit.submit_full_dag(fake.bundle["manifest_record"], fake.bundle["metadata_record"], "other_attempt", fake)
    assert len(fake.commands) == before


def test_47_slots_refuse_after_budget_guard_before_global_claim_or_sbatch(fake):
    fake.capacity["quota_scopes"][0]["max_submit"] = 47
    with pytest.raises(ValueError, match="48-task"):
        invoke(fake)
    assert fake.submit_calls == 0
    assert [p for p, _ in fake.published] == [rt.LOG + "/submission_admission_claim.json"]


@pytest.mark.parametrize("field,value", [("effective_limits_resolved", False), ("account_cpu_limit", 7), ("account_node_limit", 1), ("account_job_limit", 1)])
def test_resource_headroom_requires_all_resolved_limits(fake, field, value):
    fake.capacity[field] = value
    with pytest.raises(ValueError):
        invoke(fake)
    assert fake.submit_calls == 0
    assert [p for p, _ in fake.published] == [rt.LOG + "/submission_admission_claim.json"]


@pytest.mark.parametrize("at", [1, 4, 8])
def test_unknown_sbatch_preserves_claim_and_known_ids_without_retry(fake, at):
    fake.fail_sbatch = at
    with pytest.raises(submit.SubmissionStopped) as caught:
        invoke(fake)
    value = failure(fake, caught)
    assert len(value["known_jobs"]) == at - 1
    assert value["unknown_job_outcome"] and value["no_retry"] and value["no_cancel"]
    assert fake.submit_calls == at and value["accepted_marker_record"] is None
    assert not any(x[:2] == ["scontrol", "release"] or x[0] == "scancel" for x in fake.commands)


@pytest.mark.parametrize("text", ["1001;foreign_cluster\n", "Submitted batch job 1001\n", "1001\n1002\n"])
def test_ambiguous_or_foreign_sbatch_response_never_accepted(fake, text):
    fake.bad_stdout = text
    with pytest.raises(submit.SubmissionStopped) as caught:
        invoke(fake)
    assert failure(fake, caught)["unknown_job_outcome"] is True and fake.submit_calls == 1


def test_result_event_write_failure_keeps_raw_response(fake):
    fake.fail_result_publication = True
    with pytest.raises(submit.SubmissionStopped) as caught:
        invoke(fake)
    value = failure(fake, caught)
    assert artifacts._decode(fake.read_bytes(value["stdout_record"]["path"]))["text"] == "1001;test_cluster\n"
    assert value["unknown_job_outcome"] is True and fake.submit_calls == 1


@pytest.mark.parametrize("field,value", [("total_cpus", 8), ("normalized_memory_mib", 512), ("time_limit_seconds", 121), ("work_dir", rt.REMOTE_ROOT + "-backup"), ("account", "other"), ("partition", "other"), ("stdout_path", "/tmp/log"), ("command_path", "/tmp/run"), ("requeue", True), ("restart_count", 1), ("reason", "Resources"), ("dependency_ids", ["9999"])])
def test_actual_allocation_mismatch_stops_while_held(fake, field, value):
    fake.snapshot_mutator = lambda rows: rows[0].__setitem__(field, value)
    with pytest.raises(submit.SubmissionStopped) as caught:
        invoke(fake)
    assert failure(fake, caught)["accepted_marker_record"] is None
    assert not any(x[:2] == ["scontrol", "release"] for x in fake.commands)


def test_missing_array_element_is_not_accepted(fake):
    fake.snapshot_mutator = lambda rows: rows.pop(4)
    with pytest.raises(submit.SubmissionStopped, match="48 scheduler"):
        invoke(fake)


def test_release_timeout_never_repeated_and_accepted_is_not_scientific_success(fake):
    fake.fail_release = True
    with pytest.raises(submit.SubmissionStopped) as caught:
        invoke(fake)
    value = failure(fake, caught)
    assert value["accepted_marker_record"] is not None and value["unknown_job_outcome"] is True
    assert value["scientific_started"] is None
    assert len([c for c in fake.commands if c[:2] == ["scontrol", "release"]]) == 1


def test_realpath_similar_prefix_and_symlink_escape_prevent_mutation(fake):
    fake.escape = rt.REMOTE_ROOT + "-backup/path"
    with pytest.raises(ValueError, match="exact authorized"):
        invoke(fake)
    assert not any(c[0] in ("sbatch", "mkdir") for c in fake.commands)
    assert fake.published == []


def test_missing_release_proof_keeps_only_bootstrap_budget_lock(fake, monkeypatch):
    def fail(*args):
        raise ValueError("M1 is incomplete")
    monkeypatch.setattr(rt, "verify_release_records", fail)
    with pytest.raises(ValueError, match="M1"):
        invoke(fake)
    assert fake.commands == [] and fake.published == []
    assert rt.LOG + "/submission_bootstrap_claim.json" in fake.files
    assert rt.LOG + "/submission_admission_claim.json" not in fake.files


def test_all_predecessor_tasks_and_visible_parent_must_succeed(fake):
    jobs = invoke(fake)["jobs"]
    previous = jobs[1]
    rows = [{"logical_job_id": t, "state": "COMPLETED", "exit_code": "0:0"} for t in previous["logical_task_ids"]]
    assert len(rt.require_scheduler_prerequisites(jobs, "B_audit", rows)) == 12
    with pytest.raises(ValueError):
        rt.require_scheduler_prerequisites(jobs, "B_audit", rows[:-1])
    rows.append({"logical_job_id": previous["submission_job_id"], "state": "FAILED", "exit_code": "1:0"})
    with pytest.raises(ValueError):
        rt.require_scheduler_prerequisites(jobs, "B_audit", rows)


def test_distinct_physical_array_id_is_required_only_at_runtime(fake):
    jobs = invoke(fake)["jobs"]
    snapshot = fake.inspect_tasks(jobs, timeout=30)[1]
    snapshot["state"] = "RUNNING"
    with pytest.raises(ValueError, match="real running"):
        rt.check_task_snapshot(snapshot, jobs[1], fake.capacity, running=True)
    snapshot["physical_job_id"] = "999001"
    rt.check_task_snapshot(snapshot, jobs[1], fake.capacity, running=True)


def test_sbatch_enters_only_bounded_supervisor_and_never_allocates_cache():
    from pathlib import Path
    text = (Path(rt.__file__).parent / "slurm/run.sbatch").read_text()
    commands = "\n".join(line for line in text.splitlines() if not line.startswith("#"))
    assert "--metadata-sha256" in commands and "--manifest-sha256" in commands
    assert 'exec "$project_root/.conda-env/bin/python"' in commands
    assert "sequential_vaccination_transition.runtime --allocation-supervisor" in commands
    assert "sequential_vaccination_transition.run " not in commands
    assert "mkdir" not in commands and "sbatch " not in commands
    assert "SLURM_ARRAY_TASK_ID < task_count" in commands
    assert "chunk<36; chunk+=task_count" not in commands
    assert commands.index('ulimit -S -v') < commands.index('ulimit -H -v') < commands.index('exec "$project_root/.conda-env/bin/python"')
    assert "task_count=12" in commands and "task_count=10" in commands


def scheduler_line(value):
    fields = {"JobId": value["physical_job_id"] or value["logical_job_id"], "UserId": "t6s009077(21735)", "Account": value["account"], "QOS": value["qos"], "Partition": value["partition"], "JobState": value["state"], "Reason": value["reason"], "NumNodes": value["num_nodes"], "NumTasks": value["num_tasks"], "CPUs/Task": value["cpus_per_task"], "NumCPUs": value["total_cpus"], "MinMemoryNode": str(value["normalized_memory_mib"]) + "M", "TimeLimit": "00:02:00", "WorkDir": value["work_dir"], "StdOut": value["stdout_path"], "StdErr": value["stderr_path"], "Command": value["command_path"], "Dependency": value["dependency_raw"] or "(null)", "Requeue": 0, "Restarts": 0}
    if value["array_job_id"] is not None:
        fields.update(ArrayJobId=value["array_job_id"], ArrayTaskId=value["array_task_id"])
    return " ".join(k + "=" + str(v) for k, v in fields.items())


@pytest.mark.parametrize("extra_environment", [{}, {"SLURM_JWT": "synthetic-do-not-save", "SEQ_ACCESS_TOKEN": "synthetic-do-not-save", "OTHER_SECRET": "synthetic-do-not-save"}])
def test_runtime_entry_claim_is_exclusive_and_gate_replays_actual_allocation(fake, extra_environment):
    value = invoke(fake)
    receipt = artifacts._decode(fake.read_bytes(value["submission_receipt_record"]["path"]))
    job = receipt["jobs"][0]
    old_inspect = fake.inspect_tasks
    def running(jobs, timeout):
        rows = old_inspect(jobs, timeout)
        for row in rows:
            row.update(state="RUNNING", reason="None")
            text = scheduler_line(row)
            evidence = fake.put(rt.LOG + "/evidence/runtime_" + row["logical_job_id"] + ".json", {"command_arguments": ["scontrol", "show", "job", "-o", row["logical_job_id"]], "stdout": text, "stderr": "", "returncode": 0})
            normalized = rt.normalize_task(text, row["logical_job_id"], evidence)
            row.clear(); row.update(normalized)
        return rows
    fake.inspect_tasks = running
    expected_environment = {**job["exported_contract"], "SLURM_JOB_ID": job["submission_job_id"]}
    from tests.experiments.test_sequential_enforcement_runtime import bootstrap_fixture
    _, bootstrap_env = bootstrap_fixture(fake, job, running([job], 30)[0])
    expected_environment.update(bootstrap_env)
    env = {**expected_environment, **extra_environment}
    entry = rt.enter_stage(fake.bundle, "preflight", None, fake, env)
    assert entry["runtime_identity"]["physical_job_id"] == job["submission_job_id"]
    assert rt.verify_stage_gate_identity(fake.bundle, entry, "preflight", None, fake.read_bytes) == entry["runtime_identity"]
    with pytest.raises(FileExistsError):
        rt.enter_stage(fake.bundle, "preflight", None, fake, env)
    corrupted = deepcopy(entry)
    corrupted["runtime_identity"]["physical_job_id"] = "9999"
    with pytest.raises(ValueError):
        rt.verify_stage_gate_identity(fake.bundle, corrupted, "preflight", None, fake.read_bytes)
    claim = artifacts._decode(fake.read_bytes(entry["stage_claim_record"]["path"]))
    saved_keys = tuple(key for key in rt.RUNTIME_ENVIRONMENT_KEYS if key in expected_environment)
    assert claim["runtime_environment"] == {key: expected_environment[key] for key in saved_keys}
    assert not set(extra_environment) & set(claim["runtime_environment"])
    assert b"synthetic-do-not-save" not in fake.read_bytes(entry["stage_claim_record"]["path"])
    claim["current_allocation"]["total_cpus"] += 1
    corrupted["stage_claim_record"] = fake.put(entry["stage_claim_record"]["path"], claim)
    with pytest.raises(ValueError, match="raw scheduler"):
        rt.verify_stage_gate_identity(fake.bundle, corrupted, "preflight", None, fake.read_bytes)


def test_installed_adapter_cannot_execute_on_workstation(monkeypatch):
    calls = []
    monkeypatch.setattr(rt.sys, "platform", "win32")
    monkeypatch.setattr(rt.subprocess, "run", lambda *a, **k: calls.append(a))
    with pytest.raises(rt.ResourceBoundaryError, match="enforced bootstrap"):
        rt.InstalledSchedulerOps("account", "qos", "cluster", "attempt")
    assert calls == []


def test_parsable_scheduler_empty_final_columns_are_not_dropped():
    assert rt.pipe_rows("a|b||\n", ["one", "two", "empty"]) == [{"one": "a", "two": "b", "empty": ""}]
    with pytest.raises(ValueError):
        rt.pipe_rows("a|b|c|extra|", ["one", "two", "empty"])


@pytest.mark.parametrize("text", ["UNLIMITED", "00:61:00", "12", "1-00:00", "False"])
def test_ambiguous_scheduler_time_is_not_assumed(text):
    with pytest.raises(ValueError):
        rt.duration_seconds(text)


def test_normalized_array_retains_physical_job_and_rejects_wrong_index(fake):
    result = invoke(fake)
    job = result["jobs"][1]
    row = fake.inspect_tasks([{**job, "logical_task_ids": [job["submission_job_id"] + "_6"]}], 30)[0]
    row.update(physical_job_id="432123", state="RUNNING")
    text = scheduler_line(row)
    parsed = rt.normalize_task(text, row["logical_job_id"], row["raw_evidence_record"])
    assert parsed["physical_job_id"] == "432123" and parsed["array_task_id"] == 6
    with pytest.raises(ValueError):
        rt.normalize_task(text, job["submission_job_id"] + "_5", row["raw_evidence_record"])
    with pytest.raises(ValueError):
        rt.normalize_task(text.replace("MinMemoryNode=256M", "MinMemoryCPU=256M"), row["logical_job_id"], row["raw_evidence_record"])


def capacity_adapter(*, ancestor_limit="300", queue="", group_tres="cpu=100,node=10", extra=None):
    ops = object.__new__(rt.InstalledSchedulerOps)
    ops.limits = {"partition_rows_max": 16}
    ops.account, ops.qos, ops.cluster = "test_account", "test_qos", "test_cluster"
    association = [
        {"Cluster": "test_cluster", "Account": "test_account", "User": "t6s009077", "QOS": "test_qos", "MaxSubmitJobs": "300", "MaxJobs": "10"},
        {"Cluster": "test_cluster", "Account": "test_account", "ParentName": "root"},
        {"Cluster": "test_cluster", "Account": "sibling", "ParentName": "root"},
        {"Cluster": "test_cluster", "Account": "root", "GrpSubmitJobs": ancestor_limit, "GrpJobs": "10", "GrpTRES": group_tres},
    ]
    qos = {"Name": "test_qos", "MaxSubmitJobsPU": "300", "MaxSubmitJobsPA": "300", "MaxJobsPU": "10", "MaxJobsPA": "10", "MaxTRESPU": "cpu=100,node=10"}
    if extra:
        extra(association, qos)
    evidence = {"path": rt.LOG + "/test_capacity.json", "sha256": "a" * 64, "bytes": 1}
    def observe(args, timeout):
        if args == ["scontrol", "show", "config"]:
            text = "ClusterName = test_cluster\nPrivateData = none\n"
        elif args[0] == "sacctmgr":
            fields = args[-1].split("=", 1)[1].split(",")
            rows = association if "assoc" in args else [qos]
            text = "\n".join("|".join(r.get(k, "") for k in fields) + "|" for r in rows)
        elif args[0] == "squeue":
            text = queue
        elif args[:3] == ["scontrol", "show", "partition"]:
            text = "PartitionName=test_partition State=UP Nodes=n[1-2] MinNodes=1 MaxNodes=UNLIMITED MaxTime=01:00:00 MaxMemPerNode=UNLIMITED AllowAccounts=ALL AllowQos=ALL AllowGroups=ALL QoS=N/A"
        elif args[:3] == ["scontrol", "show", "node"]:
            text = "NodeName=n1 CPUTot=64 ThreadsPerCore=1 RealMemory=2048"
        else:
            raise AssertionError(args)
        return text, evidence
    ops._observe = observe
    return ops


def test_installed_capacity_counts_full_parent_account_subtree():
    ops = capacity_adapter(ancestor_limit="48", queue="123|other|sibling|test_qos|PENDING|2|1\n")
    value = ops.inspect_capacity()
    root_scope = next(s for s in value["quota_scopes"] if s["scope"] == "account:root")
    assert root_scope["current_submitted"] == 1
    with pytest.raises(ValueError, match="48-task"):
        rt.validate_capacity(value, resource_table())


def test_supported_installed_capacity_is_resolved_without_historical_defaults():
    value = capacity_adapter().inspect_capacity()
    assert rt.validate_capacity(value, resource_table())["account_cpu_limit"] == 100
    assert value["account_node_limit"] == 10 and value["partitions"]["test_partition"]["node_memory_mib"] == 2048


@pytest.mark.parametrize("kwargs", [
    {"group_tres": "cpu=100,node=10,mem=1G"},
    {"ancestor_limit": "UNKNOWN"},
    {"queue": "123_[0-35]|u|test_account|test_qos|PENDING|2|1\n"},
    {"extra": lambda a,q:q.update(GrpTRESMins="cpu=200")},
    {"extra": lambda a,q:a[0].update(Partition="special")},
    {"extra": lambda a,q:q.update(Flags="PartitionTimeLimit")},
    {"extra": lambda a,q:q.update(MaxTRESPerJob="node=0")},
    {"extra": lambda a,q:q.update(MaxTRESPerJob="cpu=0")},
])
def test_unresolved_scheduler_limits_stop_before_claim_or_submission(kwargs):
    with pytest.raises(ValueError):
        capacity_adapter(**kwargs).inspect_capacity()


def test_partition_zero_nodes_never_admits_one_node_request():
    ops = capacity_adapter()
    observe = ops._observe
    def zero_nodes(args, timeout):
        text, record = observe(args, timeout)
        return text.replace("MaxNodes=UNLIMITED", "MaxNodes=0"), record
    ops._observe = zero_nodes
    with pytest.raises(ValueError, match="node-count"):
        ops.inspect_capacity()


def runtime_arguments(fake):
    result = invoke(fake)
    current = deepcopy(fake.inspect_tasks(result["jobs"], timeout=30)[1])
    current.update(physical_job_id="777777", state="RUNNING", reason="None", dependency_ids=[], dependency_raw="")
    current["raw_evidence_record"] = fake.put(rt.LOG + "/evidence/runtime_probe.json", {k: v for k, v in current.items() if k != "raw_evidence_record"})
    environment = {**result["jobs"][1]["exported_contract"], "SLURM_JOB_ID": "777777", "SLURM_ARRAY_JOB_ID": "1002", "SLURM_ARRAY_TASK_ID": "0"}
    from tests.experiments.test_sequential_enforcement_runtime import bootstrap_fixture
    _, bootstrap_env = bootstrap_fixture(fake, result["jobs"][1], current)
    environment.update(bootstrap_env)
    previous = {"logical_job_id": "1001", "physical_job_id": "1001", "user": "t6s009077", "account": "test_account", "state": "COMPLETED", "exit_code": "0:0"}
    previous["raw_evidence_record"] = fake.put(rt.LOG + "/evidence/runtime_prerequisite.json", previous)
    return [fake.bundle, result["claim_record"], result["submission_receipt_record"], result["accepted_marker_record"], result["release_authorization_record"], current, [previous], environment, "B_compute", 0, fake.read_bytes]


def test_runtime_requires_actual_physical_id_and_complete_accepted_identity(fake):
    arguments = runtime_arguments(fake)
    before = deepcopy(fake.files)
    value = rt.verify_runtime_identity(*arguments)
    assert value["physical_job_id"] == "777777" and value["logical_job_id"] == "1002_0"
    assert value["expected_prerequisites"] == ["1001"]
    assert fake.files == before


@pytest.mark.parametrize("field,value", [("SLURM_JOB_ID", "1002"), ("SLURM_ARRAY_JOB_ID", "9000"), ("SLURM_ARRAY_TASK_ID", "1"), ("SEQ_STAGE", "C_compute"), ("SEQ_CLAIM_SHA256", "a" * 64), ("SEQ_MANIFEST_PATH", "/tmp/run.json")])
def test_runtime_environment_cannot_override_actual_accepted_task(fake, field, value):
    arguments = runtime_arguments(fake)
    arguments[7][field] = value
    with pytest.raises(ValueError):
        rt.verify_runtime_identity(*arguments)


def test_runtime_waiting_predecessor_cannot_be_assumed_success(fake):
    arguments = runtime_arguments(fake)
    arguments[6][0]["state"] = "RUNNING"
    with pytest.raises(ValueError, match="successful scheduler prerequisite"):
        rt.verify_runtime_identity(*arguments)


def test_runtime_rebound_marker_cannot_reuse_old_release_authorization(fake):
    arguments = runtime_arguments(fake)
    marker = artifacts._decode(fake.read_bytes(arguments[3]["path"]))
    marker["created_at_utc"] = "different immutable bytes"
    arguments[3] = fake.put(arguments[3]["path"], marker)
    with pytest.raises(ValueError, match="release authority"):
        rt.verify_runtime_identity(*arguments)
