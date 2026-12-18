"""Finite pure mocks only: no scheduler, real child, scientific evaluation or target probe."""
from copy import deepcopy
import hashlib
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt


def enforcement_value(resources, put, revision_record=None, transfer_record=None, core_sha=None):
    """Synthetic finite software fixture. These numbers are never target resources."""
    proof = put(rt.RELEASE_ROOT + "/test_enforcement_evidence.json", {"fixture_only": True})
    revision_record = revision_record or put(rt.RELEASE_ROOT + "/scientific_revision.json", {"fixture_only": True})
    transfer_record = transfer_record or put(rt.RELEASE_ROOT + "/transferability.json", {"fixture_only": True})
    stages = {}
    for stage in rt.STAGES:
        roles = {"supervisors": 1, "science_parents": 1, "workers": resources[stage]["workers"], "helpers": 1, "reserve": 4, "total": resources[stage]["workers"] + 7}
        memory = resources[stage]["memory_mib"] * 1024 ** 2
        evidence = put(rt.RELEASE_ROOT + "/test_tree_" + stage + ".json", {"kind": "sequential_tree_containment_evidence", "status": "pass", "error_count": 0, "controller": "cgroup_v2", "covers_supervisor_science_workers_helpers": True, "covers_threads_and_helper_tids": True, "no_uncontrolled_migration_or_limit_changes": True, "effective_tree_memory_bytes": memory, "effective_tree_swap_bytes": 0, "role_process_count_premise": roles, "memory_overshoot_bytes": 0, "swap_overshoot_bytes": 0, "evidence_records": [proof]})
        stages[stage] = {"job_memory_bytes": memory, "parent_freeze_peak_bytes": 1024, "parent_residual_bytes": 1024, "worker_peak_bytes": 1024, "margin_bytes": 1024, "disk_bytes": 10**18, "wall_seconds": resources[stage]["wall_seconds"], "bootstrap_address_space_bytes": 1024**3, "science_address_space_bytes": 512*1024**2, "supervisor_address_space_bytes": 1024**3, "effective_tree_memory_bytes": memory, "effective_tree_swap_bytes": 0, "application_stdout_bytes": 1024**2, "application_stderr_bytes": 1024**2, "control_bytes": 1024**2, "shutdown_grace_seconds": 1, "role_process_count_premise": roles, "memory_overshoot_bytes": 0, "swap_overshoot_bytes": 0, "cgroup_coverage_evidence_records": [evidence]}
    storage = put(rt.RELEASE_ROOT + "/test_storage.json", {"kind": "sequential_external_storage_evidence", "status": "pass", "error_count": 0, "scheduler_streams_bounded": True, "project_storage_bounded": True, "quota_charge_scope_verified": True, "covers_owned_runtime_scratch": True, "covers_allocated_space_and_directory_overhead": True, "capacity_bytes": 10**20, "capacity_inodes": 10**10, "external_usage_bytes_upper_bound": 1024**2, "external_usage_inodes_upper_bound": 1024, "evidence_records": [proof]})
    slots = {name: {"max_count": 10**6 if name != "retained_failure_temporary" else 10**7, "max_payload_bytes": 1024**2} for name in rt.PUBLICATION_CLASSES}
    submission = {"bootstrap_address_space_bytes": 1024**3, "command_stdout_bytes": 1024**2, "command_stderr_bytes": 1024**2, "read_bytes_max": 1024**2, "write_bytes_max": 1024**2, "command_count_max": 10**8, "raw_observation_count_max": 1000, "partition_rows_max": 16, "accounting_rows_max": 16, "shutdown_grace_seconds": 1, "wall_seconds": 120}
    return {"schema_version": rt.ENFORCEMENT_SCHEMA, "scientific_revision_record": revision_record, "scientific_execution_core_sha256": core_sha or artifacts.json_sha256({"fixture": "core"}), "transferability_record": transfer_record, "stage_limits": stages, "publication_slots": slots, "submission_limits": submission, "failure_disposition": "terminal_preserve_partial_unknown_no_retry", "external_storage_evidence_records": [storage]}


def fixture_enforcement():
    files = {}
    def put(path, value):
        raw = artifacts.canonical_json_bytes(value)
        files[path] = raw
        return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    resources = {stage: {"workers": 1, "memory_mib": 256, "wall_seconds": 120} for stage in rt.STAGES}
    value = enforcement_value(resources, put)
    record = put(rt.RELEASE_ROOT + "/enforcement.json", value)
    bundle = {"enforcement": value, "enforcement_record": record, "manifest_record": put(rt.MANIFEST_PATH, {"fixture": True}), "manifest": {"scientific_execution_core": {"fixture": "core"}, "source_identity": {"fixture": "source"}}}
    return value, record, bundle, resources, files


def bootstrap_fixture(ops, job, current, attempt="mock_attempt"):
    """Saved scheduler/bootstrap evidence only; never invokes a scheduler or science."""
    from tests.experiments.test_sequential_vaccination_submission import scheduler_line
    current = deepcopy(current)
    stage, task = job["stage"], current["array_task_id"]
    owner = rt.allocation_owner(attempt, stage, task)
    raw = ops.put(owner + "/fixture_current.json", {"command_arguments": ["scontrol", "show", "job", "-o", current["logical_job_id"]], "stdout": scheduler_line(current), "stderr": "", "returncode": 0})
    current = rt.normalize_task(scheduler_line(current), current["logical_job_id"], raw)
    limits = ops.bundle["enforcement"]["stage_limits"][stage]
    tree = {"controller": "cgroup_v2", "job_id": current["physical_job_id"], "scope": "supervisor_and_inherited_science_workers_helpers", "memory_max_bytes": limits["effective_tree_memory_bytes"], "swap_max_bytes": 0, "pids_max": limits["role_process_count_premise"]["total"], "pids_count_basis": "kernel_tasks_including_threads", "sampled_kernel_tasks": 1, "sampled_memory_bytes": 1, "sampled_swap_bytes": 0}
    address = {"soft_bytes": limits["bootstrap_address_space_bytes"], "hard_bytes": limits["bootstrap_address_space_bytes"], "core_soft_bytes": 0, "core_hard_bytes": 0}
    value = {"schema_version": rt.ENFORCEMENT_SCHEMA, "kind": "sequential_allocation_bootstrap", "enforcement_record": ops.bundle["enforcement_record"], "manifest_record": ops.bundle["manifest_record"], "attempt_id": attempt, "stage": stage, "array_task_id": task, "physical_job_id": current["physical_job_id"], "logical_job_id": current["logical_job_id"], "address_space": address, "tree_boundary": tree, "current_allocation": current, "created_at_utc": "fixture"}
    record = ops.put(owner + "/bootstrap.json", value)
    return record, {"SEQ_BOOTSTRAP_RECORD_PATH": record["path"], "SEQ_BOOTSTRAP_RECORD_SHA256": record["sha256"]}


def final_fixture(ops, job, current, attempt="mock_attempt"):
    record, _ = bootstrap_fixture(ops, job, current, attempt)
    stage, task = job["stage"], current["array_task_id"]
    owner = rt.allocation_owner(attempt, stage, task)
    chunks = rt.assigned_chunks(stage, task) if stage in rt.ARRAY_STAGES else [None]
    gates = []
    for chunk in chunks:
        identity = {"bootstrap_record": record, "attempt_id": attempt, "stage": stage, "array_task_id": task, "physical_job_id": current["physical_job_id"], "logical_job_id": current["logical_job_id"], "enforcement_record": ops.bundle["enforcement_record"], "manifest_record": ops.bundle["manifest_record"], "chunk_index": chunk}
        gate = {"schema_version": rt.SCHEMA, "stage": stage, "chunk_index": chunk, "status": "valid", "error_count": 0, "errors": [], "global_optimality_certified": False, "manifest_sha256": ops.bundle["manifest_record"]["sha256"], "runtime_identity": identity}
        gates.append(ops.put(rt.LOG + "/gates/" + stage + (f"_{chunk:02d}" if chunk is not None else "") + ".json", gate))
    streams = {name: ops.put(owner + "/application." + name, b"") for name in ("stdout", "stderr")}
    value = {"schema_version": rt.ENFORCEMENT_SCHEMA, "kind": "sequential_allocation_final", "status": "completed", "enforcement_record": ops.bundle["enforcement_record"], "manifest_record": ops.bundle["manifest_record"], "bootstrap_record": record, "attempt_id": attempt, "stage": stage, "array_task_id": task, "physical_job_id": current["physical_job_id"], "logical_job_id": current["logical_job_id"], "assigned_chunks": chunks, "completed_chunks": chunks, "not_attempted_chunks": [], "gate_records": gates, "application_stream_records": streams, "stream_bytes": {"stdout": 0, "stderr": 0}, "streams_complete": True, "resource_failure": False, "error": None, "created_at_utc": "fixture"}
    return ops.put(owner + "/final.json", value)


@pytest.mark.parametrize("bad", [None, True, 0, -1, float("inf"), 1.5])
def test_command_caps_are_positive_finite_integers(bad):
    value, *_ = fixture_enforcement()
    value["submission_limits"]["command_stdout_bytes"] = bad
    with pytest.raises(ValueError):
        rt.validate_enforcement_shape(value)


def test_zero_swap_is_explicit_and_bool_is_not_zero():
    value, *_ = fixture_enforcement()
    assert rt.validate_enforcement_shape(value) is value
    value["stage_limits"]["preflight"]["effective_tree_swap_bytes"] = False
    with pytest.raises(ValueError):
        rt.validate_enforcement_shape(value)


def test_enforcement_binds_earlier_revision_and_never_later_release():
    value, record, bundle, resources, files = fixture_enforcement()
    assert rt.validate_enforcement(record, value, value["scientific_revision_record"], value["transferability_record"], value["scientific_execution_core_sha256"], resources, files.__getitem__) is value
    value["scientific_revision_record"] = {**value["scientific_revision_record"], "path": rt.RELEASE_ROOT + "/RELEASE.json"}
    with pytest.raises(ValueError):
        rt.validate_enforcement(record, value, value["scientific_revision_record"], value["transferability_record"], value["scientific_execution_core_sha256"], resources, files.__getitem__)


def test_enforcement_cannot_point_forward_to_budget_admission_claim():
    value, record, _, resources, files = fixture_enforcement()
    value["external_storage_evidence_records"] = [{"path": rt.LOG + "/submission_admission_claim.json", "sha256": "a"*64, "bytes": 1}]
    with pytest.raises(ValueError, match="future"):
        rt.validate_enforcement(record, value, value["scientific_revision_record"], value["transferability_record"], value["scientific_execution_core_sha256"], resources, files.__getitem__)


def test_hard_as_cannot_raise_child_or_lower_supervisor_then_restore():
    value, *_ = fixture_enforcement()
    value["stage_limits"]["preflight"]["science_address_space_bytes"] += 1024**3
    with pytest.raises(ValueError, match="inheritance"):
        rt.validate_enforcement_shape(value)


def test_exact_publication_owners_cover_whole_compute_and_failure_slots():
    _, _, bundle, _, _ = fixture_enforcement()
    policy = rt.publication_policy(bundle, "fixture", role="stage", stage="C_compute", chunk=35)
    prefix = rt.OUTPUT + "/C/chunk_35/epoch_04/"
    assert prefix + "failed_row_100.json.gz" in policy.slots
    assert prefix + "rescue_selection_failed.json.gz" in policy.slots
    assert rt.LOG + "/gates/C_compute_35.json" in policy.slots
    with pytest.raises(artifacts.PublicationLimitError):
        policy.admit(rt.OUTPUT + "/C/chunk_34/epoch_04/row_000.json.gz", 1)


def test_submission_guard_outcome_and_finite_raw_slots_are_explicit():
    _, _, bundle, _, _ = fixture_enforcement()
    policy = rt.publication_policy(bundle, "fixture", role="submission")
    assert rt.LOG + "/submission_admission_claim.json" in policy.slots
    assert rt.LOG + "/submissions/fixture/release_outcome.json" in policy.slots
    raw = [p for p in policy.slots if "/scheduler_evidence/" in p]
    assert len(raw) == 106 + 2*16
    assert all("submission/" in path for path in raw)


def cgroup_files(limits):
    root = "/sys/fs/cgroup/slurm/job_123"
    return {"/proc/self/cgroup": "0::/slurm/job_123/step_batch\n", "/proc/self/mountinfo": "1 0 0:1 / /sys/fs/cgroup rw - cgroup2 cgroup rw\n", root+"/memory.max": str(limits["effective_tree_memory_bytes"]), root+"/memory.swap.max": "0", root+"/pids.max": str(limits["role_process_count_premise"]["total"]), root+"/pids.current": "1", root+"/memory.current": "32", root+"/memory.swap.current": "0", root+"/memory.events": "low 0\nhigh 0\nmax 0\noom 0\noom_kill 0\n"}


@pytest.mark.parametrize("field,bad", [("memory.max", "max"), ("memory.swap.max", "max"), ("pids.max", "max"), ("memory.swap.max", "1")])
def test_actual_tree_requires_finite_complete_controller_limits(field, bad):
    value, *_ = fixture_enforcement()
    limits = value["stage_limits"]["preflight"]
    files = cgroup_files(limits)
    files["/sys/fs/cgroup/slurm/job_123/" + field] = bad
    with pytest.raises(rt.ResourceBoundaryError):
        rt.actual_tree_boundary(limits, {"SLURM_JOB_ID": "123"}, files.__getitem__)


def test_actual_tree_zero_swap_tid_scope_and_foreign_or_v1_refusal():
    value, *_ = fixture_enforcement()
    limits = value["stage_limits"]["preflight"]
    files = cgroup_files(limits)
    observed = rt.actual_tree_boundary(limits, {"SLURM_JOB_ID": "123"}, files.__getitem__)
    assert observed["swap_max_bytes"] == 0
    assert observed["pids_count_basis"] == "kernel_tasks_including_threads"
    with pytest.raises(rt.ResourceBoundaryError):
        rt.actual_tree_boundary(limits, {"SLURM_JOB_ID": "999"}, files.__getitem__)
    files["/proc/self/cgroup"] = "3:memory:/slurm/job_123\n"
    with pytest.raises(rt.ResourceBoundaryError, match="unsupported"):
        rt.actual_tree_boundary(limits, {"SLURM_JOB_ID": "123"}, files.__getitem__)


def mock_pipes(monkeypatch, stdout, stderr=b"", code=0):
    class Pipe:
        def __init__(self, fd): self.fd, self.closed = fd, False
        def fileno(self): return self.fd
        def close(self): self.closed = True
    process = SimpleNamespace(pid=321, stdin=None, stdout=Pipe(10), stderr=Pipe(11), wait=lambda timeout: code)
    class Selector:
        def __init__(self): self.keys = {}
        def register(self, pipe, events, name): self.keys[pipe.fd] = SimpleNamespace(data=name, fileobj=pipe)
        def unregister(self, pipe): del self.keys[pipe.fd]
        def get_map(self): return self.keys
        def select(self, timeout): return [(key, 1) for key in list(self.keys.values())]
        def close(self): pass
    remaining = {10: stdout, 11: stderr}
    def read(fd, count):
        part = remaining[fd][:count]
        remaining[fd] = remaining[fd][count:]
        return part
    def popen(args, **kwargs):
        assert kwargs["start_new_session"] is True
        assert kwargs["cwd"] == rt.REMOTE_ROOT
        return process
    signals = []
    monkeypatch.setattr(rt.subprocess, "Popen", popen)
    monkeypatch.setattr(rt.selectors, "DefaultSelector", Selector)
    monkeypatch.setattr(rt.os, "set_blocking", lambda *args: None)
    monkeypatch.setattr(rt.os, "read", read)
    def killpg(pid, sig):
        if sig == 0:
            raise ProcessLookupError
        signals.append((pid, sig))
    monkeypatch.setattr(rt.os, "killpg", killpg, raising=False)
    monkeypatch.setattr(rt.signal, "SIGKILL", 9, raising=False)
    return process, signals


@pytest.mark.parametrize("length", [3, 4])
def test_capture_cap_minus_one_and_exact_preserve_all_bytes(monkeypatch, length):
    mock_pipes(monkeypatch, b"x"*length)
    result = rt.bounded_process(["mock"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1)
    assert result["stdout"] == b"x"*length and result["streams_complete"]


def test_capture_overflow_never_returns_clipped_success_and_kills_only_owned_group(monkeypatch):
    _, signals = mock_pipes(monkeypatch, b"12345")
    with pytest.raises(rt.ResourceBoundaryError, match="byte limit"):
        rt.bounded_process(["mock"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1)
    assert signals == [(321, rt.signal.SIGTERM)]


def test_allocation_stream_counter_is_shared_across_fresh_children(monkeypatch):
    counters = {"stdout": 0, "stderr": 0}
    mock_pipes(monkeypatch, b"123")
    rt.bounded_process(["first"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1, counters=counters)
    mock_pipes(monkeypatch, b"45")
    with pytest.raises(rt.ResourceBoundaryError):
        rt.bounded_process(["second"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1, counters=counters)
    assert counters["stdout"] == 4


def test_installed_capture_paths_have_no_unbounded_subprocess_run():
    import inspect
    text = inspect.getsource(rt.InstalledSchedulerOps)
    assert "subprocess.run(" not in text
    assert "capture_output" not in text


def test_selector_setup_failure_still_closes_new_owned_process(monkeypatch):
    process, signals = mock_pipes(monkeypatch, b"")
    def fail(): raise OSError("selector descriptors exhausted")
    monkeypatch.setattr(rt.selectors, "DefaultSelector", fail)
    with pytest.raises(OSError, match="descriptors"):
        rt.bounded_process(["mock"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1)
    assert signals == [(321, rt.signal.SIGTERM)]
    assert process.stdout.closed and process.stderr.closed


def test_eof_and_leader_exit_cannot_hide_a_live_owned_descendant(monkeypatch):
    _, signals = mock_pipes(monkeypatch, b"")
    alive = [True]
    def killpg(pid, sig):
        if sig == 0:
            if not alive[0]: raise ProcessLookupError
        else:
            signals.append((pid, sig)); alive[0] = False
    monkeypatch.setattr(rt.os, "killpg", killpg)
    with pytest.raises(rt.ResourceBoundaryError, match="descendant group"):
        rt.bounded_process(["mock"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1)
    assert signals == []  # The reaped numeric PID is no longer safe to signal.


def test_final_memory_failure_never_signals_a_proven_closed_group(monkeypatch):
    _, signals = mock_pipes(monkeypatch, b"")
    calls = []
    def check():
        calls.append(1)
        if len(calls) == 2: raise rt.ResourceBoundaryError("final controller observation failed")
    with pytest.raises(rt.ResourceBoundaryError, match="final controller"):
        rt.bounded_process(["mock"], timeout=2, stdout_bytes=4, stderr_bytes=4, grace=1, memory_check=check)
    assert signals == []


def test_leader_exit_does_not_prove_group_termination(monkeypatch):
    process, signals = mock_pipes(monkeypatch, b"")
    ticks = iter(range(20))
    monkeypatch.setattr(rt.time, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(rt.time, "sleep", lambda seconds: None)
    monkeypatch.setattr(rt.os, "killpg", lambda pid, sig: signals.append((pid, sig)))
    with pytest.raises(rt.ResourceBoundaryError, match="closure unknown") as caught:
        rt._stop_owned_group(process, 1)
    assert caught.value.observations["termination_complete"] is False
    assert (321, rt.signal.SIGTERM) in signals and (321, rt.signal.SIGKILL) not in signals
    assert {pid for pid, _ in signals} == {321}


def test_escalation_is_allowed_only_while_owned_leader_is_unreaped(monkeypatch):
    process, signals = mock_pipes(monkeypatch, b"")
    calls = []
    def wait(timeout):
        calls.append(timeout)
        if len(calls) == 1: raise rt.subprocess.TimeoutExpired("mock", timeout)
        return 0
    process.wait = wait
    rt._stop_owned_group(process, 1)
    assert signals == [(321, rt.signal.SIGTERM), (321, rt.signal.SIGKILL)]


def test_pids_current_over_lowered_limit_refuses_existing_tree():
    value, *_ = fixture_enforcement()
    limits = value["stage_limits"]["preflight"]
    files = cgroup_files(limits)
    files["/sys/fs/cgroup/slurm/job_123/pids.current"] = str(limits["role_process_count_premise"]["total"] + 1)
    with pytest.raises(rt.ResourceBoundaryError, match="usage exceeded"):
        rt.actual_tree_boundary(limits, {"SLURM_JOB_ID": "123"}, files.__getitem__)


def test_as_lowering_is_monotone_and_requires_core_disabled(monkeypatch):
    import sys
    state = {0: (4096, 4096), 1: (0, 0)}
    changes = []
    def lower(key, values): state[key] = values; changes.append((key, values))
    fake = SimpleNamespace(RLIMIT_AS=0, RLIMIT_CORE=1, RLIM_INFINITY=-1, getrlimit=state.__getitem__, setrlimit=lower)
    monkeypatch.setitem(sys.modules, "resource", fake)
    monkeypatch.setattr(rt.sys, "platform", "linux")
    assert rt.require_address_space(4096, lower_to=2048)["hard_bytes"] == 2048
    with pytest.raises(rt.ResourceBoundaryError): rt.require_address_space(2048, lower_to=4096)
    assert changes == [(0, (2048, 2048))]
    state[1] = (1, 1)
    with pytest.raises(rt.ResourceBoundaryError): rt.require_address_space(2048)


@pytest.fixture
def admitted_fixture(monkeypatch):
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps, invoke
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    result = invoke(ops)
    return ops, result


def completed_fixture(ops, result):
    accounting = []
    for job in result["jobs"]:
        for current in ops.inspect_tasks([job], timeout=30):
            current.update(physical_job_id=current["physical_job_id"] or str(900000 + len(accounting)), state="RUNNING", reason="None", dependency_raw="", dependency_ids=[])
            final_fixture(ops, job, current)
            row = {"logical_job_id": current["logical_job_id"], "physical_job_id": current["physical_job_id"], "user": "t6s009077", "account": "test_account", "state": "COMPLETED", "exit_code": "0:0"}
            text = "|".join(row[key] for key in ("logical_job_id", "physical_job_id", "user", "account", "state", "exit_code"))
            row["raw_evidence_record"] = ops.put(rt.LOG + "/fixture_accounting/" + current["logical_job_id"] + ".json", {"command_arguments": ["sacct", "-n", "-P", "-X"], "stdout": text, "returncode": 0})
            accounting.append(row)
    return accounting, rt.load_record(result["submission_receipt_record"], ops.read_bytes)


def test_post_exit_acceptance_requires_all_48_physical_final_receipts(admitted_fixture):
    ops, result = admitted_fixture
    accounting, receipt = completed_fixture(ops, result)
    records = rt.verify_all_allocation_receipts(ops.bundle, receipt, accounting, ops.read_bytes)
    assert len(records) == 48 and records[-1]["path"].endswith("validate_aggregate_serial/final.json")
    del ops.files[records[-1]["path"]]
    with pytest.raises(KeyError): rt.verify_all_allocation_receipts(ops.bundle, receipt, accounting, ops.read_bytes)


@pytest.mark.parametrize("field,bad", [("streams_complete", False), ("resource_failure", True), ("completed_chunks", []), ("status", "failed"), ("physical_job_id", "900999")])
def test_failed_or_partial_final_receipt_cannot_pass(admitted_fixture, field, bad):
    ops, result = admitted_fixture
    accounting, receipt = completed_fixture(ops, result)
    path = rt.allocation_owner("mock_attempt", "B_compute", 0) + "/final.json"
    value = artifacts._decode(ops.files[path]); value[field] = bad
    ops.put(path, value)
    with pytest.raises(ValueError): rt.verify_all_allocation_receipts(ops.bundle, receipt, accounting, ops.read_bytes)


def test_current_group_prefix_never_requires_its_future_final_receipt(admitted_fixture):
    ops, result = admitted_fixture
    accounting, receipt = completed_fixture(ops, result)
    current = rt.allocation_owner("mock_attempt", "B_compute", 0) + "/final.json"
    del ops.files[current]
    records = rt.completed_predecessor_receipts(ops.bundle, receipt, "B_compute", accounting, ops.read_bytes)
    assert len(records) == 1 and records[0]["path"].endswith("preflight_serial/final.json")


@pytest.mark.parametrize("outcome", ["success", "resource_failure", "science_failure", "first_child_failure", "gate_failure", "fsync_failure"])
def test_supervisor_sequences_fresh_children_and_finalizes_one_allocation(admitted_fixture, monkeypatch, outcome):
    import io
    ops, result = admitted_fixture
    job = result["jobs"][1]
    ops.account, ops.qos = "test_account", "test_qos"
    limits = ops.bundle["enforcement"]["stage_limits"]["B_compute"]
    env = {**job["exported_contract"], "SLURM_JOB_ID": "777777", "SLURM_ARRAY_JOB_ID": "1002", "SLURM_ARRAY_TASK_ID": "0"}
    monkeypatch.setattr(rt.os, "environ", env)
    bootstrap = {"record": ops.bundle["enforcement_record"], "enforcement": ops.bundle["enforcement"], "address_space": {"soft_bytes": limits["bootstrap_address_space_bytes"], "hard_bytes": limits["bootstrap_address_space_bytes"], "core_soft_bytes": 0, "core_hard_bytes": 0}}
    monkeypatch.setattr(rt, "submission_bootstrap", lambda *a, **k: bootstrap)
    monkeypatch.setattr(rt, "actual_tree_boundary", lambda *a, **k: {"job_root": "fixture", "oom_kill_count": 0})
    monkeypatch.setattr(rt, "_bootstrap_bundle", lambda *a: (ops.bundle, ops))
    original = ops.inspect_tasks
    def inspect(jobs, timeout):
        rows = original(jobs, timeout)
        for row in rows: row.update(physical_job_id="777777", state="RUNNING", reason="None", dependency_raw="", dependency_ids=[])
        return rows
    ops.inspect_tasks = inspect
    def verify_gate(bundle, gate, stage, chunk, read):
        if outcome == "gate_failure": raise ValueError("mock scientific gate mismatch")
        return gate
    monkeypatch.setattr(rt, "verify_stage_gate_identity", verify_gate)
    streams = {}
    class Stream(io.BytesIO):
        def fileno(self): return 999
        def close(self): pass
    def opened(path, mode):
        assert mode == "xb" and path.startswith(rt.REMOTE_ROOT + "/" + rt.allocation_owner("mock_attempt", "B_compute", 0))
        stream = Stream(); streams[path] = stream; return stream
    monkeypatch.setattr(rt, "open", opened, raising=False)
    def fsync(fd):
        if outcome == "fsync_failure": raise OSError("mock stream fsync failed")
    monkeypatch.setattr(rt.os, "fsync", fsync)
    monkeypatch.setattr(rt, "_application_record", lambda path: ops.put(path, streams[rt.REMOTE_ROOT + "/" + path].getvalue()))
    calls = []
    def child(command, **kwargs):
        chunk = int(command[-1]); calls.append(chunk)
        assert kwargs["environment"]["TMPDIR"].endswith("/allocations/B_compute_0/scratch")
        assert kwargs["counters"]["stdout"] == len(calls) - 1
        if outcome == "first_child_failure": return {"returncode": 1}
        if chunk == 12 and outcome == "resource_failure": raise rt.ResourceBoundaryError("mock child cap exceeded")
        kwargs["sinks"]["stdout"].write(b"x"); kwargs["counters"]["stdout"] += 1
        if chunk == 12 and outcome == "science_failure": return {"returncode": 1}
        ops.put(rt.LOG + f"/gates/B_compute_{chunk:02d}.json", {"status": "valid", "error_count": 0, "errors": []})
        return {"returncode": 0}
    monkeypatch.setattr(rt, "bounded_process", child)
    args = SimpleNamespace(stage="B_compute", chunk_index=None, manifest=rt.MANIFEST_PATH, manifest_sha256=ops.bundle["manifest_record"]["sha256"], metadata=ops.bundle["metadata_record"]["path"], metadata_sha256=ops.bundle["metadata_record"]["sha256"])
    code = rt.allocation_supervisor(args)
    final = artifacts._decode(ops.files[rt.allocation_owner("mock_attempt", "B_compute", 0) + "/final.json"])
    assert calls == ([0, 12, 24] if outcome in ("success", "fsync_failure") else ([0] if outcome in ("first_child_failure", "gate_failure") else [0, 12]))
    assert code == (0 if outcome == "success" else 1)
    assert final["completed_chunks"] == ([0, 12, 24] if outcome in ("success", "fsync_failure") else ([] if outcome in ("first_child_failure", "gate_failure") else [0]))
    assert final["not_attempted_chunks"] == ([] if outcome in ("success", "fsync_failure") else ([12, 24] if outcome in ("first_child_failure", "gate_failure") else [24]))
    assert final["resource_failure"] is (outcome == "resource_failure")
    assert final["status"] == ("completed" if outcome == "success" else "failed")
    if outcome == "fsync_failure": assert final["streams_complete"] is False


@pytest.mark.parametrize("proof_fails", [False, True])
def test_science_import_follows_full_release_and_actual_boundary_checks(monkeypatch, proof_fails):
    import builtins
    value, record, bundle, _, _ = fixture_enforcement()
    calls = []
    monkeypatch.setattr(rt.os, "environ", {"SEQ_ATTEMPT_ID": "fixture", "SEQ_STAGE": "B_compute", "SLURM_JOB_ID": "123", "SEQ_BOOTSTRAP_RECORD_PATH": "fixture.json", "SEQ_BOOTSTRAP_RECORD_SHA256": "a"*64})
    def bootstrap(*args, **kwargs): calls.append("bootstrap"); return {"record": record, "enforcement": value, "address_space": {}}
    def address(*args, **kwargs): calls.append("lower_as"); return {"hard_bytes": 512*1024**2}
    def tree(*args, **kwargs): calls.append("actual_tree"); return {}
    def proof(*args):
        calls.append("full_release")
        if proof_fails: raise ValueError("mock invalid reviewed release")
        return bundle, SimpleNamespace(read_bytes=lambda path: b"{}")
    def receipt(*args, **kwargs): calls.append("bootstrap_receipt"); return {"attempt_id": "fixture"}
    monkeypatch.setattr(rt, "submission_bootstrap", bootstrap)
    monkeypatch.setattr(rt, "require_address_space", address)
    monkeypatch.setattr(rt, "actual_tree_boundary", tree)
    monkeypatch.setattr(rt, "_bootstrap_bundle", proof)
    monkeypatch.setattr(rt, "_read_named_record", lambda *args: ({"sha256": "a"*64}, {}))
    monkeypatch.setattr(rt, "verify_bootstrap_receipt", receipt)
    original_import = builtins.__import__
    fake_run = SimpleNamespace(load_run=lambda *args: "fixture", execute_stage=lambda *args, **kwargs: calls.append("execute_fixture") if kwargs.get("runtime_ops") is not None else (_ for _ in ()).throw(AssertionError("guarded adapter missing")))
    def intercept(name, globals=None, locals=None, fromlist=(), level=0):
        if level == 1 and fromlist == ("run",):
            calls.append("science_import"); return SimpleNamespace(run=fake_run)
        return original_import(name, globals, locals, fromlist, level)
    monkeypatch.setattr(builtins, "__import__", intercept)
    args = SimpleNamespace(stage="B_compute", chunk_index=0, manifest="fixture", manifest_sha256="a"*64, metadata="fixture", metadata_sha256="b"*64)
    if proof_fails:
        with pytest.raises(ValueError, match="invalid reviewed"): rt.science_child(args)
        assert calls == ["bootstrap", "lower_as", "actual_tree", "full_release"]
    else:
        assert rt.science_child(args) == 0
        assert calls == ["bootstrap", "lower_as", "actual_tree", "full_release", "bootstrap_receipt", "science_import", "execute_fixture"]


def bootstrap_adapter(ops):
    ops.bootstrap_claim = None
    ops.bootstrap = {"record": ops.bundle["enforcement_record"], "enforcement": ops.bundle["enforcement"], "address_space": {"hard_bytes": 1024**3}}
    return ops


def test_submission_bootstrap_lock_precedes_scratch_and_rejects_new_attempts():
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps
    ops = bootstrap_adapter(MemoryOps())
    manifest = ops.put(rt.MANIFEST_PATH, ops.bundle["manifest"])
    metadata = ops.bundle["metadata_record"]
    record = rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, manifest, metadata)
    value = rt.load_record(record, ops.read_bytes)
    assert value["status"] == "bounded_bootstrap_only" and value["full_release_accepted"] is False
    assert record["path"] == rt.LOG + "/submission_bootstrap_claim.json"
    assert not any("scratch" in " ".join(command) for command in ops.commands)
    assert rt.LOG + "/.submission_bootstrap_claim.json.publishing.tmp" in ops.files
    before = deepcopy(ops.files)
    ops.bootstrap_claim = None  # A second adapter must not adopt the on-disk lock.
    ops.attempt_id = "different_attempt"
    with pytest.raises(FileExistsError, match="already consumed"):
        rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, manifest, metadata)
    assert ops.files == before


def test_partial_bootstrap_temporary_consumes_budget_before_retry():
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps
    ops = bootstrap_adapter(MemoryOps())
    manifest = ops.put(rt.MANIFEST_PATH, ops.bundle["manifest"])
    ops.put(rt.LOG + "/.submission_bootstrap_claim.json.publishing.tmp", b"partial")
    before = deepcopy(ops.files)
    with pytest.raises(FileExistsError):
        rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, manifest, ops.bundle["metadata_record"])
    assert ops.files == before and not any(c[0] == "mkdir" for c in ops.commands)


def test_oversize_bootstrap_claim_refuses_before_any_write():
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps
    ops = bootstrap_adapter(MemoryOps())
    manifest = ops.put(rt.MANIFEST_PATH, ops.bundle["manifest"])
    ops.bootstrap["enforcement"]["publication_slots"]["bootstrap_budget_claims"]["max_payload_bytes"] = 1
    before = deepcopy(ops.files)
    with pytest.raises(rt.ResourceBoundaryError, match="claim exceeds"):
        rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, manifest, ops.bundle["metadata_record"])
    assert ops.files == before and ops.commands == []


@pytest.mark.parametrize("failure", ["corruption", "read_error"])
def test_bootstrap_readback_failure_never_activates_capability(failure):
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps
    ops = bootstrap_adapter(MemoryOps())
    manifest = ops.put(rt.MANIFEST_PATH, ops.bundle["manifest"])
    original_read = ops.read_bytes
    path = rt.LOG + "/submission_bootstrap_claim.json"
    def read(relative, timeout=None):
        if relative == path:
            if failure == "read_error": raise OSError("mock readback failed")
            return b"corrupt persisted guard"
        return original_read(relative, timeout)
    ops.read_bytes = read
    with pytest.raises((OSError, ValueError)):
        rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, manifest, ops.bundle["metadata_record"])
    assert ops.bootstrap_claim is None
    assert path in ops.files and rt.LOG + "/.submission_bootstrap_claim.json.publishing.tmp" in ops.files


@pytest.mark.parametrize("role,chunk", [("allocation", None), ("science", 12)])
def test_batch_bootstrap_owner_derives_from_accepted_graph(monkeypatch, role, chunk):
    from tests.experiments.test_sequential_vaccination_submission import MemoryOps, invoke
    ops = MemoryOps()
    ops.bundle["manifest_record"] = ops.put(rt.MANIFEST_PATH, ops.bundle["manifest"])
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    result = invoke(ops)
    bootstrap_adapter(ops)
    env = {**result["jobs"][1]["exported_contract"], "SLURM_JOB_ID": "777777", "SLURM_ARRAY_JOB_ID": "1002", "SLURM_ARRAY_TASK_ID": "0"}
    monkeypatch.setattr(rt.os, "environ", env)
    monkeypatch.setattr(rt, "actual_tree_boundary", lambda *args: {})
    record = rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, ops.bundle["manifest_record"], ops.bundle["metadata_record"], role=role, stage="B_compute", chunk=chunk, allocation=0)
    assert record["path"] == (rt.allocation_owner("mock_attempt", "B_compute", 0) + "/bootstrap_budget_claim.json" if role == "allocation" else rt.LOG + "/submissions/mock_attempt/stage_claims/B_compute_12_bootstrap_budget_claim.json")
    before = deepcopy(ops.files)
    ops.bootstrap_claim = None
    ops.attempt_id = "arbitrary_environment_attempt"
    env["SEQ_ATTEMPT_ID"] = ops.attempt_id
    with pytest.raises(ValueError, match="fixed accepted attempt"):
        rt.InstalledSchedulerOps.claim_bootstrap_budget(ops, ops.bundle["manifest_record"], ops.bundle["metadata_record"], role=role, stage="B_compute", chunk=chunk, allocation=0)
    assert ops.files == before


def test_persistent_rebuild_refuses_without_in_process_bootstrap_guard(monkeypatch):
    value, record, _, _, _ = fixture_enforcement()
    ops = rt.InstalledSchedulerOps.__new__(rt.InstalledSchedulerOps)
    ops.bootstrap_claim = None
    monkeypatch.setattr(ops, "_guard", lambda: None)
    monkeypatch.setattr(ops, "command", lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not create scratch")))
    with pytest.raises(rt.ResourceBoundaryError, match="bootstrap budget claim"):
        ops.rebuild_scientific_identity(record)
