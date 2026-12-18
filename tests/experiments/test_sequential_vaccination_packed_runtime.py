"""Packed allocation identity/prefix tests with in-memory scheduler evidence only."""
from copy import deepcopy

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from tests.experiments.test_sequential_vaccination_submission import MemoryOps, invoke, resource_table, runtime_arguments, scheduler_line


@pytest.fixture
def packed(monkeypatch):
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    return ops


def test_graph_distinguishes_allocation_slots_from_scientific_work():
    graph = rt.stage_graph()
    assert [node["task_count"] for node in graph] == [1, 12, 10, 1, 12, 10, 1, 1]
    assert sum(node["task_count"] for node in graph) == rt.TASK_SLOTS == 48
    assert sum(node["logical_work_count"] for node in graph) == rt.LOGICAL_WORK_UNITS == 148
    for stage in rt.ARRAY_STAGES:
        groups = next(n["chunk_groups"] for n in graph if n["stage"] == stage)
        assert sorted(chunk for group in groups for chunk in group) == list(range(36))
        assert max(map(len, groups)) == (3 if stage.endswith("compute") else 4)


@pytest.mark.parametrize("stage,index", [("B_compute", 12), ("C_audit", 10), ("B_compute", -1), ("B_audit", True), ("preflight", 0), ("unknown", 0)])
def test_array_mapping_rejects_foreign_or_noninteger_allocation(stage, index):
    with pytest.raises(ValueError):
        rt.assigned_chunks(stage, index)


@pytest.mark.parametrize("stage,chunk", [("C_compute", 36), ("B_audit", -1), ("B_compute", False), ("B_compute", 1.0), ("freeze_all_B", 0)])
def test_chunk_mapping_rejects_foreign_scientific_work(stage, chunk):
    with pytest.raises(ValueError):
        rt.task_for_chunk(stage, chunk)


@pytest.mark.parametrize("stage", sorted(rt.ARRAY_STAGES))
def test_concurrency_cannot_exceed_packed_allocation_count(stage):
    resources = resource_table()
    resources[stage]["array_concurrency"] = rt.task_count(stage) + 1
    with pytest.raises(ValueError, match="packed task count"):
        rt.validate_resources(resources)


@pytest.mark.parametrize("chunk", [0, 12, 24])
def test_each_compute_group_member_binds_same_actual_allocation(packed, chunk):
    arguments = runtime_arguments(packed)
    arguments[9] = chunk
    identity = rt.verify_runtime_identity(*arguments)
    assert identity["chunk_index"] == chunk
    assert identity["logical_job_id"] == "1002_0"
    assert identity["array_task_id"] == 0 and identity["physical_job_id"] == "777777"


def test_chunk_from_other_group_cannot_run_in_current_allocation(packed):
    arguments = runtime_arguments(packed)
    arguments[9] = 13
    with pytest.raises(ValueError, match="different stage/chunk"):
        rt.verify_runtime_identity(*arguments)


def group_runtime(ops, stage="B_compute", index=0):
    result = invoke(ops)
    job = next(j for j in result["jobs"] if j["stage"] == stage)
    original = ops.inspect_tasks
    def running(jobs, timeout):
        rows = original(jobs, timeout)
        for row in rows:
            row.update(physical_job_id="777777", state="RUNNING", reason="None", dependency_ids=[], dependency_raw="")
            line = scheduler_line(row)
            evidence = ops.put(rt.LOG + "/evidence/running_" + row["logical_job_id"] + ".json", {"command_arguments": ["scontrol", "show", "job", "-o", row["logical_job_id"]], "stdout": line, "stderr": "", "returncode": 0})
            row.clear()
            row.update(rt.normalize_task(line, jobs[0]["logical_task_ids"][0], evidence))
        return rows
    def accounting(previous, timeout):
        tasks = rt.logical_tasks(previous["stage"], previous["submission_job_id"])
        values = [{"logical_job_id": task, "physical_job_id": str(800000 + i) if "_" in task else task, "user": "t6s009077", "account": "test_account", "state": "COMPLETED", "exit_code": "0:0"} for i, task in enumerate(tasks)]
        text = "\n".join("|".join(row[key] for key in ("logical_job_id", "physical_job_id", "user", "account", "state", "exit_code")) for row in values)
        record = ops.put(rt.LOG + "/evidence/accounting_" + previous["submission_job_id"] + ".json", {"command_arguments": ["sacct", "-n", "-P", "-X"], "stdout": text, "stderr": "", "returncode": 0})
        return [{**row, "raw_evidence_record": record} for row in values]
    ops.inspect_tasks = running
    ops.inspect_accounting = accounting
    env = {**job["exported_contract"], "SLURM_JOB_ID": "777777", "SLURM_ARRAY_JOB_ID": job["submission_job_id"], "SLURM_ARRAY_TASK_ID": str(index)}
    from tests.experiments.test_sequential_enforcement_runtime import bootstrap_fixture, final_fixture
    _, bootstrap_env = bootstrap_fixture(ops, job, running([{**job, "logical_task_ids": [job["submission_job_id"] + "_" + str(index)]}], 30)[0])
    env.update(bootstrap_env)
    previous = result["jobs"][rt.STAGES.index(stage) - 1]
    previous_rows = original([previous], 30)
    for row, account in zip(previous_rows, accounting(previous, 30), strict=True):
        row.update(physical_job_id=account["physical_job_id"], state="RUNNING", reason="None", dependency_ids=[], dependency_raw="")
        final_fixture(ops, previous, row)
    return env


def save_mock_gate(ops, stage, chunk, entry):
    entry = {key: value for key, value in entry.items() if key != "publication_policy"}
    gate = {"schema_version": rt.SCHEMA, "stage": stage, "chunk_index": chunk, "manifest_sha256": ops.bundle["manifest_record"]["sha256"], "status": "valid_with_warnings", "error_count": 0, "errors": [], "global_optimality_certified": False, **entry}
    record = ops.put(rt.LOG + "/gates/" + stage + f"_{chunk:02d}.json", gate)
    return record, gate


@pytest.mark.parametrize("stage,index", [("B_compute", 0), ("C_compute", 11), ("B_audit", 0), ("C_audit", 9)])
def test_group_advances_only_after_each_same_allocation_gate(packed, stage, index):
    env = group_runtime(packed, stage, index)
    prefix = []
    for chunk in rt.assigned_chunks(stage, index):
        entry = rt.enter_stage(packed.bundle, stage, chunk, packed, env)
        claim = rt.load_record(entry["stage_claim_record"], packed.read_bytes)
        assert claim["prior_group_gate_records"] == prefix
        record, gate = save_mock_gate(packed, stage, chunk, entry)
        assert rt.verify_stage_gate_identity(packed.bundle, gate, stage, chunk, packed.read_bytes) == entry["runtime_identity"]
        prefix.append(record)
    with pytest.raises(FileExistsError):
        rt.enter_stage(packed.bundle, stage, chunk, packed, env)


def test_missing_prefix_refuses_before_new_exclusive_claim(packed):
    env = group_runtime(packed)
    with pytest.raises(KeyError):
        rt.enter_stage(packed.bundle, "B_compute", 12, packed, env)
    assert not any(path.endswith("/B_compute_12.json") for path in packed.files)


@pytest.mark.parametrize("field,value", [("error_count", False), ("error_count", 1), ("status", "failed"), ("errors", ["failure"]), ("manifest_sha256", "f" * 64), ("chunk_index", 1)])
def test_failed_or_foreign_prefix_never_advances(packed, field, value):
    env = group_runtime(packed)
    entry = rt.enter_stage(packed.bundle, "B_compute", 0, packed, env)
    record, gate = save_mock_gate(packed, "B_compute", 0, entry)
    gate[field] = value
    packed.put(record["path"], gate)
    with pytest.raises(ValueError, match="successful scientific gate"):
        rt.enter_stage(packed.bundle, "B_compute", 12, packed, env)
    assert not any(path.endswith("/B_compute_12.json") for path in packed.files)


def test_saved_prefix_hash_prevents_mutation_after_next_chunk_admission(packed):
    env = group_runtime(packed)
    first = rt.enter_stage(packed.bundle, "B_compute", 0, packed, env)
    record, gate = save_mock_gate(packed, "B_compute", 0, first)
    second = rt.enter_stage(packed.bundle, "B_compute", 12, packed, env)
    gate["diagnostic_fixture"] = "changed bytes"
    packed.put(record["path"], gate)
    with pytest.raises(ValueError, match="prefix gates changed"):
        rt.verify_stage_gate_identity(packed.bundle, second, "B_compute", 12, packed.read_bytes)


def test_prefix_gate_from_another_physical_allocation_refuses(packed, monkeypatch):
    env = group_runtime(packed)
    first = rt.enter_stage(packed.bundle, "B_compute", 0, packed, env)
    save_mock_gate(packed, "B_compute", 0, first)
    previous = deepcopy(first["runtime_identity"])
    previous["physical_job_id"] = "999999"
    monkeypatch.setattr(rt, "verify_stage_gate_identity", lambda *args: previous)
    with pytest.raises(ValueError, match="another allocation"):
        rt.enter_stage(packed.bundle, "B_compute", 12, packed, env)


def test_previous_release_owner_is_not_reused():
    assert rt.RELEASE_ID == "packed48_r2"
    assert rt.RELEASE_CONFIG.endswith("_release_packed48_r2.json")
    old = {"path": rt.LOG + "/releases/streaming_r1/scientific_revision.json", "sha256": "a" * 64, "bytes": 1}
    with pytest.raises(ValueError, match="foreign reviewed-wrapper"):
        rt.reviewed_candidate(old, "scientific_revision", lambda p: b"")
