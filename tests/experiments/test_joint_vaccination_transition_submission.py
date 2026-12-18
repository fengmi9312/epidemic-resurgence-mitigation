"""Bounded scheduler-gate checks; these tests never contact the cluster."""

from pathlib import Path
import json
from types import SimpleNamespace

import pytest

from experiments.joint_vaccination_transition.slurm import submit


def scheduler_command(monkeypatch, *, cpus=1920, slots=50, submitted=0, running=0, partition="v6_384*|up|96|384000"):
    calls = []

    def fake(*arguments):
        calls.append(arguments)
        if arguments[0] == "sinfo":
            return partition
        if arguments[0] == "sacctmgr":
            return f"bscc-t6|bscc-t6|t6s009077||{cpus}|{slots}|"
        if arguments[0] == "squeue" and "-u" in arguments:
            return "\n".join(str(100 + index) for index in range(submitted))
        if arguments[0] == "squeue" and "-A" in arguments:
            return str(running) if running else ""
        raise AssertionError(f"Unexpected command: {arguments}")

    monkeypatch.setattr(submit, "command", fake)
    return calls


def test_current_capacity_admits_36_complete_combinations(monkeypatch):
    calls = scheduler_command(monkeypatch)
    result = submit.scheduler_capacity(48, None)
    assert result["max_active_chunks"] == 20
    assert result["planning_cpus_per_chunk"] == 96
    assert result["partition"] == "v6_384"
    assert result["cpu_limit"] == 1920
    assert all(call[0] in {"sinfo", "sacctmgr", "squeue"} for call in calls)


def test_current_running_account_usage_limits_concurrency(monkeypatch):
    scheduler_command(monkeypatch, running=1000)
    result = submit.scheduler_capacity(48, None)
    assert result["max_active_chunks"] == 9
    assert result["current_account_running_cpus"] == 1000


@pytest.mark.parametrize("submitted,slots", [(11, 50), (0, 39)])
def test_full_dependency_graph_must_fit_submission_limit(monkeypatch, submitted, slots):
    scheduler_command(monkeypatch, submitted=submitted, slots=slots)
    with pytest.raises(RuntimeError, match="40-record DAG"):
        submit.scheduler_capacity(48, None)


@pytest.mark.parametrize("partition", ["v6_384*|down|96|384000", "v6_384*|up|32|384000", "v6_384*|up|96|32000", "Unexpected message"])
def test_inactive_insufficient_or_unparseable_node_shape_is_rejected(monkeypatch, partition):
    scheduler_command(monkeypatch, partition=partition)
    with pytest.raises(RuntimeError, match="No active partition"):
        submit.scheduler_capacity(48, None)


def test_unknown_account_limits_are_not_assumed(monkeypatch):
    scheduler_command(monkeypatch, cpus="")
    with pytest.raises(RuntimeError, match="Cannot establish"):
        submit.scheduler_capacity(48, None)


def test_no_cpu_headroom_is_rejected(monkeypatch):
    scheduler_command(monkeypatch, running=1900)
    with pytest.raises(RuntimeError, match="No current account CPU headroom"):
        submit.scheduler_capacity(48, None)


def test_remote_destination_requires_exact_root_boundary(monkeypatch):
    monkeypatch.setattr(submit, "command", lambda *args: args[-1])
    inside = submit.ROOT / "logs/joint_vaccination_transition/v1"
    assert submit.checked(inside) == inside
    with pytest.raises(ValueError, match="escapes"):
        submit.checked(Path(str(submit.ROOT) + "-backup") / "receipt.json")


def test_all_stage_resources_are_explicit():
    assert {stage: submit.resources(stage, 48, 8) for stage in submit.STAGES} == {
        "preflight": (1, 8, 1), "compute": (48, 64, 8),
        "validate-cells": (24, 64, 2), "aggregate": (4, 64, 1),
        "validate-aggregate": (8, 64, 1),
    }


def test_frozen_local_manifest_mismatch_fails_before_writes_or_scheduler(monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition import configuration, run

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    monkeypatch.setattr(submit, "checked", lambda path: path)
    monkeypatch.setattr(submit, "command", lambda *args: "t6s009077")
    monkeypatch.setattr(submit.sys, "executable", str(tmp_path / ".conda-env/bin/python"))
    monkeypatch.setattr(submit.sys, "argv", ["submit.py", "--expected-manifest", "a" * 64])
    monkeypatch.setattr(configuration, "load_settings", lambda path: SimpleNamespace(recovery=None, log_root=tmp_path / "logs/joint_vaccination_transition/v1", output_root=tmp_path / "outputs/joint_vaccination_transition/v1"))
    calls = []

    def manifest(config, *, write):
        calls.append(write)
        return {"sha256": "b" * 64}

    monkeypatch.setattr(run, "build_manifest", manifest)
    monkeypatch.setattr(submit, "scheduler_capacity", lambda *args: pytest.fail("scheduler inspected before manifest agreement"))
    with pytest.raises(RuntimeError, match="frozen local SHA-256"):
        submit.main()
    assert calls == [False]
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("digest", ["", "A" * 64, "a" * 63, "g" * 64])
def test_expected_manifest_must_be_lowercase_sha256(monkeypatch, digest):
    monkeypatch.setattr(submit.sys, "argv", ["submit.py", "--expected-manifest", digest])
    with pytest.raises(SystemExit) as error:
        submit.main()
    assert error.value.code == 2


def test_recovery_resources_and_partition_memory_are_checked(monkeypatch):
    assert submit.resources("preflight", 24, 8, 96, True) == (24, 64, 2)
    assert submit.resources("compute", 24, 8, 96, True) == (24, 96, 8)
    scheduler_command(monkeypatch, partition="v6_384*|up|96|65536")
    with pytest.raises(RuntimeError, match="No active partition"):
        submit.scheduler_capacity(24, None, 96)


def acceptance_snapshot(job, *, cpus=48, memory="96G", dependency="afterok:10", missing=None):
    identifiers = [f"{job['id']}_{i}" for i in range(36)] if job["stage"] == "compute" else [job["id"]]
    return "\n".join(f"{identifier}|PENDING|Dependency|{dependency}|{cpus}|{memory}|{submit.ROOT}" for identifier in identifiers if identifier != missing)


def test_scheduler_rounding_records_actual_resources_without_changing_requested_workers(monkeypatch, tmp_path):
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    job = {"stage": "compute", "id": "11", "depends_on": "10", "cpus": 24, "memory_gib": 96}
    submit.verify_acceptance([job], acceptance_snapshot(job))
    assert job["cpus"] == 24
    assert len(job["accepted_allocations"]) == 36
    assert all(row["cpus"] == 48 and row["memory_mib"] == 98304 for row in job["accepted_allocations"])


@pytest.mark.parametrize("changed", [{"cpus": 23}, {"memory": "64G"}, {"dependency": "afterok:100"}, {"dependency": ""}, {"missing": "11_35"}])
def test_rounding_does_not_relax_missing_resource_or_dependency_gates(changed, monkeypatch, tmp_path):
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    job = {"stage": "compute", "id": "11", "depends_on": "10", "cpus": 24, "memory_gib": 96}
    with pytest.raises(RuntimeError, match="Scheduler"):
        submit.verify_acceptance([job], acceptance_snapshot(job, **changed))


def test_recovery_submission_writes_complete_isolated_dag_and_preserves_original_claim(monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition import configuration, run

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    monkeypatch.setattr(submit, "checked", lambda path: path)
    monkeypatch.setattr(submit.sys, "executable", str(tmp_path / ".conda-env/bin/python"))
    config = "config/experiments/joint_vaccination_transition_v1_recovery1.json"
    monkeypatch.setattr(submit.sys, "argv", ["submit.py", "--config", config, "--expected-manifest", "a" * 64])
    settings = SimpleNamespace(recovery={"original_manifest_sha256": "b" * 64}, log_root=tmp_path / "logs/joint_vaccination_transition/v1_recovery1", output_root=tmp_path / "outputs/joint_vaccination_transition/v1_recovery1")
    monkeypatch.setattr(configuration, "load_settings", lambda path: settings)
    manifest_calls = []

    def manifest(path, *, write):
        manifest_calls.append((path, write))
        return {"sha256": "a" * 64}

    monkeypatch.setattr(run, "build_manifest", manifest)
    monkeypatch.setattr(submit, "scheduler_capacity", lambda *args: {"max_active_chunks": 20, "partition": "v6_384", "account": "test", "cpu_limit": 1920, "current_account_running_cpus": 0})
    script = tmp_path / "experiments/joint_vaccination_transition/slurm/run.sbatch"
    script.parent.mkdir(parents=True)
    script.write_text("#!/bin/bash\n", encoding="utf-8")
    original = tmp_path / "logs/joint_vaccination_transition/v1/submission_claim.json"
    original.parent.mkdir(parents=True)
    original.write_text('{"immutable":true}\n', encoding="utf-8")
    submitted = []

    def command(*arguments):
        if arguments[0] == "id":
            return "t6s009077"
        if arguments[0] == "bash":
            return ""
        if arguments[0] == "sbatch":
            submitted.append(arguments)
            return str(100 + len(submitted))
        if arguments[0] == "squeue":
            claim = json.loads((settings.log_root / "submission_claim.json").read_text())
            record = json.loads(Path(claim["receipt"]).read_text())
            return "\n".join(acceptance_snapshot(job, cpus=max(48, job["cpus"]), memory=f"{job['memory_gib']}G", dependency=f"afterok:{job['depends_on']}" if job["depends_on"] else "") for job in record["jobs"])
        raise AssertionError(arguments)

    monkeypatch.setattr(submit, "command", command)
    assert submit.main() == 0
    assert len(submitted) == 5
    for i, arguments in enumerate(submitted):
        assert any(f"JOINT_TRANSITION_CONFIG={config}" in argument for argument in arguments)
        assert any("v1_recovery1/slurm" in argument.replace("\\", "/") for argument in arguments)
        if i:
            assert f"--dependency=afterok:{100 + i}" in arguments
            assert "--kill-on-invalid-dep=yes" in arguments
    assert "--cpus-per-task=24" in submitted[0] and "--time=02:00:00" in submitted[0]
    assert "--cpus-per-task=24" in submitted[1] and "--mem=96G" in submitted[1] and "--array=0-35%20" in submitted[1]
    assert manifest_calls == [(tmp_path / config, False), (tmp_path / config, True)]
    assert original.read_text() == '{"immutable":true}\n'
    claim = json.loads((settings.log_root / "submission_claim.json").read_text())
    receipt = json.loads(Path(claim["receipt"]).read_text())
    assert receipt["status"] == "submitted" and receipt["config"] == config
    assert receipt["workers_per_chunk"] == 24
    assert all(job["accepted_allocations"][0]["cpus"] == 48 for job in receipt["jobs"])
    assert receipt["estimate"]["requested_cpu_hours_limit"] == 7020
    assert receipt["estimate"]["accepted_allocated_cpu_hours_limit"] == 14112
    assert receipt["accepted_resource_plan"]["account_cpu_limit_concurrency"] == 20
    assert receipt["accepted_resource_plan"]["current_cpu_headroom_concurrency"] == 20
