"""Mocked packed scheduling; no scheduler, scientific invocation or output tree."""
from pathlib import Path
import os
import shutil
import subprocess

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from experiments.sequential_vaccination_transition.slurm import submit
from tests.experiments.test_sequential_vaccination_submission import MemoryOps, invoke, resource_table


@pytest.fixture
def packed(monkeypatch):
    ops = MemoryOps()
    ops.capacity["quota_scopes"][0]["max_submit"] = 50
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    return ops


@pytest.mark.parametrize("existing", [0, 1, 2])
def test_complete_graph_fits_50_including_existing_submissions(packed, existing):
    packed.capacity["quota_scopes"][0]["current_submitted"] = existing
    outcome = invoke(packed)
    receipt = artifacts._decode(packed.read_bytes(outcome["submission_receipt_record"]["path"]))
    assert receipt["task_slots"] == 48
    assert [len(job["logical_task_ids"]) for job in receipt["jobs"]] == [1, 12, 10, 1, 12, 10, 1, 1]
    assert "all_148_scientific_gates" in receipt["completion_contract"]
    assert sum(len(rt.assigned_chunks(stage, i)) for stage in rt.ARRAY_STAGES for i in range(rt.task_count(stage))) + 4 == 148


def test_three_existing_tasks_refuse_before_claim_or_scheduler_mutation(packed):
    packed.capacity["quota_scopes"][0]["current_submitted"] = 3
    with pytest.raises(ValueError, match="MaxSubmit"):
        invoke(packed)
    assert packed.submit_calls == 0
    assert [path for path, _ in packed.published] == [rt.LOG + "/submission_admission_claim.json"]
    assert not any(c[0] in {"sbatch", "scontrol"} for c in packed.commands)


def test_new_submission_race_prevents_preflight_release(packed):
    original = packed.inspect_capacity
    def race(timeout):
        value = original(timeout)
        if packed.capacity_calls == 2:
            value["quota_scopes"][0]["current_submitted"] = 51
        return value
    packed.inspect_capacity = race
    with pytest.raises(submit.SubmissionStopped, match="MaxSubmit"):
        invoke(packed)
    assert packed.submit_calls == 8
    assert not any(c[:2] == ["scontrol", "release"] for c in packed.commands)
    assert rt.LOG + "/submission_claim.json" in packed.files


def test_allocation_cost_counted_once_per_scheduler_task():
    resources = resource_table()
    for stage, request in resources.items():
        request["wall_seconds"] = 180 if stage.endswith("compute") else 240 if stage.endswith("audit") else 60
    result = rt.allocation_bounds(resources)
    expected_seconds = 24 * 180 + 20 * 240 + 4 * 60
    assert result["node_hours_requested_upper_bound"] == expected_seconds / 3600
    assert result["cpu_hours_requested_upper_bound"] == 2 * expected_seconds / 3600
    assert result["cpu_hours_accepted_ceiling"] == 4 * expected_seconds / 3600


def _bash():
    if os.name == "nt":
        git = shutil.which("git")
        candidates = [] if git is None else [Path(git).parent.parent / "bin/bash.exe", Path(git).parent.parent / "usr/bin/bash.exe"]
    else:
        candidate = shutil.which("bash")
        candidates = [] if candidate is None else [Path(candidate)]
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate)
    pytest.skip("A local bash is required for the isolated shell contract test")


def _shell(stage, index, fail=0):
    script = (Path(rt.__file__).parent / "slurm/run.sbatch").read_text(encoding="utf-8")
    # Process execution and ulimit are mocks: this tests shell handoff only.
    # Chunk sequencing and failure semantics belong to supervisor mock tests.
    script = script.replace("readonly project_root='" + rt.REMOTE_ROOT + "'", 'readonly project_root="$(pwd -P)"')
    script = script.replace('"$project_root/.conda-env/bin/python"', "mock_python")
    mock = 'ulimit() { printf "MOCK_LIMIT %s\\n" "$*"; }\nexec() { printf "MOCK_SUPERVISOR %s\\n" "$*"; exit "$MOCK_FAIL"; }\n'
    env = os.environ.copy()
    env.update({"SEQ_ATTEMPT_ID": "mock_attempt", "SEQ_CLAIM_SHA256": "a" * 64, "SEQ_MANIFEST_PATH": rt.MANIFEST_PATH, "SEQ_MANIFEST_SHA256": "b" * 64, "SEQ_METADATA_PATH": rt.RELEASE_ROOT + "/M1.json", "SEQ_METADATA_SHA256": "c" * 64, "SEQ_STAGE": stage, "SLURM_ARRAY_TASK_ID": str(index), "MOCK_FAIL": str(fail)})
    env.update(SEQ_ENFORCEMENT_PATH=rt.RELEASE_ROOT + "/enforcement.json", SEQ_ENFORCEMENT_SHA256="d" * 64, SEQ_BOOTSTRAP_AS_BYTES=str(1 << 30))
    return subprocess.run([_bash(), "--noprofile", "--norc", "-s"], input=mock + script, capture_output=True, text=True, env=env, cwd=Path(rt.__file__).resolve().parents[2], timeout=10)


@pytest.mark.parametrize("stage,count", [("B_compute", 12), ("C_compute", 12), ("B_audit", 10), ("C_audit", 10)])
def test_actual_shell_maps_every_chunk_once_to_the_runtime_owner(stage, count):
    visited = []
    for index in range(count):
        result = _shell(stage, index)
        assert result.returncode == 0, result.stderr
        assert result.stdout.count("MOCK_SUPERVISOR ") == 1
        assert "--allocation-supervisor" in result.stdout and "--stage " + stage in result.stdout
        assert result.stdout.count("MOCK_LIMIT ") == 4
        assert result.stdout.index("MOCK_LIMIT -H -v") < result.stdout.index("MOCK_SUPERVISOR")
        chunks = rt.assigned_chunks(stage, index)
        assert chunks == list(range(index, 36, count))
        assert all(rt.task_for_chunk(stage, chunk) == index for chunk in chunks)
        visited.extend(chunks)
    assert sorted(visited) == list(range(36))


@pytest.mark.parametrize("stage,index", [("B_compute", 0), ("C_compute", 11), ("B_audit", 0), ("C_audit", 9)])
def test_shell_propagates_supervisor_failure_without_relaunch(stage, index):
    result = _shell(stage, index, 17)
    assert result.returncode == 17
    assert result.stdout.count("MOCK_SUPERVISOR ") == 1


@pytest.mark.parametrize("stage,index", [("B_compute", 12), ("C_audit", 10), ("B_compute", -1), ("B_audit", "00"), ("B_compute", "1+1"), ("C_compute", "9" * 100)])
def test_shell_refuses_invalid_array_identity_before_child(stage, index):
    result = _shell(stage, index)
    assert result.returncode != 0
    assert result.stdout.count("MOCK_LIMIT ") == 4
    assert "MOCK_SUPERVISOR" not in result.stdout
