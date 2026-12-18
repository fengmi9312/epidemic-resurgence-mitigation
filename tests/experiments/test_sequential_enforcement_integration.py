"""Connected entry/publication checks using in-memory ops; no installed process."""
import ast
from pathlib import Path

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from experiments.sequential_vaccination_transition.slurm import submit
from tests.experiments.test_sequential_vaccination_submission import MemoryOps, invoke


def publication_ops(cap):
    ops = MemoryOps()
    path = rt.LOG + "/submission_admission_claim.json"
    identity = {"manifest_sha256": "a" * 64, "scientific_execution_core_sha256": "b" * 64, "source_identity_sha256": "c" * 64, "enforcement_record": ops.bundle["enforcement_record"], "attempt_id": "mock_attempt", "stage": None, "chunk_index": None}
    ops.publication_policy = artifacts.PublicationPolicy(identity, {path: cap})
    return ops, path


@pytest.mark.parametrize("spare", [0, 1])
def test_submit_writer_exact_and_below_cap_preserve_canonical_bytes(spare):
    value = {"diagnostic": "完整\u0000"}
    payload = artifacts.canonical_json_bytes(value)
    ops, path = publication_ops(len(payload) + spare)
    record = submit.publish(path, value, ops)
    assert ops.read_bytes(path) == payload and record["bytes"] == len(payload)
    assert ops.read_bytes(path + ".publishing") == payload


def test_submit_writer_oversize_rejects_before_any_filesystem_command():
    value = {"diagnostic": "must remain complete"}
    ops, path = publication_ops(len(artifacts.canonical_json_bytes(value)) - 1)
    before = dict(ops.files)
    with pytest.raises(artifacts.PublicationLimitError):
        submit.publish(path, value, ops)
    assert ops.files == before and ops.commands == []


def test_submit_writer_missing_policy_is_never_implicitly_unbounded():
    ops = MemoryOps()
    with pytest.raises(ValueError, match="finite policy"):
        submit.publish(rt.LOG + "/submission_admission_claim.json", {}, ops)
    assert ops.commands == []


def test_link_failure_keeps_complete_temporary_and_prevents_retry():
    ops, path = publication_ops(4096)
    value = {"preserve": "complete"}
    def failed_link(*args, **kwargs):
        raise OSError("injected link failure")
    ops.link_exclusive = failed_link
    with pytest.raises(OSError):
        submit.publish(path, value, ops)
    assert path not in ops.files
    assert ops.read_bytes(path + ".publishing") == artifacts.canonical_json_bytes(value)
    commands = len(ops.commands)
    with pytest.raises(artifacts.PublicationLimitError, match="already attempted"):
        submit.publish(path, value, ops)
    assert len(ops.commands) == commands
    fresh, _ = publication_ops(4096)
    fresh.files.update(ops.files)
    with pytest.raises(FileExistsError):
        submit.publish(path, value, fresh)
    assert fresh.commands == []


def test_capacity_failure_keeps_preobservation_guard_and_blocks_new_observations(monkeypatch):
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    calls = []
    def failed_capacity(timeout):
        assert rt.LOG + "/submission_admission_claim.json" in ops.files
        calls.append(timeout)
        raise ValueError("unresolved inherited scope")
    ops.inspect_capacity = failed_capacity
    with pytest.raises(ValueError, match="inherited scope"):
        invoke(ops)
    with pytest.raises(FileExistsError):
        invoke(ops)
    assert len(calls) == 1 and ops.submit_calls == 0
    assert rt.LOG + "/submission_claim.json" not in ops.files


def test_failed_release_verification_cannot_repeat_heavy_bootstrap_work(monkeypatch):
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    def reject(*args):
        raise ValueError("full release not accepted")
    monkeypatch.setattr(rt, "verify_release_records", reject)
    with pytest.raises(ValueError, match="full release"):
        invoke(ops)
    assert ops.identity_calls == 1 and ops.capacity_calls == 0
    with pytest.raises(FileExistsError, match="bootstrap budget"):
        invoke(ops)
    assert ops.identity_calls == 1 and ops.capacity_calls == 0
    assert rt.LOG + "/submission_claim.json" not in ops.files


def test_all_eight_stage_exports_bind_their_own_finite_bootstrap(monkeypatch):
    ops = MemoryOps()
    monkeypatch.setattr(rt, "ensure_integrated", lambda: None)
    monkeypatch.setattr(rt, "verify_release_records", lambda *args: ops.bundle)
    result = invoke(ops)
    for job in result["jobs"]:
        exported = job["exported_contract"]
        assert exported["SEQ_ENFORCEMENT_PATH"] == ops.bundle["enforcement_record"]["path"]
        assert exported["SEQ_ENFORCEMENT_SHA256"] == ops.bundle["enforcement_record"]["sha256"]
        assert exported["SEQ_BOOTSTRAP_AS_BYTES"] == str(ops.bundle["enforcement"]["stage_limits"][job["stage"]]["bootstrap_address_space_bytes"])
    assert sum(len(job["logical_task_ids"]) for job in result["jobs"]) == 48


def test_direct_science_entry_refuses_before_scientific_imports():
    source = Path(rt.__file__).with_name("run.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    guard_index = next(i for i, node in enumerate(tree.body) if isinstance(node, ast.If))
    assert not any(isinstance(node, ast.Import) for node in tree.body[:guard_index])
    prefix = ast.Module(body=tree.body[:guard_index + 1], type_ignores=[])
    with pytest.raises(SystemExit, match="runtime allocation supervisor"):
        exec(compile(prefix, "run.py entry", "exec"), {"__name__": "__main__"})
