"""Evidence and scheduler guards for the one-off frozen v3 continuation."""
import importlib.util
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("joint_continuation_evidence", ROOT / "logs/joint_vaccination_transition/v3_refinement/continuations/c1/operate.py")
operation = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(operation)


def original_states():
    return {"38483357": ["COMPLETED", "0:0"], **{f"38483358_{i}": ["FAILED", "1:0"] if i in (9,15) else ["COMPLETED", "0:0"] for i in range(36)},
            **{str(i): ["PENDING", "0:0"] for i in (38483359, 38483360, 38483361)}}


def test_diagnosed_combinations_match_frozen_grid():
    from experiments.joint_vaccination_transition.refinement_configuration import load_settings
    from experiments.joint_vaccination_transition.configuration import expected_rows
    settings = load_settings(operation.CONFIG)
    for index, expected in operation.FAILED_COMBINATIONS.items():
        sources = [s for s in expected_rows(settings) if s["chunk_index"] == index]
        assert len(sources) == 101
        assert {(s["profile"], s["r0"], s["objective"]) for s in sources} == {expected}


@pytest.mark.parametrize("index", [9, 15])
def test_each_replacement_compute_gate_requires_its_own_job(index, monkeypatch):
    monkeypatch.setattr(operation, "read", lambda p: {"receipt_sha256": "d" * 64})
    submission = {"jobs": [{"stage": "compute", "id": "101"}]}
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "logical_job_id": f"101_{index}", "stage": "compute", "attempt": "c1", "submission_sha256": "d" * 64}
    operation.verify_stage_gate(gate, "compute", submission, chunk_index=index)
    with pytest.raises(ValueError):
        operation.verify_stage_gate(gate, "compute", submission, chunk_index=15 if index == 9 else 9)


def test_remaining_running_elements_do_not_block_isolated_archive():
    states = original_states()
    for i in (0, 3, 6):
        states[f"38483358_{i}"] = ["RUNNING", "0:0"]
    operation.require_original_safe(states)


@pytest.mark.parametrize("job,state", [("38483358_15", ["RUNNING", "0:0"]), ("38483358_3", ["FAILED", "1:0"]), ("38483359", ["RUNNING", "0:0"]), ("38483357", ["COMPLETED", "1:0"])])
def test_unsafe_original_state_stops_before_archiving(job, state):
    states = original_states()
    states[job] = state
    with pytest.raises(ValueError):
        operation.require_original_safe(states)


def test_mixed_compute_map_preserves_original_failure_and_requires_all_successes():
    jobs = {"archive": "100", "compute": "101"}
    states = original_states() | {"100": ["COMPLETED", "0:0"], "101": ["COMPLETED", "0:0"], "101_9": ["COMPLETED", "0:0"], "101_15": ["COMPLETED", "0:0"]}
    mapping = operation.require_effective_success(states, jobs)
    assert len(mapping) == 36 and mapping["15"] == "101_15" and mapping["9"] == "101_9" and mapping["14"] == "38483358_14"
    assert states["38483358_15"] == ["FAILED", "1:0"]
    states["38483358_3"] = ["RUNNING", "0:0"]
    with pytest.raises(ValueError, match="38483358_3"):
        operation.require_effective_success(states, jobs)


def test_visible_retry_parent_must_also_succeed():
    states = original_states() | {"100": ["COMPLETED", "0:0"], "101_9": ["COMPLETED", "0:0"], "101_15": ["COMPLETED", "0:0"], "101": ["FAILED", "1:0"]}
    with pytest.raises(ValueError, match="parent"):
        operation.require_effective_success(states, {"archive": "100", "compute": "101"})


def test_archive_copy_is_verified_and_never_overwrites(monkeypatch, tmp_path):
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    monkeypatch.setattr(operation, "checked", lambda p: Path(p))
    source, target = tmp_path / "source", tmp_path / "archive/target"
    source.write_bytes(b"original failed scientific evidence")
    original = operation.digest(source)
    record = operation.copy_verified(source, target, original)
    operation.verify_files([record])
    assert source.read_bytes() == target.read_bytes()
    with pytest.raises(ValueError, match="conflict"):
        operation.copy_verified(source, target, original)
    target.write_bytes(b"changed")
    with pytest.raises(ValueError, match="evidence changed"):
        operation.verify_files([record])


def test_changed_source_never_creates_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    monkeypatch.setattr(operation, "checked", lambda p: Path(p))
    source, target = tmp_path / "source", tmp_path / "target"
    source.write_bytes(b"changed source")
    with pytest.raises(ValueError):
        operation.copy_verified(source, target, "0" * 64)
    assert not target.exists()


def test_exact_boundary_rejects_similarly_named_root(monkeypatch, tmp_path):
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    outside = tmp_path.parent / (tmp_path.name + "-backup") / "file"
    monkeypatch.setattr(operation.subprocess, "check_output", lambda *a, **k: str(outside))
    with pytest.raises(ValueError, match="escapes"):
        operation.checked(outside)


def test_checkpoint_must_match_failed_row_policies():
    sources = [{"row_id": f"r{i}"} for i in range(101)]
    seeds = {s["row_id"]: "a" * 64 for s in sources}
    grid = [[{"budget_index": j, "vaccine_budget": j / 100, "chosen_method": "joint_search", "joint": {"score": 1}, "vaccine_only": {}, "sequential": {}} for j in range(101)] for _ in sources]
    rows = [{"source": source, "row_id": source["row_id"], "stage": "final", "seed_row_sha256": seeds[source["row_id"]], "cells": [dict(c) for c in cells]} for source, cells in zip(sources, grid)]
    checkpoint = {"chunk_index": 15, "seed_row_digests": seeds, "cells": grid}
    operation.compare_checkpoint_rows(checkpoint, sources, rows, seeds, 15)
    rows[84]["cells"][36]["joint"] = {"score": 2}
    with pytest.raises(ValueError, match="policies differ"):
        operation.compare_checkpoint_rows(checkpoint, sources, rows, seeds, 15)


@pytest.mark.parametrize("field,value", [("error_count", 1), ("manifest_sha256", "bad"), ("logical_job_id", "38483358_15"), ("stage", "archive"), ("attempt", "c2")])
def test_gate_requires_exact_successful_continuation_identity(field, value, monkeypatch):
    monkeypatch.setattr(operation, "read", lambda p: {"receipt_sha256": "d" * 64})
    submission = {"jobs": [{"stage": "compute", "id": "101"}]}
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "logical_job_id": "101_15", "stage": "compute", "attempt": "c1", "submission_sha256": "d" * 64}
    operation.verify_stage_gate(gate, "compute", submission, chunk_index=15)
    gate[field] = value
    with pytest.raises(ValueError, match="accepted job"):
        operation.verify_stage_gate(gate, "compute", submission, chunk_index=15)


def test_submission_marker_binds_complete_receipt_and_operation_hashes(monkeypatch, tmp_path):
    attempt = tmp_path / "c1"
    (attempt / "submissions").mkdir(parents=True)
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    monkeypatch.setattr(operation, "ATTEMPT", attempt)
    monkeypatch.setattr(operation, "CONFIG", tmp_path / "config.json")
    monkeypatch.setattr(operation, "checked", lambda p: Path(p))
    hashes = {"operate.py": "a" * 64, "submit.py": "b" * 64, "continuation.sbatch": "c" * 64}
    for key, filename in (("OPERATE", "operate.py"), ("SUBMIT", "submit.py"), ("SBATCH", "continuation.sbatch")):
        monkeypatch.setenv(f"JOINT_CONTINUATION_{key}_SHA256", hashes[filename])
    receipt = attempt / "submissions/submission.json"
    record = {"status": "submitted", "attempt": "c1", "manifest_sha256": operation.MANIFEST, "config": "config.json", "operation_hashes": hashes,
              "jobs": [{"stage": stage, "id": str(100+i)} for i, stage in enumerate(("archive", "compute", "validate-cells", "aggregate", "validate-aggregate"))]}
    receipt.write_text(json.dumps(record), encoding="utf-8")
    shared = {"attempt": "c1", "manifest_sha256": operation.MANIFEST, "operation_hashes": hashes, "receipt": str(receipt)}
    (attempt / "submission_claim.json").write_text(json.dumps(shared), encoding="utf-8")
    (attempt / "accepted.json").write_text(json.dumps({**shared, "status": "accepted", "receipt_sha256": operation.digest(receipt)}), encoding="utf-8")
    assert operation.submitted_attempt(wait=False) == (record, receipt)
    record["jobs"].pop()
    receipt.write_text(json.dumps(record), encoding="utf-8")
    with pytest.raises(ValueError, match="immutable accepted"):
        operation.submitted_attempt(wait=False)
