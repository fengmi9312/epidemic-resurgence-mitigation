"""Provenance and isolation checks for the recorded chunks-zero/six continuation."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("joint_c2_evidence", ROOT / "logs/joint_vaccination_transition/v3_refinement/continuations/c2/operate.py")
operation = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(operation)


def write_json(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record), encoding="utf-8")


def states():
    result = {"38483357": ["COMPLETED", "0:0", "24", "25"], "38489089": ["COMPLETED", "0:0", "4", "120"]}
    result.update({f"38483358_{i}": ["FAILED", "1:0", "32", "100"] if i in (0, 6, 9, 15) else ["COMPLETED", "0:0", "32", "100"] for i in range(36)})
    result.update({str(i): ["PENDING", "0:0", "0", "0"] for i in (38483359, 38483360, 38483361)})
    result.update({str(i): ["CANCELLED", "0:0", "0", "0"] for i in (38489091, 38489092, 38489093)})
    result.update({f"38489090_{i}": ["COMPLETED", "0:0", "32", "100"] for i in (9, 15)})
    return result


def queue():
    return {"38483359": ["PENDING", "afterok:38483358_*(unfulfilled)"], "38483360": ["PENDING", "afterok:38483359(unfulfilled)"], "38483361": ["PENDING", "afterok:38483360(unfulfilled)"]}


@pytest.mark.parametrize("index", [0, 6])
def test_only_diagnosed_chunks_match_frozen_grid(index):
    from experiments.joint_vaccination_transition.refinement_configuration import load_settings
    from experiments.joint_vaccination_transition.configuration import expected_rows
    settings = load_settings(operation.CONFIG)
    sources = [s for s in expected_rows(settings) if s["chunk_index"] == index]
    assert len(sources) == 101
    assert {(s["profile"], s["r0"], s["objective"]) for s in sources} == {operation.FAILED_COMBINATIONS[index]}
    assert set(operation.FAILED_RECEIPTS) == set(operation.FAILED_CHECKPOINTS) == {0, 6}


def test_running_original_and_c1_siblings_allow_isolated_work():
    observed = states()
    for job in ("38483358_3", "38489090_9", "38489090_15", "38489090"):
        observed[job] = ["RUNNING", "0:0", "32", "100"]
    operation.require_upstream_safe(observed, queue())


@pytest.mark.parametrize("job,value", [
    ("38483358_3", ["FAILED", "1:0", "32", "100"]),
    ("38489090_9", ["FAILED", "1:0", "32", "100"]),
    ("38483358_0", ["COMPLETED", "0:0", "32", "100"]),
    ("38489089", ["FAILED", "1:0", "4", "100"]),
    ("38489091", ["RUNNING", "0:0", "24", "100"]),
    ("38489092", ["CANCELLED", "0:0", "0", "1"]),
    ("38489093", ["CANCELLED", "0:0", "4", "0"]),
    ("38483359", ["COMPLETED", "0:0", "24", "100"]),
    ("38483360", ["PENDING", "0:0", "4", "0"]),
])
def test_new_failures_and_possible_shared_gate_writers_fail_closed(job, value):
    observed = states()
    observed[job] = value
    with pytest.raises(ValueError):
        operation.require_upstream_safe(observed, queue())


@pytest.mark.parametrize("dependency", ["(null)", "afterany:38483358_*(unfulfilled)", "afterok:38483358_1(unfulfilled)", "afterok:38483358_*(unfulfilled),afterok:999(unfulfilled)"])
def test_original_pending_validator_requires_exact_failed_parent_chain(dependency):
    observed_queue = queue()
    observed_queue["38483359"][1] = dependency
    with pytest.raises(ValueError, match="afterok"):
        operation.require_upstream_safe(states(), observed_queue)


def test_effective_mapping_is_32_original_two_c1_two_c2():
    observed = states() | {"100": ["COMPLETED", "0:0", "4", "10"], "101_0": ["COMPLETED", "0:0", "32", "100"], "101_6": ["COMPLETED", "0:0", "32", "100"], "101": ["COMPLETED", "0:0", "32", "100"], "38489090": ["COMPLETED", "0:0", "32", "100"]}
    mapping = operation.require_effective_success(observed, {"archive": "100", "compute": "101"}, queue())
    assert len(mapping) == 36 and mapping["0"] == "101_0" and mapping["6"] == "101_6" and mapping["9"] == "38489090_9" and mapping["15"] == "38489090_15"
    assert sum(job.startswith("38483358_") for job in mapping.values()) == 32
    assert observed["38483358_0"][:2] == ["FAILED", "1:0"]
    observed["38483358_3"][0] = "RUNNING"
    with pytest.raises(ValueError, match="38483358_3"):
        operation.require_effective_success(observed, {"archive": "100", "compute": "101"}, queue())


@pytest.mark.parametrize("parent", ["101", "38489090"])
def test_visible_effective_parents_must_be_completed(parent):
    observed = states() | {"100": ["COMPLETED", "0:0", "4", "10"], "101_0": ["COMPLETED", "0:0", "32", "100"], "101_6": ["COMPLETED", "0:0", "32", "100"], parent: ["RUNNING", "0:0", "32", "100"]}
    with pytest.raises(ValueError, match="parent"):
        operation.require_effective_success(observed, {"archive": "100", "compute": "101"}, queue())


@pytest.fixture
def workspace(monkeypatch, tmp_path):
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    monkeypatch.setattr(operation, "ATTEMPT", tmp_path / "logs/continuations/c2")
    monkeypatch.setattr(operation, "C1", tmp_path / "logs/continuations/c1")
    monkeypatch.setattr(operation, "LOG", tmp_path / "logs")
    monkeypatch.setattr(operation, "OUTPUT", tmp_path / "outputs")
    monkeypatch.setattr(operation, "BACKUP", tmp_path / "outputs/checkpoints/continuations/c2/original")
    monkeypatch.setattr(operation, "CONFIG", tmp_path / "config.json")
    monkeypatch.setattr(operation, "checked", lambda path: Path(path))
    return tmp_path


def make_evidence(attempt, indices, failed_receipts):
    backup = operation.OUTPUT / f"checkpoints/continuations/{attempt}/original"
    identity = []
    for name in ("input_manifest.json", "prepared.json.gz", "adoption.json", "preflight.json"):
        path = operation.OUTPUT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(name.encode())
        identity.append({"path": path.relative_to(operation.ROOT).as_posix(), "sha256": operation.digest(path)})
    chunks = {}
    for index in indices:
        records = []
        sources = [(operation.OUTPUT / f"rows/chunk_{index:02d}/row_{index}_{i}.json.gz", backup / f"rows/row_{index}_{i}.json.gz", f"{index}_{i}".encode()) for i in range(101)]
        sources += [(operation.OUTPUT / f"checkpoints/chunk_{index:02d}.json.gz", backup / f"chunk_{index:02d}.json.gz", b"checkpoint"), (operation.LOG / f"chunks/chunk_{index:02d}.json", backup / f"chunk_{index:02d}_receipt.json", b"failed receipt")]
        for source, destination, data in sources:
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_bytes(data)
            records.append(operation.copy_verified(source, destination, operation.digest(source)))
        failed_receipts[index] = records[-1]["sha256"]
        chunks[str(index)] = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "chunk_index": index, "failed_job_id": f"38483358_{index}", "failed_receipt_sha256": failed_receipts[index], "checkpoint_sha256": records[-2]["sha256"], "preserved_files": records, "original_identity": identity, "row_count": 101, "cell_count": 10201, "replayed_checkpoint_cells": 10201}
    return {"attempt": attempt, "status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "chunks": chunks, "preserved_files": [r for c in chunks.values() for r in c["preserved_files"]], "original_identity": identity, "row_count": len(indices)*101, "cell_count": len(indices)*10201}


@pytest.fixture
def c1_lineage(workspace, monkeypatch):
    c1 = operation.C1
    operations = {}
    for name in operation.C1_OPERATION_HASHES:
        path = c1 / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(name.encode())
        operations[name] = operation.digest(path)
    monkeypatch.setattr(operation, "C1_OPERATION_HASHES", operations)
    hashes = {k: v for k, v in operations.items() if k != "repair_submission.py"}
    receipt = c1 / operation.C1_RECEIPT
    partial = c1 / "submissions/submission_20261101T130930Z_155423.json"
    documents = {
        "partial_submission_archive/submission_claim.json": {"receipt": str(partial)},
        "partial_submission_archive/submission_receipt.json": {"status": "submission_failed"},
    }
    for name, record in documents.items():
        write_json(c1 / name, record)
    previous = {key: {"path": str(c1 / f"partial_submission_archive/{name}"), "sha256": operation.digest(c1 / f"partial_submission_archive/{name}")} for key, name in (("claim", "submission_claim.json"), ("receipt", "submission_receipt.json"))}
    shared = {"attempt": "c1", "manifest_sha256": operation.MANIFEST, "operation_hashes": hashes}
    submission = {**shared, "status": "submitted", "config": "config.json", "jobs": [{"stage": stage, "id": job} for stage, job in operation.C1_JOBS.items()], "previous_partial_submission": previous}
    write_json(receipt, submission)
    documents.update({operation.C1_RECEIPT: submission, "accepted.json": {**shared, "status": "accepted", "receipt": str(receipt), "receipt_sha256": operation.digest(receipt)}, "submission_claim.json": {**shared, "receipt": str(receipt)}, "repair_submission_claim.json": {"receipt": str(receipt), "previous_receipt": str(partial), "previous_sha256": previous["receipt"]["sha256"], "repair_launcher_sha256": operations["repair_submission.py"]}})
    for name, record in documents.items():
        write_json(c1 / name, record)
    monkeypatch.setattr(operation, "C1_DOCUMENT_HASHES", {name: operation.digest(c1 / name) for name in documents})
    failed_receipts = {}
    evidence = make_evidence("c1", (9, 15), failed_receipts)
    monkeypatch.setattr(operation, "C1_FAILED_RECEIPTS", failed_receipts)
    write_json(c1 / "evidence.json", evidence)
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "attempt": "c1", "stage": "archive", "job_id": "38489089", "logical_job_id": "38489089", "submission_sha256": operation.digest(receipt), "result": {"evidence_sha256": operation.digest(c1 / "evidence.json")}}
    write_json(c1 / "archive.json", gate)
    write_json(c1 / "archive.claim.json", {"stage": "archive", "job_id": "38489089"})
    for index in (9, 15):
        (c1 / f"original_failed_receipt_{index:02d}.json").write_bytes(b"failed receipt")
    return evidence


def test_c1_fixed_operations_do_not_use_c2_environment(c1_lineage, monkeypatch):
    monkeypatch.setenv("JOINT_CONTINUATION_OPERATE_SHA256", "c2 differs from c1")
    bounded = operation.verify_c1_lineage(full_evidence=False)
    assert bounded == operation.verify_c1_lineage(full_evidence=True)
    assert bounded["jobs"] == operation.C1_JOBS


def test_bounded_c1_check_does_not_read_206_archived_files(c1_lineage):
    preserved = operation.ROOT / c1_lineage["preserved_files"][-1]["archive"]
    preserved.write_bytes(b"corrupted archive")
    operation.verify_c1_lineage(full_evidence=False)
    with pytest.raises(ValueError, match="evidence changed"):
        operation.verify_c1_lineage(full_evidence=True)


@pytest.mark.parametrize("name", ["repair_submission_claim.json", "partial_submission_archive/submission_receipt.json", "accepted.json", "operate.py", "repair_submission.py"])
def test_changed_c1_history_or_operation_is_rejected(c1_lineage, name):
    (operation.C1 / name).write_bytes(b"changed")
    with pytest.raises(ValueError, match="Frozen c1"):
        operation.verify_c1_lineage()


def test_c1_compute_gate_must_match_each_successful_job_and_current_receipt(c1_lineage):
    lineage = operation.verify_c1_lineage()
    for index in (9, 15):
        job = f"38489090_{index}"
        gate = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "attempt": "c1", "stage": "compute", "job_id": str(999+index), "logical_job_id": job, "submission_sha256": lineage["receipt_sha256"], "result": {"evidence_sha256": lineage["evidence_sha256"], "receipt_sha256": operation.digest(operation.LOG / f"chunks/chunk_{index:02d}.json")}}
        write_json(operation.C1 / f"compute_{index:02d}.json", gate)
        write_json(operation.C1 / f"compute_{index:02d}.claim.json", {"stage": "compute", "job_id": str(999+index)})
    operation.verify_c1_compute_gates(lineage)
    (operation.LOG / "chunks/chunk_15.json").write_bytes(b"different scientific receipt")
    with pytest.raises(ValueError, match="current scientific receipt"):
        operation.verify_c1_compute_gates(lineage)


@pytest.mark.parametrize("corrupt", [False, True])
def test_archive_checks_all_206_files_before_isolating_either_failed_receipt(workspace, monkeypatch, corrupt):
    failed_receipts = {}
    evidence = make_evidence("c2", (0, 6), failed_receipts)
    monkeypatch.setattr(operation, "FAILED_RECEIPTS", failed_receipts)
    monkeypatch.setattr(operation, "FAILED_CHECKPOINTS", {i: evidence["chunks"][str(i)]["checkpoint_sha256"] for i in (0, 6)})
    monkeypatch.setattr(operation, "archive_chunk", lambda s, m, i: evidence["chunks"][str(i)])
    lineage = {"receipt_sha256": "c1 receipt", "archive_gate_sha256": "c1 archive", "evidence_sha256": "c1 evidence"}
    monkeypatch.setattr(operation, "verify_c1_lineage", lambda **k: lineage)
    monkeypatch.setattr(operation, "accounting", lambda *a: states())
    monkeypatch.setattr(operation, "original_queue", queue)
    sibling = operation.LOG / "chunks/chunk_09.json"
    sibling.write_bytes(b"running c1 sibling")
    checkpoints = [operation.OUTPUT / f"checkpoints/chunk_{i:02d}.json.gz" for i in (0, 6)]
    before = [p.read_bytes() for p in checkpoints]
    if corrupt:
        (operation.ROOT / evidence["preserved_files"][-1]["archive"]).write_bytes(b"corrupt")
        with pytest.raises(ValueError, match="evidence changed"):
            operation.archive(None, None)
        assert all((operation.LOG / f"chunks/chunk_{i:02d}.json").exists() for i in (0, 6))
        assert all(not (operation.ATTEMPT / f"original_failed_receipt_{i:02d}.json").exists() for i in (0, 6))
    else:
        operation.archive(None, None)
        assert all(not (operation.LOG / f"chunks/chunk_{i:02d}.json").exists() for i in (0, 6))
        assert all((operation.ATTEMPT / f"original_failed_receipt_{i:02d}.json").read_bytes() == b"failed receipt" for i in (0, 6))
        assert len(operation.read(operation.ATTEMPT / "evidence.json")["preserved_files"]) == 206
    assert [p.read_bytes() for p in checkpoints] == before
    assert sibling.read_bytes() == b"running c1 sibling"


def test_checkpoint_requires_identical_scientific_policies_and_seed_identity():
    sources = [{"row_id": f"r{i}"} for i in range(101)]
    seeds = {s["row_id"]: "a"*64 for s in sources}
    cells = [[{"budget_index": j, "vaccine_budget": j/100, "chosen_method": "joint_search", "joint": {"score": 1}, "vaccine_only": {}, "sequential": {}} for j in range(101)] for _ in sources]
    checkpoint = {"chunk_index": 0, "seed_row_digests": seeds, "cells": cells}
    rows = [{"source": source, "row_id": source["row_id"], "stage": "final", "seed_row_sha256": seeds[source["row_id"]], "cells": deepcopy(grid)} for source, grid in zip(sources, cells)]
    operation.compare_checkpoint_rows(checkpoint, sources, rows, seeds, 0)
    rows[20]["cells"][15]["joint"]["score"] = 2
    with pytest.raises(ValueError, match="policies differ"):
        operation.compare_checkpoint_rows(checkpoint, sources, rows, seeds, 0)


def test_operation_records_are_never_overwritten(workspace):
    target = operation.ATTEMPT / "archive.json"
    operation.save(target, {"status": "invalid", "original": True})
    before = target.read_bytes()
    with pytest.raises(ValueError, match="existing operation record"):
        operation.save(target, {"status": "valid"})
    assert target.read_bytes() == before


@pytest.mark.parametrize("field,value", [("attempt", "c1"), ("logical_job_id", "38483358_0"), ("submission_sha256", "old receipt"), ("error_count", 1), ("stage", "archive")])
def test_c2_gate_cannot_adopt_a_wrong_job_or_failed_result(field, value, monkeypatch):
    monkeypatch.setattr(operation, "read", lambda p: {"receipt_sha256": "new receipt"})
    submission = {"jobs": [{"stage": "compute", "id": "101"}]}
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": operation.MANIFEST, "attempt": "c2", "stage": "compute", "logical_job_id": "101_0", "submission_sha256": "new receipt"}
    operation.verify_stage_gate(gate, "compute", submission, chunk_index=0)
    gate[field] = value
    with pytest.raises(ValueError, match="accepted job/receipt"):
        operation.verify_stage_gate(gate, "compute", submission, chunk_index=0)


def test_exact_boundary_rejects_similarly_named_root(monkeypatch, tmp_path):
    monkeypatch.setattr(operation, "ROOT", tmp_path)
    outside = tmp_path.parent / (tmp_path.name + "-backup") / "file"
    monkeypatch.setattr(operation.subprocess, "check_output", lambda *a, **k: str(outside))
    with pytest.raises(ValueError, match="escapes"):
        operation.checked(outside)


@pytest.mark.parametrize("changed", ["receipt", "checkpoint"])
def test_archive_stops_before_reading_or_copying_changed_diagnosed_inputs(workspace, monkeypatch, changed):
    from experiments.joint_vaccination_transition import refinement_run as science
    receipt = operation.LOG / "chunks/chunk_00.json"
    checkpoint = operation.OUTPUT / "checkpoints/chunk_00.json.gz"
    for path in (receipt, checkpoint):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"diagnosed")
    monkeypatch.setattr(operation, "FAILED_RECEIPTS", {0: operation.digest(receipt)})
    monkeypatch.setattr(operation, "FAILED_CHECKPOINTS", {0: operation.digest(checkpoint)})
    monkeypatch.setattr(operation, "accounting", lambda *a: states())
    monkeypatch.setattr(operation, "original_queue", queue)
    monkeypatch.setattr(science, "read_json", lambda *a: pytest.fail("Scientific input read before pinned bytes checked"))
    (receipt if changed == "receipt" else checkpoint).write_bytes(b"changed")
    with pytest.raises(ValueError, match="independently diagnosed"):
        operation.archive_chunk(None, None, 0)
    assert not operation.BACKUP.exists()
    assert receipt.exists()


@pytest.mark.parametrize("resume", ["preserve", "drop_history", "wrong_count", "scientific_failure"])
def test_compute_preserves_checkpoint_history_and_failed_new_bytes(workspace, monkeypatch, resume):
    from experiments.joint_vaccination_transition import refinement_run as science
    checkpoint = operation.OUTPUT / "checkpoints/chunk_00.json.gz"
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_bytes(b"diagnosed checkpoint")
    checkpoint_sha = operation.digest(checkpoint)
    receipt = operation.LOG / "chunks/chunk_00.json"
    saved = {"prior_invocations": [{"old": 1}], "diagnostics": {"failed": "original hard audit"}}
    new = {"diagnostics": {"prior_invocations": saved["prior_invocations"] + [saved["diagnostics"]], "resume_count": 2}}
    if resume == "drop_history":
        new["diagnostics"]["prior_invocations"] = []
    elif resume == "wrong_count":
        new["diagnostics"]["resume_count"] = 1
    def run(*args):
        write_json(receipt, new)
        if resume == "scientific_failure":
            raise ValueError("unchanged local audit still fails")
        return {"chunk_index": 0}
    monkeypatch.setattr(operation, "verify_evidence", lambda: {"chunks": {"0": {"checkpoint_sha256": checkpoint_sha}}})
    monkeypatch.setattr(operation, "accounting", lambda *a: states())
    monkeypatch.setattr(operation, "original_queue", queue)
    monkeypatch.setattr(science, "compute", run)
    monkeypatch.setattr(science, "read_json", lambda p: new if p == receipt else saved)
    write_json(operation.ATTEMPT / "evidence.json", {"preserved": True})
    if resume == "preserve":
        result = operation.compute(None, None, 4, 0)
        assert result["resume_count"] == 2 and result["receipt_sha256"] == operation.digest(receipt)
    else:
        with pytest.raises(ValueError, match="audit|prior invocation"):
            operation.compute(None, None, 4, 0)
    assert receipt.exists() and operation.read(receipt) == new
    assert operation.digest(checkpoint) == checkpoint_sha


@pytest.mark.parametrize("changed", [None, "original_claim", "mixed_mapping", "c1_lineage", "replacement"])
def test_accepted_c2_receipt_binds_old_claim_c1_and_exact_mixed_mapping(workspace, monkeypatch, changed):
    original = operation.LOG / operation.ORIGINAL_RECEIPT_NAME
    write_json(original, {"status": "submitted", "original": True})
    original_sha = operation.digest(original)
    monkeypatch.setattr(operation, "ORIGINAL_RECEIPT_SHA256", original_sha)
    write_json(operation.LOG / "submission_claim.json", {"receipt": str(original)})
    lineage = {"receipt_sha256": "c1", "evidence_sha256": "evidence"}
    monkeypatch.setattr(operation, "verify_c1_lineage", lambda **k: lineage)
    hashes = {"operate.py": "a"*64, "submit.py": "b"*64, "continuation.sbatch": "c"*64}
    for key, name in (("OPERATE", "operate.py"), ("SUBMIT", "submit.py"), ("SBATCH", "continuation.sbatch")):
        monkeypatch.setenv(f"JOINT_CONTINUATION_{key}_SHA256", hashes[name])
    mapping = {str(i): (f"38489090_{i}" if i in (9, 15) else f"38483358_{i}") for i in range(36) if i not in (0, 6)}
    shared = {"attempt": "c2", "manifest_sha256": operation.MANIFEST, "operation_hashes": hashes}
    record = {**shared, "status": "submitted", "config": "config.json", "jobs": [{"stage": stage, "id": str(100+i)} for i, stage in enumerate(operation.STAGES)], "original_submission_receipt": str(original), "original_submission_sha256": original_sha, "replacement_indices": [0, 6], "failed_receipt_sha256": {str(i): v for i, v in operation.FAILED_RECEIPTS.items()}, "checkpoint_sha256": {str(i): v for i, v in operation.FAILED_CHECKPOINTS.items()}, "c1_lineage": lineage, "existing_compute_mapping": mapping, "successful_compute_mapping": {**mapping, "0": "101_0", "6": "101_6"}}
    if changed == "mixed_mapping":
        record["successful_compute_mapping"]["9"] = "38483358_9"
    elif changed == "c1_lineage":
        record["c1_lineage"] = {"receipt_sha256": "other"}
    elif changed == "replacement":
        record["replacement_indices"] = [0, 3]
    elif changed == "original_claim":
        write_json(operation.LOG / "submission_claim.json", {"receipt": "different receipt"})
    receipt = operation.ATTEMPT / "submissions/submission.json"
    write_json(receipt, record)
    write_json(operation.ATTEMPT / "submission_claim.json", {**shared, "receipt": str(receipt)})
    write_json(operation.ATTEMPT / "accepted.json", {**shared, "status": "accepted", "receipt": str(receipt), "receipt_sha256": operation.digest(receipt)})
    if changed is None:
        assert operation.submitted_attempt(wait=False) == (record, receipt)
    else:
        with pytest.raises(ValueError):
            operation.submitted_attempt(wait=False)
