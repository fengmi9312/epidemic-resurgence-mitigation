"""Exclusive artifact publication, epoch identity and complete B-freeze gates."""
import copy
import gzip
import hashlib
import struct
from concurrent.futures import ThreadPoolExecutor

import pytest

from experiments.sequential_vaccination_transition import artifacts as a


@pytest.fixture
def owner(tmp_path, monkeypatch):
    monkeypatch.setattr(a.configuration, "ROOT", tmp_path)
    return a.artifact_root(a.EXPLORATION_ROOTS[0] + "/software_artifacts", allow_exploration=True)


def raw_record(owner, relative, payload):
    path = owner / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    return {"path": path.relative_to(a.configuration.ROOT).as_posix(), "sha256": hashlib.sha256(payload).hexdigest(), "bytes": len(payload)}


def test_canonical_bytes_and_gzip_are_deterministic(owner):
    value = {"z": [0, -0.0, "中文"], "a": True}
    assert a.canonical_json_bytes(value) == a.canonical_json_bytes(dict(reversed(list(value.items()))))
    first = a.publish_json(owner, "first.json.gz", value)
    second = a.publish_json(owner, "second.json.gz", value)
    assert first["sha256"] == second["sha256"]
    assert first["bytes"] == second["bytes"]
    assert first["path"].startswith(a.EXPLORATION_ROOTS[0] + "/software_artifacts/")
    assert a.read_record(owner, first) == value
    assert not list(owner.glob(".*.tmp"))


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), {1: "silently converted key"}, (1, 2), {"x": [float("-inf")]}])
def test_non_json_or_nonfinite_values_do_not_create_output(owner, bad):
    with pytest.raises(ValueError):
        a.publish_json(owner, "bad.json", bad)
    assert not owner.exists()


def test_completed_artifact_cannot_be_overwritten_even_with_identical_value(owner):
    record = a.publish_json(owner, "immutable.json", {"value": 1})
    with pytest.raises(FileExistsError):
        a.publish_json(owner, "immutable.json", {"value": 1})
    assert a.read_record(owner, record) == {"value": 1}


def test_concurrent_publish_has_exactly_one_complete_winner(owner):
    owner.mkdir(parents=True)  # Isolate publication races from Windows directory creation races.
    def publish(number):
        try:
            return a.publish_json(owner, "same.json", {"number": number})
        except FileExistsError:
            return None
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(publish, range(4)))
    winners = [r for r in results if r is not None]
    assert len(winners) == 1
    assert a.read_record(owner, winners[0])["number"] in range(4)
    temporaries = list(owner.glob(".*.tmp"))
    # A competing open after the winner's rename can retain one refused attempt.
    assert temporaries in ([], [owner / ".same.json.publishing.tmp"])
    if temporaries:
        assert a._decode(temporaries[0].read_bytes())["number"] in range(4)


def test_failed_atomic_publication_never_exposes_partial_destination(owner, monkeypatch):
    def unsupported(*args):
        raise OSError("hard links unavailable")
    monkeypatch.setattr(a, "_publish_no_replace", unsupported)
    with pytest.raises(OSError, match="hard links unavailable"):
        a.publish_json(owner, "never.json", {"long": "x" * 10000})
    assert not (owner / "never.json").exists()
    assert list(owner.iterdir()) == [owner / ".never.json.publishing.tmp"]
    assert (owner / ".never.json.publishing.tmp").read_bytes() == a.canonical_json_bytes({"long": "x" * 10000})


@pytest.mark.parametrize("path", ["outputs/joint_vaccination_transition/v2_refinement", "outputs/sequential_vaccination_transition/v1-backup", "AnalysisData/sequential", "../escape", "exploration_pipeline/outputs/other_study/v1"])
def test_owner_rejects_protected_old_similar_and_unrelated_paths(owner, path):
    with pytest.raises(ValueError):
        a.artifact_root(path, allow_exploration=True)


def test_exploration_requires_explicit_new_study_child(owner):
    path = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/calibration"
    with pytest.raises(ValueError):
        a.artifact_root(path)
    root = a.artifact_root(path, allow_exploration=True)
    record = a.publish_json(root, "candidate.json", {"calibration": True})
    assert a.read_record(root, record) == {"calibration": True}
    with pytest.raises(ValueError):
        a.read_record(owner, record)
    with pytest.raises(ValueError):
        a.artifact_root(a.EXPLORATION_ROOTS[0], allow_exploration=True)


@pytest.mark.parametrize("relative", ["../escape.json", "a/../../escape.json", "/absolute.json", "C:/absolute.json", "a\\file.json", "a//file.json", "./file.json", "a/data.json:stream", "bad.txt"])
def test_file_paths_reject_escape_and_ambiguity(owner, relative):
    with pytest.raises(ValueError):
        a.publish_json(owner, relative, {})


def test_symlink_inside_owner_is_rejected_even_if_it_points_inside_repository(owner):
    owner.mkdir(parents=True)
    target = a.configuration.ROOT / "other"
    target.mkdir()
    link = owner / "link"
    try:
        link.symlink_to(target, target_is_directory=True)
    except OSError:
        pytest.skip("Windows symlink creation unavailable for this account")
    with pytest.raises(ValueError, match="symbolic link|resolved"):
        a.publish_json(owner, "link/data.json", {})
    assert not (target / "data.json").exists()


@pytest.mark.parametrize("payload", [b'{"a":1,"a":2}', b'{"x":{"a":1,"a":2}}', b'{"x":NaN}', b'{"x":Infinity}', b'{"x":1e999}', b'{"truncated":'])
def test_verified_digest_does_not_make_invalid_json_acceptable(owner, payload):
    record = raw_record(owner, "untrusted.json", payload)
    with pytest.raises(ValueError):
        a.read_record(owner, record)


def test_gzip_corruption_and_file_mutation_are_rejected(owner):
    corrupt = raw_record(owner, "broken.json.gz", gzip.compress(b"{}")[:-3])
    with pytest.raises(ValueError, match="JSON/gzip"):
        a.read_record(owner, corrupt)
    record = a.publish_json(owner, "valid.json", {})
    (owner / "valid.json").write_bytes(b"[]")
    with pytest.raises(ValueError, match="SHA-256"):
        a.read_record(owner, record)


@pytest.fixture
def epoch_case(owner):
    binding = {"manifest_sha256": "a" * 64, "stage": "B", "chunk_index": 12, "round_index": 0}
    coordinates = [[74, 24], [74, 25]]
    entries = []
    for i, b in coordinates:
        cell = {"schema_version": "1.0", "binding": binding, "coordinate": {"initial_index": i, "budget_index": b}, "status": "valid_with_warnings", "error_count": 0, "errors": [], "policy": [0.] * 12}
        record = a.publish_json(owner, f"cells/i{i}_b{b}.json.gz", cell)
        entries.append({"initial_index": i, "budget_index": b, "record": record})
    return owner, binding, coordinates, entries


def test_epoch_exact_coverage_and_partial_checkpoint_are_distinct(epoch_case):
    owner, binding, coordinates, entries = epoch_case
    checkpoint = a.publish_epoch(owner, "checkpoint_0.json", binding, coordinates, entries[:1], kind="checkpoint")
    loaded = a.read_epoch(owner, checkpoint, binding, coordinates, kind="checkpoint")
    assert len(loaded["records"]) == 1 and len(loaded["coordinates"]) == 2
    with pytest.raises(ValueError, match="binding or version"):
        a.read_epoch(owner, checkpoint, binding, coordinates)
    with pytest.raises(ValueError, match="exact coordinate coverage"):
        a.publish_epoch(owner, "incomplete.json", binding, coordinates, entries[:1])
    complete = a.publish_epoch(owner, "epoch_0.json.gz", binding, coordinates, list(reversed(entries)))
    assert len(a.read_epoch(owner, complete, binding, coordinates)["records"]) == 2
    with pytest.raises(FileExistsError):
        a.publish_epoch(owner, "epoch_0.json.gz", binding, coordinates, entries)


@pytest.mark.parametrize("change", [{"round_index": 1}, {"manifest_sha256": "b" * 64}, {"stage": "C"}, {"chunk_index": 3}, {"unknown": True}, {"round_index": False}])
def test_epoch_refuses_mismatched_or_unknown_binding(epoch_case, change):
    owner, binding, coordinates, entries = epoch_case
    record = a.publish_epoch(owner, "epoch.json", binding, coordinates, entries)
    with pytest.raises(ValueError):
        a.read_epoch(owner, record, {**binding, **change}, coordinates)


def test_epoch_rejects_duplicate_coordinates_and_cross_owner_records(epoch_case):
    owner, binding, coordinates, entries = epoch_case
    with pytest.raises(ValueError, match="duplicate"):
        a.publish_epoch(owner, "bad.json", binding, coordinates + coordinates[:1], entries)
    with pytest.raises(ValueError, match="duplicated"):
        a.publish_epoch(owner, "duplicate.json", binding, coordinates, entries + entries[:1])
    wrong = copy.deepcopy(entries)
    wrong[0]["record"]["path"] = "outputs/joint_vaccination_transition/v2_refinement/row.json"
    with pytest.raises(ValueError, match="owner"):
        a.publish_epoch(owner, "old_source.json", binding, coordinates, wrong)


def test_epoch_rejects_failed_cell_even_with_valid_digest(epoch_case):
    owner, binding, coordinates, entries = epoch_case
    cell = a.read_record(owner, entries[0]["record"])
    cell.update(status="failed", error_count=1, errors=["hard gate"])
    entries[0] = {**entries[0], "record": a.publish_json(owner, "failed.json", cell)}
    with pytest.raises(ValueError, match="hard gate"):
        a.publish_epoch(owner, "epoch.json", binding, coordinates, entries)


def test_epoch_checks_both_inventory_hash_and_referenced_content(epoch_case):
    owner, binding, coordinates, entries = epoch_case
    record = a.publish_epoch(owner, "epoch.json", binding, coordinates, entries)
    value = a.read_record(owner, record)
    value["records_sha256"] = "0" * 64
    tampered = a.publish_json(owner, "wrong_inventory.json", value)
    with pytest.raises(ValueError, match="inventory hash"):
        a.read_epoch(owner, tampered, binding, coordinates)
    (a.configuration.ROOT / entries[0]["record"]["path"]).write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        a.read_epoch(owner, record, binding, coordinates)


@pytest.fixture(scope="module")
def freeze_inventory():
    manifest = "a" * 64
    coverage = [0.] * 8
    digest = hashlib.sha256(struct.pack("<8d", *coverage)).hexdigest()
    def record(name):
        return {"path": a.FORMAL_ROOTS[0] + "/" + name, "sha256": "c" * 64, "bytes": 100}
    chunks = []
    for chunk in range(36):
        rows = [{"initial_index": i, "record": record(f"B/chunk_{chunk}/row_{i}.json.gz"), "cells": [{"budget_index": b, "coverage8": coverage, "coverage_sha256": digest, "audit_kind": "analytical"} for b in range(101)]} for i in range(101)]
        audit = {"manifest_sha256": manifest, "stage": "B", "chunk_index": chunk, "status": "valid_with_warnings", "error_count": 0, "errors": [], "coverage_count": 10201, "numerical_coverage_count": 0, "analytical_coverage_count": 10201, "analytical_certificate_count": 10201, "expected_starts": 0, "attempted_starts": 0, "evaluation_failure_count": 0, "max_scaled_gap": 0., "max_direct_scaled_gap": 0.}
        chunks.append({"chunk_index": chunk, "epoch_record": record(f"B/chunk_{chunk}/epoch.json"), "audit_record": record(f"B/chunk_{chunk}/audit.json"), "audit": audit, "rows": rows})
    return {"schema_version": "1.0", "kind": "B_freeze", "manifest_sha256": manifest, "stage": "B", "chunks": chunks}


def first_branch_copy(value):
    result = {**value, "chunks": list(value["chunks"])}
    chunk = {**result["chunks"][0], "audit": dict(result["chunks"][0]["audit"]), "rows": list(result["chunks"][0]["rows"])}
    row = {**chunk["rows"][0], "cells": list(chunk["rows"][0]["cells"])}
    row["cells"][0] = dict(row["cells"][0])
    chunk["rows"][0] = row
    result["chunks"][0] = chunk
    return result


def test_complete_analytical_inventory_allows_zero_local_starts(owner, freeze_inventory):
    assert a.validate_B_freeze_inventory(freeze_inventory, "a" * 64) is freeze_inventory
    assert not owner.exists()  # Pure structural validation creates no result.


@pytest.mark.parametrize("mutation", [
    lambda v: v["chunks"].pop(),
    lambda v: v["chunks"].append(v["chunks"][0]),
    lambda v: v["chunks"][0].update(chunk_index=1),
    lambda v: v["chunks"][0]["audit"].update(stage="C"),
    lambda v: v["chunks"][0]["audit"].update(status="failed"),
    lambda v: v["chunks"][0]["audit"].update(evaluation_failure_count=1),
    lambda v: v["chunks"][0]["audit"].update(attempted_starts=1),
    lambda v: v["chunks"][0]["audit"].update(max_scaled_gap=1.0001e-6),
    lambda v: v["chunks"][0]["audit"].update(max_direct_scaled_gap=float("nan")),
    lambda v: v["chunks"][0]["audit"].update(analytical_certificate_count=10200),
    lambda v: v["chunks"][0]["rows"].pop(),
    lambda v: v["chunks"][0]["rows"][0].update(initial_index=1),
    lambda v: v["chunks"][0]["rows"][0]["cells"].pop(),
    lambda v: v["chunks"][0]["rows"][0]["cells"][0].update(budget_index=1),
    lambda v: v["chunks"][0]["rows"][0]["cells"][0].update(coverage8=[0., 0., 0., 0., 0., 0., 0., -0.]),
    lambda v: v["chunks"][0]["rows"][0]["cells"][0].update(coverage8=[float("nan")] * 8),
    lambda v: v["chunks"][0]["rows"][0]["cells"][0].update(audit_kind="skipped"),
    lambda v: v["chunks"][0]["rows"][0].update(record=v["chunks"][0]["audit_record"]),
])
def test_freeze_fails_closed_on_incomplete_corrupt_or_failed_inventory(owner, freeze_inventory, mutation):
    value = first_branch_copy(freeze_inventory)
    mutation(value)
    with pytest.raises(ValueError):
        a.validate_B_freeze_inventory(value, "a" * 64)


def test_numerical_coverage_requires_audited_starts(owner, freeze_inventory):
    value = first_branch_copy(freeze_inventory)
    value["chunks"][0]["rows"][0]["cells"][0]["audit_kind"] = "numerical"
    value["chunks"][0]["audit"].update(numerical_coverage_count=1, analytical_coverage_count=10200, analytical_certificate_count=10200)
    with pytest.raises(ValueError, match="start count"):
        a.validate_B_freeze_inventory(value, "a" * 64)
