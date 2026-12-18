"""Streaming software contracts; all scientific functions are mocked."""
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import artifacts, grid, streamed_grid as streamed
from test_sequential_vaccination_grid import small_grid


def test_full_authentication_returns_immutable_lazy_index_and_linear_row_reads(small_grid, monkeypatch):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    original_read, reads = artifacts.read_record, Counter()

    def read(root, pin):
        if "/epoch_" in pin["path"] and "/row_" in pin["path"]:
            reads[pin["path"]] += 1
        return original_read(root, pin)

    monkeypatch.setattr(artifacts, "read_record", read)
    epoch, rows = grid.read_grid(c.root, record, c.sources, c.run.sha, "B", 0)
    assert isinstance(rows, streamed.AuthenticatedRows)
    assert len(rows) == 3 and rows.policy_index.shape == (3, 3, 12)
    assert rows.numerical_mask.sum() == 6
    assert not any(isinstance(value, dict) and "cells" in value for value in rows.__dict__.values())
    # Each epoch is checked once; predecessors are read one row at a time.
    # Epoch3 gets one additional direct-reuse replay pass.
    assert len(reads) == 15 and max(reads.values()) <= 3
    for array in (rows.policy_index, rows.numerical_mask, rows.polish_improvement):
        assert not array.flags.writeable
        with pytest.raises(ValueError):
            array.setflags(write=True)
    with pytest.raises(AttributeError):
        rows.policy_index = np.zeros((3, 3, 12))
    before = sum(reads.values())
    for budget in range(3):
        grid.neighborhood(record, epoch, rows, 1, budget)
    assert sum(reads.values()) == before  # donors never reopen history graphs
    assert rows[1]["initial_index"] == 1
    assert sum(reads.values()) == before + 1
    path = artifacts._record_path(c.root, rows.record(1))
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError):
        rows[1]


def test_partial_builder_cannot_expose_donors(small_grid):
    c = small_grid
    builder = streamed.EpochBuilder(3)
    with pytest.raises(ValueError, match="complete epoch"):
        builder.seal(c.root, {}, {"rows": []}, c.sources.identity)
    with pytest.raises(ValueError, match="unauthenticated"):
        streamed.AuthenticatedRows(object(), c.root, [], [], [], [], {})
    with pytest.raises(ValueError, match="authenticated"):
        grid.neighborhood({}, {}, [], 0, 0)


def test_source_window_retains_at_most_three_rows_and_rehashes_reopened(small_grid, monkeypatch):
    c = small_grid
    sources = SimpleNamespace(rows={(0, i): {"chunk_index": 0, "total_index": i} for i in range(7)})
    opened = []

    def load(sources, source):
        assert len(window._rows) < 3
        opened.append(source["total_index"])
        return {"cells": [None] * 7}

    monkeypatch.setattr(grid.src, "load_row", load)
    window = streamed.SourceRows(sources, 0, 7)
    for i in range(7):
        window[i]
        assert len(window._rows) <= 3
    window[0]
    assert opened == [*range(7), 0]
    window.clear()
    assert len(window._rows) == 0
    window[0]
    assert opened[-2:] == [0, 0]


@pytest.mark.parametrize("damage", ["writeable", "float32", "bool", "missing", "nan", "negative", "over_one"])
def test_fixed_B_array_contract_is_not_weakened(small_grid, damage):
    fixed = np.full((3, 3, 8), .2, dtype="<f8")
    if damage == "float32":
        fixed = fixed.astype("float32")
    elif damage == "bool":
        fixed = fixed.astype(bool)
    elif damage == "missing":
        fixed = fixed[:, :, :7]
    elif damage in ("nan", "negative", "over_one"):
        fixed[1, 1, 1] = {"nan": np.nan, "negative": -.1, "over_one": 1.1}[damage]
    if damage != "writeable":
        fixed.flags.writeable = False
    with pytest.raises(ValueError):
        grid._fixed_grid("C", fixed, "b" * 64)


def test_readonly_policy_bytes_preserve_signed_zero():
    a = streamed.readonly_array([0., -0.], "<f8")
    assert not np.signbit(a[0]) and np.signbit(a[1])
    assert a.tobytes() == np.array([0., -0.], dtype="<f8").tobytes()


class ImmediateFuture:
    def __init__(self, value):
        self.value = value

    def result(self):
        return self.value


class ImmediatePool:
    def __init__(self, max_workers):
        assert max_workers == 2

    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass

    def submit(self, function, task):
        return ImmediateFuture(function(task))


def test_pin_only_worker_protocol_drains_later_success_without_checkpoint_gap(small_grid, monkeypatch):
    c = small_grid
    solve, worker = grid.opt.solve_stage, grid._publish_row_task
    descriptors, results = [], []

    def fail_first(*args, **kwargs):
        if args[2]["total_index"] == 0:
            raise grid.opt.StageExecutionError({"message": "mock row0 failure", "warnings": ["keep_me"], "cpu_seconds": .2})
        return solve(*args, **kwargs)

    def capture(descriptor):
        descriptors.append(deepcopy(descriptor))
        result = worker(descriptor)
        results.append(deepcopy(result))
        return result

    monkeypatch.setattr(grid.opt, "solve_stage", fail_first)
    monkeypatch.setattr(grid, "_publish_row_task", capture)
    monkeypatch.setattr(grid, "ProcessPoolExecutor", ImmediatePool)
    with pytest.raises(ValueError, match="active batch drained"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, workers=2)
    assert [d["initial_index"] for d in descriptors] == [0, 1]
    assert [r["initial_index"] for r in results] == [0, 1]
    assert all(set(d) == {"root", "task_record", "binding", "initial_index"} for d in descriptors)
    assert all("cells" not in r and len(json.dumps(r)) < 3000 for r in results)
    prefix = c.root / "B/chunk_00/epoch_00"
    assert (prefix / "failed_row_000.json.gz").is_file()
    assert (prefix / "row_001.json.gz").is_file()
    assert not (prefix / "checkpoint_001.json").exists()
    assert not (prefix / "task_002.json").exists()
    assert not (prefix / "epoch.json").exists()
    assert len(grid.record_at(c.root, "B/chunk_00/epoch_00/failed_epoch.json")[1]["retained_valid_rows"]) == 1


def test_worker_rejects_task_owner_substitution_before_science(small_grid):
    c = small_grid
    expected = grid.binding(c.run.sha, "B", 0, 0)
    descriptor = grid._row_task(c.root, c.sources, expected, 0, None, None, None, None, None, [])
    task = artifacts.read_record(c.root, descriptor["task_record"])
    task["row_path"] = "B/chunk_00/epoch_00/row_001.json.gz"
    record = artifacts.publish_json(c.root, "forged_task.json", task)
    with pytest.raises(ValueError, match="assigned row|assigned owner"):
        grid._read_task({**descriptor, "task_record": record})
    assert not c.state.calls


def test_worker_opens_source_after_dispatch_instead_of_using_parent_payload(small_grid, monkeypatch):
    c = small_grid
    descriptor = grid._row_task(c.root, c.sources, grid.binding(c.run.sha, "B", 0, 0), 0, None, None, None, None, None, [])

    def corrupt(*args):
        raise ValueError("source SHA changed after dispatch")

    monkeypatch.setattr(grid.src, "load_row", corrupt)
    with pytest.raises(ValueError, match="source SHA changed"):
        grid._publish_row_task(descriptor)
    assert not c.state.calls


@pytest.mark.parametrize("damage", ["signed_zero", "one_ulp", "foreign_manifest", "source_pin"])
def test_C_worker_reauthenticates_assigned_B_bytes_before_search(small_grid, damage):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch, rows = grid.read_grid(c.root, record, c.sources, c.run.sha, "B", 0)
    fixed = [[cell["policy"]["coverage8"] for cell in row["cells"]] for row in rows]
    ledger = [{**entry, "source_row_sha256": c.sources.row_digests[c.sources.rows[(0, entry["initial_index"])]["row_id"]]} for entry in epoch["rows"]]
    if damage == "signed_zero":
        fixed[0][0][0] = -0.
    elif damage == "one_ulp":
        fixed[0][1][0] = float(np.nextafter(fixed[0][1][0], 1.))
    elif damage == "source_pin":
        ledger[0]["source_row_sha256"] = "f" * 64
    else:
        row = rows[0]
        row["binding"]["manifest_sha256"] = "f" * 64
        ledger[0]["record"] = artifacts.publish_json(c.root, "foreign_B_row.json.gz", row)
    descriptor = grid._row_task(c.root, c.sources, grid.binding(c.run.sha, "C", 0, 0), 0, fixed, "b" * 64, None, None, None, [], frozen_B_rows=ledger)
    before = list(c.state.calls)
    with pytest.raises(ValueError, match="B row|B bytes|B history"):
        grid._publish_row_task(descriptor)
    assert c.state.calls == before


def test_worker_rejects_source_mutation_and_keeps_complete_returned_result(small_grid, monkeypatch):
    c = small_grid
    solve = grid.opt.solve_stage

    def mutate(*args, **kwargs):
        result = solve(*args, **kwargs)
        args[3]["unexpected_source_mutation"] = True
        return result

    monkeypatch.setattr(grid.opt, "solve_stage", mutate)
    with pytest.raises(ValueError, match="grid compute failed"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_00/failed_row_000.json.gz")
    assert failure["diagnostic"]["message"] == "source baseline mutated inside worker"
    assert len(failure["offending_result"]["cells"]) == 3
    assert not (c.root / "B/chunk_00/epoch_00/epoch.json").exists()
    assert c.baseline == c.original


def test_audit_header_does_not_claim_numerical_acceptance(small_grid, monkeypatch):
    c = small_grid
    epoch = {"binding": grid.binding(c.run.sha, "B", 0, 4)}
    record = {"path": "mock_epoch"}
    header = {"schema_version": "1.0", "kind": "independent_grid_audit", "binding": epoch["binding"], "epoch_record": record, "B_freeze_sha256": None, "rows": [{"initial_index": i, "record": {"path": str(c.root.relative_to(grid.src.configuration.ROOT)).replace("\\", "/") + f"/mock_row_{i}.json", "sha256": "a" * 64, "bytes": 1}} for i in range(3)], "summary": {"status": "failed"}, "warning_counts": {}, "warning_count_basis": "number_of_cells_with_each_warning", "full_grid_acceptance": False}
    monkeypatch.setattr(artifacts, "read_record", lambda *a: deepcopy(header))
    assert grid.audit_header(c.root, {}, record, epoch, None)["summary"]["status"] == "failed"
    # The caller must still authenticate the actual audit rows and hard gates.


@pytest.mark.parametrize("audit", [False, True])
def test_parent_authentication_failure_still_drains_all_published_results(small_grid, monkeypatch, audit):
    c = small_grid
    epoch = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0) if audit else None
    worker = grid._publish_row_task

    def damage_clock(descriptor):
        result = worker(descriptor)
        if descriptor["initial_index"] == 0:
            result["clock_record"]["sha256"] = "f" * 64
        return result

    monkeypatch.setattr(grid, "_publish_row_task", damage_clock)
    monkeypatch.setattr(grid, "ProcessPoolExecutor", ImmediatePool)
    with pytest.raises(ValueError):
        if audit:
            grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, epoch, workers=2)
        else:
            grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, workers=2)
    prefix = "B/chunk_00/" + ("audit" if audit else "epoch_00")
    _, failure = grid.record_at(c.root, prefix + "/failed_protocol_000.json")
    assert failure["atomic_inventory"]["clock"]["status"] == "known"
    assert set(failure["atomic_inventory"]["records"]) == {"row", "clock", "task"}
    assert (c.root / prefix / "row_001.json.gz").exists()
    assert not (c.root / prefix / "task_002.json").exists()
    assert not (c.root / prefix / "checkpoint_001.json").exists()
    _, failed_stage = grid.record_at(c.root, prefix + ("/failed_audit.json" if audit else "/failed_epoch.json"))
    assert len(failed_stage["drained_batch_results"]) == 2
    assert len(failed_stage["retained_rows"] if audit else failed_stage["retained_valid_rows"]) == 1


def test_clock_publication_failure_preserves_atomic_science_and_unknown_clock(small_grid, monkeypatch):
    c = small_grid
    publish = artifacts.publish_json

    def fail_clock(root, relative, value, *, policy=None):
        if relative.endswith("clock_000.json"):
            raise OSError("mock clock publication failure")
        return publish(root, relative, value, policy=policy)

    monkeypatch.setattr(artifacts, "publish_json", fail_clock)
    with pytest.raises(ValueError, match="grid compute failed"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_00/worker_failure_000.json")
    assert failure["diagnostic"]["scientific_receipt_available"] is True
    assert failure["diagnostic"]["worker_cpu_seconds"] is None
    assert failure["atomic_inventory"]["clock"]["status"] == "unknown"
    assert "row" in failure["atomic_inventory"]["records"]
    assert not (c.root / "B/chunk_00/epoch_00/epoch.json").exists()


def test_direct_selection_failure_retains_prefix_and_cannot_replay_automatically(small_grid, monkeypatch):
    c = small_grid
    direct, calls = grid.direct_check, []

    def fail_second(*args):
        calls.append((args[2]["total_index"], args[3]["budget_index"]))
        if len(calls) == 2:
            raise grid.opt.StageExecutionError({"message": "mock direct failure", "warnings": ["retained_direct_warning"]})
        return direct(*args)

    monkeypatch.setattr(grid, "direct_check", fail_second)
    with pytest.raises(ValueError, match="rescue selection failed"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_04/rescue_selection_failed.json.gz")
    assert len(failure["completed_checks"]) == 1
    assert failure["failed_coordinate"] == [0, 2]
    assert failure["diagnostic"]["warnings"] == ["retained_direct_warning"]
    assert failure["measured_parent_cpu_seconds"] >= 0
    assert failure["full_selection_complete"] is False
    before = list(calls)
    with pytest.raises(ValueError, match="no automatic replay"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    assert calls == before
    assert not (c.root / "B/chunk_00/epoch_04/rescue_selection.json.gz").exists()
    assert not (c.root / "B/chunk_00/epoch_04/task_000.json").exists()


@pytest.mark.parametrize("bad_identity", [None, "0", 9000])
def test_bad_worker_identity_uses_assigned_task_and_preserves_later_success(small_grid, monkeypatch, bad_identity):
    c = small_grid
    worker = grid._publish_row_task

    def wrong_identity(descriptor):
        result = worker(descriptor)
        if descriptor["initial_index"] == 0:
            if bad_identity is None:
                result.pop("initial_index")
            else:
                result["initial_index"] = bad_identity
        return result

    monkeypatch.setattr(grid, "_publish_row_task", wrong_identity)
    monkeypatch.setattr(grid, "ProcessPoolExecutor", ImmediatePool)
    with pytest.raises(ValueError, match="active batch drained"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, workers=2)
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_00/worker_failure_000.json")
    assert failure["initial_index"] == 0
    assert failure["diagnostic"]["scientific_receipt_available"] is True
    assert "returned_descriptor" in failure
    assert (c.root / "B/chunk_00/epoch_00/row_001.json.gz").exists()
    assert not (c.root / "B/chunk_00/epoch_00/checkpoint_001.json").exists()
    assert not (c.root / "B/chunk_00/epoch_00/task_002.json").exists()


def test_nonfinite_direct_failure_has_diagnostic_encoding_and_preserved_prefix(small_grid, monkeypatch):
    c = small_grid
    direct, count = grid.direct_check, [0]

    def nonfinite(*args):
        count[0] += 1
        result = direct(*args)
        if count[0] == 2:
            result["scaled_gap"] = float("nan")
        return result

    monkeypatch.setattr(grid, "direct_check", nonfinite)
    with pytest.raises(ValueError, match="rescue selection failed"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_04/rescue_selection_failed.json.gz")
    assert len(failure["completed_checks"]) == 1
    assert failure["offending_result"]["scaled_gap"] == {"diagnostic_only_nonfinite": "nan", "python_type": "float"}
    assert failure["full_selection_complete"] is False
    with pytest.raises(ValueError, match="no automatic replay"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    assert count == [2]


def test_nonfinite_protocol_metadata_is_rejected_and_still_retained(small_grid, monkeypatch):
    c = small_grid
    worker = grid._publish_row_task

    def bad_clock_bytes(descriptor):
        result = worker(descriptor)
        if descriptor["initial_index"] == 0:
            result["clock_record"]["bytes"] = float("nan")
        return result

    monkeypatch.setattr(grid, "_publish_row_task", bad_clock_bytes)
    monkeypatch.setattr(grid, "ProcessPoolExecutor", ImmediatePool)
    with pytest.raises(ValueError, match="active batch drained"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, workers=2)
    _, protocol = grid.record_at(c.root, "B/chunk_00/epoch_00/failed_protocol_000.json")
    _, failure = grid.record_at(c.root, "B/chunk_00/epoch_00/failed_epoch.json")
    marker = {"diagnostic_only_nonfinite": "nan", "python_type": "float"}
    assert protocol["returned_descriptor"]["clock_record"]["bytes"] == marker
    assert failure["drained_batch_results"][0]["clock_record"]["bytes"] == marker
    assert protocol["atomic_inventory"]["clock"]["status"] == "known"
    assert len(failure["retained_valid_rows"]) == 1
    assert not (c.root / "B/chunk_00/epoch_00/checkpoint_001.json").exists()
