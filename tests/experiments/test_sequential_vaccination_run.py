"""Stage barriers and unreleased production boundary, without optimization."""
from copy import deepcopy

import pytest
import numpy as np

from experiments.sequential_vaccination_transition import artifacts, configuration, grid, run
from test_sequential_vaccination_grid import small_grid


def small_freeze(value, expected_sha):
    """Test-only grid reduction; production validator has separate full36 tests."""
    assert value["manifest_sha256"] == expected_sha and value["kind"] == "B_freeze"
    assert [c["chunk_index"] for c in value["chunks"]] == [0, 1]
    for chunk in value["chunks"]:
        assert chunk["audit"]["coverage_count"] == 9
        assert [row["initial_index"] for row in chunk["rows"]] == [0, 1, 2]
        assert all([c["budget_index"] for c in row["cells"]] == [0, 1, 2] for row in chunk["rows"])
    return value


def finish_B(c, monkeypatch):
    monkeypatch.setattr(artifacts, "validate_B_freeze_inventory", small_freeze)
    run.preflight(c.run)
    for chunk in range(2):
        run.compute(c.run, "B", chunk, 1)
        run.audit(c.run, "B", chunk, 1)
    return run.freeze_all_B(c.run)


def test_eight_stages_complete_only_after_all_B_and_C_audits(small_grid, monkeypatch):
    c = small_grid
    finish_B(c, monkeypatch)
    original_read, decodes = artifacts.read_record, []
    def counted_read(owner, record):
        if record["path"].endswith("/frozen_B.json.gz"):
            decodes.append(record["path"])
        return original_read(owner, record)
    monkeypatch.setattr(artifacts, "read_record", counted_read)
    for chunk in range(2):
        run.compute(c.run, "C", chunk, 1)
        if chunk == 0:
            run.audit(c.run, "C", chunk, 1)
    with pytest.raises(FileNotFoundError):
        run.aggregate(c.run)
    # The failed aggregation may have published valid first-chunk rows. It must
    # not silently overwrite those files on a later call.
    assert not (c.logs / "gates/aggregate.json").exists()
    run.audit(c.run, "C", 1, 1)
    # Start aggregate after all prerequisites is the supported exact path.
    # No output should have been written before the barrier was checked.
    before = len(decodes)
    result = run.aggregate(c.run)
    assert len(decodes) == before + 1
    final = run.validate_aggregate(c.run)
    assert len(decodes) == before + 2
    checked = artifacts.read_record(c.logs, final)
    assert checked["prerequisites"] == [result]
    assert checked["result"]["cell_count"] == 18
    assert checked["result"]["scientific_gate_passed"] is True
    assert checked["result"]["scheduler_accounting_acceptance_performed"] is False
    assert any(k.startswith("B|") for k in checked["result"]["warning_counts"])
    assert any(k.startswith("C|") for k in checked["result"]["warning_counts"])
    assert checked["result"]["warning_count_basis"] == "stage-qualified_number_of_cells_with_each_warning"
    assert checked["global_optimality_certified"] is False
    assert c.baseline == c.original


def test_final_B_bytes_pin_all_C_cells(small_grid, monkeypatch):
    c = small_grid
    finish_B(c, monkeypatch)
    _, freeze_record, fixed = run.frozen_target_B(c.run, 1)
    computed = run.compute(c.run, "C", 1, 1)
    gate = artifacts.read_record(c.logs, computed)
    _, rows = grid.read_grid(c.root, gate["result"]["epoch_record"], c.sources, c.run.sha, "C", 1, fixed_rows=fixed, freeze_sha=freeze_record["sha256"])
    assert all(np.array_equal(cell["policy"]["coverage8"], fixed[i][b]) for i, row in enumerate(rows) for b, cell in enumerate(row["cells"]))
    bad = deepcopy(fixed)
    bad[1][1][0] += 1e-16
    bad.flags.writeable = False
    with pytest.raises(ValueError, match="fixed target B"):
        grid.read_grid(c.root, gate["result"]["epoch_record"], c.sources, c.run.sha, "C", 1, fixed_rows=bad, freeze_sha=freeze_record["sha256"])


def test_current_config_false_cannot_be_released_by_a_record_or_mock_flag(small_grid):
    c = small_grid
    with pytest.raises(ValueError, match="production_ready=false"):
        run.validate_release({}, {"production_ready": False}, {}, c.logs)
    assert run.STAGES == ("preflight", "B_compute", "B_audit", "freeze_all_B", "C_compute", "C_audit", "aggregate", "validate_aggregate")


@pytest.mark.parametrize("stage,chunk", [("B_compute", None), ("B_audit", True), ("C_compute", -1), ("C_audit", 36), ("preflight", 0), ("freeze_all_B", 0), ("aggregate", 0), ("validate_aggregate", 0), ("retry", None)])
def test_stage_graph_rejects_unknown_or_ambiguous_calls(stage, chunk):
    with pytest.raises(ValueError):
        run._gate_path(stage, chunk)


def test_real_freeze_validator_never_accepts_small_or_partial_grid():
    with pytest.raises(ValueError, match="exactly 36"):
        artifacts.validate_B_freeze_inventory({"schema_version": "1.0", "kind": "B_freeze", "manifest_sha256": "a" * 64, "stage": "B", "chunks": []}, "a" * 64)


def test_preflight_rejects_missing_source_before_any_publication(small_grid):
    c = small_grid
    del c.sources.rows[(1, 2)]
    with pytest.raises(ValueError, match="entire fixed36"):
        run.preflight(c.run)
    assert not c.logs.exists()


def test_failed_B_audit_prevents_global_freeze_and_C(small_grid, monkeypatch):
    c = small_grid
    run.preflight(c.run)
    run.compute(c.run, "B", 0, 1)
    c.state.audit_fail = True
    with pytest.raises(ValueError, match="hard gate"):
        run.audit(c.run, "B", 0, 1)
    assert not (c.logs / "gates/B_audit_00.json").exists()
    with pytest.raises(FileNotFoundError):
        run.freeze_all_B(c.run)
    with pytest.raises(FileNotFoundError):
        run.compute(c.run, "C", 0, 1)


@pytest.mark.parametrize("measured", [False, True])
def test_legacy_schema1_measurement_flags_cannot_release_streaming(measured, small_grid):
    c = small_grid
    legacy = {"schema_version": "1.0", "full_stage_resource_calibration_complete": measured}
    with pytest.raises(ValueError, match="schema2"):
        run.validate_release(legacy, {"production_ready": True}, c.sources.identity, c.logs)


def test_complete_gate_reuse_requires_identical_binding(small_grid):
    c = small_grid
    first = run.preflight(c.run)
    assert run.preflight(c.run) == first
    with pytest.raises(ValueError, match="immutable artifact"):
        run._publish_gate(c.run, "preflight", {"wrong": True}, [])
