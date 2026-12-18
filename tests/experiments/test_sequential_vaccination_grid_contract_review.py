"""Independent grid evidence counterexamples; all science uses fake kernels."""
from copy import deepcopy

import pytest

from experiments.sequential_vaccination_transition import artifacts, grid, run
from test_sequential_vaccination_grid import small_grid


def saved_audit(c):
    epoch_record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    audit_record = grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, epoch_record)
    epoch, rows = grid.read_grid(c.root, epoch_record, c.sources, c.run.sha, "B", 0)
    audit = artifacts.read_record(c.root, audit_record)
    row = artifacts.read_record(c.root, audit["rows"][0]["record"])
    return epoch_record, epoch, rows, row


@pytest.mark.parametrize("field,value", [
    ("initial_search_sha256", "f" * 64),
    ("round_sha256", []),
    ("search_epoch_sha256", []),
    ("starts", []),
    ("trace", []),
    ("history_replay", []),
    ("allow_initial_only", True),
    ("global_optimality_certified", True),
    ("secondary_selection_applied", True),
    ("final_strict_scaled_score", 100.),
])
def test_numerical_audit_cannot_be_reattached_to_different_history(small_grid, field, value):
    c = small_grid
    record, epoch, rows, row = saved_audit(c)
    grid._audit_row_valid(row, record, epoch, rows, c.sources, 0, None)
    bad = deepcopy(row)
    bad["cells"][1]["result"][field] = value
    with pytest.raises(ValueError):
        grid._audit_row_valid(bad, record, epoch, rows, c.sources, 0, None)


@pytest.mark.parametrize("field,value", [("certificate_sha256", "f" * 64), ("certificate_kind", "different_proof"), ("global_optimality_certified", True)])
def test_analytical_audit_must_bind_the_exact_original_certificate(small_grid, field, value):
    c = small_grid
    record, epoch, rows, row = saved_audit(c)
    bad = deepcopy(row)
    bad["cells"][0]["result"][field] = value
    with pytest.raises(ValueError):
        grid._audit_row_valid(bad, record, epoch, rows, c.sources, 0, None)


def test_failed_returned_compute_receipt_keeps_cost_warning_and_trace(small_grid, monkeypatch):
    c = small_grid
    solve = grid.opt.solve_stage
    returned = []

    def failed(*args, **kwargs):
        value = solve(*args, **kwargs)
        value.update(status="failed", error_count=1, errors=["mock_failure"], warnings=["mock_solver_warning"], wall_seconds=2.5, cpu_seconds=1.75, trace=[{"marker": "retained_mock_endpoint"}])
        returned.append(deepcopy(value))
        return value

    monkeypatch.setattr(grid.opt, "solve_stage", failed)
    with pytest.raises(ValueError):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, diagnostic = grid.record_at(c.root, "B/chunk_00/epoch_00/failed_row_000.json.gz")

    def contains(value, expected):
        if value == expected:
            return True
        if isinstance(value, dict):
            return any(contains(v, expected) for v in value.values())
        if isinstance(value, list):
            return any(contains(v, expected) for v in value)
        return False

    assert returned and contains(diagnostic, returned[0])
    assert not (c.root / "B/chunk_00/epoch_00/epoch.json").exists()


def test_saved_audit_refuses_nonfinal_epoch_before_scientific_acceptance(small_grid):
    c = small_grid
    final_record, _, _, _ = saved_audit(c)
    audit_record, _ = grid.record_at(c.root, "B/chunk_00/audit/audit.json")
    prior_record, _ = grid.record_at(c.root, "B/chunk_00/epoch_03/epoch.json")
    assert prior_record != final_record
    with pytest.raises(ValueError):
        grid.read_audit(c.root, audit_record, prior_record, c.sources, c.run.sha, "B", 0)


@pytest.mark.parametrize("damage", ["neighbor_policy", "neighbor_score", "summary_gap"])
def test_rescue_selection_requires_the_actual_preceding_neighbor_replay(small_grid, damage):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch = artifacts.read_record(c.root, record)
    selection = artifacts.read_record(c.root, epoch["rescue_selection"])
    if damage == "neighbor_policy":
        selection["checks"][0]["neighbors"][0]["policy"][0] += .1
    elif damage == "neighbor_score":
        selection["checks"][0]["neighbors"][0]["strict_scaled_score"] += .1
    else:
        selection["checks"][0]["scaled_gap"] = 5e-7
    epoch["rescue_selection"] = artifacts.publish_json(c.root, "independent_bad_rescue_selection.json.gz", selection)
    bad_record = artifacts.publish_json(c.root, "independent_bad_epoch.json", epoch)
    with pytest.raises(ValueError):
        grid.read_grid(c.root, bad_record, c.sources, c.run.sha, "B", 0)


@pytest.mark.parametrize("damage", ["global_optimality", "schema_version", "extra_field"])
def test_final_summary_does_not_accept_unproved_claims_or_schema(small_grid, monkeypatch, damage):
    c = small_grid
    summary = {"schema_version": "1.0", "kind": "sequential_aggregate", "manifest_sha256": c.run.sha,
               "row_count": 6, "cell_count": 18, "rows": [{"chunk_index": k, "initial_index": i, "record": {}} for k in range(2) for i in range(3)],
               "warning_counts": {}, "warning_count_basis": "stage-qualified_number_of_cells_with_each_warning", "solver_trace_counts_computed": False, "global_optimality_certified": False}
    if damage == "global_optimality":
        summary["global_optimality_certified"] = True
    elif damage == "schema_version":
        summary["schema_version"] = "unreviewed"
    else:
        summary["secondary_selection_applied"] = True
    records = [{"path": "mock_C_audit_0"}, {"path": "mock_C_audit_1"}]

    def gates(context, stage, chunk=None):
        if stage == "aggregate":
            return {"path": "mock_aggregate"}, {"prerequisites": records, "result": {"summary_record": {"path": "mock_summary"}}}
        return records[chunk], {}

    def must_not_read_science(*args):
        raise AssertionError("malformed public summary reached later scientific rows")

    monkeypatch.setattr(run, "_read_gate", gates)
    monkeypatch.setattr(artifacts, "read_record", lambda *args: summary)
    monkeypatch.setattr(run, "_final_chunk", must_not_read_science)
    with pytest.raises(ValueError):
        run.validate_aggregate(c.run)
