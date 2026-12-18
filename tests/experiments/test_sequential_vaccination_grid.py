"""Small-grid integration checks with fake science and real immutable I/O."""
from copy import deepcopy
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition import artifacts, configuration, grid, optimization as opt, rounds, run


@pytest.fixture
def small_grid(tmp_path, monkeypatch):
    monkeypatch.setattr(configuration, "ROOT", tmp_path)
    monkeypatch.setattr(run, "OUTPUT", artifacts.EXPLORATION_ROOTS[0] + "/software_grid")
    monkeypatch.setattr(run, "LOG", artifacts.EXPLORATION_ROOTS[1] + "/software_grid")
    monkeypatch.setattr(grid, "SIDE", 3)
    monkeypatch.setattr(run, "CHUNKS", 2)
    monkeypatch.setattr(grid, "source_context", lambda *a: (None, None))
    config = {"seed": 10, "search": dict(opt.SearchLimits().__dict__), "production_ready": False}
    sources = SimpleNamespace(config=config, rows={}, row_digests={}, identity={"row_count": 3636, "cell_count": 367236})
    baseline = {}
    for chunk in range(2):
        for i in range(3):
            source = {"row_id": f"k{chunk}i{i}", "chunk_index": chunk, "total_index": i, "profile": "v5", "r0": 2., "objective": "cumulative_infections"}
            sources.rows[(chunk, i)] = source
            cells = [{"budget_index": b, "vaccine_budget": b / 100, "vaccine_only": {"coverage8": [b / 100] * 8, "screening4": [0.] * 4, "objective_per_capita": .5}, "sequential": {"coverage8": [b / 100] * 8, "screening4": [.5] * 4, "objective_per_capita": .4}} for b in range(3)]
            baseline[(chunk, i)] = {"cells": cells}
            sources.row_digests[source["row_id"]] = artifacts.json_sha256(baseline[(chunk, i)])
    original = deepcopy(baseline)
    monkeypatch.setattr(grid.src, "load_row", lambda s, source: deepcopy(baseline[(source["chunk_index"], source["total_index"])]))
    monkeypatch.setattr(grid.src, "load_sources", lambda c: sources)
    monkeypatch.setattr(run, "verify_code", lambda m: None)
    monkeypatch.setattr(run, "_gate_identity", lambda *a: {"stage_claim_record": {"mock_only": True}, "runtime_identity": {"mock_only": True}})
    monkeypatch.setattr(run, "_verify_gate_identity", lambda *a: None)
    monkeypatch.setattr(run, "_resource_admission", lambda *a: None)
    monkeypatch.setattr(run, "_released_memory", lambda *a: None)
    state = SimpleNamespace(audit_fail=False, solve_fail=False, calls=[], direct_gap={})

    def scientific(source, cell, stage, fixed, policy=None):
        policy = policy or {"coverage8": list(fixed) if fixed is not None else [cell["vaccine_budget"] / 2] * 8, "screening4": [.25] * 4 if stage == "C" else [0.] * 4, "objective_per_capita": .3}
        return {**opt._identity(source, cell, stage, fixed), "status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0, "numerical_failures": [], "warnings": ["finite_search_does_not_certify_global_optimality"], "policy": policy, "final_strict_scaled_score": .3, "global_optimality_certified": False, "secondary_selection_applied": False}

    def certificate(context, settings, source, cell, stage, fixed=None):
        if cell["budget_index"] != 0:
            return None
        return {**scientific(source, cell, stage, fixed), "certificate_kind": "test_only_analytic_proof", "source_cell_sha256": rounds.payload_sha256(cell)}

    def solve(context, settings, source, cell, neighbors, stage, seed, limits, fixed=None):
        if state.solve_fail:
            raise opt.StageExecutionError({"status": "failed", "message": "retained test failure"})
        state.calls.append(("initial", stage, source["chunk_index"], source["total_index"], cell["budget_index"], seed))
        return {**scientific(source, cell, stage, fixed), "seed": seed, "search_limits": config["search"], "search_neighbor_policies": [[float(v) for v in p] for p in neighbors]}

    def local(context, settings, source, cell, initial, prior, epoch, phase, index, limits, fixed=None):
        state.calls.append((phase, initial["stage"], source["chunk_index"], source["total_index"], cell["budget_index"]))
        value = scientific(source, cell, initial["stage"], fixed, deepcopy((prior[-1] if prior else initial)["policy"]))
        return {**value, "phase": phase, "round_index": index, "initial_search_sha256": rounds.payload_sha256(initial), "prior_round_sha256": [rounds.payload_sha256(r) for r in prior], "frozen_epoch": deepcopy(epoch), "epoch_sha256": rounds.payload_sha256(epoch), "scaled_improvement": 2e-8 if phase == "polish" and (source["total_index"], cell["budget_index"]) == (1, 1) else 0., "expected_distinct_starts": 1, "attempted_distinct_starts": 1}

    def rescue(context, settings, source, cell, initial, prior, epoch, seed, limits, fixed=None):
        value = local(context, settings, source, cell, initial, prior, epoch, "rescue", 0, limits, fixed)
        value["seed"] = seed
        return value

    def audit(context, settings, source, cell, initial, prior, epoch, limits, fixed=None):
        final = prior[-1] if prior else initial
        result = {**scientific(source, cell, initial["stage"], fixed, final["policy"]), "expected_distinct_starts": 2, "attempted_distinct_starts": 2, "starts": [[0.] * 12, [.1] * 12], "trace": [{}, {}], "scaled_gap": 2e-6 if state.audit_fail else 0., "direct_reuse_scaled_gap": 0., "fresh_evaluator": True, "candidate_adopted": False, "allow_initial_only": False, "history_candidates_expected": 4, "history_candidates_replayed": 4, "history_replay": [{}, {}, {}, {}], "initial_search_sha256": rounds.payload_sha256(initial), "round_sha256": [rounds.payload_sha256(r) for r in prior], "search_epoch_sha256": [r["epoch_sha256"] for r in prior], "final_epoch": epoch, "final_epoch_sha256": rounds.payload_sha256(epoch)}
        if state.audit_fail:
            result.update(status="failed", error_count=1, errors=["independent_final_audit_gap_exceeds_hard_gate"])
        return result

    def audit_certificate(context, settings, source, cell, certificate, fixed=None):
        return {**scientific(source, cell, certificate["stage"], fixed, certificate["policy"]), "expected_distinct_starts": 0, "attempted_distinct_starts": 0, "scaled_gap": 0., "direct_reuse_scaled_gap": 0., "fresh_certificate_proof": True, "certificate_kind": certificate["certificate_kind"], "certificate_sha256": rounds.payload_sha256(certificate)}

    def direct(context, settings, source, cell, current, neighbors, stage, fixed):
        gap = state.direct_gap.get((source["total_index"], cell["budget_index"]), 0.)
        return {"current_scaled_score": .3, "neighbors": [{"policy": list(p), "strict_scaled_score": .3 - gap} for p in neighbors], "scaled_gap": gap, "numerical_evaluation_failure_count": 0}

    monkeypatch.setattr(grid.certificates, "try_certificate", certificate)
    monkeypatch.setattr(grid.certificates, "validate_certificate", audit_certificate)
    monkeypatch.setattr(grid.opt, "solve_stage", solve)
    monkeypatch.setattr(grid.rounds, "local_round", local)
    monkeypatch.setattr(grid.rounds, "rescue_round", rescue)
    monkeypatch.setattr(grid.rounds, "audit_final", audit)
    monkeypatch.setattr(grid, "direct_check", direct)
    root, logs = artifacts.artifact_root(run.OUTPUT, allow_exploration=True), artifacts.artifact_root(run.LOG, allow_exploration=True)
    manifest_record = {"path": run.OUTPUT + "/run_manifest.json", "sha256": "a" * 64, "bytes": 1}
    manifest = {"scientific_execution_core": {"mock_core": True}, "code_records": []}
    bundle = {"release": {"scientific_revision_record": {"path": "mock/revision.json", "sha256": "d" * 64, "bytes": 1}}}
    context = run.Run(root, logs, manifest, manifest_record, sources, bundle=bundle)
    return SimpleNamespace(run=context, sources=sources, root=root, logs=logs, state=state, baseline=baseline, original=original)


def test_complete_epoch_uses_previous_grid_and_exact_bounded_rescue(small_grid):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch, rows = grid.read_grid(c.root, record, c.sources, c.run.sha, "B", 0)
    selection = artifacts.read_record(c.root, epoch["rescue_selection"])
    assert selection["selected"] == [[0, 1], [1, 1], [1, 2], [2, 1]]
    assert selection["triggers"] == [[1, 1]]
    assert all(len(row["cells"][0]["rounds"]) == 0 for row in rows)
    assert len(rows[0]["cells"][2]["rounds"]) == 3
    assert len(rows[1]["cells"][1]["rounds"]) == 4
    assert rows[1]["cells"][1]["rounds"][-1]["seed"] == 10 + 300000047 + 1000 + 1
    assert c.baseline == c.original
    audit_record = grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, record)
    audit, _ = grid.read_audit(c.root, audit_record, record, c.sources, c.run.sha, "B", 0)
    assert audit["summary"]["coverage_count"] == 9
    assert audit["summary"]["analytical_coverage_count"] == 3
    assert audit["summary"]["expected_starts"] == audit["summary"]["attempted_starts"] == 12
    assert audit["full_grid_acceptance"] is False


def test_resume_finished_epochs_does_not_duplicate_science(small_grid):
    c = small_grid
    first = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    before = list(c.state.calls)
    second = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    assert first == second and c.state.calls == before


def test_C_requires_and_preserves_exact_target_B(small_grid):
    c = small_grid
    with pytest.raises(ValueError, match="authenticated"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "C", 0)
    B_record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    B_epoch, B_rows = grid.read_grid(c.root, B_record, c.sources, c.run.sha, "B", 0)
    fixed = [[cell["policy"]["coverage8"] for cell in row["cells"]] for row in B_rows]
    pins = [{**entry, "source_row_sha256": c.sources.row_digests[c.sources.rows[(0, entry["initial_index"])]["row_id"]]} for entry in B_epoch["rows"]]
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "C", 0, fixed_rows=fixed, freeze_sha="b" * 64, frozen_B_rows=pins)
    _, rows = grid.read_grid(c.root, record, c.sources, c.run.sha, "C", 0, fixed_rows=fixed, freeze_sha="b" * 64)
    assert all(cell["policy"]["coverage8"] == fixed[i][b] for i, row in enumerate(rows) for b, cell in enumerate(row["cells"]))
    wrong = deepcopy(fixed)
    wrong[0][1][0] += 1e-15
    with pytest.raises(ValueError, match="fixed target B"):
        grid.read_grid(c.root, record, c.sources, c.run.sha, "C", 0, fixed_rows=wrong, freeze_sha="b" * 64)


@pytest.mark.parametrize("damage", ["row_bytes", "missing_row", "foreign_manifest", "partial_checkpoint", "B_downstream"])
def test_untrusted_or_partial_epochs_cannot_be_neighbors(small_grid, damage):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch = artifacts.read_record(c.root, record)
    if damage == "row_bytes":
        path = configuration.ROOT / epoch["rows"][0]["record"]["path"]
        path.write_bytes(path.read_bytes() + b"bad")
    elif damage == "missing_row":
        epoch["rows"].pop()
        epoch["row_records_sha256"] = artifacts.json_sha256(epoch["rows"])
        record = artifacts.publish_json(c.root, "bad.json", epoch)
    elif damage == "foreign_manifest":
        epoch["binding"]["manifest_sha256"] = "c" * 64
        record = artifacts.publish_json(c.root, "bad.json", epoch)
    elif damage == "partial_checkpoint":
        record, _ = grid.record_at(c.root, "B/chunk_00/epoch_04/checkpoint_000.json")
    else:
        row = artifacts.read_record(c.root, epoch["rows"][0]["record"])
        row["cells"][0]["policy"]["screening4"][0] = .1
        epoch["rows"][0]["record"] = artifacts.publish_json(c.root, "bad_row.json.gz", row)
        epoch["row_records_sha256"] = artifacts.json_sha256(epoch["rows"])
        record = artifacts.publish_json(c.root, "bad.json", epoch)
    with pytest.raises(ValueError):
        grid.read_grid(c.root, record, c.sources, c.run.sha, "B", 0)


def test_failed_final_audit_preserves_diagnostics_but_publishes_no_gate(small_grid):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    c.state.audit_fail = True
    with pytest.raises(ValueError, match="hard gate"):
        grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, record)
    assert (c.root / "B/chunk_00/audit/row_000.json.gz").exists()
    assert not (c.root / "B/chunk_00/audit/audit.json").exists()


def test_rescue_trigger_uses_strict_greater_and_no_recursive_expansion(small_grid):
    c = small_grid
    c.state.direct_gap[(0, 2)] = 1e-6  # Exactly the gate is not a trigger.
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch = artifacts.read_record(c.root, record)
    selected = artifacts.read_record(c.root, epoch["rescue_selection"])
    assert [0, 2] not in selected["selected"]
    assert [2, 2] not in selected["selected"]


def test_all_B_barrier_prevents_any_C_before_last_independent_audit(small_grid, monkeypatch):
    c = small_grid
    run.preflight(c.run)
    run.compute(c.run, "B", 0, 1)
    with pytest.raises(FileNotFoundError):
        run.freeze_all_B(c.run)
    with pytest.raises(FileNotFoundError):
        run.compute(c.run, "C", 0, 1)
    assert not (c.root / "C").exists()


def test_failed_compute_retains_trace_and_refuses_automatic_retry(small_grid):
    c = small_grid
    c.state.solve_fail = True
    with pytest.raises(ValueError, match="diagnostic retained"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    _, failed = grid.record_at(c.root, "B/chunk_00/epoch_00/failed_row_000.json.gz")
    assert failed["completed_cells"][0]["kind"] == "analytical"
    assert failed["diagnostic"]["message"] == "retained test failure"
    c.state.solve_fail = False
    with pytest.raises(ValueError, match="no automatic scientific retry"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    assert c.state.calls == []


def test_finished_audit_reuses_exact_result_without_new_optimization(small_grid):
    c = small_grid
    epoch = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    first = grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, epoch)
    c.state.audit_fail = True
    second = grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, epoch)
    assert second == first


def test_B_rejects_any_downstream_freeze_argument(small_grid):
    c = small_grid
    with pytest.raises(ValueError, match="downstream"):
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, fixed_rows=[], freeze_sha=None)


def test_epoch_cycle_is_rejected_before_recursive_read(small_grid):
    c = small_grid
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0)
    epoch = artifacts.read_record(c.root, record)
    epoch["previous_epoch"] = record
    for entry in epoch["rows"]:
        row = artifacts.read_record(c.root, entry["record"])
        row["previous_epoch"] = record
        entry["record"] = artifacts.publish_json(c.root, f"cycle_row_{row['initial_index']}.json.gz", row)
    epoch["row_records_sha256"] = artifacts.json_sha256(epoch["rows"])
    bad = artifacts.publish_json(c.root, "cycle.json", epoch)
    with pytest.raises(ValueError, match="cycles"):
        grid.read_grid(c.root, bad, c.sources, c.run.sha, "B", 0)


def test_hard_worker_failure_drains_only_started_bounded_batch(monkeypatch):
    submitted, finished = [], []
    class Future:
        def __init__(self, i): self.i = i
        def result(self):
            finished.append(self.i)
            if self.i == 0:
                raise RuntimeError("worker process unavailable")
            return {"initial_index": self.i, "kind": "valid_test_row"}
    class Pool:
        def __init__(self, max_workers): assert max_workers == 2
        def __enter__(self): return self
        def __exit__(self, *args): return False
        def submit(self, function, task):
            submitted.append(task[0]["total_index"])
            return Future(task[0]["total_index"])
    monkeypatch.setattr(grid, "ProcessPoolExecutor", Pool)
    tasks = [({"total_index": i}, None, None, None, {"stage": "B"}) for i in range(5)]
    batches = grid._row_batches(grid._compute_row, tasks, 2)
    results = next(batches)
    batches.close()  # Parent stops after persisting this failed batch.
    assert submitted == finished == [0, 1]
    assert results[0]["kind"] == "failed_compute_row"
    assert results[0]["diagnostic"]["worker_cpu_seconds"] is None
    assert results[1] == {"initial_index": 1, "kind": "valid_test_row"}
