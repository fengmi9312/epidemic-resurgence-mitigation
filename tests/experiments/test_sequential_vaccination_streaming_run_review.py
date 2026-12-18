"""Independent Option A consumer counterexamples; all records are tiny mocks.

No optimizer, terminal evaluator, source loading, scheduler or formal writes.
The full structural-freeze validator already has dedicated fixed-grid tests;
these cases isolate the subsequent actual-header/row and lifetime contracts.
"""
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
import gc
import weakref

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import artifacts, optimization as opt, run as workflow


def pin(name):
    return {"path": name, "sha256": artifacts.json_sha256(name), "bytes": 1}


class Graph(dict):
    """Weak-referenceable graph for a consumer lifetime check."""


@pytest.fixture
def freeze_fixture(monkeypatch, tmp_path):
    # Keep all36 headers while shrinking only the mocked rows and budgets.
    monkeypatch.setattr(workflow.grid, "SIDE", 2)
    chunks = []
    epoch_headers, audit_headers, actual_rows, gates = {}, {}, {}, []
    source_rows, source_hashes = {}, {}
    for chunk in range(workflow.CHUNKS):
        epoch, audit, gate = pin(f"epoch/{chunk}"), pin(f"audit/{chunk}"), pin(f"gate/{chunk}")
        gates.append(gate)
        rows, scientific_rows = [], []
        for i in range(2):
            cells, actual_cells = [], []
            name = f"source/{chunk}/{i}"
            source_rows[(chunk, i)], source_hashes[name] = {"row_id": name}, artifacts.json_sha256(name)
            for b in range(2):
                coverage = [0., .01 * (1 + chunk), .1, .2, .3, .4, .5, .6]
                kind = "numerical" if b else "analytical"
                cells.append({"budget_index": b, "coverage8": coverage, "coverage_sha256": opt.array_sha256(coverage), "audit_kind": kind})
                actual_cells.append({"kind": kind, "policy": {"coverage8": list(coverage)}})
            rows.append({"initial_index": i, "record": pin(f"row/{chunk}/{i}"), "cells": cells})
            scientific_rows.append({"initial_index": i, "cells": actual_cells})
        summary = {"chunk": chunk, "coverage": 4}
        chunks.append({"chunk_index": chunk, "epoch_record": epoch, "audit_record": audit, "audit": summary, "rows": rows})
        epoch_headers[chunk] = {"rows": [{"initial_index": i, "record": r["record"]} for i, r in enumerate(rows)]}
        audit_headers[chunk] = {"summary": deepcopy(summary)}
        actual_rows[chunk] = scientific_rows
    inventory = {"chunks": chunks}
    decoded = []
    reads = []
    freeze, freeze_gate = pin("freeze"), pin("freeze-gate")
    sources = SimpleNamespace(rows=source_rows, row_digests=source_hashes, identity={"all36": True})
    manifest = {"scientific_execution_core": {"scope": "mock"}, "code_records": [], "release_record": pin("release")}
    bundle = {"resources": {}, "release": {"scientific_revision_record": pin("revision")}}
    job = workflow.Run(tmp_path, tmp_path, manifest, pin("manifest"), sources, bundle=bundle)

    def read(root, record):
        assert record == freeze
        graph = Graph(deepcopy(inventory))
        decoded.append(weakref.ref(graph))
        return graph

    def audit_reader(root, record, epoch, src, manifest_sha, stage, chunk):
        assert record == chunks[chunk]["audit_record"] and epoch == chunks[chunk]["epoch_record"]
        assert stage == "B"
        reads.append(chunk)
        return deepcopy(audit_headers[chunk]), iter(deepcopy(actual_rows[chunk]))

    monkeypatch.setattr(workflow.artifacts, "read_record", read)
    monkeypatch.setattr(workflow.artifacts, "validate_B_freeze_inventory", lambda value, sha: value)
    monkeypatch.setattr(workflow, "_B_chain", lambda run, k: (gates[k], chunks[k]["epoch_record"], chunks[k]["audit_record"]))
    monkeypatch.setattr(workflow.grid, "_epoch_header", lambda root, rec, sha, stage, k, freeze_sha: deepcopy(epoch_headers[k]))
    monkeypatch.setattr(workflow.grid, "audit_header", lambda root, rec, ep_rec, epoch, fs: deepcopy(audit_headers[int(rec["path"].split("/")[-1])]))
    monkeypatch.setattr(workflow.grid, "read_audit", audit_reader)
    return SimpleNamespace(job=job, freeze=freeze, freeze_gate=freeze_gate, inventory=inventory, gates=gates, epochs=epoch_headers, audits=audit_headers, rows=actual_rows, decoded=decoded, reads=reads)


def authenticate(fixture, scopes=(3,), **kwargs):
    return workflow._authenticate_freeze(fixture.job, fixture.freeze, fixture.freeze_gate, scopes, **kwargs)


def test_full36_headers_but_only_target_scientific_rows_and_no_retained_graph(freeze_fixture):
    f = freeze_fixture
    handle, gates = authenticate(f)
    gc.collect()
    assert gates == f.gates and f.reads == [3]
    assert len(f.decoded) == 1 and f.decoded[0]() is None
    assert set(handle.coverage) == set(handle.numerical) == set(handle.chunks) == {3}
    assert handle.coverage[3].dtype == np.dtype("<f8") and not handle.coverage[3].flags.writeable
    assert not handle.numerical[3].flags.writeable
    with pytest.raises(ValueError):
        handle.coverage[3].setflags(write=True)
    with pytest.raises(ValueError):
        handle.numerical[3].setflags(write=True)
    assert handle.numerical[3].tolist() == [[False, True], [False, True]]
    assert handle.key["B_audit_gates_sha256"] == artifacts.json_sha256(f.gates)
    assert handle.key["numerical_core_sha256"] == artifacts.json_sha256(f.job.manifest["scientific_execution_core"])
    assert handle.key["orchestration_revision_sha256"] == pin("revision")["sha256"]
    assert handle.key["code_inventory_sha256"] == artifacts.json_sha256(f.job.manifest["code_records"])


@pytest.mark.parametrize("damage", ["summary", "ledger", "epoch", "audit"])
def test_unselected_chunk_header_or_ledger_change_is_rejected(freeze_fixture, damage):
    f = freeze_fixture
    if damage == "summary": f.audits[35]["summary"]["coverage"] = 3
    if damage == "ledger": f.epochs[35]["rows"][0]["record"] = pin("swapped")
    if damage in ("epoch", "audit"):
        selected = f.inventory["chunks"][35]
        # _B_chain captures this same chunk: give it an independent original.
        old = selected[damage + "_record"]
        original_chain = workflow._B_chain
        def chain(job, k):
            values = list(original_chain(job, k))
            if k == 35: values[1 if damage == "epoch" else 2] = old
            return tuple(values)
        selected[damage + "_record"] = pin("foreign-" + damage)
        patch = pytest.MonkeyPatch()
        patch.setattr(workflow, "_B_chain", chain)
        try:
            with pytest.raises(ValueError, match="accepted B"):
                authenticate(f)
        finally:
            patch.undo()
        return
    with pytest.raises(ValueError, match="summary|ledger"):
        authenticate(f)


@pytest.mark.parametrize("damage", ["signed_zero", "one_ulp", "branch"])
def test_target_actual_B_bytes_and_branch_are_independently_rechecked(freeze_fixture, damage):
    f = freeze_fixture
    cell = f.rows[3][1]["cells"][1]
    if damage == "signed_zero": cell["policy"]["coverage8"][0] = -0.
    if damage == "one_ulp": cell["policy"]["coverage8"][2] = np.nextafter(.1, 1.).item()
    if damage == "branch": cell["kind"] = "analytical"
    with pytest.raises(ValueError, match="bytes|branch"):
        authenticate(f)


def test_existing_freeze_verification_authenticates_all_rows_once(freeze_fixture):
    f = freeze_fixture
    handle, gates = authenticate(f, (), compare_all_rows=True)
    assert f.reads == list(range(36)) and len(f.decoded) == 1
    assert handle.coverage == handle.numerical == handle.chunks == {}
    assert gates == f.gates


@pytest.mark.parametrize("damage", ["missing_gate", "wrong_count", "wrong_rows", "changed_gate"])
def test_frozen_scope_requires_all_B_gates_before_dispatch(freeze_fixture, monkeypatch, damage):
    f = freeze_fixture
    gate = {"prerequisites": deepcopy(f.gates), "result": {"cell_count": 144, "row_count": 72, "freeze_record": f.freeze}}
    if damage == "missing_gate": gate["prerequisites"].pop()
    if damage == "wrong_count": gate["result"]["cell_count"] -= 1
    if damage == "wrong_rows": gate["result"]["row_count"] -= 1
    monkeypatch.setattr(workflow, "_read_gate", lambda run, stage, k=None: (f.freeze_gate, gate) if stage == "freeze_all_B" else (f.gates[k], {}))
    monkeypatch.setattr(workflow, "_resource_admission", lambda *args: None)
    monkeypatch.setattr(workflow, "_released_memory", lambda *args: None)
    if damage == "changed_gate":
        original = workflow._B_chain
        monkeypatch.setattr(workflow, "_B_chain", lambda run, k: ((pin("changed") if k == 0 else original(run, k)[0]), *original(run, k)[1:]))
    with pytest.raises(ValueError, match="barrier|gates changed"):
        workflow._frozen_scope(f.job, (3,), "C_compute")


def test_post_release_observation_is_after_full_graph_lifetime(freeze_fixture, monkeypatch):
    f = freeze_fixture
    gate = {"prerequisites": f.gates, "result": {"cell_count": 144, "row_count": 72, "freeze_record": f.freeze}}
    monkeypatch.setattr(workflow, "_read_gate", lambda run, stage, k=None: (f.freeze_gate, gate) if stage == "freeze_all_B" else (f.gates[k], {}))
    events = []
    monkeypatch.setattr(workflow, "_resource_admission", lambda *args: events.append("before"))
    def released(*args):
        gc.collect()
        assert len(f.decoded) == 1 and f.decoded[0]() is None
        events.append("after")
    monkeypatch.setattr(workflow, "_released_memory", released)
    workflow._frozen_scope(f.job, (3,), "C_compute")
    assert events == ["before", "after"]


@pytest.mark.parametrize("change", [{"sampled_process_rss_bytes": 101}, {"available_physical_bytes": 79}])
def test_parent_freeze_admission_rejects_observed_overcommit(freeze_fixture, monkeypatch, change):
    f = freeze_fixture
    limits = {"parent_freeze_peak_bytes": 100, "margin_bytes": 10, "job_memory_bytes": 200, "disk_bytes": 10}
    state = {"sampled_process_rss_bytes": 30, "available_physical_bytes": 100, **change}
    monkeypatch.setattr(workflow.rt, "resource_ceiling", lambda *args: limits)
    monkeypatch.setattr(workflow, "_memory_state", lambda: state)
    monkeypatch.setattr(workflow.shutil, "disk_usage", lambda p: SimpleNamespace(free=100))
    with pytest.raises(ValueError, match="envelope"):
        workflow._resource_admission(f.job, "C_compute")


def test_parent_freeze_admission_rejects_unavailable_observations(freeze_fixture, monkeypatch):
    monkeypatch.setattr(workflow.rt, "resource_ceiling", lambda *args: {})
    def unknown(): raise ValueError("OS memory observation unavailable")
    monkeypatch.setattr(workflow, "_memory_state", unknown)
    with pytest.raises(ValueError, match="unavailable"):
        workflow._resource_admission(freeze_fixture.job, "C_compute")


def test_allocator_retained_RSS_cannot_be_hidden_by_deleting_python_objects(freeze_fixture, monkeypatch):
    f = freeze_fixture
    f.job.bundle["resources"]["C_compute"] = {"workers": 2}
    monkeypatch.setattr(workflow.rt, "resource_ceiling", lambda *args: {"worker_peak_bytes": 40, "margin_bytes": 10, "parent_residual_bytes": 50, "job_memory_bytes": 200})
    monkeypatch.setattr(workflow, "_memory_state", lambda: {"sampled_process_rss_bytes": 51, "available_physical_bytes": 1000})
    with pytest.raises(ValueError, match="allocator-retained"):
        workflow._released_memory(f.job, "C_compute")


def test_execute_stage_authenticates_actual_runtime_before_any_scientific_dispatch(freeze_fixture, monkeypatch):
    events = []
    def reject(*args):
        events.append("scheduler_identity")
        raise ValueError("wrong actual allocation")
    monkeypatch.setattr(workflow.rt, "enter_stage", reject)
    monkeypatch.setattr(workflow, "_execute_admitted_stage", lambda *args: events.append("science"))
    with pytest.raises(ValueError, match="actual allocation"):
        workflow.execute_stage(freeze_fixture.job, "C_compute", 3)
    assert events == ["scheduler_identity"]


def test_admitted_stage_failure_preserves_identity_and_unknown_worker_cost(freeze_fixture, monkeypatch):
    f = freeze_fixture
    identity = {"stage_claim_record": pin(workflow.LOG + "/submissions/mock/stage_claims/C_compute_3.json"), "runtime_identity": {"actual": "mock-physical-job"}}
    monkeypatch.setattr(workflow.rt, "enter_stage", lambda *args: identity)
    def fail(run, stage, chunk):
        assert run.stage_claim_record == identity["stage_claim_record"]
        assert run.runtime_identity == identity["runtime_identity"]
        raise ValueError("saved failure")
    monkeypatch.setattr(workflow, "_execute_admitted_stage", fail)
    saved = []
    monkeypatch.setattr(workflow.artifacts, "publish_json", lambda root, path, value: saved.append((path, value)))
    with pytest.raises(ValueError, match="saved failure"):
        workflow.execute_stage(f.job, "C_compute", 3)
    assert len(saved) == 1 and saved[0][0].endswith("C_compute_3_failure.json")
    value = saved[0][1]
    assert value["runtime_identity"] == identity["runtime_identity"]
    assert value["parent_wall_seconds"] >= 0 and value["parent_cpu_seconds"] >= 0
    assert value["worker_cpu_included"] is False and value["unknown_worker_cost_is_zero"] is False
    assert value["automatic_retry_permitted"] is False


@pytest.mark.parametrize("damage", ["sha", "order", "row_id"])
def test_preflight_consumes_the_complete_source_ledger_hash(freeze_fixture, monkeypatch, damage):
    f = freeze_fixture
    inventory = [{"chunk_index": k, "initial_index": i, "row_id": f.job.sources.rows[(k, i)]["row_id"], "sha256": f.job.sources.row_digests[f.job.sources.rows[(k, i)]["row_id"]]} for k in range(36) for i in range(2)]
    if damage == "sha": inventory[-1]["sha256"] = "f" * 64
    if damage == "order": inventory[-1], inventory[-2] = inventory[-2], inventory[-1]
    if damage == "row_id": inventory[-1]["row_id"] = "another-source"
    gate = {"result": {"row_count": 72, "cell_count": 144, "full_source_rows_hash_verified": True, "source_identity_sha256": artifacts.json_sha256(f.job.sources.identity), "row_inventory_sha256": artifacts.json_sha256(inventory)}}
    monkeypatch.setattr(workflow, "_read_gate", lambda *args: (pin("preflight"), gate))
    with pytest.raises(ValueError):
        workflow._preflight(f.job)


@pytest.mark.parametrize("stage", ["preflight", "B_compute", "B_audit"])
def test_non_freeze_stages_check_live_parent_worker_headroom_before_dispatch(freeze_fixture, monkeypatch, stage):
    f = freeze_fixture
    f.job.bundle["resources"][stage] = {"workers": 2}
    events = []
    monkeypatch.setattr(workflow, "_resource_admission", lambda run, stage, **kw: events.append(kw["operation"]))
    monkeypatch.setattr(workflow, "_released_memory", lambda run, stage, **kw: events.append(kw["operation"]))
    monkeypatch.setattr(workflow, "verify_code", lambda *args: None)
    def dispatched(*args): events.append("dispatched"); return {"ok": True}
    monkeypatch.setattr(workflow, "preflight", dispatched)
    monkeypatch.setattr(workflow, "compute", dispatched)
    monkeypatch.setattr(workflow, "audit", dispatched)
    assert workflow._execute_admitted_stage(f.job, stage, None if stage == "preflight" else 3) == {"ok": True}
    assert events == ["before_stage_parent_work", "before_stage_worker_dispatch", "dispatched"]


@pytest.mark.parametrize("damage", ["branch", "signed_zero", "none"])
def test_aggregate_compares_compact_B_kind_and_byte_inventory(freeze_fixture, monkeypatch, damage):
    f = freeze_fixture
    handle, _ = authenticate(f)
    preflight, compute = pin("preflight"), pin("C-compute")
    c_audit, b_audit = pin("C-audit-payload"), pin("B-audit-payload")
    def gate(run, stage, chunk=None):
        if stage == "C_compute": return compute, {"prerequisites": [preflight, f.freeze_gate], "result": {"B_freeze_sha256": f.freeze["sha256"], "epoch_record": pin("C-epoch")}}
        if stage == "C_audit": return pin("C-gate"), {"prerequisites": [compute], "result": {"B_freeze_sha256": f.freeze["sha256"], "audit_record": c_audit}}
        if stage == "B_compute": return pin("B-compute"), {"result": {"epoch_record": pin("B-epoch")}}
        if stage == "B_audit": return pin("B-audit"), {"result": {"audit_record": b_audit}}
        raise AssertionError(stage)
    policies = np.concatenate((handle.coverage[3].copy(), np.zeros((2, 2, 4))), axis=2)
    numerical = handle.numerical[3].copy()
    if damage == "branch": numerical[0, 0] = True
    if damage == "signed_zero": policies[0, 0, 0] = -0.
    b_rows = SimpleNamespace(policy_index=policies, numerical_mask=numerical)
    monkeypatch.setattr(workflow, "_read_gate", gate)
    monkeypatch.setattr(workflow, "_preflight", lambda run: preflight)
    monkeypatch.setattr(workflow.grid, "read_audit", lambda *args, **kwargs: ({"warning_counts": {"C-kept": 2}}, "Crows"))
    monkeypatch.setattr(workflow.grid, "read_grid", lambda *args, **kwargs: ({}, b_rows))
    monkeypatch.setattr(workflow.artifacts, "read_record", lambda root, record: {"warning_counts": {"B-kept": 1}})
    if damage == "none":
        result = workflow._final_chunk(f.job, 3, handle)
        assert result[-1] == {"B|B-kept": 1, "C|C-kept": 2}
    else:
        with pytest.raises(ValueError, match="bytes or branches"):
            workflow._final_chunk(f.job, 3, handle)
