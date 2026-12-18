"""B-only sampled barriers and counterexamples; no optimizer/subprocess runs."""
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_B_rounds as b
from experiments.sequential_vaccination_transition import artifacts, configuration


def test_real_saved_initial_inventory_is_read_only_and_preserves_seed(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("no numerical/model evaluation in this metadata check")
    monkeypatch.setattr(b.opt, "solve_stage", forbidden)
    monkeypatch.setattr(b, "source_context", forbidden)
    old, cases, code = b.prerequisite_inputs()
    assert len(cases) == 29
    assert sum(c["kind"] == "numerical" for c in cases) == 14
    assert sum(c["kind"] == "analytical" for c in cases) == 15
    for case in cases:
        raw = b.read_pin(case["initial_record"])
        initial = b.scientific_initial(case)
        assert raw["calibration"] and "calibration" not in initial
        assert {k: v for k, v in raw.items() if k != "calibration"} == initial
        assert b.read_pin(case["initial_record"]) == raw
        if case["kind"] == "numerical":
            assert initial["seed"] == 20261102 + case["chunk_index"] * 1000000 + case["initial_index"] * 1000 + case["budget_index"] + 100000019
        assert case["rescue_seed"] == 20261102 + 300000047 + case["chunk_index"] * 1000000 + case["initial_index"] * 1000 + case["budget_index"]


def policy(x=0.):
    return {"coverage8": [x] * 8, "screening4": [0.] * 4}


def accepted(case):
    return {"stage": "B", "source_coordinates": {"row_id": case["row_id"], "chunk_index": case["chunk_index"], "initial_index": case["initial_index"], "budget_index": case["budget_index"]}, "source_sha256": "a" * 64, "fixed_coverage_sha256": None, "vaccine_budget": case["budget_index"] / 100, "status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0, "numerical_failures": [], "policy": policy(), "warnings": ["finite_search"], "cpu_seconds": .1, "wall_seconds": .2}


@pytest.fixture
def sample(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    root.mkdir()
    monkeypatch.setattr(configuration, "ROOT", root)
    monkeypatch.setattr(b, "ROOT", root)
    owner = root / b.OWNER / "B_test_new"
    seeds = root / b.OWNER / "calibration_inputs"
    cases = []
    for budget, kind in [(0, "analytical"), (1, "numerical"), (2, "analytical")]:
        case = {"name": f"K31_I095_B{budget:03d}", "chunk_index": 31, "initial_index": 95, "budget_index": budget, "row_id": "row95", "kind": kind, "source_binding": {"loaded_row_sha256": {"row94": "c" * 64, "row95": "d" * 64, "row96": "e" * 64}}, "source_sha256": "a" * 64, "rescue_seed": 1 + 300000047 + 31000000 + 95000 + budget}
        value = accepted(case)
        value["seed"] = 1 + 31000000 + 95000 + budget + 100000019
        if kind == "analytical": value["certificate_kind"] = "mock_zero_or_lower_bound"
        raw = {**value, "calibration": {"retained": True}}
        case["initial_record"] = artifacts.publish_json(seeds, case["name"] + ".json", raw)
        case["initial_audit_record"] = case["initial_record"]
        case["scientific_payload_sha256"] = b.rounds.payload_sha256(value)
        case["initial_coverage_sha256"] = b.opt.array_sha256(value["policy"]["coverage8"])
        cases.append(case)
    runner = root / b.SELF
    runner.parent.mkdir(parents=True)
    runner.write_text("# mock code pin only\n", encoding="utf-8")
    old = {"config": "mock.json", "search_limits": {}, "source_identity": {"mock": True}, "code_records": []}
    monkeypatch.setattr(b, "prerequisite_inputs", lambda: (old, deepcopy(cases), []))
    monkeypatch.setattr(b, "verify_manifest", lambda manifest: None)
    state = SimpleNamespace(trigger=False, fail_phase=None, fail_case=None, calls=[])

    def fake_dispatch(out, manifest_record, case, phase, epoch, history, selection, timeout, deadline):
        state.calls.append((case["name"], phase))
        task = {"manifest": manifest_record, "case_name": case["name"], "phase": phase, "epoch": epoch, "history": deepcopy(history), "selection": selection}
        task_record = artifacts.publish_json(out, case["name"] + "/" + phase + ".task.json", task)
        initial = b.scientific_initial(case)
        value = deepcopy(initial)
        prior = [b.read_pin(r)["numerical"] for r in history]
        view, donors = b.target_view(b.read_pin(epoch), epoch, point_for(case)) if epoch else (None, [])
        if phase == "certificate_audit":
            value.update(certificate_sha256=case["scientific_payload_sha256"], expected_distinct_starts=0, attempted_distinct_starts=0, scaled_gap=0., direct_reuse_scaled_gap=0.)
        elif phase in b.LOCAL_PHASES or phase == "rescue_0":
            name, index = phase.rsplit("_", 1)
            value.update(phase=name, round_index=int(index), sequence_index=len(prior), initial_search_sha256=case["scientific_payload_sha256"], prior_round_sha256=[b.rounds.payload_sha256(x) for x in prior], frozen_epoch=view, epoch_sha256=b.rounds.payload_sha256(view), scaled_improvement=0.)
            if phase == "rescue_0": value["seed"] = case["rescue_seed"]
        elif phase == "direct":
            value.update(scaled_gap=2e-6 if state.trigger else 0., epoch_sha256=epoch["sha256"], round_sha256=[b.rounds.payload_sha256(b.read_pin(r)["numerical"]) for r in history])
        else:
            value.pop("policy")  # Real numerical audit_final has no policy field.
            value.update(initial_search_sha256=case["scientific_payload_sha256"], round_sha256=[b.rounds.payload_sha256(x) for x in prior], final_epoch=view, final_epoch_sha256=b.rounds.payload_sha256(view), search_epoch_sha256=[x["epoch_sha256"] for x in prior], expected_distinct_starts=2, attempted_distinct_starts=2, scaled_gap=0., direct_reuse_scaled_gap=0.)
        failed = phase == state.fail_phase and (state.fail_case is None or state.fail_case == case["name"])
        if failed: value.update(status="failed", error_count=1, errors=["mock failure"])
        saved = {"manifest_sha256": manifest_record["sha256"], "task_sha256": task_record["sha256"], "case_name": case["name"], "phase": phase, "initial_record": case["initial_record"], "scientific_payload_sha256": case["scientific_payload_sha256"], "source_binding": case["source_binding"], "epoch_view": view, "donors": donors, "numerical": value, "worker_before_output_timing": {"cpu_seconds": .4, "wall_seconds": .5}, "preparation_timing": {"cpu_seconds": .3, "wall_seconds": .3}}
        record = artifacts.publish_json(out, case["name"] + "/" + phase + ".json", saved)
        return {"case_name": case["name"], "phase": phase, "status": "failed" if failed else "completed", "exit_code": 1 if failed else 0, "record": record}

    monkeypatch.setattr(b, "dispatch", fake_dispatch)
    return SimpleNamespace(root=root, owner=owner, cases=cases, state=state, initial=seeds)


def test_sampled_B_barriers_analytical_bypass_and_policyless_final_audit(sample):
    result = b.run(sample.owner, {}, workers=2)
    assert result["status"] == "valid_with_warnings"
    assert result["nominal_phase_count"] == 7 and not result["unattempted_nominal_phases"]
    assert not result["initial_search_recomputed"] and not result["C_executed"] and not result["production_ready"]
    assert [p for _, p in sample.state.calls].count("certificate_audit") == 2
    assert all(phase == "certificate_audit" for name, phase in sample.state.calls if not name.endswith("001"))
    assert len(result["changed_B_coverage"]) == 3 and not any(c["coverage_bytes_changed"] for c in result["changed_B_coverage"])
    assert len(result["epochs"]) == 5
    assert all(len(b.read_pin(pin)["cases"]) == 3 for pin in result["epochs"])
    with pytest.raises(FileExistsError): b.run(sample.owner, {}, workers=1)


def test_missing_one_hop_initial_blocks_without_clipping_or_new_search(sample):
    sample.state.trigger = True
    result = b.run(sample.owner, {})
    assert result["status"] == "blocked_scope"
    selection = b.read_pin(result["rescue_selection"])
    assert selection["selected"] == ["K31_I095_B001"]
    assert [x["coordinate"] for x in selection["unavailable_dependencies"]] == [[31, 94, 1], [31, 96, 1]]
    assert not any(p in ("rescue_0", "audit_final") for _, p in sample.state.calls)
    assert result["changed_B_coverage"] == []
    assert result["unattempted_nominal_phases"] == [{"case_name": "K31_I095_B001", "phase": "audit_final", "reason": result["failure"]}]


def test_failure_stops_next_phase_and_preserves_complete_failed_receipt(sample):
    sample.state.fail_phase = "propagation_1"
    result = b.run(sample.owner, {})
    assert result["status"] == "failed"
    assert not any(p in ("polish_0", "direct", "audit_final") for _, p in sample.state.calls)
    detail = next(d for d in result["phase_details"] if d["phase"] == "propagation_1")
    assert detail["worker_cpu_seconds"] == .4 and "phase" in detail["records"]
    assert b.read_pin(detail["records"]["phase"])["numerical"]["errors"] == ["mock failure"]


def test_active_batch_drains_but_does_not_dispatch_more_after_failure(sample):
    sample.state.fail_phase = "certificate_audit"
    sample.state.fail_case = "K31_I095_B000"
    result = b.run(sample.owner, {}, workers=2)
    assert result["status"] == "failed"
    assert set(sample.state.calls) == {("K31_I095_B000", "certificate_audit"), ("K31_I095_B002", "certificate_audit")}
    assert len(result["phase_details"]) == 2


def test_submit_failure_drains_already_started_work(sample, monkeypatch):
    class BrokenSecondSubmission:
        def __init__(self, max_workers):
            assert max_workers == 2
            self.count = 0
        def __enter__(self): return self
        def __exit__(self, *args): return False
        def submit(self, function, *args):
            self.count += 1
            if self.count == 2:
                raise RuntimeError("mock submit failure")
            return SimpleNamespace(result=lambda: function(*args))
    monkeypatch.setattr(b, "ThreadPoolExecutor", BrokenSecondSubmission)
    result = b.run(sample.owner, {}, workers=2)
    assert result["status"] == "failed"
    assert sample.state.calls == [("K31_I095_B000", "certificate_audit")]
    assert len(result["phase_details"]) == 2
    assert "phase" in result["phase_details"][0]["records"]
    assert result["phase_details"][1]["worker_cpu_seconds"] is None
    assert "dispatch_failure" in result["phase_details"][1]["records"]


@pytest.mark.parametrize("workers,phase,total", [(3, 1200, 5400), (True, 1200, 5400), (1, 1201, 5400), (2, 1200, 5401), (1, float('nan'), 10), (1, 20, float('inf'))])
def test_explicit_bounds_fail_closed(workers, phase, total):
    with pytest.raises(ValueError): b.limits(workers, phase, total)


def point_for(case):
    k, i, budget = b.coordinate(case)
    def source(ii): return {"chunk_index": k, "total_index": ii, "row_id": f"row{ii}"}
    point = {"source": source(i), "cell": {"budget_index": budget}, "binding": case["source_binding"], "neighbors": []}
    for _, ii, bb in b.orthogonal((k, i, budget)):
        point["neighbors"].append({"source": source(ii), "cell": {"budget_index": bb, "vaccine_only": policy(), "sequential": {"coverage8": [0.] * 8, "screening4": [.1] * 4}}})
    return point


def test_target_view_uses_same_chunk_sampled_analytical_and_raw_v2_only(sample):
    result = b.run(sample.owner, {})
    epoch = b.read_pin(result["epochs"][0])
    point = point_for(sample.cases[1])
    view, donors = b.target_view(epoch, result["epochs"][0], point)
    assert len(view["neighbors"]) == 4
    assert [d["kind"] for d in donors].count("sampled_epoch") == 2
    assert all(not any(n["policy"][8:]) for n in view["neighbors"])
    assert {tuple(d["coordinate"]) for d in donors} == set(b.orthogonal((31, 95, 1)))


@pytest.mark.parametrize("damage", ["npi", "missing", "duplicate", "cross_chunk", "nonfinite"])
def test_external_neighbors_reject_raw_policy_and_coordinate_damage(sample, damage):
    result = b.run(sample.owner, {})
    epoch = b.read_pin(result["epochs"][0]); point = point_for(sample.cases[1])
    if damage == "npi": point["neighbors"][0]["cell"]["vaccine_only"]["screening4"][0] = .1
    if damage == "nonfinite": point["neighbors"][0]["cell"]["vaccine_only"]["coverage8"][0] = float('nan')
    if damage == "missing": point["neighbors"].pop()
    if damage == "duplicate": point["neighbors"][-1] = deepcopy(point["neighbors"][0])
    if damage == "cross_chunk": point["neighbors"][0]["source"]["chunk_index"] = 30
    with pytest.raises(ValueError): b.target_view(epoch, result["epochs"][0], point)


def test_epoch_cannot_drop_analytical_or_reuse_stale_history(sample):
    result = b.run(sample.owner, {})
    manifest = b.read_pin(result["manifest"])
    pin = result["epochs"][2]
    epoch = b.read_pin(pin)
    bad = deepcopy(epoch); bad["cases"].pop()
    alternate = artifacts.publish_json(sample.owner, "wrong.epoch.json", bad)
    with pytest.raises(ValueError): b.read_epoch(sample.owner, manifest, result["manifest"]["sha256"], alternate, "propagation_1")
    case = sample.cases[1]
    history = epoch["cases"][1]["round_records"]
    with pytest.raises(ValueError): b.read_history(sample.owner, result["manifest"]["sha256"], case, history[:1], list(b.LOCAL_PHASES[:2]))


@pytest.mark.parametrize("damage", ["task_case", "task_history", "task_epoch", "task_selection", "task_manifest", "saved_task_hash", "saved_view", "saved_initial_hash", "saved_history_hash", "claim"])
def test_read_phase_binds_exact_task_history_epoch_and_selection(sample, damage):
    result = b.run(sample.owner, {})
    case = sample.cases[1]
    phase_path = sample.owner / case["name"] / "audit_final.json"
    task_path = sample.owner / case["name"] / "audit_final.task.json"
    saved = b.read_pin(b.file_record(phase_path))
    task = b.read_pin(b.file_record(task_path))
    if damage == "task_case": task["case_name"] = sample.cases[0]["name"]
    if damage == "task_history": task["history"] = task["history"][:-1]
    if damage == "task_epoch": task["epoch"] = result["epochs"][0]
    if damage == "task_selection": task["selection"] = None
    if damage == "task_manifest": task["manifest"]["sha256"] = "f" * 64
    if damage.startswith("task_"):
        task_path.write_bytes(artifacts.canonical_json_bytes(task))
        saved["task_sha256"] = b.file_record(task_path)["sha256"]
    if damage == "saved_task_hash": saved["task_sha256"] = "f" * 64
    if damage == "saved_view": saved["numerical"]["final_epoch"]["target"]["coordinate"][0] = 30
    if damage == "saved_initial_hash": saved["numerical"]["initial_search_sha256"] = "f" * 64
    if damage == "saved_history_hash": saved["numerical"]["round_sha256"] = []
    if damage == "claim":
        claim_path = sample.owner / "claim.json"
        claim = b.read_pin(b.file_record(claim_path))
        claim["manifest_payload_sha256"] = "f" * 64
        claim_path.write_bytes(artifacts.canonical_json_bytes(claim))
    phase_path.write_bytes(artifacts.canonical_json_bytes(saved))
    with pytest.raises(ValueError): b.read_phase(sample.owner, result["manifest"]["sha256"], case, "audit_final", b.file_record(phase_path))


def test_rescue_never_expands_across_chunks_and_never_selects_analytical():
    cases = [{"name": "n", "chunk_index": 31, "initial_index": 95, "budget_index": 1, "kind": "numerical"}, {"name": "other", "chunk_index": 30, "initial_index": 95, "budget_index": 2, "kind": "numerical"}, {"name": "a0", "chunk_index": 31, "initial_index": 95, "budget_index": 0, "kind": "analytical"}, {"name": "a2", "chunk_index": 31, "initial_index": 95, "budget_index": 2, "kind": "analytical"}]
    decision = b.rescue_decision(cases, {"n": {"scaled_improvement": 1.1e-8}, "other": {"scaled_improvement": 0.}}, {"n": {"scaled_gap": 0.}, "other": {"scaled_gap": 0.}})
    assert decision["selected"] == ["n"]
    assert decision["status"] == "blocked_scope"


@pytest.mark.parametrize("value", [float('nan'), float('inf'), -1., True])
def test_rescue_rejects_nonfinite_or_invalid_gap(sample, value):
    with pytest.raises(ValueError): b.rescue_decision(sample.cases, {"K31_I095_B001": {"scaled_improvement": 0.}}, {"K31_I095_B001": {"scaled_gap": value}})


def test_rescue_accounting_uses_actual_solver_trace_schema():
    result = {"warnings": ["outer"], "trace": [{"success": False, "message": "local"}], "search_result": {"warnings": ["rescue"], "solver_trace": [{"success": False, "message": "SLSQP limit"}], "DE_repeats": [{"success": False, "message": "DE limit"}]}}
    warnings, reports = b.saved_messages(result)
    assert [x["message"] for x in reports] == ["local", "SLSQP limit", "DE limit"]
    assert [x["warning"] for x in warnings] == ["outer", "rescue"]
    nested = {"partial_result": {"search_failure_diagnostic": result["search_result"]}}
    assert len(b.saved_messages(nested)[1]) == 2


def test_failed_diagnostic_CPU_is_retained_and_missing_CPU_stays_unknown(sample):
    owner, case = sample.owner, sample.cases[1]
    failure = {"cpu_seconds": 3.2, "wall_seconds": 4., "complete_numerical_result": None, "diagnostic": {"partial_result": {"warnings": ["failed warning"], "solver_trace": [{"success": False, "message": "failure"}]}}}
    artifacts.publish_json(owner, case["name"] + "/propagation_0.failure.json", failure)
    outcomes = [{"case_name": case["name"], "phase": "propagation_0", "status": "failed"}, {"case_name": case["name"], "phase": "propagation_1", "status": "phase_wall_limit"}]
    result = b.account_attempts(owner, sample.cases, outcomes, {"type": "failure"})
    first, second = result["phase_details"]
    assert first["worker_cpu_seconds"] == 3.2 and len(first["optimizer_non_success_reports"]) == 1
    assert second["worker_cpu_seconds"] is None
    assert result["unknown_CPU_phases"] == [{"case_name": case["name"], "phase": "propagation_1"}]


def test_claim_owner_cannot_escape_or_reuse_old_study(sample):
    with pytest.raises(ValueError): b.checked_owner(sample.root.parent / "escape")
    with pytest.raises(ValueError): b.checked_owner(sample.root / b.OWNER / "cross_regime_calibration")
    with pytest.raises(ValueError): b.checked_owner(sample.root / "AnalysisData/new")


def test_strict_json_rejects_duplicates_and_nan(sample):
    for index, data in enumerate((b'{"a":1,"a":2}', b'{"value":NaN}')):
        path = sample.initial / f"bad_{index}.json"
        path.write_bytes(data)
        with pytest.raises(ValueError): b.read_pin(b.file_record(path))
