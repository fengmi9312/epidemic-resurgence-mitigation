"""Saved-evidence review counterexamples; no science or worker subprocesses."""
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
import pytest

from exploration_pipeline.logs.sequential_vaccination_transition_preparation.v1 import review_B_rounds as r


@pytest.fixture
def owner(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    root.mkdir()
    log = root / r.study.LOG
    run = root / r.study.OWNER / "B_review_fixture"
    monkeypatch.setattr(r, "ROOT", root)
    monkeypatch.setattr(r, "LOG", log)
    monkeypatch.setattr(r, "RUN", run)
    monkeypatch.setattr(r.study, "ROOT", root)
    monkeypatch.setattr(r.configuration, "ROOT", root)
    monkeypatch.setattr(r, "PINS", {})
    monkeypatch.setattr(r, "GUARDS", [])
    return SimpleNamespace(root=root, log=log, run=run)


def test_missing_aggregate_diagnostic_keeps_partial_cost_warning_and_unknown(owner):
    manifest = {"cases": [{"name": "n", "kind": "numerical"}, {"name": "a", "kind": "analytical"}]}
    r.artifacts.publish_json(owner.run, "n/propagation_0.failure.json", {"cpu_seconds": 3., "wall_seconds": 5., "complete_numerical_result": None, "diagnostic": {"partial_result": {"warnings": ["limit"], "solver_trace": [{"success": False, "message": "SLSQP limit"}], "DE_repeat_spread": .02, "DE_repeat_scaled_scores": [.1, .12]}}})
    r.artifacts.publish_json(owner.run, "n/propagation_1.execution.json", {"status": "phase_wall_limit"})
    result = r.diagnostic_accounting(manifest, "closed_without_result")
    assert len(result["phase_details"]) == 2
    assert result["known_worker_cpu_seconds"] == 3.
    assert result["unknown_CPU_phases"] == [{"case_name": "n", "phase": "propagation_1"}]
    assert result["phase_details"][0]["warnings"][0]["warning"] == "limit"
    assert result["phase_details"][0]["DE_repeat_reports"][0]["spread"] == .02
    assert len(result["unattempted_nominal_phases"]) == 4


def test_malformed_failed_phase_is_diagnostic_not_discarded(owner):
    path = owner.run / "n/propagation_0.json"
    path.parent.mkdir(parents=True)
    path.write_bytes(b'{"numerical":NaN}')
    result = r.diagnostic_accounting({"cases": [{"name": "n", "kind": "numerical"}]}, "failed")
    assert len(result["phase_details"]) == 1
    assert result["phase_details"][0]["worker_cpu_seconds"] is None
    assert result["accounting_errors"] and result["phase_details"][0]["records"]["phase"]["sha256"]


def test_successful_public_execution_CPU_must_match_saved_clock(owner):
    manifest = {"cases": [{"name": "n", "kind": "numerical"}]}
    r.artifacts.publish_json(owner.run, "n/propagation_0.json", {"numerical": {}, "worker_before_output_timing": {"cpu_seconds": 2., "wall_seconds": 3.}})
    aggregate = {"outcomes": [{"case_name": "n", "phase": "propagation_0", "status": "completed", "worker_CPU_seconds": 0.}], "phase_details": [{"case_name": "n", "phase": "propagation_0"}]}
    with pytest.raises(ValueError, match="execution CPU differs"): r.accounting(manifest, aggregate)


def test_read_capture_detects_changed_file_and_duplicate_json(owner):
    record = r.artifacts.publish_json(owner.log, "B_rounds_test.json", {"a": 1})
    assert r.read_record(record) == {"a": 1}
    path = owner.root / record["path"]
    path.write_bytes(b'{"a":2}')
    with pytest.raises(ValueError): r.pin(path)
    duplicate = owner.log / "B_rounds_duplicate.json"
    duplicate.write_bytes(b'{"a":1,"a":2}')
    with pytest.raises(ValueError): r.read(duplicate)


@pytest.mark.parametrize("name", ["../B_rounds_review.json", "B_rounds_../escape.json", "other.json", "B_rounds_bad.txt"])
def test_review_output_cannot_escape_owner(owner, name):
    with pytest.raises(ValueError): r.write_review(name, {})


def test_review_publication_is_exclusive(owner):
    r.write_review("B_rounds_test_review.json", {"status": "diagnostic_only"})
    with pytest.raises(FileExistsError): r.write_review("B_rounds_test_review.json", {})


def configure_main(monkeypatch, info, argv):
    monkeypatch.setattr(sys, "argv", ["review_B_rounds.py", *argv])
    monkeypatch.setattr(r, "disable_execution", lambda: None)
    monkeypatch.setattr(r, "closed_inventory", lambda *args: info)
    monkeypatch.setattr(r, "pin", lambda *args: {"path": "mock", "sha256": "a" * 64})
    def forbidden(*args): raise AssertionError("strict/model operation must not run")
    monkeypatch.setattr(r, "strict_cases", forbidden)
    monkeypatch.setattr(r.engine, "source_context", forbidden)
    monkeypatch.setattr(r.certificates, "validate_certificate", forbidden)
    return forbidden


def test_running_wrapper_cannot_enter_strict(owner, monkeypatch):
    configure_main(monkeypatch, {"status": "running_or_exit_unavailable", "strict_replay_allowed": False}, ["--strict-replay", "--expected-exit-sha", "a" * 64, "--expected-result-sha", "b" * 64])
    with pytest.raises(ValueError, match="still active"): r.main()
    assert not owner.log.exists()


def test_failed_or_blocked_never_replays_even_if_strict_requested(owner, monkeypatch):
    info = {"status": "diagnostic_only", "strict_replay_allowed": False, "failure": {"type": "UnavailableRescueDependencies"}, "missing_dependencies": [[0, 52, 18]], "accounting": {"unknown_CPU_phases": [{"case": "n"}]}, "run_files": []}
    configure_main(monkeypatch, info, ["--strict-replay", "--expected-exit-sha", "a" * 64, "--expected-result-sha", "b" * 64])
    assert r.main() == 1
    saved = r.artifacts._decode((owner.log / "B_rounds_diagnostic_review.json").read_bytes())
    assert not saved["strict_replay_executed"] and not saved["independent_completion_accepted"]
    assert saved["accounting"] == info["accounting"] and saved["missing_dependencies"] == info["missing_dependencies"]


def test_existing_completion_blocks_before_replay(owner, monkeypatch):
    configure_main(monkeypatch, {"status": "metadata_complete_pending_strict", "strict_replay_allowed": True, "accounting": {}}, ["--strict-replay", "--expected-exit-sha", "a" * 64, "--expected-result-sha", "b" * 64])
    r.write_review("B_rounds_completion_review.json", {"old": True})
    with pytest.raises(ValueError, match="already exists"): r.main()


def test_strict_failure_keeps_diagnostic_and_claim(owner, monkeypatch):
    configure_main(monkeypatch, {"status": "metadata_complete_pending_strict", "strict_replay_allowed": True, "accounting": {}}, ["--strict-replay", "--expected-exit-sha", "a" * 64, "--expected-result-sha", "b" * 64])
    def failed(info): raise ValueError("strict score mismatch")
    monkeypatch.setattr(r, "strict_cases", failed)
    assert r.main() == 1
    result = r.artifacts._decode((owner.log / "B_rounds_completion_review.json").read_bytes())
    assert result["status"] == "diagnostic_only" and result["strict_replay_attempted"]
    assert not result["independent_completion_accepted"]
    assert (owner.log / "B_rounds_completion_review.claim.json").exists()


def audit_fixture(monkeypatch):
    p = [0.] * 12
    class Evaluation:
        context = settings = None
        budget = 0.
        def repair(self, value): return np.asarray(value)
        def check_stage(self, value): return np.asarray(value)
        def feasible(self, value): return True
        def evaluate(self, value, strict): return (0., None)
    ev = Evaluation()
    initial = {"warnings": []}
    history = [{"epoch_sha256": "b" * 64, "warnings": [], "policy": {"coverage8": p[:8], "screening4": p[8:]}}]
    epoch = {"test": True}
    checked = [{"candidate_index": 0, "origin": "search_0", "strict_scaled_score": 0.}]
    reconstructed = (np.asarray(p), 0., [{"DE_repeats": []}], [{}], checked)
    trace = {"phase": "independent_final_audit", "start_policy": p, "raw_end_policy": p, "candidate_feasible": True, "end_policy": p, "strict_scaled_score": 0., "success": True}
    value = {"initial_search_sha256": r.rounds.payload_sha256(initial), "round_sha256": [r.rounds.payload_sha256(history[0])], "search_epoch_sha256": [history[0]["epoch_sha256"]], "final_epoch": epoch, "final_epoch_sha256": r.rounds.payload_sha256(epoch), "allow_initial_only": False, "candidate_adopted": False, "full_grid_acceptance": False, "global_optimality_certified": False, "secondary_selection_applied": False, "fresh_evaluator": True, "neighbor_scope": "accepted_v2_or_frozen_patch", "saved_DE_endpoint_count": 0, "starts": [p], "expected_distinct_starts": 1, "attempted_distinct_starts": 1, "trace": [trace], "direct_reuse": [{"policy": p, "strict_scaled_score": 0.}], "history_candidates_expected": 1, "history_candidates_replayed": 1, "history_replay": checked, "final_strict_scaled_score": 0., "best_strict_scaled_score": 0., "scaled_gap": 0., "direct_reuse_scaled_gap": 0., "warnings": [], "status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0, "numerical_failures": []}
    monkeypatch.setattr(r.rounds, "_epoch", lambda *args: [])
    monkeypatch.setattr(r.opt, "_baseline", lambda *args: p)
    monkeypatch.setattr(r.opt, "_warnings", lambda *args: [])
    monkeypatch.setattr(r.opt, "validate_method", lambda *args: {})
    return ev, {"source": {}, "cell": {}}, initial, history, epoch, value, SimpleNamespace(distinct_start_tolerance=1e-8), reconstructed


def test_saved_audit_replay_does_not_need_policy_field(monkeypatch):
    args = audit_fixture(monkeypatch)
    assert "policy" not in args[5]
    assert r.audit_saved(*args)["starts"] == 1


@pytest.mark.parametrize("damage", ["count", "history", "raw_end", "gap", "scope", "warnings"])
def test_saved_audit_rejects_rebound_counts_candidates_and_claims(monkeypatch, damage):
    args = audit_fixture(monkeypatch)
    value = args[5]
    if damage == "count": value["attempted_distinct_starts"] = 2
    if damage == "history": value["history_candidates_replayed"] = 2
    if damage == "raw_end": value["trace"][0]["end_policy"] = [1.] * 12
    if damage == "gap": value["scaled_gap"] = 1.00001e-6
    if damage == "scope": value["global_optimality_certified"] = True
    if damage == "warnings": value["warnings"] = ["omitted trace reconstruction"]
    with pytest.raises(ValueError): r.audit_saved(*args)
