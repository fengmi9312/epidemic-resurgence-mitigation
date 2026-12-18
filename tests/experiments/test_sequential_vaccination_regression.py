"""Bounded process sequencing and immutable regression evidence checks."""
import json
from pathlib import Path
import subprocess
import time
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_regression as run


def fixture_owner(monkeypatch, tmp_path):
    monkeypatch.setattr(run, "ROOT", tmp_path)
    manifest = tmp_path / "run_manifest.json"
    manifest.write_text("{}", encoding="utf-8")
    case = {"name": "I074_B025", "compare_history_audit": True, "pilot_C": {"path": "old_C.json"}}
    old = tmp_path / "old_C.json"
    old.write_text(json.dumps({"final_strict_scaled_score": 0.1, "policy": {"screening4": [0.1] * 4}}), encoding="utf-8")
    case["pilot_C"]["sha256"] = run.sha256(old)
    (tmp_path / case["name"]).mkdir()
    return manifest, case


def test_process_chain_pins_prerequisites_and_never_reuses_a_process(monkeypatch, tmp_path):
    manifest, case = fixture_owner(monkeypatch, tmp_path)
    commands = []
    def execute(command, **kwargs):
        commands.append(command)
        phase = command[command.index("--worker-phase") + 1]
        if phase != "search":
            assert command[command.index("--search-sha") + 1] == run.sha256(tmp_path / case["name"] / "search.json")
        if phase == "history_audit":
            assert command[command.index("--audit-sha") + 1] == run.sha256(tmp_path / case["name"] / "audit.json")
        assert command[command.index("--worker-manifest-sha") + 1] == run.sha256(manifest)
        data = {"error_count": 0, "final_strict_scaled_score": 0.1, "policy": {"screening4": [0.2] * 4}}
        (tmp_path / case["name"] / (phase + ".json")).write_text(json.dumps(data), encoding="utf-8")
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(run.subprocess, "run", execute)
    result = run.run_case(manifest, run.sha256(manifest), case, 1200, time.monotonic() + 30)
    assert len(commands) == 3
    assert [c[c.index("--worker-phase") + 1] for c in commands] == ["search", "audit", "history_audit"]
    assert result["status"] == "valid_with_warnings"
    assert not result["full_grid_acceptance"]


@pytest.mark.parametrize("failure_phase", ["search", "audit"])
def test_failed_gate_stops_dependent_processes(monkeypatch, tmp_path, failure_phase):
    manifest, case = fixture_owner(monkeypatch, tmp_path)
    phases = []
    def execute(command, **kwargs):
        phase = command[command.index("--worker-phase") + 1]
        phases.append(phase)
        if phase == failure_phase:
            return SimpleNamespace(returncode=1)
        (tmp_path / case["name"] / (phase + ".json")).write_text("{}", encoding="utf-8")
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(run.subprocess, "run", execute)
    result = run.run_case(manifest, run.sha256(manifest), case, 1200, time.monotonic() + 30)
    assert phases == (["search"] if failure_phase == "search" else ["search", "audit"])
    assert result["status"] == "failed"


def test_timeout_fails_without_retry_or_dependent_audit(monkeypatch, tmp_path):
    manifest, case = fixture_owner(monkeypatch, tmp_path)
    calls = []
    def execute(command, **kwargs):
        calls.append(command)
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])
    monkeypatch.setattr(run.subprocess, "run", execute)
    result = run.run_case(manifest, run.sha256(manifest), case, 1200, time.monotonic() + 0.5)
    assert len(calls) == 1
    assert result["status"] == "failed"
    assert result["phases"][0]["status"] == "failed_diagnostic_wall_limit"


def test_deadline_does_not_start_more_work(monkeypatch, tmp_path):
    manifest, case = fixture_owner(monkeypatch, tmp_path)
    monkeypatch.setattr(run.subprocess, "run", lambda *a, **k: pytest.fail("expired run must not launch a worker"))
    result = run.run_case(manifest, run.sha256(manifest), case, 1200, time.monotonic() - 1)
    assert result["status"] == "failed"
    assert result["phases"][0]["status"] == "not_run_total_wall_limit"


def test_exclusive_artifacts_and_coordinate_scope(monkeypatch, tmp_path):
    monkeypatch.setattr(run, "ROOT", tmp_path)
    path = tmp_path / "record.json"
    run.write_exclusive(path, {"first": True}, tmp_path)
    original = path.read_bytes()
    with pytest.raises(FileExistsError):
        run.write_exclusive(path, {"second": True}, tmp_path)
    assert path.read_bytes() == original
    assert not list(tmp_path.glob("*.tmp"))
    with pytest.raises(ValueError):
        run.owned(tmp_path / "AnalysisData" / "no.json", tmp_path)
    for text in ("I74:B25,I74:B25", "I73:B25", "I74:B27", "wrong"):
        with pytest.raises(ValueError):
            run.parse_cases(text)
