"""Numerical and acceptance checks for the requested full-space scan."""
import json
import hashlib
import os
import sys
from pathlib import PurePosixPath

import numpy as np
import pytest

from experiments.screening_boundary_grid import full_space as scan
from experiments.screening_boundary_grid import full_space_submit as submit
from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context


def test_actual_small_prefix_and_atomic_reuse(tmp_path, monkeypatch):
    settings = load_settings(scan.ROOT / "config/experiments/free_screening_dynamics_v6.json")
    context = build_experiment_context(settings, 3.)
    manifest = {"base_config": "config/experiments/free_screening_dynamics_v6.json", "reference_score": .534377941093592, "population_weights": context.population_weights.tolist()}
    result = scan.compute_prefix(1, manifest, "a" * 64, 1, output=tmp_path, count=11)
    assert result["points"] == 1331 and result["counts"][-1] > 0
    path = scan.ROOT / result["path"]
    with np.load(path, allow_pickle=False) as arrays:
        value = PolicyEvaluator(context, settings).evaluate((.1, .1, 1., 1.), strict=True)
        assert arrays["post_final"][1, 10, 10] == value.normalized_totals["cumulative_infections"][1]
        np.testing.assert_allclose(arrays["susceptible_on_total"][1, 10, 10], (1 - value.cumulative_states[0]) @ context.population_weights, atol=1e-12, rtol=0)
        np.testing.assert_array_equal(arrays["feasible_indices"], np.argwhere(arrays["post_final"] <= 1.05 * manifest["reference_score"]))
    monkeypatch.setattr(scan, "evaluate_row", lambda value: pytest.fail("completed prefix was recomputed"))
    assert scan.compute_prefix(1, manifest, "a" * 64, 1, output=tmp_path, count=11) == result
    with pytest.raises(ValueError, match="identity"):
        scan.compute_prefix(1, manifest, "b" * 64, 1, output=tmp_path, count=11)


def test_no_atomic_output_on_numerical_failure(tmp_path, monkeypatch):
    monkeypatch.setattr(scan, "initialize_worker", lambda *args: None)
    def failed(_):
        raise RuntimeError("nonconverged point")
    monkeypatch.setattr(scan, "evaluate_row", failed)
    with pytest.raises(RuntimeError, match="nonconverged"):
        scan.compute_prefix(0, {"base_config": "unused", "reference_score": .5}, "c" * 64, 1, output=tmp_path, count=3)
    assert not (tmp_path / "prefixes/u0_000.npz").exists()


def test_duplicate_row_cannot_masquerade_as_complete_prefix(tmp_path, monkeypatch):
    monkeypatch.setattr(scan, "initialize_worker", lambda *args: None)
    monkeypatch.setattr(scan, "evaluate_row", lambda _: (0, 0, np.full(3, .5), np.full(3, .5), np.empty((0, 3), dtype=np.uint8), np.empty((0, 8))))
    with pytest.raises(ValueError, match="duplicate"):
        scan.compute_prefix(0, {"base_config": "unused", "reference_score": .5}, "d" * 64, 1, output=tmp_path, count=3)
    assert not (tmp_path / "prefixes/u0_000.npz").exists()


def test_publication_refuses_conflicting_existing_receipt(tmp_path):
    path = tmp_path / "receipt.json"
    scan.publish_json(path, {"manifest": "a", "started_utc": "first"})
    scan.publish_json(path, {"manifest": "a", "started_utc": "later"})
    with pytest.raises(ValueError, match="conflicting"):
        scan.publish_json(path, {"manifest": "b"})
    assert json.loads(path.read_text())["manifest"] == "a"


def test_acceptance_rejects_resources_dependency_and_log_escape(monkeypatch):
    monkeypatch.setattr(submit, "ROOT", PurePosixPath("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"))
    monkeypatch.setattr(submit, "LOG", submit.ROOT / "logs/screening_boundary_grid/v6_r0_3_full_space_v1")
    job = {"stage": "compute", "id": "123", "cpus": 96, "memory_gib": 64, "wall_minutes": 240, "dependency": "122"}
    resources = {"partition": "v6_384", "account": "bscc-t6", "chunks": 20, "cpu_cap": 1920, "current_user_association_cpus": 0}
    text = f"JobId=123 WorkDir={submit.ROOT} Partition=v6_384 Account=bscc-t6 NumCPUs=96 NumNodes=1 NumTasks=1 MinMemoryNode=64G TimeLimit=04:00:00 Dependency=afterok:122 ArrayTaskId=0-19 StdOut={submit.LOG}/slurm/compute.out StdErr={submit.LOG}/slurm/compute.err"
    submit.verify_jobs([job], {"compute": text}, resources)
    for before, after in (("64G", "32G"), ("04:00:00", "UNLIMITED"), ("afterok:122", "afterok:999"), (str(submit.LOG) + "/slurm/compute.out", "/tmp/out"), ("NumCPUs=96", "NumCPUs=192")):
        with pytest.raises(ValueError):
            submit.verify_jobs([job], {"compute": text.replace(before, after)}, resources)


def test_sync_requires_every_task_and_counts_physical_allocations_once():
    from experiments.screening_boundary_grid.full_space_client import accounting
    receipt = {"resources": {"chunks": 2}, "jobs": [{"stage": stage, "id": str(100 + i)} for i, stage in enumerate(submit.STAGES)]}
    ids = ("100", "101_0", "101_1", "102", "103", "104")
    def line(job, code="0:0"):
        return f"{job}|COMPLETED|{code}|2026-11-10T00:00:00|2026-11-10T00:01:00|2026-11-10T00:02:00|60|2|1|00:00:10|120|"
    raw = "\n".join(line(job) for job in (*ids, "101"))
    complete, costs = accounting(receipt, raw)
    assert complete and costs["physical_task_count"] == 6
    assert costs["allocation_cpu_hours"] == pytest.approx(6 * 120 / 3600)
    assert costs["queue_seconds_by_task"]["101_0"] == 60
    assert not accounting(receipt, "\n".join(line(job) for job in ids[:-1]))[0]
    with pytest.raises(RuntimeError):
        accounting(receipt, raw.replace(line("101_1"), line("101_1", "1:0")))


@pytest.mark.skipif(os.name != "nt", reason="the existing WSL client is Windows-only")
def test_windows_submission_keeps_posix_paths_and_exact_receipt_bytes(tmp_path, monkeypatch):
    from experiments.screening_boundary_grid import full_space_client as client
    monkeypatch.setattr(client, "LOG", tmp_path)
    path = tmp_path / "submissions/complete_released.json"
    body = json.dumps({"status": "released", "jobs": []}, indent=2) + "\n"
    expected = {"path": path.relative_to(scan.ROOT).as_posix(), "bytes": len(body.encode("utf-8")), "sha256": hashlib.sha256(body.encode("utf-8")).hexdigest()}
    calls = []
    def remote(arguments, owner, timeout=90):
        calls.append(arguments)
        assert all("\\" not in argument for argument in arguments)
        if arguments[0] == "bash":
            assert arguments[1] == scan.REMOTE.as_posix() + "/experiments/screening_boundary_grid/full_space_launch.sh"
            return json.dumps({"status": "released", "receipt": expected, "jobs": []})
        assert arguments == ["cat", "--", scan.REMOTE.as_posix() + "/" + expected["path"]]
        return body
    monkeypatch.setattr(client, "remote", remote)
    monkeypatch.setattr(sys, "argv", ["full_space_client", "--submit"])
    client.main()
    assert len(calls) == 2 and path.read_bytes() == body.encode("utf-8")
    assert json.loads((tmp_path / "handoff.json").read_text())["phase"] == "submitted"
