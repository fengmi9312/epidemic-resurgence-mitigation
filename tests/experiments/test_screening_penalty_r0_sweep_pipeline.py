"""Focused orchestration, aggregation, and hard-gate contracts for the R0 sweep."""

from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from experiments.free_screening_dynamics.model import build_experiment_context
from experiments.screening_penalty_r0_sweep import aggregate, run, validation
from experiments.screening_penalty_r0_sweep.configuration import code_manifest, code_sha256, input_manifest, load_settings, runtime_versions


def _aggregate_context(r0: float):
    population = np.arange(1.0, 9.0) * 1_000.0
    return SimpleNamespace(
        mixing=SimpleNamespace(age_labels=("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")),
        population_counts=population,
        ifr=np.linspace(0.001, 0.008, 8),
        yll_per_infection=np.linspace(0.01, 0.08, 8),
        screening_resource_weights=np.asarray((0.2, 0.3, 0.1, 0.4)),
        screening_group_labels=("0-19", "20-39", "40-59", "60+"),
        target_r0=r0,
    )


def _aggregate_policy(objective: str, kind: str, cap: float | None) -> dict:
    rates = [0.2, 0.3, 0.4, 0.5]
    first_fraction = np.linspace(0.01, 0.08, 8)
    second_fraction = first_fraction + 0.02
    population = _aggregate_context(1.0).population_counts

    def phase(fraction):
        infections = population * fraction
        normalized = {name: value for name, value in zip(("cumulative_infections", "deaths", "yll"), (0.1, 0.002, 0.02), strict=True)}
        return {
            "cumulative_infection_fraction_by_age": fraction.tolist(),
            "cumulative_infections_by_age": infections.tolist(),
            "expected_deaths_by_age": (infections * np.linspace(0.001, 0.008, 8)).tolist(),
            "expected_yll_by_age": (infections * np.linspace(0.01, 0.08, 8)).tolist(),
            "normalized_totals": normalized,
            "absolute_totals": {name: value * population.sum() for name, value in normalized.items()},
        }

    label = f"{objective}__baseline" if cap is None else f"{objective}__{kind}__{cap}"
    return {
        "policy_id": label,
        "objective": objective,
        "kind": kind,
        "loss_cap": cap,
        "screening_rates": rates,
        "evaluation": {"screening_rates": rates, "screening_total": 0.38, "phases": {"first": phase(first_fraction), "second": phase(second_fraction)}},
        "penalties": {"total": 0.38, "fairness": 0.1, "age": 0.4, "first_final": 1.0},
        "actual_relative_loss": 0.0 if cap is None else cap / 2.0,
        "constraint_residual": 0.0 if cap is None else -cap / 2.0,
        "feasible": True,
    }


def _aggregate_cells(settings) -> list[dict]:
    identities = [
        (objective, kind, cap)
        for objective in settings.objectives
        for kind, cap in (("baseline", None), *((penalty, cap) for penalty in settings.penalties for cap in settings.loss_caps))
    ]
    policies = [_aggregate_policy(*identity) for identity in identities]
    return [{"elapsed_seconds": 1.0, "result": {"policies": policies}} for _ in settings.r0_values]


def _cell_wrapper(settings, result: dict, *, source_digest: str | None = None) -> dict:
    r0 = settings.r0_values[0]
    context = build_experiment_context(settings.base, r0)
    return {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "optimize",
        "status": "complete",
        "r0_index": 0,
        "r0": r0,
        "config_path": settings.config_path.relative_to(validation.PROJECT_ROOT).as_posix(),
        "config_sha256": validation.sha256_file(settings.config_path),
        "code_sha256": source_digest or code_sha256(settings.config_path),
        "code_manifest": code_manifest(settings.config_path),
        "input_manifest": input_manifest(settings),
        "runtime_versions": runtime_versions(),
        "thread_environment": settings.thread_environment,
        "context": run._context_payload(context),
        "terminal_state_contract": "Analytical cumulative screened first final and cumulative unscreened second final; deaths and YLL at both finals weight cumulative infections by population and IFR/YLL-per-infection.",
        "trajectory_data_generated": False,
        "started_at_utc": "2026-09-15T00:00:00+00:00",
        "completed_at_utc": "2026-09-15T00:00:01+00:00",
        "elapsed_seconds": 1.0,
        "result": result,
    }


def test_34_chunks_cover_all_101_r0_indices_once():
    chunks = [run.chunk_indices(101, chunk_index, 34) for chunk_index in range(34)]

    assert sorted(index for chunk in chunks for index in chunk) == list(range(101))
    assert sum(map(len, chunks)) == 101
    assert {len(chunk) for chunk in chunks} == {2, 3}
    assert all(all(index % 34 == chunk_index for index in chunk) for chunk_index, chunk in enumerate(chunks))


def test_slurm_launchers_encode_quota_gated_four_stage_dag():
    slurm_root = validation.PROJECT_ROOT / "experiments" / "screening_penalty_r0_sweep" / "slurm"
    compute = (slurm_root / "compute.sbatch").read_text(encoding="utf-8")
    postprocess = (slurm_root / "postprocess.sbatch").read_text(encoding="utf-8")
    submit = (slurm_root / "submit.sh").read_text(encoding="utf-8")

    assert "#SBATCH --cpus-per-task=3" in compute and "#SBATCH --mem=16G" in compute and "#SBATCH --time=03:00:00" in compute
    assert '--chunk-index "${CHUNK_INDEX}"' in compute and '--chunk-count "${CHUNK_COUNT}"' in compute
    assert submit.count('="$(submit_id \\') == 4
    assert submit.count('--dependency="afterok:${') == 3
    assert submit.count("--kill-on-invalid-dep=yes") == 3
    assert '--array="0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}"' in submit
    assert "sacctmgr -nP show assoc" in submit and "GrpCPUs,MaxSubmitJobs" in submit
    assert "CURRENT_SUBMITTED + REQUIRED_SUBMISSION_SLOTS > MAX_SUBMIT_LIMIT" in submit
    assert "scheduler_acceptance_checked_once" in submit and submit.count("SCHEDULER_ACCEPTANCE_LINES=") == 1
    assert "r0_index modulo chunk_count" in submit
    assert submit.count("--mem=64G") == 2
    assert "--cpus-per-task=96 --mem=375G --exclusive --time=02:00:00" in submit
    assert "cells-validation|aggregate|aggregate-validation" in postprocess
    for launcher in (compute, postprocess, submit):
        assert 'PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"' in launcher
        assert "realpath -m" in launcher


def test_result_sync_rejects_local_reparse_points_before_delete_transfer():
    sync = (validation.PROJECT_ROOT / "experiments" / "screening_penalty_r0_sweep" / "sync_from_server.ps1").read_text(encoding="utf-8")

    assert "function Assert-NoLocalReparsePoint" in sync
    assert "[System.IO.FileAttributes]::ReparsePoint" in sync
    assert "Assert-NoLocalReparsePoint $resolved" in sync
    assert "Assert-NoLocalReparsePoint $resolvedLocal" in sync
    assert sync.count('@("rsync", "--dry-run", "--delete", "-z") + $preserveLocal') == 2
    assert '@("--exclude", "/sync/")' in sync
    assert "Remote results do not match the current local configuration/code/input provenance" in sync
    assert "input_manifest_sha256" in sync
    assert sync.count("Assert-NoLocalReparsePoint $syncRoot") == 2
    assert "if (-not $DryRun) {" in sync
    assert sync.index("$localProvenance =") < sync.index("Invoke-Pull $remoteOutput")


def test_aggregate_rows_and_arrays_cover_the_full_101_by_63_contract(monkeypatch):
    settings = load_settings()
    cells = _aggregate_cells(settings)
    monkeypatch.setattr(aggregate, "build_experiment_context", lambda base, r0: _aggregate_context(r0))

    assert sum(1 for _ in aggregate.summary_rows(settings, cells)) == 63 * 101
    assert sum(1 for _ in aggregate.penalty_rows(settings, cells)) == 4 * 63 * 101
    assert sum(1 for _ in aggregate.age_rows(settings, cells)) == 16 * 63 * 101
    arrays = aggregate.final_state_arrays(settings, cells)
    assert arrays["screening_rates"].shape == (63 * 101, 4)
    assert arrays["cumulative_fraction_by_age"].shape == (63 * 101, 2, 8)
    assert arrays["normalized_totals"].shape == (63 * 101, 2, 3)
    assert arrays["absolute_totals"].shape == (63 * 101, 2, 3)
    assert len(np.unique(arrays["policy_ids"])) == 63 * 101
    np.testing.assert_array_equal(arrays["policy_ids"], arrays["sweep_policy_ids"])
    assert len(np.unique(arrays["within_r0_policy_ids"])) == 63
    np.testing.assert_array_equal(arrays["optimized_objectives"], arrays["policy_objectives"])
    np.testing.assert_array_equal(arrays["strategy_labels"], arrays["policy_strategies"])
    assert np.count_nonzero(arrays["loss_caps"] == 0.0) == 3 * 101
    assert np.count_nonzero(np.isnan(arrays["policy_loss_caps"])) == 3 * 101


def _one_cell_settings(label: str):
    original = load_settings()
    return replace(original, r0_values=(1.0,), output_root=original.output_root / f"__test_{label}__", log_root=original.log_root / f"__test_{label}__")


def test_hard_cell_gate_rejects_missing_cell(monkeypatch):
    settings = _one_cell_settings("missing")
    monkeypatch.setattr(validation, "load_settings", lambda path: settings)
    monkeypatch.setattr(validation, "cell_manifest", lambda supplied, require_complete=False: {})
    writes = []
    monkeypatch.setattr(validation, "_write_json_atomic", lambda path, payload: writes.append((path, payload)))

    record = validation.validate_cells(settings.config_path, workers=1)

    assert record["status"] == "invalid"
    assert any("cell coverage is 0/1" in message for message in record["errors"])
    assert len(writes) == 1 and writes[0][1] is record


def test_hard_cell_gate_rejects_trajectory_payload_and_stale_hash(monkeypatch):
    settings = _one_cell_settings("malformed")
    result = {
        "schema_version": "1.0",
        "r0": 1.0,
        "objectives": list(settings.objectives),
        "penalties": list(settings.penalties),
        "loss_caps": list(settings.loss_caps),
        "policy_count": 63,
        "candidate_contract": "terminal rates only",
        "selection_diagnostics": {},
        "raw_optimizations": {objective: {} for objective in settings.objectives},
        "first_final_optimizations": {objective: {} for objective in settings.objectives},
        "policies": [],
        "candidate_screening_rates": [[0.0, 0.0, 0.0, 0.0]],
        "trajectories": [],
    }
    validation._initialize_worker(
        str(settings.config_path), validation.sha256_file(settings.config_path), code_sha256(settings.config_path), input_manifest(settings), True
    )
    serialized = json.dumps(_cell_wrapper(settings, result))
    monkeypatch.setattr(Path, "read_text", lambda self, encoding=None: serialized)
    trajectory_record = validation._validate_cell_index(0)
    assert any("unexpectedly contains trajectories" in message for message in trajectory_record["errors"])

    stale = _cell_wrapper(settings, result, source_digest="0" * 64)
    stale["result"].pop("trajectories")
    serialized = json.dumps(stale)
    stale_record = validation._validate_cell_index(0)
    assert any("cell.code_sha256 is incompatible" in message for message in stale_record["errors"])


def test_check_only_never_overwrites_synced_receipt(monkeypatch):
    settings = _one_cell_settings("check_only")
    monkeypatch.setattr(validation, "load_settings", lambda path: settings)
    monkeypatch.setattr(validation, "cell_manifest", lambda supplied, require_complete=False: {})
    receipt_checks = []
    monkeypatch.setattr(validation, "_check_synced_receipt", lambda path, expected, fields, errors: receipt_checks.append(path))
    monkeypatch.setattr(validation, "_write_json_atomic", lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("check-only attempted a write")))

    record = validation.validate_cells(settings.config_path, workers=1, check_only=True)

    assert record["status"] == "invalid"
    assert receipt_checks == [settings.output_root / aggregate.CELL_VALIDATION_FILENAME]
