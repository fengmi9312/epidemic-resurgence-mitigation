"""Independent numerical and resumed-artifact checks for screening surfaces."""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

import experiments.screening_boundary_grid.run as grid_run
import experiments.screening_boundary_grid.validation as validation
from experiments.free_screening_dynamics.configuration import load_settings, sha256_file
from src.data_loaders import EXPECTED_AGE_LABELS
from src.final_state import EpidemicState, FinalStateParameters


def _context():
    population = np.arange(1.0, 9.0) * 1_000.0
    weights = population / population.sum()
    ifr, yll = np.linspace(0.001, 0.08, 8), np.linspace(0.02, 1.6, 8)
    age_map = np.repeat(np.arange(4), 2)
    return SimpleNamespace(
        mixing=SimpleNamespace(age_labels=EXPECTED_AGE_LABELS),
        model=SimpleNamespace(effective_infectiousness_for_screening=lambda rates: 1.0 - 0.8 * np.asarray(rates)[age_map]),
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.full(8, 0.998), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=np.eye(8) * 1.6 + np.full((8, 8), 0.175), effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
        population_counts=population, population_weights=weights, ifr=ifr, yll_per_infection=yll,
        objective_weights={"cumulative_infections": weights, "deaths": weights * ifr, "yll": weights * yll},
        screening_group_labels=("0-19", "20-39", "40-59", "60+"), model_age_to_screening_group=age_map,
        achieved_r0=3.0, total_population=float(population.sum()),
    )


@pytest.fixture
def saved_grid(tmp_path, monkeypatch):
    context = _context()
    source = {"config_sha256": "synthetic-config", "code_sha256": "synthetic-code", "inputs": {}}
    monkeypatch.setattr(grid_run, "PROJECT_ROOT", tmp_path)
    monkeypatch.setattr(grid_run, "provenance", lambda settings: source)
    monkeypatch.setattr(validation, "provenance", lambda settings: source)
    monkeypatch.setattr(grid_run, "build_experiment_context", lambda settings, r0: context)
    monkeypatch.setattr(validation, "build_experiment_context", lambda settings, r0: context)
    metadata = grid_run.run(workers=1, grid_count=3)
    assert metadata["status"] == "complete"
    return grid_run.output_root(3), context


def _rewrite_case(root, case_id, mutate, *, resign=False):
    path = root / f"case_{case_id:02d}.npz"
    with np.load(path, allow_pickle=False) as saved:
        arrays = {key: saved[key].copy() for key in saved.files}
    mutate(arrays)
    with path.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    if resign:
        metadata_path = root / "run_metadata.json"
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        next(record for record in metadata["cases"] if record["case_id"] == case_id)["sha256"] = sha256_file(path)
        grid_run._write_index(root, load_settings(grid_run.CONFIG), metadata["cases"], 3)
        metadata["cases_csv_sha256"] = sha256_file(root / "cases.csv")
        grid_run.write_json(metadata_path, metadata)


def _recalculate(arrays, context):
    cumulative = arrays["cumulative_fraction"]
    infections = cumulative * context.population_counts
    arrays.update(
        infections_by_age=infections, deaths_by_age=infections * context.ifr,
        yll_by_age=infections * context.yll_per_infection,
        normalized_totals=np.stack([cumulative @ context.objective_weights[name] for name in grid_run.OBJECTIVES], axis=-1),
    )
    arrays["absolute_totals"] = arrays["normalized_totals"] * context.total_population


def test_complete_grid_receipt_checks_all_cases_equations_replay_and_duplicates(saved_grid):
    root, _ = saved_grid
    receipt = validation.validate(3)
    assert receipt["status"] == "valid"
    assert receipt["case_count"] == 24
    assert receipt["point_count"] == 216
    assert all(item["replay_points"] >= 5 for item in receipt["cases"])
    assert sum(item["duplicate_points"] for item in receipt["cases"]) > 0
    assert max(max(item["max_equation_residual"]) for item in receipt["cases"]) < 1e-10
    assert json.loads((root / "validation.json").read_text(encoding="utf-8"))["status"] == "valid"


@pytest.mark.parametrize("field", ["phase_labels", "axis", "varying_groups"])
def test_resigned_identity_corruption_is_rejected(saved_grid, field):
    root, _ = saved_grid
    _rewrite_case(root, 0, lambda arrays: arrays.__setitem__(field, arrays[field][::-1]), resign=True)
    receipt = validation.validate(3)
    assert receipt["status"] == "invalid"
    assert any(field in error and "identity" in error for error in receipt["errors"])


def test_resigned_nonsampled_state_corruption_fails_equations_even_with_correct_totals(saved_grid):
    root, context = saved_grid

    def mutate(arrays):
        arrays["cumulative_fraction"][0, 1, 0, 0] -= 1e-4
        _recalculate(arrays, context)

    _rewrite_case(root, 0, mutate, resign=True)
    receipt = validation.validate(3)
    assert receipt["status"] == "invalid"
    assert any("equation residual" in error for error in receipt["errors"])
    assert not any("normalized_totals" in error or "absolute_totals" in error for error in receipt["errors"])


def test_withdrawal_zero_outbreak_branch_fails_strict_replay(saved_grid):
    root, context = saved_grid

    def mutate(arrays):
        arrays["cumulative_fraction"][-1, -1, 1] = arrays["cumulative_fraction"][-1, -1, 0]
        _recalculate(arrays, context)

    _rewrite_case(root, 3, mutate, resign=True)
    receipt = validation.validate(3)
    assert receipt["status"] == "invalid"
    assert any("strict replay" in error for error in receipt["errors"])
    assert not any("equation residual" in error for error in receipt["errors"])


def test_resumed_corrupt_totals_fail_final_validation(saved_grid):
    root, _ = saved_grid

    def mutate(arrays):
        arrays["absolute_totals"][1, 1, 0, 0] += 100.0

    _rewrite_case(root, 0, mutate)
    with pytest.raises(RuntimeError, match="failed validation"):
        grid_run.run(workers=1, grid_count=3)
    receipt = json.loads((root / "validation.json").read_text(encoding="utf-8"))
    assert receipt["status"] == "invalid"
    assert any("absolute_totals" in error for error in receipt["errors"])
    assert json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))["status"] == "failed"


def test_missing_case_returns_invalid_receipt_and_nonzero_cli(saved_grid):
    root, _ = saved_grid
    (root / "case_00.npz").unlink()
    assert validation.main(["--grid-count", "3"]) == 1
    receipt = json.loads((root / "validation.json").read_text(encoding="utf-8"))
    assert receipt["status"] == "invalid"
    assert any("case 0" in error for error in receipt["errors"])
