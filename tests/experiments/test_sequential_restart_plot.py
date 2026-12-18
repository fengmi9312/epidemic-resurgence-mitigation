"""Metadata-only checks: counterfeit plot inputs must never become real figures."""

import json

import numpy as np
import pandas as pd
import pytest

from analysis_pipeline.script_tmp import plot_sequential_vaccination_transition_restart as plot


@pytest.fixture(scope="module")
def complete_frame():
    records = []
    initial = np.tile(np.arange(101), 101)
    budget = np.repeat(np.arange(101), 101)
    for profile, r0, objective in sorted(plot.COMBINATIONS):
        records.append(pd.DataFrame({"profile": profile, "r0": r0, "objective": objective,
            "row_id": [f"{profile}-{r0}-{objective}-{i}" for i in initial],
            "total_index": initial, "budget_index": budget, "initial_intensity": initial / 100,
            "vaccine_budget": budget / 100, "vmin": 0.5, "B_final": 0.5,
            "sequential_final": 0.2, "source_sequential_final": 0.3,
            "sequential_npi_total": 0.1, "sequential_vaccine_used": budget / 200,
            "sequential_vaccine_preference_pp": 1.0, "sequential_npi_preference_pp": -2.0,
            "B_audit_gap": 0.0, "C_audit_gap": 0.0, "warning_count": 0}))
    return pd.concat(records, ignore_index=True)


def test_complete_metadata_grid_passes_without_rendering(complete_frame):
    assert plot.verify_frame(complete_frame) is complete_frame


@pytest.mark.parametrize("mutation", ["duplicate", "row_identity", "audit", "budget", "coordinate"])
def test_counterfeit_grid_is_rejected(complete_frame, mutation):
    frame = complete_frame.copy()
    if mutation == "duplicate":
        frame.iloc[0] = frame.iloc[1]
    elif mutation == "row_identity":
        frame.loc[0, "row_id"] = frame.loc[1, "row_id"]
    elif mutation == "audit":
        frame.loc[0, "C_audit_gap"] = 1.0001e-6
    elif mutation == "budget":
        frame.loc[0, "sequential_vaccine_used"] = 0.1
    else:
        frame.loc[0, "initial_intensity"] = 0.01
    with pytest.raises(ValueError):
        plot.verify_frame(frame)


def test_signed_regressions_remain_inside_shared_scale():
    frame = pd.DataFrame({"objective": ["cumulative_infections"] * 2,
        "sequential_final": [0.6, 0.2], "source_sequential_final": [0.3, 0.3],
        "sequential_vaccine_preference_pp": [-7.0, 2.0], "sequential_npi_preference_pp": [0.0, 0.0]})
    original = frame.copy(deep=True)
    scales = plot.colour_scales(frame)["cumulative_infections"]
    assert scales == {"burden": 60.0, "improvement": 30.0, "preference": 10.0}
    pd.testing.assert_frame_equal(frame, original)


def test_receipt_chain_rejects_changed_summary(tmp_path, monkeypatch):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    monkeypatch.setattr(plot, "DATA", tmp_path / "outputs/sequential_vaccination_transition/v2_restart")
    monkeypatch.setattr(plot, "CONFIG", tmp_path / "config.json")
    monkeypatch.setattr(plot, "MANIFEST", tmp_path / "manifest.json")
    plot.DATA.mkdir(parents=True)
    def write(path, value):
        path.write_text(json.dumps(value), encoding="utf-8")
    recipe = tmp_path / "recipe.json"
    write(recipe, {})
    write(plot.CONFIG, {"source_recipe": "recipe.json", "source_recipe_sha256": plot.record(recipe)["sha256"],
                        "output_root": plot.DATA.relative_to(tmp_path).as_posix()})
    manifest = {"study": "sequential_vaccination_transition", "version": "v2_restart",
                "config_record": plot.record(plot.CONFIG), "source_recipe_record": plot.record(recipe)}
    write(plot.MANIFEST, manifest)
    write(plot.DATA / "input_manifest.json", manifest)
    base = {"status": "valid_with_warnings", "error_count": 0, "errors": [],
            "manifest_sha256": plot.record(plot.MANIFEST)["sha256"], "row_count": 3636, "cell_count": 367236}
    write(plot.DATA / "preflight.json", base)
    write(plot.DATA / "cells_validation.json", {**base, "numerical_evaluation_failure_count": 0})
    summary = plot.DATA / "summary.csv.gz"
    summary.write_bytes(b"mock summary bytes, never a scientific result")
    write(plot.DATA / "aggregate.json", {**base, "cells_validation": plot.record(plot.DATA / "cells_validation.json"), "summary": plot.record(summary)})
    validation = {**base, "aggregate": plot.record(plot.DATA / "aggregate.json"), "summary": plot.record(summary),
                  "combination_count": 36, "numerical_evaluation_failure_count": 0, "visual_smoothing": False, "global_optimality_certified": False}
    write(plot.DATA / "validation.json", validation)
    assert plot.verify_receipts() == validation
    summary.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="artifact changed"):
        plot.verify_receipts()


def test_output_path_cannot_escape_figure_owner():
    with pytest.raises(ValueError, match="escapes"):
        plot.owned(plot.DESTINATION / ".." / "old.png", plot.DESTINATION)
