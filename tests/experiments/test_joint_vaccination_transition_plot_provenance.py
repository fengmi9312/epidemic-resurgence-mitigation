"""Result-only plotting must select the recovery tree and retain curated baselines."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from analysis_pipeline.script_tmp import plot_joint_vaccination_transition as plot


@pytest.mark.parametrize("relative", ["AnalysisData", "figures/plots", "analysis_pipeline/outputs"])
def test_plot_rejects_owners_outside_temporary_images_and_analysis_logs(monkeypatch, tmp_path, relative):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    owner = tmp_path / relative
    with pytest.raises(ValueError, match="escapes"):
        plot.checked_destination(owner / "result.png", owner)
    assert not owner.exists()


@pytest.mark.parametrize("relative", ["figures/tmp/joint_vaccination_transition_v1", "analysis_pipeline/logs/matplotlib"])
def test_plot_rejects_owner_link_even_when_destination_stays_inside_repository(monkeypatch, tmp_path, relative):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    owner = tmp_path / relative
    protected = tmp_path / "AnalysisData"
    original_resolve = Path.resolve

    def resolve(path, *args, **kwargs):
        return protected if path == owner else original_resolve(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", resolve)
    with pytest.raises(ValueError, match="follows a link"):
        plot.checked_destination(owner / "result.png", owner)
    assert not protected.exists() and not owner.exists()


def test_curated_figures_are_checked_against_pre_submission_hashes(monkeypatch, tmp_path):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    figure = tmp_path / "figures/plots/retained.png"
    figure.parent.mkdir(parents=True)
    figure.write_bytes(b"original curated figure")
    baseline = tmp_path / "logs/joint_vaccination_transition/v1/original_curated_figures.json"
    baseline.parent.mkdir(parents=True)
    baseline.write_text(json.dumps({"figures": {figure.relative_to(tmp_path).as_posix(): plot.sha256(figure)}}), encoding="utf-8")
    settings = SimpleNamespace(recovery={"original_manifest_path": "logs/joint_vaccination_transition/v1/local_manifest_before_submission.json"})
    originals, path = plot.curated_figures(settings)
    assert originals == {figure: plot.sha256(figure)} and path == baseline
    figure.write_bytes(b"tampered")
    with pytest.raises(RuntimeError, match="differs from original submission"):
        plot.curated_figures(settings)


def test_plot_uses_selected_config_tree_and_requires_all_hard_gates(monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition import configuration

    monkeypatch.setattr(plot, "ROOT", tmp_path)
    selected = tmp_path / "outputs/joint_vaccination_transition/v1_recovery1"
    selected.mkdir(parents=True)
    config = tmp_path / "config/experiments/joint_vaccination_transition_v1_recovery1.json"
    seen = []

    def load_settings(path):
        seen.append(path)
        return SimpleNamespace(output_root=selected, config_path=config, recovery=None)

    monkeypatch.setattr(configuration, "load_settings", load_settings)
    (selected / "input_manifest.json").write_text("{}\n", encoding="utf-8")
    (selected / "summary.csv.gz").write_bytes(b"unread until gates pass")
    digest = plot.sha256(selected / "input_manifest.json")
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": digest}
    (selected / "cells_validation.json").write_text(json.dumps(gate), encoding="utf-8")
    final = {**gate, "summary_sha256": plot.sha256(selected / "summary.csv.gz"), "cells_validation_sha256": plot.sha256(selected / "cells_validation.json")}
    (selected / "validation.json").write_text(json.dumps(final), encoding="utf-8")
    (selected / "preflight.json").write_text(json.dumps({**gate, "error_count": 1}), encoding="utf-8")
    with pytest.raises(ValueError, match="invalid plot source hard gate: preflight"):
        plot.render(72, config)
    assert seen == [config]
    assert not (tmp_path / "figures").exists()
    (selected / "preflight.json").write_text(json.dumps(gate), encoding="utf-8")

    def read_selected(path):
        assert path == selected / "summary.csv.gz"
        raise RuntimeError("selected recovery summary reached")

    monkeypatch.setattr(plot.pd, "read_csv", read_selected)
    with pytest.raises(RuntimeError, match="selected recovery summary reached"):
        plot.render(72, config)
