"""Refined plots must retain original provenance and reject failed gates."""
import json
from types import SimpleNamespace

import pytest

from analysis_pipeline.script_tmp import plot_joint_vaccination_transition_refined as plot


def test_refined_plot_rejects_failed_or_mismatched_gate(tmp_path):
    path = tmp_path / "validation.json"
    binding = {"seed_summary_sha256": "seed"}
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": "manifest", **binding}
    path.write_text(json.dumps(gate), encoding="utf-8")
    assert plot._checked_gate(path, "manifest", binding) == gate
    for changed in ({"error_count": 1}, {"status": "invalid"}, {"manifest_sha256": "other"}, {"seed_summary_sha256": "other"}):
        path.write_text(json.dumps({**gate, **changed}), encoding="utf-8")
        with pytest.raises(ValueError):
            plot._checked_gate(path, "manifest", binding)


def test_refined_baseline_rejects_path_outside_owner(monkeypatch, tmp_path):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    unrelated = tmp_path / "unrelated.png"
    unrelated.write_bytes(b"original")
    with pytest.raises(ValueError, match="escapes"):
        plot._figure_hashes({"unrelated.png": plot.original.sha256(unrelated)}, tmp_path / "figures/tmp")


def test_refined_baseline_rejects_changed_content(monkeypatch, tmp_path):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    owner = tmp_path / "figures/tmp"
    owner.mkdir(parents=True)
    path = owner / "test.png"
    path.write_bytes(b"original")
    record = {path.relative_to(tmp_path).as_posix(): plot.original.sha256(path)}
    assert plot._figure_hashes(record, owner) == {path: record["figures/tmp/test.png"]}
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="differs"):
        plot._figure_hashes(record, owner)


def test_refined_plot_requires_exact_temporary_image_set(monkeypatch, tmp_path):
    monkeypatch.setattr(plot, "ROOT", tmp_path)
    curated = tmp_path / "curated.json"
    curated.write_text(json.dumps({"figures": {str(i): "hash" for i in range(35)}}), encoding="utf-8")
    monkeypatch.setattr(plot, "CURATED_BASELINE", curated)
    monkeypatch.setattr(plot, "_figure_hashes", lambda records, owner: {})
    logs = tmp_path / "logs"
    logs.mkdir()
    (logs / "original_tmp_figures.json").write_text(json.dumps({"figures": {}}), encoding="utf-8")
    with pytest.raises(ValueError, match="45 replaced"):
        plot.figure_baselines(SimpleNamespace(log_root=logs))
