"""Shared contracts for the active formal screening profiles."""

from __future__ import annotations

import json
from pathlib import Path
import runpy

import pytest

from experiments import screening_profiles
from experiments.first_opt_screening_dynamics import configuration as first_configuration
from experiments.free_screening_dynamics import configuration as free_configuration
from experiments.second_opt_screening_dynamics import configuration as second_configuration


PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_ROOT = PROJECT_ROOT / "config" / "experiments"
PROFILE_CASES = (
    ("v5", 90, 2.6153859309891234),
    ("v6", 80, 3.477820939284191),
    ("v7", 70, 4.198179362913628),
)
STUDY_CASES = (
    ("free_screening_dynamics", free_configuration, 303),
    ("first_opt_screening_dynamics", first_configuration, 30_603),
    ("second_opt_screening_dynamics", second_configuration, 30_603),
)
ARCHIVED_VERSION_CASES = (
    *(("free_screening_dynamics", free_configuration, version) for version in ("v1", "v2", "v3", "v4")),
    *(("first_opt_screening_dynamics", first_configuration, version) for version in ("v1", "v2", "v3")),
    *(("second_opt_screening_dynamics", second_configuration, version) for version in ("v1", "v2", "v3")),
)


def _config_path(study: str, version: str) -> Path:
    return CONFIG_ROOT / f"{study}_{version}.json"


def _mutated_config(tmp_path: Path, source: Path, mutation) -> Path:
    raw = json.loads(source.read_text(encoding="utf-8"))
    mutation(raw)
    destination = tmp_path / source.name
    destination.write_text(json.dumps(raw), encoding="utf-8")
    return destination


def test_shared_profile_registry_and_defaults_are_exact():
    assert screening_profiles.DEFAULT_SCREENING_VERSION == "v5"
    assert tuple(screening_profiles.SCREENING_PROFILES) == ("v5", "v6", "v7")
    for version, reduction, scale in PROFILE_CASES:
        profile = screening_profiles.SCREENING_PROFILES[version]
        assert profile.effective_infectiousness_reduction_percent == reduction
        assert profile.weibull_shape == 3.0
        assert profile.weibull_scale_days == scale
    for _study, configuration, _cell_count in STUDY_CASES:
        assert configuration.DEFAULT_CONFIG_PATH.name.endswith("_v5.json")


def test_only_the_nine_active_screening_configs_remain_in_the_formal_catalogue():
    expected = {f"{study}_{version}.json" for study, _configuration, _cell_count in STUDY_CASES for version, _reduction, _scale in PROFILE_CASES}
    actual = {path.name for path in CONFIG_ROOT.glob("*screening_dynamics_v*.json")}
    assert actual == expected


@pytest.mark.parametrize(("study", "configuration", "expected_cell_count"), STUDY_CASES, ids=[case[0] for case in STUDY_CASES])
@pytest.mark.parametrize(("version", "reduction", "scale"), PROFILE_CASES, ids=[case[0] for case in PROFILE_CASES])
def test_every_study_loads_each_profile_with_isolated_artifact_roots(study, configuration, expected_cell_count, version, reduction, scale):
    path = _config_path(study, version)
    raw = json.loads(path.read_text(encoding="utf-8"))
    settings = configuration.load_settings(path)

    assert settings.name == study
    assert settings.version == version
    assert settings.config_path == path
    assert settings.expected_cell_count == expected_cell_count
    assert raw["study"]["effective_infectiousness_reduction_percent"] == reduction
    assert settings.screening.weibull_shape == 3.0
    assert settings.screening.weibull_scale_days == scale
    assert settings.output_root == PROJECT_ROOT / "outputs" / study / version
    assert settings.log_root == PROJECT_ROOT / "logs" / study / version


@pytest.mark.parametrize(("study", "configuration", "_expected_cell_count"), STUDY_CASES, ids=[case[0] for case in STUDY_CASES])
@pytest.mark.parametrize(("version", "_reduction", "_scale"), PROFILE_CASES, ids=[case[0] for case in PROFILE_CASES])
def test_every_study_rejects_a_profile_scale_mismatch(tmp_path, study, configuration, _expected_cell_count, version, _reduction, _scale):
    path = _mutated_config(tmp_path, _config_path(study, version), lambda raw: raw["screening"].__setitem__("weibull_scale_days", raw["screening"]["weibull_scale_days"] + 0.1))
    with pytest.raises(ValueError, match=f"shape/scale for {version}"):
        configuration.load_settings(path)


@pytest.mark.parametrize(("study", "configuration", "_expected_cell_count"), STUDY_CASES, ids=[case[0] for case in STUDY_CASES])
@pytest.mark.parametrize(("version", "_reduction", "_scale"), PROFILE_CASES, ids=[case[0] for case in PROFILE_CASES])
def test_every_study_rejects_a_target_reduction_mismatch(tmp_path, study, configuration, _expected_cell_count, version, _reduction, _scale):
    path = _mutated_config(
        tmp_path,
        _config_path(study, version),
        lambda raw: raw["study"].__setitem__("effective_infectiousness_reduction_percent", raw["study"]["effective_infectiousness_reduction_percent"] - 1),
    )
    with pytest.raises(ValueError, match=f"effective_infectiousness_reduction_percent for {version}"):
        configuration.load_settings(path)


@pytest.mark.parametrize(("study", "configuration", "archived_version"), ARCHIVED_VERSION_CASES, ids=[f"{case[0]}-{case[2]}" for case in ARCHIVED_VERSION_CASES])
def test_every_archived_version_is_rejected(tmp_path, study, configuration, archived_version):
    archived = _mutated_config(tmp_path, _config_path(study, "v5"), lambda raw: raw["study"].__setitem__("version", archived_version))
    with pytest.raises(ValueError, match="one of"):
        configuration.load_settings(archived)


@pytest.mark.parametrize(("study", "configuration", "_expected_cell_count"), STUDY_CASES, ids=[case[0] for case in STUDY_CASES])
def test_every_study_rejects_cross_version_artifact_roots(tmp_path, study, configuration, _expected_cell_count):
    def point_v5_at_v6(raw):
        raw["artifacts"]["output_root"] = f"outputs/{study}/v6"
        raw["artifacts"]["log_root"] = f"logs/{study}/v6"

    mismatched_roots = _mutated_config(tmp_path, _config_path(study, "v5"), point_v5_at_v6)
    with pytest.raises(ValueError, match=f"matching {study}"):
        configuration.load_settings(mismatched_roots)


def test_analysis_selectors_expose_only_the_active_screening_profiles():
    free_plot = runpy.run_path(str(PROJECT_ROOT / "analysis_pipeline" / "scripts" / "plot_free_intervention_final_states.py"))
    fixed_plot = runpy.run_path(str(PROJECT_ROOT / "analysis_pipeline" / "scripts" / "plot_first_opt_dynamics_heatmaps.py"))

    assert free_plot["DEFAULT_SCREENING_VERSION"] == "v5"
    assert free_plot["SCREENING_VERSIONS"] == ("v5", "v6", "v7")
    with pytest.raises(ValueError, match="must be one of"):
        free_plot["render_figure"](Path("unused"), Path("unused"), "v4", Path("unused"), 300)

    studies = fixed_plot["STUDIES"]
    assert tuple(studies) == ("closure", "screening_v5", "screening_v6", "screening_v7")
    for version, reduction, scale in PROFILE_CASES:
        study = studies[f"screening_{version}"]
        assert study.first_opt_study == f"first_opt_screening_dynamics/{version}"
        assert study.second_opt_study == f"second_opt_screening_dynamics/{version}"
        assert study.output_prefix == f"first_opt_screening_dynamics_{version}"
        assert f"{reduction}%" in study.profile_label
        assert f"{scale:.4f}" in study.profile_label
