from pathlib import Path

import numpy as np

from experiments.screening_penalty_r0_sweep.configuration import DEFAULT_CONFIG, PENALTIES, code_manifest, input_manifest, load_settings


def test_formal_terminal_sweep_grid_and_artifact_contract():
    settings = load_settings(DEFAULT_CONFIG)

    assert settings.version == "v6"
    assert settings.penalties == PENALTIES
    assert settings.expected_cell_count == 101
    assert settings.expected_policy_count_per_cell == 63
    assert np.allclose(settings.r0_values, np.linspace(1.0, 11.0, 101), rtol=0.0, atol=1e-12)
    assert settings.output_root.as_posix().endswith("outputs/screening_penalty_r0_sweep/v6")
    assert settings.log_root.as_posix().endswith("logs/screening_penalty_r0_sweep/v6")
    assert settings.cell_directory(0).name == "r0_010"
    assert settings.cell_directory(100).name == "r0_110"


def test_terminal_sweep_provenance_covers_inputs_and_pipeline():
    settings = load_settings(DEFAULT_CONFIG)
    inputs = input_manifest(settings)
    code = code_manifest(settings.config_path)

    root = DEFAULT_CONFIG.parents[2]
    base_config = settings.base.config_path.relative_to(root).as_posix()

    assert len(inputs) == len(settings.base.input_paths) + 1
    assert inputs["base_configuration"]["path"] == base_config
    assert all(len(record["sha256"]) == 64 and Path(record["path"]).name for record in inputs.values())
    assert base_config in code
    assert "experiments/screening_penalty_r0_sweep/configuration.py" in code
    assert "experiments/screening_penalty_r0_sweep/run.py" in code
    assert "experiments/screening_penalty_case_study/terminal_sweep.py" in code
    assert "experiments/screening_penalty_case_study/optimization.py" in code
    assert "experiments/free_screening_dynamics/model.py" in code
