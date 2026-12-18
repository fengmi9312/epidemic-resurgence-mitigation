"""Scientific contracts for the free-screening effectiveness exploration."""

import importlib.util
from pathlib import Path
import sys

import numpy as np
import pytest

from experiments.free_screening_dynamics.configuration import load_settings


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = PROJECT_ROOT / "exploration_pipeline" / "prototypes" / "20260909_us_free_screening_effectiveness_sweep.py"
SPEC = importlib.util.spec_from_file_location("free_screening_effectiveness_sweep", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
SWEEP = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = SWEEP
SPEC.loader.exec_module(SWEEP)


def test_grid_and_calibrated_scales_match_the_requested_effectiveness_levels():
    assert len(SWEEP.R0_VALUES) == 20
    assert SWEEP.R0_VALUES[0] == 1.0
    assert SWEEP.R0_VALUES[-1] == 11.0
    np.testing.assert_allclose(np.diff(SWEEP.R0_VALUES), 10.0 / 19.0, rtol=0.0, atol=1e-12)

    calibrations = SWEEP.calibrate_profiles(load_settings())
    assert [item.target_reduction_percent for item in calibrations] == [90, 80, 70, 60, 50]
    np.testing.assert_allclose(
        [item.weibull_scale_days for item in calibrations],
        [2.615385930989, 3.477820939284, 4.198179362914, 4.894062509791, 5.628903984656],
        rtol=0.0,
        atol=1e-11,
    )
    np.testing.assert_allclose([item.achieved_reduction_percent for item in calibrations], [90.0, 80.0, 70.0, 60.0, 50.0], rtol=0.0, atol=1e-10)


def test_checkpoint_specification_hashes_the_runner_and_every_input_file():
    settings = load_settings()
    specification, _digest = SWEEP._specification(settings, SWEEP.calibrate_profiles(settings))

    assert len(specification["exploration_code_sha256"]) == 64
    assert set(specification["input_files"]) == set(settings.input_paths)
    assert all(len(record["sha256"]) == 64 for record in specification["input_files"].values())


def test_single_instance_lock_rejects_a_second_runner(tmp_path):
    lock_path = tmp_path / "run.lock"
    with SWEEP._single_instance_lock(lock_path):
        with pytest.raises(RuntimeError, match="already active"):
            with SWEEP._single_instance_lock(lock_path):
                pass
