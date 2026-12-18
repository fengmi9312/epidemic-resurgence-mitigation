"""Scope and evidence-safety counterexamples for objective threshold refinement."""
import numpy as np
import pandas as pd
import pytest

from exploration_pipeline.prototypes.screening_transition_objective_refinement import pilot_rows, select_scope, write_exact


def grid(rt):
    return pd.DataFrame({"r0_index": np.tile(np.arange(101), 101), "total_index": np.repeat(np.arange(101), 101), "r0": np.tile(np.linspace(1, 11, 101), 101), "buffer_rt_before": np.asarray(rt).ravel()})


def test_ring_includes_diagonals_but_not_second_neighbors():
    rt = np.full((101, 101), 2.0)
    rt[50, 50] = 1.2
    selected = select_scope(grid(rt))
    assert len(selected) == 9
    assert set(map(tuple, selected[["total_index", "r0_index"]].to_numpy())) == {(i, j) for i in (49, 50, 51) for j in (49, 50, 51)}
    assert selected.region.eq("core").sum() == 1


def test_corner_ring_does_not_wrap_to_other_edges():
    rt = np.full((101, 101), 2.0)
    rt[0, 0] = 1.6
    selected = select_scope(grid(rt))
    assert set(map(tuple, selected[["total_index", "r0_index"]].to_numpy())) == {(0, 0), (0, 1), (1, 0), (1, 1)}


def test_numerical_critical_plateau_is_not_a_supercritical_core():
    rt = np.full((101, 101), 1 + 5e-11)
    assert select_scope(grid(rt)).empty


def test_pilot_checks_both_sides_of_the_band():
    rt = np.broadcast_to(np.linspace(2, .5, 101)[:, None], (101, 101))
    pilot = pilot_rows(select_scope(grid(rt)))
    assert len(pilot) == 8
    assert not pilot.duplicated(["r0_index", "total_index"]).any()
    assert (pilot.buffer_rt_before > 1.6).any()
    assert (pilot.buffer_rt_before <= 1 + 1e-10).any()


def test_evidence_is_immutable(tmp_path):
    path = tmp_path / "cell.json"
    write_exact(path, {"value": 1})
    original = path.read_bytes()
    write_exact(path, {"value": 1})
    with pytest.raises(ValueError, match="overwrite"):
        write_exact(path, {"value": 2})
    assert path.read_bytes() == original


def test_evidence_cannot_enter_protected_data_directory():
    with pytest.raises(ValueError, match="protected"):
        write_exact("AnalysisData/forbidden_refinement_test.json", {"value": 1})
