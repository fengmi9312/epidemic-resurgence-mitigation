"""Independent artifact gates for the two-stage time-evolution grid."""

import numpy as np

from experiments.age_contact_scale_rebound.dynamics_run import NUMERICS, _cell_record_errors, _digest, row_errors


def _valid_row():
    row = {"r0_index": 10, "scale_index": 60, "base_r0": 2.0, "contact_scale": 0.6, "contact_reduction": 0.4, "npi_on_r0": 1.2, "seed_fraction": 1e-8, "seed_mass_fraction": 7e-9, "reset_infectious_max": 1e-10}
    for phase, final in (("first", 0.3), ("second", 0.65)):
        row[f"{phase}_final_fraction"] = final
        row.update({f"{phase}_final_age_{age}_fraction": final for age in range(8)})
        row.update({f"{phase}_{key}": value for key, value in {"converged": True, "terminal_day": 250.0, "max_infectious": 1e-10, "previous_max_infectious": 2e-10, "window_increment": 1e-9, "previous_window_increment": 2e-9, "remaining_infections_bound": 5e-9, "previous_remaining_infections_bound": 6e-9, "rt": 0.8, "previous_rt": 0.81, "reference_rt": 0.8001, "successive_windows": 2}.items()})
    return row


def test_valid_row_accepts_reference_rt_above_one_but_not_dynamic_rt():
    row = _valid_row()
    row["second_reference_rt"] = 1.0002
    assert row_errors(row, np.full(8, 0.125)) == []
    row["second_rt"] = 1.0001
    assert "second remains supercritical" in row_errors(row, np.full(8, 0.125))


def test_both_windows_and_both_phases_must_converge():
    row = _valid_row()
    row["first_previous_window_increment"] = NUMERICS["increment_tolerance"]
    row["second_converged"] = False
    errors = row_errors(row, np.full(8, 0.125))
    assert "first cumulative tail exceeds tolerance" in errors
    assert "second did not converge" in errors


def test_seed_and_cumulative_state_mass_are_checked():
    row = _valid_row()
    row["second_final_age_0_fraction"] = 0.1
    row["seed_mass_fraction"] = 1e-8
    errors = row_errors(row, np.full(8, 0.125))
    assert "invalid cumulative infection bounds" in errors
    assert "seed mass mismatch" in errors
    assert "second weighted total mismatch" in errors


def test_small_current_infection_does_not_waive_future_tail_bound():
    row = _valid_row()
    row["second_previous_remaining_infections_bound"] = 2e-7
    errors = row_errors(row, np.full(8, 0.125))
    assert "second remaining-infections bound exceeds tolerance" in errors


def test_resume_requires_matching_provenance_and_coordinate():
    manifest = {"sha256": "current"}
    record = {"status": "complete", "manifest_sha256": "old", "row": _valid_row()}
    errors = _cell_record_errors(record, manifest, np.full(8, 0.125), (10, 61))
    assert "cell status or provenance mismatch" in errors
    assert "cell identity mismatch" in errors


def test_manifest_hash_is_order_independent():
    assert _digest({"a": 1, "b": 2}) == _digest({"b": 2, "a": 1})
