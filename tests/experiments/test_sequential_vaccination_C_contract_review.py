"""Independent C identity counterexamples; saved metadata only, no model calls."""
from copy import deepcopy

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_C_rounds as c


@pytest.fixture
def saved(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("independent contract review must not execute science")
    for module, name in ((c, "source_context"), (c.opt, "solve_stage"), (c.opt, "audit_stage"), (c.rounds, "local_round"), (c.rounds, "rescue_round"), (c.rounds, "audit_final"), (c.certificates, "validate_certificate"), (c.grid, "direct_check")):
        monkeypatch.setattr(module, name, forbidden)
    original = c.read_pin
    plan = original(c.PLAN)
    overrides = {}
    def read(record):
        return deepcopy(overrides[record["path"]]) if record["path"] in overrides else original(record)
    monkeypatch.setattr(c, "read_pin", read)
    return original, plan, overrides


@pytest.mark.parametrize("damage", ["epoch_stage", "epoch_id", "epoch_duplicate", "signed_zero", "old_freeze_coverage"])
def test_accepted_B_bridge_cannot_be_replaced_after_gate(saved, damage):
    read, plan, overrides = saved
    pin = plan["new_B_saved_evidence"]["final_epoch"]
    value = read(pin)
    if damage == "epoch_stage": value["stage"] = "C"
    if damage == "epoch_id": value["epoch_id"] = "polish_0"
    if damage == "epoch_duplicate": value["cases"][-1] = deepcopy(value["cases"][0])
    if damage == "signed_zero":
        entry = next(x for x in value["cases"] if 0.0 in x["policy"][:8])
        entry["policy"][entry["policy"][:8].index(0.0)] = -0.0
        entry["policy_sha256"] = c.opt.array_sha256(entry["policy"])
    if damage == "old_freeze_coverage":
        pin = plan["old_calibration"]["sample_B_freeze"]
        value = read(pin)
        value["cases"][0]["coverage_sha256"] = "f" * 64
    overrides[pin["path"]] = value
    with pytest.raises(ValueError):
        c.prerequisite_inputs()


@pytest.mark.parametrize("damage", ["seed_epoch0", "search_limits", "source", "audit_source", "audit_search_pin", "audit_fixed_B", "drop_warning", "certificate_seed"])
def test_original_C_search_audit_and_history_identity_are_mandatory(saved, damage):
    read, plan, overrides = saved
    mapped = next(x for x in plan["case_mapping"] if x["kind"] == ("analytical" if damage == "certificate_seed" else "numerical"))
    pin = mapped["C_initial_audit_record"] if damage.startswith("audit_") else mapped["C_initial_record"]
    value = read(pin)
    if damage == "seed_epoch0": value["seed"] -= 200000033
    if damage == "search_limits": value["search_limits"]["de_repeats"] = 1
    if damage in ("source", "audit_source"): value["source_sha256"] = "f" * 64
    if damage == "audit_search_pin": value["calibration"]["search_record"] = mapped["C_initial_audit_record"]
    if damage == "audit_fixed_B": value["fixed_coverage_sha256"] = "f" * 64
    if damage == "drop_warning": value["warnings"] = []
    if damage == "certificate_seed": value["seed"] = 1
    overrides[pin["path"]] = value
    with pytest.raises(ValueError):
        c.prerequisite_inputs()


def test_actual_bridge_is_metadata_only_with_numeric_zero_budget(saved):
    old, cases, code = c.prerequisite_inputs()
    assert len(cases) == 29 and sum(x["kind"] == "numerical" for x in cases) == 17
    assert sum(x["kind"] == "analytical" for x in cases) == 12
    assert any(x["budget_index"] == 0 and x["kind"] == "numerical" for x in cases)
    assert old["source_identity"] and code
