"""Simulate transitional NPI through day550 and the requested window to day700."""
from __future__ import annotations

import json
import time

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import load_config, save_case
from experiments.screening_transition_examples.scheduled_dynamics import advance_segment, initial_state

OUTPUT = "outputs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700"
LOG = "logs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700"


def run_window():
    config = load_config(); base = owned(config["output_root"])
    previous = json.loads(owned(base / "metadata.json").read_text(encoding="utf-8"))
    accepted = json.loads(owned(base / "validation.json").read_text(encoding="utf-8"))
    if accepted["error_count"] or record(base / "metadata.json") != accepted["metadata"]:
        raise ValueError("the source schedule is not accepted")
    for item in previous["code_records"]:
        if record(item["path"]) != item:
            raise ValueError("the pinned dynamics changed")
    if code_sha256(owned(config["source_config"])) != previous["source_code_sha256"]:
        raise ValueError("the source scientific identity changed")
    output = owned(OUTPUT)
    if output.exists():
        raise FileExistsError("preserve the existing day550/day700 window")
    settings = load_settings(owned(config["source_config"]))
    context = build_experiment_context(settings, config["r0"])
    policy = previous["policy"]
    output.mkdir(parents=True)
    started, cpu = time.perf_counter(), time.process_time()
    start = initial_state(context.model, settings.model.initial_infection)
    switch, initial, d0 = advance_segment(start, context.model, policy["initial_screening"], config, duration_days=200)
    withdraw, middle, d1 = advance_segment(switch, context.model, policy["transitional_screening"], config, duration_days=350)
    end, after, d2 = advance_segment(withdraw, context.model, np.zeros(4), config, duration_days=150)
    phases = {"initial_npi": initial, "transitional_npi": middle, "post_withdrawal": after}
    for a, b in ((initial, middle), (middle, after)):
        for key in ("time_days", "susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage"):
            np.testing.assert_array_equal(a[key][-1], b[key][0])
    for a in phases.values():
        if any(not np.isfinite(value).all() for value in a.values()) or np.any(np.diff(a["time_days"]) <= 0):
            raise ValueError("invalid fixed-window trajectory")
        np.testing.assert_allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(a["cumulative"], a["infectious"] + a["removed"], atol=1e-12, rtol=0)
        if np.any(np.diff(a["cumulative"], axis=0) < -1e-12) or np.any(a["vaccination_coverage"]) or np.any(a["protected"]):
            raise ValueError("invalid cumulative mass or unexpected vaccination")
    if end.time_days != 700 or np.any(after["screening_rates"]):
        raise ValueError("the day550 withdrawal/day700 horizon is incorrect")
    case = save_case(output, "transitional_npi", phases, {"initial_npi": (start, switch), "transitional_npi": (switch, withdraw), "post_withdrawal": (withdraw, end)}, {"initial_npi": d0, "transitional_npi": d1, "post_withdrawal": d2}, context)
    case["cumulative_at_day700_fraction"] = case.pop("final_cumulative_infections_fraction")
    metadata = {"schema_version": "1.0", "status": "complete_requested_window", "source_metadata": record(base / "metadata.json"), "source_validation": record(base / "validation.json"), "code_records": [record(path) for path in (__file__, "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py")], "source_code_sha256": previous["source_code_sha256"], "source_config": config["source_config"], "policy": policy, "population_weights": context.population_weights.tolist(), "age_labels": list(context.mixing.age_labels), "case": case, "withdraw_day": 550, "end_day": 700, "terminal_state_verified": False, "vaccination_delay_days": 0, "source_warnings_retained": previous["source_warnings"], "elapsed_seconds": time.perf_counter() - started, "local_cpu_seconds": time.process_time() - cpu}
    write_json(output / "metadata.json", metadata)
    validation = {"status": "valid_requested_window", "error_count": 0, "metadata": record(output / "metadata.json"), "phase_times": case["phase_times"], "samples": sum(len(a["time_days"]) for a in phases.values()), "terminal_state_verified": False}
    write_json(output / "validation.json", validation)
    write_json(owned(LOG) / "completion.json", {"status": "complete", "metadata": record(output / "metadata.json"), "validation": record(output / "validation.json")})
    print(json.dumps(validation), flush=True)


if __name__ == "__main__":
    run_window()
