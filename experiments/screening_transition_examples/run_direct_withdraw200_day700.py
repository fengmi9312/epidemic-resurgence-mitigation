"""Compute direct NPI withdrawal on day200, without vaccination or transition."""
from __future__ import annotations

import json
import time

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import load_config, save_case
from experiments.screening_transition_examples.scheduled_dynamics import advance_segment, initial_state

OUTPUT = "outputs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700"
LOG = "logs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700"


def run_direct_withdrawal():
    config = load_config(); base = owned(config["output_root"])
    source = json.loads(owned(base / "metadata.json").read_text(encoding="utf-8"))
    accepted = json.loads(owned(base / "validation.json").read_text(encoding="utf-8"))
    if accepted["error_count"] or record(base / "metadata.json") != accepted["metadata"]:
        raise ValueError("the common source trajectory is not accepted")
    for item in source["code_records"]:
        if record(item["path"]) != item:
            raise ValueError("the source dynamics or configuration changed")
    if code_sha256(owned(config["source_config"])) != source["source_code_sha256"]:
        raise ValueError("the frozen scientific source identity changed")
    output = owned(OUTPUT)
    if output.exists():
        raise FileExistsError("preserve the existing direct-withdrawal run")
    settings = load_settings(owned(config["source_config"]))
    context = build_experiment_context(settings, config["r0"])
    output.mkdir(parents=True)
    started, cpu = time.perf_counter(), time.process_time()
    print("Computing initial NPI through200, then direct withdrawal through700", flush=True)
    start = initial_state(context.model, settings.model.initial_infection)
    withdraw, initial, d0 = advance_segment(start, context.model, source["policy"]["initial_screening"], config, duration_days=200)
    end, after, d1 = advance_segment(withdraw, context.model, np.zeros(4), config, duration_days=500)
    phases = {"initial_npi": initial, "post_withdrawal": after}
    for key in ("time_days", "susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage"):
        np.testing.assert_array_equal(initial[key][-1], after[key][0])
    for values in phases.values():
        if any(not np.isfinite(a).all() for a in values.values()) or np.any(np.diff(values["time_days"]) <= 0):
            raise ValueError("invalid time trajectory")
        for key in ("susceptible", "infectious", "removed", "cumulative"):
            if np.any(values[key] < -1e-10) or np.any(values[key] > 1 + 1e-10):
                raise ValueError("epidemic fractions exceed physical bounds")
        np.testing.assert_allclose(values["susceptible"] + values["infectious"] + values["removed"] + values["protected"], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(values["cumulative"], values["infectious"] + values["removed"], atol=1e-12, rtol=0)
        if np.any(np.diff(values["cumulative"], axis=0) < -1e-12) or np.any(values["protected"]) or np.any(values["vaccination_coverage"]):
            raise ValueError("invalid cumulative mass or unexpected vaccination")
    if withdraw.time_days != 200 or end.time_days != 700 or np.any(after["screening_rates"]):
        raise ValueError("NPI must be completely withdrawn on200 and remain off through700")
    with np.load(owned(source["cases"]["vaccination_60d"]["arrays"]["path"]), allow_pickle=False) as baseline:
        for key in ("time_days", "cumulative", "infectious"):
            np.testing.assert_allclose(initial[key], baseline["initial_npi__" + key], atol=1e-12, rtol=0)
    case = save_case(output, "direct_withdrawal", phases, {"initial_npi": (start, withdraw), "post_withdrawal": (withdraw, end)}, {"initial_npi": d0, "post_withdrawal": d1}, context)
    case["cumulative_at_day700_fraction"] = case.pop("final_cumulative_infections_fraction")
    metadata = {"schema_version": "1.0", "status": "complete_requested_window", "source_metadata": record(base / "metadata.json"), "source_validation": record(base / "validation.json"), "source_config": config["source_config"], "source_code_sha256": source["source_code_sha256"], "code_records": [record(path) for path in (__file__, "experiments/screening_transition_examples/scheduled_dynamics.py", "experiments/screening_transition_examples/run_day200.py")], "r0": config["r0"], "initial_screening_total": config["initial_screening_total"], "initial_screening": source["policy"]["initial_screening"], "population_weights": context.population_weights.tolist(), "age_labels": list(context.mixing.age_labels), "case": case, "withdraw_day": 200, "end_day": 700, "vaccination_used": False, "transitional_npi_used": False, "added_infection_seed": False, "terminal_state_verified": False, "source_warnings_retained": source["source_warnings"], "elapsed_seconds": time.perf_counter() - started, "local_cpu_seconds": time.process_time() - cpu}
    write_json(output / "metadata.json", metadata)
    validation = {"status": "valid_requested_window", "error_count": 0, "metadata": record(output / "metadata.json"), "phase_times": case["phase_times"], "samples": sum(len(a["time_days"]) for a in phases.values()), "common_initial_trajectory_verified": True, "terminal_state_verified": False}
    write_json(output / "validation.json", validation)
    write_json(owned(LOG) / "completion.json", {"status": "complete", "metadata": record(output / "metadata.json"), "validation": record(output / "validation.json")})
    print(json.dumps(validation), flush=True)


if __name__ == "__main__":
    run_direct_withdrawal()
