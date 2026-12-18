"""Compare withdrawal of the saved transitional NPI on day500 with day700."""
from __future__ import annotations

import json
import time

import numpy as np

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import load_config, save_case
from experiments.screening_transition_examples.scheduled_dynamics import advance_segment, initial_state


def check_withdraw500():
    config = load_config()
    base = owned(config["output_root"])
    metadata = json.loads(owned(base / "metadata.json").read_text(encoding="utf-8"))
    accepted = json.loads(owned(base / "validation.json").read_text(encoding="utf-8"))
    if accepted["error_count"] or record(base / "metadata.json") != accepted["metadata"]:
        raise ValueError("the baseline comparison is not accepted")
    for item in metadata["code_records"]:
        if record(item["path"]) != item:
            raise ValueError("the baseline dynamics/configuration changed")
    if code_sha256(owned(config["source_config"])) != metadata["source_code_sha256"]:
        raise ValueError("the frozen source model changed")
    output = owned("outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check")
    if output.exists():
        raise FileExistsError("preserve the existing day500 comparison")
    output.mkdir(parents=True)
    context = build_experiment_context(load_settings(owned(config["source_config"])), config["r0"])
    policy = metadata["policy"]
    started, cpu = time.perf_counter(), time.process_time()
    print("Simulating day500 withdrawal with inherited infection ages", flush=True)
    start = initial_state(context.model, .002)
    switch, initial, d0 = advance_segment(start, context.model, policy["initial_screening"], config, duration_days=200)
    withdraw, middle, d1 = advance_segment(switch, context.model, policy["transitional_screening"], config, duration_days=300)
    final, after, d2 = advance_segment(withdraw, context.model, np.zeros(4), config)
    for previous, following in ((initial, middle), (middle, after)):
        for key in ("cumulative", "susceptible", "infectious", "removed", "protected"):
            np.testing.assert_array_equal(previous[key][-1], following[key][0])
    for a in (initial, middle, after):
        np.testing.assert_allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1, atol=1e-12, rtol=0)
        if np.any(np.diff(a["cumulative"], axis=0) < -1e-12):
            raise ValueError("cumulative infections decreased")
    case = save_case(output, "transitional_npi", {"initial_npi": initial, "transitional_npi": middle, "post_withdrawal": after}, {"initial_npi": (start, switch), "transitional_npi": (switch, withdraw), "post_withdrawal": (withdraw, final)}, {"initial_npi": d0, "transitional_npi": d1, "post_withdrawal": d2}, context)
    baseline = metadata["cases"]["transitional_npi"]["final_cumulative_infections_fraction"]
    report = {"status": "complete", "error_count": 0, "source_metadata": record(base / "metadata.json"), "source_validation": record(base / "validation.json"), "check_source": record(__file__), "policy": policy, "withdraw_day": 500, "case": case, "infectious_at_withdrawal_per100000": float(1e5 * context.population_weights @ middle["infectious"][-1]), "open_reference_rt_at_withdrawal": float(after["rt_reference"][0]), "open_discrete_rt_at_withdrawal": float(after["rt_discrete"][0]), "cumulative_at_withdrawal_percent": float(100 * context.population_weights @ withdraw.cumulative), "final_cumulative_percent": 100 * case["final_cumulative_infections_fraction"], "baseline_day700_final_cumulative_percent": 100 * baseline, "extra_final_infections_percentage_points": 100 * (case["final_cumulative_infections_fraction"] - baseline), "elapsed_seconds": time.perf_counter() - started, "local_cpu_seconds": time.process_time() - cpu, "source_warnings_retained": metadata["source_warnings"]}
    write_json(output / "comparison.json", report)
    write_json("logs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/completion.json", {"status": "complete", "comparison": record(output / "comparison.json")})
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    check_withdraw500()
