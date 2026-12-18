"""Plot vaccination300-400, immediate transitional NPI and withdrawal800-1000."""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import curve_rows, owned, record, write_json
from experiments.sequential_vaccination_transition import time_examples_immediate_c as experiment

CACHE = owned("analysis_pipeline/logs/sequential_vaccination_transition/matplotlib")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, NullLocator
import numpy as np
import pandas as pd

from analysis_pipeline.scripts.screening_allocation_panels import AgeAllocation, SCREENING_AGE_LABELS, TIME_FIGURE_DPI, TIME_FIGURE_SIZE, write_allocation_csv


FIGURES = owned("figures/plots/sequential_vaccination_transition_v6_r0_2")
DATA = owned("analysis_pipeline/outputs/sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c")
LOG = owned("analysis_pipeline/logs/sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c")
POST_WITHDRAWAL_OBSERVATION_DAYS = 200
FIGURE_SCALE = 2.5
# Reduce both canvas dimensions by1.5 while retaining readable label sizes.
FIGURE_SIZE = (8.4 / 1.5, FIGURE_SCALE * TIME_FIGURE_SIZE[1] / 1.5)
TIME_CURVE_BOUNDS = (.12, .12, .50, .84)
COLORS = ("#246b97", "#248b71", "#d18b1f", "#c64b46")
LABELS = ("Initial NPI", "Vaccination", "Transitional NPI", "NPI withdrawn")


def checked_data():
    metadata = json.loads((experiment.OUTPUT / "metadata.json").read_text(encoding="utf-8"))
    saved_validation = json.loads((experiment.OUTPUT / "validation.json").read_text(encoding="utf-8"))
    completion = json.loads((experiment.LOG / "completion.json").read_text(encoding="utf-8"))
    if saved_validation["error_count"] != 0 or completion["status"] != "complete" or completion["metadata"] != record(experiment.OUTPUT / "metadata.json") or completion["validation"] != record(experiment.OUTPUT / "validation.json"):
        raise ValueError("time curves require the completed, zero-error data stage")
    for item in [metadata["source_points"], metadata["source_selection_receipt"], metadata["source_config"], *metadata["input_records"], *metadata["code_records"]]:
        if record(item["path"]) != item:
            raise ValueError("the saved model or policy source changed")
    if metadata.get("vaccination_start_day") != 300 or metadata.get("vaccination_days") != 100 or metadata.get("initial_phase_terminal_state_verified") is not False or metadata.get("post_vaccination_seed_fraction") != 10 / 100000 or metadata.get("additional_seed_at_withdrawal") is not False:
        raise ValueError("the current time figures require vaccination300-400 and one completion-time seed of10 per100000")
    if metadata.get("transitional_npi_start_day") != 400 or metadata.get("post_vaccination_wait_days") != 0:
        raise ValueError("transitional NPI must begin immediately after vaccination")
    cases = []
    weights = np.asarray(metadata["population_weights"])
    for objective, case in metadata["cases"].items():
        for key in ("arrays", "curves"):
            if record(case[key]["path"]) != case[key]:
                raise ValueError("the saved source trajectory changed")
        if case["phase_times"]["transitional_npi"] != [400, 800] or case["phase_times"]["post_withdrawal"] != [800, 1000]:
            raise ValueError("the prescribed400-800-1000 schedule differs")
        observation_end = case["phase_times"]["post_withdrawal"][0] + POST_WITHDRAWAL_OBSERVATION_DAYS
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as saved:
            phases = {phase: {key.split("__", 1)[1]: saved[key] for key in saved.files if key.startswith(phase + "__") and not key.endswith("_incoming")} for phase in experiment.PHASES}
        post = phases["post_withdrawal"]
        selected = post["time_days"] <= observation_end
        phases["post_withdrawal"] = {key: value[selected] for key, value in post.items()}
        if phases["post_withdrawal"]["time_days"][-1] != observation_end:
            raise ValueError("the saved source does not cover the full800-1000 observation")
        expected = pd.DataFrame(curve_rows(phases, weights, metadata["screening_weights"], metadata["ifr"], metadata["yll_per_infection"]))
        actual = pd.read_csv(owned(case["curves"]["path"]), float_precision="round_trip", nrows=len(expected))
        if actual.phase.tolist() != expected.phase.tolist():
            raise ValueError("saved curve phase order differs from the age arrays")
        np.testing.assert_allclose(actual.drop(columns="phase"), expected.drop(columns="phase"), atol=1e-10, rtol=1e-12)
        column = "cumulative_infections_percent" if objective == "cumulative_infections" else "natural_removal_deaths_per_100000"
        if np.any(np.diff(actual[column]) < -1e-10):
            raise ValueError("the cumulative time curve decreases")
        cases.append((objective, actual[["phase", "time_days", column]], case))
    return metadata, cases


def draw_allocation(fig, objective, allocation, bounds, color, ylabel, suffix):
    axis = fig.add_axes(bounds)
    percentages = 100 * np.asarray(allocation.fractions)
    upper = max(20, float(20 * np.ceil(np.max(percentages) / 20)))
    bars = axis.bar(np.arange(len(percentages)), percentages, width=.68, color=color)
    axis.set(xlabel="Age (years)", ylabel=ylabel, ylim=(0, upper))
    axis.set_xticks(np.arange(len(percentages)), allocation.age_labels)
    for label in axis.get_xticklabels():
        label.set_rotation(55)
        label.set_horizontalalignment("right")
    axis.set_yticks([0, upper / 2, upper])
    axis.tick_params(labelsize=3.0 * FIGURE_SCALE, length=.8 * FIGURE_SCALE, width=.23 * FIGURE_SCALE, pad=.8 * FIGURE_SCALE)
    axis.xaxis.label.set_size(3.6 * FIGURE_SCALE); axis.yaxis.label.set_size(3.6 * FIGURE_SCALE)
    axis.xaxis.labelpad = .6 * FIGURE_SCALE; axis.yaxis.labelpad = .6 * FIGURE_SCALE
    axis.spines[["top", "right"]].set_visible(False)
    for spine in axis.spines.values():
        spine.set_linewidth(.23 * FIGURE_SCALE)
    return {"age_labels": list(allocation.age_labels), "fractions": list(allocation.fractions), "bar_heights_percent": [bar.get_height() for bar in bars], "color": color, "csv": write_allocation_csv(DATA / f"{objective}_{suffix}.csv", allocation)}


def render_case(objective, frame, case, metadata):
    figure = plt.figure(figsize=FIGURE_SIZE)
    axis = figure.add_axes(TIME_CURVE_BOUNDS)
    column = frame.columns[-1]
    for phase, color, label in zip(experiment.PHASES, COLORS, LABELS, strict=True):
        rows = frame.loc[frame.phase == phase]
        axis.plot(rows.time_days, rows[column], color=color, linewidth=1.1 * FIGURE_SCALE, label=label)
        if phase != "initial_npi":
            axis.axvline(rows.time_days.iloc[0], color="#777777", linewidth=.3 * FIGURE_SCALE, linestyle="--")
    upper = 100.0 if objective == "deaths" else max(10, float(10 * np.ceil(frame[column].max() / 10)))
    tick_step = 25.0 if objective == "deaths" else max(10, float(10 * np.ceil(upper / 40)))
    ylabel = "Cumulative infections\n(% of population)" if objective == "cumulative_infections" else "Deaths\n(per 100,000 population)"
    end_day = float(frame.time_days.iloc[-1])
    axis.set(xlabel="Time (days)", ylabel=ylabel, xlim=(0, end_day), ylim=(0, upper))
    axis.xaxis.labelpad = .8 * FIGURE_SCALE; axis.yaxis.labelpad = .8 * FIGURE_SCALE
    axis.set_yticks(np.arange(0, upper + 1, tick_step))
    xscale = "linear"
    if end_day > 5000:
        axis.set_xscale("symlog", linthresh=1000, linscale=1)
        ticks = [value for value in (0, 500, 1000, 3000, 10000, 30000, 100000) if value < .75 * end_day]
        ticks.append(end_day)
        axis.set_xticks(ticks, [f"{value:g}" if value < 1000 else f"{value / 1000:.3g}k" for value in ticks])
        axis.xaxis.set_minor_locator(NullLocator())
        axis.set_xlabel("Time (days; linear ≤1000, log thereafter)", fontsize=3.6 * FIGURE_SCALE)
        xscale = "symlog_linear_to_day1000"
    else:
        axis.xaxis.set_major_locator(MultipleLocator(200 if end_day <= 1000 else 500))
    axis.tick_params(labelsize=3.6 * FIGURE_SCALE, length=1.4 * FIGURE_SCALE, width=.3 * FIGURE_SCALE, pad=FIGURE_SCALE)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=.18, linewidth=.2 * FIGURE_SCALE)
    axis.legend(loc="lower right", fontsize=3.2 * FIGURE_SCALE, handlelength=2.4, facecolor="white", edgecolor="none", framealpha=.95)
    policy = case["policy"]
    bars = [draw_allocation(figure, objective, AgeAllocation(tuple(metadata["age_labels"]), tuple(policy["vaccination_coverage"])), (.76, .68, .22, .28), COLORS[1], "Vaccine\ncoverage (%)", "vaccination_allocation"), draw_allocation(figure, objective, AgeAllocation(SCREENING_AGE_LABELS, tuple(policy["transitional_screening"])), (.76, .16, .22, .28), COLORS[2], "Transitional NPI\nintensity (%)", "transitional_allocation")]
    path = owned(FIGURES / f"v6_{objective}_r0_2_time_evolution.png")
    try:
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=TIME_FIGURE_DPI, facecolor="white", bbox_inches="tight", pad_inches=.01)
    finally:
        plt.close(figure)
    csv_path = owned(DATA / f"{objective}_curve.csv")
    frame.to_csv(csv_path, index=False, mode="x")
    return {"objective": objective, "figure": record(path), "pixels": list(plt.imread(path).shape[1::-1]), "figure_data": record(csv_path), "allocation_panels": bars, "window": [0, end_day], "post_withdrawal_observation_days": POST_WITHDRAWAL_OBSERVATION_DAYS, "withdrawal_day": case["phase_times"]["post_withdrawal"][0], "endpoint_is_terminal_state": False, "xscale": xscale, "ylim": [0, upper], "yticks": np.arange(0, upper + 1, tick_step).tolist(), "phase_colors": dict(zip(experiment.PHASES, COLORS, strict=True)), "legend_labels": [label for label in LABELS if not label.startswith("_")], "curve_column": column, "curve_endpoint": float(frame[column].iloc[-1])}


def main():
    metadata, cases = checked_data()
    if DATA.exists() or (LOG / "plot_receipt.json").exists():
        raise FileExistsError("preserve existing time-figure data and receipts")
    targets = [owned(FIGURES / f"v6_{objective}_r0_2_time_evolution.png") for objective, _, _ in cases]
    if any(path.exists() for path in targets):
        raise FileExistsError("preserve existing time figures")
    originals = [record(path) for path in FIGURES.glob("*.png")]
    DATA.mkdir(parents=True); LOG.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 4.4 * FIGURE_SCALE, "axes.labelsize": 4.4 * FIGURE_SCALE, "axes.linewidth": .3 * FIGURE_SCALE})
    started = datetime.now(timezone.utc).isoformat()
    artifacts = [render_case(objective, frame, case, metadata) for objective, frame, case in cases]
    if any(record(item["path"]) != item for item in originals):
        raise ValueError("a selected heatmap changed while drawing the time examples")
    receipt = {"status": "complete", "error_count": 0, "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "allocation_helper": record("analysis_pipeline/scripts/screening_allocation_panels.py"), "data_metadata": record(experiment.OUTPUT / "metadata.json"), "data_validation": record(experiment.OUTPUT / "validation.json"), "data_completion": record(experiment.LOG / "completion.json"), "artifacts": artifacts, "initial_intensity": .15, "vaccine_budget": .1, "canvas_pixels": [round(value * TIME_FIGURE_DPI) for value in FIGURE_SIZE], "dpi": TIME_FIGURE_DPI, "figure_scale": FIGURE_SCALE, "figure_size_inches": list(FIGURE_SIZE), "crop_to_content": True, "outer_padding_inches": .01, "simulation_invoked_by_plotter": False, "smoothing_applied": False, "transitional_npi_terminal_state_required": False, "post_withdrawal_terminal_state_required": False, "endpoint_is_terminal_state": False, "post_withdrawal_observation_days": POST_WITHDRAWAL_OBSERVATION_DAYS, "existing_heatmaps_unchanged": originals}
    receipt["vaccination_start_day"] = metadata["vaccination_start_day"]
    receipt["vaccination_days"] = metadata["vaccination_days"]
    receipt["post_vaccination_seed_fraction"] = metadata["post_vaccination_seed_fraction"]
    receipt["additional_seed_at_withdrawal"] = metadata["additional_seed_at_withdrawal"]
    receipt["transitional_npi_start_day"] = metadata["transitional_npi_start_day"]
    receipt["post_vaccination_wait_days"] = metadata["post_vaccination_wait_days"]
    if "tail_resume" in metadata:
        receipt["tail_resume"] = metadata["tail_resume"]
    receipt["seed_events"] = {objective: case["post_vaccination_seed"] for objective, case in metadata["cases"].items()}
    receipt["initial_phase_terminal_state_verified"] = False
    previous = owned(LOG / "before_reduction1p5/plot_receipt.json")
    if previous.exists():
        receipt["previous_plot_receipt"] = record(previous)
    write_json(LOG / "plot_receipt.json", receipt)
    print(json.dumps({"status": "complete", "artifacts": artifacts, "receipt": record(LOG / "plot_receipt.json")}), flush=True)


if __name__ == "__main__":
    main()
