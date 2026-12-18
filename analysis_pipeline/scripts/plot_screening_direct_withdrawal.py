"""Plot direct withdrawal through day500 with its initial NPI allocation."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples import run_direct_withdraw200_day700 as experiment
from experiments.screening_transition_examples.run import owned, record, write_json

CACHE = owned("analysis_pipeline/logs/screening_transition_examples/matplotlib")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

from analysis_pipeline.scripts.screening_allocation_panels import AgeAllocation, SCREENING_AGE_LABELS, TIME_CURVE_BOUNDS, TIME_FIGURE_DPI, TIME_FIGURE_SIZE, add_allocation_panel, write_allocation_csv

FIGURE = owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_direct_withdraw200_cumulative_day500.png")
DATA = owned("analysis_pipeline/outputs/screening_transition_examples/direct_withdraw200_day700_cumulative/curve.csv")
LOG = owned("analysis_pipeline/logs/screening_transition_examples/direct_withdraw200_day700_cumulative")


def checked_curve():
    from experiments.first_opt_screening_dynamics.configuration import code_sha256
    output = owned(experiment.OUTPUT)
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    validation = json.loads(owned(output / "validation.json").read_text(encoding="utf-8"))
    completion = json.loads(owned(experiment.LOG + "/completion.json").read_text(encoding="utf-8"))
    if validation["error_count"] or completion["status"] != "complete" or metadata["withdraw_day"] != 200 or metadata["end_day"] != 700 or metadata["vaccination_used"] or metadata["transitional_npi_used"]:
        raise ValueError("the direct-withdrawal data are not accepted")
    if code_sha256(owned(metadata["source_config"])) != metadata["source_code_sha256"]:
        raise ValueError("the source model identity changed")
    bindings = [validation["metadata"], completion["metadata"], completion["validation"], metadata["source_metadata"], metadata["source_validation"], *metadata["code_records"], metadata["case"]["arrays"], metadata["case"]["curves"]]
    for item in bindings:
        if record(item["path"]) != item:
            raise ValueError("a direct-withdrawal source changed: " + item["path"])
    weights = np.asarray(metadata["population_weights"])
    fields = {}
    with np.load(owned(metadata["case"]["arrays"]["path"]), allow_pickle=False) as arrays:
        for phase in ("initial_npi", "post_withdrawal"):
            fields[phase] = {"time": arrays[phase + "__time_days"], "cumulative": 100 * (arrays[phase + "__cumulative"] @ weights)}
            if np.any(arrays[phase + "__vaccination_coverage"]) or np.any(arrays[phase + "__protected"]):
                raise ValueError("the no-vaccine reference contains vaccine protection")
        if np.any(arrays["post_withdrawal__screening_rates"]):
            raise ValueError("NPI remains after the requested direct withdrawal")
    expected = [(phase, float(t), float(c)) for phase, values in fields.items() for t, c in zip(values["time"], values["cumulative"], strict=True)]
    with owned(metadata["case"]["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
        rows = [(row["phase"], float(row["time_days"]), float(row["cumulative_infections_percent"])) for row in csv.DictReader(stream)]
    if len(rows) != len(expected) or any(row[0] != target[0] or not np.allclose(row[1:], target[1:], rtol=1e-12, atol=1e-10) for row, target in zip(rows, expected, strict=True)):
        raise ValueError("CSV and eight-age cumulative trajectories differ")
    if metadata["case"]["phase_times"] != {"initial_npi": [0, 200], "post_withdrawal": [200, 700]}:
        raise ValueError("the direct-withdrawal time window differs from the request")
    for values in fields.values():
        if not np.isfinite(values["cumulative"]).all() or np.any(np.diff(values["time"]) <= 0) or np.any(np.diff(values["cumulative"]) < -1e-10):
            raise ValueError("invalid cumulative time curve")
    for phase, values in fields.items():
        selected = values["time"] <= 500
        fields[phase] = {name: value[selected] for name, value in values.items()}
    if fields["post_withdrawal"]["time"][-1] != 500:
        raise ValueError("the requested day500 display endpoint is absent")
    allocation = AgeAllocation(SCREENING_AGE_LABELS, tuple(metadata["initial_screening"]))
    return fields, [record(output / "metadata.json"), record(output / "validation.json"), record(experiment.LOG + "/completion.json")], allocation


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(); fields, sources, allocation = checked_curve()
    if args.check_only:
        print(json.dumps({"status": "valid", "withdraw_day": 200, "window": [0, 500], "source_window": [0, 700]})); return
    receipt = owned(LOG / "plot_receipt.json")
    if FIGURE.exists() or DATA.exists() or receipt.exists():
        raise FileExistsError("preserve the existing direct-withdrawal figure and records")
    originals = [record(path) for path in FIGURE.parent.glob("*.png")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.0, "axes.labelsize": 6.0, "axes.linewidth": .3})
    started = datetime.now(timezone.utc).isoformat()
    fig = plt.figure(figsize=TIME_FIGURE_SIZE)
    ax = fig.add_axes(TIME_CURVE_BOUNDS)
    for (phase, values), color, label in zip(fields.items(), ("#246b97", "#c64b46"), ("Initial NPI", "NPI withdrawn"), strict=True):
        ax.plot(values["time"], values["cumulative"], color=color, lw=1.1, label=label)
    ax.axvline(200, color="#777777", lw=.3, ls="--")
    upper = float(10 * np.ceil(max(np.max(v["cumulative"]) for v in fields.values()) / 10))
    ticks = np.arange(0, upper + 1, 10 if upper <= 40 else 20)
    ax.set(xlabel="Time (days)", ylabel="Cumulative infections\n(% of population)", xlim=(0, 500), ylim=(0, upper))
    ax.xaxis.labelpad = 1.5; ax.yaxis.labelpad = 1.5
    ax.yaxis.label.set_y(.46)
    ax.set_yticks(ticks); ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.grid(axis="y", alpha=.18, lw=.2); ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=5.0, length=1.4, width=.3, pad=1)
    ax.legend(loc="lower right", fontsize=4.5, handlelength=2.4, frameon=True, facecolor="white", edgecolor="none", framealpha=.95)
    allocation_record = add_allocation_panel(fig, allocation, ylabel="Initial NPI\nintensity (%)", color="#246b97")
    allocation_record.update({"source_field": "initial_screening", "unit": "screening intensity, percent"})
    axes_record = {"bounds_in_figure": list(ax.get_position().bounds), "xlim": list(ax.get_xlim()), "ylim": list(ax.get_ylim()), "yticks": ax.get_yticks().tolist(), "curve_linewidths": [line.get_linewidth() for line in ax.get_legend_handles_labels()[0]], "legend_labels": ax.get_legend_handles_labels()[1], "title_count": len(fig.texts) + int(bool(ax.get_title())), "in_plot_text_count": len(ax.texts)}
    try:
        with FIGURE.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=TIME_FIGURE_DPI, facecolor="white")
    finally:
        plt.close(fig)
    owned(DATA).parent.mkdir(parents=True, exist_ok=True)
    with DATA.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream); writer.writerow(("phase", "time_days", "cumulative_infections_percent"))
        for phase, values in fields.items():
            writer.writerows((phase, t, c) for t, c in zip(values["time"], values["cumulative"], strict=True))
    if any(record(item["path"]) != item for item in originals):
        raise ValueError("an existing figure changed")
    allocation_record["csv"] = write_allocation_csv(DATA.parent / "initial_npi_allocation.csv", allocation)
    result = {"status": "complete", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "allocation_plotter": record(owned("analysis_pipeline/scripts/screening_allocation_panels.py")), "sources": sources, "artifact": record(FIGURE), "figure_data": record(DATA), "axes": axes_record, "allocation_panel": allocation_record, "existing_curated_figures_unchanged": originals, "panels": ["cumulative_infections", "age_allocation"], "pixels": [round(value * TIME_FIGURE_DPI) for value in TIME_FIGURE_SIZE], "figure_inches": list(TIME_FIGURE_SIZE), "dpi": TIME_FIGURE_DPI, "withdraw_day": 200, "window": [0, 500], "source_window": [0, 700], "smoothing_applied": False, "simulation_invoked_by_plotter": False, "terminal_state_claimed": False}
    previous = owned(LOG / "before_larger_fonts/plot_receipt.json")
    if previous.exists():
        result["previous_plot_receipt"] = record(previous)
    write_json(receipt, result)
    print(json.dumps({"status": "complete", "artifact": result["artifact"], "receipt": record(receipt)}), flush=True)


if __name__ == "__main__":
    main()
