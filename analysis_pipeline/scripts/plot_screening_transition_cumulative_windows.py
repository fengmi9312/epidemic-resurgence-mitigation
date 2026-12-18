"""Plot cumulative infections to day400 and day700, with NPI withdrawal on550."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import load_config

CACHE = owned("analysis_pipeline/logs/screening_transition_examples/matplotlib")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

from analysis_pipeline.scripts.screening_allocation_panels import AgeAllocation, SCREENING_AGE_LABELS, TIME_CURVE_BOUNDS, TIME_FIGURE_DPI, TIME_FIGURE_SIZE, add_allocation_panel, write_allocation_csv

DESTINATION = owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c")
DATA = owned("analysis_pipeline/outputs/screening_transition_examples/day400_withdraw550_day700_cumulative")
LOG = owned("analysis_pipeline/logs/screening_transition_examples/day400_withdraw550_day700_cumulative")
FILENAMES = ("screening_v6_cumulative_r0_3_vaccination_60day_cumulative_day400.png", "screening_v6_cumulative_r0_3_transitional_npi_withdraw550_cumulative_day700.png")


def checked_curves():
    from experiments.first_opt_screening_dynamics.configuration import code_sha256
    config = load_config(); base = owned(config["output_root"])
    npi = owned("outputs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700")
    a = json.loads(owned(base / "metadata.json").read_text(encoding="utf-8"))
    av = json.loads(owned(base / "validation.json").read_text(encoding="utf-8"))
    b = json.loads(owned(npi / "metadata.json").read_text(encoding="utf-8"))
    bv = json.loads(owned(npi / "validation.json").read_text(encoding="utf-8"))
    if av["error_count"] or bv["error_count"] or b["withdraw_day"] != 550 or b["end_day"] != 700:
        raise ValueError("the selected trajectories do not satisfy the requested window")
    if a["policy"] != b["policy"] or code_sha256(owned(config["source_config"])) != a["source_code_sha256"]:
        raise ValueError("the selected source policies or model identity differ")
    cases = (a["cases"]["vaccination_60d"], b["case"])
    bindings = [av["metadata"], bv["metadata"], b["source_metadata"], b["source_validation"], *a["code_records"], *b["code_records"]]
    for case in cases:
        bindings.extend([case["arrays"], case["curves"]])
    for item in bindings:
        if record(item["path"]) != item:
            raise ValueError("a selected curve source changed: " + item["path"])
    orders = (("initial_npi", "vaccination", "post_withdrawal"), ("initial_npi", "transitional_npi", "post_withdrawal"))
    weights = np.asarray(a["population_weights"])
    curves = []
    for case, order, limit in zip(cases, orders, (400, 700), strict=True):
        fields = {}
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as arrays:
            for phase in order:
                t = arrays[phase + "__time_days"]
                selected = t <= limit
                fields[phase] = {"time": t[selected], "cumulative": 100 * (arrays[phase + "__cumulative"][selected] @ weights)}
        expected = [(phase, float(t), float(c)) for phase, value in fields.items() for t, c in zip(value["time"], value["cumulative"], strict=True)]
        with owned(case["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
            actual = []
            for row in csv.DictReader(stream):
                if float(row["time_days"]) > limit:
                    break
                actual.append((row["phase"], float(row["time_days"]), float(row["cumulative_infections_percent"])))
        if len(actual) != len(expected) or any(row[0] != target[0] or not np.allclose(row[1:], target[1:], atol=1e-10, rtol=1e-12) for row, target in zip(actual, expected, strict=True)):
            raise ValueError("plotted window differs from its CSV/eight-age trajectory")
        for value in fields.values():
            if not np.isfinite(value["cumulative"]).all() or np.any(np.diff(value["cumulative"]) < -1e-10):
                raise ValueError("invalid cumulative infection curve")
        if fields[order[-1]]["time"][-1] != limit:
            raise ValueError("the plotted time window lacks its requested endpoint")
        curves.append(fields)
    if cases[0]["phase_times"]["vaccination"] != [200.0, 260.0] or cases[1]["phase_times"]["transitional_npi"] != [200.0, 550.0]:
        raise ValueError("the intervention times differ from the request")
    np.testing.assert_allclose(curves[0]["initial_npi"]["cumulative"], curves[1]["initial_npi"]["cumulative"], atol=1e-12, rtol=0)
    allocations = (AgeAllocation(tuple(a["age_labels"]), tuple(a["policy"]["vaccination_coverage"])), AgeAllocation(SCREENING_AGE_LABELS, tuple(b["policy"]["transitional_screening"])))
    return curves, [record(base / "metadata.json"), record(base / "validation.json"), record(npi / "metadata.json"), record(npi / "validation.json")], allocations


def render_curve(index, fields, allocation):
    vaccine = index == 0; limit = 400 if vaccine else 700
    colors = ("#246b97", "#248b71" if vaccine else "#d18b1f", "#c64b46")
    labels = ("Initial NPI", "60-day vaccination" if vaccine else "Transitional NPI", "NPI withdrawn")
    fig = plt.figure(figsize=TIME_FIGURE_SIZE)
    ax = fig.add_axes(TIME_CURVE_BOUNDS)
    for (phase, values), color, label in zip(fields.items(), colors, labels, strict=True):
        ax.plot(values["time"], values["cumulative"], color=color, lw=1.1, label=label)
        if phase != "initial_npi":
            ax.axvline(values["time"][0], color="#777777", lw=.3, ls="--")
    upper = float(10 * np.ceil(max(np.max(value["cumulative"]) for value in fields.values()) / 10))
    ticks = np.arange(0, upper + 1, 10 if upper <= 40 else 20)
    ax.set(xlabel="Time (days)", ylabel="Cumulative infections\n(% of population)", xlim=(0, limit), ylim=(0, upper))
    ax.xaxis.labelpad = 1.5; ax.yaxis.labelpad = 1.5
    ax.yaxis.label.set_y(.46)
    ax.set_yticks(ticks)
    ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.grid(axis="y", alpha=.18, lw=.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=5.0, length=1.4, width=.3, pad=1)
    ax.legend(loc="lower right", fontsize=4.5, handlelength=2.4, frameon=True, facecolor="white", edgecolor="none", framealpha=.95)
    allocation_record = add_allocation_panel(fig, allocation, ylabel="Vaccine\ncoverage (%)" if vaccine else "Transitional NPI\nintensity (%)", color=colors[1])
    allocation_record["source_field"] = "policy.vaccination_coverage" if vaccine else "policy.transitional_screening"
    allocation_record["unit"] = "doses per original age-group population, percent" if vaccine else "screening intensity, percent"
    handles, legend_labels = ax.get_legend_handles_labels()
    axes_record = {"bounds_in_figure": list(ax.get_position().bounds), "ylim": list(ax.get_ylim()), "yticks": ax.get_yticks().tolist(), "title_count": len(fig.texts) + int(bool(ax.get_title())), "legend_count": len(fig.legends) + int(ax.get_legend() is not None), "legend_labels": legend_labels, "curve_linewidths": [line.get_linewidth() for line in handles], "in_plot_text_count": len(ax.texts)}
    path = owned(DESTINATION / FILENAMES[index])
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=TIME_FIGURE_DPI, facecolor="white")
    finally:
        plt.close(fig)
    data_path = owned(DATA / ("vaccination_day400.csv" if vaccine else "transitional_withdraw550_day700.csv"))
    data_path.parent.mkdir(parents=True, exist_ok=True)
    with data_path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream); writer.writerow(("phase", "time_days", "cumulative_infections_percent"))
        for phase, values in fields.items():
            writer.writerows((phase, t, c) for t, c in zip(values["time"], values["cumulative"], strict=True))
    allocation_record["csv"] = write_allocation_csv(DATA / ("vaccination_allocation.csv" if vaccine else "transitional_npi_allocation.csv"), allocation)
    return record(path), record(data_path), axes_record, allocation_record


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(); curves, sources, allocations = checked_curves()
    if args.check_only:
        print(json.dumps({"status": "valid", "windows": [400, 700], "npi_withdraw_day": 550})); return
    receipt = owned(LOG / "plot_receipt.json")
    if receipt.exists() or DATA.exists() or any(owned(DESTINATION / name).exists() for name in FILENAMES):
        raise FileExistsError("preserve the existing cumulative-window figures and records")
    originals = [record(path) for path in DESTINATION.glob("*.png")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.0, "axes.labelsize": 6.0, "axes.linewidth": .3})
    started = datetime.now(timezone.utc).isoformat()
    rendered = [render_curve(i, values, allocation) for i, (values, allocation) in enumerate(zip(curves, allocations, strict=True))]
    if any(record(item["path"]) != item for item in originals):
        raise ValueError("a preserved image changed")
    result = {"status": "complete", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "sources": sources, "artifacts": [item[0] for item in rendered], "figure_data": [item[1] for item in rendered], "axes": [item[2] for item in rendered], "existing_curated_figures_unchanged": originals, "panels": ["cumulative_infections", "age_allocation"], "windows": [[0, 400], [0, 700]], "transitional_npi_days": [200, 550], "vaccination_days": [200, 260], "vaccine_delay_days": 0, "terminal_state_claimed_at_display_end": False, "pixels": [round(value * TIME_FIGURE_DPI) for value in TIME_FIGURE_SIZE], "figure_inches": list(TIME_FIGURE_SIZE), "dpi": TIME_FIGURE_DPI, "smoothing_applied": False, "simulation_invoked_by_plotter": False}
    result["allocation_panels"] = [item[3] for item in rendered]
    result["allocation_plotter"] = record(owned("analysis_pipeline/scripts/screening_allocation_panels.py"))
    previous = owned(LOG / "before_larger_fonts/plot_receipt.json")
    if previous.exists():
        result["previous_plot_receipt"] = record(previous)
    archived = owned(LOG / "retired_figures/manifest.json")
    if archived.exists():
        result["archived_figures_manifest"] = record(archived)
    restored = owned(LOG / "retired_figures/restoration_manifest.json")
    if restored.exists():
        result["restored_figures_manifest"] = record(restored)
    write_json(receipt, result)
    print(json.dumps({"status": "complete", "artifacts": result["artifacts"], "figure_data": result["figure_data"], "receipt": record(receipt)}), flush=True)


if __name__ == "__main__":
    main()
