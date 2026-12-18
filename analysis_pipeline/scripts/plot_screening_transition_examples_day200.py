"""Plot the continuous day200 switch and 60-day vaccination examples."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.screening_transition_examples.run_day200 import CASES, load_config, validate_saved

CACHE = owned("analysis_pipeline/logs/screening_transition_examples/matplotlib")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

DESTINATION = owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c")
FILENAMES = {"vaccination_60d": "screening_v6_cumulative_r0_3_day200_vaccination_60day_time_evolution.png", "transitional_npi": "screening_v6_cumulative_r0_3_day200_transitional_npi_time_evolution.png"}
COLORS = {"initial_npi": "#246b97", "vaccination": "#d18b1f", "transitional_npi": "#248b71", "post_withdrawal": "#a54c73"}
LABELS = {"initial_npi": "Initial NPI", "vaccination": "60-day vaccination", "transitional_npi": "Transitional NPI", "post_withdrawal": "NPI withdrawn"}


def render_case(name, metadata):
    case = metadata["cases"][name]
    with owned(case["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True)
    fig.subplots_adjust(left=.09, right=.97, bottom=.18, top=.82, hspace=.40, wspace=.32)
    title = "Vaccination on days 200–260, then NPI withdrawal" if name == "vaccination_60d" else "Transitional NPI from day 200, then withdrawal"
    fig.suptitle(title, fontsize=11, y=.985)
    fig.text(.5, .936, r"US v6 · $R_0=3$ · initial population-weighted screening 25%", ha="center", fontsize=8.5)
    for phase in CASES[name]:
        selected = [row for row in rows if row["phase"] == phase]
        x = np.array([float(row["time_days"]) for row in selected])
        color = COLORS[phase]
        incidence = np.array([float(row["incidence_per_100000_per_day"]) for row in selected])
        axes[0, 0].plot(x, np.where(incidence > 0, incidence, np.nan), color=color, lw=1.4, label=LABELS[phase])
        axes[0, 1].plot(x, [float(row["cumulative_infections_percent"]) for row in selected], color=color, lw=1.4)
        axes[1, 0].plot(x, [float(row["screening_total_percent"]) for row in selected], color="#246b97", lw=1.2)
        axes[1, 0].plot(x, [float(row["vaccine_coverage_equivalent_percent"]) for row in selected], color="#d18b1f", ls="--", lw=1.2)
        axes[1, 1].plot(x, [float(row["effective_reproduction_number"]) for row in selected], color=color, lw=1.4)
        for ax in axes.flat:
            ax.axvspan(x[0], x[-1], color=color, alpha=.045, linewidth=0)
            if phase != "initial_npi":
                ax.axvline(x[0], color="#777777", lw=.65, ls="--")
    axes[0, 0].set(title="Daily incidence (log scale)", ylabel="Infections per 100,000 per day", yscale="log")
    axes[0, 1].set(title="Cumulative infections", ylabel="Population infected (%)", ylim=(0, None))
    axes[0, 1].text(.97, .08, f"Final: {100 * case['final_cumulative_infections_fraction']:.3f}%", transform=axes[0, 1].transAxes, ha="right", fontsize=8, bbox={"facecolor": "white", "edgecolor": "none", "alpha": .8, "pad": 1})
    axes[1, 0].set(title="Intervention schedule", ylabel="Population-weighted total (%)", ylim=(0, None))
    axes[1, 0].plot([], [], color="#246b97", label="Screening")
    axes[1, 0].plot([], [], color="#d18b1f", ls="--", label="Vaccine coverage-equivalent")
    axes[1, 0].legend(fontsize=6.5, loc="best", frameon=False)
    axes[1, 1].set(title="Effective reproduction number", ylabel=r"$R_{\mathrm{eff}}$", ylim=(0, None))
    axes[1, 1].axhline(1, color="#444444", lw=.8, ls=":")
    for ax in axes.flat:
        ax.grid(axis="y", alpha=.18, lw=.5)
        ax.set_xlim(0, case["phase_times"]["post_withdrawal"][-1])
        if case["phase_times"]["post_withdrawal"][-1] > 2000:
            ax.set_xscale("symlog", linthresh=400, linscale=1.5)
            end = case["phase_times"]["post_withdrawal"][-1]
            ax.set_xticks([value for value in (0, 200, 400, 1000, 10000, 100000) if value <= end])
            ax.set_xticklabels([str(value) for value in (0, 200, 400, 1000, 10000, 100000) if value <= end])
        else:
            ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7)
    for ax in axes[1]:
        ax.set_xlabel("Time (days; linear to 400, then log)" if case["phase_times"]["post_withdrawal"][-1] > 2000 else "Time (days)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .903), ncol=3, fontsize=8, frameon=False)
    fig.text(.5, .102, "Continuous infection-age histories; no new seeds or cleared infectious tails.", ha="center", fontsize=7)
    note = "Original figure's vaccine allocation; 60-day dosing with original NPI retained." if name == "vaccination_60d" else "Original figure's transitional policy; withdrawal after two terminal windows."
    fig.text(.5, .065, note, ha="center", fontsize=7)
    fig.text(.5, .026, "Source policy warnings retained; numerical terminal times depend on stopping tolerances.", ha="center", fontsize=6.5, color="#666666")
    path = owned(DESTINATION / FILENAMES[name])
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=300, facecolor="white")
    finally:
        plt.close(fig)
    return record(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(); config = load_config(); output = owned(config["output_root"])
    validation = validate_saved()
    if validation != json.loads(owned(output / "validation.json").read_text(encoding="utf-8")):
        raise ValueError("saved validation differs from the checked schedule")
    if args.check_only:
        print(json.dumps({"status": "valid", "cases": 2, "figures_created": 0})); return
    receipt = owned("analysis_pipeline/logs/screening_transition_examples") / config["version"] / "plot_receipt.json"
    if receipt.exists() or any(owned(DESTINATION / path).exists() for path in FILENAMES.values()):
        raise FileExistsError("preserve existing schedule figures and receipt")
    originals = [record(path) for path in DESTINATION.glob("*.png")]
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8})
    started = datetime.now(timezone.utc).isoformat()
    artifacts = [render_case(name, metadata) for name in CASES]
    if any(record(item["path"]) != item for item in originals):
        raise ValueError("a previous curated image changed")
    result = {"status": "complete", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "metadata": record(output / "metadata.json"), "source_validation": record(output / "validation.json"), "artifacts": artifacts, "existing_curated_figures_unchanged": originals, "pixels": [2160, 1620], "dpi": 300, "smoothing_applied": False, "optimizer_invoked": False}
    write_json(receipt, result)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
