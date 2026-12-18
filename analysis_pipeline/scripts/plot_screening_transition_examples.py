"""Render the two checked v6 time-evolution examples beside their source plots."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import CASES, ROOT, load_config, owned, record, validate_artifacts, write_json

CACHE = owned("analysis_pipeline/logs/screening_transition_examples/matplotlib")
CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

DESTINATION = owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c")
LOG = owned("analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25")
COLORS = {"initial_npi": "#246b97", "vaccination": "#d18b1f", "transitional_npi": "#248b71", "post_withdrawal": "#a54c73"}
LABELS = {"initial_npi": "Initial NPI", "vaccination": "30-day vaccination", "transitional_npi": "Transitional NPI", "post_withdrawal": "NPI withdrawn"}
FILENAMES = {"vaccination_30d": "screening_v6_cumulative_r0_3_vaccination_30day_time_evolution.png", "transitional_npi": "screening_v6_cumulative_r0_3_transitional_npi_time_evolution.png"}


def read_curve(path):
    with owned(path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def render_case(name, rows, metadata, dpi):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True)
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.18, top=0.82, hspace=0.40, wspace=0.32)
    titles = {"vaccination_30d": "Minimum vaccination over30 days, then NPI withdrawal", "transitional_npi": "Transitional NPI without vaccination, then withdrawal"}
    fig.suptitle(titles[name].replace("over30", "over 30"), fontsize=11, y=0.985)
    fig.text(0.5, 0.936, r"US v6 · $R_0=3$ · initial population-weighted screening25%".replace("screening25", "screening 25"), ha="center", fontsize=8.5)
    case = metadata["cases"][name]
    for phase in CASES[name]:
        chosen = [r for r in rows if r["phase"] == phase]
        x = np.array([float(r["time_days"]) for r in chosen])
        color = COLORS[phase]
        incidence = np.array([float(r["incidence_per_100000_per_day"]) for r in chosen])
        axes[0, 0].plot(x, np.where(incidence > 0, incidence, np.nan), color=color, lw=1.4, label=LABELS[phase])
        axes[0, 1].plot(x, [float(r["cumulative_infections_percent"]) for r in chosen], color=color, lw=1.4)
        axes[1, 0].plot(x, [float(r["screening_total_percent"]) for r in chosen], color="#246b97", lw=1.2)
        axes[1, 0].plot(x, [float(r["vaccine_coverage_equivalent_percent"]) for r in chosen], color="#d18b1f", ls="--", lw=1.2)
        axes[1, 1].plot(x, [float(r["effective_reproduction_number"]) for r in chosen], color=color, lw=1.4)
        for ax in axes.flat:
            ax.axvspan(x[0], x[-1], color=color, alpha=0.045, linewidth=0)
            if phase != "initial_npi":
                ax.axvline(x[0], color="#777777", lw=0.65, ls="--")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_title("Daily incidence (log scale)")
    axes[0, 0].set_ylabel("Infections per100,000 per day".replace("per100", "per 100"))
    axes[0, 1].set_title("Cumulative infections")
    axes[0, 1].set_ylabel("Population infected (%)")
    axes[0, 1].set_ylim(bottom=0)
    axes[0, 1].text(0.97, 0.08, f"Final: {100 * case['final_cumulative_infections_fraction']:.3f}%", transform=axes[0, 1].transAxes, ha="right", fontsize=8)
    axes[1, 0].set_title("Intervention schedule")
    axes[1, 0].set_ylabel("Population-weighted total (%)")
    axes[1, 0].plot([], [], color="#246b97", label="Screening")
    axes[1, 0].plot([], [], color="#d18b1f", ls="--", label="Vaccine coverage-equivalent")
    axes[1, 0].legend(fontsize=6.5, loc="best", frameon=False)
    axes[1, 0].set_ylim(bottom=0)
    axes[1, 1].set_title("Effective reproduction number")
    axes[1, 1].set_ylabel(r"$R_{\mathrm{eff}}$")
    axes[1, 1].axhline(1, color="#444444", lw=0.8, ls=":")
    axes[1, 1].set_ylim(bottom=0)
    for ax in axes.flat:
        ax.grid(axis="y", alpha=0.18, lw=0.5)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7)
    for ax in axes[1]:
        ax.set_xlabel("Time (days)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.903), ncol=3, fontsize=8, frameon=False)
    config = metadata["config"]
    caption = f"Terminal-separated phases; later seed = {config['seed_fraction']:.0e} of remaining susceptibility."
    fig.text(0.5, 0.102, caption, ha="center", fontsize=7)
    note = "Fixed age proportions over30 days; configured vaccine efficacy90%." if name == "vaccination_30d" else "Saved transitional allocation retained until its independently checked terminal state."
    fig.text(0.5, 0.065, note.replace("over30", "over 30").replace("efficacy90", "efficacy 90"), ha="center", fontsize=7)
    fig.text(0.5, 0.026, "Source search warnings retained; finite searches do not certify global optimality.", ha="center", fontsize=6.5, color="#666666")
    path = owned(DESTINATION / FILENAMES[name])
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plt.close(fig)
    return record(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args()
    config = load_config(); output = owned(config["output_root"])
    validation = validate_artifacts(output)
    saved = json.loads(owned(output / "validation.json").read_text(encoding="utf-8"))
    if saved != validation or validation["error_count"] != 0:
        raise ValueError("saved trajectory acceptance does not match local checking")
    if args.check_only:
        print(json.dumps({"status": "valid", "cases": 2, "figures_created": 0})); return
    if args.dpi != 300:
        raise ValueError("these figures use the declared300-dpi canvas")
    receipt_path = owned(LOG / "plot_receipt.json")
    if receipt_path.exists() or any(owned(DESTINATION / name).exists() for name in FILENAMES.values()):
        raise FileExistsError("preserve existing figures and receipts")
    original_figures = [record(path) for path in DESTINATION.glob("*.png")]
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8})
    started = datetime.now(timezone.utc)
    artifacts = [render_case(name, read_curve(metadata["cases"][name]["curves"]["path"]), metadata, args.dpi) for name in CASES]
    for item in original_figures:
        if record(item["path"]) != item:
            raise ValueError("an existing curated image changed")
    result = {"status": "complete", "started_at_utc": started.isoformat(), "finished_at_utc": datetime.now(timezone.utc).isoformat(), "source_validation": record(output / "validation.json"), "metadata": record(output / "metadata.json"), "plotter": record(__file__), "artifacts": artifacts, "existing_curated_figures_unchanged": original_figures, "dpi": args.dpi, "pixels": [2160, 1620], "smoothing_applied": False, "optimizer_invoked": False}
    write_json(receipt_path, result)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
