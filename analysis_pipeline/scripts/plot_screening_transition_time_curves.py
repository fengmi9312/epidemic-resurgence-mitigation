"""Plot only epidemic time curves for vaccination and day500 NPI withdrawal."""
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
import numpy as np

DESTINATION = owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c")
LOG = owned("analysis_pipeline/logs/screening_transition_examples/day200_60d_withdraw500_time_curves")
COLORS = ("#246b97", "#d18b1f", "#a54c73")
FILENAMES = ("screening_v6_cumulative_r0_3_vaccination_60day_epidemic_curves.png", "screening_v6_cumulative_r0_3_transitional_npi_withdraw500_epidemic_curves.png")


def checked_sources():
    from experiments.first_opt_screening_dynamics.configuration import code_sha256
    config = load_config(); output = owned(config["output_root"])
    metadata = json.loads(owned(output / "metadata.json").read_text(encoding="utf-8"))
    validation = json.loads(owned(output / "validation.json").read_text(encoding="utf-8"))
    comparison_path = owned("outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/comparison.json")
    comparison = json.loads(comparison_path.read_text(encoding="utf-8"))
    if validation["error_count"] or comparison["error_count"] or comparison["status"] != "complete" or comparison["withdraw_day"] != 500:
        raise ValueError("both selected source trajectories must be accepted")
    if metadata["policy"] != comparison["policy"]:
        raise ValueError("the two cases use different source policies")
    if code_sha256(owned(config["source_config"])) != metadata["source_code_sha256"]:
        raise ValueError("the frozen source model changed")
    cases = [metadata["cases"]["vaccination_60d"], comparison["case"]]
    bindings = [validation["metadata"], comparison["source_metadata"], comparison["source_validation"], comparison["check_source"], *metadata["code_records"]]
    for case in cases:
        bindings.extend([case["arrays"], case["curves"]])
    for item in bindings:
        if record(item["path"]) != item:
            raise ValueError("a selected source artifact changed: " + item["path"])
    orders = [("initial_npi", "vaccination", "post_withdrawal"), ("initial_npi", "transitional_npi", "post_withdrawal")]
    weights = np.asarray(metadata["population_weights"])
    curves = []
    for case, order in zip(cases, orders, strict=True):
        selected = {phase: {key: [] for key in ("time", "incidence", "cumulative")} for phase in order}
        with owned(case["curves"]["path"]).open(encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                phase = selected[row["phase"]]
                phase["time"].append(float(row["time_days"]))
                phase["incidence"].append(float(row["incidence_per_100000_per_day"]))
                phase["cumulative"].append(float(row["cumulative_infections_percent"]))
        with np.load(owned(case["arrays"]["path"]), allow_pickle=False) as arrays:
            for phase, fields in selected.items():
                for key in fields:
                    fields[key] = np.asarray(fields[key])
                expected = {"time": arrays[phase + "__time_days"], "incidence": 1e5 * (arrays[phase + "__incidence_per_day"] @ weights), "cumulative": 100 * (arrays[phase + "__cumulative"] @ weights)}
                for key in fields:
                    if not np.isfinite(fields[key]).all() or not np.allclose(fields[key], expected[key], rtol=1e-12, atol=1e-10):
                        raise ValueError("CSV and age-resolved curve disagree: " + phase + "/" + key)
                if np.any(np.diff(fields["time"]) <= 0) or np.any(fields["incidence"] < 0) or np.any(np.diff(fields["cumulative"]) < -1e-10):
                    raise ValueError("invalid epidemic time curve")
        curves.append(selected)
    for key in curves[0]["initial_npi"]:
        if not np.array_equal(curves[0]["initial_npi"][key], curves[1]["initial_npi"][key]):
            raise ValueError("the two cases do not share their initial trajectory")
    if cases[0]["phase_times"]["vaccination"] != [200.0, 260.0] or cases[1]["phase_times"]["transitional_npi"] != [200.0, 500.0]:
        raise ValueError("the selected intervention times differ from the request")
    return cases, curves, [record(output / "metadata.json"), record(output / "validation.json"), record(comparison_path)]


def render_case(index, case, curves):
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.4), sharex=True)
    fig.subplots_adjust(left=.085, right=.98, bottom=.20, top=.72, wspace=.28)
    vaccine = index == 0
    title = "Vaccination on days 200–260, then NPI withdrawal" if vaccine else "Transitional NPI on days 200–500, then withdrawal"
    fig.suptitle(title, fontsize=12, y=.985)
    fig.text(.5, .895, r"US v6 · $R_0=3$ · initial screening 25%", ha="center", fontsize=9)
    labels = ("Initial NPI", "60-day vaccination" if vaccine else "Transitional NPI", "NPI withdrawn")
    colors = COLORS if vaccine else (COLORS[0], "#248b71", COLORS[2])
    for (phase, fields), label, color in zip(curves.items(), labels, colors, strict=True):
        x = fields["time"]
        axes[0].plot(x, np.where(fields["incidence"] > 0, fields["incidence"], np.nan), color=color, lw=1.6, label=label)
        axes[1].plot(x, fields["cumulative"], color=color, lw=1.6)
        if phase != "initial_npi":
            for ax in axes:
                ax.axvline(x[0], color="#777777", ls="--", lw=.7)
    axes[0].set(title="Daily incidence", ylabel="Infections per 100,000 per day", yscale="log")
    axes[1].set(title="Cumulative infections", ylabel="Population infected (%)", ylim=(0, None))
    axes[1].text(.97, .07, f"Final: {100 * case['final_cumulative_infections_fraction']:.3f}%", transform=axes[1].transAxes, ha="right", fontsize=8)
    end = case["phase_times"]["post_withdrawal"][-1]
    ticks = [tick for tick in (0, 200, 400, 1000, 10000, 100000) if tick <= end]
    for ax in axes:
        ax.set_xscale("symlog", linthresh=400, linscale=1.5)
        ax.set_xlim(0, end)
        ax.set_xticks(ticks, [str(tick) for tick in ticks])
        ax.set_xlabel("Time (days; linear to 400, then log)")
        ax.grid(axis="y", alpha=.18, lw=.5)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .84), ncol=3, fontsize=9, frameon=False)
    path = owned(DESTINATION / FILENAMES[index])
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=300, facecolor="white")
    finally:
        plt.close(fig)
    return record(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    cases, curves, sources = checked_sources()
    if args.check_only:
        print(json.dumps({"status": "valid", "selected_cases": 2, "transitional_withdraw_day": 500, "figures_created": 0})); return
    receipt = owned(LOG / "plot_receipt.json")
    if receipt.exists() or any(owned(DESTINATION / name).exists() for name in FILENAMES):
        raise FileExistsError("preserve existing time-curve images and receipt")
    originals = [record(path) for path in DESTINATION.glob("*.png")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
    started = datetime.now(timezone.utc).isoformat()
    artifacts = [render_case(index, case, data) for index, (case, data) in enumerate(zip(cases, curves, strict=True))]
    if any(record(item["path"]) != item for item in originals):
        raise ValueError("a previous curated image changed")
    result = {"status": "complete", "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "sources": sources, "artifacts": artifacts, "existing_curated_figures_unchanged": originals, "panels": ["daily_incidence", "cumulative_infections"], "pixels": [2700, 1020], "dpi": 300, "transitional_withdraw_day": 500, "vaccination_days": [200, 260], "smoothing_applied": False, "scientific_simulation_invoked": False}
    write_json(receipt, result)
    print(json.dumps({"status": result["status"], "artifacts": artifacts, "receipt": record(receipt)}), flush=True)


if __name__ == "__main__":
    main()
