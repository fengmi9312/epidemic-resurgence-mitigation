"""Render the v6/R0=2 rebound comparison figures."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from itertools import combinations
import json
import os

from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.sequential_vaccination_transition import time_comparisons as experiment

os.environ["MPLCONFIGDIR"] = str(owned("analysis_pipeline/logs/sequential_vaccination_transition/matplotlib"))

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.scripts import plot_sequential_v6_r0_2_selected as selected
from analysis_pipeline.scripts import plot_sequential_v6_r0_2_time_examples as time_plot
from analysis_pipeline.scripts.screening_allocation_panels import AgeAllocation, SCREENING_AGE_LABELS, write_allocation_csv


FIGURES = selected.FIGURES
DATA = owned("analysis_pipeline/outputs/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1")
LOG = owned("analysis_pipeline/logs/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1")
STACKED_REVIEW = owned(LOG.parent / "stacked_ylabel_spacing_20261108/v1/render_review.json")
MAIN_PANEL_SIZE = 2.10
SLICE_BUDGETS = (0, 10, 20)


def image_size(path):
    with Image.open(owned(path)) as image:
        return image.size


def comparison_grid(frame, point, records):
    accepted = {item["path"]: item for item in records}
    directory = owned(point["source_row"]["path"]).parent
    extra = []
    for total in range(101):
        path = owned(directory / f"row_{total:03d}.json.gz")
        current = record(path)
        if accepted.get(current["path"]) != current:
            raise ValueError("comparison row is outside the accepted compact grid")
        row = selected.read_json(path)
        zero = row["cells"][0]["vaccine_only"]
        if row["cells"][0]["vaccine_budget"] != 0 or np.any(zero["coverage8"]) or np.any(zero["protected8"]) or np.any(zero["screening4"]) or zero["npi_total"] != 0:
            raise ValueError("the no-additional-intervention control must be the zero-budget B result")
        for budget, cell in enumerate(row["cells"]):
            extra.append({"total_index": total, "budget_index": budget, "direct_withdrawal_final": zero["objective_per_capita"], "vaccine_only_final": cell["vaccine_only"]["objective_per_capita"]})
    combined = frame.merge(pd.DataFrame(extra), on=["total_index", "budget_index"], validate="one_to_one", sort=False)
    for name in frame.columns:
        np.testing.assert_array_equal(combined[name], frame[name])
    if len(combined) != 10201 or not np.isfinite(combined[["direct_withdrawal_final", "vaccine_only_final"]]).all().all():
        raise ValueError("comparison heatmaps are incomplete or nonfinite")
    if not combined.groupby("total_index").direct_withdrawal_final.nunique().eq(1).all():
        raise ValueError("unused vaccine budget must not change the direct-withdrawal control")
    return combined


def heatmap_specs(objective, frame, limits):
    factor, unit = selected.plot.UNITS[objective]
    keys = ("direct_withdrawal_final", "vaccine_only_final", "sequential_final")
    maximum = factor * float(frame[list(keys)].to_numpy().max())
    upper = 100 if objective == "cumulative_infections" else float(50 * np.ceil(maximum / 50))
    burden_norm = Normalize(0, upper)
    specs = [(factor * frame[key].to_numpy().reshape(101, 101), title, unit, "magma", burden_norm) for key, title in zip(keys, ("Direct withdrawal", "Vaccination only", "Vaccination + transitional NPI"), strict=True)]
    specs += [(frame[key].to_numpy().reshape(101, 101), title, "Contact preference (pp)", "RdBu_r", TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])) for key, title in (("sequential_vaccine_preference_pp", "Vaccine allocation"), ("sequential_npi_preference_pp", "NPI allocation"))]
    return specs, upper


def draw_comparison_heatmap_panel(fig, axis, bar_axis, spec, frame, *, label_size, tick_size, show_budget_labels, wrap_colorbar=False):
    values, title, unit_label, cmap, norm = spec
    raster = axis.pcolormesh(np.arange(101), np.arange(101), values, shading="nearest", cmap=cmap, norm=norm, rasterized=True)
    selected.plot.draw_threshold(axis, frame)
    axis.set(xlim=(0, 100), ylim=(0, 100), xticks=range(0, 101, 25), yticks=range(0, 101, 25))
    axis.set_title(title, fontsize=label_size, pad=4)
    axis.set_xlabel("Initial screening intensity (%)", fontsize=label_size, labelpad=3)
    if show_budget_labels:
        axis.set_ylabel("Vaccine budget B\n(% coverage equivalent)", fontsize=label_size, labelpad=3)
    axis.tick_params(labelsize=tick_size, length=2, width=.6, pad=2, labelleft=show_budget_labels)
    colorbar = fig.colorbar(raster, cax=bar_axis)
    if wrap_colorbar:
        unit_label = unit_label.replace(" (", "\n(").replace(" per ", "\nper ")
    colorbar.set_label(unit_label, fontsize=tick_size, labelpad=1.5)
    colorbar.ax.tick_params(labelsize=tick_size, length=2, width=.6, pad=2)


def draw_heatmap(objective, frame, limits, *, data_root=DATA):
    data_root = owned(data_root)
    original = owned(FIGURES / f"v6_{objective}_r0_2.png")
    width, _ = image_size(original)
    specs, upper = heatmap_specs(objective, frame, limits)
    figure_width, figure_height = width / 240, 3.7
    fig = plt.figure(figsize=(figure_width, figure_height))
    left_margin, right_allowance = .55, .60
    control_size, main_size, row_gap, bottom_margin = 1.35, MAIN_PANEL_SIZE, .50, .32
    control_gap = 1.25
    column_gap = (figure_width - left_margin - right_allowance - control_size - control_gap - 3 * main_size) / 2
    main_bottom = bottom_margin + (2 * control_size + row_gap - main_size) / 2
    positions = [(left_margin, bottom_margin + control_size + row_gap, control_size), (left_margin, bottom_margin, control_size)]
    positions += [(left_margin + control_size + control_gap + index * (main_size + column_gap), main_bottom, main_size) for index in range(3)]
    for index, spec in enumerate(specs):
        left, bottom, panel_width = positions[index]
        label_size, tick_size = (7, 6.5) if index < 2 else (8.5, 7.5)
        axis = fig.add_axes((left / figure_width, bottom / figure_height, panel_width / figure_width, panel_width / figure_height))
        bar_axis = fig.add_axes(((left + panel_width + .055) / figure_width, bottom / figure_height, .055 / figure_width, panel_width / figure_height))
        draw_comparison_heatmap_panel(fig, axis, bar_axis, spec, frame, label_size=label_size, tick_size=tick_size,
                                      show_budget_labels=index < 3, wrap_colorbar=index < 2)
    path = owned(FIGURES / f"v6_{objective}_r0_2_rebound_comparison.png")
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=240, facecolor="white")
    finally:
        plt.close(fig)
    if image_size(path)[0] != width:
        raise ValueError("comparison heatmap width differs from the original")
    csv = owned(data_root / f"{objective}_heatmap.csv")
    csv.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(csv, index=False, mode="x")
    return {"objective": objective, "figure": record(path), "pixels": list(image_size(path)), "width_reference": record(original), "figure_data": record(csv), "burden_scale": [0, upper], "preference_scale": [-limits["preference"], limits["preference"]], "panels": [spec[1] for spec in specs], "panel_layout": "two stacked controls at left, three larger panels in one row at right", "panel_rows": 2, "panel_columns": 4, "control_panel_size_inches": [control_size, control_size], "main_panel_size_inches": [main_size, main_size], "direct_withdrawal_source": "accepted zero-budget vaccine-only B result, repeated across unused vaccine budgets", "vaccine_only_source": "accepted B result at each grid coordinate", "smoothing": False}


def draw_budget_slice_comparison(objective, frame, limits, path, width_reference):
    specs, upper = heatmap_specs(objective, frame, limits)
    dpi = 240
    reference_width, _ = image_size(width_reference)
    height_pixels = 953
    figure_width = reference_width / dpi
    fig = plt.figure(figsize=(figure_width, height_pixels / dpi), dpi=dpi)
    # The line plot is centered above the two allocation panels.
    positions = ((150, 552, 330, 330), (150, 91, 330, 330), (795, 161.5, 650, 650),
                 (1740, 91, 330, 330), (2335, 91, 330, 330), (1927.5, 552, 550, 330))
    axes = [fig.add_axes((x / reference_width, y / height_pixels, width / reference_width, height / height_pixels))
            for x, y, width, height in positions]
    colorbar_axes = {}
    for index, (axis, spec) in enumerate(zip(axes[:-1], specs, strict=True)):
        pos = axis.get_position()
        bar = fig.add_axes((pos.x1 + .055 / figure_width, pos.y0, .055 / figure_width, pos.height))
        colorbar_axes[axis] = bar
        main_panel = index == 2
        draw_comparison_heatmap_panel(fig, axis, bar, spec, frame, label_size=8.5 if main_panel else 7.5,
                                      tick_size=7.5 if main_panel else 6.6, show_budget_labels=True, wrap_colorbar=index < 2)
        if main_panel:
            axis.title.set_fontsize(9.5)

    axis = axes[-1]
    sequential_values = specs[2][0]
    screening = np.arange(101)
    minimum_budget = 100 * frame.loc[frame.budget_index.eq(0), "vmin"].to_numpy()
    if not np.isfinite(minimum_budget).all():
        raise ValueError("budget slice markers require a finite minimum-vaccine curve")
    intersections = []
    for budget, color, linestyle in zip(SLICE_BUDGETS, ("#0072B2", "#D55E00", "#009E73"), ("-", "--", "-."), strict=True):
        values = sequential_values[budget, :]
        axis.plot(screening, values, color=color, linestyle=linestyle, lw=1.2, label=rf"$B={budget}\%$")
        crossing, = np.flatnonzero((minimum_budget[:-1] <= budget) & (minimum_budget[1:] > budget))
        segment = slice(crossing, crossing + 2)
        # Match the intersections on the existing straight plot segments.
        intensity = float(np.interp(budget, minimum_budget[segment], screening[segment]))
        burden = float(np.interp(intensity, screening[segment], values[segment]))
        axis.plot(intensity, burden, marker="o", linestyle="none", markersize=4.4, markerfacecolor="white",
                  markeredgecolor=color, markeredgewidth=1., zorder=5)
        intersections.append({"budget_percent": budget, "initial_screening_percent": intensity, "final_burden": burden,
                              "screening_bracket_percent": screening[segment].tolist()})
    axis.set(xlim=(0, 100), ylim=(0, upper), xticks=range(0, 101, 25))
    axis.set_title("Vaccine-budget slices", fontsize=8.5, pad=4)
    axis.set_xlabel(r"Initial screening intensity $U$ (%)", fontsize=8.5, labelpad=3)
    unit_label = specs[2][2].replace(" (", "\n(").replace(" per ", "\nper ")
    axis.set_ylabel(unit_label, fontsize=8.5, labelpad=3)
    axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axis.tick_params(labelsize=7.5, length=2, width=.6, pad=2)
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#e2e6ea", linewidth=.45)
    handles, labels = axis.get_legend_handles_labels()
    marker_key = Line2D([], [], marker="o", linestyle="none", markersize=4.4, markerfacecolor="white",
                        markeredgecolor="#333333", markeredgewidth=1.)
    axis.legend([*handles, marker_key], [*labels, r"$U_{\mathrm{crit}}(B)$"], loc="upper right", fontsize=7.5,
                frameon=False, handlelength=2.4, borderaxespad=.35)

    try:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        panel_pixels, panel_bounds = {}, {}
        for panel, (_, _, width, height) in zip(axes, positions, strict=True):
            title = panel.get_title()
            bounds = panel.get_tightbbox(renderer)
            if panel in colorbar_axes:
                bounds = Bbox.union([bounds, colorbar_axes[panel].get_tightbbox(renderer)])
            if not all(fig.bbox.contains(x, y) for x, y in bounds.get_points()):
                raise ValueError(f"panel {title} extends beyond the canvas: {bounds.extents}")
            np.testing.assert_allclose((panel.bbox.width, panel.bbox.height), (width, height), rtol=0, atol=1e-8)
            panel_pixels[title] = [width, height]
            panel_bounds[title] = bounds
        for (title, bounds), (other_title, other_bounds) in combinations(panel_bounds.items(), 2):
            if bounds.overlaps(other_bounds):
                raise ValueError(f"panels {title} and {other_title} overlap")
        with owned(path).open("xb") as stream:
            fig.savefig(stream, format="png", dpi=dpi, facecolor="white",
                        metadata={"Description": "Sequential v6, R0=2. Lines show exact budget rows. Open circles mark the minimum-budget curve crossings."})
    finally:
        plt.close(fig)
    pixels = image_size(path)
    if pixels != (reference_width, height_pixels):
        raise ValueError("the budget-slice canvas differs from the requested dimensions")
    return {"objective": objective, "figure": record(path), "pixels": list(pixels), "panel_pixels": panel_pixels,
            "burden_scale": [0, upper], "preference_scale": [-limits["preference"], limits["preference"]],
            "budgets_percent": list(SLICE_BUDGETS), "slice_points_per_budget": len(screening),
            "minimum_budget_intersections": intersections}


def render_budget_slice_comparisons():
    source = selected.read_json(STACKED_REVIEW)
    targets = {obj: owned(FIGURES / f"v6_{obj}_r0_2_rebound_comparison_budget_slices.png")
               for obj in ("cumulative_infections", "deaths")}
    receipt_path = owned(LOG / "budget_slices_plot_receipt.json")
    if receipt_path.exists() or any(path.exists() for path in targets.values()):
        raise FileExistsError("preserve the existing budget-slice comparison images and receipt")

    data = []
    for objective, path in targets.items():
        artifact, = (item for item in source["artifacts"] if item["objective"] == objective)
        for provenance in (artifact["figure"], artifact["figure_data"]):
            if record(provenance["path"]) != provenance:
                raise ValueError("the original stacked comparison or its grid differs from the render review")
        if artifact["main_panel_size_inches"] != [MAIN_PANEL_SIZE] * 2:
            raise ValueError("the reference panel size differs from the current stacked comparison")
        frame = pd.read_csv(owned(artifact["figure_data"]["path"]), float_precision="round_trip").sort_values(
            ["budget_index", "total_index"], ignore_index=True)
        for field, indices in (("total_index", np.tile(np.arange(101), 101)), ("budget_index", np.repeat(np.arange(101), 101))):
            np.testing.assert_array_equal(frame[field].to_numpy(), indices)
        limits = {"preference": artifact["preference_scale"][1]}
        specs, upper = heatmap_specs(objective, frame, limits)
        if artifact["burden_scale"] != [0, upper] or any(not np.isfinite(spec[0]).all() for spec in specs):
            raise ValueError("the budget comparison grid must be finite and use its original burden scale")
        data.append((objective, path, frame, limits, artifact))

    rendered = []
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9}):
        for objective, path, frame, limits, artifact in data:
            result = draw_budget_slice_comparison(objective, frame, limits, path, artifact["figure"]["path"])
            rendered.append({**result, "source_figure": artifact["figure"], "figure_data": artifact["figure_data"]})
    for item in rendered:
        for provenance in (item["source_figure"], item["figure_data"]):
            if record(provenance["path"]) != provenance:
                raise ValueError("a comparison source changed during rendering")
    write_json(receipt_path, {"status": "complete", "error_count": 0, "source_review": record(STACKED_REVIEW),
                             "plotter": record(__file__), "artifacts": rendered, "dpi": 240, "panel_rows": 2,
                             "panel_columns": 4, "slice_interpolation": False, "simulation_invoked": False})
    print(json.dumps({"status": "complete", "figures": [item["figure"] for item in rendered],
                      "receipt": record(receipt_path)}), flush=True)


def draw_allocation(fig, allocation, bounds, ylabel, color, csv):
    axis = fig.add_axes(bounds)
    values = 100 * np.asarray(allocation.fractions)
    upper = max(20, float(20 * np.ceil(values.max() / 20)))
    axis.bar(np.arange(len(values)), values, width=.68, color=color)
    axis.set(xlabel="Age (years)", ylabel=ylabel, ylim=(0, upper), yticks=[0, upper / 2, upper])
    axis.set_xticks(np.arange(len(values)), allocation.age_labels, rotation=55, ha="right")
    axis.tick_params(labelsize=7.5, length=2, width=.575, pad=2)
    axis.xaxis.label.set_size(9); axis.yaxis.label.set_size(9)
    axis.xaxis.labelpad = 1.5; axis.yaxis.labelpad = 1.5
    axis.spines[["top", "right"]].set_visible(False)
    for spine in axis.spines.values():
        spine.set_linewidth(.575)
    return write_allocation_csv(csv, allocation)


def time_frame(reference_frame, cases):
    column = reference_frame.columns[-1]
    frames = [reference_frame.assign(pathway="vaccination_plus_transitional_npi")]
    for pathway, case in cases.items():
        current = pd.read_csv(owned(case["curves"]["path"]), float_precision="round_trip")
        frames.append(current[["phase", "time_days", column]].assign(pathway=pathway))
    combined = pd.concat(frames, ignore_index=True)
    if not np.isfinite(combined[["time_days", column]].to_numpy()).all():
        raise ValueError("nonfinite comparison curve")
    if any(frame.time_days.iloc[-1] != 1000 for frame in frames):
        raise ValueError("all comparison curves must cover day1000")
    return combined, column


def draw_time(objective, frame, case, metadata, added_cases, *, data_root=DATA):
    data_root = owned(data_root)
    original = owned(FIGURES / f"v6_{objective}_r0_2_time_evolution.png")
    width, old_height = image_size(original)
    combined, column = time_frame(frame, added_cases)
    height, dpi = old_height + 480, 720
    fig = plt.figure(figsize=(width / dpi, height / dpi))
    axis = fig.add_axes((.14, .13, .50, .69))
    labels = ("Initial NPI", "Vaccination", "Transitional NPI", "After transitional NPI")
    for phase, color, label in zip(time_plot.experiment.PHASES, time_plot.COLORS, labels, strict=True):
        values = frame.loc[frame.phase == phase]
        axis.plot(values.time_days, values[column], color=color, linewidth=2.75, label=label)
    for pathway, start, style, line_width, label in (("direct_withdrawal", 300, ":", 2, "Direct withdrawal"), ("vaccination_only", 400, (0, (3, 2)), 2.75, "Vaccination only")):
        values = combined.loc[(combined.pathway == pathway) & (combined.time_days >= start)]
        axis.plot(values.time_days, values[column], color="#555555", linestyle=style, dash_capstyle="butt", linewidth=line_width, label=label)
    for day in (300, 400, 800):
        axis.axvline(day, color="#777777", linewidth=.75, linestyle="--", zorder=0)
    upper = max(10, float(10 * np.ceil(combined[column].max() / 10)))
    step = max(10, float(10 * np.ceil(upper / 40)))
    ylabel = "Cumulative infections\n(% of population)" if objective == "cumulative_infections" else "Deaths\n(per 100,000 population)"
    axis.set(xlabel="Time (days)", ylabel=ylabel, xlim=(0, 1000), ylim=(0, upper), yticks=np.arange(0, upper + 1, step))
    axis.xaxis.set_major_locator(MultipleLocator(200))
    axis.xaxis.label.set_size(11); axis.yaxis.label.set_size(11)
    axis.xaxis.labelpad = 2; axis.yaxis.labelpad = 2
    axis.tick_params(labelsize=9, length=3.5, width=.75, pad=2.5)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=.18, linewidth=.5)
    fig.legend(*axis.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(.14, .87, .84, .115), mode="expand", ncol=3, fontsize=8, handlelength=3, handletextpad=.65, columnspacing=1.2, borderaxespad=0, frameon=False)
    policy = case["policy"]
    bars = [draw_allocation(fig, AgeAllocation(tuple(metadata["age_labels"]), tuple(policy["vaccination_coverage"])), (.77, .58, .21, .24), "Vaccine\ncoverage (%)", time_plot.COLORS[1], data_root / f"{objective}_vaccination_allocation.csv"), draw_allocation(fig, AgeAllocation(SCREENING_AGE_LABELS, tuple(policy["transitional_screening"])), (.77, .18, .21, .24), "Transitional NPI\nintensity (%)", time_plot.COLORS[2], data_root / f"{objective}_transitional_allocation.csv")]
    path = owned(FIGURES / f"v6_{objective}_r0_2_time_evolution_comparison.png")
    try:
        with path.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plt.close(fig)
    if image_size(path)[0] != width:
        raise ValueError("comparison time-figure width differs from the original")
    csv = owned(data_root / f"{objective}_time_curves.csv")
    combined.to_csv(csv, index=False, mode="x")
    endpoints = {key: float(values[column].iloc[-1]) for key, values in combined.groupby("pathway", sort=False)}
    return {"objective": objective, "figure": record(path), "pixels": list(image_size(path)), "width_reference": record(original), "figure_data": record(csv), "allocation_data": bars, "curve_column": column, "day1000_endpoints": endpoints, "ylim": [0, upper], "yticks": np.arange(0, upper + 1, step).tolist(), "endpoint_is_terminal_state": False, "legend_labels": [*labels, "Direct withdrawal", "Vaccination only"], "legend_columns": 3, "legend_spans_all_panels": True, "comparison_line_color": "#555555", "direct_withdrawal_style": "dotted", "vaccination_only_style": "dashed", "original_sequential_curve_unchanged": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget-slices-only", action="store_true", help="add six-panel layout with budget slices")
    args = parser.parse_args()
    if args.budget_slices_only:
        render_budget_slice_comparisons()
        return
    if DATA.exists() or (LOG / "plot_receipt.json").exists():
        raise FileExistsError("preserve the existing comparison figure data")
    experiment.validate_saved()
    comparison_metadata = selected.read_json(experiment.OUTPUT / "metadata.json")
    completion = selected.read_json(experiment.LOG / "completion.json")
    if completion["status"] != "complete" or completion["metadata"] != record(experiment.OUTPUT / "metadata.json") or completion["validation"] != record(experiment.OUTPUT / "validation.json"):
        raise ValueError("comparison time data are incomplete")
    grids, sources = selected.verify_sources()
    metadata, cases = time_plot.checked_data()
    originals = [record(FIGURES / f"v6_{objective}_r0_2{suffix}.png") for objective in ("cumulative_infections", "deaths") for suffix in ("", "_time_evolution")]
    if any((FIGURES / f"v6_{objective}_r0_2{suffix}.png").exists() for objective in ("cumulative_infections", "deaths") for suffix in ("_rebound_comparison", "_time_evolution_comparison")):
        raise FileExistsError("preserve existing comparison images")
    DATA.mkdir(parents=True)
    LOG.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat()
    artifacts = []
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
    for objective, frame, point, limits in grids:
        artifacts.append(draw_heatmap(objective, comparison_grid(frame, point, sources), limits))
    for objective, frame, case in cases:
        artifacts.append(draw_time(objective, frame, case, metadata, comparison_metadata["cases"][objective]))
    if any(record(item["path"]) != item for item in [*sources, *originals]):
        raise ValueError("an original image or accepted heatmap source changed")
    receipt = {"status": "complete", "error_count": 0, "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "shared_plotters": [record(selected.__file__), record(time_plot.__file__), record(selected.plot.__file__)], "source_records": sources, "comparison_metadata": record(experiment.OUTPUT / "metadata.json"), "comparison_validation": record(experiment.OUTPUT / "validation.json"), "reference_time_metadata": record(time_plot.experiment.OUTPUT / "metadata.json"), "original_figures_unchanged": originals, "artifacts": artifacts, "all_widths_equal_original": True, "smoothing": False, "optimizer_invoked": False, "simulation_invoked_by_plotter": False, "heatmap_semantics": "accepted asymptotic grid; no-additional-intervention repeats each zero-budget B result", "time_semantics": "scheduled day300/400 withdrawals with common day400 exposure; observation ends1000 without a terminal-state claim"}
    write_json(LOG / "plot_receipt.json", receipt)
    print(json.dumps({"status": "complete", "figures": [item["figure"] for item in artifacts], "receipt": record(LOG / "plot_receipt.json")}), flush=True)


if __name__ == "__main__":
    main()
