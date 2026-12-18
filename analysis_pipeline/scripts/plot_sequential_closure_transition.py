"""Render the accepted R0=2 vaccination and transitional closure figures."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import ROOT, owned, record, write_json

CACHE = owned("analysis_pipeline/logs/sequential_closure_transition/matplotlib")
os.environ["MPLCONFIGDIR"] = str(CACHE)

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np
import pandas as pd
from PIL import Image


FIGURES = owned("figures/plots/sequential_closure_transition_r0_2")
PREVIEW_FIGURES = owned("figures/tmp/sequential_closure_transition_r0_2")
LOG = owned("analysis_pipeline/logs/sequential_closure_transition/r0_2_v1")
OBJECTIVES = {
    "cumulative_infections": (100., "Cumulative infections (% of population)", "cumulative_infections_percent", 3907),
    "deaths": (100000., "Deaths per 100,000 population", "natural_removal_deaths_per_100000", 3964),
}
GRID_FIELDS = ("direct_withdrawal_final", "vaccine_only_final", "sequential_final",
               "sequential_vaccine_preference_pp", "sequential_closure_preference_pp")
PHASES = ("initial_closure", "vaccination", "transitional_closure", "post_withdrawal")
PHASE_LABELS = ("Initial closure", "Vaccination", "Transitional closure", "Closure withdrawn")
PHASE_COLORS = ("#246b97", "#248b71", "#d18b1f", "#c64b46")
STRATEGIES = ("direct_withdrawal", "vaccination_only", "vaccination_transitional_closure")
WINDOWS = (
    {"initial_closure": (0, 300), "withdrawn_before_seed": (300, 400), "post_withdrawal": (400, 1000)},
    {"initial_closure": (0, 300), "vaccination": (300, 400), "post_withdrawal": (400, 1000)},
    dict(zip(PHASES, ((0, 300), (300, 400), (400, 800), (800, 1000)), strict=True)),
)
GRID = np.arange(101)
SLICE_BUDGETS = (0, 10, 20)
REBOUND_ROW_SUFFIX = "_rebound_comparison_four_panel_row"
BUDGET_SLICES_SUFFIX = "_rebound_comparison_budget_slices"
CURATED_SUFFIXES = ("", "_rebound_comparison", "_time_evolution", "_time_evolution_comparison")


def read_grid(path):
    grid = pd.read_csv(path, float_precision="round_trip")
    if len(grid) != 2 * 101**2 or set(grid.objective) != set(OBJECTIVES):
        raise ValueError("expected all 20,402 cumulative infection and death grid coordinates")
    ordered = {}
    for objective, rows in grid.groupby("objective", sort=False):
        rows = rows.sort_values(["budget_index", "initial_index"], ignore_index=True)
        np.testing.assert_array_equal(rows.initial_index, np.tile(GRID, len(GRID)))
        np.testing.assert_array_equal(rows.budget_index, np.repeat(GRID, len(GRID)))
        np.testing.assert_allclose(rows.initial_intensity, rows.initial_index / 100, atol=1e-12, rtol=0)
        np.testing.assert_allclose(rows.vaccine_budget, rows.budget_index / 100, atol=1e-12, rtol=0)
        values = rows[list(GRID_FIELDS)].to_numpy(float)
        if not np.isfinite(values).all() or np.any(values[:, :3] < -1e-12):
            raise ValueError("the aggregate contains invalid plot values")
        for field in ("vmin", "direct_withdrawal_final"):
            matrix = rows[field].to_numpy(float).reshape(101, 101)
            if not np.array_equal(matrix, np.broadcast_to(matrix[0], matrix.shape), equal_nan=True):
                raise ValueError(f"{field} changes across vaccine budgets at one initial intensity")
        np.testing.assert_allclose(rows.iloc[:101].direct_withdrawal_final, rows.iloc[:101].vaccine_only_final, atol=1e-12, rtol=0)
        valid = rows.vmin.dropna()
        if not np.isfinite(valid).all() or not valid.between(0, 1).all():
            raise ValueError("the finite minimum vaccine budgets must lie in [0, 1]")
        ordered[objective] = rows
    return ordered


def read_trajectories(path, metadata, grids):
    data = pd.read_csv(path, float_precision="round_trip")
    if len(metadata["age_labels"]) != 8 or [label.lower() for label in metadata["setting_labels"]] != ["school", "work", "other"]:
        raise ValueError("the allocation labels differ from the model dimensions")
    if set(data.strategy) != set(STRATEGIES) or set(data.objective) != set(OBJECTIVES):
        raise ValueError("expected each of the three example strategies for each objective")
    if not np.isfinite(data[["time_days", *(item[2] for item in OBJECTIVES.values())]].to_numpy(float)).all():
        raise ValueError("trajectory contains a non-finite sample")

    for objective, (_, _, column, _) in OBJECTIVES.items():
        case = metadata["cases"][objective]
        u = case.get("initial_intensity", metadata.get("initial_intensity"))
        b = case.get("vaccine_budget", metadata.get("vaccine_budget"))
        if u is None or b is None:
            raise ValueError("trajectory metadata must identify the accepted grid coordinate")
        point = grids[objective].loc[np.isclose(grids[objective].initial_intensity, u, atol=1e-12, rtol=0)
                                     & np.isclose(grids[objective].vaccine_budget, b, atol=1e-12, rtol=0)]
        if len(point) != 1:
            raise ValueError("the trajectory policy is outside the accepted grid")
        for name, count in (("initial_closure", 3), ("vaccination_coverage", 8), ("transitional_closure", 3)):
            numbers = np.asarray(case[name], dtype=float)
            if numbers.shape != (count,) or not np.isfinite(numbers).all() or np.any((numbers < -1e-12) | (numbers > 1 + 1e-12)):
                raise ValueError(f"invalid example allocation {name}")
            field = "vaccine_coverage" if name == "vaccination_coverage" else name
            np.testing.assert_allclose(numbers, json.loads(point.iloc[0][field]), atol=1e-12, rtol=0)

        for strategy, windows in zip(STRATEGIES, WINDOWS, strict=True):
            rows = data.loc[data.objective.eq(objective) & data.strategy.eq(strategy)]
            if set(rows.phase) != set(windows) or (np.diff(rows.time_days) < -1e-12).any() or (np.diff(rows[column]) < -1e-8).any():
                raise ValueError("missing or decreasing trajectory")
            for phase, window in windows.items():
                times = rows.loc[rows.phase.eq(phase), "time_days"].to_numpy()
                if len(times) < 2 or (times[0], times[-1]) != window:
                    raise ValueError(f"unexpected time window for {strategy} / {phase}")
    return data


def heatmap_specs(objective, rows):
    factor, unit, _, _ = OBJECTIVES[objective]
    titles = ("Direct withdrawal", "Vaccination only", "Vaccination + transitional closure",
              "Vaccine allocation", "Transitional closure allocation")
    values = [rows[field].to_numpy(float).reshape(101, 101) for field in GRID_FIELDS]
    burdens = [factor * array for array in values[:3]]
    upper = 100. if objective == "cumulative_infections" else max(50., 50 * np.ceil(max(value.max() for value in burdens) / 50))
    result = [(value, title, unit, "magma", Normalize(0, upper)) for value, title in zip(burdens, titles[:3], strict=True)]
    for value, title, label in zip(values[3:], titles[3:], ("Contact preference (pp)", "Setting preference (pp)"), strict=True):
        limit = max(15., 5 * np.ceil(np.abs(value).max() / 5))
        result.append((value, title, label, "RdBu_r", TwoSlopeNorm(0, -limit, limit)))
    return result, float(upper)


def add_axes(figure, rect, canvas):
    left, bottom, width, height = rect
    return figure.add_axes((left / canvas[0], bottom / canvas[1], width / canvas[0], height / canvas[1]))


def draw_heatmap(figure, canvas, rect, spec, minimum_budget, *, show_budget_label=True):
    axis = add_axes(figure, rect, canvas)
    x, y, width, height = rect
    small = width < 450
    bar_axis = add_axes(figure, (x + width + 12, y, 12 if small else 16, height), canvas)
    values, title, label, cmap, norm = spec
    heatmap = axis.pcolormesh(GRID, GRID, values, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
    axis.plot(GRID, minimum_budget, color="white", linewidth=2.)
    axis.plot(GRID, minimum_budget, color="#333333", linewidth=.85, linestyle="--")
    title = title.replace(" + transitional closure", " + transitional\nclosure") if width < 450 else title
    axis.set(xlim=(0, 100), ylim=(0, 100), xticks=range(0, 101, 25), yticks=range(0, 101, 25))
    axis.set_title(title, fontsize=7.5 if small else 9, pad=4)
    axis.set_xlabel("Initial closure intensity (%)", fontsize=7.5 if small else 8.5, labelpad=2)
    if show_budget_label:
        axis.set_ylabel("Vaccine budget B\n(% coverage equivalent)", fontsize=7.5 if small else 8.5, labelpad=2)
    axis.tick_params(labelsize=6.5 if small else 7.5, length=2, width=.6, pad=2)
    bar = figure.colorbar(heatmap, cax=bar_axis)
    if small:
        label = label.replace(" (% of", "\n(% of").replace(" per ", "\nper ")
    bar.set_label(label, fontsize=6.5 if small else 7.5, labelpad=1.5)
    bar.ax.tick_params(labelsize=6.5 if small else 7.5, length=2, width=.6, pad=2)
    bar.locator = MaxNLocator(nbins=5, symmetric=cmap == "RdBu_r")
    bar.update_ticks()


def draw_budget_slices(figure, canvas, spec, upper, minimum_budget):
    axis = add_axes(figure, (1915, 550, 610, 330), canvas)
    values = spec[0]
    markers = []
    for budget, color, style in zip(SLICE_BUDGETS, ("#0072B2", "#D55E00", "#009E73"), ("-", "--", "-."), strict=True):
        curve = values[budget]
        axis.plot(GRID, curve, color=color, linestyle=style, linewidth=1.3, label=rf"$B={budget}\%$")
        exceeds = np.flatnonzero(minimum_budget > budget)
        if not len(exceeds):
            continue
        right = int(exceeds[0])
        if right == 0 or not np.isfinite(minimum_budget[right - 1]):
            continue
        left = right - 1
        bracket = slice(left, right + 1)
        intensity = float(np.interp(budget, minimum_budget[bracket], GRID[bracket]))
        burden = float(np.interp(intensity, GRID[bracket], curve[bracket]))
        axis.plot(intensity, burden, marker="o", linestyle="none", markersize=4.4, markerfacecolor="white",
                  markeredgecolor=color, markeredgewidth=1., zorder=5)
        markers.append({"budget_percent": budget, "closure_intensity_percent": intensity, "grid_bracket_percent": [left, right]})

    axis.set(xlim=(0, 100), ylim=(0, upper), xticks=range(0, 101, 25))
    axis.set_title("Vaccine-budget slices", fontsize=8.5, pad=4)
    axis.set_xlabel(r"Initial closure intensity $U$ (%)", fontsize=8.5, labelpad=2.5)
    axis.set_ylabel(spec[2].replace(" (%", "\n(%").replace(" per ", "\nper "), fontsize=8.5, labelpad=3)
    axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axis.tick_params(labelsize=7.5, length=2, width=.6, pad=2)
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#e2e6ea", linewidth=.45)
    handles, labels = axis.get_legend_handles_labels()
    if markers:
        handles.append(Line2D([], [], marker="o", linestyle="none", markersize=4.4, markerfacecolor="white", markeredgecolor="#333333"))
        labels.append(r"$U_{\mathrm{crit}}(B)$")
    axis.legend(handles, labels, loc="best", fontsize=7, frameon=False, handlelength=2.4, borderaxespad=.35)
    return markers


def save_figure(figure, path, canvas, dpi):
    try:
        with owned(path).open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plt.close(figure)
    with Image.open(path) as image:
        if image.size != canvas:
            raise ValueError(f"unexpected output dimensions {image.size} for {path.name}")
    return {"figure": record(path), "pixels": list(canvas)}


def render_heatmaps(objective, rows, output_directory, *, four_panel_row=False, include_budget_slices=False):
    specs, upper = heatmap_specs(objective, rows)
    minimum_budget = 100 * rows.vmin.to_numpy(float)[:101]
    prefix = f"closure_{objective}_r0_2"
    standalone = list(specs[2:])
    values, _, unit, cmap, norm = standalone[0]
    title = "Eventual cumulative infections" if objective == "cumulative_infections" else "Eventual deaths"
    standalone[0] = (values, title, unit, cmap, norm)
    layouts = (
        ("", 774, ((148, 130, 688, 540), (1055, 130, 688, 540), (1962, 130, 688, 540)), standalone),
        ("_rebound_comparison", 828, ((149, 480, 295, 295), (149, 85, 295, 295), (675, 155, 520, 550),
                                     (1415, 155, 520, 550), (2160, 155, 520, 550)), specs),
    )
    if four_panel_row:
        positions = tuple((left, 96, 468, 468) for left in (143, 803, 1523, 2183))
        layouts = ((REBOUND_ROW_SUFFIX, 626, positions, specs[:4]),)
    elif include_budget_slices:
        positions = ((150, 552, 330, 330), (150, 91, 330, 330), (762, 161, 650, 650),
                     (1740, 91, 330, 330), (2335, 91, 330, 330))
        layouts += ((BUDGET_SLICES_SUFFIX, 953, positions, specs),)
    paths = []
    for suffix, height, positions, panels in layouts:
        canvas, dpi = (2845, height), 240
        figure = plt.figure(figsize=tuple((pixel + 1e-7) / dpi for pixel in canvas), dpi=dpi)
        for index, (spec, rect) in enumerate(zip(panels, positions, strict=True)):
            show_budget_label = suffix.endswith("slices") or index == 0 or (suffix == "_rebound_comparison" and index == 1)
            draw_heatmap(figure, canvas, rect, spec, minimum_budget, show_budget_label=show_budget_label)
        markers = draw_budget_slices(figure, canvas, specs[2], upper, minimum_budget) if suffix.endswith("slices") else []
        artifact = save_figure(figure, output_directory / f"{prefix}{suffix}.png", canvas, dpi)
        paths.append({"objective": objective, **artifact, "minimum_vaccine_markers": markers})
    return paths


def allocation_panel(figure, rect, values, labels, color, ylabel, xlabel, rotation):
    axis = figure.add_axes(rect)
    percentages = 100 * np.asarray(values)
    upper = max(20, 20 * np.ceil(percentages.max() / 20))
    axis.bar(np.arange(len(values)), percentages, width=.73, color=color)
    axis.set(ylim=(0, upper), yticks=[0, upper / 2, upper], xlabel=xlabel, ylabel=ylabel)
    axis.set_xticks(np.arange(len(values)), labels, rotation=rotation, ha="right" if rotation else "center")
    axis.xaxis.labelpad = 1.6
    axis.yaxis.labelpad = 1.6
    axis.tick_params(labelsize=7.5, length=2, width=.6, pad=2)
    axis.spines[["top", "right"]].set_visible(False)


def render_time(objective, data, metadata, output_directory, *, comparison):
    _, _, column, width = OBJECTIVES[objective]
    height, dpi = (2436 if comparison else 1956), 720
    canvas = (width, height)
    figure = plt.figure(figsize=tuple((pixel + 1e-7) / dpi for pixel in canvas), dpi=dpi)
    axis = figure.add_axes((.123, .17, .525, .65))
    rows = data.loc[data.objective.eq(objective)]
    sequential = rows.loc[rows.strategy.eq(STRATEGIES[2])]
    for phase, color, label in zip(PHASES, PHASE_COLORS, PHASE_LABELS, strict=True):
        values = sequential.loc[sequential.phase.eq(phase)]
        axis.plot(values.time_days, values[column], color=color, linewidth=2.2, label=label)
    if comparison:
        for strategy, day, style, label in ((STRATEGIES[0], 300, (0, (1, 1.7)), "Direct withdrawal"),
                                             (STRATEGIES[1], 400, (0, (4, 2.6)), "Vaccination only")):
            values = rows.loc[rows.strategy.eq(strategy) & rows.time_days.ge(day)]
            axis.plot(values.time_days, values[column], color="#555555", linestyle=style, linewidth=1.9,
                      dash_capstyle="butt", label=label)

    for day in (300, 400, 800):
        axis.axvline(day, color="#777777", linewidth=.65, linestyle="--", zorder=0)
    maximum = (rows if comparison else sequential)[column].max()
    upper = max(100. if objective == "deaths" and not comparison else 10., 10 * np.ceil(maximum / 10))
    ylabel = "Cumulative infections\n(% of population)" if objective == "cumulative_infections" else "Deaths\n(per 100,000 population)"
    axis.set(xlim=(0, 1000), ylim=(0, upper), xlabel="Time (days)", ylabel=ylabel)
    axis.xaxis.set_major_locator(MultipleLocator(200))
    axis.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True, steps=[1, 2, 2.5, 5, 10]))
    axis.xaxis.labelpad = 2
    axis.yaxis.labelpad = 2
    axis.tick_params(labelsize=8.5, length=3, width=.7, pad=2)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=.18, linewidth=.5)
    figure.legend(*axis.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(.123, .91, .845, .08),
                  ncol=3 if comparison else 2, fontsize=8, columnspacing=.9, mode="expand", frameon=False,
                  handlelength=2.7, handletextpad=.6, borderaxespad=0)
    case = metadata["cases"][objective]
    allocation_panel(figure, (.776, .58, .182, .22), case["vaccination_coverage"], metadata["age_labels"],
                     PHASE_COLORS[1], "Vaccine\ncoverage (%)", "Age (years)", 55)
    allocation_panel(figure, (.776, .17, .182, .22), case["transitional_closure"], [label.capitalize() for label in metadata["setting_labels"]],
                     PHASE_COLORS[2], "Closure\nintensity (%)", "Setting", 0)
    suffix = "_comparison" if comparison else ""
    path = output_directory / f"closure_{objective}_r0_2_time_evolution{suffix}.png"
    artifact = save_figure(figure, path, canvas, dpi)
    endpoints = {strategy: float(frame[column].iloc[-1]) for strategy, frame in rows.groupby("strategy", sort=False)}
    return {"objective": objective, **artifact, "day_1000": endpoints, "window_days": [0, 1000]}


def render(input_directory, output_directory=None, *, aggregate_validation=None, receipt_path=None, four_panel_row=False, include_budget_slices=False):
    if four_panel_row and include_budget_slices:
        raise ValueError("choose either the four-panel rebound row or the full budget-slice preview suite")
    input_directory = owned(input_directory)
    output_directory = owned(output_directory or (PREVIEW_FIGURES if include_budget_slices else FIGURES))
    if not output_directory.is_relative_to(ROOT / "figures/tmp") and (output_directory != FIGURES or include_budget_slices):
        raise ValueError("use the curated sequential closure directory or an isolated directory under figures/tmp")
    default_receipt = "rebound_four_panel_row_receipt.json" if four_panel_row else "plot_receipt.json"
    receipt_directory = LOG / "curated" if output_directory == FIGURES else LOG
    receipt_path = owned(receipt_path or receipt_directory / default_receipt)
    if not receipt_path.is_relative_to(ROOT / "analysis_pipeline/logs/sequential_closure_transition"):
        raise ValueError("the plot receipt belongs to the sequential closure analysis logs")
    suffixes = (REBOUND_ROW_SUFFIX,) if four_panel_row else CURATED_SUFFIXES
    if include_budget_slices:
        suffixes += (BUDGET_SLICES_SUFFIX,)
    targets = [owned(output_directory / f"closure_{objective}_r0_2{suffix}.png")
               for objective in OBJECTIVES for suffix in suffixes]
    if receipt_path.exists() or any(path.exists() for path in targets):
        raise FileExistsError("preserve existing sequential closure figures and plot receipt")
    aggregate_validation = owned(aggregate_validation or input_directory / "validation.json")
    validation = json.loads(aggregate_validation.read_text(encoding="utf-8"))
    if validation.get("error_count") != 0 or validation.get("status") not in ("valid", "valid_with_warnings") or validation.get("cells") != 20402:
        raise ValueError("require successful aggregate validation before rendering")
    names = ("grid.csv.gz", "grid_validation.json", "trajectories.csv.gz", "trajectory_metadata.json")
    accepted = {name: record(owned(input_directory / name)) for name in names}
    if validation.get("artifacts") != accepted:
        raise ValueError("local aggregate or trajectory bytes differ from the accepted records")
    grid_path = owned(input_directory / "grid.csv.gz")
    sources = [record(aggregate_validation), *accepted.values()]
    grids = read_grid(grid_path)
    if not four_panel_row:
        trajectory_path = owned(input_directory / "trajectories.csv.gz")
        trajectory_metadata = owned(input_directory / "trajectory_metadata.json")
        metadata = json.loads(trajectory_metadata.read_text(encoding="utf-8"))
        trajectories = read_trajectories(trajectory_path, metadata, grids)
    output_directory.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat()
    artifacts = []
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": .65}):
        for objective in OBJECTIVES:
            artifacts.extend(render_heatmaps(objective, grids[objective], output_directory,
                                             four_panel_row=four_panel_row, include_budget_slices=include_budget_slices))
            if not four_panel_row:
                artifacts.extend(render_time(objective, trajectories, metadata, output_directory, comparison=comparison)
                                 for comparison in (False, True))
    if any(record(source["path"]) != source for source in sources):
        raise ValueError("source changed while rendering")
    return write_json(receipt_path, {"status": "complete", "error_count": 0, "started_utc": started,
                                     "finished_utc": datetime.now(timezone.utc).isoformat(), "sources": sources,
                                     "manifest_sha256": validation["manifest_sha256"],
                                     "plotter": record(__file__), "smoothing": False, "grid_cells": 20402,
                                     "endpoint_is_terminal_state": False, "artifacts": artifacts})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-directory", required=True)
    parser.add_argument("--output-directory", help="Override the default output directory with an isolated path under figures/tmp.")
    parser.add_argument("--aggregate-validation")
    parser.add_argument("--receipt-path")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--rebound-four-panel-row", action="store_true", help="Render the first four rebound panels in one row.")
    layout.add_argument("--include-budget-slices", action="store_true", help="Render the ten-figure preview suite under figures/tmp by default.")
    args = parser.parse_args()
    print(json.dumps(render(args.input_directory, args.output_directory, aggregate_validation=args.aggregate_validation,
                            receipt_path=args.receipt_path, four_panel_row=args.rebound_four_panel_row,
                            include_budget_slices=args.include_budget_slices)), flush=True)


if __name__ == "__main__":
    main()
