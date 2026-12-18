"""Render the validated contact-weighted closure penalty comparison."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
from hashlib import file_digest
import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "outputs/closure_penalty/contact_v1"
LOG_ROOT = ROOT / "analysis_pipeline/logs"
LOG = LOG_ROOT / "closure_penalty/contact_v1"
FIGURE_ROOT = ROOT / "figures"
PLOT_FIGURES = FIGURE_ROOT / "plots"
TMP_FIGURES = FIGURE_ROOT / "tmp"


def _owned(path: Path, directory: Path) -> Path:
    if path.resolve() != path or not path.is_relative_to(directory) or not path.is_relative_to(ROOT):
        raise ValueError(f"closure penalty path escapes its repository owner: {path}")
    return path


_cache = _owned(LOG / "matplotlib", LOG)
_cache.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(_cache)
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from analysis_pipeline.scripts.screening_susceptibility import empirical_violin


CAPS = (0.01, 0.02, 0.05)
CAP_COLORS = ("#0072B2", "#D55E00", "#00854A")
CAP_MARKERS = ("o", "s", "D")
REFERENCE_COLOR = "#242B36"
REFERENCE_LABEL = "Optimal allocation (reference)"
REFERENCE_STYLE = {"color": REFERENCE_COLOR, "linestyle": "--", "linewidth": .9, "zorder": 8}
SETTINGS = ("school", "work", "other")
RATE_FIELDS = tuple(f"closure_{setting}" for setting in SETTINGS)
AGE_FIELDS = tuple(f"s_on_{age}" for age in range(8))
PENALTIES = ("fairness", "total", "first_final")
GRID_R0 = (3, 9)
R0 = np.linspace(1, 11, 101)
GRID_RATES = np.linspace(0, 1, 101)
FIGURE_WIDTH = 7.2


@dataclass(frozen=True)
class Outcome:
    name: str
    suffix: str
    scale: int
    title: str
    unit: str
    added: str


OUTCOMES = (Outcome("cumulative_infections", "c", 100, "Cumulative infections", "% of population", "Added infections (pp)"),
            Outcome("deaths", "d", 100_000, "Deaths", "per 100,000 population", "Added deaths per 100,000"))


def _record(path: Path) -> dict:
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": digest}


def _style() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.2, "axes.titlesize": 8,
                         "axes.labelsize": 7.2, "xtick.labelsize": 6.4, "ytick.labelsize": 6.4,
                         "legend.fontsize": 6.4, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#7D8794", "axes.labelcolor": "#263449", "text.color": "#1E2B3C"})


def _figure_path(output_directory: Path, outcome: Outcome, name: str) -> Path:
    filename = f"closure_penalty_{outcome.suffix}_{name}.png"
    return _owned(output_directory / f"penalty_closure_{outcome.suffix}" / filename, output_directory)


def _save(figure, outcome: Outcome, name: str, description: str, dpi: int, output_directory: Path) -> dict:
    path = _figure_path(output_directory, outcome, name)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white", metadata={"Title": path.stem, "Description": description})
    finally:
        plt.close(figure)
    return _record(path)


def _validated_inputs():
    validation_path = _owned(RESULTS / "validation.json", RESULTS)
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    if validation["status"] not in {"valid", "valid_with_warnings"} or validation["error_count"] != 0:
        raise ValueError("only the validated closure penalty aggregate can be rendered")
    records = [_record(validation_path)]
    for name in ("summary.csv.gz", "grid.npz", "scan_validation.json"):
        record = _record(_owned(RESULTS / name, RESULTS))
        if record != validation["artifacts"][name]:
            raise ValueError(f"closure penalty plot source differs from its validated artifact: {name}")
        records.append(record)
    summary = pd.read_csv(RESULTS / "summary.csv.gz", float_precision="round_trip")
    scan = json.loads((RESULTS / "scan_validation.json").read_text(encoding="utf-8"))
    with np.load(RESULTS / "grid.npz", allow_pickle=False) as data:
        grid = {key: data[key] for key in ("settings", "objectives", "rates", "r0", "on", "post", "susceptible_on", "age_labels", "contact_weights", "manifest_sha256")}
    if (tuple(grid["settings"]) != SETTINGS or tuple(grid["objectives"]) != tuple(outcome.name for outcome in OUTCOMES)
        or not np.allclose(grid["rates"], GRID_RATES, rtol=0, atol=1e-12) or tuple(grid["r0"]) != GRID_R0
        or len(grid["age_labels"]) != 8 or grid["manifest_sha256"].item() != validation["manifest_sha256"]
        or tuple(scan["caps"]) != CAPS or scan["points"] != len(GRID_R0) * len(GRID_RATES) ** len(SETTINGS)
        or scan["grid"] != validation["artifacts"]["grid.npz"]):
        raise ValueError("closure penalty full-grid identities differ")
    dimensions = (len(GRID_R0),) + (len(GRID_RATES),) * len(SETTINGS)
    for key, last in (("on", 2), ("post", 2), ("susceptible_on", 8)):
        values = grid[key]
        if values.shape != (*dimensions, last) or not np.isfinite(values).all() or np.any((values < 0) | (values > 1)):
            raise ValueError(f"invalid full-grid outcome: {key}")
    weights = grid["contact_weights"]
    if weights.shape != (3,) or not np.all(weights > 0) or abs(weights.sum() - 1) > 1e-12:
        raise ValueError("invalid closure contact weights")
    if len(summary) != len(R0) * len(OUTCOMES) * (1 + len(PENALTIES) * len(CAPS)):
        raise ValueError("incomplete closure penalty sweep")
    totals, inequality, preferences = _strategy_measures(summary[list(RATE_FIELDS)].to_numpy(dtype=float), weights)
    for column, values in (("closure_total", totals), ("closure_inequality", inequality), ("setting_preference_pp", preferences)):
        if not np.allclose(summary[column], values, rtol=0, atol=1e-8, equal_nan=True):
            raise ValueError(f"saved closure measure differs from the contact-weighted calculation: {column}")
    return summary, grid, scan, records


def _strategy_measures(rates: np.ndarray, weights: np.ndarray):
    total = rates @ weights
    shares = np.divide(rates * weights, total[:, None], out=np.full_like(rates, np.nan), where=total[:, None] > 0)
    inequality = np.sum((shares - weights) ** 2 / weights, axis=1)
    preference = 100 * (total - rates.mean(axis=1))
    if not np.isfinite(preference).all() or np.any(np.abs(preference) > 15 + 1e-9):
        raise ValueError("closure setting preference exceeds the signed -15 to 15 pp scale")
    return total, inequality, preference


def _title(penalty: str, outcome: Outcome) -> str:
    return {"fairness": "Setting allocation inequality", "total": "Overall closure intensity",
            "first_final": f"On-intervention\n{outcome.title.lower()}"}[penalty]


def _curves(summary: pd.DataFrame, outcome: Outcome) -> dict:
    rows = summary.loc[summary["objective"] == outcome.name]
    curves = {}
    for key in (("reference", 0.), *((penalty, cap) for penalty in PENALTIES for cap in CAPS)):
        kind, cap = key
        selected = rows.loc[(rows["penalty"] == kind) & (rows["loss_cap"] == cap)].sort_values("r0_index")
        if len(selected) != len(R0) or not np.allclose(selected["r0"], R0, rtol=0, atol=1e-10):
            raise ValueError(f"incomplete closure strategy curve: {outcome.name}, {key}")
        curves[key] = selected.reset_index(drop=True)
    return curves


def _format_axes(axis) -> None:
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#DDE2E8", linewidth=.45)


def _draw_curves(curves: dict, outcome: Outcome, dpi: int, output_directory: Path) -> list[dict]:
    output = []
    reference = curves[("reference", 0.)]
    for kind, filename, ylabel in (("burden", "final_states", f"Post-withdrawal {outcome.title.lower()}\n({outcome.unit})"),
                                    ("reduction", "allocations", "Reduction relative to reference (%)"),
                                    ("preference", "setting_preference", "Setting preference (pp)")):
        figure, axes = plt.subplots(1, 3, figsize=(FIGURE_WIDTH, 2.5), sharex=True, sharey=True)
        # Reserve enough space for the two-line title below the legend.
        figure.subplots_adjust(left=.10, right=.985, top=.775, bottom=.17, wspace=.16)
        for axis, penalty in zip(axes, PENALTIES, strict=True):
            axis.set(title=_title(penalty, outcome), xlabel=r"$R_0$", xlim=(1, 11), xticks=(1, 3, 5, 7, 9, 11))
            _format_axes(axis)
            if kind == "burden":
                inset = axis.inset_axes([.48, .10, .48, .34])
                inset.set(title=outcome.added, xlim=(1, 11), xticks=(1, 6, 11))
                inset.title.set_fontsize(4.6)
                inset.tick_params(labelsize=4.3, pad=1, length=2)
                _format_axes(inset)
            else:
                axis.axhline(0, color="#87929E", linewidth=.6)
            if kind == "preference":
                axis.set(ylim=(-15.5, 15.5), yticks=(-15, -10, -5, 0, 5, 10, 15))
            column = {"total": "closure_total", "fairness": "closure_inequality", "first_final": f"on_{outcome.name}"}[penalty]
            baseline = reference[column].to_numpy(dtype=float)
            for cap, color, marker in zip((0., *CAPS), (REFERENCE_COLOR, *CAP_COLORS), ("o", *CAP_MARKERS), strict=True):
                selected = reference if cap == 0 else curves[(penalty, cap)]
                if kind == "reduction":
                    values = np.divide(100 * (baseline - selected[column].to_numpy(dtype=float)), baseline,
                                       out=np.full_like(baseline, np.nan), where=baseline > 1e-12)
                elif kind == "preference":
                    values = selected["setting_preference_pp"]
                else:
                    values = outcome.scale * selected[f"post_{outcome.name}"]
                    added = values - outcome.scale * selected[f"on_{outcome.name}"]
                    inset.plot(R0, added, color=color, linewidth=.75, linestyle="--" if cap == 0 else "-")
                axis.plot(R0, values, color=color, linewidth=1, linestyle="--" if cap == 0 else "-", marker=marker,
                          markevery=10, markersize=2, markerfacecolor="white", markeredgewidth=.55,
                          label=REFERENCE_LABEL if cap == 0 else f"{cap:.0%} tolerance")
        axes[0].set_ylabel(ylabel)
        figure.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncols=4, frameon=False,
                      columnspacing=1.65, bbox_to_anchor=(.53, .997))
        output.append(_save(figure, outcome, filename, f"Contact-weighted closure, 1%, 2%, and 5% post-withdrawal {outcome.title.lower()} tolerances.", dpi, output_directory))
    return output


def _allocation_example(curves: dict, outcome: Outcome, dpi: int, output_directory: Path) -> dict:
    figure = plt.figure(figsize=(FIGURE_WIDTH, 2.4))
    outer = figure.add_gridspec(1, 4, left=.09, right=.98, bottom=.13, top=.88, wspace=.23)
    positions = np.arange(len(SETTINGS))
    titles = [setting.title() for setting in SETTINGS]
    r0_index = int(np.flatnonzero(np.isclose(R0, 3))[0])
    for column, penalty in enumerate(("reference", *PENALTIES)):
        caps = (0.,) if column == 0 else CAPS
        grid = outer[0, column].subgridspec(len(caps), 1, hspace=.24)
        for row, cap in enumerate(caps):
            axis = figure.add_subplot(grid[row])
            policies = curves[(penalty, cap)]
            policy = 100 * policies.loc[r0_index, list(RATE_FIELDS)].to_numpy(dtype=float)
            color = REFERENCE_COLOR if column == 0 else CAP_COLORS[row]
            axis.bar(positions, policy, width=.7, color=color)
            axis.set(ylim=(0, 107), yticks=(0, 50, 100))
            axis.set_xticks(positions, titles)
            axis.tick_params(axis="x", labelbottom=row == len(caps) - 1, bottom=row == len(caps) - 1)
            _format_axes(axis)
            if row == 0:
                axis.set_title(REFERENCE_LABEL if column == 0 else _title(penalty, outcome), fontsize=6.8, pad=4)
            if column == 0:
                axis.set_ylabel("Contact reduction (%)")
            else:
                axis.tick_params(labelleft=False, left=False)
                axis.text(.03, .91, f"{cap:.0%} tolerance", transform=axis.transAxes, va="top", fontsize=5.5,
                          bbox={"facecolor": "white", "edgecolor": "none", "alpha": .87, "pad": .7})
    return _save(figure, outcome, "allocation_examples", "School, work, and other contact reductions at R0=3.", dpi, output_directory)


def _slices(grid: dict, post: np.ndarray, baseline: float, r0: int, outcome: Outcome, dpi: int, output_directory: Path) -> list[dict]:
    rates = 100 * grid["rates"]
    post = outcome.scale * post
    maximum = 100. if outcome.scale == 100 else max(1., float(post.max()))
    levels = outcome.scale * baseline * (1 + np.asarray(CAPS))
    output = []
    for fixed_index, fixed_name in enumerate(SETTINGS):
        figure, axes = plt.subplots(1, 2, figsize=(FIGURE_WIDTH, 2.82), sharex=True, sharey=True)
        figure.subplots_adjust(left=.08, right=.865, bottom=.165, top=.82, wspace=.20)
        variable = [name.title() for name in SETTINGS if name != fixed_name]
        for axis, index, fixed_value in zip(axes, (0, len(rates) - 1), (0, 100), strict=True):
            plane = np.take(post, index, axis=fixed_index).T
            image = axis.pcolormesh(rates, rates, plane, shading="nearest", cmap="viridis", vmin=0, vmax=maximum, rasterized=True)
            for level, color in zip(levels, CAP_COLORS, strict=True):
                if float(plane.min()) < level < float(plane.max()):
                    axis.contour(rates, rates, plane, levels=[level], colors=[color], linewidths=.8)
            axis.set(title=f"{fixed_name.title()} = {fixed_value}%", xlabel=f"{variable[0]} contact reduction (%)",
                     xlim=(0, 100), ylim=(0, 100), xticks=(0, 25, 50, 75, 100), yticks=(0, 25, 50, 75, 100), aspect="equal")
        axes[0].set_ylabel(f"{variable[1]} contact reduction (%)")
        figure.colorbar(image, cax=figure.add_axes([.88, .23, .02, .52]), label=f"{outcome.title} ({outcome.unit})")
        figure.legend([Line2D([], [], color=color, linewidth=1) for color in CAP_COLORS],
                      [f"{cap:.0%} tolerance" for cap in CAPS], loc="upper center", ncols=3, frameon=False)
        output.append(_save(figure, outcome, f"r0_{r0}_boundary_slices_fixed_{fixed_name}",
                            f"R0={r0}, original 1 pp closure grid, post-withdrawal burden with {fixed_name} fixed.", dpi, output_directory))
    return output


def _boundary_slices_by_r0(grid: dict, post: np.ndarray, outcome: Outcome, dpi: int, output_directory: Path) -> list[dict]:
    rates = 100 * grid["rates"]
    post = outcome.scale * post
    maximum = 100. if outcome.scale == 100 else max(200., 200 * np.ceil(post.max() / 200))
    output = []
    for r0, cube in zip(GRID_R0, post, strict=True):
        figure, axes = plt.subplots(2, 3, figsize=(FIGURE_WIDTH, 3.85))
        figure.subplots_adjust(left=.105, right=.871, bottom=.105, top=.974, hspace=.18, wspace=.29)
        for column, fixed in enumerate(SETTINGS):
            x_setting, y_setting = (name.title() for name in SETTINGS if name != fixed)
            for row, index in enumerate((0, len(rates) - 1)):
                axis = axes[row, column]
                plane = np.take(cube, index, axis=column).T
                image = axis.pcolormesh(rates, rates, plane, shading="nearest", cmap="viridis", vmin=0, vmax=maximum, rasterized=True)
                axis.set(xlim=(0, 100), ylim=(0, 100), xticks=(0, 50, 100), yticks=(0, 50, 100), aspect="equal")
                axis.tick_params(length=2, pad=1.6, labelbottom=row == 1)
                axis.set_ylabel(f"{y_setting} closure (%)", labelpad=2)
                if row == 1:
                    axis.set_xlabel(f"{x_setting} closure (%)\n({fixed} fixed)", labelpad=2.5)
                if column == 0:
                    position = axis.get_position()
                    figure.text(.023, (position.y0 + position.y1) / 2, f"{rates[index]:.0f}%",
                                ha="center", va="center", rotation=90, fontsize=8.4, fontweight="semibold")
        bottom = axes[1, -1].get_position().y0
        top = axes[0, -1].get_position().y1
        colorbar = figure.colorbar(image, cax=figure.add_axes([.896, bottom, .015, top - bottom]),
                                   ticks=np.linspace(0, maximum, 5), label=f"Post-withdrawal {outcome.title.lower()} ({outcome.unit})")
        colorbar.ax.tick_params(length=2, pad=1.8)
        output.append(_save(figure, outcome, f"r0_{r0}_boundary_slices",
                            f"R0={r0}. Rows show fixed closure rates of 0% and 100%. Columns fix school, work, or other closure. Colors show post-withdrawal burden from the original 1 pp grid.", dpi, output_directory))
    return output


def _violin_bounds(values: np.ndarray, reference: float) -> tuple[float, float, float]:
    finite = values[np.isfinite(values)]
    if np.isfinite(reference):
        finite = np.r_[finite, reference]
    if not len(finite):
        return 0., 1., .025
    lower, upper = np.min(finite), np.max(finite)
    if upper == lower:
        padding = max(.05, abs(upper) * .02)
        lower, upper = lower - padding, upper + padding
    ticks = MaxNLocator(nbins=4).tick_values(lower, upper)
    bin_width = (ticks[-1] - ticks[0]) / 64
    return ticks[0] - bin_width, ticks[-1] + bin_width, bin_width


def _overview(grid: dict, on: np.ndarray, post: np.ndarray, age: np.ndarray, reference: pd.Series, baseline: float, counts: list[int],
              r0: int, outcome: Outcome, dpi: int, output_directory: Path) -> dict:
    retained = np.flatnonzero(post.ravel() <= (1 + CAPS[-1]) * baseline)
    masks = [post.ravel()[retained] <= (1 + cap) * baseline for cap in CAPS]
    if [int(mask.sum()) for mask in masks] != counts:
        raise ValueError(f"full-grid tolerance counts differ from validation: R0={r0}, {outcome.name}")
    coordinates = np.column_stack(np.unravel_index(retained, post.shape))
    rates = grid["rates"][coordinates]
    total, inequality, _ = _strategy_measures(rates, grid["contact_weights"])
    final_on, final_post = (outcome.scale * values.ravel()[retained] for values in (on, post))
    ref_on, ref_post = (outcome.scale * float(reference[f"{phase}_{outcome.name}"]) for phase in ("on", "post"))
    age = 100 * age.reshape(-1, 8)[retained]
    configs = (("Closure inequality", inequality, reference["closure_inequality"]),
               ("Closure intensity (%)", 100 * total, 100 * reference["closure_total"]),
               ("On-intervention", final_on, ref_on),
               (outcome.added, final_post - final_on, ref_post - ref_on), ("Post-withdrawal", final_post, ref_post))
    figure = plt.figure(figsize=(FIGURE_WIDTH, 2.65))
    outer = figure.add_gridspec(1, 2, left=.055, right=.987, bottom=.205, top=.81, width_ratios=(1.7, 1), wspace=.19)
    left = outer[0].subgridspec(2, 3, hspace=.67, wspace=.42)
    # The third panel's burden label and tick labels need a wider gutter.
    upper = left[0, :].subgridspec(1, 5, width_ratios=(1, .42, 1, .55, 1), wspace=0)
    lower = left[1, :].subgridspec(1, 2, wspace=.48)
    slots = (upper[0], upper[2], upper[4], lower[0], lower[1])
    for index, (slot, (label, values, ref)) in enumerate(zip(slots, configs, strict=True)):
        axis = figure.add_subplot(slot)
        low, high, step = _violin_bounds(values, ref)
        for position, (mask, color) in enumerate(zip(masks, CAP_COLORS, strict=True)):
            points = values[mask & np.isfinite(values)]
            if points.size:
                empirical_violin(axis, position, points, len(points), color, .28, step, bounds=(low, high))
        if np.isfinite(ref):
            axis.axhline(ref, **REFERENCE_STYLE)
        axis.set(title=label, xticks=range(3), xlim=(-.52, 2.52), ylim=(low, high))
        axis.set_xticklabels([f"{cap:.0%}" for cap in CAPS])
        if index in (2, len(configs) - 1):
            axis.set_ylabel("Final size (%)" if outcome.scale == 100 else "Deaths / 100,000")
        axis.title.set_fontsize(6.5)
        axis.yaxis.set_major_locator(MaxNLocator(nbins=3))
        _format_axes(axis)
    age_axis = figure.add_subplot(outer[1])
    for i in range(len(grid["age_labels"])):
        for offset, mask, color in zip((-.23, 0, .23), masks, CAP_COLORS, strict=True):
            values = age[mask, i]
            if values.size:
                empirical_violin(age_axis, i + offset, values, len(values), color, .105, .1, bounds=(-.1, 100.1))
    age_axis.plot(range(8), 100 * reference[list(AGE_FIELDS)].to_numpy(dtype=float), marker="D", markersize=2.5, markerfacecolor="white", **REFERENCE_STYLE)
    age_axis.set(title="Susceptible before withdrawal", ylabel="Susceptible (% of age group)", xlabel="Age (years)", ylim=(0, 102), yticks=(0, 25, 50, 75, 100))
    age_axis.set_xticks(range(8), [str(label).replace("-", "–") for label in grid["age_labels"]], rotation=33, ha="right")
    _format_axes(age_axis)
    handles = [Patch(facecolor=color, edgecolor="none", alpha=.65) for color in CAP_COLORS]
    legend = [f"{cap:.0%} tolerance" for cap in CAPS] + [REFERENCE_LABEL]
    figure.legend([*handles, Line2D([], [], **REFERENCE_STYLE)], legend, loc="upper center", bbox_to_anchor=(.53, .99), ncols=4, frameon=False)
    return _save(figure, outcome, f"r0_{r0}_tolerance_overview", "Empirical distributions of accepted 1 pp grid policies. Missing inequality at zero closure is omitted from that panel.", dpi, output_directory)


def render(dpi: int = 720, *, output_directory: Path | None = None, log_directory: Path = LOG,
           combined_boundary_slices: bool = False, separate_boundary_slices: bool = False) -> list[dict]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    if combined_boundary_slices and separate_boundary_slices:
        raise ValueError("choose either grouped boundary slices only or the separate-slice preview")
    default_directory = TMP_FIGURES if separate_boundary_slices else PLOT_FIGURES
    output_directory = _owned(ROOT / (output_directory if output_directory is not None else default_directory), FIGURE_ROOT)
    log_directory = _owned(ROOT / log_directory, LOG_ROOT)
    if separate_boundary_slices:
        names = [f"r0_{r0}_boundary_slices_fixed_{setting}" for r0 in GRID_R0 for setting in SETTINGS]
    else:
        names = [f"r0_{r0}_boundary_slices" for r0 in GRID_R0]
    if not combined_boundary_slices:
        names.extend(("final_states", "allocations", "setting_preference", "allocation_examples"))
        names.extend(f"r0_{r0}_tolerance_overview" for r0 in GRID_R0)
    expected = {_figure_path(output_directory, outcome, name) for outcome in OUTCOMES for name in names}
    existing = sorted(path for path in expected if path.exists())
    if existing:
        raise FileExistsError(f"figure already exists: {existing[0]}. Select a new --output-directory for rerendering.")
    summary, grid, scan, sources = _validated_inputs()
    _style()
    output = []
    for column, outcome in enumerate(OUTCOMES):
        if not separate_boundary_slices:
            output.extend(_boundary_slices_by_r0(grid, grid["post"][..., column], outcome, dpi, output_directory))
        if combined_boundary_slices:
            continue
        curves = _curves(summary, outcome)
        output.extend(_draw_curves(curves, outcome, dpi, output_directory))
        output.append(_allocation_example(curves, outcome, dpi, output_directory))
        for index, r0 in enumerate(GRID_R0):
            reference = curves[("reference", 0.)].iloc[int(np.flatnonzero(np.isclose(R0, r0))[0])]
            baseline = scan["baseline_post"][index][column]
            if not np.isclose(reference[f"post_{outcome.name}"], baseline, atol=1e-15, rtol=1e-13):
                raise ValueError("sweep and scan use different closure reference values")
            on, post = (grid[phase][index, ..., column] for phase in ("on", "post"))
            if separate_boundary_slices:
                output.extend(_slices(grid, post, baseline, r0, outcome, dpi, output_directory))
            output.append(_overview(grid, on, post, grid["susceptible_on"][index], reference, baseline, scan["eligible_counts"][index][column], r0, outcome, dpi, output_directory))
    if ({ROOT / record["path"] for record in output} != expected or len(output) != len(expected)
            or any(_record(ROOT / source["path"]) != source for source in sources)):
        raise ValueError("closure penalty render count or input identity differs")
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    receipt = _owned(log_directory / f"render_{now}.json", log_directory)
    log_directory.mkdir(parents=True, exist_ok=True)
    with receipt.open("x", encoding="utf-8") as stream:
        receipt_data = {"status": "complete", "manifest_sha256": grid["manifest_sha256"].item(), "sources": sources,
                        "contact_weights": grid["contact_weights"].tolist(), "dpi": dpi, "figures": output}
        if not separate_boundary_slices:
            receipt_data["boundary_slices"] = {"figure_r0": list(GRID_R0), "column_settings": list(SETTINGS),
                                               "row_fixed_percentages": [0, 100], "tolerance_contours": False}
        json.dump(receipt_data, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(receipt.relative_to(ROOT), flush=True)
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    parser.add_argument("--output-directory", type=Path, help="Parent directory for both objective folders, under figures/.")
    parser.add_argument("--log-directory", type=Path, default=LOG, help="Receipt directory under analysis_pipeline/logs/.")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--combined-boundary-slices", action="store_true", help="Render only the grouped boundary-slice figures.")
    layout.add_argument("--separate-boundary-slices", action="store_true", help="Render the 24-image preview with separate setting slices.")
    args = parser.parse_args()
    render(args.dpi, output_directory=args.output_directory, log_directory=args.log_directory,
           combined_boundary_slices=args.combined_boundary_slices, separate_boundary_slices=args.separate_boundary_slices)


if __name__ == "__main__":
    main()
