"""Render compact comparisons from validated free-screening results."""

from __future__ import annotations

import argparse
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
os.environ["MPLCONFIGDIR"] = str(ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analysis_pipeline.scripts.plot_npi_off_screening_v6_c import BANDS, OBJECTIVE, OFF_COLOR, ON_COLOR, TOTAL_COLOR, _load_curves, _save


FIGURE_ROOT = ROOT / "figures" / "plots" / "framework_illustration"
SIZE = (2.16, 1.28)
FINAL_STATES_SIZE = (SIZE[0], 1.60)
DEFAULT_DPI = 300
CASES = ("v5_c", "v5_d", "v6_c", "v6_d", "v7_c", "v7_d")
AGE_LABELS = ("0–19", "20–39", "40–59", "60+")
MARKER_INDEX = np.r_[np.arange(0, 10, 2), np.arange(10, 101, 5)]
STRATEGY_MARKER_INDEX = np.r_[1, MARKER_INDEX[MARKER_INDEX > 0]]


def _style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 6.5,
        "axes.labelsize": 6.5, "axes.linewidth": 0.65,
        "xtick.labelsize": 5.8, "ytick.labelsize": 5.8,
        "legend.fontsize": 5.0,
    })


def _single_axis():
    figure, axis = plt.subplots(figsize=SIZE)
    figure.subplots_adjust(left=0.19, right=0.985, bottom=0.24, top=0.97)
    axis.set_xlim(0.95, 11.05)
    axis.set_xticks((1, 3, 5, 7, 9, 11))
    axis.get_xticklabels()[-1].set_ha("right")
    axis.set_xlabel(r"$R_0$", labelpad=1)
    axis.tick_params(length=2, width=0.6, pad=1)
    axis.spines[["top", "right"]].set_visible(False)
    return figure, axis


def _final_states(rows, r0: np.ndarray, markers: np.ndarray, objective: str, output: Path, source: str, dpi: int) -> Path:
    figure, axis = _single_axis()
    figure.set_size_inches(FINAL_STATES_SIZE)
    figure.subplots_adjust(bottom=0.192, top=0.775)
    deaths = objective == "deaths"
    metric_scale = 100_000 if deaths else 100
    curves = (
        ("matched_total_first_opt_first", "On-intervention final size: on-intervention optimized", ON_COLOR, "o", None),
        ("matched_total_first_opt_second", "Post-withdrawal final size: on-intervention optimized", ON_COLOR, None, "--"),
        ("second_opt_first", "On-intervention final size: post-withdrawal optimized", OFF_COLOR, "D", None),
        ("second_opt_second", "Post-withdrawal final size: post-withdrawal optimized", OFF_COLOR, None, "-"),
    )
    for prefix, label, color, marker, line in curves:
        final_size = metric_scale * rows[f"{prefix}_{objective}_normalized"].to_numpy(dtype=float)
        if marker:
            axis.plot(r0[markers], final_size[markers], linestyle="None", marker=marker,
                      markersize=2.6, markerfacecolor="white", markeredgewidth=0.65,
                      markeredgecolor=color, color=color, label=label, zorder=3)
        else:
            axis.plot(r0, final_size, linestyle=line, linewidth=1.05, color=color,
                      label=label, zorder=4 if line == "-" else 2)
    if deaths:
        figure.subplots_adjust(left=0.21)
        axis.set_ylim(0, 1000)
        axis.set_yticks((0, 250, 500, 750, 1000))
        axis.set_ylabel("Cumulative\ndeaths per 100,000", fontsize=5.5, labelpad=1)
    else:
        axis.set_ylim(0, 100)
        axis.set_yticks((0, 25, 50, 75, 100))
        axis.set_ylabel("Cumulative\ninfections (%)", fontsize=5.5, labelpad=1)
    metric_label = "deaths" if deaths else "final size"
    handles, _ = axis.get_legend_handles_labels()
    for x, strategy, color, strategy_handles in (
        (0.255, "On-intervention optimized", ON_COLOR, (handles[0], handles[1])),
        (0.755, "Post-withdrawal optimized", OFF_COLOR, (handles[2], handles[3])),
    ):
        legend = figure.legend(strategy_handles, (f"On-intervention {metric_label}", f"Post-withdrawal {metric_label}"),
                               title=strategy, title_fontsize=4.7, fontsize=4.6,
                               loc="upper center", bbox_to_anchor=(x, 0.995), frameon=False,
                               handlelength=1.8, handletextpad=0.4, labelspacing=0.3,
                               borderpad=0.2, borderaxespad=0)
        legend.get_title().set_color(color)
    return _save(figure, output,
                 f"Final states under on-intervention and post-withdrawal optimization for {objective}. {source}", dpi)


def _intervention_total(r0: np.ndarray, total: np.ndarray, markers: np.ndarray, output: Path, source: str, dpi: int, *, ylabel: str, ticks: tuple[int, ...]) -> Path:
    figure, axis = _single_axis()
    axis.plot(r0[1:], 100 * total[1:], color=TOTAL_COLOR, linewidth=0.95, zorder=2)
    axis.plot(r0[markers], 100 * total[markers], linestyle="None", marker="^",
              markersize=2.6, markerfacecolor="white", markeredgecolor=TOTAL_COLOR,
              markeredgewidth=0.65, clip_on=False, zorder=3)
    axis.set_ylim(0, ticks[-1])
    axis.set_yticks(ticks)
    axis.set_ylabel(ylabel, fontsize=5.5, labelpad=1)
    return _save(figure, output, source, dpi)


def _strategy_preference(r0: np.ndarray, on: np.ndarray, off: np.ndarray, markers: np.ndarray, output: Path, source: str, dpi: int, *, ylabel: str, top: float = 0.97) -> Path:
    figure, axis = _single_axis()
    figure.subplots_adjust(top=top)
    for values, color, marker, label in ((on, ON_COLOR, "o", "On-intervention optimized"), (off, OFF_COLOR, "D", "Post-withdrawal optimized")):
        axis.plot(r0[1:], values[1:], color=color, linewidth=0.85, zorder=2)
        axis.plot(r0[markers], values[markers], linestyle="None", marker=marker,
                  markersize=2.6, markerfacecolor="white", markeredgecolor=color,
                  markeredgewidth=0.65, label=label, zorder=3)
    axis.set_ylim(-15, 15)
    axis.set_yticks((-15, -10, -5, 0, 5, 10, 15))
    axis.axhline(0, color="#888888", linewidth=0.5, zorder=1)
    axis.set_ylabel(ylabel, fontsize=5.0, labelpad=1)
    axis.legend(loc="upper left", bbox_to_anchor=(figure.subplotpars.left, 0.98825), bbox_transform=figure.transFigure,
                frameon=False, handlelength=1.1,
                handletextpad=0.35, labelspacing=0.15, borderaxespad=0)
    return _save(figure, output, source, dpi)


def _allocations(
    rows, weights: np.ndarray, output: Path, source: str, dpi: int, *, control: str, groups: tuple[str, ...],
    labels: tuple[str, ...], xlabel: str, ticks: tuple[int, ...],
) -> Path:
    figure, axes = plt.subplots(2, 2, figsize=SIZE, sharex=True, sharey=True)
    figure.subplots_adjust(left=0.15, right=0.98, bottom=0.23, top=0.84, wspace=0.20, hspace=0.27)
    positions = np.arange(len(groups))
    for col, baseline_r0 in enumerate((4.0, 8.0)):
        selected = rows.loc[np.isclose(rows["r0"], baseline_r0, rtol=0, atol=1e-9)]
        if len(selected) != 1:
            raise ValueError(f"expected one validated allocation at R0 = {baseline_r0:g}")
        row = selected.iloc[0]
        on = 100 * weights * np.array([row[f"matched_total_first_opt_{control}_{group}"] for group in groups], dtype=float)
        off = 100 * weights * np.array([row[f"second_opt_{control}_{group}"] for group in groups], dtype=float)
        figure.text(axes[0, col].get_position().x0 + axes[0, col].get_position().width / 2,
                    0.95, rf"$R_0={baseline_r0:g}$", ha="center", va="center", fontsize=6)
        for strategy, allocation, color in ((0, on, ON_COLOR), (1, off, OFF_COLOR)):
            axis = axes[strategy, col]
            axis.barh(positions, allocation, height=0.62, color=color)
            axis.set_xlim(0, ticks[-1])
            axis.set_xticks(ticks)
            axis.set_yticks(positions, labels)
            axis.set_ylim(len(positions) - 0.5, -0.5)
            axis.tick_params(length=1.5, width=0.55, pad=1, labelsize=4.9)
            axis.spines[["top", "right"]].set_visible(False)
            axis.grid(axis="x", color="#d0d0d0", linewidth=0.35, alpha=0.55)
            axis.set_axisbelow(True)
    for axis in axes[:, 1]:
        axis.tick_params(axis="y", left=False, labelleft=False)
    center = (figure.subplotpars.left + figure.subplotpars.right) / 2
    figure.text(center, 0.875, "On-intervention optimized", color=ON_COLOR, ha="center", va="center", fontsize=5)
    figure.text(center, 0.527, "Post-withdrawal optimized", color=OFF_COLOR, ha="center", va="center", fontsize=5)
    figure.supxlabel(xlabel, y=0.035, fontsize=5.5)
    return _save(figure, output, source, dpi)


def render(dpi: int = DEFAULT_DPI, *, case: str = "v6_c", allocation_only: bool = False) -> list[Path]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    if case not in CASES:
        raise ValueError(f"unsupported compact free-screening case: {case}")
    framework = case == "v6_c"
    if allocation_only and not framework:
        raise ValueError("the allocation-only mode requires the v6_c framework case")

    version, metric = case.split("_")
    objective = "deaths" if metric == "d" else OBJECTIVE
    rows, total, preference_on, preference_off, weights, summary_hash, contact_hash = _load_curves(objective, version=version)
    source = f"{objective} objective. Validated free-screening {version} summary SHA-256: {summary_hash}; contact input SHA-256: {contact_hash}"
    prefix = f"npi_off_screening_{case}"
    figure_root = FIGURE_ROOT if framework else FIGURE_ROOT.parent / prefix
    suffix = "_compact" if framework else ""
    _style()
    allocation_path = FIGURE_ROOT / f"{prefix}_r0_4_8_allocations_compact.png"
    r0 = rows["r0"].to_numpy(dtype=float)
    allocation_source = (
        "R0=4 and 8 age screening allocations: each horizontal bar equals screening intensity multiplied by that age group's "
        f"population share, expressed in percent. {source}"
    )
    if allocation_only:
        return [_allocations(rows, weights, allocation_path, allocation_source, dpi, control="screening", groups=BANDS,
                             labels=AGE_LABELS, xlabel="Screening allocation (% of population)", ticks=(0, 15, 30))]

    figures = [
        _final_states(rows, r0, MARKER_INDEX, objective, figure_root / f"{prefix}_final_states{suffix}.png", source, dpi),
    ]
    if framework:
        total_source = f"NPI-off optimized weighted screening intensity; R0=1 is omitted because no nontrivial allocation is identifiable. {source}"
        figures.append(_intervention_total(r0, total, STRATEGY_MARKER_INDEX, figure_root / f"{prefix}_screening_total{suffix}.png",
                                           total_source, dpi, ylabel="Screening intensity (%)", ticks=(0, 20, 40, 60, 80)))
    # The v7_c on-intervention curve reaches the lower edge of the two-row legend.
    preference_top = 0.935 if case == "v7_c" else 0.97
    preference_source = (
        "Contact preference = 100 times the difference between contact-weighted and population-weighted screening intensity "
        "over all four screening bands; positive values favor higher-contact groups, negative values favor lower-contact groups; "
        f"matched-total on-intervention and post-withdrawal optimized allocations; R0=1 is omitted. {source}"
    )
    figures.append(_strategy_preference(r0, preference_on, preference_off, STRATEGY_MARKER_INDEX,
                                        figure_root / f"{prefix}_contact_preference{suffix}.png", preference_source, dpi,
                                        ylabel="Contact preference (pp)", top=preference_top))
    if framework:
        figures.append(_allocations(rows, weights, allocation_path, allocation_source, dpi, control="screening", groups=BANDS,
                                    labels=AGE_LABELS, xlabel="Screening allocation (% of population)", ticks=(0, 15, 30)))
    return figures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=DEFAULT_DPI)
    targets = parser.add_mutually_exclusive_group()
    targets.add_argument("--case", choices=CASES, default="v6_c")
    targets.add_argument("--allocation-only", action="store_true", help="redraw only the v6_c framework allocation panel")
    args = parser.parse_args(argv)
    for path in render(args.dpi, case=args.case, allocation_only=args.allocation_only):
        print(path.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
