"""Plot v6 cumulative-infection outcomes against baseline R0 from validated results."""

from __future__ import annotations

import argparse
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
os.environ["MPLCONFIGDIR"] = str(ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np

from analysis_pipeline.scripts.plot_first_opt_dynamics_heatmaps import _load_validated_summary as load_fixed_total_summary
from analysis_pipeline.scripts.plot_free_intervention_final_states import _load_validated_summary as load_free_summary


OBJECTIVE = "cumulative_infections"
OUTPUT_DIR = ROOT / "figures" / "tmp"
FREE_ROOT = ROOT / "outputs" / "free_screening_dynamics" / "v6"
FIXED_ROOT = ROOT / "outputs" / "first_opt_screening_dynamics" / "v6"
FULL_LIFT = "first_opt_second_cumulative_infections_normalized"
TRANSITION_LIFT = "buffer_third_cumulative_infections_normalized"


def load_curves() -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray], dict[str, np.ndarray], str, str]:
    free, free_hash, free_metadata = load_free_summary(FREE_ROOT, "free_screening_dynamics", "v6")
    required = {"objective", "r0", "target_screening_total", FULL_LIFT, TRANSITION_LIFT}
    fixed, fixed_metadata, fixed_hash = load_fixed_total_summary(FIXED_ROOT, "first_opt_screening_dynamics/v6", required, "target_screening_total")
    if fixed_metadata["screening"] != free_metadata["config"]["screening"]:
        raise ValueError("free and fixed-total v6 studies use different screening profiles")

    free_rows = free.loc[free["objective"] == OBJECTIVE].sort_values("r0_index")
    fixed_rows = fixed.loc[fixed["objective"] == OBJECTIVE]
    r0 = free_rows["r0"].to_numpy(dtype=float)
    fixed_r0 = np.sort(fixed_rows["r0"].unique())
    if len(fixed_r0) != len(r0) or not np.allclose(fixed_r0, r0, rtol=0, atol=1e-12):
        raise ValueError("free and fixed-total v6 studies use different R0 grids")

    off_final = 100 * free_rows[f"second_opt_second_{OBJECTIVE}_normalized"].to_numpy(dtype=float)
    grouped = fixed_rows.groupby("r0", sort=True)[[FULL_LIFT, TRANSITION_LIFT]].agg(["min", "mean", "max"])
    ranges = {
        outcome: 100 * grouped[outcome][["min", "mean", "max"]].to_numpy(dtype=float)
        for outcome in (FULL_LIFT, TRANSITION_LIFT)
    }
    matrices = {
        outcome: 100 * fixed_rows.pivot(index="target_screening_total", columns="r0", values=outcome).sort_index().sort_index(axis=1).to_numpy(dtype=float)
        for outcome in (FULL_LIFT, TRANSITION_LIFT)
    }
    if not np.isfinite(off_final).all() or any(not np.isfinite(values).all() for values in (*ranges.values(), *matrices.values())):
        raise ValueError("plotted cumulative-infection outcomes must be finite")
    if any(values.shape != (101, len(r0)) for values in matrices.values()):
        raise ValueError("fixed-total outcomes do not form a complete 101 x 101 grid")
    return r0, off_final, ranges, matrices, free_hash, fixed_hash


def style_axis(axis) -> None:
    axis.set_xlim(1, 11)
    axis.set_xticks((1, 3, 5, 7, 9, 11))
    axis.set_ylim(0, 100)
    axis.set_yticks((0, 25, 50, 75, 100))
    axis.set_xlabel(r"$R_0^{\mathrm{base}}$", labelpad=3)
    axis.tick_params(length=2.5, pad=2)
    axis.grid(axis="y", color="#d7d7d7", linewidth=0.45, alpha=0.65)
    axis.set_axisbelow(True)


def save(figure, name: str, free_hash: str, fixed_hash: str, dpi: int) -> Path:
    path = OUTPUT_DIR / name
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(
        path,
        dpi=dpi,
        facecolor="white",
        metadata={
            "Description": f"Validated free-screening v6 summary SHA-256: {free_hash}; validated fixed-total first-opt v6 summary SHA-256: {fixed_hash}",
            "Software": f"Matplotlib {matplotlib.__version__}",
        },
    )
    plt.close(figure)
    return path


def render(dpi: int = 360) -> list[Path]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    r0, off_final, ranges, _matrices, free_hash, fixed_hash = load_curves()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9, "legend.fontsize": 7.5})

    figure, axis = plt.subplots(figsize=(4.2, 3.1))
    figure.subplots_adjust(left=0.16, right=0.98, bottom=0.16, top=0.91)
    axis.plot(r0, off_final, color="#D55E00", linewidth=1.45, marker="o", markevery=8, markersize=3.3, markerfacecolor="white", markeredgewidth=0.8)
    style_axis(axis)
    axis.set_ylabel("Cumulative infections\n(% of population)", labelpad=3)
    axis.set_title("NPI-off final size · optimized for NPI-off", loc="left", pad=5)
    paths = [save(figure, "screening_v6_npi_off_optimized_final_size_vs_r0.png", free_hash, fixed_hash, dpi)]

    figure, axes = plt.subplots(2, 1, figsize=(4.5, 5.0), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.16, right=0.98, bottom=0.105, top=0.975, hspace=0.29)
    panels = (
        (FULL_LIFT, "Second final after full NPI lift", "#0072B2"),
        (TRANSITION_LIFT, "Third final after transitional NPI lift", "#009E73"),
    )
    for axis, (outcome, title, color) in zip(axes, panels, strict=True):
        minimum, mean, maximum = ranges[outcome].T
        axis.fill_between(r0, minimum, maximum, color=color, alpha=0.11, linewidth=0)
        axis.plot(r0, minimum, color=color, linestyle=":", linewidth=0.9, label="Minimum")
        axis.plot(r0, mean, color=color, linewidth=1.55, label="Mean")
        axis.plot(r0, maximum, color=color, linestyle="--", linewidth=0.9, label="Maximum")
        style_axis(axis)
        axis.set_title(title, loc="left", pad=3)
        axis.set_ylabel("Cumulative infections\n(% of population)", labelpad=3)
    axes[0].tick_params(axis="x", labelbottom=False)
    axes[0].set_xlabel("")
    axes[0].legend(loc="lower right", ncol=3, frameon=False, handlelength=1.7, columnspacing=0.8, title="Across screening intensity")
    paths.append(save(figure, "screening_v6_first_opt_final_size_ranges_vs_r0.png", free_hash, fixed_hash, dpi))

    figure, axis = plt.subplots(figsize=(5.2, 3.5))
    figure.subplots_adjust(left=0.13, right=0.985, bottom=0.15, top=0.92)
    for outcome, color, label in (
        (FULL_LIFT, "#0072B2", "NPI-on optimized · full lift (mean)"),
        (TRANSITION_LIFT, "#009E73", "NPI-on optimized · transitional lift (mean)"),
    ):
        minimum, mean, maximum = ranges[outcome].T
        axis.fill_between(r0, minimum, maximum, color=color, alpha=0.13, linewidth=0, zorder=1)
        axis.plot(r0, mean, color=color, linewidth=1.5, label=label, zorder=3)
    axis.plot(r0, off_final, color="#D55E00", linewidth=1.7, marker="o", markevery=10, markersize=3.2, markerfacecolor="white", markeredgewidth=0.8, label="NPI-off optimized · full lift", zorder=5)
    style_axis(axis)
    axis.set_ylabel("Cumulative infections\n(% of population)", labelpad=3)
    axis.set_title("Post-lift final size", loc="left", pad=5)
    axis.legend(loc="lower right", frameon=False, title="Bands: min–max across screening intensity", handlelength=2.0, labelspacing=0.25)
    paths.append(save(figure, "screening_v6_combined_final_sizes_vs_r0.png", free_hash, fixed_hash, dpi))
    return paths


def render_density(dpi: int = 360) -> Path:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    r0, off_final, _ranges, matrices, free_hash, fixed_hash = load_curves()
    final_edges = np.linspace(0, 100, 51)
    r0_edges = np.r_[r0[0] - (r0[1] - r0[0]) / 2, (r0[:-1] + r0[1:]) / 2, r0[-1] + (r0[-1] - r0[-2]) / 2]
    panels = (
        (FULL_LIFT, "Second final after full NPI lift"),
        (TRANSITION_LIFT, "Third final after transitional NPI lift"),
    )
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9, "legend.fontsize": 7.5})
    figure, axes = plt.subplots(1, 2, figsize=(8.0, 3.4), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.09, right=0.85, bottom=0.16, top=0.87, wspace=0.13)
    norm = PowerNorm(gamma=0.5, vmin=0, vmax=100)
    for axis, (outcome, title) in zip(axes, panels, strict=True):
        values = matrices[outcome]
        if np.any((values < 0) | (values > 100)):
            raise ValueError(f"{outcome} must lie between 0 and 100% of population")
        counts = np.column_stack([np.histogram(values[:, index], bins=final_edges)[0] for index in range(len(r0))])
        if not np.all(counts.sum(axis=0) == values.shape[0]):
            raise ValueError(f"{outcome} has final-size values outside the plotted bins")
        occupancy = counts * (100 / values.shape[0])
        mesh = axis.pcolormesh(r0_edges, final_edges, occupancy, shading="flat", cmap="Blues", norm=norm, rasterized=True)
        axis.plot(r0, off_final, color="#D55E00", linewidth=1.35, label="NPI-off optimized · full lift", zorder=3)
        axis.set_xlim(r0_edges[0], r0_edges[-1])
        axis.set_xticks((1, 3, 5, 7, 9, 11))
        axis.set_ylim(0, 100)
        axis.set_yticks((0, 25, 50, 75, 100))
        axis.set_xlabel(r"$R_0^{\mathrm{base}}$", labelpad=3)
        axis.set_title(title, loc="left", pad=5)
        axis.tick_params(length=2.5, pad=2)
    axes[0].set_ylabel("Cumulative infections (% of population)", labelpad=3)
    axes[0].legend(loc="lower right", frameon=False, handlelength=1.7)
    colorbar_axis = figure.add_axes((0.875, 0.18, 0.018, 0.65))
    colorbar = figure.colorbar(mesh, cax=colorbar_axis, ticks=(0, 1, 5, 10, 25, 50, 100))
    colorbar.set_label("Screening-total share per 2-pp bin (%)", labelpad=5)
    colorbar.ax.tick_params(length=2.5, pad=2)
    return save(figure, "screening_v6_final_size_density_vs_r0.png", free_hash, fixed_hash, dpi)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=360)
    parser.add_argument("--density-only", action="store_true", help="render only the two-panel final-size density diagnostic")
    args = parser.parse_args(argv)
    paths = [render_density(args.dpi)] if args.density_only else render(args.dpi)
    for path in paths:
        print(path.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
