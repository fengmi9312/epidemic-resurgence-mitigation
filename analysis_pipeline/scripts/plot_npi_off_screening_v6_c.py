"""Plot v6 free-screening outcomes and signed contact preference."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

# The comparison loader configures the repository-owned Matplotlib cache.
from analysis_pipeline.scripts.plot_free_intervention_final_states import _load_validated_summary, _sha256

import matplotlib.pyplot as plt
import numpy as np

from analysis_pipeline.scripts.plot_screening_v6_cumulative_panels import CONTACT_PATH, _contact_intensity, _targeting_excess


ROOT = Path(__file__).resolve().parents[2]
RESULT_ROOT = ROOT / "outputs" / "free_screening_dynamics" / "v6"
FIGURE_ROOT = ROOT / "figures" / "plots" / "npi_off_screening_v6_c"
BANDS = ("0_19", "20_39", "40_59", "60_plus")
OBJECTIVE = "cumulative_infections"
SIZE = (3.96, 2.508)
ON_COLOR = "#0072B2"
OFF_COLOR = "#D55E00"
TOTAL_COLOR = "#009E73"
# Keep more markers at low R0, and omit R0 = 1 from strategy curves.
MARKER_INDEX = np.r_[np.arange(0, 10, 2), np.arange(10, 101, 4), 100]
STRATEGY_MARKER_INDEX = np.r_[1, MARKER_INDEX[MARKER_INDEX > 0]]


@dataclass(frozen=True)
class ComparisonLayout:
    allocation_labels: tuple[str, ...]
    allocation_xlabel: str
    allocation_max: int
    total_ylabel: str
    total_suffix: str
    total_upper: int
    preference_ticks: tuple[int, ...]


def _checked_contact_hash(metadata: dict) -> str:
    study = metadata.get("config", {}).get("study", {})
    if study.get("contact_variant") != "reciprocal" or str(study.get("region_code")) != "840":
        raise ValueError("the free-intervention result does not use the expected US reciprocal contacts")
    contact_receipt = next((item for item in metadata.get("inputs", ()) if item.get("name") == "mixing_dataset"), None)
    contact_sha256 = _sha256(CONTACT_PATH)
    if contact_receipt is None or contact_receipt.get("sha256") != contact_sha256:
        raise ValueError("contact data differ from the validated free-intervention result")
    return contact_sha256


def _matched_allocations(rows, control: str, groups: tuple[str, ...], weights: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    on = rows[[f"matched_total_first_opt_{control}_{group}" for group in groups]].to_numpy(dtype=float)
    off = rows[[f"second_opt_{control}_{group}" for group in groups]].to_numpy(dtype=float)
    if any(not np.isfinite(rates).all() or np.any((rates < -1e-10) | (rates > 1 + 1e-10)) for rates in (on, off)):
        raise ValueError("saved intervention intensities must be finite and in [0, 1]")
    on_total = rows[f"matched_total_first_opt_{control}_total"].to_numpy(dtype=float)
    off_total = rows[f"second_opt_{control}_total"].to_numpy(dtype=float)
    if not np.allclose(on_total, off_total, rtol=0, atol=1e-9):
        raise ValueError("NPI-on and NPI-off strategies do not have the same intervention total")
    if not np.allclose(on @ weights, on_total, rtol=0, atol=1e-9) or not np.allclose(off @ weights, off_total, rtol=0, atol=1e-9):
        raise ValueError("saved intervention total disagrees with the weighted allocation")
    return on, off, off_total


def _load_curves(objective: str = OBJECTIVE, *, version: str = "v6"):
    data, summary_sha256, metadata = _load_validated_summary(RESULT_ROOT.with_name(version), "free_screening_dynamics", version)
    contact_sha256 = _checked_contact_hash(metadata)
    rows = data.loc[data["objective"] == objective].sort_values("r0_index")
    contacts, _, weights, _, _ = _contact_intensity()
    resource_weights = rows[[f"screening_resource_weight_{band}" for band in BANDS]].to_numpy(dtype=float)
    if not np.allclose(resource_weights, weights, rtol=0, atol=1e-9):
        raise ValueError("saved screening resource weights disagree with contact population weights")
    on, off, off_total = _matched_allocations(rows, "screening", BANDS, weights)
    preference_on = _targeting_excess(on, contacts, weights)
    preference_off = _targeting_excess(off, contacts, weights)
    if not np.isfinite(preference_on).all() or not np.isfinite(preference_off).all():
        raise ValueError("contact preference contains a non-finite value")
    return rows, off_total, preference_on, preference_off, weights, summary_sha256, contact_sha256


def _axes():
    figure, axis = plt.subplots(figsize=SIZE)
    figure.subplots_adjust(left=0.15, right=0.98, bottom=0.17, top=0.98)
    axis.set_xlim(1, 11)
    axis.set_xticks([1, 3, 5, 7, 9, 11])
    axis.set_xlabel(r"$R_0$", labelpad=2)
    axis.tick_params(length=2.5, pad=2)
    axis.grid(axis="y", color="#d0d0d0", linewidth=0.4, alpha=0.5)
    axis.set_axisbelow(True)
    return figure, axis


def _save(figure, path: Path, source: str, dpi: int, *, render_dpi: int | None = None) -> Path:
    path = path.resolve()
    allowed_roots = (ROOT / "figures" / "plots", ROOT / "figures" / "tmp" / "closure_equal_settings")
    if not any(path.is_relative_to(root) for root in allowed_roots):
        raise ValueError("NPI-off figures must remain in a designated figure directory")
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=render_dpi or dpi, facecolor="white", metadata={"Description": source},
                   pil_kwargs={"dpi": (dpi, dpi)} if render_dpi is not None else None)
    plt.close(figure)
    return path


def _allocation_comparison(r0: np.ndarray, allocations: tuple[np.ndarray, np.ndarray], layout: ComparisonLayout, path: Path, source: str, dpi: int) -> Path:
    figure, axes = plt.subplots(2, 2, figsize=SIZE, sharex=True, sharey=True)
    figure.subplots_adjust(left=0.15, right=0.975, bottom=0.17, top=0.84, wspace=0.15, hspace=0.38)
    positions = np.arange(len(layout.allocation_labels))
    for column, baseline_r0 in enumerate((4.0, 8.0)):
        selected = np.flatnonzero(np.isclose(r0, baseline_r0, rtol=0, atol=1e-9))
        if len(selected) != 1:
            raise ValueError(f"expected one validated allocation at R0 = {baseline_r0:g}")
        column_box = axes[0, column].get_position()
        figure.text(column_box.x0 + column_box.width / 2, 0.955, rf"$R_0={baseline_r0:g}$", ha="center", va="center", fontsize=7)
        for strategy, (allocation, color) in enumerate(zip(allocations, (ON_COLOR, OFF_COLOR), strict=True)):
            axis = axes[strategy, column]
            axis.barh(positions, allocation[selected[0]], height=0.65, color=color)
            axis.set_xlim(0, layout.allocation_max)
            tick_step = 25 if layout.allocation_max == 100 else 10
            axis.set_xticks(np.arange(0, layout.allocation_max + 1, tick_step))
            axis.set_yticks(positions, layout.allocation_labels)
            axis.set_ylim(len(positions) - 0.5, -0.5)
            axis.tick_params(length=2.0, pad=1.5, labelsize=5.7)
            axis.grid(axis="x", color="#d0d0d0", linewidth=0.4, alpha=0.5)
            axis.set_axisbelow(True)
    for axis in axes[:, 1]:
        axis.tick_params(axis="y", left=False, labelleft=False)
    figure.text(0.56, 0.89, "On-intervention optimized", color=ON_COLOR, ha="center", va="center", fontsize=7)
    figure.text(0.56, 0.505, "Post-withdrawal optimized", color=OFF_COLOR, ha="center", va="center", fontsize=7)
    figure.supxlabel(layout.allocation_xlabel, x=0.56, y=0.04, fontsize=7)
    return _save(figure, path, source, dpi)


def _contact_preference(r0: np.ndarray, on: np.ndarray, off: np.ndarray, markers: np.ndarray, ticks: tuple[int, ...], path: Path, source: str, dpi: int, *, ylabel: str = "Contact preference (pp)", legend_location: str = "upper left") -> Path:
    figure, axis = _axes()
    for values, color, marker, label in ((on, ON_COLOR, "o", "On-intervention optimized"), (off, OFF_COLOR, "D", "Post-withdrawal optimized")):
        axis.plot(r0[1:], values[1:], color=color, linewidth=0.85, zorder=2)
        axis.plot(r0[markers], values[markers], linestyle="None", marker=marker, markersize=3.4,
                  markerfacecolor="white", markeredgecolor=color, markeredgewidth=0.7, label=label, zorder=3)
    axis.set_xlim(1.04, 11.1)
    axis.set_xticks((1.1, 3, 5, 7, 9, 11))
    axis.set_ylim(ticks[0], ticks[-1])
    axis.set_yticks(ticks)
    axis.axhline(0, color="#888888", linewidth=0.5, zorder=1)
    axis.set_ylabel(ylabel, labelpad=2)
    axis.legend(loc=legend_location, frameon=False, markerscale=1.5, handletextpad=0.2, labelspacing=0.2)
    return _save(figure, path, source, dpi)


def _render_comparison(
    rows, total: np.ndarray, preference_on: np.ndarray | None, preference_off: np.ndarray | None,
    allocations: tuple[np.ndarray, np.ndarray], *, objective: str, layout: ComparisonLayout,
    figure_root: Path, source: str, preference_source: str, dpi: int, preference_ylabel: str = "Contact preference (pp)",
    preference_legend_location: str = "upper left",
) -> list[Path]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "axes.labelsize": 7, "legend.fontsize": 5.8})
    r0 = rows["r0"].to_numpy(dtype=float)
    output = []

    figure, axis = _axes()
    deaths = objective == "deaths"
    metric_scale = 100_000 if deaths else 100
    curves = (
        ("matched_total_first_opt_first", "On-intervention", "on-intervention", "first-opt", ON_COLOR, "o", "None"),
        ("matched_total_first_opt_second", "Post-withdrawal", "on-intervention", "first-opt", ON_COLOR, None, "--"),
        ("second_opt_first", "On-intervention", "post-withdrawal", "second-opt", OFF_COLOR, "D", "None"),
        ("second_opt_second", "Post-withdrawal", "post-withdrawal", "second-opt", OFF_COLOR, None, "-"),
    )
    for prefix, phase, optimized_phase, policy_label, color, marker, linestyle in curves:
        label = f"{phase} ({policy_label})" if deaths else f"{phase} final size\noptimized for {optimized_phase}"
        values = metric_scale * rows[f"{prefix}_{objective}_normalized"].to_numpy(dtype=float)
        if marker is None:
            axis.plot(r0, values, label=label, color=color, linestyle=linestyle, linewidth=1.15, zorder=4 if linestyle == "-" else 2)
        else:
            axis.plot(r0[MARKER_INDEX], values[MARKER_INDEX], label=label, linestyle="None", marker=marker, markersize=3.4, markerfacecolor="white", markeredgecolor=color, markeredgewidth=0.7, zorder=3)
    axis.set_xlim(0.9, 11.1)
    if deaths:
        upper = max(900, int(np.ceil(max(np.max(line.get_ydata()) for line in axis.lines) / 100)) * 100)
        axis.set(ylim=(-18, upper), yticks=np.arange(0, upper + 1, 200))
        axis.set_ylabel("Cumulative deaths\nper 100,000 population", labelpad=2)
    else:
        axis.set(ylim=(-2, 102), yticks=(0, 25, 50, 75, 100))
        axis.set_ylabel("Cumulative infections\n(% of population)", labelpad=2)
    axis.legend(loc="lower right", frameon=False, handlelength=1.8, markerscale=1.5, labelspacing=0.15, borderaxespad=0.3)
    prefix = figure_root.name
    output.append(_save(figure, figure_root / f"{prefix}_final_states.png", source, dpi))

    figure, axis = _axes()
    axis.plot(r0[1:], 100 * total[1:], color=TOTAL_COLOR, linewidth=0.85, zorder=2)
    axis.plot(r0[STRATEGY_MARKER_INDEX], 100 * total[STRATEGY_MARKER_INDEX], linestyle="None", marker="^", markersize=3.4, markerfacecolor="white", markeredgecolor=TOTAL_COLOR, markeredgewidth=0.7, zorder=3)
    axis.set_xlim(1.04, 11.1)
    axis.set_xticks((1.1, 3, 5, 7, 9, 11))
    axis.set_ylim(-2, layout.total_upper)
    axis.set_yticks(np.arange(0, layout.total_upper + 1, 20))
    axis.set_ylabel(layout.total_ylabel, labelpad=2)
    output.append(_save(figure, figure_root / f"{prefix}_{layout.total_suffix}.png", source, dpi))

    if preference_on is not None and preference_off is not None:
        output.append(_contact_preference(r0, preference_on, preference_off, STRATEGY_MARKER_INDEX, layout.preference_ticks,
                                         figure_root / f"{prefix}_contact_preference.png", f"{preference_source} {source}", dpi,
                                         ylabel=preference_ylabel, legend_location=preference_legend_location))
    output.append(_allocation_comparison(r0, allocations, layout, figure_root / f"{prefix}_r0_4_8_allocations.png", source, dpi))
    return output


def render(dpi: int | None = None, *, objective: str = OBJECTIVE) -> list[Path]:
    if objective == "deaths":
        from analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact import DEFAULT_DPI, render as render_compact

        return render_compact(DEFAULT_DPI if dpi is None else dpi, case="v6_d")
    if objective != OBJECTIVE:
        raise ValueError("objective must be cumulative_infections or deaths")
    rows, total, preference_on, preference_off, weights, summary_sha256, contact_sha256 = _load_curves(objective)
    on, off, _ = _matched_allocations(rows, "screening", BANDS, weights)
    layout = ComparisonLayout(
        allocation_labels=("0–19", "20–39", "40–59", "60+"),
        allocation_xlabel="Screening allocation (% of population)",
        allocation_max=30,
        total_ylabel="Screening intensity (%)",
        total_suffix="screening_total",
        total_upper=82,
        preference_ticks=(-15, -10, -5, 0, 5, 10, 15),
    )
    source = f"Validated free-screening v6 summary SHA-256: {summary_sha256}; contact input SHA-256: {contact_sha256}"
    preference_source = (
        "Contact preference = 100 times the difference between contact-weighted and population-weighted screening intensity "
        "over all four screening bands; positive values favor higher-contact groups, negative values favor lower-contact groups; R0=1 is omitted."
    )
    return _render_comparison(
        rows, total, preference_on, preference_off, (100 * on * weights, 100 * off * weights),
        objective=objective, layout=layout, figure_root=FIGURE_ROOT, source=source, preference_source=preference_source,
        dpi=720 if dpi is None else dpi,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, help="defaults to 720 for cumulative infections and 300 for compact deaths")
    parser.add_argument("--objective", choices=(OBJECTIVE, "deaths"), default=OBJECTIVE)
    args = parser.parse_args(argv)
    for path in render(args.dpi, objective=args.objective):
        print(path.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
