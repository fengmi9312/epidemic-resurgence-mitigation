"""Plot resource needs and age allocations at baseline R0 = 3 for v6 screening.

The validated cumulative-infections grid yields two resource/preference figures
and one NPI-on allocation figure. All age bars are weighted by population share
at 25% and 50% initial screening.
"""

from __future__ import annotations

import argparse

from analysis_pipeline.scripts.plot_screening_v6_cumulative_panels import (
    CONFIG_PATH,
    GRID_SIZE,
    PLOT_ROOT,
    ROOT,
    SCREENING_BANDS,
    _checked_inputs,
    _contact_intensity,
    _targeting_excess,
    _vaccination_allocations,
)
from experiments.first_opt_screening_dynamics.configuration import load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from src.epidemiology import effective_reproduction_number

import matplotlib.pyplot as plt
import numpy as np


BASELINE_R0 = 3.0
SNAPSHOT_TOTALS = (0.25, 0.50)
VACCINE_COLORS = ("#1d6a9a", "#9d6800", "#3d9ac4")
TRANSITIONAL_COLORS = ("#13866b", "#b23a71", "#4ead82")
NPI_ON_COLOR = "#c64b46"


def _r0_slice(rows):
    selected = rows.loc[np.isclose(rows["r0"], BASELINE_R0, rtol=0, atol=1e-9)].sort_values("total_index")
    if len(selected) != GRID_SIZE or selected["r0_index"].nunique() != 1 or not np.array_equal(selected["total_index"].to_numpy(dtype=int), np.arange(GRID_SIZE)):
        raise ValueError("the validated v6 grid has no complete R0 = 3 slice")
    screening = selected["target_screening_total"].to_numpy(dtype=float)
    if not np.allclose(screening, np.linspace(0, 1, GRID_SIZE), rtol=0, atol=1e-9):
        raise ValueError("the v6 screening-intensity grid differs from 0–100%")
    return selected, screening, int(selected["r0_index"].iloc[0])


def _crossing_at_one(screening: np.ndarray, reproduction: np.ndarray) -> float:
    if not np.isfinite(reproduction).all():
        raise ValueError("a reproduction-number curve contains invalid values")
    crossings = np.flatnonzero((reproduction[:-1] - 1) * (reproduction[1:] - 1) < 0)
    if crossings.size != 1:
        raise ValueError(f"expected one R=1 crossing, found {crossings.size}")
    index = int(crossings[0])
    fraction = (1 - reproduction[index]) / (reproduction[index + 1] - reproduction[index])
    return float(100 * (screening[index] + fraction * (screening[index + 1] - screening[index])))


def _threshold_positions(selected, screening: np.ndarray) -> tuple[float, float]:
    reference = build_experiment_context(load_settings(CONFIG_PATH), 1.0)
    first_allocation = selected[[f"first_opt_screening_{band}" for band in SCREENING_BANDS]].to_numpy(dtype=float)
    transmission = reference.open_parameters.transmission_matrix
    susceptible = np.ones(reference.model.n_groups)
    screened_factors = np.array([
        effective_reproduction_number(susceptible, transmission, reference.model.effective_infectiousness_for_screening(policy))
        for policy in first_allocation
    ])
    on_r0 = selected["r0"].to_numpy(dtype=float) * screened_factors
    off_reff = selected["vaccination_rt_before"].to_numpy(dtype=float)
    return _crossing_at_one(screening, on_r0), _crossing_at_one(screening, off_reff)


def _draw_figure(filename: str, screening: np.ndarray, resource: np.ndarray, preference: np.ndarray, age_contributions: np.ndarray, age_labels: tuple[str, ...], resource_label: str, allocation_label: str, thresholds: tuple[float, float], colors: tuple[str, str, str], dpi: int) -> None:
    scale = 0.5
    resource_color, preference_color, allocation_color = colors
    plot_left, plot_width = 0.23, 0.50
    fig = plt.figure(figsize=(1.6 * 3.5 / 3, 1.6))
    left = fig.add_axes((plot_left, 0.63, plot_width, 0.29))
    right = left.twinx()
    left.plot(100 * screening, resource, color=resource_color, linewidth=0.9 * scale)
    right.plot(100 * screening, preference, color=preference_color, linewidth=0.9 * scale, linestyle="--", dashes=(3 * scale, 1.7 * scale))
    on_r0, off_reff = thresholds
    left.axvline(on_r0, color="#4d4d4d", linewidth=0.55 * scale, linestyle=(0, (5 * scale, 4 * scale, 1.2 * scale, 4 * scale)), zorder=0)
    left.axvline(off_reff, color="#666666", linewidth=0.55 * scale, linestyle=(0, (5 * scale, 8 * scale)), zorder=0)
    fig.text(plot_left + plot_width * on_r0 / 100, 0.962, r"$R_0^{\mathrm{on}}=1$", ha="left", va="center", fontsize=5.5, color="#3f3f3f")
    fig.text(plot_left + plot_width * off_reff / 100, 0.962, r"$R_{\mathrm{eff}}^{\mathrm{post}}=1$", ha="center", va="center", fontsize=5.5, color="#525252")
    left.set_xlim(0, 100)
    left.set_xticks((0, 25, 50, 75, 100))
    left.set_ylim(bottom=0)
    right.set_ylim(-15, 15)
    right.set_yticks((-15, 0, 15))
    right.axhline(0, color="#999999", linewidth=0.3 * scale, zorder=0)
    left.set_xlabel("Screening intensity (%)", fontsize=5.5, labelpad=2 * scale)
    left.set_ylabel(resource_label, color=resource_color, fontsize=5.0, labelpad=2 * scale)
    right.set_ylabel("Contact\npreference (pp)", color=preference_color, fontsize=5.0, labelpad=2 * scale)
    fig.text(0.79, 0.962, r"$R_0=3$", ha="center", va="center", fontsize=6.5)

    finite_allocations = age_contributions[np.isfinite(age_contributions)]
    allocation_max = float(np.max(finite_allocations)) * 100 if finite_allocations.size else 0.0
    allocation_limit = min(100, max(5, int(np.ceil(allocation_max / 5)) * 5))
    for index, (total, position) in enumerate(zip(SNAPSHOT_TOTALS, (0.23, 0.63), strict=True)):
        ax = fig.add_axes((position, 0.12, 0.29, 0.32))
        matching = np.flatnonzero(np.isclose(screening, total, rtol=0, atol=1e-9))
        if matching.size != 1:
            raise ValueError(f"expected one saved allocation at {total:.0%} screening")
        values = age_contributions[matching[0]]
        if np.isfinite(values).all():
            ax.barh(np.arange(len(age_labels)), 100 * values, color=allocation_color, height=0.68)
        else:
            ax.text(0.5, 0.5, "Infeasible", transform=ax.transAxes, ha="center", va="center", fontsize=6.0)
        ax.set_ylim(len(age_labels) - 0.5, -0.5)
        ax.set_yticks(np.arange(len(age_labels)), age_labels if index == 0 else [])
        ax.set_xlim(0, allocation_limit)
        ticks = (0, allocation_limit / 2, allocation_limit)
        ax.set_xticks(ticks, [f"{tick:g}" for tick in ticks])
        ax.set_title(f"{total:.0%}", fontsize=6.0, pad=2 * scale)
        ax.tick_params(axis="y", length=1.2 * scale, width=0.4 * scale, labelsize=4.7, pad=1 * scale)
        ax.tick_params(axis="x", length=1.2 * scale, width=0.4 * scale, labelsize=5.2, pad=1 * scale)
        for spine in ax.spines.values():
            spine.set_linewidth(0.45 * scale)

    for ax in (left, right):
        ax.tick_params(length=1.5 * scale, width=0.45 * scale, labelsize=5.5, pad=1.5 * scale)
        for spine in ax.spines.values():
            spine.set_linewidth(0.45 * scale)
    left.tick_params(axis="y", colors=resource_color)
    right.tick_params(axis="y", colors=preference_color)
    fig.text(0.50, 0.045, allocation_label, ha="center", va="center", fontsize=5.5)
    path = PLOT_ROOT / filename
    fig.savefig(path, dpi=dpi, facecolor="white")
    plt.close(fig)
    print(path.relative_to(ROOT).as_posix(), flush=True)


def _draw_npi_on_allocations(screening: np.ndarray, age_contributions: np.ndarray, dpi: int) -> None:
    age_labels = ("0–19", "20–39", "40–59", "60+")
    snapshot_rows = [np.flatnonzero(np.isclose(screening, total, rtol=0, atol=1e-9)) for total in SNAPSHOT_TOTALS]
    if any(rows.size != 1 for rows in snapshot_rows):
        raise ValueError("expected one saved NPI-on allocation at each screening total")
    snapshots = np.array([age_contributions[rows[0]] for rows in snapshot_rows])
    allocation_max = float(np.max(snapshots)) * 100
    allocation_limit = max(5, int(np.ceil(allocation_max / 5)) * 5)
    fig = plt.figure(figsize=(1.6, 1.6))
    fig.text(0.5, 0.90, r"$R_0=3$", ha="center", va="center", fontsize=7.2)
    for index, (total, position) in enumerate(zip(SNAPSHOT_TOTALS, (0.20, 0.60), strict=True)):
        ax = fig.add_axes((position, 0.16, 0.32, 0.64))
        ax.barh(np.arange(len(age_labels)), 100 * snapshots[index], color=NPI_ON_COLOR, height=0.56)
        ax.set_ylim(len(age_labels) - 0.5, -0.5)
        ax.set_yticks(np.arange(len(age_labels)), age_labels if index == 0 else [])
        ax.set_xlim(0, allocation_limit)
        ticks = (0, allocation_limit / 2, allocation_limit)
        ax.set_xticks(ticks, [f"{tick:g}" for tick in ticks])
        ax.set_title(f"{total:.0%}", fontsize=7.0, pad=1)
        ax.tick_params(axis="y", length=0.6, width=0.2, labelsize=6.5, pad=0.5)
        ax.tick_params(axis="x", length=0.6, width=0.2, labelsize=6.2, pad=0.5)
        for spine in ax.spines.values():
            spine.set_linewidth(0.23)
    fig.text(0.5, 0.07, "Screening allocation (%)", ha="center", va="center", fontsize=6.1)
    path = PLOT_ROOT / "screening_v6_cumulative_r0_3_npi_on_allocations.png"
    fig.savefig(path, dpi=dpi, facecolor="white")
    plt.close(fig)
    print(path.relative_to(ROOT).as_posix(), flush=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--preference-only", action="store_true", help="Redraw the two resource/preference figures, preserving the allocation-only figure.")
    selection.add_argument("--transition-only", action="store_true", help="Redraw only the refined transitional-NPI slice.")
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    if not PLOT_ROOT.resolve().is_relative_to((ROOT / "figures").resolve()):
        raise ValueError("figure output path escapes the repository")

    rows, metadata = _checked_inputs()
    selected, screening, r0_index = _r0_slice(rows)
    thresholds = _threshold_positions(selected, screening)
    four_contacts, eight_contacts, four_weights, eight_weights, age_labels = _contact_intensity()
    npi_on_allocation = selected[[f"first_opt_screening_{band}" for band in SCREENING_BANDS]].to_numpy(dtype=float)
    if not np.isfinite(npi_on_allocation).all() or not np.allclose(npi_on_allocation @ four_weights, screening, rtol=0, atol=1e-5):
        raise ValueError("saved NPI-on allocation disagrees with its screening total")
    vaccine_allocation = _vaccination_allocations(metadata, age_labels)[:, r0_index, :]
    infeasible = selected["vaccination_status"].to_numpy() == "infeasible_with_configured_efficacy"
    vaccine_allocation[infeasible] = np.nan
    vaccine_total = 100 * selected["vaccination_total_coverage_equivalent"].to_numpy(dtype=float)
    vaccine_total[infeasible] = np.nan
    vaccine_preference = _targeting_excess(vaccine_allocation, eight_contacts, eight_weights)
    feasible = ~infeasible
    if not np.allclose(vaccine_total[feasible], 100 * (vaccine_allocation[feasible] @ eight_weights), rtol=0, atol=1e-5):
        raise ValueError("saved vaccine requirement disagrees with its age allocation")

    transitional_allocation = selected[[f"buffer_screening_{band}" for band in SCREENING_BANDS]].to_numpy(dtype=float)
    transitional_total = 100 * selected["buffer_screening_total"].to_numpy(dtype=float)
    transitional_preference = _targeting_excess(transitional_allocation, four_contacts, four_weights)
    if not np.allclose(transitional_total, 100 * (transitional_allocation @ four_weights), rtol=0, atol=1e-5):
        raise ValueError("saved transitional NPI total disagrees with its age allocation")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 5.0})
    PLOT_ROOT.mkdir(parents=True, exist_ok=True)
    if not args.transition_only:
        _draw_figure("screening_v6_cumulative_r0_3_vaccination_slice.png", screening, vaccine_total, vaccine_preference, vaccine_allocation * eight_weights, age_labels, "Minimum vaccine\nrequirement (%)", "Vaccine allocation (%)", thresholds, VACCINE_COLORS, args.dpi)
    _draw_figure("screening_v6_cumulative_r0_3_transitional_npi_slice.png", screening, transitional_total, transitional_preference, transitional_allocation * four_weights, ("0–19", "20–39", "40–59", "60+"), "Transitional NPI\nintensity (%)", "Screening allocation (%)", thresholds, TRANSITIONAL_COLORS, args.dpi)
    if not args.preference_only and not args.transition_only:
        _draw_npi_on_allocations(screening, npi_on_allocation * four_weights, args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
