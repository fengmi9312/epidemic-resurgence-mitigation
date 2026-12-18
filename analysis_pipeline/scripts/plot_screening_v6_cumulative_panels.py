"""Render the v6 cumulative-infections screening result panels.

The horizontal coordinate is the calibrated, unscreened baseline R0. Threshold
contours mark the screened R0 at NPI onset and the unscreened Rt at the first
NPI-on final state immediately after screening is lifted, before vaccination
or buffer screening.
"""

from __future__ import annotations

import argparse
import json
import os
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
RESULT_ROOT = ROOT / "outputs" / "first_opt_screening_dynamics" / "v6"
PLOT_ROOT = ROOT / "figures" / "plots" / "vaccination_and_transitional_npi_screening_v6_c"
CONTACT_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v3" / "complete.npz"
CONFIG_PATH = ROOT / "config" / "experiments" / "first_opt_screening_dynamics_v6.json"
os.environ["MPLCONFIGDIR"] = str(ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.path import Path as PlotPath
from matplotlib.ticker import PercentFormatter, ScalarFormatter
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd

from analysis_pipeline.scripts.plot_first_opt_dynamics_heatmaps import OBJECTIVES, _load_validated_summary, _sha256
from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from src.data_loaders.age_region_mixing import load_age_region_mixing_inputs
from src.epidemiology import effective_reproduction_number


OBJECTIVE = "cumulative_infections"
SCREENING_BANDS = ("0_19", "20_39", "40_59", "60_plus")
GRID_SIZE = 101
CELL_COUNT = GRID_SIZE * GRID_SIZE
CONTOUR_LEVELS = (1.0,)
THRESHOLD_COLORS = {
    "first_final": ("#55dfff", "#27323a"),
    "second_final_open": ("#006a8e", "#27323a"),
    "npi_targeting": ("#005fa8", "#27323a"),
    "vaccine_second_final": ("#55dfff", "#27323a"),
    "vaccine_total": ("#ffed66", "#f5f2e8"),
    "vaccine_targeting": ("#55dfff", "#27323a"),
    "buffer_third_final": ("#005fa8", "#27323a"),
    "buffer_total": ("#ffe76a", "#f5f2e8"),
    "buffer_targeting": ("#ffe76a", "#27323a"),
}
REQUIRED_COLUMNS = {
    "objective", "r0", "r0_index", "total_index", "target_screening_total",
    "first_opt_first_cumulative_infections_normalized", "first_opt_second_cumulative_infections_normalized",
    "vaccination_second_cumulative_infections_normalized", "buffer_third_cumulative_infections_normalized",
    "vaccination_total_coverage_equivalent", "buffer_screening_total", "vaccination_status",
    "vaccination_rt_before", "buffer_rt_before",
}
REQUIRED_COLUMNS.update(f"first_opt_screening_{band}" for band in SCREENING_BANDS)
REQUIRED_COLUMNS.update(f"buffer_screening_{band}" for band in SCREENING_BANDS)


def _checked_inputs(objective: str = OBJECTIVE, *, apply_refinement: bool = True, result_root: Path = RESULT_ROOT, config_path: Path = CONFIG_PATH) -> tuple[pd.DataFrame, dict]:
    if objective not in OBJECTIVES:
        raise ValueError(f"unknown objective: {objective}")
    required = REQUIRED_COLUMNS | {f"{phase}_{objective}_normalized" for phase in ("first_opt_first", "first_opt_second", "vaccination_second", "buffer_third")}
    data, metadata, _ = _load_validated_summary(result_root, f"first_opt_screening_dynamics/{result_root.name}", required, "target_screening_total")
    if _sha256(config_path) != metadata.get("config_sha256"):
        raise ValueError("configuration does not match the validated result")
    if code_sha256(config_path) != metadata.get("code_sha256"):
        raise ValueError("current screening model code differs from the validated run; NPI-on R0 cannot be recomputed safely")
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if config["study"].get("contact_variant") != "reciprocal" or config["screening"].get("model_age_to_screening_group") != [0, 0, 1, 1, 2, 2, 3, 3]:
        raise ValueError("result no longer uses the expected US reciprocal contacts or four screening bands")
    contact_receipt = next((item for item in metadata.get("inputs", ()) if item.get("name") == "mixing_dataset"), None)
    if contact_receipt is None or contact_receipt.get("sha256") != _sha256(CONTACT_PATH):
        raise ValueError("contact matrix differs from the validated input")
    if str(metadata.get("region_code", config["study"].get("region_code"))) != "840":
        raise ValueError("result is not for the United States")

    rows = data.loc[data["objective"] == objective].sort_values(["total_index", "r0_index"]).reset_index(drop=True)
    if len(rows) != CELL_COUNT or not np.array_equal(rows["total_index"].to_numpy(dtype=int), np.repeat(np.arange(GRID_SIZE), GRID_SIZE)) or not np.array_equal(rows["r0_index"].to_numpy(dtype=int), np.tile(np.arange(GRID_SIZE), GRID_SIZE)):
        raise ValueError(f"{result_root.name} {objective} index grid is incomplete")
    if not np.allclose(rows["vaccination_rt_before"], rows["buffer_rt_before"], rtol=0, atol=1e-9):
        raise ValueError("vaccination and buffer pathways disagree on first-stage NPI-lift Rt")
    if not rows["vaccination_status"].isin(("already_below_target", "validated_minimum", "infeasible_with_configured_efficacy")).all():
        raise ValueError("unknown vaccination status")
    if objective == OBJECTIVE and result_root.resolve() == RESULT_ROOT.resolve() and apply_refinement:
        from analysis_pipeline.scripts.screening_transition_refinement import apply_transition_refinement

        rows, revision = apply_transition_refinement(rows)
        metadata = {**metadata, "transition_refinement": revision}
    return rows, metadata


def _contact_intensity() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, tuple[str, ...]]:
    mixing = load_age_region_mixing_inputs(CONTACT_PATH, "840", contact_variant="reciprocal")
    if len(mixing.age_labels) != 8 or mixing.total_contact_rates.shape != (8, 8):
        raise ValueError("expected the eight-age US reciprocal contact matrix")
    population = np.asarray(mixing.population_counts, dtype=float)
    eight_weights = population / population.sum()
    four_weights = eight_weights.reshape(4, 2).sum(axis=1)
    eight_contacts = np.asarray(mixing.total_contact_rates, dtype=float).sum(axis=1)
    four_contacts = np.array([np.average(eight_contacts[2 * age : 2 * age + 2], weights=population[2 * age : 2 * age + 2]) for age in range(4)])
    return four_contacts, eight_contacts, four_weights, eight_weights, tuple(mixing.age_labels)


def _vaccination_allocations(metadata: dict, age_labels: tuple[str, ...], objective: str = OBJECTIVE, *, result_root: Path = RESULT_ROOT) -> np.ndarray:
    path = result_root / "age_distributions.csv.gz"
    receipt = metadata.get("artifacts", {}).get("age_distributions", {})
    if receipt.get("rows") != CELL_COUNT * len(metadata.get("objectives", OBJECTIVES)) * 5 * 8 or receipt.get("sha256") != _sha256(path):
        raise ValueError("age distributions do not match their validated receipt")
    values = np.full((GRID_SIZE, GRID_SIZE, 8), np.nan)
    seen = np.zeros(values.shape, dtype=bool)
    columns = ["objective", "r0_index", "total_index", "pathway", "phase", "age_index", "age_group", "vaccination_coverage_equivalent"]
    for chunk in pd.read_csv(path, usecols=columns, chunksize=200_000):
        selected = chunk.loc[(chunk["objective"] == objective) & (chunk["pathway"] == "minimum_vaccination") & (chunk["phase"] == "second_after_reopening")]
        if selected.empty:
            continue
        total = selected["total_index"].to_numpy(dtype=int)
        r0 = selected["r0_index"].to_numpy(dtype=int)
        age = selected["age_index"].to_numpy(dtype=int)
        if np.any((total < 0) | (total >= GRID_SIZE) | (r0 < 0) | (r0 >= GRID_SIZE) | (age < 0) | (age >= 8)):
            raise ValueError("vaccination age-distribution index is out of range")
        if not np.array_equal(selected["age_group"].to_numpy(), np.asarray(age_labels)[age]):
            raise ValueError("vaccination age labels do not match the contact input")
        coordinates = (total, r0, age)
        linear = np.ravel_multi_index(coordinates, seen.shape)
        if seen[coordinates].any() or np.unique(linear).size != len(linear):
            raise ValueError("duplicate vaccination allocation cell")
        coverage = selected["vaccination_coverage_equivalent"].to_numpy(dtype=float)
        if not np.isfinite(coverage).all() or np.any((coverage < -1e-10) | (coverage > 1 + 1e-10)):
            raise ValueError("vaccination age coverage is outside [0, 1]")
        values[coordinates] = coverage
        seen[coordinates] = True
    if not seen.all():
        raise ValueError(f"vaccination allocations do not cover the {objective} grid")
    return values


def _targeting_excess(allocation: np.ndarray, contacts: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Contact-weighted minus population-weighted allocation, in percentage points."""
    if allocation.shape[-1] != contacts.size or weights.shape != contacts.shape:
        raise ValueError("allocation and contact age groups differ")
    valid = np.isfinite(allocation).all(axis=-1)
    if np.any((allocation[valid] < -1e-10) | (allocation[valid] > 1 + 1e-10)):
        raise ValueError("allocation is outside [0, 1]")
    mean_contacts = np.dot(weights, contacts)
    if mean_contacts <= 0 or not np.isclose(weights.sum(), 1.0):
        raise ValueError("invalid contact or population weights")
    population_mean = np.sum(allocation * weights, axis=-1)
    contact_mean = np.sum(allocation * weights * contacts, axis=-1) / mean_contacts
    excess = 100.0 * (contact_mean - population_mean)
    return np.where(valid, np.where(np.abs(excess) < 1e-10, 0.0, excess), np.nan)


def _grid(rows: pd.DataFrame, name: str, scale: float = 1.0) -> np.ndarray:
    return rows[name].to_numpy(dtype=float).reshape(GRID_SIZE, GRID_SIZE) * scale


def _screened_onset_r0(rows: pd.DataFrame, first_allocation: np.ndarray, *, config_path: Path = CONFIG_PATH) -> np.ndarray:
    """Recompute NPI-on basic reproduction at the saved first-opt policies."""
    reference = build_experiment_context(load_settings(config_path), 1.0)
    susceptible = np.ones(reference.model.n_groups)
    transmission = reference.open_parameters.transmission_matrix
    factors = np.array([
        effective_reproduction_number(susceptible, transmission, reference.model.effective_infectiousness_for_screening(policy))
        for policy in first_allocation
    ])
    screened = rows["r0"].to_numpy(dtype=float) * factors
    if not np.isfinite(screened).all() or np.any(screened < 0) or np.any(screened > rows["r0"].to_numpy(dtype=float) + 1e-8):
        raise ValueError("recomputed NPI-on R0 is inconsistent with the unscreened baseline")
    zero_screening = np.isclose(first_allocation, 0.0, rtol=0, atol=1e-12).all(axis=1)
    if zero_screening.any() and not np.allclose(screened[zero_screening], rows.loc[zero_screening, "r0"], rtol=1e-9, atol=1e-9):
        raise ValueError("zero screening must recover the baseline R0")
    return screened.reshape(GRID_SIZE, GRID_SIZE)


def _panels(rows: pd.DataFrame, metadata: dict, objective: str = OBJECTIVE, *, result_root: Path = RESULT_ROOT, config_path: Path = CONFIG_PATH) -> dict[str, np.ndarray]:
    four_contacts, eight_contacts, four_weights, eight_weights, age_labels = _contact_intensity()
    first_allocation = rows[[f"first_opt_screening_{band}" for band in SCREENING_BANDS]].to_numpy(dtype=float)
    buffer_allocation = rows[[f"buffer_screening_{band}" for band in SCREENING_BANDS]].to_numpy(dtype=float)
    vaccine_allocation = _vaccination_allocations(metadata, age_labels, objective, result_root=result_root)
    scale = OBJECTIVES[objective]["scale"]
    vaccine_infeasible = rows["vaccination_status"].to_numpy() == "infeasible_with_configured_efficacy"
    vaccine_allocation.reshape(CELL_COUNT, 8)[vaccine_infeasible] = np.nan
    return {
        "r0": rows["r0"].to_numpy(dtype=float).reshape(GRID_SIZE, GRID_SIZE)[0],
        "total": rows["target_screening_total"].to_numpy(dtype=float).reshape(GRID_SIZE, GRID_SIZE)[:, 0],
        "onset_r0": _screened_onset_r0(rows, first_allocation, config_path=config_path),
        "rt": _grid(rows, "vaccination_rt_before"),
        "first_final": _grid(rows, f"first_opt_first_{objective}_normalized", scale),
        "second_final_open": _grid(rows, f"first_opt_second_{objective}_normalized", scale),
        "npi_targeting": _targeting_excess(first_allocation, four_contacts, four_weights).reshape(GRID_SIZE, GRID_SIZE),
        "vaccine_second_final": np.where(vaccine_infeasible.reshape(GRID_SIZE, GRID_SIZE), np.nan, _grid(rows, f"vaccination_second_{objective}_normalized", scale)),
        "vaccine_total": np.where(vaccine_infeasible.reshape(GRID_SIZE, GRID_SIZE), np.nan, _grid(rows, "vaccination_total_coverage_equivalent", 100.0)),
        "vaccine_targeting": _targeting_excess(vaccine_allocation, eight_contacts, eight_weights),
        "buffer_third_final": _grid(rows, f"buffer_third_{objective}_normalized", scale),
        "buffer_total": _grid(rows, "buffer_screening_total", 100.0),
        "buffer_targeting": _targeting_excess(buffer_allocation, four_contacts, four_weights).reshape(GRID_SIZE, GRID_SIZE),
    }


def _threshold_contour(ax, panels: dict[str, np.ndarray], field: str, color: str, line_style, label: str, *, linewidth: float = 1.05, interior_label: bool = False, label_fontsize: float = 4.5) -> None:
    contours = ax.contour(panels["r0"], panels["total"], panels[field], levels=CONTOUR_LEVELS, colors=color, linestyles="--" if isinstance(line_style, tuple) else line_style, linewidths=linewidth)
    if isinstance(line_style, tuple):
        # Apply custom spacing after contour creation; its keyword sanitizer flattens dash tuples.
        contours.set_linestyle(line_style)
    label_positions = []
    preferred_totals = (0.55, 0.65, 0.75, 0.85, 0.4)
    if interior_label:
        preferred_totals += tuple(panels["total"][1:-1][::-1])
    for level in contours.levels:
        for preferred_total in preferred_totals:
            row_index = np.argmin(np.abs(panels["total"] - preferred_total))
            values = panels[field][row_index]
            crossings = np.flatnonzero((values[:-1] - level) * (values[1:] - level) < 0)
            if len(crossings):
                index = crossings[-1]
                x_values = panels["r0"]
                fraction = (level - values[index]) / (values[index + 1] - values[index])
                x_position = x_values[index] + fraction * (x_values[index + 1] - x_values[index])
                margin = 0.15 * (x_values[-1] - x_values[0])
                if interior_label and not x_values[0] + margin < x_position < x_values[-1] - margin:
                    continue
                label_positions.append((x_position, panels["total"][row_index]))
                break
    if label_positions:
        ax.clabel(contours, contours.levels, inline=True, fontsize=label_fontsize, fmt=lambda _level: label, manual=label_positions)


def _text_footprint(artist, renderer) -> PlotPath:
    extent = artist.get_window_extent(renderer)
    angle = artist.get_rotation()
    artist.set_rotation(0)
    try:
        straight = artist.get_window_extent(renderer)
    finally:
        artist.set_rotation(angle)
    outline = PlotPath.unit_rectangle().transformed(Affine2D().scale(straight.width, straight.height).rotate_deg(angle))
    rotated_extent = outline.get_extents()
    return outline.transformed(Affine2D().translate(extent.x0 - rotated_extent.x0, extent.y0 - rotated_extent.y0))


def _region_label_fits(ax, bounds, r0: np.ndarray, total: np.ndarray, region: np.ndarray, occupied) -> bool:
    if not (ax.bbox.contains(*bounds.p0) and ax.bbox.contains(*bounds.p1)):
        return False
    if any(other.intersects_bbox(bounds, filled=True) for other in occupied):
        return False
    extent = bounds.transformed(ax.transData.inverted())
    # Check every vertex of each contour cell touched by the padded label.
    # A cell with all vertices strictly on the correct side cannot contain
    # either threshold contour, even when the text lies between grid points.
    left = max(0, np.searchsorted(r0, extent.x0, side="right") - 1)
    right = np.searchsorted(r0, extent.x1, side="left") + 1
    bottom = max(0, np.searchsorted(total, extent.y0, side="right") - 1)
    top = np.searchsorted(total, extent.y1, side="left") + 1
    vertices = region[bottom:top, left:right]
    return bool(vertices.size and vertices.all())


def _region_labels(ax, panels: dict[str, np.ndarray], image, post_critical_tolerance: float = 0.0) -> None:
    """Keep each label and its clearance inside the displayed threshold contours."""
    r0, total = panels["r0"], panels["total"]
    on, post = panels["onset_r0"], panels["rt"]
    below_post = post < 1 - post_critical_tolerance
    above_post = post > 1 + post_critical_tolerance
    regions = {"III": (on < 1) & above_post, "II": (on > 1) & above_post, "I": (on > 1) & below_post}
    renderer = ax.figure.canvas.get_renderer()
    occupied = [_text_footprint(artist, renderer) for artist in ax.texts if artist.get_visible()]
    padding = renderer.points_to_pixels(1.5)
    anchors = (("III", 0.05, 0.95, "left", "top"), ("II", 0.95, 0.95, "right", "top"), ("I", 0.95, 0.05, "right", "bottom"))
    for label, x, y, horizontal, vertical in anchors:
        artist = ax.text(x, y, label, transform=ax.transAxes, ha=horizontal, va=vertical, fontsize=6.5, fontfamily="DejaVu Serif", fontweight="bold", zorder=5)
        bounds = artist.get_window_extent(renderer).padded(padding)
        if not _region_label_fits(ax, bounds, r0, total, regions[label], occupied):
            coords = np.arange(2, 99) / 100
            candidates = sorted(product(coords, repeat=2), key=lambda xy: (xy[0] - x) ** 2 + (xy[1] - y) ** 2)
            for new_x, new_y in candidates:
                moved = bounds.translated((new_x - x) * ax.bbox.width, (new_y - y) * ax.bbox.height)
                if _region_label_fits(ax, moved, r0, total, regions[label], occupied):
                    artist.set_position((new_x, new_y))
                    break
            else:
                raise ValueError(f"no interior placement fits the full region {label} label")
        occupied.append(_text_footprint(artist, renderer))
        x, y = artist.get_position()
        row = int(np.argmin(np.abs(total - (total[0] + y * (total[-1] - total[0])))))
        column = int(np.argmin(np.abs(r0 - (r0[0] + x * (r0[-1] - r0[0])))))
        background = image.to_rgba(image.get_array()[row, column])
        color = "black" if np.dot(background[:3], (0.2126, 0.7152, 0.0722)) > 0.45 else "white"
        artist.set_color(color)


def _axes(ax, panels: dict[str, np.ndarray], title: str, threshold_colors: tuple[str, str], post_critical_tolerance: float, interior_contour_labels: bool, label_regions: bool, intervention_label: str) -> None:
    ax.set_title(title, fontsize=5.5, pad=2)
    ax.set_xlim(1, 11)
    ax.set_ylim(0, 1)
    ax.set_xticks([1, 3, 5, 7, 9, 11])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    ax.set_xlabel(r"$R_0$", fontsize=5.5, labelpad=1)
    ax.set_ylabel(f"{intervention_label} intensity (%)", fontsize=5.5, labelpad=1)
    ax.tick_params(length=1.5, width=0.45, labelsize=5.5, pad=1.5)
    for spine in ax.spines.values():
        spine.set_linewidth(0.45)
    threshold_fontsize = 5.1 if label_regions else 4.5
    _threshold_contour(ax, panels, "onset_r0", threshold_colors[0], (0, (7, 6, 1.5, 6)), r"$R_0^{\mathrm{on}}=1$", linewidth=0.15, interior_label=interior_contour_labels or bool(post_critical_tolerance), label_fontsize=threshold_fontsize)
    if post_critical_tolerance:
        _post_critical_band(ax, panels, threshold_colors[1], post_critical_tolerance)
    else:
        _threshold_contour(ax, panels, "rt", threshold_colors[1], (0, (7, 21)), r"$R_{\mathrm{eff}}^{\mathrm{post}}=1$", linewidth=0.15, interior_label=interior_contour_labels, label_fontsize=threshold_fontsize)


def _post_critical_band(ax, panels: dict[str, np.ndarray], color: str, tolerance: float) -> None:
    """Mark a numerical critical plateau without tracing roundoff around one."""
    edges = (1.0 - tolerance, 1.0 + tolerance)
    band = ax.contourf(panels["r0"], panels["total"], panels["rt"], levels=edges, colors="none", hatches=["//"])
    band.set_edgecolor(color)
    band.set_linewidth(0.0)
    ax.contour(panels["r0"], panels["total"], panels["rt"], levels=edges, colors=color, linestyles="--", linewidths=0.15)


def _draw(
    ax, panels: dict[str, np.ndarray], key: str, title: str, cmap, norm: Normalize,
    post_critical_tolerance: float = 0.0, interior_contour_labels: bool = False,
    label_regions: bool = False, intervention_label: str = "Screening",
    threshold_colors: tuple[str, str] | None = None,
):
    values = np.ma.masked_invalid(panels[key])
    image = ax.pcolormesh(panels["r0"], panels["total"], values, shading="nearest", cmap=cmap, norm=norm, rasterized=True)
    _axes(ax, panels, title, threshold_colors or THRESHOLD_COLORS[key], post_critical_tolerance, interior_contour_labels, label_regions, intervention_label)
    if label_regions:
        _region_labels(ax, panels, image, post_critical_tolerance)
    return image


def _save(
    panels: dict[str, np.ndarray], filename: str, specs: tuple[tuple[str, str, str], ...],
    norms: dict[str, Normalize], dpi: int, *, output_root: Path = PLOT_ROOT,
    post_critical_tolerance: float = 0.0, burden_label: str = "Cumulative infections (% of population)",
    interior_contour_labels: bool = False, label_regions: bool = False, intervention_label: str = "Screening",
    targeting_label: str = "Contact preference (pp)",
    threshold_colors: dict[str, tuple[str, str]] | None = None,
    colorbar_labels: dict[str, str] | None = None,
) -> Path:
    if not np.isfinite(post_critical_tolerance) or not 0 <= post_critical_tolerance < 1:
        raise ValueError("critical tolerance must lie in [0, 1)")
    output_root = output_root.resolve()
    path = (output_root / filename).resolve()
    if not path.is_relative_to(ROOT / "figures") or not path.is_relative_to(output_root):
        raise ValueError("figure output path escapes the repository figures directory")
    output_root.mkdir(parents=True, exist_ok=True)
    figure_width, figure_height = (2.0 * len(specs) if len(specs) > 1 else 2.1), 5.0 / 3
    if len(specs) == 1 and filename.endswith("_npi_on_contact_targeting.png"):
        figure_width = 1.953
    fig = plt.figure(figsize=(figure_width, figure_height))
    # Fixed positions in inches keep every heatmap's plotting area identical.
    plot_left, plot_bottom, plot_width, plot_height = 0.32, 0.27, 1.22, 1.27
    bar_left, bar_bottom, bar_width, bar_height = 1.61, 0.37, 0.05, 1.07
    maps = {"burden": plt.get_cmap("magma").copy(), "resource": plt.get_cmap("viridis").copy(), "targeting": plt.get_cmap("RdBu_r").copy()}
    for cmap in maps.values():
        cmap.set_bad("#e2e2e2")
    label_regions = label_regions or output_root == PLOT_ROOT.resolve()
    for index, (key, title, kind) in enumerate(specs):
        offset = 2.0 * index
        ax = fig.add_axes(((offset + plot_left) / figure_width, plot_bottom / figure_height, plot_width / figure_width, plot_height / figure_height))
        cax = fig.add_axes(((offset + bar_left) / figure_width, bar_bottom / figure_height, bar_width / figure_width, bar_height / figure_height))
        colors = None if threshold_colors is None else threshold_colors.get(key)
        image = _draw(ax, panels, key, title, maps[kind], norms[kind], post_critical_tolerance, interior_contour_labels, label_regions, intervention_label, colors)
        resource_label = "Population coverage equivalent (%)" if key == "vaccine_total" else f"{intervention_label} total (%)"
        label = (colorbar_labels or {}).get(key) or {"burden": burden_label, "resource": resource_label, "targeting": targeting_label}[kind]
        formatter = None
        if kind == "burden" and norms[kind].vmax >= 10_000:
            formatter = ScalarFormatter(useMathText=True)
            formatter.set_powerlimits((3, 3))
        colorbar = fig.colorbar(image, cax=cax, label=label, format=formatter)
        if formatter is not None:
            colorbar.ax.yaxis.get_offset_text().set_horizontalalignment("left")
            colorbar.ax.yaxis.get_offset_text().set_x(0.0)
        colorbar.ax.tick_params(length=1.5, width=0.45, labelsize=5.5, pad=1.5)
        colorbar.ax.yaxis.label.set_size(5.0)
        colorbar.ax.yaxis.labelpad = 1
        colorbar.outline.set_linewidth(0.45)
    if post_critical_tolerance:
        tolerance_label = f"{post_critical_tolerance:g}"
        if tolerance_label.startswith("1e"):
            tolerance_label = r"$10^{" + str(int(tolerance_label.split("e")[1])) + "}$"
        fig.text(0.5, 0.001, r"Hatched: $|R_{\mathrm{eff}}^{\mathrm{post}}-1|\leq$ " + tolerance_label, ha="center", va="bottom", fontsize=3.5)
    fig.savefig(path, dpi=dpi, facecolor="white", metadata={"Title": filename.removesuffix(".png"), "Software": f"Matplotlib {matplotlib.__version__}"})
    plt.close(fig)
    return path


def _figure_specs(prefix: str, outcome: str = "final size") -> tuple:
    return (
        (f"{prefix}_first_opt_final_states.png", (("first_final", f"On-intervention {outcome}", "burden"), ("second_final_open", f"Post-withdrawal {outcome}", "burden"))),
        (f"{prefix}_npi_on_contact_targeting.png", (("npi_targeting", "On-intervention allocation", "targeting"),)),
        (f"{prefix}_vaccination_second_final.png", (("vaccine_second_final", f"Post-vaccination {outcome}", "burden"),)),
        (f"{prefix}_vaccination_and_targeting.png", (("vaccine_total", "Minimum vaccine requirement", "resource"), ("vaccine_targeting", "Vaccine allocation", "targeting"))),
        (f"{prefix}_buffer_third_final.png", (("buffer_third_final", f"Post-transition {outcome}", "burden"),)),
        (f"{prefix}_buffer_and_targeting.png", (("buffer_total", "Transitional NPI intensity", "resource"), ("buffer_targeting", "Transitional-NPI allocation", "targeting"))),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--preference-only", action="store_true", help="Redraw only the three figures containing contact preference.")
    selection.add_argument("--transition-only", action="store_true", help="Redraw only the refined transitional final-size and intensity/allocation figures.")
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    if not PLOT_ROOT.resolve().is_relative_to((ROOT / "figures").resolve()):
        raise ValueError("figure output path escapes the repository")
    rows, metadata = _checked_inputs()
    panels = _panels(rows, metadata)
    norms = {"burden": Normalize(0, 100), "resource": Normalize(0, 100), "targeting": Normalize(-15, 15)}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.labelsize": 6})
    PLOT_ROOT.mkdir(parents=True, exist_ok=True)
    figures = _figure_specs("screening_v6_cumulative")
    for filename, specs in figures:
        if args.transition_only and not any(key.startswith("buffer_") for key, _, _ in specs):
            continue
        if args.preference_only and not any(kind == "targeting" for _, _, kind in specs):
            continue
        path = _save(panels, filename, specs, norms, args.dpi)
        print(path.relative_to(ROOT).as_posix(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
