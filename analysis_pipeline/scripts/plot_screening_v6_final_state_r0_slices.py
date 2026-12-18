"""Plot v6 post-transition slices and terminal susceptible profiles at R0=4."""

import hashlib
import io
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
from PIL import Image

from analysis_pipeline.scripts import plot_screening_v6_cumulative_panels as heatmap
from experiments.screening_transition_examples.run import owned, record, write_json


FIGURE = owned(heatmap.PLOT_ROOT / "screening_v6_cumulative_final_state_r0_slices.png")
PREVIOUS_RECEIPT = owned("analysis_pipeline/logs/vaccination_transition_panels/screening_v6_cumulative_final_state_r0_slices.json")
RECEIPT = owned(PREVIOUS_RECEIPT.with_name("screening_v6_cumulative_final_state_r0_slices_susceptible_r0_4.json"))
POST_TRANSITION_FIELD = "buffer_third_cumulative_infections_normalized"
R0_VALUES = (2, 4, 6, 8, 10)
PROFILE_R0 = 4
CURVE_STYLES = (
    ("#0072B2", "-"),
    ("#00836F", (0, (5, 2.3))),
    ("#B95819", (0, (5, 2, 1, 2))),
    ("#9A4776", (0, (1, 1.7))),
    ("#45416F", (0, (8, 2, 2, 2))),
)
DPI = 720
PROFILE_PHASES = (("first_opt", "first"), ("buffer_screening", "second_under_buffer"))
THRESHOLD_STYLES = (
    ("initial_withdrawal", "o", r"$R_{\mathrm{eff}}^{\mathrm{post}}=1$"),
    ("initial_onset", "s", r"$R_0^{\mathrm{on}}=1$"),
)
Y_LABELS = {
    "cumulative_infections": "Cumulative infections (%)",
    "deaths": "Cumulative deaths\n(per 100,000 population)",
    "yll": "Cumulative YLL\n(per 100,000 population)",
}


def crossings_at_one(intensity, reproduction):
    if not np.isfinite(reproduction).all():
        raise ValueError("invalid reproduction numbers on the slice grid")
    deviation = reproduction - 1
    indices = np.flatnonzero(deviation[:-1] * deviation[1:] < 0)
    offsets = -deviation[indices] / (deviation[indices + 1] - deviation[indices])
    between = intensity[indices] + offsets * (intensity[indices + 1] - intensity[indices])
    return np.sort(np.concatenate((intensity[deviation == 0], between)))


def susceptible_profiles(selected, metadata):
    path = heatmap.RESULT_ROOT / "age_distributions.csv.gz"
    source = record(path)
    accepted_sha = metadata["artifacts"]["age_distributions"]["sha256"]
    if source["sha256"] != accepted_sha:
        raise ValueError("age-distribution file differs from the validated result")
    _, _, _, population, ages = heatmap._contact_intensity()
    age_count = len(ages)
    total_indices = selected["total_index"].to_numpy(dtype=int)
    r0_index, = selected["r0_index"].unique()
    chosen_phases = pd.MultiIndex.from_tuples(PROFILE_PHASES, names=["pathway", "phase"])
    columns = ["objective", "r0_index", "total_index", "pathway", "phase", "age_index", "age_group", "cumulative_infection_fraction"]
    matched = []
    for chunk in pd.read_csv(path, usecols=columns, chunksize=200_000):
        matched.append(chunk.loc[chunk["objective"].eq(heatmap.OBJECTIVE)
                                 & chunk["r0_index"].eq(r0_index)
                                 & chunk["total_index"].isin(total_indices)])
    table = pd.concat(matched, ignore_index=True).set_index(["pathway", "phase", "total_index", "age_index"])
    table = table.loc[table.index.droplevel(["total_index", "age_index"]).isin(chosen_phases)]
    expected = pd.MultiIndex.from_tuples(
        [(pathway, phase, total, age) for pathway, phase in PROFILE_PHASES for total in total_indices for age in range(age_count)],
        names=table.index.names,
    )
    if not table.index.is_unique or len(table) != len(expected) or not expected.isin(table.index).all():
        raise ValueError("the two terminal states must cover every selected intensity and age")
    table = table.reindex(expected)
    if not np.array_equal(table["age_group"].to_numpy(), np.tile(ages, len(PROFILE_PHASES) * len(total_indices))):
        raise ValueError("endpoint age labels differ from the contact-input ordering")
    cumulative = table["cumulative_infection_fraction"].to_numpy().reshape(2, len(total_indices), age_count)

    revision = metadata["transition_refinement"]
    artifacts = {item["path"]: item for item in revision["artifacts"]}
    refined = []
    for i, row in enumerate(selected.itertuples(index=False)):
        if row.buffer_method != "threshold_ray_multistart_refinement":
            continue
        cell_path = owned(heatmap.ROOT / revision["revision_path"] / "cells" / f"r{r0_index:03d}_i{row.total_index:03d}.json")
        cell_record = record(cell_path)
        if cell_record != artifacts[cell_record["path"]]:
            raise ValueError(f"validated transition checkpoint changed: {cell_path}")
        cell = json.loads(cell_path.read_text(encoding="utf-8"))
        if not np.allclose(cell["first_by_age"], cumulative[0, i], rtol=0, atol=1e-10):
            raise ValueError(f"transition refinement changed the initial endpoint: {cell_path}")
        cumulative[1, i] = cell["second_by_age"]
        refined.append(cell_record)

    np.testing.assert_allclose(
        cumulative @ population,
        selected[["first_opt_first_cumulative_infections_normalized", "buffer_second_cumulative_infections_normalized"]].to_numpy().T,
        rtol=0, atol=1e-10,
    )
    if not np.isfinite(cumulative).all() or np.any(cumulative < 0) or np.any(cumulative > 1) or np.any(cumulative[1] < cumulative[0] - 1e-10):
        raise ValueError("invalid phase-end cumulative proportions by age")
    return 100 * (1 - cumulative), ages, source, refined


def slice_data():
    rows, metadata = heatmap._checked_inputs()
    r0 = heatmap._grid(rows, "r0")[0]
    screening = 100 * heatmap._grid(rows, "target_screening_total")[:, 0]
    indices = np.searchsorted(r0, R0_VALUES)
    if not np.allclose(r0[indices], R0_VALUES, rtol=0, atol=1e-10):
        raise ValueError("requested R0 slices must lie on the accepted heatmap grid")
    burden = heatmap._grid(rows, POST_TRANSITION_FIELD, 100)[:, indices]
    if not np.isfinite(burden).all() or np.any((burden < 0) | (burden > 100)):
        raise ValueError("post-transition slices must contain valid cumulative-infection percentages")
    first_allocation = rows[[f"first_opt_screening_{band}" for band in heatmap.SCREENING_BANDS]].to_numpy(dtype=float)
    threshold_grids = (heatmap._grid(rows, "vaccination_rt_before"), heatmap._screened_onset_r0(rows, first_allocation))
    thresholds = {
        name: [crossings_at_one(screening, series) for series in grid[:, indices].T]
        for (name, _, _), grid in zip(THRESHOLD_STYLES, threshold_grids, strict=True)
    }
    profile_index = R0_VALUES.index(PROFILE_R0)
    lower, = thresholds["initial_withdrawal"][profile_index]
    upper, = thresholds["initial_onset"][profile_index]
    within = (screening >= lower) & (screening <= upper)
    if np.count_nonzero(within) < 2:
        raise ValueError("R0=4 thresholds must enclose a range of saved screening intensities")
    selected = rows.loc[rows["r0_index"].eq(indices[profile_index]) & rows["total_index"].isin(np.flatnonzero(within))]
    profiles, ages, age_source, refined = susceptible_profiles(selected, metadata)
    return screening, burden, thresholds, screening[within], profiles, ages, age_source, refined, metadata["transition_refinement"]["summary_sha256"]


def plot_burden(axis, screening, burden, thresholds, objective, intervention):
    curves, marker_values = [], {}
    for i, (r0, outcome, (color, linestyle)) in enumerate(zip(R0_VALUES, burden.T, CURVE_STYLES, strict=True)):
        curve, = axis.plot(screening, outcome, color=color, linestyle=linestyle, linewidth=1.18, label=str(r0))
        curves.append(curve)
        marker_values[str(r0)] = {}
        for name, marker, _ in THRESHOLD_STYLES:
            intensity = thresholds[name][i]
            value = np.interp(intensity, screening, outcome)
            axis.plot(intensity, value, marker=marker, linestyle="none", markersize=3.5, markerfacecolor="white",
                      markeredgecolor=color, markeredgewidth=.9, zorder=5, clip_on=False)
            marker_values[str(r0)][name] = [{"intensity": float(x), "burden": float(y)} for x, y in zip(intensity, value, strict=True)]
    if objective == "cumulative_infections":
        ticks = (0, 25, 50, 75, 100)
    else:
        ticks = MaxNLocator(nbins=5, steps=[1, 2, 2.5, 3, 5, 10]).tick_values(0, float(burden.max()))
        axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    axis.set(title="Post-transition", xlabel=f"Initial {intervention} intensity (%)", ylabel=Y_LABELS[objective],
             xlim=(-1, 101), ylim=(0, ticks[-1]), xticks=(0, 25, 50, 75, 100), yticks=ticks)
    return curves, marker_values


def draw(size, screening, burden, thresholds, profile_intensity, profiles, ages, *, objective="cumulative_infections", intervention="screening", layout_scale=1.0):
    image = io.BytesIO()
    render_dpi = DPI * layout_scale
    burden_left, burden_right = {
        "cumulative_infections": (.057, .284), "deaths": (.086, .296), "yll": (.093, .296),
    }[objective]
    legend_left = burden_right + .014
    colorbar_shift = .01 if profile_intensity[-1] >= 100 else 0
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": .65, "savefig.bbox": None}):
        figure = plt.figure(figsize=tuple(np.nextafter(pixels / render_dpi, np.inf) for pixels in size))
        bottom, height = .215, .687
        axes = [figure.add_axes((burden_left, bottom, burden_right - burden_left, height))]
        axes.append(figure.add_axes((.448, bottom, .227, height)))
        axes.append(figure.add_axes((.707, bottom, .227 - colorbar_shift, height)))
        try:
            curves, markers = plot_burden(axes[0], screening, burden, thresholds, objective, intervention)
            swatches = [
                Line2D([], [], linestyle="none", marker=marker, markersize=3.5, markerfacecolor="white",
                       markeredgecolor="#343842", markeredgewidth=.9, label=label)
                for _, marker, label in THRESHOLD_STYLES
            ]
            figure.legend(handles=curves, title=r"$R_0$", loc="center left", bbox_to_anchor=(legend_left, .651),
                          alignment="left", frameon=False, borderaxespad=0, handlelength=2.35,
                          handletextpad=.55, labelspacing=.46, fontsize=7)
            figure.legend(handles=swatches, loc="center left", bbox_to_anchor=(legend_left, .325), borderaxespad=0,
                          frameon=False, handlelength=1.65, handletextpad=.48, labelspacing=.82, fontsize=6.9)

            palette = plt.cm.viridis_r
            intensity_low, intensity_high = profile_intensity[[0, -1]]
            single_intensity = len(profile_intensity) == 1
            norm = Normalize(intensity_low - .5, intensity_high + .5) if single_intensity else Normalize(intensity_low, intensity_high)
            colors = palette(norm(profile_intensity))
            age_x = np.arange(len(ages))
            lower = max(0, 10 * np.floor(profiles.min() / 10))
            display_ages = [age.removesuffix("-100") + "+" if age.endswith("-100") else age.replace("-", "–") for age in ages]
            titles = (f"After initial {intervention}", f"After transitional {intervention}")
            for axis, values, title in zip(axes[1:], profiles, titles, strict=True):
                for profile, color in zip(values, colors, strict=True):
                    axis.plot(age_x, profile, color=color, linewidth=.78, alpha=.88)
                axis.set(title=title, xlabel="Age group (years)", xlim=(-.2, age_x[-1] + .2), ylim=(lower, 100))
                axis.set_xticks(age_x, display_ages, rotation=32, ha="right", rotation_mode="anchor", fontsize=6.6)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
            axes[1].set_ylabel("Susceptible (%)")
            axes[2].tick_params(labelleft=False)

            bar = figure.add_axes((.945 - colorbar_shift, bottom, .012, height))
            colorbar = figure.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=palette), cax=bar, orientation="vertical")
            interior = np.arange(10 * np.ceil(intensity_low / 10), intensity_high, 10)
            interior = interior[(interior > intensity_low + 3) & (interior < intensity_high - 3)]
            ticks = np.unique(np.r_[intensity_low, interior, intensity_high])
            colorbar.set_ticks(ticks, labels=[f"{tick:.0f}" for tick in ticks])
            colorbar.set_label(f"Initial {intervention} intensity (%)", fontsize=7, labelpad=3)
            colorbar.ax.set_title(r"$R_0=4$", fontsize=7, pad=4, ha="left", x=-.35)
            colorbar.ax.tick_params(labelsize=6.6, length=2, width=.6, pad=2)

            for axis in axes:
                axis.xaxis.set_label_coords(.5, -.208)
                axis.spines[["top", "right"]].set_visible(False)
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#DFE5EA", linewidth=.55)
                axis.tick_params(length=2.4, width=.65, pad=2.6)
            burden_name = Y_LABELS[objective].split(" (")[0].split("\n")[0].lower()
            description = f"Post-transition {burden_name} and R0=4 susceptible fractions at the ends of initial and transitional {intervention}."
            png_options = {"pil_kwargs": {"dpi": (DPI, DPI)}} if layout_scale != 1 else {}
            figure.savefig(image, format="png", dpi=render_dpi, facecolor="white",
                           metadata={"Description": description}, **png_options)
        finally:
            plt.close(figure)
    image.seek(0)
    with Image.open(image) as png:
        if png.size != size or not np.allclose(png.info["dpi"], DPI, rtol=0, atol=.013):
            raise ValueError(f"redrawn figure has canvas {png.size} at {png.info['dpi']} DPI, expected {size} at {DPI} DPI")
        png.verify()
    return image.getvalue(), markers


def render():
    previous = json.loads(PREVIOUS_RECEIPT.read_text(encoding="utf-8"))
    size = tuple(previous["pixels"])
    screening, burden, thresholds, profile_intensity, profiles, ages, age_source, refined, refinement_sha = slice_data()
    image, markers = draw(size, screening, burden, thresholds, profile_intensity, profiles, ages)
    old = record(FIGURE)
    new = {**old, "bytes": len(image), "sha256": hashlib.sha256(image).hexdigest()}
    receipt = {
        "status": "complete", "figure": new, "plotter": record(__file__), "pixels": list(size), "dpi": DPI,
        "previous_layout_receipt": record(PREVIOUS_RECEIPT), "r0": list(R0_VALUES), "post_transition_field": POST_TRANSITION_FIELD,
        "threshold_markers": markers, "profile_r0": PROFILE_R0, "profile_intensity_percent": profile_intensity.tolist(),
        "age_labels": list(ages), "profile_phases": [list(phase) for phase in PROFILE_PHASES],
        "susceptible_percent": profiles.tolist(), "age_source": age_source, "refined_age_sources": refined,
        "transition_refinement_summary_sha256": refinement_sha, "base_summary": record(heatmap.RESULT_ROOT / "summary.csv.gz"),
    }
    accepted = json.loads(RECEIPT.read_text(encoding="utf-8")) if RECEIPT.exists() else None
    if accepted and {**accepted, "figure": new, "plotter": receipt["plotter"]} != receipt:
        raise FileExistsError(f"existing susceptible-profile inputs differ from the accepted receipt: {RECEIPT}")
    if old != new:
        if old != (accepted or previous)["figure"]:
            raise FileExistsError(f"existing slice figure differs from the accepted layout: {FIGURE}")
        pending = owned(FIGURE.with_suffix(".png.tmp"))
        with pending.open("xb") as stream:
            stream.write(image)
        pending.replace(owned(FIGURE))
    if accepted is None:
        write_json(RECEIPT, receipt)
    elif accepted != receipt:
        pending_receipt = owned(RECEIPT.with_suffix(".json.tmp"))
        write_json(pending_receipt, receipt)
        pending_receipt.replace(owned(RECEIPT))
    return FIGURE


if __name__ == "__main__":
    print(render().as_posix())
