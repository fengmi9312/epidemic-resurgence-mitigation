"""Plot the accepted two-age-group screening landscapes across couplings."""

import argparse
import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from experiments.screening_transition_examples.run import owned, record, write_json
from experiments.two_group_screening_coupling.model import AGE_PARTITIONS, COUPLINGS, DEFAULT_R0, SUPPORTED_R0, coupling_variant, run_version


GRID_SIZE = 101
DPI = 300
VERTICAL_TRIM_PIXELS = 60
CURATED_COUPLINGS = (1.0, 0.5, 0.2, 0.1, 0.0)
OBJECTIVES = {
    "cumulative_infections": ("final_infections", 100.0, "Final cumulative infections (% of population)"),
    "deaths": ("final_deaths", 100_000.0, "Final cumulative deaths (per 100,000 population)"),
}


def accepted_landscapes(output, age_groups, axes, target_r0, couplings=COUPLINGS):
    gate_path = owned(output / "validation.json")
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    sources = {name: record(output / name) for name in ("landscape.csv.gz", "metadata.json")}
    if (
        (gate["status"], gate["error_count"], gate["rows"], gate["grid_points_per_axis"])
        != ("valid", 0, len(couplings) * GRID_SIZE**2, GRID_SIZE)
        or (gate["couplings"], gate["target_r0"], gate["age_groups"])
        != (list(couplings), target_r0, list(age_groups))
        or gate["files"] != sources
    ):
        raise ValueError("the accepted coupling data and its exact validation are required")

    outcome_fields = [entry[0] for entry in OBJECTIVES.values()]
    fields = ["coupling", *axes, "post_withdrawal_reff", *outcome_fields]
    table = pd.read_csv(owned(output / "landscape.csv.gz"), usecols=fields, float_precision="round_trip")
    if (
        len(table) != gate["rows"] or not np.isfinite(table.to_numpy()).all()
        or set(table["coupling"].unique()) != set(couplings)
        or (table["post_withdrawal_reff"] < 0.0).any()
        or ((table[outcome_fields] < 0.0) | (table[outcome_fields] > 1.0)).any().any()
    ):
        raise ValueError("the landscape table has invalid values or coupling coordinates")
    minima = {(entry["coupling"], entry["objective"]): entry for entry in gate["minima"]}
    expected = {(coupling, objective) for coupling in couplings for objective in OBJECTIVES}
    if len(gate["minima"]) != len(expected) or set(minima) != expected:
        raise ValueError("the validated grid minima do not cover each coupling and objective")

    coordinates = np.linspace(0.0, 1.0, GRID_SIZE)
    expected_xy = np.column_stack((np.tile(coordinates, GRID_SIZE), np.repeat(coordinates, GRID_SIZE)))
    cases = []
    for coupling in couplings:
        points = table.loc[table["coupling"] == coupling].sort_values(list(axes[::-1]))
        if len(points) != GRID_SIZE**2 or not np.allclose(points[list(axes)], expected_xy, rtol=0, atol=1e-13):
            raise ValueError(f"coupling {coupling:g} does not contain one result per screening grid point")
        for objective, (field, _, _) in OBJECTIVES.items():
            owner = minima[coupling, objective]
            matching = points.loc[
                np.isclose(points[axes[0]], owner[axes[0]], rtol=0, atol=1e-13)
                & np.isclose(points[axes[1]], owner[axes[1]], rtol=0, atol=1e-13),
                field,
            ]
            if (
                len(matching) != 1
                or not np.isclose(float(matching.iloc[0]), owner["value"], rtol=0, atol=1e-13)
                or not np.isclose(points[field].min(), owner["value"], rtol=0, atol=1e-13)
            ):
                raise ValueError(f"the saved marker is not a grid minimum for {coupling:g}, {objective}")
        cases.append({field: points[field].to_numpy().reshape(GRID_SIZE, GRID_SIZE)
                      for field in ("post_withdrawal_reff", *outcome_fields)})
    return [record(gate_path), *sources.values()], cases, minima


def draw_panel(axis, screening, values, norm, case, best, axes, *, contour_width=.94, outline_width=1.85):
    from matplotlib import patheffects

    raster = axis.pcolormesh(screening, screening, values, shading="nearest", cmap="magma", norm=norm)
    reff = case["post_withdrawal_reff"]
    has_threshold = False
    if float(reff.min()) < 1.0 < float(reff.max()):
        contour = axis.contour(screening, screening, reff, levels=[1.0], colors="#F6F9FD",
                               linestyles="--", linewidths=contour_width)
        contour.set_path_effects([patheffects.Stroke(linewidth=outline_width, foreground="#27303B"), patheffects.Normal()])
        has_threshold = any(len(segment) > 1 for segment in contour.allsegs[0])
    axis.plot(100 * best[axes[0]], 100 * best[axes[1]], marker="D", linestyle="none", markersize=4.8,
              color="#FAFCFF", markeredgecolor="#172631", markeredgewidth=.75, clip_on=False, zorder=5)
    axis.set(xlim=(0, 100), ylim=(0, 100), xticks=(0, 25, 50, 75, 100), yticks=(0, 25, 50, 75, 100),
             aspect="equal")
    return raster, has_threshold


def add_colorbar(figure, raster, color_axis, label):
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    colorbar = figure.colorbar(raster, cax=color_axis)
    colorbar.set_label(label, labelpad=7)
    colorbar.locator = MaxNLocator(nbins=5)
    colorbar.formatter = StrMethodFormatter("{x:,.0f}")
    colorbar.update_ticks()
    colorbar.ax.tick_params(length=2.5, width=.6, pad=2.8)


def add_legend(figure, anchor, *, contour_width=1.2):
    from matplotlib.lines import Line2D

    handles = [
        Line2D([], [], color="#38424D", linestyle="--", linewidth=contour_width, label=r"$R_{\mathrm{eff}}^{\mathrm{post}}=1$"),
        Line2D([], [], marker="D", linestyle="none", markersize=5, markerfacecolor="#FFFFFF",
               markeredgecolor="#172631", markeredgewidth=.8, label="Best grid point"),
    ]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=anchor,
                  ncol=2, frameon=False, columnspacing=1.55, handlelength=2.3)


def draw(objective, cases, minima, age_groups, axes, target_r0, couplings=COUPLINGS, *, tight_vertical=False):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.transforms import Bbox

    field, scale, label = OBJECTIVES[objective]
    values = scale * np.stack([case[field] for case in cases])
    norm = Normalize(vmin=float(values.min()), vmax=float(values.max()))
    screening = np.linspace(0.0, 100.0, GRID_SIZE)
    image = io.BytesIO()
    contours = []
    count_label = "six" if len(couplings) == 6 else str(len(couplings))
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": .65, "savefig.bbox": None}):
        figure = plt.figure(figsize=(8.8, 6.0))
        grid = figure.add_gridspec(2, 4, width_ratios=(1, 1, 1, .055),
                                  left=.082, right=.91, top=.847, bottom=.128, hspace=.29, wspace=.19)
        color_axis = figure.add_subplot(grid[:, 3])
        try:
            for index, (coupling, case) in enumerate(zip(couplings, cases, strict=True)):
                row, col = divmod(index, 3)
                axis = figure.add_subplot(grid[row, col])
                raster, has_threshold = draw_panel(axis, screening, values[index], norm, case, minima[coupling, objective], axes)
                if has_threshold:
                    contours.append(coupling)
                axis.set_title(rf"$\kappa={coupling:g}$")
                axis.tick_params(length=2.7, width=.65, pad=2.6, labelleft=col == 0, labelbottom=row == 1)
            add_colorbar(figure, raster, color_axis, label)
            add_legend(figure, (.472, .976))
            figure.supxlabel(f"Screening intensity, ages {age_groups[0]} (%)", x=.471, y=.044, fontsize=10)
            figure.supylabel(f"Screening intensity, ages {age_groups[1]} (%)", x=.026, y=.487, fontsize=10)
            export_bounds = None
            if tight_vertical:
                width, height = figure.get_size_inches()
                trim = VERTICAL_TRIM_PIXELS / DPI
                export_bounds = Bbox.from_extents(0, trim, width, height - trim)
            figure.savefig(image, format="png", dpi=DPI, facecolor="white", bbox_inches=export_bounds, metadata={
                "Description": f"Two U.S. age groups with v6 screening at baseline R0={target_r0:g}. {label} across {count_label} cross-group contact multipliers.",
            })
        finally:
            plt.close(figure)
    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    return image.getvalue(), {"pixels": pixels, "color_limits": [norm.vmin, norm.vmax], "threshold_contour_couplings": contours}


def draw_combined(cases, minima, age_groups, axes, target_r0, couplings):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.transforms import Bbox

    screening = np.linspace(0.0, 100.0, GRID_SIZE)
    image = io.BytesIO()
    rows = {}
    columns = len(couplings)
    compact = columns == 5
    line_scale = .75 if compact else 1.0
    contour_width = .55 * line_scale
    width_scale = columns / len(COUPLINGS)
    center = .5 - (.5 - .492) / width_scale
    count_label = "six" if columns == 6 else str(columns)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": .65, "savefig.bbox": None}):
        figure = plt.figure(figsize=(14 * width_scale, 5.2))
        grid = figure.add_gridspec(2, columns + 1, width_ratios=(1,) * columns + (.065,),
                                  left=.056 / width_scale, right=1 - (1 - .935) / width_scale,
                                  top=.867, bottom=.134, hspace=.20, wspace=.17)
        try:
            for row, (objective, (field, scale, label)) in enumerate(OBJECTIVES.items()):
                values = scale * np.stack([case[field] for case in cases])
                norm = Normalize(vmin=float(values.min()), vmax=float(values.max()))
                contours = []
                for col, (coupling, case) in enumerate(zip(couplings, cases, strict=True)):
                    axis = figure.add_subplot(grid[row, col])
                    raster, has_threshold = draw_panel(
                        axis, screening, values[col], norm, case, minima[coupling, objective], axes,
                        contour_width=contour_width, outline_width=1.05 * line_scale,
                    )
                    if has_threshold:
                        contours.append(coupling)
                    if row == 0:
                        axis.set_title(rf"$\kappa={coupling:g}$")
                    axis.tick_params(length=2.7, width=.65, pad=2.6, labelleft=col == 0, labelbottom=row == 1)
                    if compact and col == 0:
                        axis.set_ylabel(f"Screening intensity\nAges {age_groups[1]} (%)", labelpad=5, fontsize=10)
                color_axis = figure.add_subplot(grid[row, -1])
                add_colorbar(figure, raster, color_axis, label.replace(" (", "\n(", 1))
                color_position = color_axis.get_position()
                panel_position = axis.get_position()
                color_axis.set_position([color_position.x0, panel_position.y0, color_position.width, panel_position.height])
                rows[objective] = {"color_limits": [norm.vmin, norm.vmax], "threshold_contour_couplings": contours}

            add_legend(figure, (center, .99), contour_width=.75 * line_scale)
            figure.supxlabel(f"Screening intensity, ages {age_groups[0]} (%)", x=center, y=.055 if compact else .023, fontsize=10)
            export_bounds = None
            if compact:
                width, height = figure.get_size_inches()
                export_bounds = Bbox.from_extents(0, 50 / DPI, width, height)
            else:
                figure.supylabel(f"Screening intensity, ages {age_groups[1]} (%)", x=.013 / width_scale, y=.5, fontsize=10)
            figure.savefig(image, format="png", dpi=DPI, facecolor="white", bbox_inches=export_bounds, metadata={
                "Description": (
                    f"Two U.S. age groups with v6 screening at baseline R0={target_r0:g}. "
                    f"Rows show final cumulative infections and final cumulative deaths across {count_label} cross-group contact multipliers."
                ),
            })
        finally:
            plt.close(figure)
    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    return image.getvalue(), {"pixels": pixels, "rows": rows, "threshold_line_width_pt": contour_width}


def render(age_cutoff=40, target_r0=DEFAULT_R0, couplings=COUPLINGS, *, tight_vertical=False, combined=False, output_directory=None, receipt_path=None):
    couplings = tuple(couplings)
    partition = AGE_PARTITIONS[age_cutoff]
    axes = tuple(f"u_{group}" for group in partition.columns)
    owner = f"two_group_screening_coupling/{run_version(age_cutoff, target_r0, couplings)}"
    output = owned(f"outputs/{owner}")
    analysis_logs = owned("analysis_pipeline/logs")
    log = owned(analysis_logs / owner)
    figure_owner = owned("figures")
    curated = combined and (age_cutoff, target_r0, couplings) == (30, 4.0, CURATED_COUPLINGS)
    receipt_name = "combined_plot_receipt.json" if combined else "plot_receipt.json"
    if curated:
        receipt_name = "curated_combined_plot_receipt.json"
    if output_directory is not None:
        figures_root = owned(output_directory)
    elif curated:
        figures_root = owned(figure_owner / "plots/two_group_screening_coupling_age30_r0_4")
    else:
        figures_root = owned(figure_owner / "tmp/two_group_screening_coupling")
        if age_cutoff != 40:
            figures_root = owned(figures_root / f"age{age_cutoff}")
        if target_r0 != DEFAULT_R0:
            figures_root = owned(figures_root / f"r0_{target_r0:g}")
        variant = coupling_variant(couplings)
        if variant:
            figures_root = owned(figures_root / variant)
    if not figures_root.is_relative_to(figure_owner):
        raise ValueError("coupling plot output must be inside figures")
    default_log = log if output_directory is None else log / "renders" / figures_root.relative_to(figure_owner)
    receipt_path = owned(receipt_path if receipt_path is not None else default_log / receipt_name)
    if not receipt_path.is_relative_to(analysis_logs):
        raise ValueError("coupling plot receipt must be inside analysis_pipeline/logs")
    sources, cases, minima = accepted_landscapes(output, partition.labels, axes, target_r0, couplings)
    cache = owned(receipt_path.parent / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    if combined:
        rendered = {
            "cumulative_infections_and_deaths": draw_combined(cases, minima, partition.labels, axes, target_r0, couplings),
        }
    else:
        rendered = {
            objective: draw(objective, cases, minima, partition.labels, axes, target_r0, couplings, tight_vertical=tight_vertical)
            for objective in OBJECTIVES
        }
    if any(record(item["path"]) != item for item in sources):
        raise ValueError("accepted landscape inputs changed during plotting")
    figures_root.mkdir(parents=True, exist_ok=True)
    figures = {}
    for objective, (image, plot_metadata) in rendered.items():
        path = owned(figures_root / f"{objective}.png")
        if path.exists():
            if path.read_bytes() != image:
                raise FileExistsError(f"existing coupling figure differs: {path}")
        else:
            with path.open("xb") as stream:
                stream.write(image)
        figures[objective] = {"figure": record(path), **plot_metadata}
    receipt = {
        "status": "complete", "sources": sources, "plotter": record(__file__), "figures": figures,
        "target_r0": target_r0, "couplings": list(couplings), "grid_points_per_axis": GRID_SIZE,
        "minimum_type": "best evaluated grid point",
    }
    if receipt_path.exists():
        previous = json.loads(receipt_path.read_text(encoding="utf-8"))
        # Keep the original plotter hash when the inputs and images match.
        previous["plotter"] = receipt["plotter"]
        if previous != receipt:
            raise FileExistsError(f"existing coupling plot receipt differs: {receipt_path}")
    else:
        write_json(receipt_path, receipt)
    return [data["figure"]["path"] for data in figures.values()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--age-cutoff", type=int, choices=sorted(AGE_PARTITIONS), default=40)
    parser.add_argument("--r0", type=float, choices=SUPPORTED_R0, default=DEFAULT_R0)
    parser.add_argument("--couplings", type=float, nargs="+", default=COUPLINGS, metavar="KAPPA")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--tight-vertical", action="store_true", help="trim the top and bottom export margins")
    layout.add_argument("--combined", action="store_true", help="draw cumulative infections and deaths in one two-row figure")
    parser.add_argument("--output-directory", help="override the figure directory inside figures")
    parser.add_argument("--receipt-path", help="override the receipt path inside analysis_pipeline/logs")
    args = parser.parse_args()
    print("\n".join(render(args.age_cutoff, args.r0, args.couplings, tight_vertical=args.tight_vertical, combined=args.combined,
                           output_directory=args.output_directory, receipt_path=args.receipt_path)))
