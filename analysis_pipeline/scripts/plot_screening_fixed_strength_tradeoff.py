"""Plot the two-stage screening trade-off at one exact screening strength."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np

from analysis_pipeline.scripts.tradeoff_colors import mark_reproduction_threshold, reproduction_color_scale
from experiments.screening_boundary_grid.fixed_strength_tradeoff import OBJECTIVES, R0_VALUES, output_directory
from experiments.screening_boundary_grid.full_space import read_json, record

ROOT = Path(__file__).resolve().parents[2]


def load_points(r0: float = 5.0, objective: str = "cumulative_infections"):
    data = output_directory(r0, objective)
    receipt = read_json(data / "validation.json")
    path = data / "points.npz"
    if (receipt["status"], receipt["error_count"], receipt["r0"], receipt["objective"]) != ("valid", 0, r0, objective):
        raise ValueError(f"expected an accepted zero-error v6 R0={r0:g} trade-off experiment for {objective}")
    if receipt["points"] != record(path):
        raise ValueError("trade-off points differ from the accepted experiment")

    with np.load(path, allow_pickle=False) as archive:
        rates = archive["screening_rates"]
        susceptible = archive["susceptible_on_by_age"]
        j_on, j_post, reff = (archive[name] for name in ("j_on", "j_post", "reff_post"))
        point_type = archive["point_type"]

    count = receipt["point_count"]
    weights = np.asarray(receipt["screening_resource_weights"], dtype=float)
    total = receipt["screening_total"]
    if rates.shape != (count, 4) or susceptible.shape != (count, 8) or count <= 2:
        raise ValueError("trade-off allocation or susceptibility array has an incorrect shape")
    if any(array.shape != (count,) for array in (j_on, j_post, reff, point_type)):
        raise ValueError("trade-off outcomes or point labels do not match the allocation count")
    if any(not np.isfinite(array).all() for array in (rates, susceptible, j_on, j_post, reff)):
        raise ValueError("trade-off points contain non-finite values")
    if np.any((rates < 0) | (rates > 1)) or np.any((susceptible < 0) | (susceptible > 1)):
        raise ValueError("trade-off allocations or susceptibility fractions are outside [0, 1]")
    if np.any(j_on < 0) or np.any(j_post + 1e-10 < j_on) or np.any(j_post > 1) or np.any(reff < 0):
        raise ValueError("trade-off burdens or reproduction numbers are invalid")
    if (weights.shape != (4,) or np.any(weights <= 0) or not np.isclose(weights.sum(), 1, rtol=0, atol=1e-10)
            or not np.isfinite(total) or not 0 <= total <= 1
            or not np.allclose(rates @ weights, total, rtol=0, atol=1e-10)):
        raise ValueError("trade-off allocations do not have the same weighted screening strength")

    markers = tuple(np.flatnonzero(point_type == label) for label in ("on_opt", "post_opt"))
    if any(len(index) != 1 for index in markers):
        raise ValueError("expected one on-intervention and one post-withdrawal optimum")
    return receipt, j_on, j_post, reff, tuple(int(index[0]) for index in markers)


def render(dpi: int | None = None, *, r0: float = 5.0, objective: str = "cumulative_infections", preview: bool = False, compact: bool = False) -> Path:
    if dpi is not None and dpi < 72:
        raise ValueError("dpi must be at least 72")
    original_case = (r0, objective) == (5.0, "cumulative_infections")
    receipt, j_on, j_post, reff, markers = load_points(r0, objective)
    cache = ROOT / "analysis_pipeline/logs/matplotlib"
    if cache.resolve() != cache:
        raise ValueError("cache must remain in its repository directory")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patheffects import withStroke
    from matplotlib.ticker import MaxNLocator

    from analysis_pipeline.scripts.plot_npi_off_screening_v6_c import FIGURE_ROOT, SIZE, _save
    from analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact import DEFAULT_DPI, FINAL_STATES_SIZE, FIGURE_ROOT as FRAMEWORK_ROOT
    from analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact import SIZE as CONTACT_PREFERENCE_SIZE

    deaths = objective == "deaths"
    if dpi is None:
        dpi = DEFAULT_DPI if compact else 720
    render_dpi = None
    if compact and not deaths:
        # Scale the full layout to the stacked reference height at the requested print DPI.
        reference_height = CONTACT_PREFERENCE_SIZE[1] + FINAL_STATES_SIZE[1]
        render_dpi = round(dpi * reference_height / FINAL_STATES_SIZE[1])
    objective_suffix = "d" if deaths else "c"
    size_suffix = "_compact" if compact else ""
    filename = f"npi_off_screening_v6_{objective_suffix}_r0_{r0:g}_fixed_strength_tradeoff{size_suffix}.png"
    output_directory_path = FRAMEWORK_ROOT if compact and not deaths else FIGURE_ROOT.with_name(f"npi_off_screening_v6_{objective_suffix}")
    if preview:
        output_directory_path = ROOT / "figures" / "tmp"
    output = output_directory_path / filename
    if output.resolve() != output or not output.is_relative_to(ROOT / "figures"):
        raise ValueError("figure must remain in its repository directory")
    on_index, post_index = markers
    scale = 100_000 if deaths else 100
    x = scale * j_on
    y = scale * (j_post - j_on)
    final = scale * j_post
    sampled = np.ones(len(x), dtype=bool)
    sampled[list(markers)] = False
    cmap, norm = reproduction_color_scale(reff)
    if original_case:
        x_limits = (5 * np.floor((x.min() - 2) / 5), 5 * np.ceil((x.max() + 3) / 5))
        y_limits = (min(-3.5, y.min() - 2), 5 * np.ceil((y.max() + 3) / 5))
    else:
        x_span = max(float(np.ptp(x)), .05 * abs(float(x.max())), 1e-6)
        y_span = max(float(y.max()), 1e-6)
        x_limits = (float(x.min()) - .075 * x_span, float(x.max()) + .08 * x_span)
        y_limits = (min(0., float(y.min())) - .065 * y_span, float(y.max()) + .09 * y_span)
    burden = "deaths" if deaths else "infections"
    x_unit = "per 100,000" if deaths else "%"
    y_unit = "per 100,000" if deaths else "pp"
    style_scale = .74 if compact else 1.
    point_scale = .6 if compact else 1.

    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 6.5 * style_scale, "axes.labelsize": 7 * style_scale,
        "axes.linewidth": .65, "xtick.major.size": 2.5 * style_scale, "ytick.major.size": 2.5 * style_scale,
    }):
        fig, ax = plt.subplots(figsize=FINAL_STATES_SIZE if compact else SIZE)
        if compact:
            fig.subplots_adjust(left=.148 if deaths else .131, right=.818, bottom=.144, top=.912)
        else:
            fig.subplots_adjust(left=.102 if deaths else .088, right=.863, bottom=.118, top=.932)
        ax.set(
            xlabel=rf"$J_{{\mathrm{{on}}}}$ ({x_unit})",
            ylabel=rf"$J_{{\mathrm{{post}}}}-J_{{\mathrm{{on}}}}$ ({y_unit})",
            xlim=x_limits, ylim=y_limits,
        )
        strength = 100 * receipt["screening_total"]
        ax.set_title(rf"$(R_0={receipt['r0']:g},\ U={strength:.2f}\%)$", loc="center",
                     pad=5 * style_scale, fontsize=7.5 * style_scale)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(pad=2 * style_scale)
        ax.xaxis.labelpad = 2 * style_scale
        ax.yaxis.labelpad = 3 * style_scale
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4 if compact else 6))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        if compact or not original_case:
            for axis, limits in ((ax.xaxis, x_limits), (ax.yaxis, y_limits)):
                ticks = axis.get_major_locator().tick_values(*limits)
                axis.set_ticks(ticks[(ticks >= max(0., limits[0])) & (ticks <= limits[1])])

        axis_width = x_limits[1] - x_limits[0]
        contour_units = r"\ \mathrm{per}\ 100{,}000" if deaths else r"\%"
        compact_unit = ""
        if compact and deaths:
            contour_units = ""
            compact_unit = "\nper 100,000"
        contour_label_inset = .14 if compact or deaths else .115
        contour_label_size = 4.5 if deaths else 5.5
        if compact:
            contour_label_size = 4.0 if deaths else 4.2
        for index in markers:
            level = final[index]
            left = max(x_limits[0], level - y_limits[1])
            right = min(x_limits[1], level - y_limits[0])
            ax.plot([left, right], [level - left, level - right],
                    color="#BBC2CC", lw=.6, ls=(0, (4, 3)), zorder=1)
            inset = .21 if compact and index == on_index else contour_label_inset
            label_offset = min(inset * axis_width, (right - left) / 2)
            label_x = right - label_offset if index == on_index else left + label_offset
            ax.text(label_x, level - label_x, rf"$J_{{\mathrm{{post}}}}={level:.1f}{contour_units}$" + compact_unit,
                    rotation=-45, transform_rotates_text=True, rotation_mode="anchor",
                    color="#596372", fontsize=contour_label_size, ha="center", va="center",
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": .3}, zorder=2)

        color = ax.scatter(x[sampled], y[sampled], c=reff[sampled], cmap=cmap, norm=norm,
                           s=2.2 * point_scale**2, alpha=.82, linewidths=0, rasterized=True, zorder=3)
        panel = ax.get_position()
        cbar = fig.colorbar(color, cax=fig.add_axes((.855 if compact else .890, panel.y0, .021, panel.height)), spacing="proportional")
        colorbar_label = r"$R_{\mathrm{eff}}^{\mathrm{post}}$" if compact else r"$(R_{\mathrm{eff}}^{\mathrm{post}})$"
        cbar.set_label(colorbar_label, fontsize=6.5 * style_scale, labelpad=2 * style_scale)
        cbar.ax.tick_params(pad=1.5 * style_scale, labelsize=5.8 * style_scale)
        cbar.outline.set_linewidth(.5)
        mark_reproduction_threshold(cbar)

        ax.annotate("", (x[post_index], y[post_index]), (x[on_index], y[on_index]),
                    arrowprops={"arrowstyle": "-|>", "color": "#273746", "lw": .85 * style_scale,
                                "shrinkA": 4.5 * style_scale, "shrinkB": 5 * style_scale},
                    zorder=4)
        for index, symbol, shape in zip(markers, ("on", "post"), ("o", "D"), strict=True):
            ax.scatter(x[index], y[index], s=35 * style_scale**2, marker=shape, facecolor="white",
                       edgecolor="white", linewidth=1.4 * style_scale, zorder=5)
            ax.scatter(x[index], y[index], s=30 * style_scale**2, marker=shape, c=[reff[index]], cmap=cmap,
                       norm=norm, edgecolor="#192938", linewidth=.85 * style_scale, zorder=6)
            label_left = compact and index == post_index
            # The R0=8 deaths contour leaves less room beside the diamond.
            near_contour = label_left and deaths and r0 == 8
            left_gap = 22 if near_contour else 6.5
            label_size = 7 if near_contour else 8
            label_offset = (-left_gap * style_scale, 0) if label_left else (4.5 * style_scale, 4 * style_scale)
            ax.annotate(rf"$\boldsymbol{{\theta}}_{{\mathrm{{{symbol}}}}}^{{*}}$", (x[index], y[index]),
                        xytext=label_offset, textcoords="offset points",
                        ha="right" if label_left else "left", va="center" if label_left else "baseline",
                        color="#192938", fontsize=label_size * style_scale,
                        path_effects=[withStroke(linewidth=1.25, foreground="white")], zorder=7)

        source = f"v6 fixed-strength {burden} trade-off at R0={r0:g}, U={strength:.12g}%. Accepted points SHA-256: {receipt['points']['sha256']}"
        if preview:
            fig.savefig(output, dpi=render_dpi or dpi, facecolor="white", metadata={"Description": source},
                        pil_kwargs={"dpi": (dpi, dpi)} if render_dpi is not None else None)
            plt.close(fig)
            return output
        return _save(fig, output, source, dpi, render_dpi=render_dpi)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, help="defaults to 300 for compact figures and 720 otherwise")
    parser.add_argument("--r0", type=float, choices=R0_VALUES, default=5.0)
    parser.add_argument("--objective", choices=OBJECTIVES, default="cumulative_infections")
    parser.add_argument("--preview", action="store_true", help="write to figures/tmp")
    parser.add_argument("--compact", action="store_true", help="use the compact canvas, scaled to the stacked reference height for cumulative infections")
    args = parser.parse_args()
    print(render(args.dpi, r0=args.r0, objective=args.objective, preview=args.preview, compact=args.compact))


if __name__ == "__main__":
    main()
