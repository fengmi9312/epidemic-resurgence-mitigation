"""Plot the two-stage closure trade-off at the validated fixed closure strength."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image

from experiments.closure_penalty.science import checked, read_json, record
from experiments.second_wave_dynamics.fixed_strength_tradeoff import OBJECTIVES, R0_VALUES, output_directory


ROOT = Path(__file__).resolve().parents[2]
OBJECTIVE_SUFFIX = {"cumulative_infections": "c", "deaths": "d"}
MARKER_LABELS = (r"$\boldsymbol{\theta}_{\mathrm{on}}^{*}$", r"$\boldsymbol{\theta}_{\mathrm{post}}^{*}$")
MARKER_COLOR = "#192938"
DPI = 720


def load_points(r0, objective):
    directory = output_directory(r0, objective)
    receipt = read_json(directory / "validation.json")
    path = checked(directory / "points.npz")
    if (receipt["status"], receipt["error_count"], receipt["r0"], receipt["objective"]) != ("valid", 0, r0, objective):
        raise ValueError(f"expected a zero-error fixed-strength closure experiment for {objective} at R0={r0:g}")
    if receipt["points"] != record(path):
        raise ValueError("closure trade-off points differ from the accepted experiment")
    with np.load(path, allow_pickle=False) as archive:
        closure = archive["closure_rates"]
        susceptible = archive["susceptible_on_by_age"]
        j_on, j_post, reff = (archive[key] for key in ("j_on", "j_post", "reff_post"))
        point_type = archive["point_type"]

    count = receipt["point_count"]
    weights = np.asarray(receipt["closure_resource_weights"], dtype=float)
    total = float(receipt["closure_total"])
    if closure.shape != (count, 3) or susceptible.shape != (count, 8) or count <= 2:
        raise ValueError("closure trade-off requires three setting rates and eight age-band states per point")
    if any(array.shape != (count,) for array in (j_on, j_post, reff, point_type)):
        raise ValueError("closure trade-off outcomes or labels do not match the point count")
    if any(not np.isfinite(array).all() or np.any((array < -1e-10) | (array > 1 + 1e-10)) for array in (closure, susceptible)):
        raise ValueError("closure rates and susceptibility fractions must be finite and in [0, 1]")
    if (not np.isfinite([j_on, j_post, reff]).all() or np.any(j_on < 0) or np.any(j_post > 1)
            or np.any(j_post + 1e-10 < j_on) or np.any(reff < 0)):
        raise ValueError("invalid closure trade-off burdens or reproduction numbers")
    if (weights.shape != (3,) or np.any(weights <= 0) or not np.isclose(weights.sum(), 1, rtol=0, atol=1e-10)
            or not 0 <= total <= 1 or not np.allclose(closure @ weights, total, rtol=0, atol=1e-10)):
        raise ValueError("all closure allocations must have the accepted contact-weighted strength")
    markers = tuple(np.flatnonzero(point_type == kind) for kind in ("on_opt", "post_opt"))
    if any(len(index) != 1 for index in markers):
        raise ValueError("expected exactly one on-intervention and one post-withdrawal optimum")
    on, post = (int(index[0]) for index in markers)
    same_policy = np.allclose(closure[on], closure[post], rtol=0, atol=1e-8)
    same_outcome = np.allclose((j_on[on], j_post[on]), (j_on[post], j_post[post]), rtol=0, atol=1e-10)
    return receipt, j_on, j_post, reff, (on, post), same_policy and same_outcome


def policy_marker(axis, x, y, value, cmap, norm, shape, *, size=30, edge=MARKER_COLOR):
    axis.scatter(x, y, s=size, marker=shape, c=[value], cmap=cmap, norm=norm,
                 edgecolor=edge, linewidth=.85, zorder=6, clip_on=False)


def choose_label(artist, axis, renderer, occupied, positions, *, offsets=False):
    best_position, best_cost = None, float("inf")
    for candidate in positions:
        artist.set_position(candidate)
        if offsets:
            artist.set_horizontalalignment("right" if candidate[0] < 0 else "left")
        bbox = artist.get_window_extent(renderer)
        outside = not axis.bbox.contains(bbox.x0, bbox.y0) or not axis.bbox.contains(bbox.x1, bbox.y1)
        cost = 5 * outside + sum(bbox.overlaps(blocked) for blocked in occupied)
        if cost < best_cost:
            best_position, best_cost = candidate, cost
        if cost == 0:
            break
    artist.set_position(best_position)
    if offsets:
        artist.set_horizontalalignment("right" if best_position[0] < 0 else "left")
    occupied.append(artist.get_window_extent(renderer))
    return best_cost


def draw_optima(axis, x, y, reff, markers, cmap, norm, same_policy):
    from matplotlib.patheffects import withStroke
    from matplotlib.transforms import Bbox

    on, post = markers
    axis.figure.canvas.draw()
    renderer = axis.figure.canvas.get_renderer()
    locations = [(x[index], y[index]) for index in markers]
    centers = axis.transData.transform(locations)
    pixels_per_point = renderer.points_to_pixels(1)
    close = np.linalg.norm(centers[0] - centers[1]) < 8 * pixels_per_point
    occupied = [Bbox.from_bounds(cx - 4 * pixels_per_point, cy - 4 * pixels_per_point, 8 * pixels_per_point, 8 * pixels_per_point)
                for cx, cy in centers]

    if close:
        policy_marker(axis, *locations[1], reff[post], cmap, norm, "D", size=37)
        policy_marker(axis, *locations[0], reff[on], cmap, norm, "o", size=15, edge="white")
    else:
        axis.annotate("", locations[1], locations[0],
                      arrowprops={"arrowstyle": "-|>", "color": "#273746", "lw": .85, "shrinkA": 4.5, "shrinkB": 5.}, zorder=4)
        for index, x_y, shape in zip(markers, locations, ("o", "D"), strict=True):
            axis.scatter(*x_y, s=35, marker=shape, facecolor="white", edgecolor="white", linewidth=1.4, zorder=5)
            policy_marker(axis, *x_y, reff[index], cmap, norm, shape)

    if same_policy:
        annotations = ((locations[0], r"$\boldsymbol{\theta}_{\mathrm{on}}^{*}=\boldsymbol{\theta}_{\mathrm{post}}^{*}$", 1),)
    else:
        annotations = tuple(zip(locations, MARKER_LABELS, (1, -1), strict=True))
    for location, label, side in annotations:
        artist = axis.annotate(label, location, xytext=(5, 5), textcoords="offset points", ha="left", va="center",
                               color=MARKER_COLOR, fontsize=8, path_effects=[withStroke(linewidth=1.25, foreground="white")], zorder=8)
        options = [(side * dx, dy) for dx, dy in ((4.5, 6), (6, -5), (6, 12), (6, -12))]
        options += [(-dx, dy) for dx, dy in options]
        choose_label(artist, axis, renderer, occupied, options, offsets=True)
    return renderer, occupied


def draw_guide_lines(axis, finals, deaths, same_policy, renderer, occupied):
    x_left, x_right = axis.get_xlim()
    y_bottom, y_top = axis.get_ylim()
    contour_units = r"\ \mathrm{per}\ 100{,}000" if deaths else r"\%"
    levels = finals[:1] if same_policy else finals
    labels = set()
    for index, level in enumerate(levels):
        left = max(x_left, level - y_top)
        right = min(x_right, level - y_bottom)
        axis.plot([left, right], [level - left, level - right], color="#BBC2CC", lw=.6, ls=(0, (4, 3)), zorder=1)
        label = rf"$J_{{\mathrm{{post}}}}={level:.1f}{contour_units}$"
        if label in labels:
            continue
        labels.add(label)
        fractions = (.76, .60, .48, .32, .20) if index == 0 else (.24, .40, .52, .68, .80)
        positions = [(left + fraction * (right - left), level - (left + fraction * (right - left))) for fraction in fractions]
        style = {"color": "#596372", "fontsize": 4.5, "va": "center",
                 "bbox": {"facecolor": "white", "edgecolor": "none", "pad": .3}, "zorder": 5}
        artist = axis.text(*positions[0], label, rotation=-45, ha="center", transform_rotates_text=True,
                           rotation_mode="anchor", **style)
        if choose_label(artist, axis, renderer, occupied, positions) > 0:
            artist.remove()
            occupied.pop()
            midpoint = (left + right) / 2
            artist = axis.annotate(label, (midpoint, level - midpoint), xytext=(8, 8), textcoords="offset points",
                                   arrowprops={"arrowstyle": "-", "lw": .45, "color": "#BBC2CC"}, **style)
            options = ((8, 22), (8, 29), (-7, 20)) if same_policy else ((8, 8), (7, 14), (-7, 9), (8, -8))
            choose_label(artist, axis, renderer, occupied, options, offsets=True)


def draw_tradeoff(receipt, j_on, j_post, reff, markers, same_policy):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    from analysis_pipeline.scripts.plot_npi_off_screening_v6_c import SIZE
    from analysis_pipeline.scripts.tradeoff_colors import mark_reproduction_threshold, reproduction_color_scale

    deaths = receipt["objective"] == "deaths"
    scale = 100_000 if deaths else 100
    x = scale * j_on
    y = scale * (j_post - j_on)
    total = scale * j_post
    x_span = max(float(np.ptp(x)), .05 * abs(float(x.max())), 1e-6)
    y_span = max(float(np.ptp(y)), .04 * abs(float(y.max())), 1e-6)
    x_limits = (float(x.min()) - .075 * x_span, float(x.max()) + .08 * x_span)
    y_limits = (min(0., float(y.min())) - .065 * y_span, float(y.max()) + .09 * y_span)
    cmap, norm = reproduction_color_scale(reff)
    sampled = np.ones(len(x), dtype=bool)
    sampled[list(markers)] = False
    unit_x, unit_y = ("per 100,000", "per 100,000") if deaths else ("%", "pp")

    figure, axis = plt.subplots(figsize=SIZE, dpi=DPI)
    figure.subplots_adjust(left=.102, right=.863, bottom=.118, top=.932)
    axis.set(xlabel=rf"$J_{{\mathrm{{on}}}}$ ({unit_x})", ylabel=rf"$J_{{\mathrm{{post}}}}-J_{{\mathrm{{on}}}}$ ({unit_y})",
             xlim=x_limits, ylim=y_limits)
    axis.set_title(rf"$(R_0={receipt['r0']:g},\ U={100 * receipt['closure_total']:.2f}\%)$", pad=5, fontsize=7.5)
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(pad=2)
    axis.xaxis.labelpad = 2
    axis.yaxis.labelpad = 3
    for current, limits, count in ((axis.xaxis, x_limits, 6), (axis.yaxis, y_limits, 4)):
        ticks = MaxNLocator(nbins=count).tick_values(*limits)
        current.set_ticks(ticks[(ticks >= max(0., limits[0])) & (ticks <= limits[1])])

    cloud = axis.scatter(x[sampled], y[sampled], c=reff[sampled], cmap=cmap, norm=norm,
                         s=2.2, alpha=.82, linewidths=0, rasterized=True, zorder=3)
    panel = axis.get_position()
    bar = figure.colorbar(cloud, cax=figure.add_axes((.890, panel.y0, .021, panel.height)), spacing="proportional")
    bar.set_label(r"$(R_{\mathrm{eff}}^{\mathrm{post}})$", fontsize=6.5, labelpad=2)
    bar.ax.tick_params(pad=1.5, labelsize=5.8)
    bar.outline.set_linewidth(.5)
    mark_reproduction_threshold(bar)
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    overflow = bar.ax.get_tightbbox(renderer).x1 - (figure.bbox.x1 - renderer.points_to_pixels(1.))
    if overflow > 0:
        box = bar.ax.get_position()
        bar.ax.set_position((box.x0 - overflow / figure.bbox.width, box.y0, box.width, box.height))

    renderer, occupied = draw_optima(axis, x, y, reff, markers, cmap, norm, same_policy)
    draw_guide_lines(axis, total[list(markers)], deaths, same_policy, renderer, occupied)
    return figure


def render(r0_values=R0_VALUES, objectives=OBJECTIVES, *, overwrite=False):
    cases = []
    for r0 in r0_values:
        for objective in objectives:
            folder = f"npi_off_closure_{OBJECTIVE_SUFFIX[objective]}"
            path = checked(ROOT / "figures/plots" / folder / f"{folder}_r0_{r0:g}_fixed_strength_tradeoff.png")
            if path.exists() and not overwrite:
                raise FileExistsError(f"preserve existing closure trade-off figure {path}")
            original = record(path) if path.exists() else None
            cases.append((path, original, load_points(r0, objective)))
    cache = checked(ROOT / "analysis_pipeline/logs/matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from analysis_pipeline.scripts.plot_npi_off_screening_v6_c import _save

    with TemporaryDirectory(prefix=".closure_tradeoff_", dir=checked(ROOT / "figures/plots")) as stage:
        staged = []
        with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 6.5, "axes.labelsize": 7,
                             "axes.linewidth": .65, "xtick.major.size": 2.5, "ytick.major.size": 2.5}):
            for path, original, data in cases:
                receipt = data[0]
                points = receipt["points"]
                figure = draw_tradeoff(*data)
                source = (f"Fixed contact-weighted closure strength R0={receipt['r0']:g}, U={100 * receipt['closure_total']:.12g}% "
                          f"for {receipt['objective']}. Accepted points SHA-256: {points['sha256']}")
                temporary = _save(figure, checked(Path(stage) / path.name), source, DPI)
                with Image.open(temporary) as image:
                    if image.size != (2851, 1805) or image.info.get("Description") != source:
                        raise ValueError(f"unexpected staged figure dimensions or provenance: {path.name}")
                    image.verify()
                staged.append((path, original, points, temporary))
        for path, original, points, _ in staged:
            if (record(path) if path.exists() else None) != original or record(ROOT / points["path"]) != points:
                raise ValueError(f"the figure or its source changed while rendering: {path.name}")
        for path, original, _, temporary in staged:
            if original is None:
                os.link(checked(temporary), checked(path))
            else:
                checked(temporary).replace(checked(path))
    return [path for path, _, _, _ in staged]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r0", type=float, choices=R0_VALUES)
    parser.add_argument("--objective", choices=OBJECTIVES)
    parser.add_argument("--overwrite", action="store_true", help="replace the selected existing closure trade-off figures")
    args = parser.parse_args()
    for path in render(R0_VALUES if args.r0 is None else (args.r0,), OBJECTIVES if args.objective is None else (args.objective,),
                       overwrite=args.overwrite):
        print(path)


if __name__ == "__main__":
    main()
