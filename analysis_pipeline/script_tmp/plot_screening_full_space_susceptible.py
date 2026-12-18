"""Plot accepted full-space susceptibility using empirical distributions."""
from __future__ import annotations

import argparse
import os
import time

from analysis_pipeline.scripts.screening_susceptibility import empirical_violin, load_accepted_data
from experiments.screening_boundary_grid.full_space import CAPS, MANIFEST, OUTPUT, ROOT, checked, publish_json, read_json, record


def plot_distribution_view(log, figures):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    import numpy as np

    manifest, validation, s_age, s_total, masks, counts = load_accepted_data()
    started = time.monotonic()
    colors = ("#347DA3", "#409A8A", "#D39B45")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 11, "axes.linewidth": .8, "xtick.major.size": 3, "ytick.major.size": 3})
    summaries, figures_to_save = [], []
    figure, axis = plt.subplots(figsize=(8.4, 4.3))
    figure.subplots_adjust(left=.105, right=.99, bottom=.15, top=.85)
    age_edges = np.arange(0, 100.0001, .1)
    for cap, mask, count, color, offset in zip(CAPS, masks, counts, colors, (-.24, 0, .24), strict=True):
        quantiles = np.quantile(100 * s_age[mask], (0, .25, .5, .75, 1), axis=0)
        for age in range(8):
            values = 100 * s_age[mask, age]
            histogram, edges = np.histogram(values, bins=age_edges)
            if int(histogram.sum()) != count:
                raise ValueError("age violin omitted an accepted point")
            occupied = np.flatnonzero(histogram)
            first, last = int(occupied[0]), int(occupied[-1])
            y = np.clip((edges[first:last + 1] + edges[first + 1:last + 2]) / 2, values.min(), values.max())
            y = np.r_[values.min(), y, values.max()]
            width = .105 * np.r_[0, histogram[first:last + 1], 0] / histogram.max()
            center = age + offset
            axis.fill_betweenx(y, center - width, center + width, facecolor=color, alpha=.7, edgecolor="none", zorder=3)
            low, q1, median, q3, high = quantiles[:, age]
            axis.plot([center, center], [low, high], color=color, linewidth=.65, alpha=.8, zorder=4)
            axis.plot([center, center], [q1, q3], color=color, linewidth=2.6, solid_capstyle="round", zorder=5)
            axis.plot(center, median, "o", markersize=3.6, markerfacecolor="white", markeredgecolor=color, markeredgewidth=1, zorder=6)
        summaries.append({"tolerance": cap, "count": count, "age_min_q25_median_q75_max_percent": quantiles.tolist()})
    axis.plot(range(8), 100 * np.asarray(manifest["reference_s_on"]), color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), marker="D", markersize=3.2, markerfacecolor="white", markeredgewidth=.8, zorder=7)
    axis.set(xlabel="Age (years)", ylabel="Susceptible before withdrawal\n(% of each age group)", xlim=(-.6, 7.6), ylim=(0, 100), yticks=(0, 20, 40, 60, 80, 100))
    axis.set_xticks(range(8), manifest["age_labels"])
    handles = [Patch(facecolor=c, alpha=.7, edgecolor="none", label=f"{cap:.0%} tolerance") for cap, c in zip(CAPS, colors, strict=True)]
    handles.append(Line2D([], [], color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), marker="D", markersize=3, markerfacecolor="white", label="Reference"))
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(.54, .985), ncols=4, frameon=False, handlelength=2, columnspacing=2)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    axis.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        axis.spines[spine].set_color("#707A83")
    axis.xaxis.labelpad = axis.yaxis.labelpad = 5
    figures_to_save.append((figure, "screening_full_space_v6_r0_3_susceptible_age_distributions.png"))

    figure, axis = plt.subplots(figsize=(8.4, 3.8))
    figure.subplots_adjust(left=.09, right=.99, bottom=.18, top=.83)
    total_percent = 100 * s_total
    edges = np.arange(np.floor(total_percent.min() * 2) / 2, np.ceil(total_percent.max() * 2) / 2 + .0125, .025)
    densities = []
    for i in reversed(range(3)):
        histogram, _ = np.histogram(total_percent[masks[i]], bins=edges)
        if int(histogram.sum()) != counts[i]:
            raise ValueError("total density omitted an accepted point")
        density = histogram / counts[i] / np.diff(edges)
        if not np.isclose(np.sum(density * np.diff(edges)), 1, atol=1e-12):
            raise ValueError("density mass differs from one")
        x, y = np.r_[edges[0], (edges[:-1] + edges[1:]) / 2, edges[-1]], np.r_[0, density, 0]
        axis.fill_between(x, y, color=colors[i], alpha=.2, linewidth=0, zorder=3 - i)
        axis.plot(x, y, color=colors[i], linewidth=1.7, zorder=6 - i)
        densities.append({"tolerance": CAPS[i], "density_per_percentage_point": density.tolist()})
        summaries[i]["total_min_q25_median_q75_max_percent"] = np.quantile(total_percent[masks[i]], (0, .25, .5, .75, 1)).tolist()
    reference = 100 * float(np.asarray(manifest["reference_s_on"]) @ np.asarray(manifest["population_weights"]))
    axis.axvline(reference, color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), zorder=7)
    axis.set(xlabel="Susceptible before withdrawal (% of population)", ylabel="Density (per percentage point)", xlim=(edges[0], edges[-1]), ylim=(0, max(max(d["density_per_percentage_point"]) for d in densities) * 1.12))
    axis.yaxis.set_major_locator(MaxNLocator(nbins=4))
    total_handles = [Line2D([], [], color=c, linewidth=1.7, label=f"{cap:.0%} tolerance") for cap, c in zip(CAPS, colors, strict=True)]
    total_handles.append(Line2D([], [], color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), label="Reference"))
    figure.legend(handles=total_handles, loc="upper center", bbox_to_anchor=(.54, .985), ncols=4, frameon=False, handlelength=2, columnspacing=2)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    axis.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        axis.spines[spine].set_color("#707A83")
    axis.xaxis.labelpad = axis.yaxis.labelpad = 5
    figures_to_save.append((figure, "screening_full_space_v6_r0_3_susceptible_total_distribution.png"))
    saved = []
    for figure, name in figures_to_save:
        path = checked(figures / name)
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=360, facecolor="white")
        plt.close(figure)
        saved.append(record(path))
    publish_json(log / "distribution_plot_receipt.json", {"status": "complete", "point_count": 101 ** 4, "counts": counts, "manifest": record(MANIFEST), "validation": record(OUTPUT / "validation.json"), "feasible": record(OUTPUT / "feasible.npz"), "plotter": record(__file__), "figures": saved, "age_histogram_bin_width_pp": .1, "total_histogram_bin_width_pp": .025, "summaries": summaries, "total_density_edges_percent": edges.tolist(), "total_densities": densities, "all_eligible_points_counted": True, "subsampling": False, "kernel_smoothing": False, "reference_global_optimality_certified": False, "plot_seconds": time.monotonic() - started})
    print(saved, flush=True)


def plot_overall_view(log, figures):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np

    manifest, validation, s_age, s_total, masks, counts = load_accepted_data()
    weights = np.asarray(manifest["population_weights"])
    np.testing.assert_allclose(s_age @ weights, s_total, atol=1e-12, rtol=0)
    started = time.monotonic()
    colors = ("#347DA3", "#409A8A", "#D39B45")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 11, "axes.linewidth": .8})
    figure, axis = plt.subplots(figsize=(5.6, 4.4))
    figure.subplots_adjust(left=.16, right=.98, bottom=.22, top=.96)
    edges = np.arange(0, 100.0001, .025)
    summaries = []
    for position, cap, mask, count, color in zip(range(3), CAPS, masks, counts, colors, strict=True):
        values = 100 * s_total[mask]
        histogram, _ = np.histogram(values, bins=edges)
        if int(histogram.sum()) != count:
            raise ValueError("overall violin omitted an accepted point")
        occupied = np.flatnonzero(histogram)
        first, last = int(occupied[0]), int(occupied[-1])
        y = np.clip((edges[first:last + 1] + edges[first + 1:last + 2]) / 2, values.min(), values.max())
        y = np.r_[values.min(), y, values.max()]
        width = .28 * np.r_[0, histogram[first:last + 1], 0] / histogram.max()
        axis.fill_betweenx(y, position - width, position + width, color=color, alpha=.65, linewidth=0, zorder=3)
        low, q1, median, q3, high = np.quantile(values, (0, .25, .5, .75, 1))
        axis.plot([position, position], [low, high], color=color, linewidth=.8, zorder=4)
        axis.plot([position, position], [q1, q3], color=color, linewidth=4, solid_capstyle="round", zorder=5)
        axis.plot(position, median, "o", markersize=5.2, markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.3, zorder=6)
        summaries.append({"tolerance": cap, "count": count, "min_q25_median_q75_max_percent": [float(x) for x in (low, q1, median, q3, high)]})
    reference = 100 * float(np.asarray(manifest["reference_s_on"]) @ weights)
    axis.axhline(reference, color="#3F4851", linewidth=1.1, linestyle=(0, (4, 3)), zorder=2)
    axis.legend(handles=[Line2D([], [], color="#3F4851", linewidth=1.1, linestyle=(0, (4, 3)), label="Reference")], loc="upper right", frameon=False)
    minimum, maximum = 100 * float(s_total.min()), 100 * float(s_total.max())
    lower = 2 * np.floor((minimum - .5) / 2)
    upper = 2 * np.ceil((maximum + .5) / 2)
    axis.set(xlabel="Final-size tolerance", ylabel="Overall susceptible before withdrawal\n(% of total population)", xlim=(-.6, 2.6), ylim=(lower, upper), yticks=np.arange(lower, upper + .1, 2))
    axis.set_xticks(range(3), [f"{cap:.0%}\nn = {count:,}" for cap, count in zip(CAPS, counts, strict=True)])
    axis.tick_params(axis="x", length=0, pad=8)
    axis.xaxis.labelpad = axis.yaxis.labelpad = 5
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    axis.set_axisbelow(True)
    axis.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        axis.spines[spine].set_color("#707A83")
    path = checked(figures / "screening_full_space_v6_r0_3_susceptible_overall.png")
    with path.open("xb") as stream:
        figure.savefig(stream, format="png", dpi=360, facecolor="white")
    plt.close(figure)
    publish_json(log / "overall_plot_receipt.json", {"status": "complete", "error_count": 0, "manifest": record(MANIFEST), "validation": record(OUTPUT / "validation.json"), "feasible": record(OUTPUT / "feasible.npz"), "plotter": record(__file__), "figure": record(path), "point_count": 101 ** 4, "counts": counts, "population_weighted_total_verified": True, "reference_total_percent": reference, "summaries": summaries, "histogram_bin_width_pp": .025, "violin_width_normalization": "Each conditional distribution has the same maximum width.", "all_eligible_points_counted": True, "subsampling": False, "kernel_smoothing": False, "plot_seconds": time.monotonic() - started})
    print(record(path), flush=True)


def matched_age_figure(manifest, age, masks, counts, reference):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    import numpy as np
    colors = ("#347DA3", "#409A8A", "#D39B45")
    figure, axis = plt.subplots(figsize=(8.4, 4.6))
    figure.subplots_adjust(left=.105, right=.99, bottom=.15, top=.78)
    summaries = []
    for cap, mask, count, color, offset in zip(CAPS, masks, counts, colors, (-.24, 0, .24), strict=True):
        q = [empirical_violin(axis, i + offset, 100 * age[mask, i], count, color, .105, .1) for i in range(8)]
        summaries.append({"tolerance": cap, "count": count, "age_quantiles_percent": q})
    axis.plot(range(8), 100 * np.asarray(manifest["reference_s_on"]), color="#3F4851", linewidth=1.2, linestyle=(0, (4, 3)), marker="D", markersize=3.2, markerfacecolor="white", zorder=7)
    axis.plot(range(8), 100 * np.asarray(reference["susceptible_on_by_age"]), color="#9E4F78", linewidth=1.4, linestyle=(0, (5, 2, 1.2, 2)), marker="s", markersize=3.2, markerfacecolor="white", clip_on=False, zorder=8)
    axis.set(xlabel="Age (years)", ylabel="Susceptible before withdrawal\n(% of each age group)", xlim=(-.6, 7.6), ylim=(0, 100), yticks=(0, 20, 40, 60, 80, 100))
    axis.set_xticks(range(8), manifest["age_labels"])
    handles = [Patch(facecolor=c, alpha=.65, edgecolor="none", label=f"{cap:.0%} tolerance") for cap, c in zip(CAPS, colors, strict=True)]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(.54, .995), ncols=3, frameon=False, columnspacing=2)
    references = [Line2D([], [], color="#3F4851", linewidth=1.2, linestyle=(0, (4, 3)), marker="D", markersize=3, markerfacecolor="white", label="Post-withdrawal optimum"), Line2D([], [], color="#9E4F78", linewidth=1.4, linestyle=(0, (5, 2, 1.2, 2)), marker="s", markersize=3, markerfacecolor="white", label="On-intervention optimum (same intensity)")]
    figure.legend(handles=references, loc="upper center", bbox_to_anchor=(.54, .93), ncols=2, frameon=False, fontsize=9.2, handlelength=2.8, columnspacing=1.5)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    axis.spines[["top", "right"]].set_visible(False)
    axis.xaxis.labelpad = axis.yaxis.labelpad = 5
    return figure, summaries


def matched_overall_figure(manifest, total, masks, counts, reference):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np
    colors = ("#347DA3", "#409A8A", "#D39B45")
    figure, (upper, lower) = plt.subplots(2, 1, figsize=(6.4, 5), sharex=True, gridspec_kw={"height_ratios": (1, 4), "hspace": .16})
    figure.subplots_adjust(left=.15, right=.98, bottom=.2, top=.83)
    summaries = [empirical_violin(lower, i, 100 * total[mask], count, color, .28, .025) for i, mask, count, color in zip(range(3), masks, counts, colors, strict=True)]
    post_reference = 100 * float(np.asarray(manifest["reference_s_on"]) @ np.asarray(manifest["population_weights"]))
    on_reference = 100 * reference["susceptible_on_total"]
    lower.axhline(post_reference, color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), zorder=2)
    upper.axhline(on_reference, color="#9E4F78", linewidth=1.4, linestyle=(0, (5, 2, 1.2, 2)), zorder=2)
    low = 2 * np.floor((100 * total.min() - .5) / 2)
    high = 2 * np.ceil((100 * total.max() + .5) / 2)
    top_low = 2 * np.floor((on_reference - .1) / 2)
    top_high = min(100., 2 * np.ceil((on_reference + .1) / 2))
    if top_low <= high:
        raise ValueError("broken-axis view requires disjoint reference and candidate ranges")
    lower.set(xlim=(-.6, 2.6), ylim=(low, high), yticks=np.arange(low, high + .1, 2), xlabel="Final-size tolerance")
    upper.set(ylim=(top_low, top_high), yticks=np.arange(top_low, top_high + .1, 1))
    lower.set_xticks(range(3), [f"{cap:.0%}\nn = {count:,}" for cap, count in zip(CAPS, counts, strict=True)])
    upper.spines[["bottom", "right", "top"]].set_visible(False)
    lower.spines[["top", "right"]].set_visible(False)
    upper.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    lower.tick_params(axis="x", length=0, pad=8)
    for axis in (upper, lower):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
        axis.spines["left"].set_color("#707A83")
    lower.spines["bottom"].set_color("#707A83")
    for axis, height in ((upper, 0), (lower, 1)):
        axis.plot((0, 1), (height, height), transform=axis.transAxes, color="#707A83", linestyle="none", marker=[(-1, -.6), (1, .6)], markersize=9, markeredgewidth=.9, clip_on=False)
    figure.text(.065, .52, "Overall susceptible before withdrawal\n(% of total population)", rotation=90, va="center", ha="center", fontsize=11)
    handles = [Line2D([], [], color="#3F4851", linewidth=1.15, linestyle=(0, (4, 3)), label="Post-withdrawal optimum"), Line2D([], [], color="#9E4F78", linewidth=1.4, linestyle=(0, (5, 2, 1.2, 2)), label="On-intervention optimum (same intensity)")]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(.58, .995), frameon=False, fontsize=9.5, handlelength=3)
    return figure, summaries, [[float(low), float(high)], [float(top_low), float(top_high)]]


def plot_matched_on_reference(log, figures):
    import matplotlib.pyplot as plt
    import numpy as np
    from experiments.screening_boundary_grid.matched_on_reference import OUTPUT as REFERENCE_OUTPUT
    manifest, validation, age, total, masks, counts = load_accepted_data()
    gate = read_json(REFERENCE_OUTPUT / "validation.json")
    if gate["status"] != "valid" or gate["error_count"] or gate["policy"] != record(REFERENCE_OUTPUT / "policy.json") or gate["identity"]["manifest"] != record(MANIFEST):
        raise ValueError("same-intensity reference has not passed validation")
    reference = read_json(REFERENCE_OUTPUT / "policy.json")
    np.testing.assert_allclose(np.asarray(reference["screening_rates"]) @ np.asarray(reference["screening_resource_weights"]), reference["target_screening_total"], atol=1e-10, rtol=0)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 11, "axes.linewidth": .8})
    age_figure, age_summary = matched_age_figure(manifest, age, masks, counts, reference)
    overall_figure, overall_summary, segments = matched_overall_figure(manifest, total, masks, counts, reference)
    saved = []
    for figure, suffix in ((age_figure, "age_with_on_reference"), (overall_figure, "overall_with_on_reference")):
        path = checked(figures / f"screening_full_space_v6_r0_3_susceptible_{suffix}.png")
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=360, facecolor="white")
        plt.close(figure)
        saved.append(record(path))
    publish_json(log / "matched_on_reference_plot_receipt.json", {"status": "complete", "error_count": 0, "manifest": record(MANIFEST), "validation": record(OUTPUT / "validation.json"), "reference_validation": record(REFERENCE_OUTPUT / "validation.json"), "reference_policy": record(REFERENCE_OUTPUT / "policy.json"), "plotter": record(__file__), "figures": saved, "counts": counts, "age_summaries": age_summary, "overall_summaries": overall_summary, "overall_axis_segments_percent": segments, "on_reference_in_post_loss_sets": [reference["post_cumulative_infections"] <= manifest["reference_score"] * (1 + cap) for cap in CAPS], "all_eligible_points_counted": True, "kernel_smoothing": False, "subsampling": False})
    print(saved, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    presentation = parser.add_mutually_exclusive_group()
    presentation.add_argument("--distribution-view", action="store_true", help="Render empirical violins and filled densities while preserving the earlier views.")
    presentation.add_argument("--overall-view", action="store_true", help="Compare the population-weighted overall susceptibility distributions.")
    presentation.add_argument("--matched-on-reference", action="store_true", help="Add the exact-strength on-intervention-optimal reference to age and overall views.")
    args = parser.parse_args()
    log = checked(ROOT / "analysis_pipeline/logs/screening_boundary_grid/full_space_v1")
    figures = checked(ROOT / "figures/tmp")
    figures.mkdir(parents=True, exist_ok=True)
    if args.matched_on_reference:
        receipt_name = "matched_on_reference_plot_receipt.json"
    elif args.overall_view:
        receipt_name = "overall_plot_receipt.json"
    elif args.distribution_view:
        receipt_name = "distribution_plot_receipt.json"
    else:
        receipt_name = "plot_receipt.json"
    if (log / receipt_name).exists():
        raise FileExistsError("preserve the existing full-space plots")
    cache = checked(log / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    import numpy as np

    if args.matched_on_reference:
        plot_matched_on_reference(log, figures)
        return
    if args.overall_view:
        plot_overall_view(log, figures)
        return
    if args.distribution_view:
        plot_distribution_view(log, figures)
        return
    manifest, validation, s_age, s_total, masks, counts = load_accepted_data()
    histograms = [np.stack([np.histogram(100 * s_age[mask, i], bins=np.arange(101))[0] / max(count, 1) * 100 for i in range(8)], axis=1) for mask, count in zip(masks, counts, strict=True)]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8})
    started = time.monotonic()
    saved = []
    figure, axes = plt.subplots(1, 3, figsize=(8.4, 3.2), sharex=True, sharey=True)
    figure.subplots_adjust(left=.08, right=.88, bottom=.24, top=.85, wspace=.18)
    norm = Normalize(0, max(float(values.max()) for values in histograms))
    for axis, cap, count, values in zip(axes, CAPS, counts, histograms, strict=True):
        image = axis.imshow(values, extent=(-.5, 7.5, 0, 100), origin="lower", interpolation="nearest", aspect="auto", cmap="YlGnBu", norm=norm)
        axis.plot(range(8), 100 * np.asarray(manifest["reference_s_on"]), color="#222222", linewidth=1, linestyle="--")
        axis.set(title=f"Tolerance {cap:.0%} · n={count:,}", xlabel="Age (years)", ylim=(0, 100), yticks=(0, 25, 50, 75, 100))
        axis.set_xticks(range(8), manifest["age_labels"], rotation=45, ha="right")
    axes[0].set_ylabel("Susceptible before withdrawal\n(% of each age group)")
    cax = figure.add_axes((.905, .24, .015, .61))
    figure.colorbar(image, cax=cax).set_label("Eligible configurations\n(% per 1 pp bin)", fontsize=8)
    path = checked(figures / "screening_full_space_v6_r0_3_susceptible_by_age.png")
    with path.open("xb") as stream:
        figure.savefig(stream, format="png", dpi=360, facecolor="white")
    plt.close(figure)
    saved.append(record(path))
    figure, axis = plt.subplots(figsize=(5.4, 3.3))
    figure.subplots_adjust(left=.14, right=.97, bottom=.17, top=.95)
    for mask, cap, color in zip(masks, CAPS, ("#0072B2", "#D55E00", "#009E73"), strict=True):
        values = 100 * np.sort(s_total[mask])
        axis.step(values, np.arange(1, len(values) + 1) / max(len(values), 1) * 100, where="post", color=color, linewidth=1.3, label=f"{cap:.0%} tolerance", rasterized=True)
    axis.set(xlabel="Susceptible before withdrawal (% of population)", ylabel="Eligible configurations (cumulative %)", ylim=(0, 100), yticks=(0, 25, 50, 75, 100))
    axis.legend(frameon=False)
    axis.spines[["top", "right"]].set_visible(False)
    path = checked(figures / "screening_full_space_v6_r0_3_susceptible_cdf.png")
    with path.open("xb") as stream:
        figure.savefig(stream, format="png", dpi=360, facecolor="white")
    plt.close(figure)
    saved.append(record(path))
    publish_json(log / "plot_receipt.json", {"status": "complete", "error_count": 0, "point_count": 101 ** 4, "counts": counts, "manifest": record(MANIFEST), "validation": record(OUTPUT / "validation.json"), "plotter": record(__file__), "figures": saved, "age_density_bin_width_pp": 1, "all_eligible_points_counted": True, "subsampling": False, "smoothing": False, "reference_global_optimality_certified": False, "plot_seconds": time.monotonic() - started})
    print(saved, flush=True)


if __name__ == "__main__":
    main()
