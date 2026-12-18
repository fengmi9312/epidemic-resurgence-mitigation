"""Compare accepted v6 susceptible-ensemble burdens before and after critical review."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.script_tmp.plot_screening_v6_susceptible_ensemble import (
    OUTPUT as BASELINE,
    PANELS,
    R0_VALUES,
    SAMPLE_COUNT,
)
from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OUTPUT = owned("outputs/free_screening_susceptible_ensemble/critical_review_v1")
LOG = owned("analysis_pipeline/logs/free_screening_susceptible_ensemble/critical_review_v1")
FIGURE = owned("figures/tmp/screening_v6_susceptible_critical_review_comparison.png")
COORDINATES = ("objective", "r0", "sample_id")
DIAGNOSTIC_TOLERANCES = {"cumulative_infections": (100, 1), "deaths": (100_000, 10)}
STAGES = (("Original", "#6E7887", -.18), ("After review", "#147575", .18))


def read_table(path):
    table = pd.read_csv(owned(path), float_precision="round_trip", low_memory=False)
    return table.set_index(list(COORDINATES), verify_integrity=True).sort_index()


def verified_sources():
    original_path = owned(BASELINE / "validation.json")
    review_path = owned(OUTPUT / "validation.json")
    original = json.loads(original_path.read_text(encoding="utf-8"))
    review = json.loads(review_path.read_text(encoding="utf-8"))
    row_count = len(PANELS) * len(R0_VALUES) * SAMPLE_COUNT
    if (
        original["status"] not in {"valid", "valid_with_warnings"}
        or original["error_count"] != 0
        or original["rows"] != row_count
        or original["sample_count"] != SAMPLE_COUNT
        or original["r0_values"] != list(R0_VALUES)
        or original["objectives"] != [panel[0] for panel in PANELS]
        or (review["status"], review["error_count"], review["rows"], review["target_count"])
        != ("valid", 0, row_count, 127)
    ):
        raise ValueError("comparison requires both accepted 20,000-row ensembles and the complete 127-case audit")

    sources = [record(original_path), record(review_path)]
    if review["baseline"]["validation.json"] != sources[0]:
        raise ValueError("review is not bound to the accepted baseline validation")
    for name in ("samples.csv", "results.csv.gz", "manifest.json"):
        item = record(BASELINE / name)
        if original["files"][name] != item or review["baseline"][name] != item:
            raise ValueError(f"baseline source hash differs for {name}")
        sources.append(item)
    for name in ("results.csv.gz", "audit.csv.gz"):
        item = record(OUTPUT / name)
        if review["files"][name] != item:
            raise ValueError(f"critical review source hash differs for {name}")
        sources.append(item)
    return sources, review


def validated_comparison():
    sources, validation = verified_sources()
    before = read_table(BASELINE / "results.csv.gz")
    after = read_table(OUTPUT / "results.csv.gz")
    audit = read_table(OUTPUT / "audit.csv.gz")
    expected = pd.MultiIndex.from_product(
        [[panel[0] for panel in PANELS], R0_VALUES, range(SAMPLE_COUNT)], names=COORDINATES,
    ).sort_values()
    if not before.index.equals(expected) or not after.index.equals(expected):
        raise ValueError("before and after ensembles must contain the same 1,000 profiles at every objective and R0")

    targets = []
    for objective, (scale, tolerance) in DIAGNOSTIC_TOLERANCES.items():
        for key, serialized in before.loc[[objective], "run_best_scores"].items():
            values = sorted(value for value in json.loads(serialized) if value is not None)
            if len(values) >= 2 and (values[1] - values[0]) * scale > tolerance:
                targets.append(key)
    if not audit.index.equals(pd.MultiIndex.from_tuples(targets, names=COORDINATES).sort_values()):
        raise ValueError("audit does not match the predeclared subset of v1 cases")
    state = audit["updated"].astype(str).str.lower()
    if not state.isin(("true", "false")).all():
        raise ValueError("audit has an invalid update decision")
    updated = audit.index[state == "true"]
    unchanged = before.index.difference(updated)
    if len(updated) != validation["changed_count"] or not before.loc[unchanged].equals(after.loc[unchanged, before.columns]):
        raise ValueError("review aggregate changed a row outside the accepted updates")
    immutable = ["initial_infections", "initial_deaths", "initial_reff"]
    if not before[immutable].equals(after[immutable]):
        raise ValueError("before and after must use identical initial states")

    plots = {}
    counts = {}
    for objective, field, scale, _, _, _ in PANELS:
        keys = updated[updated.get_level_values("objective") == objective]
        original = before.loc[keys, field].to_numpy()
        revised = after.loc[keys, field].to_numpy()
        if not (
            np.array_equal(original, audit.loc[keys, "archive_objective"].to_numpy())
            and np.array_equal(revised, audit.loc[keys, "strict_selected_objective"].to_numpy())
            and np.all(revised < original)
        ):
            raise ValueError(f"reviewed {objective} objective is not a verified decrease")
        initial = before.loc[objective, field.replace("final_", "initial_")].to_numpy(dtype=float)
        values = np.stack([frame.loc[objective, field].to_numpy(dtype=float) for frame in (before, after)])
        if not np.isfinite(values).all() or np.any(values < initial - 1e-10) or np.any(values > 1 + 1e-10):
            raise ValueError(f"invalid cumulative burden for {objective}")
        plots[objective] = (scale * values).reshape(len(STAGES), len(R0_VALUES), SAMPLE_COUNT)
        counts[objective] = {r0: int((keys.get_level_values("r0") == r0).sum()) for r0 in R0_VALUES}
    return sources, validation, plots, counts


def render():
    sources, validation, plots, counts = validated_comparison()
    cache = owned(LOG / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    stats = {}
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": .8}):
        figure, axes = plt.subplots(1, 2, figsize=(11.6, 4.1), layout="constrained")
        try:
            for axis, (objective, _, _, label, _, bin_width) in zip(axes, PANELS, strict=True):
                values = plots[objective]
                lower = np.floor(values.min() / bin_width) * bin_width
                upper = max(lower + bin_width, np.ceil(values.max() / bin_width) * bin_width)
                stats[objective] = {}
                for (stage, color, offset), distributions in zip(STAGES, values, strict=True):
                    stats[objective][stage] = {
                        r0: empirical_violin(axis, r0 + offset, distribution, SAMPLE_COUNT, color, .16, bin_width, bounds=(lower, upper))
                        for r0, distribution in zip(R0_VALUES, distributions, strict=True)
                    }
                axis.set(xlabel=r"Baseline $R_0$", ylabel=label, xlim=(1.49, 11.51), xticks=R0_VALUES)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
                axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#E2E8EE", linewidth=.65)
                axis.spines[["top", "right"]].set_visible(False)
                axis.tick_params(length=3, width=.7, color="#536170", pad=4)
            figure.legend(
                handles=[Patch(facecolor=color, alpha=.65, label=stage) for stage, color, _ in STAGES],
                loc="outside upper center", ncol=2, frameon=False,
            )
            image = io.BytesIO()
            figure.savefig(image, format="png", dpi=300, facecolor="white", metadata={
                "Description": "Final cumulative burdens before and after targeted review near the post-withdrawal threshold.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    for source in sources:
        if record(source["path"]) != source:
            raise ValueError("validated ensemble inputs changed during comparison plotting")
    path = owned(FIGURE)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(image.getvalue())
    elif path.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing preview has different bytes: {path.name}")

    receipt_path = owned(LOG / "plot_receipt.json")
    receipt = {"status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(path), "pixels": pixels,
               "reviewed_count": validation["target_count"], "updated_count": validation["changed_count"], "updates_by_objective_r0": counts,
               "sample_count_per_objective_r0": SAMPLE_COUNT, "quantile_order": [0, .25, .5, .75, 1], "quantiles_by_objective_r0": stats}
    if receipt_path.exists():
        saved = json.loads(receipt_path.read_text(encoding="utf-8"))
        if saved != json.loads(json.dumps(receipt)):
            raise FileExistsError(f"existing preview receipt differs: {receipt_path.name}")
    else:
        write_json(receipt_path, receipt)
    return path


if __name__ == "__main__":
    print(render().as_posix())
