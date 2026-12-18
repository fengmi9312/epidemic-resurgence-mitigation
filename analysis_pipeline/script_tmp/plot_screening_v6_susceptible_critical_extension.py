"""Plot the original v6 ensemble and its combined 155-case critical review."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.script_tmp.plot_screening_v6_susceptible_critical_review import (
    BASELINE,
    COORDINATES,
    DIAGNOSTIC_TOLERANCES as FIRST_THRESHOLDS,
    OUTPUT as FIRST_REVIEW,
    PANELS,
    R0_VALUES,
    SAMPLE_COUNT,
    STAGES,
    read_table,
)
from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OUTPUT = owned("outputs/free_screening_susceptible_ensemble/critical_review_v2")
LOG = owned("analysis_pipeline/logs/free_screening_susceptible_ensemble/critical_review_v2")
FIGURE = owned("figures/tmp/screening_v6_susceptible_critical_review_155_comparison.png")
BASELINE_FILES = ("cells_validation.json", "manifest.json", "results.csv.gz", "samples.csv")
REVIEW_FILES = ("audit.csv.gz", "cells_validation.json", "results.csv.gz", "targets.json")
EXTENDED_THRESHOLDS = {"cumulative_infections": (100, .1), "deaths": (100_000, 1)}
R0_2_QUANTILES = (0, .05, .25, .5, .75, .95, 1)


def checked_validation(directory, names):
    validation_path = owned(directory / "validation.json")
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    files = {name: record(directory / name) for name in names}
    if validation["files"] != files or validation["status"] not in {"valid", "valid_with_warnings"} or validation["error_count"] != 0:
        raise ValueError(f"result hashes or validation status differ in {directory.name}")
    return validation, {**files, "validation.json": record(validation_path)}


def verified_sources():
    original, baseline_files = checked_validation(BASELINE, BASELINE_FILES)
    first, first_files = checked_validation(FIRST_REVIEW, REVIEW_FILES)
    combined, combined_files = checked_validation(OUTPUT, REVIEW_FILES)
    row_count = len(PANELS) * len(R0_VALUES) * SAMPLE_COUNT
    if (
        any(validation["rows"] != row_count for validation in (original, first, combined))
        or original["sample_count"] != SAMPLE_COUNT
        or original["r0_values"] != list(R0_VALUES)
        or original["objectives"] != [panel[0] for panel in PANELS]
        or (first["status"], first["target_count"], first["changed_count"]) != ("valid", 127, 127)
        or (combined["status"], combined["target_count"], combined["new_target_count"], combined["prior_changed_count"])
        != ("valid", 155, 28, 127)
        or combined["changed_count"] != 127 + combined["new_changed_count"]
        or not 0 <= combined["new_changed_count"] <= 28
        or first["baseline"] != baseline_files
        or combined["baseline"] != baseline_files
        or combined["prior_review"] != first_files
    ):
        raise ValueError("combined comparison requires both accepted reviews of the same original ensemble")
    cell_validation = json.loads(owned(OUTPUT / "cells_validation.json").read_text(encoding="utf-8"))
    target_plan = json.loads(owned(OUTPUT / "targets.json").read_text(encoding="utf-8"))
    if (
        (cell_validation["status"], cell_validation["error_count"], cell_validation["target_count"]) != ("valid", 0, 28)
        or cell_validation["changed_count"] != combined["new_changed_count"]
        or any(cell_validation[name] != combined[name] for name in ("execution_manifest_sha256", "targets_sha256"))
        or combined["targets_sha256"] != combined_files["targets.json"]["sha256"]
        or (target_plan["target_count"], target_plan["combined_target_count"]) != (28, 155)
        or target_plan["execution_manifest_sha256"] != combined["execution_manifest_sha256"]
        or target_plan["prior_review"] != first_files
    ):
        raise ValueError("new-case target plan and validation gates disagree")
    targets = pd.MultiIndex.from_tuples(
        [tuple(row[name] for name in COORDINATES) for row in target_plan["targets"]], names=COORDINATES,
    ).sort_values()
    return [*baseline_files.values(), *first_files.values(), *combined_files.values()], combined, targets


def target_index(before, thresholds):
    targets = []
    for objective, (scale, threshold) in thresholds.items():
        for key, serialized in before.loc[[objective], "run_best_scores"].items():
            scores = sorted(score for score in json.loads(serialized) if score is not None)
            if len(scores) >= 2 and (scores[1] - scores[0]) * scale > threshold:
                targets.append(key)
    return pd.MultiIndex.from_tuples(targets, names=COORDINATES).sort_values()


def validated_comparison():
    sources, validation, new_plan = verified_sources()
    before = read_table(BASELINE / "results.csv.gz")
    first = read_table(FIRST_REVIEW / "results.csv.gz")
    after = read_table(OUTPUT / "results.csv.gz")
    first_audit = read_table(FIRST_REVIEW / "audit.csv.gz")
    audit = read_table(OUTPUT / "audit.csv.gz")
    expected = pd.MultiIndex.from_product(
        [[panel[0] for panel in PANELS], R0_VALUES, range(SAMPLE_COUNT)], names=COORDINATES,
    ).sort_values()
    if any(not frame.index.equals(expected) or not frame.columns.equals(before.columns) for frame in (before, first, after)):
        raise ValueError("all three result tables must have the same 20,000 coordinates and columns")
    first_targets = target_index(before, FIRST_THRESHOLDS)
    combined_targets = target_index(before, EXTENDED_THRESHOLDS)
    new_targets = combined_targets.difference(first_targets)
    if (
        not first_audit.index.equals(first_targets)
        or not audit.index.equals(combined_targets)
        or first_targets.size != 127
        or combined_targets.size != 155
        or not new_targets.equals(new_plan)
        or new_targets.get_level_values("objective").value_counts().to_dict() != {"cumulative_infections": 12, "deaths": 16}
        or not first_audit.equals(audit.loc[first_targets])
        or not first.loc[first_targets].equals(after.loc[first_targets])
    ):
        raise ValueError("combined review must preserve the first 127 and add the exact 28 newly eligible cases")

    decisions = audit["updated"].astype(str).str.lower()
    if not decisions.isin(("true", "false")).all():
        raise ValueError("audit has an invalid update decision")
    updated = audit.index[decisions == "true"]
    new_updates = updated.intersection(new_targets)
    carried = before.index.difference(updated)
    immutable = ["initial_infections", "initial_deaths", "initial_reff"]
    if (
        (updated.size, new_updates.size) != (validation["changed_count"], validation["new_changed_count"])
        or not before.loc[carried].equals(after.loc[carried])
        or not before[immutable].equals(after[immutable])
    ):
        raise ValueError("combined review must preserve the initial states and leave unaccepted rows unchanged")

    plots, counts, r0_2 = {}, {}, {}
    for objective, field, scale, _, _, _ in PANELS:
        keys = updated[updated.get_level_values("objective") == objective]
        original_values = before.loc[keys, field].to_numpy(dtype=float)
        reviewed_values = after.loc[keys, field].to_numpy(dtype=float)
        if (
            not np.array_equal(original_values, audit.loc[keys, "archive_objective"].to_numpy())
            or not np.array_equal(reviewed_values, audit.loc[keys, "strict_selected_objective"].to_numpy())
            or not np.all(reviewed_values < original_values)
            or not np.all(reviewed_values < audit.loc[keys, "strict_old_objective"].to_numpy())
        ):
            raise ValueError(f"updated {objective} must reflect a lower strictly re-evaluated objective")
        initial = before.loc[objective, field.replace("final_", "initial_")].to_numpy(dtype=float)
        values = np.stack([frame.loc[objective, field].to_numpy(dtype=float) for frame in (before, after)])
        if not np.isfinite(values).all() or np.any(values < initial - 1e-10) or np.any(values > 1 + 1e-10):
            raise ValueError(f"invalid cumulative burden for {objective}")
        plots[objective] = (scale * values).reshape(len(STAGES), len(R0_VALUES), SAMPLE_COUNT)
        counts[objective] = {r0: int((keys.get_level_values("r0") == r0).sum()) for r0 in R0_VALUES}

        first_values = first.loc[(objective, 2), field].to_numpy(dtype=float) * scale
        before_values = plots[objective][0, 0]
        after_values = plots[objective][1, 0]
        r0_2[objective] = {
            "original": np.quantile(before_values, R0_2_QUANTILES).tolist(),
            "first_review": np.quantile(first_values, R0_2_QUANTILES).tolist(),
            "combined_review": np.quantile(after_values, R0_2_QUANTILES).tolist(),
            "new_updates": int((keys.intersection(new_updates).get_level_values("r0") == 2).sum()),
            "largest_combined_decrease": float((before_values - after_values).max()),
            "largest_new_decrease": float((first_values - after_values).max()),
        }
    return sources, validation, plots, counts, r0_2


def render():
    sources, validation, plots, counts, r0_2 = validated_comparison()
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
                "Description": "Final cumulative burdens before and after the combined 155-case critical review.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    if any(record(source["path"]) != source for source in sources):
        raise ValueError("validated comparison inputs changed during plotting")
    path = owned(FIGURE)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(image.getvalue())
    elif path.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing preview has different bytes: {path.name}")

    receipt_path = owned(LOG / "plot_receipt.json")
    receipt = {
        "status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(path), "pixels": pixels,
        "reviewed_count": validation["target_count"], "updated_count": validation["changed_count"],
        "prior_updated_count": validation["prior_changed_count"], "new_updated_count": validation["new_changed_count"],
        "updates_by_objective_r0": counts, "sample_count_per_objective_r0": SAMPLE_COUNT,
        "quantile_order": [0, .25, .5, .75, 1], "quantiles_by_objective_r0": stats,
        "r0_2_quantile_order": list(R0_2_QUANTILES), "r0_2": r0_2,
    }
    if receipt_path.exists():
        saved = json.loads(receipt_path.read_text(encoding="utf-8"))
        if saved != json.loads(json.dumps(receipt)):
            raise FileExistsError(f"existing preview receipt differs: {receipt_path.name}")
    else:
        write_json(receipt_path, receipt)
    return path


if __name__ == "__main__":
    print(render().as_posix())
