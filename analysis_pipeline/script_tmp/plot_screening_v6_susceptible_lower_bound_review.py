"""Compare the lower-bound ensemble before and after the 317-case screening review."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.script_tmp import plot_screening_v6_susceptible_lower_bound as baseline
from analysis_pipeline.script_tmp.plot_screening_v6_susceptible_critical_review import STAGES, read_table
from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OWNER = "free_screening_susceptible_ensemble/lower_bound_review_v1"
OUTPUT = owned(f"outputs/{OWNER}")
EXPERIMENT_LOG = owned(f"logs/{OWNER}")
EXECUTION_MANIFEST = owned(EXPERIMENT_LOG / "execution_manifest.json")
LOG = owned(f"analysis_pipeline/logs/{OWNER}")
FIGURE = owned("figures/tmp/screening_v6_susceptible_lower_bound_review_comparison.png")
RECEIPT = owned(LOG / "plot_receipt.json")
DATA_NAMES = ("targets.json", "cells_validation.json", "audit.csv.gz", "results.csv.gz", "validation.json")
TARGET_COUNTS = {"cumulative_infections": 200, "deaths": 117}
TARGET_COUNT = sum(TARGET_COUNTS.values())
ROW_COUNT = len(baseline.CASES) * baseline.SAMPLE_COUNT
THRESHOLDS = {"cumulative_infections": .1, "deaths": 1.}
RATE_FIELDS = ["screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus"]
read = baseline.read


def verified_baseline(execution):
    files = {name: record(baseline.OUTPUT / name) for name in baseline.DATA_NAMES}
    gate = read(baseline.OUTPUT / "validation.json")
    completion_path = owned(baseline.EXPERIMENT_LOG / "completion.json")
    completion = read(completion_path)
    pins = {item["path"]: item for item in execution["baseline_files"]}
    if (
        (gate["status"], gate["error_count"], gate["rows"]) != ("valid", 0, ROW_COUNT)
        or gate["files"] != {name: files[name] for name in baseline.DATA_NAMES[:-1]}
        or completion["phase"] != "complete" or completion["validation"] != gate
        or any(item not in completion["files"] or pins.get(item["path"]) != item for item in files.values())
    ):
        raise ValueError("the review baseline differs from the immutable accepted lower-bound run")
    return files, record(completion_path)


def check_gates(gate, cells, execution_sha, targets_sha, baseline_files):
    expected = ("valid", 0, TARGET_COUNT, execution_sha, targets_sha)
    if (
        any((check["status"], check["error_count"], check["target_count"],
             check["execution_manifest_sha256"], check["targets_sha256"]) != expected for check in (gate, cells))
        or gate["rows"] != ROW_COUNT or type(gate["changed_count"]) is not int
        or not 0 <= gate["changed_count"] == cells["changed_count"] <= TARGET_COUNT
        or gate["baseline"] != baseline_files
        or set(gate["files"]) != set(DATA_NAMES[:-1])
    ):
        raise ValueError("both zero-error review gates must bind the exact baseline, targets and results")


def expected_targets(before):
    targets = []
    counts = dict.fromkeys(TARGET_COUNTS, 0)
    for objective, field, scale, *_ in baseline.PANELS:
        for (_, r0, sample), row in before.loc[[objective]].iterrows():
            scores = sorted(score for score in json.loads(row["run_best_scores"]) if score is not None)
            if len(scores) < 2:
                continue
            gap = scale * (scores[1] - scores[0])
            if gap > THRESHOLDS[objective]:
                if row["search_agreement"] or not np.isclose(scores[0], row[field], rtol=0, atol=1e-11):
                    raise ValueError(f"the archived score and restart evidence differ for {(objective, r0, sample)}")
                targets.append({"objective": objective, "r0": r0, "sample_id": sample, "restart_gap_chart_units": gap,
                                "archive_objective": row[field], "incumbent_rates": row[RATE_FIELDS].tolist()})
                counts[objective] += 1
    if counts != TARGET_COUNTS:
        raise ValueError(f"expected precisely 200 infection and 117 death review targets, found {counts}")
    return targets


def check_decisions(before, after, audit, updated):
    dynamic = {"post_withdrawal_reff", "screening_total", "on_infections", "final_infections", "on_deaths", "final_deaths", *RATE_FIELDS}
    immutable = [name for name in before.columns if name not in dynamic]
    if list(after.columns) != list(before.columns) or not before[immutable].equals(after[immutable]):
        raise ValueError("review changed the result schema, initial conditions or original search evidence")
    unchanged = before.index.difference(updated)
    if not before.loc[unchanged].equals(after.loc[unchanged]):
        raise ValueError("an unadopted original result changed")
    fields = {panel[0]: panel[1] for panel in baseline.PANELS}
    for key, row in audit.iterrows():
        field = fields[key[0]]
        old_rates = json.loads(row["old_rates"])
        new_rates = json.loads(row["new_rates"])
        evidence = json.loads(row["search"])
        old_scores = evidence["incumbent_scores"]
        new_scores = evidence["selected_scores"]
        nominal = before.at[key, field]
        margin = evidence["numerical_margin"]
        branches = evidence["branches"]
        if (
            len(old_scores) != 2 or len(new_scores) != 2
            or not np.isfinite([*old_scores, *new_scores, margin]).all()
            or margin < 1e-12
            or set(branches) != {"subcritical", "supercritical"}
            or any(not branch["verified"] for branch in branches.values())
            or old_rates != before.loc[key, RATE_FIELDS].tolist()
            or new_rates != after.loc[key, RATE_FIELDS].tolist()
        ):
            raise ValueError(f"audit decision lacks the required policy and replay evidence: {key}")
        adopted = key in updated
        if adopted != (max(new_scores) + margin < min(*old_scores, nominal)):
            raise ValueError(f"adoption does not match the strict improvement rule: {key}")
        np.testing.assert_allclose(
            [row["archive_objective"], row["strict_old_objective"], row["strict_selected_objective"], row["final_improvement"]],
            [nominal, old_scores[-1], new_scores[-1], old_scores[-1] - new_scores[-1]],
            rtol=0, atol=5e-14, err_msg=f"audit scores differ at {key}",
        )
        if adopted and (after.at[key, field] != row["strict_selected_objective"]
                        or after.at[key, "post_withdrawal_reff"] != row["new_reff"] or after.at[key, field] >= nominal):
            raise ValueError(f"a reviewed final objective did not strictly decrease as recorded: {key}")


def validated_comparison():
    execution_source = record(EXECUTION_MANIFEST)
    baseline_files, baseline_completion = verified_baseline(read(EXECUTION_MANIFEST))
    files = {name: record(OUTPUT / name) for name in DATA_NAMES}
    validation = read(OUTPUT / "validation.json")
    cells = read(OUTPUT / "cells_validation.json")
    targets_plan = read(OUTPUT / "targets.json")
    check_gates(validation, cells, execution_source["sha256"], files["targets.json"]["sha256"], baseline_files)
    if validation["files"] != {name: files[name] for name in DATA_NAMES[:-1]} or (
        targets_plan["status"], targets_plan["target_count"], targets_plan["execution_manifest_sha256"], targets_plan["baseline"]
    ) != ("complete", TARGET_COUNT, execution_source["sha256"], baseline_files):
        raise ValueError("local review files or selected targets disagree with their validation records")
    before = read_table(baseline.OUTPUT / "results.csv.gz")
    after = read_table(OUTPUT / "results.csv.gz")
    audit = read_table(OUTPUT / "audit.csv.gz")
    expected = pd.MultiIndex.from_product((baseline.OBJECTIVES, baseline.R0_VALUES, range(baseline.SAMPLE_COUNT)), names=baseline.KEYS)
    if not before.index.equals(expected) or not after.index.equals(expected):
        raise ValueError("both ensembles must contain exactly 1,000 shared coordinates per objective and R0")
    targets = expected_targets(before)
    keys = pd.MultiIndex.from_tuples([tuple(target[name] for name in baseline.KEYS) for target in targets], names=baseline.KEYS)
    if targets_plan["targets"] != targets or not audit.index.equals(keys):
        raise ValueError("the audit and target plan must equal the declared set of archive restart gaps")
    np.testing.assert_array_equal(audit["restart_gap_chart_units"].to_numpy(), [target["restart_gap_chart_units"] for target in targets])
    decisions = audit["updated"].astype(str).str.lower()
    if not decisions.isin(("true", "false")).all():
        raise ValueError("audit update decisions must be Boolean")
    updated = audit.index[decisions == "true"]
    if len(updated) != validation["changed_count"]:
        raise ValueError("audit update count differs from the scientific gates")
    check_decisions(before, after, audit, updated)

    plots = {}
    for objective, field, scale, *_ in baseline.PANELS:
        initial = before.loc[objective, field.replace("final_", "initial_")].to_numpy()
        values = np.stack([frame.loc[objective, field].to_numpy() for frame in (before, after)])
        if not np.isfinite(values).all() or np.any(values < initial - 1e-10) or np.any(values > 1 + 1e-10):
            raise ValueError(f"invalid cumulative burden for {objective}")
        plots[objective] = (scale * values).reshape(len(STAGES), len(baseline.R0_VALUES), baseline.SAMPLE_COUNT)
    counts = {
        name: {
            objective: {str(r0): int(((index.get_level_values("objective") == objective)
                                     & (index.get_level_values("r0") == r0)).sum()) for r0 in baseline.R0_VALUES}
            for objective in baseline.OBJECTIVES
        }
        for name, index in (("targets_by_objective_r0", keys), ("updates_by_objective_r0", updated))
    }
    sources = [*baseline_files.values(), baseline_completion, execution_source, *files.values()]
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
            for axis, (objective, _, _, label, _, bin_width) in zip(axes, baseline.PANELS, strict=True):
                values = plots[objective]
                lower = np.floor(values.min() / bin_width) * bin_width
                upper = max(lower + bin_width, np.ceil(values.max() / bin_width) * bin_width)
                stats[objective] = {
                    stage: {
                        str(r0): empirical_violin(axis, r0 + offset, group, baseline.SAMPLE_COUNT, color, .16,
                                                 bin_width, bounds=(lower, upper))
                        for r0, group in zip(baseline.R0_VALUES, groups, strict=True)
                    }
                    for (stage, color, offset), groups in zip(STAGES, values, strict=True)
                }
                axis.set(xlabel=r"Baseline $R_0$", ylabel=label, xlim=(1.49, 11.51), xticks=baseline.R0_VALUES)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
                axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#E2E8EE", linewidth=.65)
                axis.spines[["top", "right"]].set_visible(False)
                axis.tick_params(length=3, width=.7, color="#536170", pad=4)
            figure.legend(handles=[Patch(facecolor=color, alpha=.65, label=stage) for stage, color, _ in STAGES],
                          loc="outside upper center", ncol=2, frameon=False)
            image = io.BytesIO()
            figure.savefig(image, format="png", dpi=300, facecolor="white", metadata={
                "Description": "Final burdens before and after re-review of 317 cases in the v6 susceptible lower-bound ensemble.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    if any(record(item["path"]) != item for item in sources):
        raise ValueError("the reviewed ensemble changed during plotting")
    if not FIGURE.exists():
        with owned(FIGURE).open("xb") as stream:
            stream.write(image.getvalue())
    elif FIGURE.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing review preview differs: {FIGURE}")
    receipt = {
        "status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(FIGURE), "pixels": pixels,
        "reviewed_count": TARGET_COUNT, "updated_count": validation["changed_count"], **counts,
        "sample_count_per_objective_r0": baseline.SAMPLE_COUNT, "quantile_order": [0, .25, .5, .75, 1],
        "quantiles_by_objective_r0": stats,
    }
    if RECEIPT.exists():
        if read(RECEIPT) != receipt:
            raise FileExistsError(f"existing review plot receipt differs: {RECEIPT}")
    else:
        write_json(RECEIPT, receipt)
    return FIGURE


if __name__ == "__main__":
    print(render().as_posix())
