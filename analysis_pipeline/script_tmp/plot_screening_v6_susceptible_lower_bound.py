"""Plot the v6 free second-opt ensemble with age-specific susceptible lower bounds."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.script_tmp.plot_screening_v6_susceptible_ensemble import PANELS, R0_VALUES, SAMPLE_COUNT
from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OWNER = "free_screening_susceptible_ensemble/lower_bound_v1"
OUTPUT = owned(f"outputs/{OWNER}")
EXPERIMENT_LOG = owned(f"logs/{OWNER}")
REFERENCES = owned(EXPERIMENT_LOG / "reference_bounds.json")
EXECUTION_MANIFEST = owned(EXPERIMENT_LOG / "execution_manifest.json")
LOG = owned(f"analysis_pipeline/logs/{OWNER}")
FIGURE = owned("figures/tmp/screening_v6_susceptible_lower_bound_final_burden.png")
RECEIPT = owned(LOG / "plot_receipt.json")
DATA_NAMES = ("samples.csv", "manifest.json", "cells_validation.json", "results.csv.gz", "validation.json")
OBJECTIVES = tuple(panel[0] for panel in PANELS)
CASES = tuple((objective, r0) for objective in OBJECTIVES for r0 in R0_VALUES)
KEYS = ("objective", "r0", "sample_id")
AGES = tuple(f"susceptible_{group}" for group in range(8))
INITIAL = ("initial_reff", "initial_infections", "initial_deaths")


def read(path):
    return json.loads(owned(path).read_text(encoding="utf-8"))


def accepted_distributions():
    files = {name: record(OUTPUT / name) for name in DATA_NAMES}
    manifest = read(OUTPUT / "manifest.json")
    cell = read(OUTPUT / "cells_validation.json")
    gate = read(OUTPUT / "validation.json")
    references = record(REFERENCES)
    release_source = record(EXECUTION_MANIFEST)
    execution = read(EXECUTION_MANIFEST)
    runner = record(EXPERIMENT_LOG / "runtime" / "free_screening_susceptible_lower_bound.py")
    if (
        any((check["status"], check["error_count"], check["rows"], check["manifest_sha256"])
            != ("valid", 0, len(CASES) * SAMPLE_COUNT, files["manifest.json"]["sha256"]) for check in (cell, gate))
        or gate["files"] != {name: files[name] for name in DATA_NAMES[:-1]}
        or (gate["sample_count"], gate["r0_values"], gate["objectives"])
            != (SAMPLE_COUNT, list(R0_VALUES), list(OBJECTIVES))
        or [(case["objective"], case["r0"], case["rows"]) for case in cell["cases"]]
            != [(*case, SAMPLE_COUNT) for case in CASES]
        or manifest["sample_table"] != files["samples.csv"]
        or manifest["execution"] != release_source
        or manifest["references"] != references
        or execution["reference_bounds"] != references
        or manifest["runner"] != runner or runner not in execution["runtime_files"]
        or (manifest["status"], manifest["screening_version"], manifest["sample_count"], manifest["r0_values"], manifest["objectives"])
            != ("complete", "v6", SAMPLE_COUNT, list(R0_VALUES), list(OBJECTIVES))
        or type(manifest["sample_seed"]) is not int
    ):
        raise ValueError("a complete validated lower-bound ensemble and its exact sources are required")
    bounds = read(REFERENCES)
    if (
        bounds["status"] != "complete"
        or len(set(bounds["age_labels"])) != len(AGES)
        or [(case["objective"], case["r0"]) for case in bounds["cases"]] != list(CASES)
    ):
        raise ValueError("the reference must describe one eight-age lower bound per objective and R0")
    lower = np.array([case["susceptible"] for case in bounds["cases"]])
    if lower.shape != (len(CASES), len(AGES)) or not np.isfinite(lower).all() or np.any((lower < 0) | (lower > 1)):
        raise ValueError("invalid susceptible lower bounds")

    roster = pd.MultiIndex.from_product((OBJECTIVES, R0_VALUES, range(SAMPLE_COUNT)), names=KEYS)
    samples = pd.read_csv(OUTPUT / "samples.csv", usecols=[*KEYS, "draw_index", *INITIAL, *AGES], float_precision="round_trip")
    results = pd.read_csv(OUTPUT / "results.csv.gz", usecols=[*KEYS, *INITIAL, "final_infections", "final_deaths"], float_precision="round_trip")
    samples = samples.set_index(list(KEYS)).sort_index()
    results = results.set_index(list(KEYS)).sort_index()
    if not samples.index.equals(roster) or not results.index.equals(roster):
        raise ValueError("every objective and R0 must contain each of the 1,000 sample IDs exactly once")
    ages = samples[list(AGES)].to_numpy().reshape(len(CASES), SAMPLE_COUNT, len(AGES))
    draws = samples["draw_index"].to_numpy().reshape(len(CASES), SAMPLE_COUNT)
    initial = samples[list(INITIAL)].to_numpy()
    if (
        not np.isfinite(ages).all() or np.any((ages < lower[:, None, :]) | (ages > 1))
        or any(len(np.unique(case, axis=0)) != SAMPLE_COUNT for case in ages)
        or not np.issubdtype(draws.dtype, np.integer) or np.any(draws <= 0) or np.any(np.diff(draws, axis=1) <= 0)
        or not np.isfinite(initial).all() or np.any(initial[:, 0] <= 1)
        or np.any((initial[:, 1:] < 0) | (initial[:, 1:] > 1))
    ):
        raise ValueError("a synchronized initial profile violates the lower-bound sampling rule")
    np.testing.assert_allclose(results[list(INITIAL)].to_numpy(), initial, rtol=0, atol=1e-12)
    final_burdens = results[["final_infections", "final_deaths"]].to_numpy()
    if not np.isfinite(final_burdens).all() or np.any((final_burdens < initial[:, 1:] - 1e-10) | (final_burdens > 1 + 1e-10)):
        raise ValueError("a cumulative final burden is outside its initial-to-total range")
    series = {
        objective: (scale * results.loc[objective, field].to_numpy()).reshape(len(R0_VALUES), SAMPLE_COUNT)
        for objective, field, scale, *_ in PANELS
    }
    return [*files.values(), references, release_source, runner], gate, series


def render():
    sources, gate, series = accepted_distributions()
    cache = owned(LOG / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    stats = {}
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": .8}):
        figure, axes = plt.subplots(1, 2, figsize=(9.2, 3.65), layout="constrained")
        try:
            for axis, (objective, _, _, label, color, bin_width) in zip(axes, PANELS, strict=True):
                values = series[objective]
                lower = np.floor(values.min() / bin_width) * bin_width
                upper = max(lower + bin_width, np.ceil(values.max() / bin_width) * bin_width)
                stats[objective] = {
                    str(r0): empirical_violin(axis, r0, group, SAMPLE_COUNT, color, .39, bin_width, bounds=(lower, upper))
                    for r0, group in zip(R0_VALUES, values, strict=True)
                }
                axis.set(xlabel=r"Baseline $R_0$", ylabel=label, xlim=(1.48, 11.52), xticks=R0_VALUES)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
                axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#E2E8EE", linewidth=.65)
                axis.spines[["top", "right"]].set_visible(False)
                axis.tick_params(length=3, width=.7, color="#536170", pad=4)
            image = io.BytesIO()
            figure.savefig(image, format="png", dpi=300, facecolor="white", metadata={
                "Description": "V6 free second-opt final burdens over 1,000 lower-bounded susceptible profiles per objective and baseline R0.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    if any(record(item["path"]) != item for item in sources):
        raise ValueError("accepted ensemble inputs changed during plotting")
    if not FIGURE.exists():
        with owned(FIGURE).open("xb") as stream:
            stream.write(image.getvalue())
    elif FIGURE.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing preview differs: {FIGURE}")
    receipt = {
        "status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(FIGURE), "pixels": pixels,
        "sample_count_per_objective_r0": SAMPLE_COUNT, "r0": list(R0_VALUES),
        "quantile_order": [0, .25, .5, .75, 1], "quantiles_by_objective_r0": stats,
        "search_disagreement_count": gate["search_disagreement_count"],
    }
    if RECEIPT.exists():
        if read(RECEIPT) != receipt:
            raise FileExistsError(f"existing plot receipt differs: {RECEIPT}")
    else:
        write_json(RECEIPT, receipt)
    return FIGURE


if __name__ == "__main__":
    print(render().as_posix())
