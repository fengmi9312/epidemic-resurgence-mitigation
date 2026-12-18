"""Plot the validated v6 free second-opt susceptible ensemble by baseline R0."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OUTPUT = owned("outputs/free_screening_susceptible_ensemble/v1")
LOG = owned("analysis_pipeline/logs/free_screening_susceptible_ensemble/v1")
FIGURE = owned("figures/tmp/screening_v6_susceptible_ensemble_final_burden.png")
R0_VALUES = tuple(range(2, 12))
SAMPLE_COUNT = 1_000
PANELS = (
    ("cumulative_infections", "final_infections", 100, "Final cumulative infections\n(% of population)", "#216C8F", 1),
    ("deaths", "final_deaths", 100_000, "Final cumulative deaths\n(per 100,000 population)", "#925136", 10),
)


def _validated_distributions():
    validation_path = owned(OUTPUT / "validation.json")
    validation_source = record(validation_path)
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    row_count = len(PANELS) * len(R0_VALUES) * SAMPLE_COUNT
    if (
        validation["status"] not in {"valid", "valid_with_warnings"}
        or validation["error_count"] != 0
        or validation["rows"] != row_count
        or validation["sample_count"] != SAMPLE_COUNT
        or validation["r0_values"] != list(R0_VALUES)
        or validation["objectives"] != [panel[0] for panel in PANELS]
    ):
        raise ValueError("require a validated, complete 20,000-row v6 susceptible ensemble")

    sources = [validation_source]
    for name in ("samples.csv", "results.csv.gz", "manifest.json"):
        artifact = record(OUTPUT / name)
        if validation["files"][name] != artifact:
            raise ValueError(f"validated ensemble changed: {name}")
        sources.append(artifact)

    sample_ids = pd.read_csv(owned(OUTPUT / "samples.csv"), usecols=["sample_id"])["sample_id"]
    if not np.array_equal(sample_ids.sort_values().to_numpy(), np.arange(SAMPLE_COUNT)):
        raise ValueError("susceptible profile IDs differ from the accepted sample roster")
    expected = pd.MultiIndex.from_product(
        [[panel[0] for panel in PANELS], R0_VALUES, sample_ids.sort_values()], names=["objective", "r0", "sample_id"],
    ).sort_values()
    fields = [*expected.names, "initial_infections", "initial_deaths", "final_infections", "final_deaths"]
    results = pd.read_csv(owned(OUTPUT / "results.csv.gz"), usecols=fields, float_precision="round_trip")
    results = results.set_index(expected.names).sort_index()
    if not results.index.equals(expected):
        raise ValueError("the same 1,000 profiles must appear exactly once for each objective and R0")

    series = {}
    for objective, field, scale, _, _, _ in PANELS:
        selected = results.loc[objective]
        initial = selected[field.replace("final_", "initial_")].to_numpy(dtype=float)
        final = selected[field].to_numpy(dtype=float)
        if (
            not np.isfinite(initial).all() or not np.isfinite(final).all()
            or np.any(initial < 0) or np.any(final < initial - 1e-10) or np.any(final > 1 + 1e-10)
        ):
            raise ValueError(f"invalid cumulative burden for {objective}")
        series[objective] = (scale * final).reshape(len(R0_VALUES), SAMPLE_COUNT)
    return sources, validation, series


def render():
    """Write the two-panel preview and its input and figure hashes."""
    sources, validation, series = _validated_distributions()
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
                stats[objective] = {}
                for r0, distribution in zip(R0_VALUES, values, strict=True):
                    stats[objective][r0] = empirical_violin(axis, r0, distribution, SAMPLE_COUNT, color, .39, bin_width, bounds=(lower, upper))
                axis.set(xlabel=r"Baseline $R_0$", ylabel=label, xlim=(1.48, 11.52), xticks=R0_VALUES)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
                axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#E2E8EE", linewidth=.65)
                axis.spines[["top", "right"]].set_visible(False)
                axis.tick_params(length=3, width=.7, color="#536170", pad=4)
            image = io.BytesIO()
            figure.savefig(image, format="png", dpi=300, facecolor="white", metadata={
                "Description": "V6 screening free second-opt epidemic burdens over 1,000 shared susceptible profiles per R0 and objective.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    for source in sources:
        if record(source["path"]) != source:
            raise ValueError("validated ensemble inputs changed during plotting")
    path = owned(FIGURE)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(image.getvalue())
    elif path.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing preview has different bytes: {path.name}")

    receipt_path = owned(LOG / "plot_receipt.json")
    receipt = {"status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(path), "pixels": pixels,
               "sample_count_per_objective_r0": SAMPLE_COUNT, "r0": list(R0_VALUES),
               "quantile_order": [0, .25, .5, .75, 1], "quantiles_by_objective_r0": stats,
               "search_disagreement_count": validation.get("search_disagreement_count", 0)}
    if receipt_path.exists():
        saved = json.loads(receipt_path.read_text(encoding="utf-8"))
        if saved != json.loads(json.dumps(receipt)):
            raise FileExistsError(f"existing preview receipt differs: {receipt_path.name}")
    else:
        write_json(receipt_path, receipt)
    return path


if __name__ == "__main__":
    print(render().as_posix())
