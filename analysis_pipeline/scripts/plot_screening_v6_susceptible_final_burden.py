"""Plot final burdens from the accepted 155-case susceptible ensemble review."""

import io
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


OUTPUT = owned("outputs/free_screening_susceptible_ensemble/critical_review_v2")
COMPLETION = owned("logs/free_screening_susceptible_ensemble/critical_review_v2/completion.json")
LOG = owned("analysis_pipeline/logs/free_screening_susceptible_ensemble/critical_review_v2")
FIGURE = owned("figures/plots/screening_v6_susceptible_ensemble/screening_v6_susceptible_ensemble_final_burden.png")
R0_VALUES = tuple(range(2, 12))
SAMPLE_COUNT = 1000
PANELS = (
    ("cumulative_infections", "final_infections", 100, "Final cumulative infections\n(% of population)", "#216C8F", 1),
    ("deaths", "final_deaths", 100_000, "Final cumulative deaths\n(per 100,000 population)", "#925136", 10),
)


def accepted_distributions():
    gate_path = owned(OUTPUT / "validation.json")
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    completion = json.loads(owned(COMPLETION).read_text(encoding="utf-8"))
    files = {name: record(OUTPUT / name) for name in ("results.csv.gz", "audit.csv.gz", "cells_validation.json", "targets.json")}
    cells = json.loads(owned(OUTPUT / "cells_validation.json").read_text(encoding="utf-8"))
    if (
        (gate["status"], gate["error_count"], gate["rows"], gate["target_count"], gate["changed_count"]) != ("valid", 0, 20_000, 155, 155)
        or (cells["status"], cells["error_count"], cells["target_count"], cells["changed_count"]) != ("valid", 0, 28, 28)
        or gate["files"] != files
        or completion["phase"] != "complete"
        or completion["validation"] != gate
        or any(item not in completion["files"] for item in (*files.values(), record(gate_path)))
    ):
        raise ValueError("the supplementary figure requires the accepted combined 155-case review")

    keys = ["objective", "r0", "sample_id"]
    expected = pd.MultiIndex.from_product([[panel[0] for panel in PANELS], R0_VALUES, range(SAMPLE_COUNT)], names=keys).sort_values()
    fields = [*keys, "initial_infections", "final_infections", "initial_deaths", "final_deaths"]
    results = pd.read_csv(owned(OUTPUT / "results.csv.gz"), usecols=fields, float_precision="round_trip").set_index(keys).sort_index()
    if not results.index.equals(expected):
        raise ValueError("expected the same 1,000 initial profiles per reproduction number and objective")

    distributions = {}
    for objective, field, scale, _, _, _ in PANELS:
        panel = results.loc[objective]
        initial = panel[field.replace("final_", "initial_")].to_numpy(dtype=float)
        values = panel[field].to_numpy(dtype=float)
        if not np.isfinite(initial).all() or not np.isfinite(values).all() or np.any((initial < 0) | (values < initial - 1e-10) | (values > 1)):
            raise ValueError(f"invalid reviewed final burden for {objective}")
        distributions[objective] = (scale * values).reshape(len(R0_VALUES), SAMPLE_COUNT)
    return [record(COMPLETION), record(gate_path), *files.values()], distributions


def render():
    sources, distributions = accepted_distributions()
    cache = owned(LOG / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    quantiles = {}
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": .8}):
        figure, axes = plt.subplots(1, 2, figsize=(9.2, 3.65), layout="constrained")
        try:
            for axis, (objective, _, _, label, color, bin_width) in zip(axes, PANELS, strict=True):
                values = distributions[objective]
                bounds = (np.floor(values.min() / bin_width) * bin_width, np.ceil(values.max() / bin_width) * bin_width)
                quantiles[objective] = {
                    str(r0): empirical_violin(axis, r0, group, SAMPLE_COUNT, color, .39, bin_width, bounds=bounds)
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
                "Description": "Final cumulative burdens for the accepted v6 free second-opt ensemble after the combined 155-case review.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        pixels = list(png.size)
        png.verify()
    if any(record(item["path"]) != item for item in sources):
        raise ValueError("accepted ensemble inputs changed during rendering")
    path = owned(FIGURE)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(image.getvalue())
    elif path.read_bytes() != image.getvalue():
        raise FileExistsError(f"existing supplementary figure differs: {path.name}")

    receipt_path = owned(LOG / "supplementary_plot_receipt.json")
    receipt = {"status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(path),
               "pixels": pixels, "r0": list(R0_VALUES), "sample_count_per_objective_r0": SAMPLE_COUNT,
               "reviewed_count": 155, "updated_count": 155, "quantile_order": [0, .25, .5, .75, 1],
               "quantiles_by_objective_r0": quantiles}
    if receipt_path.exists():
        if json.loads(receipt_path.read_text(encoding="utf-8")) != receipt:
            raise FileExistsError(f"existing supplementary figure receipt differs: {receipt_path.name}")
    else:
        write_json(receipt_path, receipt)
    return path


if __name__ == "__main__":
    print(render().as_posix())
