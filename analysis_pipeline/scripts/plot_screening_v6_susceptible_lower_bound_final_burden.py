"""Plot the final-burden distributions from the accepted lower-bound review."""

import io
import os

import numpy as np
from PIL import Image

from analysis_pipeline.script_tmp.plot_screening_v6_susceptible_lower_bound_review import (
    EXPERIMENT_LOG,
    LOG,
    STAGES,
    read,
    validated_comparison,
)
from analysis_pipeline.scripts.plot_screening_v6_susceptible_final_burden import PANELS, R0_VALUES, SAMPLE_COUNT
from analysis_pipeline.scripts.screening_susceptibility import empirical_violin
from experiments.screening_transition_examples.run import owned, record, write_json


FIGURE = owned("figures/plots/screening_v6_susceptible_ensemble/screening_v6_susceptible_lower_bound_final_burden.png")
COMPLETION = owned(EXPERIMENT_LOG / "completion.json")
RECEIPT = owned(LOG / "supplementary_plot_receipt.json")
PIXELS = (2760, 1095)


def render():
    sources, validation, distributions, counts = validated_comparison()
    completion = read(COMPLETION)
    if (
        completion["phase"] != "complete"
        or completion["validation"] != validation
        or completion["plot_sources"] != sources
        or len(completion["accounting"]["records"]) != 15
        or any((task["State"], task["ExitCode"]) != ("COMPLETED", "0:0") for task in completion["accounting"]["records"].values())
    ):
        raise ValueError("the supplementary figure requires the completed lower-bound review delivery")
    sources.append(record(COMPLETION))

    cache = owned(LOG / "matplotlib")
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    image = io.BytesIO()
    quantiles = {}
    reviewed_index, = (index for index, (stage, _, _) in enumerate(STAGES) if stage == "After review")
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": .8, "savefig.bbox": None}):
        figure, axes = plt.subplots(1, 2, figsize=(9.2, 3.65), layout="constrained")
        try:
            for axis, (objective, _, _, label, color, bin_width) in zip(axes, PANELS, strict=True):
                values = distributions[objective][reviewed_index]
                lower = np.floor(values.min() / bin_width) * bin_width
                upper = max(lower + bin_width, np.ceil(values.max() / bin_width) * bin_width)
                quantiles[objective] = {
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
            figure.savefig(image, format="png", dpi=300, facecolor="white", metadata={
                "Description": "Final cumulative burdens from the v6 lower-bound susceptible ensemble after the 317-case strict review.",
            })
        finally:
            plt.close(figure)

    image.seek(0)
    with Image.open(image) as png:
        if png.size != PIXELS:
            raise ValueError(f"expected supplementary canvas {PIXELS}, got {png.size}")
        png.verify()
    if any(record(item["path"]) != item for item in sources):
        raise ValueError("accepted lower-bound review inputs changed during rendering")
    if FIGURE.exists():
        if FIGURE.read_bytes() != image.getvalue():
            raise FileExistsError(f"existing supplementary figure differs: {FIGURE}")
    else:
        with owned(FIGURE).open("xb") as stream:
            stream.write(image.getvalue())
    receipt = {"status": "complete", "sources": sources, "plotter": record(__file__), "figure": record(FIGURE),
               "pixels": list(PIXELS), "r0": list(R0_VALUES), "sample_count_per_objective_r0": SAMPLE_COUNT,
               "reviewed_count": validation["target_count"], "updated_count": validation["changed_count"], **counts,
               "quantile_order": [0, .25, .5, .75, 1], "quantiles_by_objective_r0": quantiles}
    if RECEIPT.exists():
        if read(RECEIPT) != receipt:
            raise FileExistsError(f"existing supplementary figure receipt differs: {RECEIPT}")
    else:
        write_json(RECEIPT, receipt)
    return FIGURE


if __name__ == "__main__":
    print(render().as_posix())
