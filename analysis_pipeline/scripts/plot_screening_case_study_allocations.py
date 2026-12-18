"""Plot the two saved age-screening allocations in the R0=3 case study."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
os.environ["MPLCONFIGDIR"] = str(ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


RESULT_ROOT = ROOT / "outputs" / "screening_case_study"
OUTPUT = ROOT / "figures" / "plots" / "framework_illustration" / "screening_case_study_allocations.png"
RATE_COLUMNS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")
AGE_LABELS = ("0–19", "20–39", "40–59", "60+")


def render(dpi: int = 300) -> Path:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    policies = pd.read_csv(RESULT_ROOT / "policies.csv")
    metadata = json.loads((RESULT_ROOT / "metadata.json").read_text(encoding="utf-8"))
    required = {"policy_id", "screening_total", *RATE_COLUMNS}
    if required.difference(policies.columns) or policies["policy_id"].duplicated().any():
        raise ValueError("case-study policies are missing required unique allocations")
    if metadata.get("study") != "screening_case_study" or metadata.get("profile") != "v6" or not np.isclose(metadata.get("r0"), 3.0):
        raise ValueError("case-study metadata do not identify the expected R0=3 v6 study")
    selected = policies.set_index("policy_id").reindex(("first_opt", "second_opt"))
    weights = np.asarray(metadata["screening_resource_weights"], dtype=float)
    rates = selected.loc[:, RATE_COLUMNS].to_numpy(dtype=float)
    totals = selected["screening_total"].to_numpy(dtype=float)
    if selected[[*RATE_COLUMNS, "screening_total"]].isna().any().any() or weights.shape != (4,) or not np.isfinite(weights).all() or not np.isclose(weights.sum(), 1.0):
        raise ValueError("case-study allocation or population weights are incomplete")
    if not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)) or not np.allclose(rates @ weights, totals, atol=1e-9, rtol=0):
        raise ValueError("saved screening allocations violate bounds or their weighted totals")
    if not np.allclose(totals, 0.25, atol=1e-9, rtol=0):
        raise ValueError("case-study allocations do not have the expected 25% screening total")

    allocation = 100 * rates * weights
    ages = np.arange(4)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "axes.labelsize": 6.5, "axes.linewidth": 0.65, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 5.5})
    figure, axes = plt.subplots(1, 2, figsize=(2.16, 1.28), sharex=True)
    figure.subplots_adjust(left=0.14, right=0.92, bottom=0.27, top=0.83, wspace=0.46)
    for axis, values, title, color in zip(axes, allocation, ("On-intervention optimized", "Post-withdrawal optimized"), ("#0072B2", "#D55E00")):
        axis.barh(ages, values, height=0.62, color=color)
        axis.set_xlim(0, 15)
        axis.set_xticks((0, 5, 10, 15))
        axis.set_yticks(ages, AGE_LABELS)
        axis.set_ylim(3.5, -0.5)
        axis.set_title(title, loc="center", color=color, fontsize=5.1, pad=2)
        axis.tick_params(length=2, width=0.6, pad=1, labelsize=5.2)
        axis.spines[["top", "right"]].set_visible(False)
    figure.supxlabel("Screening allocation (% of population)", y=0.055, fontsize=5.8)
    if not OUTPUT.parent.resolve().is_relative_to((ROOT / "figures").resolve()):
        raise ValueError("figure output must remain inside the repository figures directory")
    figure.savefig(OUTPUT, dpi=dpi, facecolor="white", metadata={"Description": "R0=3 case-study NPI-on and NPI-off four-age allocations in side-by-side panels with horizontal bars; bars are screening intensity times age population share."})
    plt.close(figure)
    return OUTPUT


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    print(render(args.dpi).relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
