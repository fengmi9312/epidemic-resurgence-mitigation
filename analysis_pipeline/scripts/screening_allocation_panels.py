"""Render recorded age allocations below the screening time trajectories."""
from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from experiments.screening_transition_examples.run import owned, record


SCREENING_AGE_LABELS = ("0–19", "20–39", "40–59", "60+")
TIME_FIGURE_SIZE = (1.6 * 3.5 / 3, 1.6)
TIME_FIGURE_DPI = 720
TIME_CURVE_BOUNDS = (.20, .51, .76, .43)


@dataclass(frozen=True)
class AgeAllocation:
    age_labels: tuple[str, ...]
    fractions: tuple[float, ...]

    def __post_init__(self):
        values = np.asarray(self.fractions)
        if not self.age_labels or len(self.age_labels) != len(values) or not np.isfinite(values).all() or np.any(values < 0) or np.any(values > 1):
            raise ValueError("invalid recorded age allocation")


def add_allocation_panel(fig, allocation, *, ylabel, color):
    percentages = 100 * np.asarray(allocation.fractions)
    upper = max(20, float(20 * np.ceil(np.max(percentages) / 20)))
    panel = fig.add_axes((.20, .12, .76, .22))
    bars = panel.bar(np.arange(len(percentages)), percentages, width=.68, color=color)
    panel.set(xlabel="Age (years)", ylabel=ylabel, ylim=(0, upper))
    panel.set_xticks(np.arange(len(percentages)), allocation.age_labels)
    panel.set_yticks([0, upper / 2, upper])
    panel.tick_params(labelsize=4.0, length=.8, width=.23, pad=.8)
    panel.xaxis.label.set_size(4.8); panel.yaxis.label.set_size(4.8)
    panel.xaxis.labelpad = 1; panel.yaxis.labelpad = 1
    panel.spines[["top", "right"]].set_visible(False)
    for spine in panel.spines.values():
        spine.set_linewidth(.23)
    return {"age_labels": list(allocation.age_labels), "fractions": list(allocation.fractions), "bar_heights_percent": [bar.get_height() for bar in bars], "ylabel": ylabel, "ylim": list(panel.get_ylim()), "yticks": panel.get_yticks().tolist(), "bounds_in_figure": list(panel.get_position().bounds), "normalized_to_sum_100": False}


def write_allocation_csv(path, allocation):
    path = owned(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("age_group_years", "allocation_fraction", "allocation_percent"))
        writer.writerows((label, value, 100 * value) for label, value in zip(allocation.age_labels, allocation.fractions, strict=True))
    return record(path)
