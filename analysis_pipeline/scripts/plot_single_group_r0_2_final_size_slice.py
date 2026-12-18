"""Plot the validated R0=2 final-size slice from the single-group grid."""

from __future__ import annotations

import argparse
from pathlib import Path

from analysis_pipeline.scripts.plot_single_group_final_state_grid import FIGURES_ROOT, PROJECT_ROOT, RESULT_ROOT, _load_grid

import matplotlib.pyplot as plt
import numpy as np


BASELINE_R0 = 2.0
DEFAULT_OUTPUT = FIGURES_ROOT / "plots" / "resurgence_illustration" / "single_group_r0_2_final_size_slice.png"


def render(result_root: Path = RESULT_ROOT, output: Path = DEFAULT_OUTPUT, dpi: int = 300) -> Path:
    data = _load_grid(result_root.resolve())
    rows = data.loc[np.isclose(data["base_r0"], BASELINE_R0, rtol=0.0, atol=1e-12)].sort_values("control_strength")
    if len(rows) != 101 or not np.allclose(rows["control_strength"], np.linspace(0.0, 1.0, 101), rtol=0.0, atol=1e-12):
        raise ValueError("validated grid does not contain the complete R0=2 slice")

    reduction = 100.0 * rows["control_strength"].to_numpy(dtype=float)
    first_final = 100.0 * rows["first_final_fraction"].to_numpy(dtype=float)
    second_final = 100.0 * rows["second_final_fraction"].to_numpy(dtype=float)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 8.0, "xtick.labelsize": 7.2, "ytick.labelsize": 7.2})
    fig, axis = plt.subplots(figsize=(3.0, 2.3))
    axis.plot(reduction, first_final, color="#0072B2", linewidth=1.5, label="On-intervention final size")
    axis.plot(reduction, second_final, color="#D55E00", linewidth=1.5, label="Post-withdrawal final size")
    axis.set_title(r"$R_0=2$", loc="left")
    axis.set_xlabel(r"NPI reduction in $R_0$ (%)")
    axis.set_ylabel("Cumulative infections (%)")
    axis.set(xlim=(0.0, 100.0), ylim=(0.0, 85.0), xticks=[0, 25, 50, 75, 100], yticks=[0, 20, 40, 60, 80])
    axis.grid(True, color="#d9d9d9", linewidth=0.5)
    axis.set_axisbelow(True)
    axis.legend(loc="center right", bbox_to_anchor=(0.99, 0.50), frameon=False, fontsize=6.2, handlelength=1.5, handletextpad=0.5, labelspacing=0.35)
    fig.subplots_adjust(left=0.16, right=0.95, top=0.88, bottom=0.21)

    resolved_output = output.resolve()
    resolved_output.relative_to(FIGURES_ROOT.resolve())
    resolved_output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(resolved_output, dpi=dpi, facecolor="white")
    plt.close(fig)
    return resolved_output


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-root", type=Path, default=RESULT_ROOT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    print(render(args.result_root, args.output, args.dpi).relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["render"]
