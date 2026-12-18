"""Plot the validated single-group final-state grid from its result files."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RESULT_ROOT = PROJECT_ROOT / "outputs" / "single_group_rebound_dynamics"
FIGURES_ROOT = PROJECT_ROOT / "figures"
DEFAULT_OUTPUT = FIGURES_ROOT / "plots" / "resurgence_illustration" / "single_group_final_state_grid.png"
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_grid(result_root: Path) -> pd.DataFrame:
    result_path = result_root / "final_state_grid.csv"
    metadata_path = result_root / "final_state_grid_metadata.json"
    validation_path = result_root / "final_state_grid_validation.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    if (metadata.get("schema_version"), metadata.get("study"), metadata.get("artifact"), metadata.get("status")) != ("3.0", "single_group_rebound_dynamics", "final_state_grid", "complete") or "version" in metadata:
        raise ValueError("grid metadata identity or status is invalid")
    if validation.get("status") != "valid" or validation.get("error_count") != 0:
        raise ValueError("grid validation did not pass")
    receipt = metadata.get("result", {})
    rows = sum(1 for _ in result_path.open("rb")) - 1
    expected_receipt = {
        "path": result_path.relative_to(PROJECT_ROOT).as_posix(),
        "rows": rows,
        "bytes": result_path.stat().st_size,
        "sha256": _sha256(result_path),
    }
    if receipt != expected_receipt or validation.get("rows") != rows or validation.get("result_sha256") != expected_receipt["sha256"]:
        raise ValueError("grid CSV does not match its metadata and validation receipts")
    data = pd.read_csv(result_path)
    required = {"base_r0", "control_strength", "first_final_fraction", "second_final_fraction", "reopened_rt_at_first_final"}
    if len(data) != 10_201 or required.difference(data.columns) or not np.isfinite(data[list(required)].to_numpy(dtype=float)).all():
        raise ValueError("grid CSV is incomplete or invalid")
    if data.duplicated(["base_r0", "control_strength"]).any():
        raise ValueError("grid CSV contains duplicate coordinates")
    return data


def _edges(values: np.ndarray) -> np.ndarray:
    midpoints = (values[:-1] + values[1:]) / 2.0
    return np.concatenate(([values[0] - (midpoints[0] - values[0])], midpoints, [values[-1] + (values[-1] - midpoints[-1])]))


def _matrix(data: pd.DataFrame, field: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pivot = data.pivot(index="control_strength", columns="base_r0", values=field).sort_index().sort_index(axis=1)
    return pivot.to_numpy(dtype=float), pivot.columns.to_numpy(dtype=float), pivot.index.to_numpy(dtype=float)


def render(result_root: Path = RESULT_ROOT, output: Path = DEFAULT_OUTPUT, dpi: int = 300) -> Path:
    data = _load_grid(result_root.resolve())
    first, r0_values, control_values = _matrix(data, "first_final_fraction")
    second, second_r0, second_control = _matrix(data, "second_final_fraction")
    if not np.array_equal(r0_values, second_r0) or not np.array_equal(control_values, second_control):
        raise ValueError("grid fields do not share identical coordinates")
    if not np.allclose(r0_values, np.linspace(1.0, 11.0, 101), rtol=0.0, atol=1e-12) or not np.allclose(control_values, np.linspace(0.0, 1.0, 101), rtol=0.0, atol=1e-12):
        raise ValueError("grid coordinates differ from the declared 101 by 101 design")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 8.0, "xtick.labelsize": 7.2, "ytick.labelsize": 7.2})
    fig = plt.figure(figsize=(6.72, 2.8))
    layout = fig.add_gridspec(1, 3, width_ratios=(1.0, 1.0, 0.045), left=0.07, right=0.93, top=0.90, bottom=0.17, wspace=0.10)
    first_axis = fig.add_subplot(layout[0, 0])
    second_axis = fig.add_subplot(layout[0, 1], sharex=first_axis, sharey=first_axis)
    second_axis.tick_params(labelleft=False)
    axes = (first_axis, second_axis)
    norm = Normalize(0.0, 100.0)
    image = None
    for axis, values, title in zip(axes, (100.0 * first, 100.0 * second), ("On-intervention final size", "Post-withdrawal final size"), strict=True):
        image = axis.pcolormesh(_edges(r0_values), _edges(control_values), values, cmap="magma", norm=norm, shading="flat", rasterized=True)
        axis.set_title(title, loc="left")
        axis.set_xlabel(r"$R_0$")
        axis.set_xlim(0.95, 11.05)
        axis.set_ylim(-0.005, 1.005)
        axis.set_xticks([1, 3, 5, 7, 9, 11])
        axis.set_yticks(np.linspace(0.0, 1.0, 5), labels=["0", "25", "50", "75", "100"])
    axes[0].set_ylabel(r"NPI reduction in $R_0$ (%)", labelpad=1.5)
    colorbar = fig.colorbar(image, cax=fig.add_subplot(layout[0, 2]))
    colorbar.set_ticks([0, 25, 50, 75, 100])
    colorbar.set_label("Cumulative infections (%)", labelpad=2)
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
