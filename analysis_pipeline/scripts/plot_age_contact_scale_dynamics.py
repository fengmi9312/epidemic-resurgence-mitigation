"""Render independently converged age-contact dynamics without replacing predictions."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from analysis_pipeline.scripts.plot_age_contact_scale_rebound import BLUE, RED, FIGURE_ROOT, _edges, _matrix, _style, _uncontrolled_reference
from experiments.age_contact_scale_rebound.dynamics_run import OUTPUT_ROOT, PROJECT_ROOT, _prediction_comparison, _safe_write_path, _write_json, validate_aggregate

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd


INTENSITY_LABEL = "Intervention intensity (%)"


def _read_validated_grid() -> pd.DataFrame:
    metadata_path = OUTPUT_ROOT / "metadata.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    manifest = metadata["manifest"]
    identity = ("1.0", "age_contact_scale_rebound", "dynamics_v1")
    if any(tuple(value.get(key) for key in ("schema_version", "study", "version")) != identity for value in (metadata, manifest)):
        raise ValueError("the saved dynamics dataset identity is invalid")
    payload = {key: value for key, value in manifest.items() if key != "sha256"}
    manifest_digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()
    if manifest.get("sha256") != manifest_digest or metadata.get("manifest_sha256") != manifest_digest:
        raise ValueError("the saved scientific manifest checksum is invalid")
    receipt = json.loads((OUTPUT_ROOT / "validation.json").read_text(encoding="utf-8"))
    if tuple(receipt.get(key) for key in ("schema_version", "study", "version")) != identity:
        raise ValueError("the saved dynamics validation identity is invalid")
    path = OUTPUT_ROOT / "final_state_grid.csv"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if receipt.get("status") != "valid" or receipt.get("error_count") != 0 or receipt.get("rows") != 10201 or receipt.get("manifest_sha256") != manifest_digest or receipt.get("csv_sha256") != digest or receipt.get("metadata_sha256") != hashlib.sha256(metadata_path.read_bytes()).hexdigest():
        raise ValueError("the synchronized time-evolution aggregate has not passed its hard gate")
    validate_aggregate(manifest, check_only=True)
    return pd.read_csv(path)


def _save(figure: plt.Figure, filename: str, dpi: int) -> Path:
    path = _safe_write_path(FIGURE_ROOT / filename)
    _safe_write_path(path.parent).mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=dpi, facecolor="white")
    plt.close(figure)
    return path


def render_grid(data: pd.DataFrame, dpi: int) -> Path:
    first, r0, reduction = _matrix(data, "first_final_fraction")
    second, _, _ = _matrix(data, "second_final_fraction")
    _style()
    figure = plt.figure(figsize=(6.72, 2.8))
    layout = figure.add_gridspec(1, 3, width_ratios=(1, 1, 0.045), left=0.07, right=0.93, top=0.90, bottom=0.17, wspace=0.10)
    first_axis = figure.add_subplot(layout[0, 0])
    second_axis = figure.add_subplot(layout[0, 1], sharex=first_axis, sharey=first_axis)
    second_axis.tick_params(labelleft=False)
    for axis, values, title in zip((first_axis, second_axis), (first, second), ("On-intervention final size", "Post-withdrawal final size"), strict=True):
        image = axis.pcolormesh(_edges(r0), 100 * _edges(reduction), 100 * values, cmap="magma", norm=Normalize(0, 100), shading="flat", rasterized=True)
        axis.set_title(title, loc="left")
        axis.set_xlabel(r"$R_0$")
        axis.set(xlim=(0.95, 11.05), ylim=(-0.5, 100.5), xticks=(1, 3, 5, 7, 9, 11), yticks=(0, 25, 50, 75, 100))
    first_axis.set_ylabel(INTENSITY_LABEL, labelpad=1.5)
    colorbar = figure.colorbar(image, cax=figure.add_subplot(layout[0, 2]))
    colorbar.set_ticks((0, 25, 50, 75, 100))
    colorbar.set_label("Cumulative infections (%)", labelpad=2)
    return _save(figure, "age_contact_scale_final_state_grid_dynamics.png", dpi)


def render_slice(data: pd.DataFrame, dpi: int) -> Path:
    rows = data.loc[np.isclose(data.base_r0, 2, rtol=0, atol=1e-12)].sort_values("contact_reduction")
    if len(rows) != 101:
        raise ValueError("the dynamics grid does not contain the complete R0=2 slice")
    reduction = 100 * rows.contact_reduction.to_numpy()
    first, second = 100 * rows.first_final_fraction.to_numpy(), 100 * rows.second_final_fraction.to_numpy()
    _style()
    figure, axis = plt.subplots(figsize=(3, 2.3))
    axis.plot(reduction, first, color=BLUE, linewidth=1.5, label="On-intervention final size")
    axis.plot(reduction, second, color=RED, linewidth=1.5, label="Post-withdrawal final size")
    _uncontrolled_reference(axis, reduction, first)
    upper = min(100, 20 * np.ceil((max(np.max(first), np.max(second)) + 1) / 20))
    axis.set_title(r"$R_0=2$", loc="left")
    axis.set_xlabel(INTENSITY_LABEL)
    axis.set_ylabel("Cumulative infections (%)")
    axis.set(xlim=(0, 100), ylim=(0, upper), xticks=(0, 25, 50, 75, 100), yticks=np.arange(0, upper + 0.1, 20))
    axis.grid(True, color="#d9d9d9", linewidth=0.5)
    axis.set_axisbelow(True)
    axis.legend(loc="best", frameon=False, fontsize=6.2, handlelength=1.5, handletextpad=0.5, labelspacing=0.35)
    figure.subplots_adjust(left=0.16, right=0.95, top=0.88, bottom=0.21)
    return _save(figure, "age_contact_scale_r0_2_final_size_slice_dynamics.png", dpi)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args()
    if args.dpi < 1:
        parser.error("--dpi must be positive")
    data = _read_validated_grid()
    outputs = [render_grid(data, args.dpi), render_slice(data, args.dpi)]
    record = {"source": (OUTPUT_ROOT / "final_state_grid.csv").relative_to(PROJECT_ROOT).as_posix(), "source_sha256": hashlib.sha256((OUTPUT_ROOT / "final_state_grid.csv").read_bytes()).hexdigest(), "dpi": args.dpi, "outputs": [{"path": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()} for path in outputs], "prediction_comparison": _prediction_comparison(data.to_dict(orient="records")), "interpretation": "Time-evolution endpoints with explicit infinitesimal-seed approximation; existing prediction figures remain unchanged."}
    _write_json(PROJECT_ROOT / "analysis_pipeline" / "logs" / "age_contact_scale_dynamics" / "render_metadata.json", record)
    print(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
