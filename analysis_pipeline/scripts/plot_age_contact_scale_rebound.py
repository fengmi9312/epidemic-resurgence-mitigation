"""Plot the validated age-structured contact-scaling rebound experiment.

The grid's NPI-off state is the major-outbreak final state conditional on an
infinitesimal reintroduction after the exact NPI-on terminal state. The
finite-day example instead lifts the NPI while residual infection remains;
its endpoint need not equal that asymptotic grid prediction.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RESULT_ROOT = PROJECT_ROOT / "outputs" / "age_contact_scale_rebound"
FIGURE_ROOT = PROJECT_ROOT / "figures" / "plots" / "resurgence_illustration"
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


STUDY = "age_contact_scale_rebound"
BLUE = "#0072B2"
RED = "#C62828"
GRAY = "#555555"


def _verified_csv(result_root: Path, artifact: str, receipt_name: str) -> tuple[pd.DataFrame, dict]:
    result_path = result_root / f"{artifact}.csv"
    metadata = json.loads((result_root / f"{receipt_name}_metadata.json").read_text(encoding="utf-8"))
    validation = json.loads((result_root / f"{receipt_name}_validation.json").read_text(encoding="utf-8"))
    identity = ("1.0", STUDY, artifact)
    if tuple(metadata.get(key) for key in ("schema_version", "study", "artifact")) != identity or metadata.get("status") != "complete":
        raise ValueError(f"{artifact} metadata identity or status is invalid")
    if tuple(validation.get(key) for key in ("schema_version", "study", "artifact")) != identity or validation.get("status") != "valid" or validation.get("error_count") != 0:
        raise ValueError(f"{artifact} validation did not pass")
    data = pd.read_csv(result_path)
    digest = hashlib.sha256(result_path.read_bytes()).hexdigest()
    receipt = {
        "path": result_path.relative_to(PROJECT_ROOT).as_posix(),
        "rows": len(data),
        "bytes": result_path.stat().st_size,
        "sha256": digest,
    }
    if metadata.get("result") != receipt or validation.get("result_sha256") != digest or validation.get("rows") != len(data):
        raise ValueError(f"{artifact} CSV does not match its metadata and validation receipts")
    return data, metadata


def _grid(result_root: Path) -> pd.DataFrame:
    data, _ = _verified_csv(result_root, "final_state_grid", "grid")
    required = {"base_r0", "contact_scale", "contact_reduction", "first_final_fraction", "second_final_fraction", "reopened_rt_at_first_final"}
    required.update(f"{phase}_final_age_{age}_fraction" for phase in ("first", "second") for age in range(8))
    if len(data) != 10_201 or required.difference(data.columns) or data.duplicated(["base_r0", "contact_scale"]).any():
        raise ValueError("grid is incomplete or contains duplicate coordinates")
    fields = data[list(required)].to_numpy(dtype=float)
    finals = data[[field for field in required if field.endswith("_fraction")]].to_numpy(dtype=float)
    if not np.isfinite(fields).all() or (finals < -1e-9).any() or (finals > 1.0 + 1e-9).any():
        raise ValueError("grid contains invalid final sizes")
    base_r0 = np.sort(data["base_r0"].unique())
    contact_scale = np.sort(data["contact_scale"].unique())
    if len(base_r0) != 101 or len(contact_scale) != 101 or not np.allclose(base_r0, np.linspace(1.0, 11.0, 101), rtol=0.0, atol=1e-12) or not np.allclose(contact_scale, np.linspace(0.0, 1.0, 101), rtol=0.0, atol=1e-12):
        raise ValueError("grid coordinates differ from the declared 101 by 101 design")
    if not np.allclose(data["contact_reduction"].to_numpy(dtype=float), 1.0 - data["contact_scale"].to_numpy(dtype=float), rtol=0.0, atol=1e-10):
        raise ValueError("contact reduction does not match the contact scale")
    return data


def _example(result_root: Path) -> tuple[pd.DataFrame, dict]:
    data, metadata = _verified_csv(result_root, "withdrawal_example", "example")
    required = {"scenario", "time_days", "phase", "event", "cumulative_infection_fraction"}
    if required.difference(data.columns) or set(data["scenario"]) != {"controlled_then_reopened", "no_npi"}:
        raise ValueError("example is missing scenarios or required fields")
    for scenario, phases in (("controlled_then_reopened", {"npi_on", "npi_off"}), ("no_npi", {"no_npi"})):
        rows = data.loc[data["scenario"] == scenario]
        if metadata.get("scenario_rows", {}).get(scenario) != len(rows):
            raise ValueError(f"{scenario} row count disagrees with metadata")
        time = rows["time_days"].to_numpy(dtype=float)
        cumulative = rows["cumulative_infection_fraction"].to_numpy(dtype=float)
        if set(rows["phase"]) != phases or not np.isfinite(time).all() or not np.isfinite(cumulative).all() or np.any(np.diff(time) < -1e-10) or np.any(np.diff(cumulative) < -1e-8) or (cumulative < -1e-9).any() or (cumulative > 1.0 + 1e-9).any():
            raise ValueError(f"{scenario} time series is invalid")
    return data, metadata


def _style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7.5,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8.0,
        "axes.linewidth": 0.7,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
    })


def _save(figure: plt.Figure, filename: str, dpi: int) -> Path:
    output = (FIGURE_ROOT / filename).resolve()
    output.relative_to(FIGURE_ROOT.resolve())
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=dpi, facecolor="white")
    plt.close(figure)
    return output


def _edges(values: np.ndarray) -> np.ndarray:
    midpoints = (values[:-1] + values[1:]) / 2.0
    return np.concatenate(([values[0] - (midpoints[0] - values[0])], midpoints, [values[-1] + (values[-1] - midpoints[-1])]))


def _matrix(data: pd.DataFrame, field: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pivot = data.pivot(index="contact_reduction", columns="base_r0", values=field).sort_index().sort_index(axis=1)
    return pivot.to_numpy(dtype=float), pivot.columns.to_numpy(dtype=float), pivot.index.to_numpy(dtype=float)


def _uncontrolled_reference(axis, reduction: np.ndarray, first: np.ndarray) -> float:
    baseline = first[np.isclose(reduction, 0.0, rtol=0.0, atol=1e-10)]
    if baseline.size != 1 or not np.isfinite(baseline[0]):
        raise ValueError("the slice requires one finite uncontrolled endpoint")
    value = float(baseline[0])
    axis.axhline(value, color=GRAY, linestyle="--", linewidth=0.8, alpha=0.8, label="Uncontrolled", zorder=1)
    return value


def render_grid(result_root: Path = RESULT_ROOT, dpi: int = 300) -> Path:
    data = _grid(result_root.resolve())
    first, r0_values, reduction_values = _matrix(data, "first_final_fraction")
    second, second_r0, second_reduction = _matrix(data, "second_final_fraction")
    if not np.array_equal(r0_values, second_r0) or not np.array_equal(reduction_values, second_reduction):
        raise ValueError("grid panels do not share coordinates")
    _style()
    figure = plt.figure(figsize=(6.72, 2.8))
    layout = figure.add_gridspec(1, 3, width_ratios=(1.0, 1.0, 0.045), left=0.07, right=0.93, top=0.90, bottom=0.17, wspace=0.10)
    first_axis = figure.add_subplot(layout[0, 0])
    second_axis = figure.add_subplot(layout[0, 1], sharex=first_axis, sharey=first_axis)
    second_axis.tick_params(labelleft=False)
    image = None
    for axis, values, title in zip((first_axis, second_axis), (100.0 * first, 100.0 * second), ("On-intervention final size", "Post-withdrawal final size"), strict=True):
        image = axis.pcolormesh(_edges(r0_values), 100.0 * _edges(reduction_values), values, cmap="magma", norm=Normalize(0.0, 100.0), shading="flat", rasterized=True)
        axis.set_title(title, loc="left")
        axis.set_xlabel(r"$R_0$")
        axis.set_xlim(0.95, 11.05)
        axis.set_ylim(-0.5, 100.5)
        axis.set_xticks((1, 3, 5, 7, 9, 11))
        axis.set_yticks((0, 25, 50, 75, 100))
    first_axis.set_ylabel("Contact reduction (%)", labelpad=1.5)
    colorbar = figure.colorbar(image, cax=figure.add_subplot(layout[0, 2]))
    colorbar.set_ticks((0, 25, 50, 75, 100))
    colorbar.set_label("Cumulative infections (%)", labelpad=2)
    return _save(figure, "age_contact_scale_final_state_grid.png", dpi)


def render_slice(result_root: Path = RESULT_ROOT, dpi: int = 300) -> Path:
    data = _grid(result_root.resolve())
    rows = data.loc[np.isclose(data["base_r0"], 2.0, rtol=0.0, atol=1e-12)].sort_values("contact_reduction")
    reduction = 100.0 * rows["contact_reduction"].to_numpy(dtype=float)
    if len(rows) != 101 or not np.allclose(reduction, np.linspace(0.0, 100.0, 101), rtol=0.0, atol=1e-10):
        raise ValueError("grid is missing the complete baseline R0=2 slice")
    first = 100.0 * rows["first_final_fraction"].to_numpy(dtype=float)
    second = 100.0 * rows["second_final_fraction"].to_numpy(dtype=float)
    _style()
    figure, axis = plt.subplots(figsize=(3.0, 2.3))
    axis.plot(reduction, first, color=BLUE, linewidth=1.5, label="On-intervention final size")
    axis.plot(reduction, second, color=RED, linewidth=1.5, label="Post-withdrawal final size")
    _uncontrolled_reference(axis, reduction, first)
    upper = min(100.0, 20.0 * np.ceil((max(np.max(first), np.max(second)) + 1.0) / 20.0))
    axis.set_title(r"$R_0=2$", loc="left")
    axis.set_xlabel("Contact reduction (%)")
    axis.set_ylabel("Cumulative infections (%)")
    axis.set(xlim=(0.0, 100.0), ylim=(0.0, upper), xticks=(0, 25, 50, 75, 100), yticks=np.arange(0.0, upper + 0.1, 20.0))
    axis.grid(True, color="#d9d9d9", linewidth=0.5)
    axis.set_axisbelow(True)
    axis.legend(loc="best", frameon=False, fontsize=6.2, handlelength=1.5, handletextpad=0.5, labelspacing=0.35)
    figure.subplots_adjust(left=0.16, right=0.95, top=0.88, bottom=0.21)
    return _save(figure, "age_contact_scale_r0_2_final_size_slice.png", dpi)


def render_example(result_root: Path = RESULT_ROOT, dpi: int = 300) -> Path:
    data, metadata = _example(result_root.resolve())
    intervention = data.loc[data["scenario"] == "controlled_then_reopened"]
    no_npi = data.loc[data["scenario"] == "no_npi"]
    lift_rows = intervention.loc[intervention["event"] == "npi_lift"]
    off_start_rows = intervention.loc[intervention["event"] == "npi_off_start"]
    if len(lift_rows) != 1 or len(off_start_rows) != 1:
        raise ValueError("example requires one lift and one NPI-off start event")
    lift_day = float(lift_rows.iloc[0]["time_days"])
    if not np.isclose(lift_day, float(off_start_rows.iloc[0]["time_days"]), rtol=0.0, atol=1e-9) or not np.isclose(lift_day, float(metadata["lift_day"]), rtol=0.0, atol=1e-9):
        raise ValueError("example lift event disagrees with metadata")
    on = intervention.loc[intervention["phase"] == "npi_on"]
    off = intervention.loc[intervention["phase"] == "npi_off"]
    if not np.isclose(on.iloc[-1]["time_days"], lift_day, rtol=0.0, atol=1e-9) or not np.isclose(off.iloc[0]["time_days"], lift_day, rtol=0.0, atol=1e-9):
        raise ValueError("NPI-on and NPI-off segments do not meet at the lift event")
    last_day = max(float(intervention["time_days"].max()), float(no_npi["time_days"].max()))
    maximum = 100.0 * max(float(intervention["cumulative_infection_fraction"].max()), float(no_npi["cumulative_infection_fraction"].max()))
    upper = min(100.0, max(20.0, 20.0 * np.ceil((maximum + 1.0) / 20.0)))
    no_npi_time = no_npi["time_days"].to_numpy(dtype=float)
    no_npi_cumulative = 100.0 * no_npi["cumulative_infection_fraction"].to_numpy(dtype=float)
    if no_npi_time[-1] < last_day:
        # Display the reached terminal plateau; these extra endpoints are not simulated observations.
        no_npi_time = np.append(no_npi_time, last_day)
        no_npi_cumulative = np.append(no_npi_cumulative, no_npi_cumulative[-1])
    _style()
    figure, axis = plt.subplots(figsize=(8.0 / 3.0, 2.0))
    axis.axvspan(0.0, lift_day, color=BLUE, alpha=0.07)
    axis.axvspan(lift_day, last_day, color=RED, alpha=0.07)
    axis.plot(no_npi_time, no_npi_cumulative, color=GRAY, linestyle="--", linewidth=1.2, label="No NPI")
    axis.plot(on["time_days"], 100.0 * on["cumulative_infection_fraction"], color=BLUE, linewidth=1.35, label="NPI active")
    axis.plot(off["time_days"], 100.0 * off["cumulative_infection_fraction"], color=RED, linewidth=1.35, label="NPI withdrawn")
    on_final = 100.0 * float(metadata["continued_npi_on_final_fraction"])
    post_final = 100.0 * float(metadata["predicted_npi_off_final_from_lift_fraction"])
    if not np.isfinite([on_final, post_final]).all() or not 0 <= on_final <= post_final <= 100:
        raise ValueError("example final-size predictions are invalid")
    axis.hlines(on_final, 0.4 * lift_day, last_day, color=BLUE, linestyle="--", linewidth=0.8, alpha=0.85)
    axis.hlines(post_final, lift_day, last_day, color=RED, linestyle="--", linewidth=0.8, alpha=0.85)
    axis.annotate("On-intervention final size", xy=(0.19 * lift_day, on_final), xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", color=BLUE, fontsize=4.6)
    axis.annotate("Post-withdrawal final size", xy=(0.80 * last_day, post_final), xytext=(0, 3), textcoords="offset points", ha="center", va="bottom", color=RED, fontsize=4.6)
    axis.axvline(lift_day, color="#333333", linestyle=":", linewidth=0.9)
    axis.set_xlabel("Time (days)")
    axis.set_ylabel("Cumulative infections (%)")
    axis.set_xlim(0.0, last_day)
    axis.set_ylim(0.0, upper)
    axis.set_yticks(np.arange(0.0, upper + 0.1, 20.0))
    axis.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    axis.grid(True, color="#d9d9d9", linewidth=0.45)
    axis.set_axisbelow(True)
    axis.tick_params(axis="y", pad=2)
    axis.legend(loc="lower right", ncol=1, frameon=False, fontsize=6.5, handlelength=2.2, labelspacing=0.35, borderaxespad=0.55)
    figure.subplots_adjust(left=0.18, right=0.95, top=0.96, bottom=0.20)
    return _save(figure, "age_contact_scale_lift_example.png", dpi)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-root", type=Path, default=RESULT_ROOT)
    parser.add_argument("--figure", choices=("all", "grid", "slice", "example"), default="all")
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    plots = {"grid": render_grid, "slice": render_slice, "example": render_example}
    selected = plots if args.figure == "all" else {args.figure: plots[args.figure]}
    for plot in selected.values():
        print(plot(args.result_root, args.dpi).relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["render_grid", "render_slice", "render_example"]
