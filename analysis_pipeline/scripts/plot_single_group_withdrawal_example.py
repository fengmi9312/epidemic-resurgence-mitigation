"""Plot the withdrawal example and its matching no-control comparison."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RESULT_ROOT = PROJECT_ROOT / "outputs" / "single_group_rebound_dynamics"
FIGURES_ROOT = PROJECT_ROOT / "figures"
DEFAULT_OUTPUT = FIGURES_ROOT / "plots" / "resurgence_illustration" / "single_group_withdrawal_example.png"
TIME_LIMIT_DAYS = 600.0
FIGURE_SCALE = 1.0 / 3.0
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_example(result_root: Path) -> tuple[pd.DataFrame, dict]:
    result_path = result_root / "withdrawal_example.csv"
    metadata_path = result_root / "withdrawal_example_metadata.json"
    validation_path = result_root / "withdrawal_example_validation.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    if (metadata.get("schema_version"), metadata.get("study"), metadata.get("artifact"), metadata.get("status")) != ("4.0", "single_group_rebound_dynamics", "withdrawal_example", "complete") or "version" in metadata:
        raise ValueError("example metadata identity or status is invalid")
    if (validation.get("schema_version"), validation.get("study"), validation.get("artifact"), validation.get("status"), validation.get("error_count")) != ("4.0", "single_group_rebound_dynamics", "withdrawal_example", "valid", 0):
        raise ValueError("example validation did not pass")
    mean_infectious_period = float(metadata.get("mean_infectious_period_days", float("nan")))
    if metadata.get("time_unit") != "days" or not np.isfinite(mean_infectious_period) or mean_infectious_period <= 0.0:
        raise ValueError("example must declare time in days and a positive mean infectious period")
    rows = sum(1 for _ in result_path.open("rb")) - 1
    receipt = {
        "path": result_path.relative_to(PROJECT_ROOT).as_posix(),
        "rows": rows,
        "bytes": result_path.stat().st_size,
        "sha256": _sha256(result_path),
    }
    if metadata.get("result") != receipt or validation.get("rows") != rows or validation.get("result_sha256") != receipt["sha256"]:
        raise ValueError("example CSV does not match its metadata and validation receipts")
    data = pd.read_csv(result_path)
    required = {"scenario", "time_days", "phase_time_days", "phase", "event", "cumulative_infection_fraction"}
    if len(data) != rows or required.difference(data.columns):
        raise ValueError("example CSV is incomplete")
    expected_scenarios = {"controlled_then_reopened", "no_control"}
    if set(data["scenario"]) != expected_scenarios or metadata.get("scenarios") != ["controlled_then_reopened", "no_control"]:
        raise ValueError("example scenarios are incomplete")
    scenario_rows = {}
    for scenario in expected_scenarios:
        scenario_data = data.loc[data["scenario"] == scenario]
        scenario_rows[scenario] = len(scenario_data)
        time = scenario_data["time_days"].to_numpy(dtype=float)
        cumulative = scenario_data["cumulative_infection_fraction"].to_numpy(dtype=float)
        if not np.isfinite(time).all() or not np.isfinite(cumulative).all() or np.any(np.diff(time) < -1e-12) or np.any(np.diff(cumulative) < -1e-10):
            raise ValueError(f"{scenario} time or cumulative infections are invalid")
    if metadata.get("scenario_rows") != scenario_rows:
        raise ValueError("example scenario row counts do not match metadata")
    return data, metadata


def _event_row(data: pd.DataFrame, event: str) -> pd.Series:
    rows = data.loc[data["event"] == event]
    if len(rows) != 1:
        raise ValueError(f"expected one {event} row, found {len(rows)}")
    return rows.iloc[0]


def render(result_root: Path = RESULT_ROOT, output: Path = DEFAULT_OUTPUT, dpi: int = 300) -> Path:
    data, metadata = _load_example(result_root.resolve())
    intervention = data.loc[data["scenario"] == "controlled_then_reopened"].copy()
    no_control = data.loc[data["scenario"] == "no_control"].copy()
    time = intervention["time_days"].to_numpy(dtype=float)
    cumulative = 100.0 * intervention["cumulative_infection_fraction"].to_numpy(dtype=float)
    no_control_time = no_control["time_days"].to_numpy(dtype=float)
    no_control_cumulative = 100.0 * no_control["cumulative_infection_fraction"].to_numpy(dtype=float)
    controlled = intervention["phase"].eq("controlled").to_numpy()
    reopened = intervention["phase"].eq("reopened").to_numpy()
    withdrawal = _event_row(intervention, "scheduled_control_withdrawal")
    release_time = float(withdrawal["time_days"])
    if not np.isclose(release_time, float(metadata["withdrawal_time_days"]), rtol=0.0, atol=1e-10):
        raise ValueError("withdrawal day does not match the declared example")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7.0,
        "axes.labelsize": 8.0,
        "axes.linewidth": 0.7,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "xtick.major.size": 2.5,
        "xtick.major.width": 0.7,
        "ytick.major.size": 2.5,
        "ytick.major.width": 0.7,
    })
    fig, axis = plt.subplots(figsize=(8.0 * FIGURE_SCALE, 2.0))
    axis.axvspan(time[0], release_time, color="#0072B2", alpha=0.08)
    axis.axvspan(release_time, TIME_LIMIT_DAYS, color="#D55E00", alpha=0.08)
    baseline_plot_time = np.append(no_control_time, TIME_LIMIT_DAYS)
    baseline_plot_cumulative = np.append(no_control_cumulative, no_control_cumulative[-1])
    axis.plot(baseline_plot_time, baseline_plot_cumulative, color="#555555", linestyle="--", linewidth=1.2, label="No NPI")
    axis.plot(time[controlled], cumulative[controlled], color="#0072B2", linewidth=1.35, label="NPI implementation")
    axis.plot(time[reopened], cumulative[reopened], color="#D55E00", linewidth=1.35, label="NPI withdrawn")
    axis.axvline(release_time, color="#333333", linestyle=":", linewidth=0.9)
    axis.set_xlabel("Time (days)")
    axis.set_ylabel("Cumulative infections (%)")
    axis.set_xlim(time[0], TIME_LIMIT_DAYS)
    axis.set_ylim(0.0, 90.0)
    axis.set_xticks([0, 150, 300, 450, 600])
    axis.set_yticks([0, 20, 40, 60, 80])
    axis.grid(True, color="#d9d9d9", linewidth=0.45)
    axis.set_axisbelow(True)
    axis.tick_params(axis="y", pad=2)
    axis.legend(loc="lower right", ncol=1, frameon=False, fontsize=6.5, handlelength=2.2, labelspacing=0.35, borderaxespad=0.55)
    fig.subplots_adjust(left=0.18, right=0.95, top=0.96, bottom=0.20)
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
