"""Plot final-state predictions and fixed-budget screening time courses.

The experiment owns the CSV results. This script only reads them and renders
three figures; it does not construct a model or run an optimizer.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RESULTS = PROJECT_ROOT / "outputs" / "screening_case_study"
DEFAULT_FIGURES = PROJECT_ROOT / "figures" / "plots" / "framework_illustration"
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


POLICY_COLUMNS = {
    "policy_id", "label", "screening_0_19", "screening_20_39",
    "screening_40_59", "screening_60_plus", "screening_total",
    "predicted_first_final", "predicted_second_final",
    "simulated_first_at_lift", "simulated_second_final",
}
TRAJECTORY_COLUMNS = {"policy_id", "time_days", "phase", "cumulative_infections_fraction"}
COLORS = {"representative": "#6950A1", "first_opt": "#0072B2", "second_opt": "#D55E00"}
FIGURE_SIZE = (2.16, 1.28)
FIRST_FIGURE_SIZE = (1.8, 1.28)


def _inside_figures(path: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to((PROJECT_ROOT / "figures").resolve()):
        raise ValueError("figure outputs must remain under the repository figures directory")
    return resolved


def _load_results(result_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    policies = pd.read_csv(result_root / "policies.csv")
    trajectories = pd.read_csv(result_root / "trajectories.csv")
    if POLICY_COLUMNS.difference(policies.columns) or TRAJECTORY_COLUMNS.difference(trajectories.columns):
        raise ValueError("screening case-study CSV is missing required columns")
    if policies.empty or trajectories.empty or policies["policy_id"].duplicated().any():
        raise ValueError("policies must be nonempty and have unique policy IDs")
    if not {"representative", "first_opt", "second_opt", "alternative_older"}.issubset(set(policies["policy_id"])):
        raise ValueError("representative, optimized, and 60+ alternative policies are required")
    if set(trajectories["policy_id"]) != set(policies["policy_id"]):
        raise ValueError("policies and trajectories must have identical policy IDs")

    rate_columns = ["screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus"]
    final_columns = ["predicted_first_final", "predicted_second_final", "simulated_first_at_lift", "simulated_second_final"]
    numeric = policies[[*rate_columns, "screening_total", *final_columns]].to_numpy(dtype=float)
    if not np.isfinite(numeric).all() or np.any((numeric < -1e-10) | (numeric > 1.0 + 1e-10)):
        raise ValueError("screening rates, totals, and infection fractions must lie in [0, 1]")
    if not np.allclose(policies["screening_total"].to_numpy(dtype=float), 0.25, atol=1e-6, rtol=0.0):
        raise ValueError("all compared strategies must use a 25% screening total")
    if (policies["predicted_second_final"] + 1e-10 < policies["predicted_first_final"]).any():
        raise ValueError("predicted second-final cannot precede predicted first-final")

    transitions = []
    for policy_id, rows in trajectories.groupby("policy_id", sort=False):
        time = rows["time_days"].to_numpy(dtype=float)
        infection = rows["cumulative_infections_fraction"].to_numpy(dtype=float)
        phase = rows["phase"].astype(str).to_numpy()
        if len(rows) < 4 or not np.isfinite(time).all() or not np.isfinite(infection).all():
            raise ValueError(f"{policy_id}: incomplete or nonfinite trajectory")
        if np.any(np.diff(time) < 0) or np.any(np.diff(infection) < -1e-9) or np.any((infection < -1e-9) | (infection > 1.0 + 1e-9)):
            raise ValueError(f"{policy_id}: time and cumulative infections must be nondecreasing")
        changes = np.flatnonzero(phase[1:] != phase[:-1]) + 1
        if len(changes) != 1:
            raise ValueError(f"{policy_id}: trajectory must contain exactly one NPI-lifting transition")
        transitions.append(float(time[changes[0]]))
        policy = policies.loc[policies["policy_id"] == policy_id].iloc[0]
        if not np.isclose(infection[changes[0] - 1], float(policy["simulated_first_at_lift"]), atol=1e-6, rtol=0.0):
            raise ValueError(f"{policy_id}: first trajectory at lifting does not match simulated_first_at_lift")
        if not np.isclose(infection[-1], float(policy["simulated_second_final"]), atol=1e-6, rtol=0.0):
            raise ValueError(f"{policy_id}: second trajectory endpoint does not match simulated_second_final")
    if not np.allclose(transitions, transitions[0], atol=1e-6, rtol=0.0):
        raise ValueError("all policies must lift the NPI at the same time for a common transition marker")
    return policies, trajectories


def _style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 6.5,
        "axes.labelsize": 6.5, "axes.linewidth": 0.65,
        "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 5.5,
    })


def _trajectory(trajectories: pd.DataFrame, policy_id: str) -> pd.DataFrame:
    return trajectories.loc[trajectories["policy_id"] == policy_id].sort_values("time_days", kind="stable")


def _transition_time(trajectory: pd.DataFrame) -> float:
    phases = trajectory["phase"].astype(str).to_numpy()
    change = np.flatnonzero(phases[1:] != phases[:-1])[0] + 1
    return float(trajectory["time_days"].iloc[change])


def _axis(axis: plt.Axes, lift_time: float | None = None) -> None:
    if lift_time is not None:
        axis.axvline(lift_time, color="#888888", linestyle=":", linewidth=0.7, label="NPI withdrawal", zorder=0)
    axis.set_xlabel("Time (days)", labelpad=1)
    axis.set_ylabel("Cumulative infections (%)", fontsize=5.5, labelpad=1)
    axis.set_ylim(bottom=0)
    axis.tick_params(length=2, width=0.6, pad=1)
    axis.spines[["top", "right"]].set_visible(False)


def _render_prediction(policies: pd.DataFrame, trajectories: pd.DataFrame, output: Path, dpi: int) -> None:
    policy = policies.set_index("policy_id").loc["representative"]
    trajectory = _trajectory(trajectories, "representative")
    lift_time = _transition_time(trajectory)
    time = trajectory["time_days"].to_numpy(dtype=float)
    infection = 100 * trajectory["cumulative_infections_fraction"].to_numpy(dtype=float)
    first_final = 100 * float(policy["predicted_first_final"])
    second_final = 100 * float(policy["predicted_second_final"])

    fig, axis = plt.subplots(figsize=FIGURE_SIZE)
    axis.plot(time, infection, color=COLORS["representative"], linewidth=1.25, label="Simulation", zorder=3)
    axis.hlines(first_final, time[0], lift_time, colors="#0072B2", linestyles="--", linewidth=0.8,
                label="Predicted on-intervention final size", zorder=2)
    axis.hlines(second_final, lift_time, time[-1], colors="#D55E00", linestyles="--", linewidth=0.8,
                label="Predicted post-withdrawal final size", zorder=2)
    _axis(axis, lift_time)
    axis.set_xlim(0, 500)
    axis.set_xticks([0, 150, 300, 500])
    axis.set_ylim(0, 70)
    axis.set_yticks([0, 35, 70])
    axis.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, fontsize=4.8,
                ncol=1, handlelength=1.4, labelspacing=0.25, borderaxespad=0.4, borderpad=0.2)
    fig.tight_layout(pad=0.25)
    fig.savefig(output, dpi=dpi, facecolor="white")
    plt.close(fig)


def _plot_alternatives(axis: plt.Axes, trajectories: pd.DataFrame, policy_ids: tuple[str, ...]) -> None:
    for index, policy_id in enumerate(policy_ids):
        rows = _trajectory(trajectories, policy_id)
        axis.plot(rows["time_days"], 100 * rows["cumulative_infections_fraction"],
                  color="#aab0b7", linewidth=0.7, alpha=0.7, zorder=1,
                  label="Alternatives" if index == 0 else "_nolegend_")


def _render_first_comparison(trajectories: pd.DataFrame, output: Path, dpi: int) -> None:
    """Compare first-final allocations only while screening is active."""
    screened = trajectories.loc[trajectories["phase"] == "screening"]
    selected = _trajectory(screened, "first_opt")
    lift_time = _transition_time(_trajectory(trajectories, "first_opt"))
    fig, axis = plt.subplots(figsize=FIRST_FIGURE_SIZE)
    _plot_alternatives(axis, screened, ("representative", "second_opt", "alternative_older"))
    axis.plot(selected["time_days"], 100 * selected["cumulative_infections_fraction"],
              color=COLORS["first_opt"], linewidth=1.3, label="On-intervention\noptimized", zorder=3)
    _axis(axis)
    axis.set_xlim(0, lift_time)
    axis.set_xticks(np.linspace(0, lift_time, 4))
    axis.set_ylim(0, 75)
    axis.set_yticks([0, 25, 50, 75])
    axis.legend(loc="lower right", frameon=False, fontsize=5.0, handlelength=1.4, labelspacing=0.2)
    fig.tight_layout(pad=0.25)
    fig.savefig(output, dpi=dpi, facecolor="white")
    plt.close(fig)


def _render_second_comparison(trajectories: pd.DataFrame, output: Path, dpi: int) -> None:
    """Highlight the first-opt rebound against the second-final allocation."""
    first = _trajectory(trajectories, "first_opt")
    second = _trajectory(trajectories, "second_opt")
    lift_time = _transition_time(second)
    fig, axis = plt.subplots(figsize=FIGURE_SIZE)
    _plot_alternatives(axis, trajectories, ("representative", "alternative_older"))
    axis.plot(first["time_days"], 100 * first["cumulative_infections_fraction"],
              color=COLORS["first_opt"], linestyle="--", linewidth=1.2,
              label="On-intervention optimized", zorder=3)
    axis.plot(second["time_days"], 100 * second["cumulative_infections_fraction"],
              color=COLORS["second_opt"], linewidth=1.3,
              label="Post-withdrawal optimized", zorder=3)
    _axis(axis, lift_time)
    axis.set_xlim(0, 400)
    axis.set_xticks([0, 100, 200, 300, 400])
    axis.set_ylim(0, 75)
    axis.set_yticks([0, 25, 50, 75])
    axis.legend(loc="lower right", frameon=False, fontsize=4.7, handlelength=1.4, labelspacing=0.2)
    fig.tight_layout(pad=0.25)
    fig.savefig(output, dpi=dpi, facecolor="white")
    plt.close(fig)


def render_all(result_root: Path = DEFAULT_RESULTS, figure_root: Path = DEFAULT_FIGURES, dpi: int = 300) -> tuple[Path, Path, Path]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    policies, trajectories = _load_results(result_root.resolve())
    _style()
    root = _inside_figures(figure_root)
    root.mkdir(parents=True, exist_ok=True)
    paths = tuple(root / f"screening_case_study_{name}.png" for name in ("prediction", "first_opt", "second_opt"))
    _render_prediction(policies, trajectories, paths[0], dpi)
    _render_first_comparison(trajectories, paths[1], dpi)
    _render_second_comparison(trajectories, paths[2], dpi)
    return paths


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-root", type=Path, default=DEFAULT_RESULTS)
    parser.add_argument("--figure-root", type=Path, default=DEFAULT_FIGURES)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    for path in render_all(args.result_root, args.figure_root, args.dpi):
        print(path.relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
