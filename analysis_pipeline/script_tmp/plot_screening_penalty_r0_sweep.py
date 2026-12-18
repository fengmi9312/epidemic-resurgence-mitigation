"""Plot the validated terminal-only v6 screening-penalty R0 sweep."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
from pathlib import Path
from typing import Iterable


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT_ROOT = PROJECT_ROOT / "outputs/screening_penalty_r0_sweep/v6"
DEFAULT_OUTPUT_ROOT = PROJECT_ROOT / "figures/tmp"
DEFAULT_MANIFEST = PROJECT_ROOT / "analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json"
MATPLOTLIB_CACHE = PROJECT_ROOT / "analysis_pipeline/logs/screening_penalty_r0_sweep/matplotlib"
PROTECTED_ROOTS = tuple((PROJECT_ROOT / name).resolve() for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"))


def writable(path: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to(PROJECT_ROOT) or any(resolved.is_relative_to(root) for root in PROTECTED_ROOTS):
        raise ValueError(f"output leaves a writable repository-owned directory: {path}")
    return resolved


MATPLOTLIB_CACHE.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(MATPLOTLIB_CACHE)
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from experiments.screening_penalty_r0_sweep.aggregate import PENALTY_FIELDS, SUMMARY_FIELDS


OBJECTIVES = ("cumulative_infections", "deaths", "yll")
PENALTIES = ("total", "fairness", "age", "first_final")
STRATEGIES = ("baseline", *PENALTIES)
ALL_CAPS = (0.001, 0.005, 0.01, 0.02, 0.05)
DISPLAY_CAPS = (0.01, 0.02, 0.05)
R0_VALUES = np.round(np.arange(1.0, 11.0 + 0.05, 0.1), 10)
PREFIX = "screening_penalty_v6_r0_sweep"

OBJECTIVE_LABELS = {
    "cumulative_infections": "Cumulative infections",
    "deaths": "Deaths",
    "yll": "Years of life lost",
}
LEVEL_SCALES = {"cumulative_infections": 100.0, "deaths": 100_000.0, "yll": 100_000.0}
LEVEL_UNITS = {
    "cumulative_infections": "% of population",
    "deaths": "per 100,000 population",
    "yll": "years per 100,000 population",
}
STRATEGY_LABELS = {
    "baseline": "Unpenalized second-final baseline",
    "total": "Minimum screening total",
    "fairness": "More equal per-capita screening",
    "age": "Older-age preference",
    "first_final": "Minimum first-final objective",
}
STRATEGY_COLORS = {
    "baseline": "#242B36",
    "total": "#0072B2",
    "fairness": "#D55E00",
    "age": "#7B3294",
    "first_final": "#00854A",
}
STRATEGY_STYLES = {
    "baseline": (0, (4, 2)),
    "total": "-",
    "fairness": (0, (5, 2)),
    "age": (0, (5, 1.6, 1.2, 1.6)),
    "first_final": (0, (1.1, 1.6)),
}
STRATEGY_MARKERS = {"baseline": "o", "total": "s", "fairness": "D", "age": "^", "first_final": "v"}
PENALTY_LABELS = {
    "total": "Screening total",
    "fairness": "Per-capita inequality",
    "age": "Departure from older-age preference",
    "first_final": "First-final objective",
}
CAP_COLORS = {0.01: "#0072B2", 0.02: "#D55E00", 0.05: "#00854A"}
CAP_MARKERS = {0.01: "o", 0.02: "s", 0.05: "D"}
PENALTY_BASELINE_ATOL = 1e-12
SCREENING_GROUPS = ("0–19", "20–39", "40–59", "60+")
SCREENING_COLUMNS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")
AGE_COLORS = ("#0072B2", "#E69F00", "#009E73", "#CC79A7")
AGE_MARKERS = ("o", "s", "D", "^")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def check_artifact(input_root: Path, metadata: dict, name: str, filename: str) -> Path:
    path = input_root / filename
    record = metadata.get("artifacts", {}).get(name)
    if not path.is_file() or not isinstance(record, dict):
        raise FileNotFoundError(f"missing aggregate artifact or receipt: {name}")
    if Path(str(record.get("path", ""))).name != filename:
        raise ValueError(f"run metadata points {name} to an unexpected file")
    if record.get("bytes") != path.stat().st_size or record.get("sha256") != sha256(path):
        raise ValueError(f"aggregate artifact digest mismatch: {filename}")
    return path


def _read_csv(path: Path, fields: tuple[str, ...]) -> pd.DataFrame:
    data = pd.read_csv(path, compression="gzip")
    if tuple(data.columns) != fields:
        raise ValueError(f"aggregate table schema mismatch: {path.name}")
    return data


def _check_grid(data: pd.DataFrame, penalties: pd.DataFrame, metadata: dict, receipt: dict) -> None:
    expected_policy_count = len(R0_VALUES) * len(OBJECTIVES) * (1 + len(PENALTIES) * len(ALL_CAPS))
    expected_penalty_count = expected_policy_count * len(PENALTIES)
    expected_metadata = {
        "study": "screening_penalty_r0_sweep",
        "version": "v6",
        "r0_values": R0_VALUES.tolist(),
        "objectives": list(OBJECTIVES),
        "penalties": list(PENALTIES),
        "loss_caps": list(ALL_CAPS),
        "expected_cell_count": len(R0_VALUES),
        "cell_count": len(R0_VALUES),
        "expected_policy_count": expected_policy_count,
        "policy_count": expected_policy_count,
        "penalty_comparison_count": expected_penalty_count,
    }
    for key, expected in expected_metadata.items():
        if metadata.get(key) != expected:
            raise ValueError(f"run_metadata.{key} is incompatible with the plotted sweep")
    if receipt.get("stage") != "aggregate" or receipt.get("status") not in {"valid", "valid_with_warnings"} or receipt.get("error_count") != 0:
        raise ValueError("aggregate validation receipt is not valid")
    if receipt.get("study") != metadata["study"] or receipt.get("version") != metadata["version"]:
        raise ValueError("aggregate validation receipt identifies a different study")
    if receipt.get("config_sha256") != metadata.get("config_sha256") or receipt.get("code_sha256") != metadata.get("code_sha256"):
        raise ValueError("aggregate validation receipt provenance differs from run metadata")
    if receipt.get("summary_rows") != expected_policy_count or receipt.get("penalty_comparison_rows") != expected_penalty_count or receipt.get("policy_count") != expected_policy_count:
        raise ValueError("aggregate validation receipt has incomplete policy coverage")
    if len(data) != expected_policy_count or len(penalties) != expected_penalty_count:
        raise ValueError("aggregate table row counts differ from the declared complete sweep")
    if data["sweep_policy_id"].duplicated().any():
        raise ValueError("summary has duplicate sweep policy identifiers")
    if penalties.duplicated(["sweep_policy_id", "penalty"]).any():
        raise ValueError("penalty comparison has duplicate policy/penalty rows")
    if not np.array_equal(np.sort(data["r0"].unique()), R0_VALUES):
        raise ValueError("summary R0 coordinates are incomplete")
    if set(data["objective"]) != set(OBJECTIVES) or set(data["strategy"]) != set(STRATEGIES):
        raise ValueError("summary objectives or strategies differ from the declared design")
    if set(penalties["penalty"]) != set(PENALTIES):
        raise ValueError("penalty comparison omits a declared penalty")
    if not data["feasible"].map(lambda value: value is True or str(value).lower() == "true").all():
        raise ValueError("summary contains an infeasible selected policy")
    numeric = ["r0", "actual_relative_loss", "constraint_residual", "screening_total", *SCREENING_COLUMNS]
    if not np.isfinite(data[numeric].to_numpy(dtype=float)).all():
        raise ValueError("summary contains non-finite required values")
    if np.any(data[list(SCREENING_COLUMNS)].to_numpy(dtype=float) < -1e-12) or np.any(data[list(SCREENING_COLUMNS)].to_numpy(dtype=float) > 1.0 + 1e-12):
        raise ValueError("summary screening intensities leave [0, 1]")
    expected_nonbaseline = {(strategy, cap) for strategy in PENALTIES for cap in ALL_CAPS}
    for (_, _), group in data.groupby(["r0", "objective"], sort=False):
        baseline = group[group["strategy"] == "baseline"]
        if len(baseline) != 1 or not pd.isna(baseline.iloc[0]["loss_cap"]):
            raise ValueError("each R0/objective requires one cap-free baseline")
        other = group[group["strategy"] != "baseline"]
        identities = {(str(row.strategy), float(row.loss_cap)) for row in other.itertuples()}
        if identities != expected_nonbaseline or len(other) != len(expected_nonbaseline):
            raise ValueError("an R0/objective policy grid is incomplete")
        if np.any(other["actual_relative_loss"].to_numpy(dtype=float) > other["loss_cap"].to_numpy(dtype=float) + 1e-9):
            raise ValueError("a selected policy exceeds its second-final loss cap")
    if set(penalties["sweep_policy_id"]) != set(data["sweep_policy_id"]):
        raise ValueError("summary and penalty comparison identify different policies")


def load_results(input_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    input_root = input_root.resolve()
    metadata_path = input_root / "run_metadata.json"
    receipt_path = input_root / "validation.json"
    if not metadata_path.is_file() or not receipt_path.is_file():
        raise FileNotFoundError("run_metadata.json and validation.json are required before plotting")
    metadata, receipt = read_json(metadata_path), read_json(receipt_path)
    summary_path = check_artifact(input_root, metadata, "summary", "summary.csv.gz")
    penalty_path = check_artifact(input_root, metadata, "penalty_comparison", "penalty_comparison.csv.gz")
    data = _read_csv(summary_path, SUMMARY_FIELDS)
    penalties = _read_csv(penalty_path, PENALTY_FIELDS)
    _check_grid(data, penalties, metadata, receipt)
    source = {
        "input_root": str(input_root),
        "metadata_sha256": sha256(metadata_path),
        "validation_sha256": sha256(receipt_path),
        "validation_status": receipt["status"],
        "validation_warning_count": receipt.get("warning_count", 0),
        "summary_sha256": sha256(summary_path),
        "penalty_comparison_sha256": sha256(penalty_path),
        "policy_count": len(data),
        "r0_count": len(R0_VALUES),
    }
    return data, penalties, source


def _curve(data: pd.DataFrame, objective: str, strategy: str, cap: float | None) -> pd.DataFrame:
    selected = data[(data["objective"] == objective) & (data["strategy"] == strategy)]
    selected = selected[selected["loss_cap"].isna()] if strategy == "baseline" else selected[np.isclose(selected["loss_cap"], cap)]
    selected = selected.sort_values("r0")
    if len(selected) != len(R0_VALUES) or not np.array_equal(selected["r0"].to_numpy(dtype=float), R0_VALUES):
        raise ValueError(f"incomplete plotting curve: {objective}/{strategy}/{cap}")
    return selected


def _penalty_curve(data: pd.DataFrame, objective: str, penalty: str, cap: float) -> pd.DataFrame:
    selected = data[(data["objective"] == objective) & (data["strategy"] == penalty) & (data["penalty"] == penalty)]
    selected = selected[np.isclose(selected["loss_cap"], cap)].sort_values("r0")
    if len(selected) != len(R0_VALUES) or not np.array_equal(selected["r0"].to_numpy(dtype=float), R0_VALUES):
        raise ValueError(f"incomplete penalty curve: {objective}/{penalty}/{cap}")
    return selected


def _relative_penalty_reduction(rows: pd.DataFrame) -> np.ndarray:
    baseline = rows["baseline_penalty"].to_numpy(dtype=float)
    strategy = rows["strategy_penalty"].to_numpy(dtype=float)
    reduction = np.full(len(rows), np.nan, dtype=float)
    defined = np.abs(baseline) > PENALTY_BASELINE_ATOL
    reduction[defined] = 100.0 * (baseline[defined] - strategy[defined]) / baseline[defined]
    return reduction


def _style_axis(axis, *, zero: bool = False) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#D9DEE7", linewidth=0.65, alpha=0.85)
    axis.tick_params(colors="#4D5A70", labelsize=8.2)
    axis.set_xlim(1.0, 11.0)
    axis.set_xticks((1, 3, 5, 7, 9, 11))
    if zero:
        axis.axhline(0.0, color="#7E8795", linewidth=0.8, zorder=0)


def _plot_strategy(axis, x: np.ndarray, y: np.ndarray, strategy: str, *, label: bool = True) -> None:
    axis.plot(x, y, color=STRATEGY_COLORS[strategy], linestyle=STRATEGY_STYLES[strategy], linewidth=1.65,
              marker=STRATEGY_MARKERS[strategy], markevery=10, markersize=3.7, markerfacecolor="white",
              markeredgewidth=0.8, label=STRATEGY_LABELS[strategy] if label else None)


def _strategy_legend(figure) -> None:
    handles = [Line2D([0], [0], color=STRATEGY_COLORS[name], linestyle=STRATEGY_STYLES[name], linewidth=1.8,
                      marker=STRATEGY_MARKERS[name], markersize=4, markerfacecolor="white", label=STRATEGY_LABELS[name]) for name in STRATEGIES]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.89), ncol=3, frameon=False, fontsize=8.7)


def _objective_suffix(objective: str) -> str:
    return objective


def _save(figure, output_root: Path, filename: str, dpi: int, source: dict) -> dict:
    path = writable(output_root / filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    pixels = [int(round(value * dpi)) for value in figure.get_size_inches()]
    figure.savefig(path, dpi=dpi, facecolor="white", metadata={
        "Title": filename.removesuffix(".png"),
        "Description": f"Validated terminal screening-penalty sweep; summary SHA-256 {source.get('summary_sha256', 'synthetic')}",
        "Software": f"Matplotlib {matplotlib.__version__}",
    })
    plt.close(figure)
    return {"file": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256(path), "pixels": pixels}


def tradeoff_figure(data: pd.DataFrame, objective: str, output_root: Path, dpi: int, source: dict) -> dict:
    figure, axes = plt.subplots(2, 3, figsize=(15.8, 7.9), sharex=True, sharey="row")
    figure.subplots_adjust(left=0.08, right=0.985, bottom=0.12, top=0.78, wspace=0.18, hspace=0.32)
    figure.suptitle(f"{OBJECTIVE_LABELS[objective]}: terminal trade-offs across $R_0$", fontsize=18, fontweight="bold", y=0.985)
    figure.text(0.5, 0.925, "v6 · Analytical final states only · Columns: allowed NPI-off loss", ha="center", fontsize=10, color="#566176")
    _strategy_legend(figure)
    baseline = _curve(data, objective, "baseline", None)
    baseline_first = baseline[f"npi_on_{objective}_normalized"].to_numpy(dtype=float)
    for column, cap in enumerate(DISPLAY_CAPS):
        for strategy in STRATEGIES:
            rows = baseline if strategy == "baseline" else _curve(data, objective, strategy, cap)
            first = 100.0 * (rows[f"npi_on_{objective}_normalized"].to_numpy(dtype=float) / baseline_first - 1.0)
            second = np.zeros(len(rows)) if strategy == "baseline" else 100.0 * rows["actual_relative_loss"].to_numpy(dtype=float)
            _plot_strategy(axes[0, column], R0_VALUES, first, strategy)
            _plot_strategy(axes[1, column], R0_VALUES, second, strategy)
        axes[0, column].set_title(f"NPI-off loss cap ≤ {100 * cap:g}%", fontsize=10.5, fontweight="bold", pad=7)
        axes[1, column].axhline(100.0 * cap, color="#7B8493", linestyle=(0, (2, 2)), linewidth=1.0, label="Allowed loss")
        _style_axis(axes[0, column], zero=True)
        _style_axis(axes[1, column], zero=True)
        axes[1, column].set_xlabel("Basic reproduction number, $R_0$", fontsize=9)
    axes[0, 0].set_ylabel("NPI-on first-final change\nrelative to baseline (%)", fontsize=9.4)
    axes[1, 0].set_ylabel("NPI-off second-final loss\nrelative to baseline (%)", fontsize=9.4)
    figure.text(0.08, 0.035, "Negative first-final change is an improvement; positive second-final change is a loss. Dotted horizontal lines show the allowed NPI-off loss.", fontsize=8.5, color="#566176")
    return _save(figure, output_root, f"{PREFIX}_tradeoffs_{_objective_suffix(objective)}.png", dpi, source)


def final_state_levels_figure(data: pd.DataFrame, objective: str, output_root: Path, dpi: int, source: dict) -> dict:
    figure, axes = plt.subplots(2, 3, figsize=(15.8, 7.9), sharex=True, sharey="row")
    figure.subplots_adjust(left=0.09, right=0.985, bottom=0.12, top=0.78, wspace=0.18, hspace=0.32)
    figure.suptitle(f"{OBJECTIVE_LABELS[objective]}: analytical terminal levels across $R_0$", fontsize=18, fontweight="bold", y=0.985)
    figure.text(0.5, 0.925, "v6 · Columns: allowed loss in the same NPI-off objective", ha="center", fontsize=10, color="#566176")
    _strategy_legend(figure)
    baseline = _curve(data, objective, "baseline", None)
    scale = LEVEL_SCALES[objective]
    for column, cap in enumerate(DISPLAY_CAPS):
        for strategy in STRATEGIES:
            rows = baseline if strategy == "baseline" else _curve(data, objective, strategy, cap)
            for row_index, phase in enumerate(("npi_on", "npi_off")):
                values = scale * rows[f"{phase}_{objective}_normalized"].to_numpy(dtype=float)
                _plot_strategy(axes[row_index, column], R0_VALUES, values, strategy)
        axes[0, column].set_title(f"NPI-off loss cap ≤ {100 * cap:g}%", fontsize=10.5, fontweight="bold", pad=7)
        for row_index in range(2):
            _style_axis(axes[row_index, column])
            axes[row_index, column].ticklabel_format(axis="y", style="plain", useOffset=False)
        axes[1, column].set_xlabel("Basic reproduction number, $R_0$", fontsize=9)
    axes[0, 0].set_ylabel(f"NPI-on first final\n({LEVEL_UNITS[objective]})", fontsize=9.4)
    axes[1, 0].set_ylabel(f"NPI-off second final\n({LEVEL_UNITS[objective]})", fontsize=9.4)
    figure.text(0.09, 0.035, "Both rows are cumulative analytical final states. Deaths and YLL weight the terminal infection distribution by age-specific fatality and life-loss inputs.", fontsize=8.5, color="#566176")
    return _save(figure, output_root, f"{PREFIX}_final_state_levels_{_objective_suffix(objective)}.png", dpi, source)


def allocations_figure(data: pd.DataFrame, objective: str, output_root: Path, dpi: int, source: dict) -> dict:
    figure, axes = plt.subplots(len(STRATEGIES), len(DISPLAY_CAPS), figsize=(15.8, 14.0), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.13, right=0.985, bottom=0.07, top=0.875, wspace=0.13, hspace=0.31)
    figure.suptitle(f"{OBJECTIVE_LABELS[objective]}: age-group screening intensities across $R_0$", fontsize=18, fontweight="bold", y=0.985)
    figure.text(0.5, 0.952, "v6 · Rows: strategy · Columns: allowed loss in the same NPI-off objective", ha="center", fontsize=10, color="#566176")
    handles = [Line2D([0], [0], color=color, marker=marker, markerfacecolor="white", linewidth=1.7, markersize=4, label=group)
               for group, color, marker in zip(SCREENING_GROUPS, AGE_COLORS, AGE_MARKERS, strict=True)]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.925), ncol=4, frameon=False, fontsize=9)
    baseline = _curve(data, objective, "baseline", None)
    for row_index, strategy in enumerate(STRATEGIES):
        for column, cap in enumerate(DISPLAY_CAPS):
            axis = axes[row_index, column]
            rows = baseline if strategy == "baseline" else _curve(data, objective, strategy, cap)
            for field, color, marker in zip(SCREENING_COLUMNS, AGE_COLORS, AGE_MARKERS, strict=True):
                axis.plot(R0_VALUES, 100.0 * rows[field].to_numpy(dtype=float), color=color, linewidth=1.55,
                          marker=marker, markevery=10, markersize=3.5, markerfacecolor="white", markeredgewidth=0.75)
            _style_axis(axis)
            axis.set_ylim(-2, 102)
            if row_index == 0:
                axis.set_title(f"NPI-off loss cap ≤ {100 * cap:g}%", fontsize=10.5, fontweight="bold", pad=6)
            if column == 0:
                axis.set_ylabel(f"{STRATEGY_LABELS[strategy]}\nIntensity (%)", fontsize=8.8)
            if row_index == len(STRATEGIES) - 1:
                axis.set_xlabel("Basic reproduction number, $R_0$", fontsize=9)
    figure.text(0.13, 0.018, "Intensity is the per-capita screening rate in each broad age group. The objective-specific baseline is repeated across columns for direct comparison.", fontsize=8.4, color="#566176")
    return _save(figure, output_root, f"{PREFIX}_allocations_{_objective_suffix(objective)}.png", dpi, source)


def penalty_comparison_figure(data: pd.DataFrame, objective: str, output_root: Path, dpi: int, source: dict) -> dict:
    figure, axes = plt.subplots(2, len(PENALTIES), figsize=(17.0, 8.7), sharex="col")
    figure.subplots_adjust(left=0.075, right=0.99, bottom=0.125, top=0.79, wspace=0.22, hspace=0.30)
    figure.suptitle(f"{OBJECTIVE_LABELS[objective]}: penalty strategies versus the unpenalized strategy", fontsize=18, fontweight="bold", y=0.985)
    figure.text(0.5, 0.925, "v6 · Same $R_0$ and epidemic objective in every comparison", ha="center", fontsize=10, color="#566176")
    handles = [Line2D([0], [0], color=STRATEGY_COLORS["baseline"], linestyle=STRATEGY_STYLES["baseline"], linewidth=1.9,
                      marker=STRATEGY_MARKERS["baseline"], markersize=4, markerfacecolor="white", label="No-penalty strategy")]
    handles.extend(Line2D([0], [0], color=CAP_COLORS[cap], marker=CAP_MARKERS[cap], markerfacecolor="white", linewidth=1.7,
                          markersize=4, label=f"Penalty strategy, NPI-off loss cap ≤ {100 * cap:g}%") for cap in DISPLAY_CAPS)
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.88), ncol=4, frameon=False, fontsize=8.6)
    for column, penalty in enumerate(PENALTIES):
        value_axis, reduction_axis = axes[:, column]
        reference_rows = _penalty_curve(data, objective, penalty, DISPLAY_CAPS[0])
        baseline_values = reference_rows["baseline_penalty"].to_numpy(dtype=float)
        value_axis.plot(R0_VALUES, baseline_values, color=STRATEGY_COLORS["baseline"], linestyle=STRATEGY_STYLES["baseline"],
                        linewidth=1.9, marker=STRATEGY_MARKERS["baseline"], markevery=10, markersize=3.7,
                        markerfacecolor="white", markeredgewidth=0.8, zorder=4)
        reduction_axis.axhline(0.0, color=STRATEGY_COLORS["baseline"], linestyle=STRATEGY_STYLES["baseline"], linewidth=1.9, zorder=1)
        has_undefined = False
        for cap in DISPLAY_CAPS:
            rows = _penalty_curve(data, objective, penalty, cap)
            strategy_values = rows["strategy_penalty"].to_numpy(dtype=float)
            reductions = _relative_penalty_reduction(rows)
            has_undefined = has_undefined or np.isnan(reductions).any()
            value_axis.plot(R0_VALUES, strategy_values, color=CAP_COLORS[cap], linewidth=1.65, marker=CAP_MARKERS[cap],
                            markevery=10, markersize=3.6, markerfacecolor="white", markeredgewidth=0.8)
            reduction_axis.plot(R0_VALUES, reductions, color=CAP_COLORS[cap], linewidth=1.65, marker=CAP_MARKERS[cap],
                                markevery=10, markersize=3.6, markerfacecolor="white", markeredgewidth=0.8)
        value_axis.set_title(PENALTY_LABELS[penalty], fontsize=10.2, fontweight="bold", pad=7)
        _style_axis(value_axis)
        _style_axis(reduction_axis)
        value_axis.ticklabel_format(axis="y", style="plain", useOffset=False)
        value_axis.set_ylim(bottom=0.0)
        reduction_axis.set_ylim(-5.0, 105.0)
        reduction_axis.set_xlabel("Basic reproduction number, $R_0$", fontsize=9)
        if has_undefined:
            reduction_axis.text(0.025, 0.055, "$R_0=1$: N/A (baseline ≈ 0)", transform=reduction_axis.transAxes,
                                fontsize=7.6, color="#566176")
    axes[0, 0].set_ylabel("Penalty value", fontsize=9.4)
    axes[1, 0].set_ylabel("Reduction versus no-penalty\nstrategy (%)", fontsize=9.4)
    figure.text(0.075, 0.035,
                "Top: the black curve is the no-penalty strategy and colored curves are penalty-optimized strategies. Bottom: 100 × (no-penalty value − penalty-strategy value) / no-penalty value; gaps denote a baseline ≤ 10⁻¹².",
                fontsize=8.4, color="#566176")
    return _save(figure, output_root, f"{PREFIX}_penalty_comparison_{_objective_suffix(objective)}.png", dpi, source)


def penalty_reductions_figure(data: pd.DataFrame, output_root: Path, dpi: int, source: dict) -> dict:
    figure, axes = plt.subplots(len(OBJECTIVES), len(PENALTIES), figsize=(17.0, 9.2), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.08, right=0.99, bottom=0.11, top=0.80, wspace=0.16, hspace=0.32)
    figure.suptitle("Penalty reduction versus the unpenalized strategy across $R_0$", fontsize=18, fontweight="bold", y=0.985)
    figure.text(0.5, 0.925, "v6 · Same $R_0$ and epidemic objective in every comparison", ha="center", fontsize=10, color="#566176")
    handles = [Line2D([0], [0], color=STRATEGY_COLORS["baseline"], linestyle=STRATEGY_STYLES["baseline"], linewidth=1.9,
                      label="No-penalty strategy: 0% reduction")]
    handles.extend(Line2D([0], [0], color=CAP_COLORS[cap], marker=CAP_MARKERS[cap], markerfacecolor="white", linewidth=1.7,
                          markersize=4, label=f"Penalty strategy, NPI-off loss cap ≤ {100 * cap:g}%") for cap in DISPLAY_CAPS)
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.88), ncol=3, frameon=False, fontsize=9)
    finite_values = []
    for row_index, objective in enumerate(OBJECTIVES):
        for column, penalty in enumerate(PENALTIES):
            axis = axes[row_index, column]
            for cap in DISPLAY_CAPS:
                rows = _penalty_curve(data, objective, penalty, cap)
                values = _relative_penalty_reduction(rows)
                finite_values.extend(values[np.isfinite(values)].tolist())
                axis.plot(R0_VALUES, values, color=CAP_COLORS[cap], linewidth=1.65, marker=CAP_MARKERS[cap],
                          markevery=10, markersize=3.6, markerfacecolor="white", markeredgewidth=0.8)
            _style_axis(axis)
            axis.axhline(0.0, color=STRATEGY_COLORS["baseline"], linestyle=STRATEGY_STYLES["baseline"], linewidth=1.7, zorder=1)
            if row_index == 0:
                axis.set_title(PENALTY_LABELS[penalty], fontsize=10.2, fontweight="bold", pad=7)
            if column == 0:
                axis.set_ylabel(f"Optimize {OBJECTIVE_LABELS[objective]}\nReduction (%)", fontsize=8.8)
            if row_index == len(OBJECTIVES) - 1:
                axis.set_xlabel("Basic reproduction number, $R_0$", fontsize=9)
    upper = max(105.0, (max(finite_values) + 5.0) if finite_values else 105.0)
    lower = min(-5.0, (min(finite_values) - 5.0) if finite_values else -5.0)
    for axis in axes.flat:
        axis.set_ylim(lower, upper)
    figure.text(0.08, 0.03, "Reduction = 100 × (no-penalty value − penalty-strategy value) / no-penalty value. Gaps denote a baseline ≤ 10⁻¹²; positive values are improvements.", fontsize=8.5, color="#566176")
    return _save(figure, output_root, f"{PREFIX}_penalty_reductions.png", dpi, source)


def render_frames(summary: pd.DataFrame, penalties: pd.DataFrame, output_root: Path, dpi: int, source: dict) -> list[dict]:
    output_root = writable(output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    records = []
    for objective in OBJECTIVES:
        records.append(tradeoff_figure(summary, objective, output_root, dpi, source))
        records.append(final_state_levels_figure(summary, objective, output_root, dpi, source))
        records.append(allocations_figure(summary, objective, output_root, dpi, source))
        records.append(penalty_comparison_figure(penalties, objective, output_root, dpi, source))
    records.append(penalty_reductions_figure(penalties, output_root, dpi, source))
    return records


def write_manifest(path: Path, records: Iterable[dict], source: dict, dpi: int) -> Path:
    path = writable(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": "1.0",
        "study": "screening_penalty_r0_sweep",
        "version": "v6",
        "status": "rendered",
        "dpi": dpi,
        "display_loss_caps": list(DISPLAY_CAPS),
        "objectives": list(OBJECTIVES),
        "strategies": list(STRATEGIES),
        "figure_count": len(records),
        "figures": list(records),
        "source": source,
        "script_sha256": sha256(Path(__file__)),
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=240)
    parser.add_argument("--input-root", type=Path, default=DEFAULT_INPUT_ROOT)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    summary, penalties, source = load_results(args.input_root)
    records = render_frames(summary, penalties, args.output_root, args.dpi, source)
    manifest = write_manifest(args.manifest, records, source, args.dpi)
    logging.info("Rendered %d figures; manifest: %s", len(records), manifest)
    print(json.dumps({"figure_count": len(records), "output_root": str(args.output_root.resolve()), "manifest": str(manifest)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
