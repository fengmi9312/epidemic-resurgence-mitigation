"""Render closure or screening first-opt/second-opt comparison heatmaps."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
FIGURES_ROOT = PROJECT_ROOT / "figures"
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FuncFormatter, PercentFormatter
import numpy as np
import pandas as pd


DEFAULT_OUTPUT_DIR = FIGURES_ROOT


@dataclass(frozen=True)
class StudySpec:
    first_opt_root: Path
    second_opt_root: Path
    first_opt_study: str
    second_opt_study: str
    total_column: str
    buffer_total_column: str
    intervention_label: str
    output_prefix: str
    profile_label: str | None = None


STUDIES = {
    "closure": StudySpec(
        PROJECT_ROOT / "outputs" / "first_opt_dynamics" / "v2",
        PROJECT_ROOT / "outputs" / "second_opt_dynamics" / "v1",
        "first_opt_dynamics/v2",
        "second_opt_dynamics/v1",
        "target_closure_total",
        "buffer_closure_total",
        "closure",
        "first_opt_dynamics_v2",
    ),
    "screening_v5": StudySpec(
        PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / "v5",
        PROJECT_ROOT / "outputs" / "second_opt_screening_dynamics" / "v5",
        "first_opt_screening_dynamics/v5",
        "second_opt_screening_dynamics/v5",
        "target_screening_total",
        "buffer_screening_total",
        "screening",
        "first_opt_screening_dynamics_v5",
        "Weibull screening profile: shape 3, scale 2.6154 days; effective infectiousness reduction 90%",
    ),
    "screening_v6": StudySpec(
        PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / "v6",
        PROJECT_ROOT / "outputs" / "second_opt_screening_dynamics" / "v6",
        "first_opt_screening_dynamics/v6",
        "second_opt_screening_dynamics/v6",
        "target_screening_total",
        "buffer_screening_total",
        "screening",
        "first_opt_screening_dynamics_v6",
        "Weibull screening profile: shape 3, scale 3.4778 days; effective infectiousness reduction 80%",
    ),
    "screening_v7": StudySpec(
        PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / "v7",
        PROJECT_ROOT / "outputs" / "second_opt_screening_dynamics" / "v7",
        "first_opt_screening_dynamics/v7",
        "second_opt_screening_dynamics/v7",
        "target_screening_total",
        "buffer_screening_total",
        "screening",
        "first_opt_screening_dynamics_v7",
        "Weibull screening profile: shape 3, scale 4.1982 days; effective infectiousness reduction 70%",
    ),
}
OBJECTIVES = {
    "cumulative_infections": {
        "title": "Cumulative infections objective",
        "scale": 100.0,
        "colorbar": "Cumulative infections (% of population)",
    },
    "deaths": {
        "title": "Deaths objective",
        "scale": 100_000.0,
        "colorbar": "Cumulative deaths per 100,000 population",
    },
    "yll": {
        "title": "Years of life lost objective",
        "scale": 100_000.0,
        "colorbar": "Cumulative YLL per 100,000 population",
    },
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _inside_figures(path: Path) -> Path:
    resolved = path.resolve()
    try:
        resolved.relative_to(FIGURES_ROOT.resolve())
    except ValueError as error:
        raise ValueError(f"output directory must remain inside {FIGURES_ROOT}: {resolved}") from error
    return resolved


def _load_validated_summary(result_root: Path, study_name: str, required: set[str], total_column: str, *, objectives: tuple[str, ...] = tuple(OBJECTIVES)) -> tuple[pd.DataFrame, dict, str]:
    validation_path = result_root / "validation.json"
    metadata_path = result_root / "run_metadata.json"
    summary_path = result_root / "summary.csv.gz"
    for path in (validation_path, metadata_path, summary_path):
        if not path.is_file():
            raise FileNotFoundError(f"required result is missing: {path}")

    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    expected_study, expected_version = study_name.split("/", maxsplit=1)
    expected_identity = (expected_study, expected_version)
    if (validation.get("study"), validation.get("version")) != expected_identity or (metadata.get("study"), metadata.get("version")) != expected_identity:
        raise ValueError(f"{study_name} validation or metadata identifies a different study")
    if validation.get("config_sha256") != metadata.get("config_sha256") or validation.get("code_sha256") != metadata.get("code_sha256"):
        raise ValueError(f"{study_name} validation and metadata provenance do not agree")
    if validation.get("error_count") != 0 or validation.get("status") not in {"valid", "valid_with_warnings"}:
        raise ValueError(f"{study_name} did not pass aggregate validation")
    if metadata.get("status") not in {"complete", "complete_with_warnings"}:
        raise ValueError(f"{study_name} metadata is not complete")

    summary_sha256 = _sha256(summary_path)
    summary_receipt = metadata.get("artifacts", {}).get("summary", {})
    expected_rows = 10_201 * len(objectives)
    if summary_receipt.get("sha256") != summary_sha256 or summary_receipt.get("rows") != expected_rows:
        raise ValueError(f"{study_name} summary.csv.gz does not match its validated metadata")

    data = pd.read_csv(summary_path)
    missing = sorted(required.difference(data.columns))
    if missing:
        raise ValueError(f"{study_name} summary.csv.gz is missing columns: {missing}")
    if len(data) != expected_rows or set(data["objective"]) != set(objectives) or data[list(required)].isna().any().any():
        raise ValueError(f"{study_name} summary.csv.gz is incomplete")
    numeric_required = required.difference({"objective", "vaccination_status"})
    if not np.isfinite(data[list(numeric_required)].to_numpy(dtype=float)).all():
        raise ValueError(f"{study_name} summary.csv.gz contains a non-finite plotted value")

    reference_grid = None
    for objective in objectives:
        rows = data.loc[data["objective"] == objective]
        if len(rows) != 10_201 or rows.duplicated(["r0", total_column]).any():
            raise ValueError(f"{study_name} {objective} does not contain one complete 101 x 101 grid")
        grid = (tuple(sorted(rows["r0"].unique())), tuple(sorted(rows[total_column].unique())))
        if len(grid[0]) != 101 or len(grid[1]) != 101 or (reference_grid is not None and grid != reference_grid):
            raise ValueError(f"{study_name} objective grids are incomplete or inconsistent")
        reference_grid = grid
    return data, metadata, summary_sha256


def _first_opt_required_columns(study: StudySpec) -> set[str]:
    required = {
        "objective",
        "r0",
        study.total_column,
        "vaccination_status",
        "vaccination_total_coverage_equivalent",
        study.buffer_total_column,
        "buffer_selection_agreement",
    }
    for objective in OBJECTIVES:
        required.update(
            {
                f"first_opt_first_{objective}_normalized",
                f"first_opt_second_{objective}_normalized",
                f"vaccination_second_{objective}_normalized",
                f"buffer_third_{objective}_normalized",
            }
        )
    return required


def _second_opt_required_columns(study: StudySpec) -> set[str]:
    required = {"objective", "r0", study.total_column, "second_opt_search_agreement"}
    for objective in OBJECTIVES:
        required.update(
            {
                f"second_opt_first_{objective}_normalized",
                f"second_opt_second_{objective}_normalized",
            }
        )
    return required


def _assert_matching_grids(first_opt_data: pd.DataFrame, second_opt_data: pd.DataFrame, total_column: str) -> None:
    keys = ["objective", "r0", total_column]
    first_grid = first_opt_data[keys].sort_values(keys).reset_index(drop=True)
    second_grid = second_opt_data[keys].sort_values(keys).reset_index(drop=True)
    if not first_grid.equals(second_grid):
        raise ValueError("first-opt and second-opt summaries do not use the same objective, R0, and intervention-total grid")


def _matrix(rows: pd.DataFrame, column: str, total_column: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pivot = rows.pivot(index=total_column, columns="r0", values=column).sort_index().sort_index(axis=1)
    return pivot.to_numpy(), pivot.columns.to_numpy(dtype=float), pivot.index.to_numpy(dtype=float)


def _cell_edges(values: np.ndarray) -> np.ndarray:
    midpoints = (values[:-1] + values[1:]) / 2.0
    return np.concatenate(([values[0] - (midpoints[0] - values[0])], midpoints, [values[-1] + (values[-1] - midpoints[-1])]))


def _draw_heatmap(ax, values: np.ndarray, r0_values: np.ndarray, closure_totals: np.ndarray, *, cmap: str, norm: Normalize):
    return ax.pcolormesh(_cell_edges(r0_values), _cell_edges(closure_totals), values, cmap=cmap, norm=norm, shading="flat", rasterized=True)


def _format_axes(ax) -> None:
    ax.set_xlim(0.95, 11.05)
    ax.set_ylim(-0.005, 1.005)
    ax.xaxis.set_major_locator(FixedLocator([1, 3, 5, 7, 9, 11]))
    ax.yaxis.set_major_locator(FixedLocator([0, 0.2, 0.4, 0.6, 0.8, 1.0]))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1.0, decimals=0))
    ax.tick_params(length=3, width=0.8)


def _plot_objective(first_opt_data: pd.DataFrame, second_opt_data: pd.DataFrame, study: StudySpec, objective: str, resource_max: float, output_dir: Path, dpi: int, first_opt_sha256: str, second_opt_sha256: str) -> Path:
    spec = OBJECTIVES[objective]
    first_rows = first_opt_data.loc[first_opt_data["objective"] == objective].copy()
    second_rows = second_opt_data.loc[second_opt_data["objective"] == objective].copy()
    burden_specs = (
        (first_rows, f"first_opt_first_{objective}_normalized", "(a) First-final with first-opt"),
        (second_rows, f"second_opt_first_{objective}_normalized", "(b) First-final with second-opt\n(no vaccination or buffer)"),
        (first_rows, f"first_opt_second_{objective}_normalized", "(c) Second-final after full reopening\n(first-opt only; no vaccination or buffer)"),
        (second_rows, f"second_opt_second_{objective}_normalized", "(d) Second-final after full reopening\n(second-opt only; no vaccination or buffer)"),
        (first_rows, f"vaccination_second_{objective}_normalized", "(e) Second-final with minimum vaccination"),
        (first_rows, f"buffer_third_{objective}_normalized", "(f) Third-final after buffer withdrawal"),
    )
    burden_matrices = []
    burden_titles = []
    for rows, column, title in burden_specs:
        matrix, r0_values, intervention_totals = _matrix(rows, column, study.total_column)
        burden_matrices.append(matrix * spec["scale"])
        burden_titles.append(title)

    vaccination, _, _ = _matrix(first_rows, "vaccination_total_coverage_equivalent", study.total_column)
    vaccination_status, _, _ = _matrix(first_rows, "vaccination_status", study.total_column)
    buffer_total, _, _ = _matrix(first_rows, study.buffer_total_column, study.total_column)
    buffer_agreement, _, _ = _matrix(first_rows, "buffer_selection_agreement", study.total_column)
    second_opt_agreement, _, _ = _matrix(second_rows, "second_opt_search_agreement", study.total_column)
    vaccination *= 100.0
    buffer_total *= 100.0
    vaccination_infeasible = vaccination_status == "infeasible_with_configured_efficacy"
    burden_matrices[4] = np.where(vaccination_infeasible, np.nan, burden_matrices[4])
    vaccination = np.where(vaccination_infeasible, np.nan, vaccination)
    buffer_agreement = buffer_agreement.astype(bool)
    second_opt_agreement = second_opt_agreement.astype(bool)

    outcome_max = max(float(np.nanmax(matrix)) for matrix in burden_matrices)
    outcome_norm = Normalize(vmin=0.0, vmax=outcome_max)
    resource_norm = Normalize(vmin=0.0, vmax=resource_max)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 11,
            "figure.titlesize": 15,
        }
    )
    fig, axes = plt.subplots(4, 2, figsize=(13, 18), sharex=True, sharey=True, layout="constrained")

    burden_axes = tuple(axes[:3].flat)
    burden_image = None
    for ax, matrix, title in zip(burden_axes, burden_matrices, burden_titles, strict=True):
        burden_image = _draw_heatmap(ax, matrix, r0_values, intervention_totals, cmap="magma", norm=outcome_norm)
        ax.set_title(title, loc="left")
        _format_axes(ax)

    resource_image = _draw_heatmap(axes[3, 0], vaccination, r0_values, intervention_totals, cmap="viridis", norm=resource_norm)
    axes[3, 0].set_title("(g) Minimum vaccination", loc="left")
    _format_axes(axes[3, 0])
    _draw_heatmap(axes[3, 1], buffer_total, r0_values, intervention_totals, cmap="viridis", norm=resource_norm)
    axes[3, 1].set_title(f"(h) Buffer {study.intervention_label} total", loc="left")
    _format_axes(axes[3, 1])

    grid_r0, grid_total = np.meshgrid(r0_values, intervention_totals)
    second_opt_unresolved = ~second_opt_agreement
    second_opt_warning = f"Repeat mismatch; best-found shown (n={int(second_opt_unresolved.sum()):,})"
    for ax in (axes[0, 1], axes[1, 1]):
        ax.scatter(
            grid_r0[second_opt_unresolved],
            grid_total[second_opt_unresolved],
            s=1.2,
            c="#bdbdbd",
            marker=".",
            linewidths=0,
            alpha=0.7,
            rasterized=True,
            label=second_opt_warning if ax is axes[1, 1] else None,
        )
    axes[1, 1].legend(loc="upper right", bbox_to_anchor=(1.0, -0.015), borderaxespad=0.0, fontsize=8, markerscale=4, framealpha=0.9)

    buffer_unresolved = ~buffer_agreement
    buffer_warning = f"Repeat mismatch; best-found shown (n={int(buffer_unresolved.sum()):,})"
    for ax in (axes[2, 1], axes[3, 1]):
        ax.scatter(
            grid_r0[buffer_unresolved],
            grid_total[buffer_unresolved],
            s=1.2,
            c="#bdbdbd",
            marker=".",
            linewidths=0,
            alpha=0.7,
            rasterized=True,
            label=buffer_warning if ax is axes[3, 1] else None,
        )
    axes[3, 1].legend(loc="lower right", bbox_to_anchor=(1.03, 1.015), borderaxespad=0.0, fontsize=8, markerscale=4, framealpha=0.9)

    infeasible_warning = f"Crosses: Rt target infeasible at full vaccination (n={int(vaccination_infeasible.sum()):,})"
    for ax in (axes[2, 0], axes[3, 0]):
        ax.scatter(
            grid_r0[vaccination_infeasible],
            grid_total[vaccination_infeasible],
            s=4.0,
            c="#4d4d4d",
            marker="x",
            linewidths=0.35,
            alpha=0.8,
            rasterized=True,
            label=infeasible_warning if ax is axes[3, 0] else None,
        )
    if vaccination_infeasible.any():
        axes[3, 0].legend(loc="lower right", fontsize=8, markerscale=2, framealpha=0.9)

    outcome_colorbar = fig.colorbar(burden_image, ax=list(axes[:3].flat), fraction=0.025, pad=0.02)
    outcome_colorbar.set_label(spec["colorbar"])
    if objective != "cumulative_infections":
        outcome_colorbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
    resource_colorbar = fig.colorbar(resource_image, ax=list(axes[3]), fraction=0.025, pad=0.02)
    resource_colorbar.set_label("Population-weighted intervention total (%)")

    profile_suffix = "" if study.profile_label is None else f"\n{study.profile_label}"
    fig.suptitle(f"First-opt continuation and second-opt comparison — {spec['title']}{profile_suffix}")
    fig.supxlabel(r"Basic reproduction number, $R_0$")
    fig.supylabel(f"First-stage target {study.intervention_label} total")

    output_path = output_dir / f"{study.output_prefix}_{objective}_heatmaps.png"
    fig.savefig(
        output_path,
        dpi=dpi,
        facecolor="white",
        metadata={
            "Title": f"First-opt continuation and second-opt comparison heatmaps: {objective}",
            "Description": f"Validated first-opt summary SHA-256: {first_opt_sha256}; validated second-opt summary SHA-256: {second_opt_sha256}",
            "Software": f"Matplotlib {matplotlib.__version__}",
        },
    )
    plt.close(fig)
    return output_path


def render_heatmaps(first_opt_result_root: Path, second_opt_result_root: Path, output_dir: Path, dpi: int, study: StudySpec = STUDIES["closure"]) -> list[Path]:
    first_opt_data, _, first_opt_sha256 = _load_validated_summary(first_opt_result_root.resolve(), study.first_opt_study, _first_opt_required_columns(study), study.total_column)
    second_opt_data, _, second_opt_sha256 = _load_validated_summary(second_opt_result_root.resolve(), study.second_opt_study, _second_opt_required_columns(study), study.total_column)
    _assert_matching_grids(first_opt_data, second_opt_data, study.total_column)
    allowed_vaccination_statuses = {"already_below_target", "validated_minimum", "infeasible_with_configured_efficacy"}
    unknown_statuses = set(first_opt_data["vaccination_status"].unique()).difference(allowed_vaccination_statuses)
    if unknown_statuses:
        raise ValueError(f"first-opt summary contains unknown vaccination statuses: {sorted(unknown_statuses)}")
    output_dir = _inside_figures(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    feasible_vaccination = first_opt_data.loc[first_opt_data["vaccination_status"] != "infeasible_with_configured_efficacy", "vaccination_total_coverage_equivalent"]
    raw_resource_max = 100.0 * max(float(feasible_vaccination.max()), float(first_opt_data[study.buffer_total_column].max()))
    resource_max = max(5.0, 5.0 * np.ceil(raw_resource_max / 5.0))
    return [
        _plot_objective(first_opt_data, second_opt_data, study, objective, resource_max, output_dir, dpi, first_opt_sha256, second_opt_sha256)
        for objective in OBJECTIVES
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervention", choices=tuple(STUDIES), default="closure")
    parser.add_argument("--result-root", "--first-opt-result-root", dest="first_opt_result_root", type=Path)
    parser.add_argument("--second-opt-result-root", type=Path)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    study = STUDIES[args.intervention]
    first_opt_result_root = study.first_opt_root if args.first_opt_result_root is None else args.first_opt_result_root
    second_opt_result_root = study.second_opt_root if args.second_opt_result_root is None else args.second_opt_result_root
    for path in render_heatmaps(first_opt_result_root, second_opt_result_root, args.output_dir, args.dpi, study):
        print(path.relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
