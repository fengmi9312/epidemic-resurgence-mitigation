"""Compare free closure and free screening terminal outcomes across R0."""

from __future__ import annotations

import argparse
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
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd


CLOSURE_STUDY = ("Free closure", "second_wave_dynamics", "v1", PROJECT_ROOT / "outputs" / "second_wave_dynamics" / "v1")
SCREENING_VERSIONS = ("v5", "v6", "v7")
DEFAULT_SCREENING_VERSION = "v5"
OBJECTIVES = {
    "cumulative_infections": ("Cumulative infections objective", 100.0, "Cumulative infections\n(% of population)"),
    "deaths": ("Deaths objective", 100_000.0, "Cumulative deaths\nper 100,000 population"),
    "yll": ("Years of life lost objective", 100_000.0, "Cumulative YLL\nper 100,000 population"),
}
CURVES = (
    ("matched_total_first_opt_first", "First-final with first-opt", "#0072B2", "-", "o"),
    ("matched_total_first_opt_second", "Second-final with first-opt", "#0072B2", "--", "o"),
    ("second_opt_first", "First-final with second-opt", "#D55E00", "-", "s"),
    ("second_opt_second", "Second-final with second-opt", "#D55E00", "--", "s"),
)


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
        raise ValueError(f"output must remain inside {FIGURES_ROOT}: {resolved}") from error
    return resolved


def _boolean_values(values: pd.Series, name: str) -> np.ndarray:
    converted = values.map({True: True, False: False, "True": True, "False": False})
    if converted.isna().any():
        raise ValueError(f"{name} contains a non-Boolean value")
    return converted.to_numpy(dtype=bool)


def _required_columns() -> set[str]:
    required = {
        "objective",
        "r0_index",
        "r0",
        "second_opt_search_agreement",
        "matched_total_first_opt_search_agreement",
    }
    for objective in OBJECTIVES:
        for prefix, *_style in CURVES:
            required.add(f"{prefix}_{objective}_normalized")
    return required


def _load_validated_summary(result_root: Path, study: str, version: str, *, objectives: tuple[str, ...] = tuple(OBJECTIVES)) -> tuple[pd.DataFrame, str, dict]:
    metadata_path = result_root / "run_metadata.json"
    validation_path = result_root / "validation.json"
    summary_path = result_root / "summary.csv"
    for path in (metadata_path, validation_path, summary_path):
        if not path.is_file():
            raise FileNotFoundError(f"required result is missing: {path}")

    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    if (metadata.get("study"), metadata.get("version")) != (study, version):
        raise ValueError(f"{result_root} identifies a different study")
    if metadata.get("status") not in {"complete", "complete_with_warnings"}:
        raise ValueError(f"{study}/{version} metadata is not complete")
    if validation.get("status") not in {"valid", "valid_with_warnings"} or validation.get("error_count") != 0:
        raise ValueError(f"{study}/{version} did not pass aggregate validation")
    for digest_name in ("config_sha256", "code_sha256"):
        if metadata.get(digest_name) != validation.get(digest_name):
            raise ValueError(f"{study}/{version} metadata and validation disagree on {digest_name}")

    summary_sha256 = _sha256(summary_path)
    metadata_receipt = metadata.get("artifacts", {}).get("summary", {})
    validation_receipt = validation.get("artifacts", {}).get("summary", {})
    expected_rows = int(metadata.get("expected_cell_count", 0))
    if expected_rows != 101 * len(objectives):
        raise ValueError(f"{study}/{version} expected cell count does not match its objective and R0 grid")
    if metadata_receipt.get("sha256") != summary_sha256 or validation_receipt.get("sha256") != summary_sha256:
        raise ValueError(f"{study}/{version} summary hash does not match its receipts")
    if metadata.get("artifacts", {}).get("summary_rows") != expected_rows or validation_receipt.get("rows") != expected_rows:
        raise ValueError(f"{study}/{version} summary row receipt is inconsistent")

    data = pd.read_csv(summary_path)
    required = _required_columns()
    missing = sorted(required.difference(data.columns))
    if missing:
        raise ValueError(f"{study}/{version} summary is missing columns: {missing}")
    if len(data) != expected_rows or data[list(required)].isna().any().any():
        raise ValueError(f"{study}/{version} summary is incomplete")
    _boolean_values(data["second_opt_search_agreement"], "second_opt_search_agreement")
    _boolean_values(data["matched_total_first_opt_search_agreement"], "matched_total_first_opt_search_agreement")

    r0_contract = metadata["config"]["study"]["r0"]
    expected_r0 = float(r0_contract["start"]) + float(r0_contract["step"]) * np.arange(int(r0_contract["count"]))
    if len(expected_r0) != 101 or set(data["objective"]) != set(objectives):
        raise ValueError(f"{study}/{version} objective or R0 contract is incompatible")
    numeric_columns = sorted(required.difference({"objective", "second_opt_search_agreement", "matched_total_first_opt_search_agreement"}))
    if not np.isfinite(data[numeric_columns].to_numpy(dtype=float)).all():
        raise ValueError(f"{study}/{version} contains a non-finite plotted value")
    for objective in objectives:
        rows = data.loc[data["objective"] == objective].sort_values("r0_index")
        if len(rows) != 101 or not np.array_equal(rows["r0_index"].to_numpy(dtype=int), np.arange(101)) or not np.allclose(rows["r0"], expected_r0, rtol=0.0, atol=1e-12):
            raise ValueError(f"{study}/{version} {objective} does not contain the complete ordered R0 grid")
    return data, summary_sha256, metadata


def _agreement_text(rows: pd.DataFrame) -> str:
    first = int(_boolean_values(rows["matched_total_first_opt_search_agreement"], "matched first-opt agreement").sum())
    second = int(_boolean_values(rows["second_opt_search_agreement"], "second-opt agreement").sum())
    return f"Search agreement\nfirst-opt: {first}/101\nsecond-opt: {second}/101"


def render_figure(closure_root: Path, screening_root: Path, screening_version: str, output_path: Path, dpi: int) -> Path:
    if screening_version not in SCREENING_VERSIONS:
        raise ValueError(f"screening version must be one of {SCREENING_VERSIONS}")
    studies = (
        CLOSURE_STUDY,
        ("Free screening", "free_screening_dynamics", screening_version, screening_root),
    )
    roots = (closure_root.resolve(), screening_root.resolve())
    loaded = [
        _load_validated_summary(root, study, version)
        for root, (_title, study, version, _default_root) in zip(roots, studies, strict=True)
    ]
    data_by_study = [item[0] for item in loaded]
    hashes = [item[1] for item in loaded]
    for objective in OBJECTIVES:
        closure_r0 = data_by_study[0].loc[data_by_study[0]["objective"] == objective, "r0"].sort_values().to_numpy()
        screening_r0 = data_by_study[1].loc[data_by_study[1]["objective"] == objective, "r0"].sort_values().to_numpy()
        if not np.array_equal(closure_r0, screening_r0):
            raise ValueError("free closure and free screening use different R0 grids")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 10.5,
            "figure.titlesize": 16,
            "legend.fontsize": 10,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(17, 9.5), sharex=True, sharey="col")
    legend_handles = None
    for row_index, ((study_title, _study, _version, _default_root), data) in enumerate(zip(studies, data_by_study, strict=True)):
        for column_index, (objective, (objective_title, scale, ylabel)) in enumerate(OBJECTIVES.items()):
            ax = axes[row_index, column_index]
            rows = data.loc[data["objective"] == objective].sort_values("r0_index")
            handles = []
            for prefix, label, color, linestyle, marker in CURVES:
                handle, = ax.plot(
                    rows["r0"].to_numpy(dtype=float),
                    scale * rows[f"{prefix}_{objective}_normalized"].to_numpy(dtype=float),
                    color=color,
                    linestyle=linestyle,
                    linewidth=1.8,
                    marker=marker,
                    markevery=10,
                    markersize=3.6,
                    markerfacecolor="white",
                    markeredgewidth=0.9,
                    label=label,
                )
                handles.append(handle)
            if legend_handles is None:
                legend_handles = handles
            panel = chr(ord("a") + row_index * 3 + column_index)
            ax.set_title(f"({panel}) {study_title} — {objective_title}", loc="left")
            ax.set_xlim(1.0, 11.0)
            ax.set_xticks([1, 3, 5, 7, 9, 11])
            ax.grid(True, color="#d9d9d9", linewidth=0.7, alpha=0.7)
            ax.set_axisbelow(True)
            ax.text(
                0.98,
                0.04,
                _agreement_text(rows),
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=8.5,
                color="#444444",
                bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#bdbdbd", "alpha": 0.88},
            )
            if row_index == 1:
                ax.set_xlabel(r"Basic reproduction number, $R_0$")
            ax.set_ylabel(ylabel)
            if objective != "cumulative_infections":
                ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _position: f"{value:,.0f}"))

    # Let each shared column see both rows before fixing its lower bound. Calling
    # set_ylim while the first row is still being drawn disables later autoscaling
    # and can clip a larger screening curve in the second row.
    for ax in axes.flat:
        ax.set_ylim(bottom=0.0)

    screening_config = loaded[1][2].get("config", {}).get("screening", {})
    screening_study = loaded[1][2].get("config", {}).get("study", {})
    reduction = screening_study.get("effective_infectiousness_reduction_percent")
    shape = float(screening_config["weibull_shape"])
    scale_days = float(screening_config["weibull_scale_days"])
    profile = f"shape {shape:g}, scale {scale_days:.4f} days"
    fig.suptitle(
        f"Free closure and free screening: terminal outcomes under first-opt and second-opt\n"
        f"Screening {screening_version}: {reduction}% effective-infectiousness reduction; Weibull {profile}",
        y=0.99,
    )
    fig.legend(legend_handles, [item[1] for item in CURVES], loc="upper center", bbox_to_anchor=(0.5, 0.945), ncol=4, frameon=False)
    fig.text(
        0.5,
        0.012,
        "First-opt is optimized at the intervention total selected by free second-opt. Second-final is cumulative across both phases. Curves show validator-accepted best-found values; panel counts report optimizer agreement.",
        ha="center",
        va="bottom",
        fontsize=9,
        color="#444444",
    )
    fig.subplots_adjust(left=0.075, right=0.985, top=0.875, bottom=0.095, wspace=0.24, hspace=0.25)

    output_path = _inside_figures(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        output_path,
        dpi=dpi,
        facecolor="white",
        metadata={
            "Title": "Free closure and free screening terminal outcomes across R0",
            "Description": f"Validated free-closure summary SHA-256: {hashes[0]}; validated free-screening summary SHA-256: {hashes[1]}",
            "Software": f"Matplotlib {matplotlib.__version__}",
        },
    )
    plt.close(fig)
    return output_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--closure-result-root", type=Path, default=CLOSURE_STUDY[3])
    parser.add_argument("--screening-version", choices=SCREENING_VERSIONS, default=DEFAULT_SCREENING_VERSION)
    parser.add_argument("--screening-result-root", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    screening_root = args.screening_result_root or PROJECT_ROOT / "outputs" / "free_screening_dynamics" / args.screening_version
    output_path = args.output or FIGURES_ROOT / f"free_closure_screening_{args.screening_version}_final_states_vs_r0.png"
    output = render_figure(args.closure_result_root, screening_root, args.screening_version, output_path, args.dpi)
    print(output.relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
