"""Plot validated free NPI-on screening and its vaccination/transitional continuations."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUTPUT_ROOT = ROOT / "outputs" / "free_npi_on_screening_continuations"
FIGURE_ROOT = ROOT / "figures" / "plots" / "free_npi_on_screening_continuations"
os.environ["MPLCONFIGDIR"] = str(ROOT / "analysis_pipeline" / "logs" / "matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from analysis_pipeline.scripts.plot_free_intervention_final_states import _load_validated_summary, _sha256


VERSIONS = ("v5", "v6", "v7")
OBJECTIVES = {
    "cumulative_infections": (100.0, "Cumulative infections\n(% of population)"),
    "deaths": (100_000.0, "Cumulative deaths\nper 100,000 population"),
    "yll": (100_000.0, "Cumulative YLL\nper 100,000 population"),
}
ON_COLOR = "#0072B2"
OFF_COLOR = "#D55E00"
VACCINE_COLOR = "#009E73"
TRANSITION_COLOR = "#7B3294"


def _successful_vaccination(values: pd.Series) -> np.ndarray:
    parsed = values.map({True: True, False: False, "True": True, "False": False, "true": True, "false": False})
    if parsed.isna().any():
        raise ValueError("vaccination_success contains a non-Boolean value")
    return parsed.to_numpy(dtype=bool)


def _load_version(version: str) -> tuple[pd.DataFrame, pd.DataFrame, str, str]:
    baseline_root = ROOT / "outputs" / "free_screening_dynamics" / version
    baseline, baseline_sha256, _ = _load_validated_summary(baseline_root, "free_screening_dynamics", version)
    result_root = OUTPUT_ROOT / version
    summary_path = result_root / "summary.csv"
    metadata_path = result_root / "run_metadata.json"
    validation_path = result_root / "validation.json"
    for path in (summary_path, metadata_path, validation_path):
        if not path.is_file():
            raise FileNotFoundError(f"required continuation result is missing: {path}")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    if (metadata.get("study"), metadata.get("version")) != ("free_npi_on_screening_continuations", version):
        raise ValueError(f"continuation metadata identifies a different study: {result_root}")
    if metadata.get("status") != "aggregated":
        raise ValueError(f"continuation metadata is not aggregated: {result_root}")
    if validation.get("status") not in {"valid", "valid_with_warnings"} or validation.get("error_count") != 0:
        raise ValueError(f"continuation validation did not pass: {result_root}")
    if metadata.get("source", {}).get("summary_sha256") != baseline_sha256 or validation.get("source", {}).get("summary_sha256") != baseline_sha256:
        raise ValueError(f"continuation source summary differs from validated free screening: {result_root}")
    summary_sha256 = _sha256(summary_path)
    for record in (metadata, validation):
        receipt = record.get("artifacts", {}).get("summary", {})
        if receipt.get("sha256") != summary_sha256 or receipt.get("rows") != 303:
            raise ValueError(f"continuation summary does not match its receipt: {result_root}")

    rows = pd.read_csv(summary_path)
    required = {"objective", "r0_index", "r0", "npi_on_screening_total", "vaccination_status", "vaccination_success"}
    for objective in OBJECTIVES:
        required.update({
            f"npi_on_first_{objective}_normalized",
            f"npi_on_second_{objective}_normalized",
            f"vaccination_second_{objective}_normalized",
            f"transitional_third_{objective}_normalized",
        })
    missing = sorted(required.difference(rows.columns))
    if missing:
        raise ValueError(f"continuation summary lacks required columns: {missing}")
    if len(rows) != 303 or rows.duplicated(["objective", "r0_index"]).any():
        raise ValueError("continuation summary does not contain exactly 303 unique cells")
    if set(rows["objective"]) != set(OBJECTIVES):
        raise ValueError("continuation summary objective set is incomplete")
    success = _successful_vaccination(rows["vaccination_success"])
    allowed_statuses = {"already_below_target", "validated_minimum", "infeasible_with_configured_efficacy"}
    if not set(rows["vaccination_status"]).issubset(allowed_statuses):
        raise ValueError("continuation summary has an unknown vaccination status")
    if not np.array_equal(success, rows["vaccination_status"].to_numpy() != "infeasible_with_configured_efficacy"):
        raise ValueError("vaccination success and status disagree")

    for objective in OBJECTIVES:
        old = baseline.loc[baseline["objective"] == objective].sort_values("r0_index").reset_index(drop=True)
        new = rows.loc[rows["objective"] == objective].sort_values("r0_index").reset_index(drop=True)
        if not np.array_equal(new["r0_index"].to_numpy(dtype=int), np.arange(101)) or not np.allclose(new["r0"], old["r0"], rtol=0, atol=1e-12):
            raise ValueError(f"continuation {version}/{objective} R0 grid differs from validated free screening")
        corresponding = (
            ("npi_on_screening_total", "matched_total_first_opt_screening_total"),
            (f"npi_on_first_{objective}_normalized", f"matched_total_first_opt_first_{objective}_normalized"),
            (f"npi_on_second_{objective}_normalized", f"matched_total_first_opt_second_{objective}_normalized"),
        )
        for new_name, old_name in corresponding:
            if not np.allclose(new[new_name], old[old_name], rtol=0, atol=1e-8):
                raise ValueError(f"continuation {version}/{objective} {new_name} differs from its validated source")
        plotted = new[[f"vaccination_second_{objective}_normalized", f"transitional_third_{objective}_normalized"]].to_numpy(dtype=float)
        if not np.isfinite(plotted).all() or np.any(plotted < -1e-10):
            raise ValueError(f"continuation {version}/{objective} has an invalid final size")
    return baseline, rows, baseline_sha256, summary_sha256


def _draw(objective: str, baseline: pd.DataFrame, continuation: pd.DataFrame, baseline_sha256: str, summary_sha256: str, dpi: int, path: Path) -> Path:
    old = baseline.loc[baseline["objective"] == objective].sort_values("r0_index")
    new = continuation.loc[continuation["objective"] == objective].sort_values("r0_index")
    scale, ylabel = OBJECTIVES[objective]
    r0 = old["r0"].to_numpy(dtype=float)
    marker_index = np.r_[np.arange(0, 10, 2), np.arange(10, 101, 4), 100]
    vaccination = scale * new[f"vaccination_second_{objective}_normalized"].to_numpy(dtype=float)
    vaccination[~_successful_vaccination(new["vaccination_success"])] = np.nan
    transition = scale * new[f"transitional_third_{objective}_normalized"].to_numpy(dtype=float)

    figure, axis = plt.subplots(figsize=(5.3, 3.45))
    figure.subplots_adjust(left=0.135, right=0.985, bottom=0.25, top=0.975)
    baseline_curves = (
        ("matched_total_first_opt_first", "On-intervention final size · optimized for on-intervention", ON_COLOR, "o", "None"),
        ("matched_total_first_opt_second", "Post-withdrawal final size · optimized for on-intervention", ON_COLOR, None, "--"),
        ("second_opt_first", "On-intervention final size · optimized for post-withdrawal", OFF_COLOR, "D", "None"),
        ("second_opt_second", "Post-withdrawal final size · optimized for post-withdrawal", OFF_COLOR, None, "-"),
    )
    for prefix, label, color, marker, linestyle in baseline_curves:
        values = scale * old[f"{prefix}_{objective}_normalized"].to_numpy(dtype=float)
        if marker is None:
            axis.plot(r0, values, color=color, linestyle=linestyle, linewidth=1.1, label=label, zorder=3 if linestyle == "-" else 2)
        else:
            axis.plot(r0[marker_index], values[marker_index], color=color, linestyle="None", marker=marker, markersize=3.3, markerfacecolor="white", markeredgewidth=0.75, label=label, zorder=4)
    axis.plot(r0, vaccination, color=VACCINE_COLOR, linestyle="-.", linewidth=1.0, marker="s", markevery=10, markersize=2.8, markerfacecolor="white", markeredgewidth=0.7, label="Post-vaccination final size · optimized for on-intervention", zorder=2.5)
    axis.plot(r0, transition, color=TRANSITION_COLOR, linestyle=":", linewidth=1.25, marker="^", markevery=10, markersize=3.0, markerfacecolor="white", markeredgewidth=0.7, label="Post-transition final size · optimized for on-intervention", zorder=2.6)
    axis.set_xlim(0.9, 11.1)
    axis.set_xticks([1, 3, 5, 7, 9, 11])
    axis.set_xlabel(r"$R_0$", labelpad=2)
    axis.set_ylabel(ylabel, labelpad=2)
    axis.set_ylim(bottom=0)
    if objective == "cumulative_infections":
        axis.set_ylim(0, 100)
        axis.set_yticks([0, 25, 50, 75, 100])
    else:
        axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axis.tick_params(length=2.5, pad=2)
    axis.grid(axis="y", color="#d0d0d0", linewidth=0.4, alpha=0.5)
    axis.set_axisbelow(True)
    handles, labels = axis.get_legend_handles_labels()
    labels = [label.replace(" · ", "\n") for label in labels]
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.008), ncol=2, frameon=False, handlelength=2.0, handletextpad=0.45, columnspacing=1.1, labelspacing=0.15, fontsize=5.6)

    try:
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white", metadata={"Description": f"Validated free-screening summary SHA-256: {baseline_sha256}; validated continuation summary SHA-256: {summary_sha256}"})
    finally:
        plt.close(figure)
    return path


def render(versions: tuple[str, ...] = VERSIONS, objectives: tuple[str, ...] = tuple(OBJECTIVES), dpi: int = 720, *, output_directory: Path = FIGURE_ROOT) -> list[Path]:
    if dpi < 72 or any(version not in VERSIONS for version in versions) or any(objective not in OBJECTIVES for objective in objectives):
        raise ValueError("invalid version, objective, or DPI")
    output_directory = (ROOT / output_directory).resolve()
    if not output_directory.is_relative_to(ROOT / "figures"):
        raise ValueError("figure output path escapes the repository")
    targets = {(version, objective): output_directory / f"free_npi_on_screening_continuations_{version}_{objective}.png"
               for version in versions for objective in objectives}
    for target in targets.values():
        if target.exists() or target.is_symlink():
            raise FileExistsError(f"preserve the existing continuation figure: {target}")
    loaded = {version: _load_version(version) for version in dict.fromkeys(versions)}
    output_directory.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7.3,
                         "axes.linewidth": .65, "xtick.labelsize": 5.8, "ytick.labelsize": 5.8}):
        return [_draw(objective, *loaded[version], dpi, path) for (version, objective), path in targets.items()]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=VERSIONS, action="append", help="repeat to select versions; default: all three")
    parser.add_argument("--objective", choices=tuple(OBJECTIVES), action="append", help="repeat to select objectives; default: all three")
    parser.add_argument("--dpi", type=int, default=720)
    parser.add_argument("--output-directory", type=Path, default=FIGURE_ROOT, help="figure directory under figures/")
    args = parser.parse_args(argv)
    for path in render(tuple(args.version or VERSIONS), tuple(args.objective or OBJECTIVES), args.dpi, output_directory=args.output_directory):
        print(path.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
