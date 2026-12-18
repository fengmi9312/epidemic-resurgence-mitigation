"""Render the curated v6 screening penalty figures."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import groupby
import json
import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
BOUNDARY_ROOT = PROJECT_ROOT / "outputs/screening_boundary_grid/v6_r0_3"
SWEEP_ROOT = PROJECT_ROOT / "outputs/screening_penalty_r0_sweep/v6"
FIGURE_ROOT = PROJECT_ROOT / "figures/plots/penalty_v6_c"
LOG_ROOT = PROJECT_ROOT / "analysis_pipeline/logs/penalty_v6_c"


def _writable(path: Path, owner: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to(PROJECT_ROOT) or not resolved.is_relative_to(owner.resolve()):
        raise ValueError(f"destination leaves its repository-owned directory: {path}")
    if any(resolved.is_relative_to(PROJECT_ROOT / name) for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp")):
        raise ValueError(f"destination is read-only: {path}")
    return resolved


_cache = _writable(LOG_ROOT / "matplotlib", PROJECT_ROOT / "analysis_pipeline/logs")
_cache.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(_cache)
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_variable] = "1"

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator, PercentFormatter
from matplotlib.transforms import Bbox
import numpy as np

from analysis_pipeline.scripts import screening_susceptibility as distributions
from analysis_pipeline.scripts.plot_screening_v6_cumulative_panels import CONTACT_PATH, _contact_intensity, _targeting_excess
from experiments.screening_boundary_grid.model import Case, boundary_cases


OBJECTIVE = "cumulative_infections"
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
PHASES = ("npi_on", "npi_off")
CAPS = (0.01, 0.02, 0.05)
DISTRIBUTION_COLORS = ("#347DA3", "#409A8A", "#D39B45")
SWEEP_PENALTIES = ("total", "fairness", "age", "first_final")
DISPLAY_PENALTIES = ("fairness", "total", "first_final")
FINAL_STATE_KINDS = ("baseline", *DISPLAY_PENALTIES)
EXAMPLE_R0 = 3.0
FIGURE_WIDTH = 7.2
FINAL_STATE_FIGURE_HEIGHT = 2.5
R0_VALUES = np.round(np.arange(1.0, 11.0 + 0.05, 0.1), 10)
PENALTY_REDUCTION_SAMPLE = slice(1, None, 3)
PENALTY_REDUCTION_R0_VALUES = R0_VALUES[PENALTY_REDUCTION_SAMPLE]
KIND_LABELS = {
    "baseline": "Optimal allocation (reference)",
    "total": "Screening-intensity penalty",
    "fairness": "Screening-inequality penalty",
    "first_final": "On-intervention infections penalty",
}
KIND_COLORS = {"baseline": "#242B36", "total": "#0072B2", "fairness": "#D55E00", "first_final": "#00854A"}
KIND_STYLES = {"baseline": "--", "total": "--", "fairness": "-", "first_final": "--"}
KIND_MARKERS = {"baseline": "o", "total": "s", "fairness": "D", "first_final": "v"}
PENALTY_LABELS = {
    "total": "Overall screening intensity",
    "fairness": "Screening allocation inequality",
    "first_final": "On-intervention\ncumulative infections",
}
CAP_COLORS = {0.01: "#0072B2", 0.02: "#D55E00", 0.05: "#00854A"}
CAP_MARKERS = {0.01: "o", 0.02: "s", 0.05: "D"}
PENALTY_BASELINE_ATOL = 1e-12
AGE_LABELS = ("0–19", "20–39", "40–59", "60+")
RATE_FIELDS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")
BOUNDARY_GAMMA = 3.0
DEFAULT_FIXED_GROUPS = (2, 3)


@dataclass(frozen=True)
class BoundarySurface:
    case: Case
    values: np.ndarray


@dataclass(frozen=True)
class Outcome:
    key: str
    suffix: str
    scale: float
    title: str
    units: str
    added_label: str

    @property
    def figure_root(self) -> Path:
        return PROJECT_ROOT / f"figures/plots/penalty_v6_{self.suffix}"

    @property
    def log_root(self) -> Path:
        return PROJECT_ROOT / f"analysis_pipeline/logs/penalty_v6_{self.suffix}"

    def filename(self, kind: str, r0: float = EXAMPLE_R0, extension: str = ".png") -> str:
        r0_suffix = "" if r0 == EXAMPLE_R0 else f"_r0_{r0:g}"
        return f"screening_penalty_v6_{self.suffix}{r0_suffix}_{kind}{extension}"


INFECTIONS = Outcome(OBJECTIVE, "c", 100., "cumulative infections", "% of population", "Added infections (pp)")
DEATHS = Outcome("deaths", "d", 100_000., "deaths", "per 100,000 population", "Added deaths per 100,000")


def _penalty_title(penalty: str, outcome: Outcome) -> str:
    if penalty == "first_final" and outcome == DEATHS:
        return "On-intervention\ndeaths"
    return PENALTY_LABELS[penalty]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _check_hashes(root: Path, hashes: dict[str, str]) -> None:
    root = root.resolve()
    for relative, expected in hashes.items():
        path = (root / relative).resolve()
        if not path.is_relative_to(root) or not path.is_file() or _sha256(path) != expected:
            raise ValueError(f"source artifact digest mismatch: {relative}")


def _load_boundary_surfaces(r0: float = EXAMPLE_R0, outcome: Outcome = INFECTIONS, *, fixed_groups: tuple[int, int] | None = DEFAULT_FIXED_GROUPS) -> tuple[list[BoundarySurface], float, dict]:
    boundary = PROJECT_ROOT / f"outputs/screening_boundary_grid/v6_r0_{r0:g}"
    metadata_path = boundary / "run_metadata.json"
    validation_path = boundary / "validation.json"
    metadata, validation = _json(metadata_path), _json(validation_path)
    if metadata.get("status") != "complete" or validation.get("status") != "valid" or validation.get("error_count") != 0:
        raise ValueError("the boundary grid must have a valid zero-error receipt")
    if (metadata.get("study"), metadata.get("version"), metadata.get("r0")) != ("screening_boundary_grid", "v6", r0):
        raise ValueError(f"expected the v6 R0={r0:g} screening boundary grid")
    for record in (metadata, validation):
        if (record.get("case_count"), record.get("grid_count"), record.get("point_count")) != (24, 101, 244824):
            raise ValueError("the complete 24-case 101-by-101 boundary grid is required")
    if metadata.get("provenance") != validation.get("provenance") or metadata.get("phase_labels") != list(PHASES) or metadata.get("objective_labels") != list(OBJECTIVES):
        raise ValueError("boundary-grid provenance or labels differ")
    if _sha256(boundary / "cases.csv") != metadata.get("cases_csv_sha256"):
        raise ValueError("boundary-grid case index digest mismatch")
    records = {int(record["case_id"]): record for record in metadata.get("cases", [])}
    checks = {int(record["case_id"]): record for record in validation.get("cases", [])}
    if set(records) != set(range(24)) or set(checks) != set(range(24)) or any(not record.get("valid") for record in checks.values()):
        raise ValueError("boundary-grid case manifests are incomplete")
    axis = np.linspace(0.0, 1.0, 101)
    selected, maximum = [], 0.0
    objective_index = OBJECTIVES.index(outcome.key)
    for case in boundary_cases():
        case_id = case.case_id
        path = boundary / f"case_{case_id:02d}.npz"
        if records[case_id].get("file") != path.name or _sha256(path) != records[case_id].get("sha256"):
            raise ValueError(f"boundary-grid case {case_id} digest mismatch")
        with np.load(path, allow_pickle=False) as arrays:
            expected = {"case_id": case_id, "fixed_groups": case.fixed_groups, "fixed_rates": case.fixed_rates, "varying_groups": case.varying_groups, "axis": axis,
                        "phase_labels": PHASES, "objective_labels": OBJECTIVES, "screening_group_labels": ("0-19", "20-39", "40-59", "60+"), "r0": r0}
            if any(not np.array_equal(arrays[name], np.asarray(value)) for name, value in expected.items()):
                raise ValueError(f"boundary-grid case {case_id} identity mismatch")
            totals = np.asarray(arrays["normalized_totals"], dtype=float)
            if totals.shape != (101, 101, 2, 3) or not np.isfinite(totals).all() or np.any(totals < 0):
                raise ValueError(f"boundary-grid case {case_id} values are invalid")
            maximum = max(maximum, outcome.scale * float(totals[..., objective_index].max()))
            if fixed_groups is None or case.fixed_groups == fixed_groups:
                selected.append(BoundarySurface(case, outcome.scale * totals[:, :, 1, objective_index].T.copy()))
    if len(selected) != (24 if fixed_groups is None else 4):
        raise ValueError("the requested fixed-age boundary cases are incomplete")
    return selected, maximum, {"metadata_sha256": _sha256(metadata_path), "validation_sha256": _sha256(validation_path),
                               "case_hashes": {records[index]["file"]: records[index]["sha256"] for index in range(24)}}


def _load_sweep_data(outcome: Outcome = INFECTIONS) -> tuple[list[dict], list[dict], dict]:
    metadata_path = SWEEP_ROOT / "run_metadata.json"
    validation_path = SWEEP_ROOT / "validation.json"
    summary_path = SWEEP_ROOT / "summary.csv.gz"
    penalty_path = SWEEP_ROOT / "penalty_comparison.csv.gz"
    metadata, validation = _json(metadata_path), _json(validation_path)
    expected_identity = {"study": "screening_penalty_r0_sweep", "version": "v6", "r0_values": R0_VALUES.tolist(),
                         "objectives": list(OBJECTIVES), "penalties": list(SWEEP_PENALTIES),
                         "loss_caps": [0.001, 0.005, 0.01, 0.02, 0.05], "expected_cell_count": 101, "cell_count": 101,
                         "expected_policy_count": 6363, "policy_count": 6363, "penalty_comparison_count": 25452}
    if any(metadata.get(name) != value for name, value in expected_identity.items()):
        raise ValueError("the terminal screening-penalty R0 sweep identity is incompatible with the curated figure")
    if metadata.get("status") not in ("complete", "complete_with_warnings"):
        raise ValueError("the terminal screening-penalty R0 sweep is incomplete")
    if validation.get("status") not in ("valid", "valid_with_warnings") or validation.get("error_count") != 0:
        raise ValueError("the terminal screening-penalty R0 sweep requires a zero-error validation receipt")
    validation_counts = {"cell_count": 101, "policy_count": 6363, "summary_rows": 6363, "penalty_comparison_rows": 25452}
    if any(validation.get(name) != value for name, value in validation_counts.items()):
        raise ValueError("the terminal screening-penalty R0 sweep validation receipt is incomplete")
    for name in ("config_sha256", "code_sha256"):
        if metadata.get(name) != validation.get(name):
            raise ValueError(f"the terminal screening-penalty R0 sweep {name} differs between receipts")
    if metadata.get("input_manifest") != validation.get("input_manifest") or not validation.get("input_manifest_sha256"):
        raise ValueError("the terminal screening-penalty R0 sweep input manifest differs between receipts")
    artifacts = {}
    for name, path, expected_rows in (("summary", summary_path, 6363), ("penalty_comparison", penalty_path, 25452)):
        artifact = metadata.get("artifacts", {}).get(name, {})
        validation_artifact = validation.get("artifacts", {}).get(name, {})
        if artifact != validation_artifact or Path(str(artifact.get("path", ""))).name != path.name:
            raise ValueError(f"the terminal screening-penalty R0 sweep {name} receipts differ")
        if artifact.get("rows") != expected_rows or artifact.get("bytes") != path.stat().st_size or artifact.get("sha256") != _sha256(path):
            raise ValueError(f"the terminal screening-penalty R0 sweep {name} digest or row count differs")
        artifacts[name] = artifact

    selected, row_count = [], 0
    on_column, off_column = (f"{phase}_{outcome.key}_normalized" for phase in PHASES)
    required_fields = {"r0", "objective", "strategy", "loss_cap", "actual_relative_loss", "feasible", *RATE_FIELDS,
                       on_column, off_column}
    with gzip.open(summary_path, mode="rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not required_fields.issubset(reader.fieldnames):
            raise ValueError("the terminal screening-penalty R0 sweep summary schema is incomplete")
        for raw in reader:
            row_count += 1
            if raw["objective"] != outcome.key or raw["strategy"] not in FINAL_STATE_KINDS:
                continue
            cap = None if raw["loss_cap"] == "" else float(raw["loss_cap"])
            if (raw["strategy"] == "baseline" and cap is not None) or (raw["strategy"] != "baseline" and cap not in CAPS):
                continue
            row = {"r0": float(raw["r0"]), "strategy": raw["strategy"], "loss_cap": cap,
                   "actual_relative_loss": float(raw["actual_relative_loss"]),
                   on_column: float(raw[on_column]), off_column: float(raw[off_column])}
            row.update({field: float(raw[field]) for field in RATE_FIELDS})
            if raw["feasible"].lower() != "true" or not np.isfinite([value for value in row.values() if isinstance(value, float)]).all():
                raise ValueError("the terminal screening-penalty R0 sweep contains an invalid selected policy")
            if any(row[field] < -1e-12 or row[field] > 1.0 + 1e-12 for field in RATE_FIELDS):
                raise ValueError("the selected terminal screening-penalty policy has a screening rate outside [0, 1]")
            selected.append(row)
    if row_count != 6363 or len(selected) != len(R0_VALUES) * (1 + (len(FINAL_STATE_KINDS) - 1) * len(CAPS)):
        raise ValueError("the terminal screening-penalty R0 sweep summary is incomplete")
    identities = {(row["r0"], row["strategy"], row["loss_cap"]) for row in selected}
    expected = {(float(r0), "baseline", None) for r0 in R0_VALUES} | {
        (float(r0), kind, cap) for r0 in R0_VALUES for kind in FINAL_STATE_KINDS[1:] for cap in CAPS
    }
    if identities != expected or len(identities) != len(selected):
        raise ValueError("the curated terminal screening-penalty R0 sweep selection has duplicate or missing policies")
    baselines = {row["r0"]: row for row in selected if row["strategy"] == "baseline"}
    for row in selected:
        if row["strategy"] == "baseline":
            continue
        baseline = baselines[row["r0"]][off_column]
        loss = row[off_column] / baseline - 1.0
        if loss > row["loss_cap"] + 1e-9 or not np.isclose(loss, row["actual_relative_loss"], rtol=1e-9, atol=1e-11):
            raise ValueError("the curated terminal screening-penalty R0 sweep selection violates its loss cap")
    reduction_rows, penalty_row_count, penalty_identities, seen_penalties = [], 0, set(), set()
    required_penalty_fields = {"r0", "sweep_policy_id", "objective", "strategy", "loss_cap", "penalty",
                               "baseline_penalty", "strategy_penalty", "relative_reduction"}
    with gzip.open(penalty_path, mode="rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not required_penalty_fields.issubset(reader.fieldnames):
            raise ValueError("the terminal screening-penalty R0 sweep penalty-comparison schema is incomplete")
        for raw in reader:
            penalty_row_count += 1
            identity = (raw["sweep_policy_id"], raw["penalty"])
            if identity in penalty_identities:
                raise ValueError("the terminal screening-penalty R0 sweep penalty comparison contains duplicate rows")
            penalty_identities.add(identity)
            seen_penalties.add(raw["penalty"])
            if raw["objective"] != outcome.key or raw["penalty"] not in DISPLAY_PENALTIES or raw["strategy"] != raw["penalty"]:
                continue
            cap = float(raw["loss_cap"])
            if cap not in CAPS:
                continue
            baseline = float(raw["baseline_penalty"])
            strategy = float(raw["strategy_penalty"])
            if not np.isfinite((baseline, strategy)).all():
                raise ValueError("the selected terminal screening-penalty comparison contains a non-finite value")
            reduction_percent = np.nan
            if abs(baseline) > PENALTY_BASELINE_ATOL:
                reported = float(raw["relative_reduction"])
                expected_relative = (baseline - strategy) / baseline
                if not np.isfinite(reported) or not np.isclose(reported, expected_relative, rtol=1e-9, atol=1e-11):
                    raise ValueError("the selected terminal screening-penalty comparison has an inconsistent reduction")
                reduction_percent = 100.0 * expected_relative
            reduction_rows.append({"r0": float(raw["r0"]), "penalty": raw["penalty"], "loss_cap": cap,
                                   "baseline_penalty": baseline, "strategy_penalty": strategy,
                                   "reduction_percent": reduction_percent})
    if penalty_row_count != 25452 or len(penalty_identities) != penalty_row_count or seen_penalties != set(SWEEP_PENALTIES):
        raise ValueError("the terminal screening-penalty R0 sweep penalty comparison is incomplete")
    expected_reductions = {(float(r0), penalty, cap) for r0 in R0_VALUES for penalty in DISPLAY_PENALTIES for cap in CAPS}
    reduction_identities = {(row["r0"], row["penalty"], row["loss_cap"]) for row in reduction_rows}
    if len(reduction_rows) != len(expected_reductions) or reduction_identities != expected_reductions:
        raise ValueError("the curated penalty-reduction selection has duplicate or missing policies")

    source_hashes = {"summary.csv.gz": artifacts["summary"]["sha256"],
                     "penalty_comparison.csv.gz": artifacts["penalty_comparison"]["sha256"],
                     "run_metadata.json": _sha256(metadata_path), "validation.json": _sha256(validation_path)}
    source = {"hashes": source_hashes, "validation_status": validation["status"],
              "validation_warning_count": validation.get("warning_count", 0), "r0_count": len(R0_VALUES),
              "selected_policy_count": len(selected), "selected_penalty_comparison_count": len(reduction_rows),
              "mixing_dataset": metadata["input_manifest"]["mixing_dataset"]}
    return selected, reduction_rows, source


def _sweep_curve(rows: list[dict], kind: str, cap: float) -> list[dict]:
    matches = [row for row in rows if row["strategy"] == kind and (row["loss_cap"] is None if kind == "baseline" else row["loss_cap"] == cap)]
    matches.sort(key=lambda row: row["r0"])
    if len(matches) != len(R0_VALUES) or not np.array_equal(np.asarray([row["r0"] for row in matches]), R0_VALUES):
        raise ValueError(f"expected one complete R0 curve for {kind} at loss cap {cap:g}")
    return matches


def _sweep_point(rows: list[dict], kind: str, cap: float | None, r0: float) -> dict:
    matches = [row for row in rows if row["strategy"] == kind and np.isclose(row["r0"], r0)
               and (row["loss_cap"] is None if kind == "baseline" else row["loss_cap"] == cap)]
    if len(matches) != 1:
        raise ValueError(f"expected one {kind} policy at R0={r0:g} and loss cap {cap}")
    return matches[0]


def _reduction_curve(rows: list[dict], penalty: str, cap: float) -> np.ndarray:
    matches = [row for row in rows if row["penalty"] == penalty and row["loss_cap"] == cap]
    matches.sort(key=lambda row: row["r0"])
    if len(matches) != len(R0_VALUES) or not np.array_equal(np.asarray([row["r0"] for row in matches]), R0_VALUES):
        raise ValueError(f"expected one complete penalty-reduction curve for {penalty} at loss cap {cap:g}")
    return np.asarray([row["reduction_percent"] for row in matches], dtype=float)


def _style() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.2, "axes.titlesize": 8, "axes.labelsize": 7.5,
                         "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "legend.fontsize": 6.8,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#7D8794",
                         "axes.labelcolor": "#263449", "xtick.color": "#425069", "ytick.color": "#425069",
                         "text.color": "#1E2B3C", "figure.facecolor": "white", "axes.facecolor": "white"})


def _save(figure, filename: str, dpi: int, description: str, *, output_root: Path = FIGURE_ROOT, trim_vertical: bool = False, protect_existing: bool = False) -> dict:
    path = _writable(output_root / filename, output_root)
    width, height = figure.get_size_inches()
    bounds = None
    if trim_vertical:
        figure.set_dpi(dpi)
        figure.canvas.draw()
        content = figure.get_tightbbox(figure.canvas.get_renderer())
        padding = 2 / 72  # Two points above and below the rendered content.
        bottom = np.floor((content.ymin - padding) * dpi) / dpi
        top = np.ceil((content.ymax + padding) * dpi) / dpi
        bounds = Bbox.from_extents(0, bottom, width, top)
        height = bounds.height
    try:
        with path.open("xb" if protect_existing else "wb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white", bbox_inches=bounds,
                           metadata={"Title": filename.removesuffix(".png").replace("_", " "), "Description": description,
                                     "Software": f"Matplotlib {matplotlib.__version__}"})
    finally:
        plt.close(figure)
    dimensions = [int(round(value * dpi)) for value in (width, height)]
    return {"file": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": _sha256(path), "pixels": dimensions}


def _boundary_figure_kind(fixed_groups: tuple[int, int]) -> str:
    if fixed_groups == DEFAULT_FIXED_GROUPS:
        return "boundary_slices"
    first, second = (RATE_FIELDS[index].removeprefix("screening_") for index in fixed_groups)
    return f"boundary_slices_fixed_{first}_and_{second}"


def _boundary_figure(surfaces: list[BoundarySurface], maximum: float, dpi: int, r0: float = EXAMPLE_R0, outcome: Outcome = INFECTIONS) -> dict:
    fixed_groups = surfaces[0].case.fixed_groups
    fixed_ages = ", ".join(AGE_LABELS[index] for index in fixed_groups)
    x_age, y_age = (AGE_LABELS[index] for index in surfaces[0].case.varying_groups)
    figure, axes = plt.subplots(1, 4, figsize=(FIGURE_WIDTH, 2.1), sharex=True, sharey=True)
    right = .865 if outcome == DEATHS else .89
    figure.subplots_adjust(left=0.075, right=right, bottom=0.23, top=0.90, wspace=0.22)
    norm = PowerNorm(gamma=BOUNDARY_GAMMA, vmin=0.0, vmax=maximum)
    image = None
    for axis, surface in zip(axes, surfaces, strict=True):
        image = axis.imshow(surface.values, origin="lower", extent=(-0.5, 100.5, -0.5, 100.5), interpolation="nearest", cmap="viridis", norm=norm, aspect="equal")
        axis.set(xlim=(0, 100), ylim=(0, 100), xticks=(0, 50, 100), yticks=(0, 50, 100))
        axis.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        axis.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        first_rate, second_rate = surface.case.fixed_rates
        axis.set_title(f"({fixed_ages}): ({first_rate:.0%}, {second_rate:.0%})", pad=4, fontsize=6.0, fontweight="normal")
        axis.set_xlabel(f"Screening: age {x_age}", labelpad=2)
    axes[0].set_ylabel(f"Screening: age {y_age}", labelpad=2)
    color_axis = figure.add_axes([right + .025, 0.24, 0.018, 0.64])
    colorbar = figure.colorbar(image, cax=color_axis, orientation="vertical")
    units = "%" if outcome == INFECTIONS else "per 100,000"
    colorbar.set_label(f"Post-withdrawal\n{outcome.title} ({units})", labelpad=2, fontsize=7.5)
    colorbar.set_ticks(norm.inverse(np.linspace(0.0, 1.0, 5)))
    colorbar.formatter = FuncFormatter(lambda value, _: f"{value:.0f}")
    colorbar.update_ticks()
    first, last = surfaces[0].case.case_id + 1, surfaces[-1].case.case_id + 1
    return _save(figure, outcome.filename(_boundary_figure_kind(fixed_groups), r0), dpi,
                 f"Validated v6 R0={r0:g} boundary-grid cases {first}-{last}. Fixed ages {fixed_ages}. Post-withdrawal {outcome.title}. PowerNorm gamma=3 with shared boundary limits.",
                 output_root=outcome.figure_root, trim_vertical=True)


def _final_state_figure(rows: list[dict], dpi: int, outcome: Outcome = INFECTIONS) -> dict:
    figure, axes = plt.subplots(1, 3, figsize=(FIGURE_WIDTH, FINAL_STATE_FIGURE_HEIGHT), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.085, right=0.99, bottom=0.19, top=0.88, wspace=0.14)
    main_maximum = 0.0
    curves: dict[tuple[float, str], tuple[np.ndarray, np.ndarray]] = {}
    for cap in CAPS:
        for kind in FINAL_STATE_KINDS:
            chosen = _sweep_curve(rows, kind, cap)
            first = outcome.scale * np.asarray([row[f"npi_on_{outcome.key}_normalized"] for row in chosen])
            second = outcome.scale * np.asarray([row[f"npi_off_{outcome.key}_normalized"] for row in chosen])
            curves[(cap, kind)] = (first, second)
            main_maximum = max(main_maximum, float(second.max()))
    if outcome == INFECTIONS and main_maximum > 100.0 + 1e-9:
        raise ValueError("cumulative-infection final state exceeds 100%")
    main_ticks = (0, 25, 50, 75, 100) if outcome == INFECTIONS else MaxNLocator(nbins=4).tick_values(0, main_maximum)
    for axis, penalty in zip(axes, DISPLAY_PENALTIES, strict=True):
        inset = axis.inset_axes([0.51, 0.08, 0.46, 0.36])
        inset_maximum = 0.0
        for kind, cap in (("baseline", CAPS[0]), *((penalty, cap) for cap in CAPS)):
            first, second = curves[(cap, kind)]
            color = KIND_COLORS["baseline"] if kind == "baseline" else CAP_COLORS[cap]
            marker = KIND_MARKERS["baseline"] if kind == "baseline" else CAP_MARKERS[cap]
            linestyle = "--" if kind == "baseline" else "-"
            label = KIND_LABELS["baseline"] if kind == "baseline" else f"Loss cap ≤ {100 * cap:g}%"
            axis.plot(R0_VALUES, second, color=color, linestyle=linestyle, linewidth=1.15,
                      marker=marker, markevery=10, markersize=2.2, markerfacecolor="white", markeredgewidth=0.5,
                      label=label, zorder=2)
            difference = second - first
            difference[np.abs(difference) < 1e-9] = 0.0
            inset_maximum = max(inset_maximum, float(difference.max()))
            inset.plot(R0_VALUES, difference, color=color, linestyle=linestyle, linewidth=0.85,
                       marker=marker, markevery=20, markersize=1.65, markerfacecolor="white", markeredgewidth=0.4,
                       zorder=2)
        axis.set_title(_penalty_title(penalty, outcome), pad=5, fontsize=7.2, fontweight="bold")
        axis.set_xlim(1.0, 11.0)
        axis.set_xticks((1, 3, 5, 7, 9, 11))
        axis.set_ylim(0.0, main_ticks[-1])
        axis.set_yticks(main_ticks)
        axis.grid(axis="y", color="#DDE2E8", linewidth=0.45)
        axis.set_axisbelow(True)
        axis.set_xlabel(r"$R_0$", labelpad=2)
        inset.set_title("Post-withdrawal infections (pp)" if outcome == INFECTIONS else outcome.added_label, fontsize=4.7, pad=2)
        inset.set_xlim(1.0, 11.0)
        inset.set_xticks((1, 6, 11))
        inset.set_ylim(-0.04 * max(1.0, inset_maximum), max(0.25, 1.13 * inset_maximum))
        inset.grid(axis="y", color="#DDE2E8", linewidth=0.3)
        inset.tick_params(axis="both", labelsize=4.2, length=2, pad=1)
        inset.spines[["top", "right"]].set_visible(True)
        inset.spines[:].set_color("#A3ACB9")
        inset.spines[:].set_linewidth(0.35)
        inset.set_facecolor("#FAFBFD")
        inset.locator_params(axis="y", nbins=3)
    axes[0].set_ylabel(f"Post-withdrawal {outcome.title}\n({outcome.units})")
    handles, labels = axes[0].get_legend_handles_labels()
    legend = axes[0].legend(handles, labels, loc="upper left", bbox_to_anchor=(0.012, 0.992), ncol=1,
                            frameon=True, borderaxespad=0.0, borderpad=0.22, labelspacing=0.12,
                            handlelength=1.3, fontsize=4.7)
    legend.get_frame().set_edgecolor("#CBD2DB")
    legend.get_frame().set_linewidth(0.4)
    legend.get_frame().set_alpha(0.94)
    return _save(figure, outcome.filename("final_states"), dpi,
                 f"Saved post-withdrawal {outcome.title} across R0=1-11. Each penalty panel compares 1%, 2%, and 5% loss caps to the unpenalized reference. Insets show the added burden after withdrawal.",
                 output_root=outcome.figure_root)


def _contact_preference_figure(rows: list[dict], dpi: int) -> dict:
    contacts, _, weights, _, _ = _contact_intensity()
    figure, axes = plt.subplots(1, 3, figsize=(FIGURE_WIDTH, 2.5), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.085, right=0.99, bottom=0.19, top=0.88, wspace=0.14)
    for axis, penalty in zip(axes, DISPLAY_PENALTIES, strict=True):
        for kind, cap in (("baseline", CAPS[0]), *((penalty, cap) for cap in CAPS)):
            chosen = _sweep_curve(rows, kind, cap)
            allocation = np.asarray([[row[field] for field in RATE_FIELDS] for row in chosen], dtype=float)
            values = _targeting_excess(allocation, contacts, weights)
            if not np.isfinite(values).all() or np.any(np.abs(values) > 15 + 1e-9):
                raise ValueError("contact preference must be finite and fit the displayed -15 to 15 pp range")
            color = KIND_COLORS["baseline"] if kind == "baseline" else CAP_COLORS[cap]
            marker = KIND_MARKERS["baseline"] if kind == "baseline" else CAP_MARKERS[cap]
            label = KIND_LABELS["baseline"] if kind == "baseline" else f"Loss cap ≤ {100 * cap:g}%"
            # At R0=1 the objective is degenerate; retain that data but omit its arbitrary all-screening choice.
            axis.plot(R0_VALUES[1:], values[1:], color=color, linestyle="--" if kind == "baseline" else "-", linewidth=1.15,
                      marker=marker, markevery=10, markersize=2.2, markerfacecolor="white", markeredgewidth=0.5,
                      label=label)
        axis.set_title(KIND_LABELS[penalty], pad=5, fontsize=7.2, fontweight="bold")
        axis.set(xlim=(1.1, 11), ylim=(-15, 15), yticks=(-15, -10, -5, 0, 5, 10, 15))
        axis.set_xticks((1.1, 3, 5, 7, 9, 11), labels=("1.1", "3", "5", "7", "9", "11"))
        axis.grid(axis="y", color="#DDE2E8", linewidth=0.45)
        axis.axhline(0, color="#87929E", linewidth=0.65, zorder=1)
        axis.set_axisbelow(True)
        axis.set_xlabel(r"$R_0$", labelpad=2)
    axes[0].set_ylabel("Contact preference (pp)")
    axes[0].tick_params(axis="y", labelleft=True)
    legend = axes[0].legend(loc="upper right", bbox_to_anchor=(0.985, 0.992), ncol=1, frameon=True,
                            borderaxespad=0, borderpad=0.25, labelspacing=0.15, handlelength=1.5, fontsize=5.3)
    legend.get_frame().set_edgecolor("#CBD2DB")
    legend.get_frame().set_linewidth(0.4)
    legend.get_frame().set_alpha(0.94)
    return _save(figure, "screening_penalty_v6_c_high_contact_preference.png", dpi,
                 "Contact preference in percentage points: 100 times the contact-weighted mean screening intensity minus the population-weighted mean, evaluated across all four screening bands. Positive values indicate higher-contact targeting and negative values lower-contact targeting. Panels correspond to screening inequality, screening intensity, and on-intervention infections penalties; curves compare 1%, 2%, and 5% post-withdrawal loss caps with the unpenalized strategy across R0=1.1-11. The degenerate R0=1 allocation is retained in source data but not plotted.")


def _penalty_reduction_figure(rows: list[dict], dpi: int, outcome: Outcome = INFECTIONS) -> dict:
    figure, axes = plt.subplots(1, 3, figsize=(FIGURE_WIDTH, 2.5), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.085, right=0.99, bottom=0.19, top=0.88, wspace=0.16)
    for axis, penalty in zip(axes, DISPLAY_PENALTIES, strict=True):
        axis.axhline(0.0, color=KIND_COLORS["baseline"], linestyle=KIND_STYLES["baseline"], linewidth=1.1, zorder=1)
        for cap in CAPS:
            values = _reduction_curve(rows, penalty, cap)
            axis.plot(PENALTY_REDUCTION_R0_VALUES, values[PENALTY_REDUCTION_SAMPLE], color=CAP_COLORS[cap],
                      linewidth=1.15, marker=CAP_MARKERS[cap], markersize=2.4,
                      markerfacecolor="white", markeredgewidth=0.55)
        title = _penalty_title(penalty, outcome)
        axis.set_title(title, pad=5, fontsize=7.2, fontweight="bold")
        axis.set_xlim(1.1, 11.0)
        axis.set_xticks((1.1, 3, 5, 7, 9, 11), labels=("1.1", "3", "5", "7", "9", "11"))
        axis.set_ylim(-5.0, 105.0)
        axis.set_yticks((0, 20, 40, 60, 80, 100))
        axis.grid(axis="y", color="#DDE2E8", linewidth=0.45)
        axis.set_axisbelow(True)
        axis.set_xlabel(r"$R_0$", labelpad=2)
    axes[0].set_ylabel("Reduction relative to reference (%)")
    handles = [Line2D([0], [0], color=KIND_COLORS["baseline"], linestyle=KIND_STYLES["baseline"], linewidth=1.2,
                      label=KIND_LABELS["baseline"])]
    handles.extend(Line2D([0], [0], color=CAP_COLORS[cap], marker=CAP_MARKERS[cap], markerfacecolor="white",
                          linewidth=1.2, markersize=2.8, label=f"Post-withdrawal loss cap ≤ {100 * cap:g}%") for cap in CAPS)
    legend_axis, legend_loc, legend_anchor = (
        (axes[2], "upper right", (0.985, 0.965)) if outcome == DEATHS
        else (axes[0], "lower right", (0.985, 0.115))
    )
    legend = legend_axis.legend(handles=handles, loc=legend_loc, bbox_to_anchor=legend_anchor, ncol=1,
                            frameon=True, borderaxespad=0.0, borderpad=0.35, labelspacing=0.25,
                            handlelength=1.7, fontsize=5.3)
    legend.get_frame().set_edgecolor("#CBD2DB")
    legend.get_frame().set_linewidth(0.4)
    legend.get_frame().set_alpha(0.94)
    artifact = _save(figure, outcome.filename("reductions"), dpi,
                     f"Penalty reductions for the {outcome.title} objective sampled every 0.3 from R0=1.1 to 11.0 "
                     "using the accepted screening sweep.", output_root=outcome.figure_root)
    return {**artifact, "r0_values": PENALTY_REDUCTION_R0_VALUES.tolist(),
            "legend_placement": "third_panel_upper_right" if outcome == DEATHS else "first_panel_lower_right"}


def _allocation_example_figure(rows: list[dict], dpi: int, outcome: Outcome = INFECTIONS) -> dict:
    figure = plt.figure(figsize=(FIGURE_WIDTH, 1.8))
    outer = figure.add_gridspec(1, 4, left=0.07, right=0.99, bottom=0.225, top=0.90, wspace=0.22)
    locations = np.arange(len(AGE_LABELS))
    def draw_bars(axis, policy: dict, color: str) -> None:
        rates = 100.0 * np.asarray([policy[field] for field in RATE_FIELDS], dtype=float)
        axis.bar(locations, rates, width=0.72, color=color, edgecolor="white", linewidth=0.35)
        axis.set_ylim(0.0, 105.0)
        axis.set_yticks((0, 50, 100))
        axis.grid(axis="y", color="#DDE2E8", linewidth=0.45)
        axis.set_axisbelow(True)

    baseline_axis = figure.add_subplot(outer[0, 0])
    baseline_position = baseline_axis.get_position()
    baseline_axis.set_position([baseline_position.x0, 0.265, baseline_position.width, 0.90 - 0.265])
    draw_bars(baseline_axis, _sweep_point(rows, "baseline", None, EXAMPLE_R0), KIND_COLORS["baseline"])
    baseline_axis.set_title(KIND_LABELS["baseline"], pad=1, fontsize=6.0, fontweight="bold", linespacing=0.9)
    baseline_axis.set_xticks(locations, AGE_LABELS)
    baseline_axis.set_xlabel("Age group", labelpad=2)
    baseline_axis.set_ylabel("Age-specific screening (%)", labelpad=2)

    for column, penalty in enumerate(DISPLAY_PENALTIES, start=1):
        inner = outer[0, column].subgridspec(3, 1, hspace=0.28)
        inner_axes = []
        for row_index, cap in enumerate(CAPS):
            axis = figure.add_subplot(inner[row_index, 0], sharex=inner_axes[0] if inner_axes else None, sharey=baseline_axis)
            inner_axes.append(axis)
            draw_bars(axis, _sweep_point(rows, penalty, cap, EXAMPLE_R0), KIND_COLORS[penalty])
            axis.text(0.025, 0.88, f"Loss cap ≤ {100 * cap:g}%", transform=axis.transAxes, ha="left", va="top",
                      fontsize=4.3, fontweight="bold", bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 0.6})
            axis.tick_params(axis="y", labelleft=False)
            if row_index < len(CAPS) - 1:
                axis.tick_params(axis="x", labelbottom=False)
            else:
                axis.set_xticks(locations, AGE_LABELS)
                axis.set_xlabel("Age group", labelpad=2)
        title = _penalty_title(penalty, outcome)
        inner_axes[0].set_title(title, pad=1, fontsize=6.0, fontweight="bold", linespacing=0.9)

    return _save(figure, outcome.filename("allocation_examples"), dpi,
                 f"R0={EXAMPLE_R0:g} age-specific screening for the {outcome.title} objective and the three post-withdrawal loss caps.",
                 output_root=outcome.figure_root)


def render(dpi: int = 720) -> list[dict]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    _writable(FIGURE_ROOT, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _writable(LOG_ROOT, PROJECT_ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    _style()
    surfaces, maximum, boundary_source = _load_boundary_surfaces()
    sweep_rows, reduction_rows, sweep_source = _load_sweep_data()
    mixing_source = sweep_source["mixing_dataset"]
    if CONTACT_PATH.resolve() != (PROJECT_ROOT / mixing_source["path"]).resolve() or _sha256(CONTACT_PATH) != mixing_source["sha256"]:
        raise ValueError("contact input differs from the validated penalty-sweep input")
    figures = [_boundary_figure(surfaces, maximum, dpi), _final_state_figure(sweep_rows, dpi),
               _penalty_reduction_figure(reduction_rows, dpi), _allocation_example_figure(sweep_rows, dpi),
               _contact_preference_figure(sweep_rows, dpi)]
    _check_hashes(BOUNDARY_ROOT, boundary_source["case_hashes"])
    _check_hashes(SWEEP_ROOT, sweep_source["hashes"])
    if _sha256(CONTACT_PATH) != mixing_source["sha256"]:
        raise ValueError("contact input changed while rendering penalty figures")
    manifest = {"status": "rendered", "dpi": dpi, "figure_count": len(figures), "figures": figures,
                "script_sha256": _sha256(Path(__file__)), "boundary_source": boundary_source, "r0_sweep_source": sweep_source,
                "selection": {"objective": OBJECTIVE, "loss_caps": list(CAPS),
                              "presentation": {"figure_width_inches": FIGURE_WIDTH,
                                               "figure_level_titles": False, "explanatory_text": False,
                                               "panel_letters": False,
                                               "boundary_colorbar": "right_vertical",
                                               "legend_placement": {"final_states": "first_panel_upper_left",
                                                                    "contact_preference": "first_panel_upper_right",
                                                                    "penalty_reductions": "first_panel_lower_right"},
                                               "r0_axis": "calibrated_unscreened_baseline_r0",
                                               "strategy_labels": {kind: KIND_LABELS[kind] for kind in FINAL_STATE_KINDS},
                                               "penalty_labels": {kind: PENALTY_LABELS[kind] for kind in DISPLAY_PENALTIES},
                                               "final_state_line_styles": {"baseline": "dashed", "loss_cap_curves": "solid"}},
                              "boundary": {"r0": 3.0, "case_ids": [20, 21, 22, 23]},
                              "final_states": {"r0_values": R0_VALUES.tolist(), "strategies": list(FINAL_STATE_KINDS),
                                               "panel_order": list(DISPLAY_PENALTIES), "curves": ["baseline", *CAPS],
                                               "main_phase": "npi_off", "main_y_range_percent": [0, 100],
                                               "main_y_ticks_percent": [0, 25, 50, 75, 100],
                                               "inset": "npi_off_minus_npi_on",
                                               "inset_label": "Post-withdrawal infections (pp)"},
                              "contact_preference": {"output_file": "screening_penalty_v6_c_high_contact_preference.png",
                                                          "panel_order": list(DISPLAY_PENALTIES), "loss_caps": list(CAPS),
                                                          "r0_values": R0_VALUES[1:].tolist(), "unplotted_r0_values": [1.0],
                                                          "reference": "unpenalized_strategy",
                                                          "measure": "100 * (sum(population_share * baseline_contact_rate * screening_intensity) / sum(population_share * baseline_contact_rate) - sum(population_share * screening_intensity))",
                                                          "selection_groups": "all_four_screening_bands",
                                                          "high_contact_only_filter": False,
                                                          "y_range_pp": [-15, 15], "y_label": "Contact preference (pp)",
                                                          "subtract_population_weighted_mean": True},
                              "penalty_reductions": {"output_file": INFECTIONS.filename("reductions"),
                                                     "r0_values": PENALTY_REDUCTION_R0_VALUES.tolist(),
                                                     "unplotted_r0_values": R0_VALUES[~np.isin(R0_VALUES, PENALTY_REDUCTION_R0_VALUES)].tolist(),
                                                     "x_range": [1.1, 11.0],
                                                     "x_ticks": [1.1, 3, 5, 7, 9, 11],
                                                     "penalties": list(DISPLAY_PENALTIES),
                                                     "loss_caps": list(CAPS),
                                                     "reference": "unpenalized_strategy",
                                                     "measure": "100 * (baseline_penalty - strategy_penalty) / baseline_penalty"},
                              "allocation_examples": {"output_file": "screening_penalty_v6_c_allocation_examples.png",
                                                      "r0": EXAMPLE_R0,
                                                      "panel_order": ["baseline", *DISPLAY_PENALTIES],
                                                      "penalty_panel_rows": list(CAPS), "age_groups": list(AGE_LABELS),
                                                      "measure": "age_specific_screening_intensity",
                                                      "y_label": "Age-specific screening (%)",
                                                      "figure_aspect_ratio": [4, 1], "value_annotations": False,
                                                      "bar_color_scope": "outer_panel",
                                                      "panel_colors": {kind: KIND_COLORS[kind] for kind in FINAL_STATE_KINDS},
                                                      "figure_title": False, "explanatory_text": False,
                                                      "panel_letters": False, "vertical_margins": "tight",
                                                      "penalty_blocks_taller_than_baseline": True}}}
    path = _writable(LOG_ROOT / "render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return figures


def render_boundary_slices(dpi: int, r0: float, outcome: Outcome, *, all_pairs: bool = False) -> list[dict]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    surfaces, maximum, source = _load_boundary_surfaces(r0, outcome, fixed_groups=None if all_pairs else DEFAULT_FIXED_GROUPS)
    _writable(outcome.figure_root, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _writable(outcome.log_root, PROJECT_ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    _style()
    figures = []
    for fixed_groups, group in groupby(surfaces, key=lambda surface: surface.case.fixed_groups):
        selection = list(group)
        figure = _boundary_figure(selection, maximum, dpi, r0, outcome)
        name = outcome.filename(f"{_boundary_figure_kind(fixed_groups)}_render_metadata", r0, ".json")
        receipt = _writable(outcome.log_root / name, outcome.log_root)
        receipt.write_text(json.dumps({
            "r0": r0, "objective": outcome.key, "source": source, "case_ids": [surface.case.case_id for surface in selection],
            "fixed_ages": [AGE_LABELS[index] for index in fixed_groups],
            "varying_ages": [AGE_LABELS[index] for index in selection[0].case.varying_groups],
            "fixed_rates": [surface.case.fixed_rates for surface in selection],
            "scale": outcome.scale, "range": [0, maximum], "figure": figure,
        }, indent=2) + "\n", encoding="utf-8")
        figures.append(figure)
    return figures


def render_deaths(dpi: int) -> list[dict]:
    rows, reductions, sweep = _load_sweep_data(DEATHS)
    figures = [*render_boundary_slices(dpi, EXAMPLE_R0, DEATHS), _final_state_figure(rows, dpi, DEATHS),
               _penalty_reduction_figure(reductions, dpi, DEATHS), _allocation_example_figure(rows, dpi, DEATHS)]
    _check_hashes(SWEEP_ROOT, sweep["hashes"])
    receipt = _writable(DEATHS.log_root / "render_metadata.json", DEATHS.log_root)
    receipt.write_text(json.dumps({"objective": DEATHS.key, "loss_caps": list(CAPS), "r0_sweep_source": sweep,
                                   "example_r0": EXAMPLE_R0, "dpi": dpi, "figures": figures}, indent=2) + "\n", encoding="utf-8")
    return figures


def _draw_age_susceptibility_violins(axis, age, labels, masks, counts):
    positions = range(len(labels))
    summaries = []
    for cap, mask, count, color, offset in zip(CAPS, masks, counts, DISTRIBUTION_COLORS, (-.24, 0, .24), strict=True):
        quantiles = [distributions.empirical_violin(axis, i + offset, 100 * age[mask, i], count, color, .105, .1)
                     for i in positions] if count else []
        summaries.append({"tolerance": cap, "count": count, "age_quantiles_percent": quantiles})
    axis.set(xlim=(-.6, len(labels) - .4), ylim=(0, 100), yticks=(0, 20, 40, 60, 80, 100))
    axis.set_xticks(positions, labels)
    return summaries


def render_susceptible_by_age(dpi: int) -> dict:
    from matplotlib.patches import Patch

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    manifest, validation, age, _, masks, counts = distributions.load_accepted_data()
    _writable(FIGURE_ROOT, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _style()
    labels = manifest["age_labels"]
    figure, axis = plt.subplots(figsize=(FIGURE_WIDTH, 3.4))
    figure.subplots_adjust(left=.105, right=.985, bottom=.16, top=.89)
    summaries = _draw_age_susceptibility_violins(axis, age, labels, masks, counts)
    handles = [Patch(facecolor=color, alpha=.65, edgecolor="none", label=f"{cap:.0%} tolerance")
               for cap, color in zip(CAPS, DISTRIBUTION_COLORS, strict=True)]
    axis.set_xlabel("Age (years)", fontsize=9)
    axis.set_ylabel("Susceptible before withdrawal\n(% of each age group)", fontsize=9)
    axis.tick_params(labelsize=8.5)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(.545, .99), ncols=3, frameon=False, fontsize=8.5)
    result = _save(figure, "screening_penalty_v6_c_susceptible_by_age.png", dpi,
                   "v6, R0=3. Empirical age-specific susceptibility before withdrawal at 1%, 2% and 5% post-withdrawal loss caps. White markers are medians and thick bars span the interquartile range.")
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "source_validation": distributions.record(distributions.OUTPUT / "validation.json"),
        "source_feasible": validation["feasible"],
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "r0": manifest["r0"],
        "age_labels": labels,
        "age_summaries": summaries,
        "histogram_bin_width_pp": .1,
        "reference_overlays": False,
    }
    path = _writable(LOG_ROOT / "susceptible_by_age_render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return result


def _draw_tolerance_violins(axis, values, masks, counts, *, bounds, tick_step, bin_width):
    quantiles = []
    for position, (mask, count, color) in enumerate(zip(masks, counts, DISTRIBUTION_COLORS, strict=True)):
        quantiles.append(distributions.empirical_violin(axis, position, values[mask], count, color, .28, bin_width, bounds=bounds) if count else None)
    lower, upper = bounds
    axis.set(xlim=(-.6, 2.6), ylim=bounds, yticks=np.arange(lower, upper + tick_step, tick_step))
    axis.set_xticks(range(len(CAPS)), [f"{cap:.0%}" for cap in CAPS])
    return quantiles


def _tolerance_violin_figure(values, masks, counts, *, ylabel, bounds, tick_step, bin_width):
    _writable(FIGURE_ROOT, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _style()
    figure, axis = plt.subplots(figsize=(FIGURE_WIDTH, 3.4))
    figure.subplots_adjust(left=.105, right=.985, bottom=.17, top=.94)
    quantiles = _draw_tolerance_violins(axis, values, masks, counts, bounds=bounds, tick_step=tick_step, bin_width=bin_width)
    axis.set_xlabel("Final-size tolerance", fontsize=9)
    axis.set_ylabel(ylabel, fontsize=9)
    axis.tick_params(labelsize=8.5)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E5E9ED", linewidth=.6)
    return figure, quantiles


def _tolerance_contacts(manifest):
    contacts, _, weights, population, labels = _contact_intensity()
    contact_source = distributions.record(CONTACT_PATH)
    if contact_source not in manifest["source_records"] or list(labels) != manifest["age_labels"]:
        raise ValueError("contact input differs from the accepted full-space scan")
    np.testing.assert_allclose(population, manifest["population_weights"], atol=1e-12, rtol=0)
    return contacts, weights, contact_source


def render_contact_preference_by_tolerance(dpi: int) -> dict:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    manifest, validation, allocations, masks, counts = distributions.load_tolerance_allocations()
    contacts, weights, contact_source = _tolerance_contacts(manifest)
    preference = _targeting_excess(allocations, contacts, weights)
    if not np.isfinite(preference).all():
        raise ValueError("contact preference must be finite for all accepted policies")

    tick_step = 4
    bounds = (tick_step * np.floor(min(0., preference.min()) / tick_step),
              tick_step * np.ceil(max(0., preference.max()) / tick_step))
    bin_width = .1
    figure, quantiles = _tolerance_violin_figure(preference, masks, counts, ylabel="Contact preference (pp)",
                                               bounds=bounds, tick_step=tick_step, bin_width=bin_width)
    summaries = [
        {"tolerance": cap, "count": count, "min_q25_median_q75_max_pp": values}
        for cap, count, values in zip(CAPS, counts, quantiles, strict=True)
    ]
    result = _save(figure, "screening_penalty_v6_c_contact_preference_by_tolerance.png", dpi,
                   "v6, R0=3. Contact preference distributions for all accepted screening policies under each post-withdrawal loss tolerance.")
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "r0": manifest["r0"],
        "source_validation": distributions.record(distributions.OUTPUT / "validation.json"),
        "source_feasible": validation["feasible"],
        "source_contacts": contact_source,
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "measure": "100 * (contact-weighted mean screening intensity - population-weighted mean screening intensity)",
        "screening_group_labels": list(AGE_LABELS),
        "population_weights": weights.tolist(),
        "contact_intensities": contacts.tolist(),
        "histogram_bin_width_pp": bin_width,
        "summaries": summaries,
    }
    path = _writable(LOG_ROOT / "contact_preference_by_tolerance_render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return result


def _tolerance_screening_weights(manifest):
    config_path = PROJECT_ROOT / manifest["base_config"]
    screening = _json(config_path)["screening"]
    weights = np.bincount(screening["model_age_to_screening_group"], weights=manifest["population_weights"])
    return config_path, screening["group_labels"], weights


def render_screening_intensity_by_tolerance(dpi: int) -> dict:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    manifest, validation, allocations, masks, counts = distributions.load_tolerance_allocations()
    config_path, group_labels, weights = _tolerance_screening_weights(manifest)
    intensity_percent = 100 * (allocations @ weights)
    tick_step = 10
    lower = tick_step * np.floor(intensity_percent.min() / tick_step)
    upper = max(lower + tick_step, tick_step * np.ceil(intensity_percent.max() / tick_step))
    bin_width = .1
    figure, quantiles = _tolerance_violin_figure(intensity_percent, masks, counts, ylabel="Overall screening intensity (%)",
                                               bounds=(lower, upper), tick_step=tick_step, bin_width=bin_width)
    result = _save(figure, "screening_penalty_v6_c_screening_intensity_by_tolerance.png", dpi,
                   "v6, R0=3. Population-weighted overall screening intensity for all accepted policies under each post-withdrawal loss tolerance.")
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "r0": manifest["r0"],
        "source_validation": distributions.record(distributions.OUTPUT / "validation.json"),
        "source_feasible": validation["feasible"],
        "source_config": distributions.record(config_path),
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "measure": "100 * sum(screening group population share * screening rate)",
        "screening_group_labels": group_labels,
        "population_weights": weights.tolist(),
        "histogram_bin_width_pp": bin_width,
        "summaries": [
            {"tolerance": cap, "count": count, "min_q25_median_q75_max_percent": values}
            for cap, count, values in zip(CAPS, counts, quantiles, strict=True)
        ],
    }
    path = _writable(LOG_ROOT / "screening_intensity_by_tolerance_render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return result


def render_tolerance_distributions(dpi: int) -> dict:
    from matplotlib.patches import Patch

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    manifest, validation, (indices, age), masks, counts = distributions.load_tolerance_data("indices", "susceptible_on_by_age")
    allocations = distributions.screening_rates_from_indices(indices, manifest["grid_count"], len(masks[0]))
    contacts, contact_weights, contact_source = _tolerance_contacts(manifest)
    config_path, group_labels, weights = _tolerance_screening_weights(manifest)
    preference = _targeting_excess(allocations, contacts, contact_weights)
    intensity = 100 * (allocations @ weights)
    reference_rates = np.asarray(manifest["reference_rates"], dtype=float)
    reference_age = 100 * np.asarray(manifest["reference_s_on"], dtype=float)
    reference_preference = float(_targeting_excess(reference_rates[None, :], contacts, contact_weights)[0])
    reference_intensity = float(100 * (reference_rates @ weights))

    _writable(FIGURE_ROOT, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _style()
    width_ratios = (3., 1.12, 1.12)
    figure, (age_axis, preference_axis, intensity_axis) = plt.subplots(
        1, 3, figsize=(FIGURE_WIDTH, FINAL_STATE_FIGURE_HEIGHT), gridspec_kw={"width_ratios": width_ratios}
    )
    figure.subplots_adjust(left=.085, right=.985, bottom=.19, top=.86, wspace=.35)
    age_labels = manifest["age_labels"]
    age_summaries = _draw_age_susceptibility_violins(age_axis, age, age_labels, masks, counts)
    age_axis.set(yticks=(0, 25, 50, 75, 100), xlabel="Age (years)",
                 ylabel="Susceptible before withdrawal\n(% of each age group)")

    preference_summaries = _draw_tolerance_violins(
        preference_axis, preference, masks, counts, bounds=(-12., 8.), tick_step=4, bin_width=.1
    )
    intensity_summaries = _draw_tolerance_violins(
        intensity_axis, intensity, masks, counts, bounds=(10., 60.), tick_step=10, bin_width=.1
    )
    preference_axis.set(xlabel="Final-size tolerance", ylabel="Contact preference (pp)")
    intensity_axis.set(xlabel="Final-size tolerance", ylabel="Overall screening intensity (%)")

    reference_style = {"color": KIND_COLORS["baseline"], "linestyle": "--", "linewidth": .9, "zorder": 8}
    reference_line, = age_axis.plot(range(len(age_labels)), reference_age, marker="D", markersize=2.65,
                                   markerfacecolor="white", markeredgewidth=.7, **reference_style)
    preference_axis.axhline(reference_preference, **reference_style)
    intensity_axis.axhline(reference_intensity, **reference_style)
    for axis in (age_axis, preference_axis, intensity_axis):
        axis.tick_params(length=2.5, pad=2)
        axis.xaxis.labelpad = axis.yaxis.labelpad = 2
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#DDE2E8", linewidth=.45)
    handles = [Patch(facecolor=color, alpha=.65, edgecolor="none") for color in DISTRIBUTION_COLORS]
    legend_labels = [f"{cap:.0%} tolerance" for cap in CAPS] + [KIND_LABELS["baseline"]]
    figure.legend([*handles, reference_line], legend_labels, loc="upper center", bbox_to_anchor=(.53, .995),
                  ncols=4, frameon=False, handlelength=1.8, columnspacing=1.6)
    result = _save(figure, "screening_penalty_v6_c_tolerance_distributions.png", dpi,
                   "v6, R0=3. Age susceptibility before withdrawal, contact preference, and overall screening intensity for the 1%, 2%, and 5% loss tolerances. Dashed marks indicate the unpenalized post-withdrawal optimum used to define the tolerances.")
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "r0": manifest["r0"],
        "source_manifest": distributions.record(distributions.MANIFEST),
        "source_validation": distributions.record(distributions.OUTPUT / "validation.json"),
        "source_feasible": validation["feasible"],
        "source_contacts": contact_source,
        "source_config": distributions.record(config_path),
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "panel_width_ratios": width_ratios,
        "age_labels": age_labels,
        "screening_group_labels": group_labels,
        "screening_group_population_weights": weights.tolist(),
        "tolerances": list(CAPS),
        "counts": counts,
        "histogram_bin_width_pp": .1,
        "age_summaries": age_summaries,
        "contact_preference_quantiles_pp": preference_summaries,
        "screening_intensity_quantiles_percent": intensity_summaries,
        "optimal_allocation_reference": {
            "post_withdrawal_final_size": manifest["reference_score"],
            "screening_rates": reference_rates.tolist(),
            "susceptible_by_age_percent": reference_age.tolist(),
            "contact_preference_pp": reference_preference,
            "overall_screening_intensity_percent": reference_intensity,
        },
    }
    path = _writable(LOG_ROOT / "tolerance_distributions_render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return result


def _tolerance_final_sizes(manifest, susceptible, post):
    on_percent = 100 * (1 - susceptible)
    post_percent = 100 * post
    if not np.isfinite(on_percent).all() or not np.isfinite(post_percent).all() or np.any(post_percent < on_percent - 1e-8):
        raise ValueError("invalid cumulative infection final sizes in the accepted aggregate")
    reference_on = float(100 * (1 - np.dot(manifest["reference_s_on"], manifest["population_weights"])))
    reference_post = 100 * manifest["reference_score"]
    return on_percent, post_percent, reference_on, reference_post


def _draw_final_size_violins(axes, on_percent, post_percent, reference_on, reference_post, masks, counts, *, tick_step=2, bin_width=.025):
    on_axis, post_axis = axes
    lower = tick_step * np.floor(min(on_percent.min(), post_percent.min(), reference_on, reference_post) / tick_step)
    upper = tick_step * np.ceil(max(on_percent.max(), post_percent.max(), reference_on, reference_post) / tick_step)
    bounds = (lower, upper)
    on_quantiles = _draw_tolerance_violins(on_axis, on_percent, masks, counts, bounds=bounds, tick_step=tick_step, bin_width=bin_width)
    post_quantiles = _draw_tolerance_violins(post_axis, post_percent, masks, counts, bounds=bounds, tick_step=tick_step, bin_width=bin_width)

    reference_style = {"color": KIND_COLORS["baseline"], "linestyle": "--", "linewidth": .9, "zorder": 8}
    for axis, title, reference in (
        (on_axis, "On-intervention final size", reference_on),
        (post_axis, "Post-withdrawal final size", reference_post),
    ):
        axis.set_title(title, pad=4, fontweight="bold")
        axis.axhline(reference, **reference_style)
        axis.tick_params(length=2.5, pad=2)
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#DDE2E8", linewidth=.45)
    return on_quantiles, post_quantiles


def render_final_size_by_tolerance(dpi: int) -> dict:
    from matplotlib.patches import Patch

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    manifest, validation, (susceptible, post), masks, counts = distributions.load_tolerance_data("susceptible_on_total", "post_final")
    on_percent, post_percent, reference_on, reference_post = _tolerance_final_sizes(manifest, susceptible, post)

    _writable(FIGURE_ROOT, PROJECT_ROOT / "figures/plots").mkdir(parents=True, exist_ok=True)
    _style()
    figure, (on_axis, post_axis) = plt.subplots(1, 2, figsize=(FIGURE_WIDTH, FINAL_STATE_FIGURE_HEIGHT), sharey=True)
    figure.subplots_adjust(left=.09, right=.985, bottom=.19, top=.81, wspace=.16)
    on_quantiles, post_quantiles = _draw_final_size_violins(
        (on_axis, post_axis), on_percent, post_percent, reference_on, reference_post, masks, counts
    )
    on_axis.set_ylabel("Cumulative infections\n(% of population)", labelpad=2)
    figure.supxlabel("Final-size tolerance", x=.5375, y=.035, fontsize=7.5)
    handles = [Patch(facecolor=color, alpha=.65, edgecolor="none") for color in DISTRIBUTION_COLORS]
    legend_labels = [f"{cap:.0%} tolerance" for cap in CAPS] + [KIND_LABELS["baseline"]]
    legend_line = on_axis.lines[-1]
    figure.legend([*handles, legend_line], legend_labels, loc="upper center",
                  bbox_to_anchor=(.53, .995), ncols=4, frameon=False, handlelength=1.8, columnspacing=1.6)
    result = _save(figure, "screening_penalty_v6_c_final_size_by_tolerance.png", dpi,
                   "v6, R0=3. On-intervention and post-withdrawal cumulative infections for each loss tolerance. Dashed lines indicate the unpenalized reference allocation.")
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "r0": manifest["r0"],
        "source_manifest": distributions.record(distributions.MANIFEST),
        "source_validation": distributions.record(distributions.OUTPUT / "validation.json"),
        "source_feasible": validation["feasible"],
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "histogram_bin_width_pp": .025,
        "summaries": [
            {"tolerance": cap, "count": count, "on_quantiles_percent": first, "post_quantiles_percent": second}
            for cap, count, first, second in zip(CAPS, counts, on_quantiles, post_quantiles, strict=True)
        ],
        "optimal_allocation_reference": {
            "screening_rates": manifest["reference_rates"],
            "on_final_size_percent": reference_on,
            "post_final_size_percent": reference_post,
        },
    }
    path = _writable(LOG_ROOT / "final_size_by_tolerance_render_metadata.json", LOG_ROOT)
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return result


def _screening_inequality(rates, weights, total):
    """Evaluate the existing fairness penalty from population and screening shares."""
    if np.any(total <= 1e-12):
        raise ValueError("screening inequality requires positive overall screening")
    shares = rates * weights / np.expand_dims(total, axis=-1)
    return np.sum((shares - weights) ** 2 / weights, axis=-1)


def _load_overview_data(r0: float, outcome: Outcome):
    if r0 == EXAMPLE_R0 and outcome == INFECTIONS:
        manifest, validation, (indices, age, susceptible, post), masks, counts = distributions.load_tolerance_data(
            "indices", "susceptible_on_by_age", "susceptible_on_total", "post_final", use_frozen_configuration=True
        )
        on, post, reference_on, reference_post = _tolerance_final_sizes(manifest, susceptible, post)
        return manifest, distributions.MANIFEST, distributions.OUTPUT / "validation.json", validation["feasible"], indices, age, masks, counts, on, post, {
            "rates": manifest["reference_rates"], "s_on": manifest["reference_s_on"], "on": reference_on, "post": reference_post,
        }

    from experiments.screening_boundary_grid import penalty_tolerances as scan

    manifest = distributions.verify_saved_tolerance_manifest(scan.verify_manifest)
    manifest_sha = _sha256(scan.MANIFEST)
    validation_path = scan.OUTPUT / "validation.json"
    validation = _json(validation_path)
    aggregate_path = scan.OUTPUT / "aggregate.json"
    aggregate = _json(aggregate_path)
    if (validation["status"] != "valid" or validation["error_count"] or validation["manifest_sha256"] != manifest_sha
            or validation["points_per_r0"] != scan.GRID**4 or validation["aggregate"] != scan.record(aggregate_path)
            or validation["cases"] != aggregate["cases"] or aggregate["cells_validation"] != scan.record(scan.OUTPUT / "cells_validation.json")):
        raise ValueError("tolerance overview requires the synchronized zero-error gate")
    item, = [case for case in validation["cases"] if (case["r0"], case["objective"]) == (r0, outcome.key)]
    indices, age, post, masks = scan.load_case(manifest, manifest_sha, item)
    reference = manifest["references"][str(int(r0))][outcome.key].copy()
    reference["on"] *= outcome.scale
    reference["post"] *= outcome.scale
    weights = np.asarray(manifest["objective_weights"][outcome.key])
    on = (weights.sum() - age @ weights) * outcome.scale
    return manifest, scan.MANIFEST, validation_path, item["feasible"], indices, age, masks, item["counts"], on, post * outcome.scale, reference


def _distribution_bounds(values, reference, extra=()):
    low = min(values.min(), reference, *extra)
    high = max(values.max(), reference, *extra)
    ticks = MaxNLocator(nbins=4).tick_values(low, high)
    return (float(ticks[0]), float(ticks[-1])), float(ticks[1] - ticks[0])


def render_tolerance_overview(dpi: int, r0: float = EXAMPLE_R0, outcome: Outcome = INFECTIONS, *, output_directory: Path | None = None, log_directory: Path | None = None) -> dict:
    from matplotlib.patches import Patch

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    if output_directory is None:
        figure_root = _writable(outcome.figure_root, PROJECT_ROOT / "figures/plots")
        default_log = outcome.log_root
    else:
        preview_root = PROJECT_ROOT / "figures/tmp"
        figure_root = _writable(output_directory, preview_root)
        default_log = outcome.log_root / "renders" / figure_root.relative_to(preview_root)
    log_root = _writable(default_log if log_directory is None else log_directory, PROJECT_ROOT / "analysis_pipeline/logs")
    filename = outcome.filename("tolerance_overview", r0)
    name = "tolerance_overview_render_metadata.json" if r0 == EXAMPLE_R0 else f"r0_{r0:g}_tolerance_overview_render_metadata.json"
    receipt = _writable(log_root / name, log_root)
    if _writable(figure_root / filename, figure_root).exists() or receipt.exists():
        raise FileExistsError("tolerance overview or render receipt already exists. Choose fresh output and log directories.")

    manifest, source_manifest, source_validation, feasible, indices, age, masks, counts, on, post, reference = _load_overview_data(r0, outcome)
    if not len(post):
        raise ValueError("the accepted full grid has no configurations within the selected caps")
    reference_on, reference_post = reference["on"], reference["post"]
    allocations = distributions.screening_rates_from_indices(indices, manifest["grid_count"], len(masks[0]))
    contacts, contact_weights, contact_source = _tolerance_contacts(manifest)
    config_path, group_labels, weights = _tolerance_screening_weights(manifest)
    preference = _targeting_excess(allocations, contacts, contact_weights)
    total_screening = allocations @ weights
    intensity = 100 * total_screening
    inequality = _screening_inequality(allocations, weights, total_screening)
    zero_threshold = outcome.scale * 1e-10
    added = post - on
    added[np.abs(added) <= zero_threshold] = 0
    reference_added = reference_post - reference_on
    if abs(reference_added) <= zero_threshold:
        reference_added = 0.
    reference_rates = np.asarray(reference["rates"], dtype=float)
    reference_age = 100 * np.asarray(reference["s_on"], dtype=float)
    reference_preference = float(_targeting_excess(reference_rates[None, :], contacts, contact_weights)[0])
    reference_total = float(reference_rates @ weights)
    reference_intensity = 100 * reference_total
    reference_inequality = float(_screening_inequality(reference_rates, weights, reference_total))

    figure_root.mkdir(parents=True, exist_ok=True)
    log_root.mkdir(parents=True, exist_ok=True)
    _style()
    figure = plt.figure(figsize=(FIGURE_WIDTH, FINAL_STATE_FIGURE_HEIGHT))
    original = r0 == EXAMPLE_R0 and outcome == INFECTIONS
    outer = figure.add_gridspec(1, 2, width_ratios=(1.67, 1.), left=.04 if original else .06, right=.984,
                               bottom=.18, top=.82, wspace=.16)
    age_axis = figure.add_subplot(outer[0, 1])
    left_grid = outer[0, 0].subgridspec(2, 3, hspace=.56, wspace=.39)
    inequality_axis = figure.add_subplot(left_grid[0, 0])
    intensity_axis = figure.add_subplot(left_grid[0, 1])
    on_axis = figure.add_subplot(left_grid[0, 2])
    preference_axis = figure.add_subplot(left_grid[1, 0])
    added_axis = figure.add_subplot(left_grid[1, 1])
    post_axis = figure.add_subplot(left_grid[1, 2], sharey=on_axis)

    age_labels = manifest["age_labels"]
    age_summaries = _draw_age_susceptibility_violins(age_axis, age, age_labels, masks, counts)
    age_axis.set(yticks=(0, 25, 50, 75, 100), xlabel="Age (years)", ylabel="Susceptible (% of each age group)")
    age_axis.set_title("Susceptible before withdrawal", pad=4, fontweight="bold")
    inequality_bounds = (0., max(.5, .5 * np.ceil(2 * max(inequality.max(), reference_inequality))))
    inequality_quantiles = _draw_tolerance_violins(
        inequality_axis, inequality, masks, counts, bounds=inequality_bounds, tick_step=.5, bin_width=.01
    )
    inequality_axis.set_title("Screening inequality", pad=4, fontweight="bold")
    preference_bounds, preference_step = ((-12., 8.), 4.) if original else _distribution_bounds(preference, reference_preference)
    intensity_bounds, intensity_step = ((10., 60.), 10.) if original else _distribution_bounds(intensity, reference_intensity)
    preference_quantiles = _draw_tolerance_violins(
        preference_axis, preference, masks, counts, bounds=preference_bounds, tick_step=preference_step, bin_width=preference_step / 40
    )
    intensity_quantiles = _draw_tolerance_violins(
        intensity_axis, intensity, masks, counts, bounds=intensity_bounds, tick_step=intensity_step, bin_width=.1 if original else intensity_step / 40
    )
    preference_axis.set_title("Contact preference (pp)", pad=4, fontweight="bold")
    intensity_axis.set_title("Screening intensity (%)", pad=4, fontweight="bold")
    if original:
        added_bounds, added_step = (0., 2 * np.ceil(max(2., added.max(), reference_added) / 2)), 2.
    else:
        added_bounds, added_step = _distribution_bounds(added, reference_added, (0.,))
    added_bin_width = added_step / 20
    added_quantiles = _draw_tolerance_violins(
        added_axis, added, masks, counts, bounds=added_bounds, tick_step=added_step, bin_width=added_bin_width
    )
    added_axis.set_ylim(min(added_bounds[0], -.175 * added_step), added_bounds[1])
    if outcome == DEATHS:
        added_axis.set_title("Added deaths", pad=4, fontweight="bold")
        added_axis.set_ylabel("Per 100,000", labelpad=2)
    else:
        added_axis.set_title(outcome.added_label, pad=4, fontweight="bold")
    _, burden_step = _distribution_bounds(on, reference_on, (post.max(), reference_post))
    if original:
        burden_step = 2.
    on_quantiles, post_quantiles = _draw_final_size_violins(
        (on_axis, post_axis), on, post, reference_on, reference_post, masks, counts,
        tick_step=burden_step, bin_width=burden_step / 80
    )
    for axis, title in ((on_axis, "On-intervention"), (post_axis, "Post-withdrawal")):
        axis.title.set_text(title)
        axis.set_ylabel("Final size (%)" if outcome == INFECTIONS else "Deaths per 100,000", labelpad=2)
    for axis in (preference_axis, added_axis, post_axis):
        axis.set_xlabel("Final-size tolerance" if outcome == INFECTIONS else "Death tolerance")

    reference_style = {"color": KIND_COLORS["baseline"], "linestyle": "--", "linewidth": .9, "zorder": 8}
    age_axis.plot(range(len(age_labels)), reference_age, marker="D", markersize=2.65,
                  markerfacecolor="white", markeredgewidth=.7, **reference_style)
    inequality_axis.axhline(reference_inequality, **reference_style)
    preference_axis.axhline(reference_preference, **reference_style)
    intensity_axis.axhline(reference_intensity, **reference_style)
    added_axis.axhline(reference_added, **reference_style)
    for axis in figure.axes:
        axis.tick_params(length=2.3, pad=1.7, labelsize=6.2)
        axis.xaxis.labelpad = 2
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#DDE2E8", linewidth=.4)
    for axis in (inequality_axis, intensity_axis, on_axis, preference_axis, added_axis, post_axis):
        axis.title.set_fontsize(6.4)
        axis.xaxis.label.set_fontsize(6.6)
        axis.yaxis.label.set_fontsize(6.2)
    handles = [Patch(facecolor=color, alpha=.65, edgecolor="none") for color in DISTRIBUTION_COLORS]
    legend_labels = [f"{cap:.0%} tolerance" for cap in CAPS] + [KIND_LABELS["baseline"]]
    figure.legend([*handles, Line2D([], [], **reference_style)], legend_labels, loc="upper center",
                  bbox_to_anchor=(.51, .995), ncols=4, frameon=False, handlelength=1.8, columnspacing=1.6)
    if original:
        description = ("v6, R0=3. Age susceptibility, screening inequality and intensity, on-intervention final size, "
                       "contact preference, added infections after withdrawal, and post-withdrawal final size. "
                       "Dashed marks identify the reference allocation.")
    else:
        description = f"v6, R0={r0:g}, tolerance on post-withdrawal {outcome.title}. Empirical distributions and the unpenalized reference."
    result = _save(figure, filename, dpi, description, output_root=figure_root, protect_existing=True)
    metadata = {
        "status": "rendered",
        "dpi": dpi,
        "figure": result,
        "r0": r0, "objective": outcome.key, "outcome_units": outcome.units,
        "source_manifest": distributions.record(source_manifest),
        "source_validation": distributions.record(source_validation),
        "source_feasible": feasible,
        "frozen_configuration": {
            "original_path": distributions.TOLERANCE_CONFIGURATION_SOURCE,
            "snapshot": distributions.record(distributions.FROZEN_TOLERANCE_CONFIGURATION),
        },
        "source_contacts": contact_source,
        "source_config": distributions.record(config_path),
        "script_sha256": _sha256(Path(__file__)),
        "distribution_helpers_sha256": _sha256(Path(distributions.__file__)),
        "layout": {
            "left": [
                ["screening_inequality", "overall_screening_intensity", "on_intervention_burden"],
                ["contact_preference", "post_withdrawal_added_burden", "post_withdrawal_burden"],
            ],
            "right": "susceptible_by_age",
        },
        "age_labels": age_labels,
        "screening_group_labels": group_labels,
        "screening_group_population_weights": weights.tolist(),
        "tolerances": list(CAPS),
        "counts": counts,
        "age_summaries": age_summaries,
        "screening_inequality_quantiles": inequality_quantiles,
        "contact_preference_quantiles_pp": preference_quantiles,
        "screening_intensity_quantiles_percent": intensity_quantiles,
        "on_burden_quantiles": on_quantiles,
        "post_burden_quantiles": post_quantiles,
        "post_withdrawal_added_burden": {
            "zero_threshold": zero_threshold,
            "histogram_bin_width": added_bin_width,
            "quantiles": added_quantiles,
        },
        "optimal_allocation_reference": {
            "screening_rates": reference_rates.tolist(),
            "susceptible_by_age_percent": reference_age.tolist(),
            "screening_inequality": reference_inequality,
            "contact_preference_pp": reference_preference,
            "overall_screening_intensity_percent": reference_intensity,
            "on_burden": reference_on,
            "post_burden": reference_post,
            "post_withdrawal_added_burden": reference_added,
        },
    }
    with receipt.open("x", encoding="utf-8") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    parser.add_argument("--objective", choices=(INFECTIONS.key, DEATHS.key), default=INFECTIONS.key)
    parser.add_argument("--r0", type=float, choices=(3., 9.), default=EXAMPLE_R0)
    parser.add_argument("--output-directory", type=Path, help="Render the tolerance overview to a directory under figures/tmp/.")
    parser.add_argument("--log-directory", type=Path, help="Write the tolerance overview receipt under analysis_pipeline/logs/.")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--boundary-slices", action="store_true", help="Render the four boundary slices at the specified R0.")
    selection.add_argument("--all-boundary-slices", action="store_true", help="Render one boundary-slice figure for each of the six fixed age-band pairs at the specified R0.")
    selection.add_argument("--susceptible-by-age", action="store_true", help="Render the age-specific susceptibility figure from the accepted full-space scan.")
    selection.add_argument("--contact-preference-by-tolerance", action="store_true", help="Render contact preference distributions from the accepted full-space scan.")
    selection.add_argument("--screening-intensity-by-tolerance", action="store_true", help="Render overall screening intensity distributions from the accepted full-space scan.")
    selection.add_argument("--tolerance-distributions", action="store_true", help="Render the three tolerance distributions together with the optimal allocation.")
    selection.add_argument("--final-size-by-tolerance", action="store_true", help="Render the on-intervention and post-withdrawal final-size distributions.")
    selection.add_argument("--tolerance-overview", action="store_true", help="Render the seven tolerance panels in one figure.")
    arguments = parser.parse_args(argv)
    if (arguments.output_directory is not None or arguments.log_directory is not None) and not arguments.tolerance_overview:
        parser.error("--output-directory and --log-directory apply to --tolerance-overview")
    outcome = DEATHS if arguments.objective == DEATHS.key else INFECTIONS
    if arguments.boundary_slices or arguments.all_boundary_slices:
        figures = render_boundary_slices(arguments.dpi, arguments.r0, outcome, all_pairs=arguments.all_boundary_slices)
    elif arguments.tolerance_overview:
        figures = [render_tolerance_overview(arguments.dpi, arguments.r0, outcome,
                                             output_directory=arguments.output_directory, log_directory=arguments.log_directory)]
    elif any((arguments.susceptible_by_age, arguments.contact_preference_by_tolerance, arguments.screening_intensity_by_tolerance,
              arguments.tolerance_distributions, arguments.final_size_by_tolerance)) and (outcome != INFECTIONS or arguments.r0 != EXAMPLE_R0):
        parser.error("Choose --tolerance-overview for this objective and R0")
    elif arguments.r0 != EXAMPLE_R0:
        parser.error("--r0 9 selects --boundary-slices, --all-boundary-slices or --tolerance-overview")
    elif arguments.susceptible_by_age:
        figures = [render_susceptible_by_age(arguments.dpi)]
    elif arguments.contact_preference_by_tolerance:
        figures = [render_contact_preference_by_tolerance(arguments.dpi)]
    elif arguments.screening_intensity_by_tolerance:
        figures = [render_screening_intensity_by_tolerance(arguments.dpi)]
    elif arguments.tolerance_distributions:
        figures = [render_tolerance_distributions(arguments.dpi)]
    elif arguments.final_size_by_tolerance:
        figures = [render_final_size_by_tolerance(arguments.dpi)]
    elif outcome == DEATHS:
        figures = render_deaths(arguments.dpi)
    else:
        figures = render(arguments.dpi)
    for record in figures:
        print(record["file"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
