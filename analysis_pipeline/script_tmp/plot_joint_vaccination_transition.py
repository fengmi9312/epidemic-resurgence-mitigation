"""Render the validated joint-vaccination grid into temporary diagnostic figures."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = ROOT / "config/experiments/joint_vaccination_transition_v1.json"
DESTINATION = ROOT / "figures/tmp/joint_vaccination_transition_v1"
LOG = ROOT / "analysis_pipeline/logs/joint_vaccination_transition"


def owned_plot_path(path: Path, owner: Path) -> Path:
    path, owner = path.absolute(), owner.absolute()
    if not any(owner.is_relative_to(base) for base in (ROOT / "figures/tmp", ROOT / "analysis_pipeline/logs")) or not path.is_relative_to(owner):
        raise ValueError("plot destination escapes its repository owner")
    if owner.resolve() != owner or path.resolve() != path:
        raise ValueError("plot destination follows a link away from its designated owner")
    return path


_matplotlib_cache = ROOT / "analysis_pipeline/logs/matplotlib"
os.environ["MPLCONFIGDIR"] = str(owned_plot_path(_matplotlib_cache, _matplotlib_cache))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
import numpy as np
import pandas as pd
from PIL import Image

PROFILES = ("v5", "v6", "v7")
R0_VALUES = (2, 5, 8, 11)
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
UNITS = {
    "cumulative_infections": (100.0, "Cumulative infections (% of population)"),
    "deaths": (100000.0, "Deaths per 100,000 population"),
    "yll": (100000.0, "YLL per 100,000 population"),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def checked_destination(path: Path, owner: Path) -> Path:
    path = owned_plot_path(path, owner)
    path.parent.mkdir(parents=True, exist_ok=True)
    return owned_plot_path(path, owner)


def ordered_grid(rows: pd.DataFrame) -> pd.DataFrame:
    if len(rows) != 10201 or rows.duplicated(["budget_index", "total_index"]).any():
        raise ValueError("each figure requires one complete 101-by-101 grid")
    expected = pd.MultiIndex.from_product([range(101), range(101)], names=["budget_index", "total_index"])
    result = rows.set_index(["budget_index", "total_index"]).reindex(expected)
    required = ["initial_intensity", "vaccine_budget", "joint_final", "sequential_final", "npi_total", "vaccine_used", "vaccine_preference_pp", "npi_preference_pp", "elapsed_seconds"]
    if not np.isfinite(result[required].to_numpy(float)).all():
        raise ValueError("missing or non-finite plot data")
    if not np.allclose(result.initial_intensity.to_numpy().reshape(101, 101)[0], np.arange(101) / 100):
        raise ValueError("unexpected initial-intensity coordinates")
    if not np.allclose(result.vaccine_budget.to_numpy().reshape(101, 101)[:, 0], np.arange(101) / 100):
        raise ValueError("unexpected vaccine-budget coordinates")
    return result


def draw_threshold(axis, rows: pd.DataFrame) -> None:
    thresholds = rows.groupby("total_index", sort=True).vmin.first().reindex(range(101)).to_numpy(float)
    thresholds[(thresholds < 0) | (thresholds > 1)] = np.nan
    axis.plot(np.arange(101), 100 * thresholds, color="white", linewidth=2.0)
    axis.plot(np.arange(101), 100 * thresholds, color="#333333", linewidth=0.9, linestyle="--")


def draw_panel(figure, axis, values, title, label, cmap, norm, rows):
    raster = axis.pcolormesh(np.arange(101), np.arange(101), values, shading="nearest", cmap=cmap, norm=norm, rasterized=True)
    draw_threshold(axis, rows)
    axis.set(xlim=(0, 100), ylim=(0, 100), xticks=range(0, 101, 25), yticks=range(0, 101, 25), title=title,
             xlabel="Initial screening intensity (%)", ylabel="Vaccine budget B (% coverage equivalent)")
    colorbar = figure.colorbar(raster, ax=axis, pad=0.025, fraction=0.05)
    colorbar.set_label(label, fontsize=8)
    colorbar.ax.tick_params(labelsize=8)


def render_combination(rows: pd.DataFrame, profile: str, r0: int, objective: str, limits: dict, dpi: int) -> Path:
    grid = ordered_grid(rows)
    factor, unit = UNITS[objective]
    def values(name):
        return grid[name].to_numpy(float).reshape(101, 101)
    gain = factor * (values("sequential_final") - values("joint_final"))
    if gain.min() < -1e-6 * max(1.0, limits["burden"]):
        raise ValueError("joint policy is worse than its sequential incumbent")
    pref = limits["preference"]
    specs = [
        (factor * values("joint_final"), "Eventual epidemic burden", unit, "magma", Normalize(0, limits["burden"])),
        (np.maximum(gain, 0), "Gain over sequential search", "Burden reduction (" + ("percentage points" if objective == "cumulative_infections" else "per 100,000") + ")", "viridis", Normalize(0, limits["gain"])),
        (100 * values("npi_total"), "Transitional NPI intensity", "Population-weighted intensity (%)", "viridis", Normalize(0, 100)),
        (values("vaccine_preference_pp"), "Vaccine allocation", "Contact preference (pp)", "RdBu_r", TwoSlopeNorm(0, vmin=-pref, vmax=pref)),
        (values("npi_preference_pp"), "Transitional NPI allocation", "Contact preference (pp)", "RdBu_r", TwoSlopeNorm(0, vmin=-pref, vmax=pref)),
        (values("elapsed_seconds"), "Measured work per cell", "Wall time including refinements (s)", "cividis", Normalize(0, limits["time"])),
    ]
    figure, axes = plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.17, top=0.88, wspace=0.45, hspace=0.43)
    for axis, spec in zip(axes.flat, specs, strict=True):
        draw_panel(figure, axis, *spec, rows)
    figure.suptitle(f"Joint vaccination and transitional NPIs · {profile} · $R_0={r0}$", fontsize=16, y=0.97)
    figure.text(0.5, 0.915, f"Objective: {objective.replace('_', ' ')}; 101 × 101 conditions; initial policies held fixed", ha="center", fontsize=10, color="#555555")
    figure.text(0.5, 0.075, r"Dashed line: $B=V_{\min}$; sufficient protection permits direct withdrawal.", ha="center", fontsize=9)
    figure.text(0.5, 0.043, "Linear contact preference; zero allocation has zero preference. Colour scales are shared within each objective.", ha="center", fontsize=8)
    figure.text(0.5, 0.017, "Finite-search results; global optimality and minimum NPI resource use are not certified.", ha="center", fontsize=8, color="#666666")
    output = checked_destination(DESTINATION / f"{profile}_{objective}_r0_{r0}.png", DESTINATION)
    figure.savefig(output, dpi=dpi, facecolor="white")
    plt.close(figure)
    return output


def render_overview(rows: pd.DataFrame, profile: str, objective: str, maximum: float, dpi: int) -> Path:
    figure, axes = plt.subplots(1, 4, figsize=(14, 4.3))
    figure.subplots_adjust(left=0.055, right=0.91, bottom=0.25, top=0.8, wspace=0.26)
    factor, unit = UNITS[objective]
    raster = None
    for axis, r0 in zip(axes, R0_VALUES, strict=True):
        selected = rows[rows.r0 == r0]
        grid = ordered_grid(selected)
        raster = axis.pcolormesh(np.arange(101), np.arange(101), factor * grid.joint_final.to_numpy().reshape(101, 101), shading="nearest", cmap="magma", vmin=0, vmax=maximum, rasterized=True)
        draw_threshold(axis, selected)
        axis.set(xlim=(0, 100), ylim=(0, 100), xticks=range(0, 101, 25), yticks=range(0, 101, 25), title=f"$R_0={r0}$", xlabel="Initial screening intensity (%)")
    axes[0].set_ylabel("Vaccine budget B (%)")
    bar_axis = figure.add_axes((0.925, 0.25, 0.012, 0.55))
    figure.colorbar(raster, cax=bar_axis).set_label(unit, fontsize=9)
    figure.suptitle(f"Eventual burden under joint design · {profile} · {objective.replace('_', ' ')}", fontsize=15, y=0.94)
    figure.text(0.5, 0.1, r"Dashed line: $B=V_{\min}$. Budgets are coverage equivalents; initial policies target the specified objective.", ha="center", fontsize=9)
    output = checked_destination(DESTINATION / f"{profile}_{objective}_overview.png", DESTINATION)
    figure.savefig(output, dpi=dpi, facecolor="white")
    plt.close(figure)
    return output


def curated_figures(settings) -> tuple[dict, Path | None]:
    """Recovery preserves the hashes recorded before the original submission."""
    baseline = ROOT / settings.recovery["original_manifest_path"] if settings.recovery else None
    baseline = baseline.with_name("original_curated_figures.json") if baseline else None
    originals = {p: sha256(p) for p in (ROOT / "figures/plots").rglob("*.png")}
    if baseline:
        recorded = json.loads(baseline.read_text(encoding="utf-8-sig"))["figures"]
        for relative, digest in recorded.items():
            path = (ROOT / relative).resolve()
            if not path.is_relative_to(ROOT / "figures/plots") or originals.get(path) != digest:
                raise RuntimeError(f"curated figure differs from original submission: {relative}")
    return originals, baseline


def render(dpi: int = 240, config: str | Path = DEFAULT_CONFIG, validation_revision: str | None = None) -> dict:
    from experiments.joint_vaccination_transition.configuration import load_settings, load_manifest
    from experiments.joint_vaccination_transition.recovery import recovery_binding, verify_recovery_binding

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    settings = load_settings(config)
    generation_root = settings.output_root
    source_root = generation_root
    log_root = LOG / generation_root.name if settings.recovery else LOG
    revised_binding = {}
    if validation_revision:
        from experiments.joint_vaccination_transition.validation_revision import revision_root, revision_binding, verify_validation_revision, verify_revision_binding

        verify_validation_revision(settings, load_manifest(settings), validation_revision)
        source_root = revision_root(settings, validation_revision)
        revised_binding = revision_binding(settings, validation_revision)
        log_root = log_root / "validation_revisions" / validation_revision
    gate = json.loads((source_root / "validation.json").read_text(encoding="utf-8"))
    if gate.get("error_count") != 0 or gate.get("status") not in ("valid", "valid_with_warnings"):
        raise ValueError("joint grid requires a passed aggregate validation")
    source = source_root / "summary.csv.gz"
    for key, path in (("summary_sha256", source), ("manifest_sha256", generation_root / "input_manifest.json"),
                      ("cells_validation_sha256", source_root / "cells_validation.json")):
        if gate.get(key) != sha256(path):
            raise ValueError(f"validated plot source changed: {path.name}")
    for path in (generation_root / "preflight.json", source_root / "cells_validation.json", source_root / "validation.json"):
        receipt = json.loads(path.read_text(encoding="utf-8"))
        if receipt.get("error_count") != 0 or receipt.get("status") not in ("valid", "valid_with_warnings") or receipt.get("manifest_sha256") != gate["manifest_sha256"]:
            raise ValueError(f"invalid plot source hard gate: {path.name}")
        verify_recovery_binding(settings, receipt)
        if validation_revision and path.parent == source_root:
            verify_revision_binding(settings, receipt, validation_revision)
    rows = pd.read_csv(source)
    if len(rows) != 367236 or rows.duplicated(["profile", "r0", "objective", "total_index", "budget_index"]).any():
        raise ValueError("expected exactly 367,236 distinct grid coordinates")
    originals, baseline = curated_figures(settings)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9})
    outputs = []
    for objective in OBJECTIVES:
        current = rows[rows.objective == objective]
        factor, _ = UNITS[objective]
        preference = max(5.0, 5 * np.ceil(np.abs(current[["vaccine_preference_pp", "npi_preference_pp"]].to_numpy()).max() / 5))
        limits = {"burden": 100 if objective == "cumulative_infections" else max(1.0, factor * current.joint_final.max()),
                  "gain": max(0.001, factor * (current.sequential_final - current.joint_final).max()),
                  "preference": preference, "time": max(1.0, current.elapsed_seconds.max())}
        for profile in PROFILES:
            selected = current[current.profile == profile]
            for r0 in R0_VALUES:
                outputs.append(render_combination(selected[selected.r0 == r0], profile, r0, objective, limits, dpi))
            outputs.append(render_overview(selected, profile, objective, limits["burden"], dpi))
    if any(sha256(path) != digest for path, digest in originals.items()):
        raise RuntimeError("a curated figure changed while drawing temporary results")
    artifacts = []
    for path in outputs:
        with Image.open(path) as picture:
            dimensions = list(picture.size)
        artifacts.append({"path": path.relative_to(ROOT).as_posix(), "sha256": sha256(path), "pixels": dimensions})
    receipt = {"status": "valid", "error_count": 0, "cell_count": len(rows), "figure_count": len(artifacts),
               "config": settings.config_path.relative_to(ROOT).as_posix(), "source_root": source_root.relative_to(ROOT).as_posix(),
               "manifest_sha256": gate["manifest_sha256"], **recovery_binding(settings), **revised_binding,
               "summary_sha256": sha256(source), "validation_sha256": sha256(source_root / "validation.json"),
               "curated_baseline": baseline.relative_to(ROOT).as_posix() if baseline else None,
               "curated_baseline_sha256": sha256(baseline) if baseline else None,
               "unchanged_curated_figures": len(originals), "artifacts": artifacts}
    checked_destination(log_root / "validation.json", LOG).write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=240)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--validation-revision", choices=("r1",))
    args = parser.parse_args()
    print(json.dumps(render(args.dpi, args.config, args.validation_revision), indent=2))


if __name__ == "__main__":
    main()
