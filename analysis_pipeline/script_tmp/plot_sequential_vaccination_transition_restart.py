"""Verify and plot the complete vaccination-first v2_restart results without optimization."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "outputs/sequential_vaccination_transition/v2_restart"
DESTINATION = ROOT / "figures/tmp/sequential_vaccination_transition_v2_restart"
LOG = ROOT / "analysis_pipeline/logs/sequential_vaccination_transition/v2_restart"
CONFIG = ROOT / "config/experiments/sequential_vaccination_transition_v2_restart.json"
MANIFEST = CONFIG.with_suffix(".manifest.json")
COMBINATIONS = set(product(("v5", "v6", "v7"), (2.0, 5.0, 8.0, 11.0), ("cumulative_infections", "deaths", "yll")))
FIELDS = ("row_id", "profile", "r0", "objective", "total_index", "budget_index", "initial_intensity", "vaccine_budget", "vmin", "B_final", "sequential_final", "source_sequential_final", "sequential_npi_total", "sequential_vaccine_used", "sequential_vaccine_preference_pp", "sequential_npi_preference_pp", "B_audit_gap", "C_audit_gap", "warning_count")


def owned(path, owner):
    path, owner = Path(path).absolute(), Path(owner).absolute()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner) or path.resolve() != path or owner.resolve() != owner:
        raise ValueError("plot path escapes its repository owner or follows a link")
    return path


def read_json(path):
    return json.loads(owned(path, ROOT).read_text(encoding="utf-8"))


def record(path):
    path = owned(path, ROOT)
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": digest, "bytes": path.stat().st_size}


def check_record(value, expected_path):
    if value != record(expected_path):
        raise ValueError(f"validated artifact changed: {expected_path.name}")


def verify_receipts():
    validation = read_json(DATA / "validation.json")
    aggregate = read_json(DATA / "aggregate.json")
    cells = read_json(DATA / "cells_validation.json")
    preflight = read_json(DATA / "preflight.json")
    manifest = read_json(MANIFEST)
    digest = record(MANIFEST)["sha256"]
    for name, gate in (("validation", validation), ("aggregate", aggregate), ("cells", cells), ("preflight", preflight)):
        if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0 or gate.get("errors") != [] or gate.get("manifest_sha256") != digest:
            raise ValueError(f"missing, foreign or failed {name} hard gate")
        if gate.get("cell_count") != 367236 or gate.get("row_count") != 3636:
            raise ValueError(f"incomplete {name} grid")
    if validation.get("combination_count") != 36 or validation.get("numerical_evaluation_failure_count") != 0 or cells.get("numerical_evaluation_failure_count") != 0:
        raise ValueError("complete zero-failure scientific validation required")
    if validation.get("visual_smoothing") is not False or validation.get("global_optimality_certified") is not False:
        raise ValueError("incorrect scientific interpretation in validation")
    check_record(validation.get("aggregate"), DATA / "aggregate.json")
    check_record(aggregate.get("cells_validation"), DATA / "cells_validation.json")
    check_record(validation.get("summary"), DATA / "summary.csv.gz")
    if aggregate.get("summary") != validation["summary"]:
        raise ValueError("aggregate and final summary bindings differ")
    if (manifest.get("study"), manifest.get("version")) != ("sequential_vaccination_transition", "v2_restart") or read_json(DATA / "input_manifest.json") != manifest:
        raise ValueError("input manifest differs from the pinned restart")
    check_record(manifest.get("config_record"), CONFIG)
    config = read_json(CONFIG)
    check_record(manifest.get("source_recipe_record"), ROOT / config["source_recipe"])
    if config.get("source_recipe_sha256") != manifest["source_recipe_record"]["sha256"]:
        raise ValueError("source recipe identity differs")
    if config.get("output_root") != DATA.relative_to(ROOT).as_posix():
        raise ValueError("wrong configured output owner")
    return validation


def verify_frame(frame):
    import numpy as np
    import pandas as pd

    if not set(FIELDS).issubset(frame.columns) or len(frame) != 367236:
        raise ValueError("summary schema or full cell count differs")
    numeric = [key for key in FIELDS if key not in ("row_id", "profile", "objective", "vmin")]
    if not np.isfinite(frame[numeric].to_numpy(float)).all() or frame[["row_id", "profile", "objective"]].isna().any().any():
        raise ValueError("summary contains missing or non-finite plot data")
    if set(frame.groupby(["profile", "r0", "objective"]).groups) != COMBINATIONS:
        raise ValueError("summary must contain exactly the 36 expected combinations")
    if frame.row_id.nunique() != 3636:
        raise ValueError("summary row identity count differs")
    expected = pd.MultiIndex.from_product([range(101), range(101)], names=["budget_index", "total_index"])
    for _, rows in frame.groupby(["profile", "r0", "objective"], sort=True):
        keys = rows.set_index(["budget_index", "total_index"]).index
        if len(rows) != 10201 or not keys.is_unique or not keys.sort_values().equals(expected):
            raise ValueError("each figure requires one complete 101-by-101 grid")
        groups = rows.groupby("total_index")
        if groups.row_id.nunique().ne(1).any() or groups.vmin.nunique(dropna=False).ne(1).any():
            raise ValueError("row identity or Vmin varies with vaccine budget")
    if frame.groupby("row_id")[["profile", "r0", "objective", "total_index"]].nunique().ne(1).any().any():
        raise ValueError("one row identity names multiple coordinates")
    if not np.array_equal(frame.initial_intensity.to_numpy(), frame.total_index.to_numpy() / 100) or not np.array_equal(frame.vaccine_budget.to_numpy(), frame.budget_index.to_numpy() / 100):
        raise ValueError("fraction coordinates differ from integer grid indices")
    thresholds = frame.vmin.dropna().to_numpy(float)
    if not np.isfinite(thresholds).all() or np.any(thresholds < 0):
        raise ValueError("invalid Vmin reference")
    if (frame[["B_final", "sequential_final", "source_sequential_final"]] < -1e-12).any().any():
        raise ValueError("negative epidemic burden")
    if (frame.sequential_vaccine_used < -1e-12).any() or (frame.sequential_vaccine_used > frame.vaccine_budget + 1e-10).any() or (frame.sequential_npi_total < -1e-12).any() or (frame.sequential_npi_total > 1 + 1e-10).any():
        raise ValueError("infeasible vaccine or NPI totals")
    gaps = frame[["B_audit_gap", "C_audit_gap"]].to_numpy(float)
    if (gaps < 0).any() or (gaps > 1e-6).any() or (frame.warning_count < 0).any() or (frame.warning_count % 1 != 0).any():
        raise ValueError("summary scientific audit or warning counts failed")
    return frame


def verify():
    import pandas as pd

    validation = verify_receipts()
    frame = verify_frame(pd.read_csv(owned(DATA / "summary.csv.gz", DATA), float_precision="round_trip"))
    return frame, validation


def colour_scales(frame):
    import numpy as np

    scales = {}
    for objective, rows in frame.groupby("objective"):
        factor = 100.0 if objective == "cumulative_infections" else 100000.0
        improvement = factor * (rows.source_sequential_final - rows.sequential_final)
        preference = np.abs(rows[["sequential_vaccine_preference_pp", "sequential_npi_preference_pp"]].to_numpy()).max()
        scales[objective] = {"burden": max(1e-12, float(factor * rows.sequential_final.max())),
                             "improvement": max(1e-12, float(np.abs(improvement).max())),
                             "preference": max(5.0, float(5 * np.ceil(preference / 5)))}
    return scales


def render_combination(rows, key, limits, dpi):
    from . import plot_joint_vaccination_transition as plot

    profile, r0, objective = key
    grid = rows.sort_values(["budget_index", "total_index"])
    factor, unit = plot.UNITS[objective]
    def values(name):
        return grid[name].to_numpy(float).reshape(101, 101)
    specs = [
        (factor * values("sequential_final"), "Sequential eventual burden", unit, "magma", plot.Normalize(0, limits["burden"])),
        (factor * (values("source_sequential_final") - values("sequential_final")), "Improvement over original sequential", "Burden reduction (" + ("percentage points" if objective == "cumulative_infections" else "per 100,000") + ")", "BrBG", plot.TwoSlopeNorm(0, vmin=-limits["improvement"], vmax=limits["improvement"])),
        (100 * values("sequential_npi_total"), "Sequential NPI intensity", "Population-weighted intensity (%)", "viridis", plot.Normalize(0, 100)),
        (values("sequential_vaccine_preference_pp"), "Sequential vaccine allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])),
        (values("sequential_npi_preference_pp"), "Sequential NPI allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])),
        (100 * values("sequential_vaccine_used"), "Actual vaccine use", "Population-weighted coverage (%)", "cividis", plot.Normalize(0, 100)),
    ]
    figure, axes = plot.plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.18, top=0.86, wspace=0.45, hspace=0.43)
    for axis, spec in zip(axes.flat, specs, strict=True):
        plot.draw_panel(figure, axis, *spec, rows)
    figure.suptitle("Sequential: vaccination first, then transitional NPIs", fontsize=15, y=0.97)
    figure.text(0.5, 0.912, f"v2_restart · {profile} · $R_0={r0:g}$ · {objective.replace('_', ' ')} · 101 × 101 conditions", ha="center", fontsize=10)
    figure.text(0.5, 0.09, r"Dashed $B=V_{\min}$: source feasibility reference. Positive improvement means lower new burden.", ha="center", fontsize=8)
    figure.text(0.5, 0.055, "Unsmoothed policies; identical scales within each objective; negative improvements remain visible.", ha="center", fontsize=8)
    figure.text(0.5, 0.02, "Finite search with retained warnings; global optimality and minimum NPI use are not certified.", ha="center", fontsize=8, color="#666666")
    output = owned(DESTINATION / f"{profile}_{objective}_r0_{r0:g}.png", DESTINATION)
    try:
        with output.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plot.plt.close(figure)
    return output


def render(dpi=240):
    if dpi != 240:
        raise ValueError("restart figures use dpi=240 for 3024-by-1920 pixels")
    frame, validation = verify()
    receipt_path = owned(LOG / "plot_receipt.json", LOG)
    targets = [owned(DESTINATION / f"{p}_{o}_r0_{r:g}.png", DESTINATION) for p, r, o in COMBINATIONS]
    if any(path.exists() for path in [receipt_path, *targets]):
        raise FileExistsError("restart plotter preserves existing figures and receipt")
    scales = colour_scales(frame)
    owned(DESTINATION, ROOT / "figures/tmp").mkdir(parents=True, exist_ok=True)
    from . import plot_joint_vaccination_transition as plot

    plot.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
    artifacts = []
    for key, rows in frame.groupby(["profile", "r0", "objective"], sort=True):
        path = render_combination(rows, key, scales[key[2]], dpi)
        with plot.Image.open(path) as picture:
            pixels = list(picture.size)
        if pixels != [3024, 1920]:
            raise ValueError("unexpected image dimensions")
        artifacts.append({**record(path), "pixels": pixels})
        print(f"rendered {path.name}", flush=True)
    if verify_receipts() != validation:
        raise ValueError("source validation changed while plotting")
    receipt = {"status": "complete", "created_at_utc": datetime.now(timezone.utc).isoformat(),
               "version": "v2_restart", "validation": record(DATA / "validation.json"), "summary": validation["summary"],
               "manifest_sha256": validation["manifest_sha256"], "source_validation_status": validation["status"],
               "cell_count": len(frame), "figure_count": len(artifacts), "colour_scales": scales,
               "allocation_smoothing_applied": False, "secondary_selection_applied": False, "optimizer_invoked": False,
               "global_optimality_certified": False, "warning_occurrences": int(frame.warning_count.sum()), "artifacts": artifacts}
    owned(LOG, ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    with owned(receipt_path, LOG).open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    if args.check_only:
        frame, validation = verify()
        result = {"status": "valid", "source_validation_status": validation["status"], "cell_count": len(frame), "combination_count": 36, "summary": validation["summary"], "figures_created": 0}
    else:
        result = render(args.dpi)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
