"""Render six saved-result heatmaps each for v5_c, v7_c, v6_d and v6_y.

No time evolution, slices, epidemic integration or optimization is performed.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time

from analysis_pipeline.scripts import plot_screening_v6_cumulative_panels as panels_plot
from analysis_pipeline.scripts.screening_transition_objective_refinement import apply_refinement
from analysis_pipeline.scripts.screening_policy_dependency_refinement import apply_latest, companion, replace_vaccine_allocations
from experiments.screening_transition_examples.run import owned, record, write_json

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np


CASES = (("v5", "c", "cumulative_infections"), ("v7", "c", "cumulative_infections"), ("v6", "d", "deaths"), ("v6", "y", "yll"))
BURDEN_KEYS = ("first_final", "second_final_open", "vaccine_second_final", "buffer_third_final")


def _source_records(result_root: Path, config_path: Path) -> list[dict]:
    metadata = json.loads((result_root / "run_metadata.json").read_text(encoding="utf-8"))
    for stage in ("fixed", "continuation"):
        path = result_root / f"{stage}_validation.json"
        gate = json.loads(path.read_text(encoding="utf-8"))
        expected = metadata["validation_gates"][stage]
        if expected["path"] != path.name or record(path)["sha256"] != expected["sha256"]:
            raise ValueError(f"{stage} validation receipt does not match metadata")
        if gate["error_count"] != 0 or gate["status"] not in ("valid", "valid_with_warnings"):
            raise ValueError(f"{stage} scientific validation failed")
        if any(gate[key] != metadata[key] for key in ("study", "version", "config_sha256", "code_sha256")):
            raise ValueError(f"{stage} scientific identity does not match metadata")
    paths = [config_path, panels_plot.CONTACT_PATH]
    paths += [result_root / name for name in ("summary.csv.gz", "age_distributions.csv.gz", "run_metadata.json", "validation.json", "fixed_validation.json", "continuation_validation.json")]
    return [record(path) for path in paths]


def _render_case(version: str, suffix: str, objective: str, dpi: int, transition_only: bool = False) -> dict:
    started = time.perf_counter()
    result_root = panels_plot.ROOT / "outputs" / "first_opt_screening_dynamics" / version
    config_path = panels_plot.ROOT / "config" / "experiments" / f"first_opt_screening_dynamics_{version}.json"
    sources = _source_records(result_root, config_path)
    rows, metadata = panels_plot._checked_inputs(objective, apply_refinement=False, result_root=result_root, config_path=config_path)
    rows, refinement = apply_refinement(rows, f"{version}_{suffix}")
    latest = None
    case = f"{version}_{suffix}"
    if case in ("v5_c", "v6_d") and companion(case).is_dir():
        rows, latest = apply_latest(rows, case)
    panels = panels_plot._panels(rows, metadata, objective, result_root=result_root, config_path=config_path)
    if latest is not None:
        _, contacts, _, weights, age_labels = panels_plot._contact_intensity()
        allocations = panels_plot._vaccination_allocations(metadata, age_labels, objective, result_root=result_root)
        allocations = replace_vaccine_allocations(allocations, case)
        allocations.reshape(10201, 8)[rows.vaccination_status.eq("infeasible_with_configured_efficacy").to_numpy()] = np.nan
        panels["vaccine_targeting"] = panels_plot._targeting_excess(allocations, contacts, weights)
    if not np.allclose(panels["r0"], np.linspace(1, 11, 101), rtol=0, atol=1e-12) or not np.allclose(panels["total"], np.linspace(0, 1, 101), rtol=0, atol=1e-12):
        raise ValueError("saved coordinates differ from the displayed grid")
    for key, values in panels.items():
        if key not in ("r0", "total") and values.shape != (101, 101):
            raise ValueError(f"{key} is not a complete 101 by 101 panel")
        if key not in ("vaccine_second_final", "vaccine_total", "vaccine_targeting") and not np.isfinite(values).all():
            raise ValueError(f"{key} contains missing plotted values")
    if any(np.nanmin(panels[key]) < -1e-8 for key in BURDEN_KEYS):
        raise ValueError("negative epidemic burden")
    for key in ("vaccine_total", "buffer_total"):
        if np.nanmin(panels[key]) < -1e-8 or np.nanmax(panels[key]) > 100 + 1e-8:
            raise ValueError(f"{key} is outside its percentage scale")

    maximum = max(float(np.nanmax(panels[key])) for key in BURDEN_KEYS)
    burden_maximum = 100.0 if objective == "cumulative_infections" else float(MaxNLocator(nbins=7).tick_values(0, maximum)[-1])
    norms = {"burden": Normalize(0, burden_maximum), "resource": Normalize(0, 100), "targeting": Normalize(-15, 15)}
    burden_label = {"cumulative_infections": "Cumulative infections (% of population)", "deaths": "Deaths per 100,000 population", "yll": "YLL per 100,000 population"}[objective]
    outcome = {"cumulative_infections": "final size", "deaths": "deaths", "yll": "YLL"}[objective]
    token = "cumulative" if objective == "cumulative_infections" else objective
    output_root = owned(f"figures/plots/vaccination_and_transitional_npi_screening_{version}_{suffix}")
    figures = []
    for filename, specs in panels_plot._figure_specs(f"screening_{version}_{token}", outcome):
        if transition_only and not any(key.startswith("buffer_") for key, _, _ in specs):
            continue
        owned(output_root / filename)
        path = panels_plot._save(panels, filename, specs, norms, dpi, output_root=output_root, burden_label=burden_label, interior_contour_labels=True, label_regions=True)
        figures.append(record(path))
        print(path.relative_to(panels_plot.ROOT).as_posix(), flush=True)
    for source in sources:
        if record(source["path"]) != source:
            raise ValueError("a scientific input changed during rendering")
    validation = json.loads((result_root / "validation.json").read_text(encoding="utf-8"))
    return {
        "case": f"{version}_{suffix}", "objective": objective, "grid_cells": len(rows),
        "sources": sources, "scientific_code_sha256": metadata["code_sha256"],
        "source_validation": {key: validation[key] for key in ("status", "error_count", "warnings")},
        "source_layer": "validated base, matching transition companion and any validated policy/dependency companion",
        "policy_dependency_refinement": None if latest is None else {"metadata": record(companion(case) / "run_metadata.json"), "validation": record(companion(case) / "validation.json"), "patch_rows": latest["patch_rows"]},
        "transition_refinement": {"path": refinement["revision_path"], "summary_sha256": refinement["summary_sha256"], "patch_rows": refinement["patch_rows"], "quality_warning": refinement["quality_warning"], "validation": record(panels_plot.ROOT / refinement["revision_path"] / "validation.json"), "metadata": record(panels_plot.ROOT / refinement["revision_path"] / "run_metadata.json")},
        "burden_label": burden_label, "burden_scale": panels_plot.OBJECTIVES[objective]["scale"],
        "colorbar_limits": {key: [norm.vmin, norm.vmax] for key, norm in norms.items()},
        "panel_ranges": {key: {"minimum": float(np.nanmin(value)), "maximum": float(np.nanmax(value)), "masked_cells": int(np.isnan(value).sum())} for key, value in panels.items() if key not in ("r0", "total")},
        "vaccination_statuses": {str(key): int(value) for key, value in rows.vaccination_status.value_counts().items()},
        "figures": figures, "render_wall_seconds": time.perf_counter() - started,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    parser.add_argument("--transition-only", action="store_true", help="Update only the two transition images in each case folder.")
    parser.add_argument("--case", action="append", choices=("v5_c", "v7_c", "v6_d", "v6_y"), help="Restrict rendering to the selected case(s).")
    args = parser.parse_args(argv)
    if args.dpi < 72:
        raise ValueError("dpi must be at least 72")
    started_at = datetime.now(timezone.utc).isoformat()
    started = time.perf_counter()
    owner = owned("analysis_pipeline/logs/vaccination_transition_panels")
    receipt_path = owned(owner / f"render_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.json")
    existing = [record(path) for path in owned("figures/plots/vaccination_and_transitional_npi_screening_v6_c").glob("*.png")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.labelsize": 6})
    cases = [_render_case(version, suffix, objective, args.dpi, args.transition_only) for version, suffix, objective in CASES if args.case is None or f"{version}_{suffix}" in args.case]
    if any(record(item["path"]) != item for item in existing):
        raise ValueError("an existing v6_c figure changed")
    receipt = {
        "status": "complete", "started_at_utc": started_at, "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "wall_seconds": time.perf_counter() - started, "dpi": args.dpi,
        "transition_only": args.transition_only,
        "selected_cases": args.case,
        "renderers": [record(Path(__file__)), record(Path(panels_plot.__file__)), record(panels_plot.ROOT / "analysis_pipeline/scripts/screening_transition_objective_refinement.py")],
        "contact_preference": "100 * (sum(p*c*u)/sum(p*c) - sum(p*u))",
        "smoothing": False, "time_evolution": False, "slices": False,
        "optimization_or_epidemic_integration": False,
        "existing_v6_c_figures_unchanged": existing, "cases": cases,
    }
    write_json(receipt_path, receipt)
    print(f"Receipt: {receipt_path.relative_to(panels_plot.ROOT).as_posix()}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
