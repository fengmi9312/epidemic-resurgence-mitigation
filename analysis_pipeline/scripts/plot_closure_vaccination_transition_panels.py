"""Render the saved fixed-total closure vaccination and transition heatmaps."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

from analysis_pipeline.scripts import plot_screening_v6_cumulative_panels as layout
from analysis_pipeline.scripts.plot_first_opt_dynamics_heatmaps import OBJECTIVES, STUDIES, _first_opt_required_columns, _load_validated_summary
from analysis_pipeline.scripts.plot_vaccination_transition_panels import BURDEN_KEYS, _source_records
from experiments.screening_transition_examples.run import owned, record, write_json
from src.data_loaders import load_age_region_mixing_inputs
from src.models import CLOSURE_SETTINGS

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np


CLOSURE = STUDIES["closure"]
RESULT_ROOT = CLOSURE.first_opt_root
CONFIG_PATH = layout.ROOT / "config/experiments/first_opt_dynamics_v2.json"
CASES = (("c", "cumulative_infections"), ("d", "deaths"))
SETTINGS = CLOSURE_SETTINGS[1:]


def _checked_inputs(*, result_root: Path = RESULT_ROOT, config_path: Path = CONFIG_PATH, objectives: tuple[str, ...] = tuple(OBJECTIVES)):
    sources = _source_records(result_root, config_path)
    required = _first_opt_required_columns(CLOSURE) | {
        "r0_index", "total_index", "achieved_r0", "first_opt_closure_total",
        "vaccination_rt_before", "buffer_rt_before",
    }
    required.update(f"{prefix}_{setting}" for prefix in ("resource_weight", "first_opt_closure", "buffer_closure") for setting in SETTINGS)
    study_name = f"{result_root.parent.name}/{result_root.name}"
    data, metadata, _ = _load_validated_summary(result_root, study_name, required, CLOSURE.total_column, objectives=objectives)
    if record(config_path)["sha256"] != metadata["config_sha256"]:
        raise ValueError("closure configuration does not match the validated result")
    config = json.loads(config_path.read_text(encoding="utf-8"))
    contact = record(layout.CONTACT_PATH)
    expected_contact = next(item for item in metadata["inputs"] if item["name"] == "mixing_dataset")
    if any(contact[key] != expected_contact[key] for key in contact):
        raise ValueError("contact input does not match the validated closure run")
    if metadata["region_code"] != "840" or config["study"]["contact_variant"] != "reciprocal":
        raise ValueError("expected the United States reciprocal contact input")
    mixing = load_age_region_mixing_inputs(layout.CONTACT_PATH, "840", contact_variant="reciprocal")
    if tuple(mixing.setting_names) != CLOSURE_SETTINGS or len(mixing.age_labels) != 8:
        raise ValueError("expected home, school, work and other contacts for eight age groups")
    return data, metadata, mixing, sources


def _panels(rows, metadata, mixing, objective: str, *, result_root: Path = RESULT_ROOT, resource_weights: np.ndarray | None = None) -> dict[str, np.ndarray]:
    grid = layout._grid
    r0 = grid(rows, "r0")
    total = grid(rows, CLOSURE.total_column)
    indices = np.arange(layout.GRID_SIZE)
    if not (
        np.array_equal(grid(rows, "r0_index"), np.broadcast_to(indices, r0.shape))
        and np.array_equal(grid(rows, "total_index"), np.broadcast_to(indices[:, None], r0.shape))
        and np.allclose(r0, np.linspace(1, 11, layout.GRID_SIZE), rtol=0, atol=1e-12)
        and np.allclose(total, np.linspace(0, 1, layout.GRID_SIZE)[:, None], rtol=0, atol=1e-12)
    ):
        raise ValueError("closure rows do not cover the expected ordered R0 and intensity grid")

    population = mixing.populations
    by_setting = mixing.contact_rates_by_setting
    open_contacts = by_setting.sum(axis=0)
    age_contacts = open_contacts.sum(axis=1)
    nonhome_contacts = by_setting[1:].sum(axis=-1)
    volumes = nonhome_contacts @ population
    weights = volumes / volumes.sum()
    initial = rows[[f"first_opt_closure_{setting}" for setting in SETTINGS]].to_numpy(dtype=float)
    transition = rows[[f"buffer_closure_{setting}" for setting in SETTINGS]].to_numpy(dtype=float)
    saved_weights = rows[[f"resource_weight_{setting}" for setting in SETTINGS]].to_numpy(dtype=float)
    budget_weights = weights if resource_weights is None else resource_weights
    if not np.allclose(saved_weights, budget_weights, rtol=0, atol=1e-9):
        raise ValueError("closure resource weights disagree with the stated budget")
    for policies, field in ((initial, "first_opt_closure_total"), (transition, "buffer_closure_total")):
        if np.any((policies < 0) | (policies > 1)) or not np.allclose(policies @ budget_weights, rows[field], rtol=0, atol=1e-9):
            raise ValueError(f"{field} disagrees with its saved setting allocation")
    if not np.allclose(grid(rows, "first_opt_closure_total"), total, rtol=0, atol=1e-8):
        raise ValueError("initial closure does not meet the fixed-total grid")

    # Closure only scales setting contacts. Common transmission and infectiousness
    # factors cancel in the spectral-radius ratio to the saved open calibration.
    open_radius = np.max(np.abs(np.linalg.eigvals(open_contacts)))
    closed_contacts = by_setting[0] + np.einsum("ns,sij->nij", 1 - initial, by_setting[1:])
    closed_radius = np.max(np.abs(np.linalg.eigvals(closed_contacts)), axis=1).reshape(r0.shape)
    open_r0 = grid(rows, "achieved_r0")
    onset_r0 = open_r0 * closed_radius / open_radius
    post = grid(rows, "vaccination_rt_before")
    if not np.allclose(open_r0, r0, rtol=0, atol=1e-9) or np.any(onset_r0 > open_r0 + 1e-9):
        raise ValueError("closure onset reproduction number disagrees with open calibration")
    if not np.allclose(post, grid(rows, "buffer_rt_before"), rtol=0, atol=1e-9):
        raise ValueError("vaccination and transition disagree on reopening reproduction number")

    vaccine = layout._vaccination_allocations(metadata, mixing.age_labels, objective, result_root=result_root)
    vaccine_total = grid(rows, "vaccination_total_coverage_equivalent")
    if not np.allclose(vaccine @ population, vaccine_total, rtol=0, atol=1e-9):
        raise ValueError("age-specific vaccine coverage does not match the saved total")
    status = rows["vaccination_status"]
    if not status.isin(("already_below_target", "validated_minimum", "infeasible_with_configured_efficacy")).all():
        raise ValueError("unknown vaccination status")
    infeasible = status.eq("infeasible_with_configured_efficacy").to_numpy().reshape(r0.shape)
    scale = OBJECTIVES[objective]["scale"]
    # Each setting has equal weight in the reference mean.
    preference_weights = weights - 1 / len(SETTINGS)
    return {
        "r0": r0[0],
        "total": total[:, 0],
        "onset_r0": onset_r0,
        "rt": post,
        "first_final": grid(rows, f"first_opt_first_{objective}_normalized", scale),
        "second_final_open": grid(rows, f"first_opt_second_{objective}_normalized", scale),
        "setting_weights": weights,
        "npi_targeting": (100 * (initial @ preference_weights)).reshape(r0.shape),
        "vaccine_second_final": np.where(infeasible, np.nan, grid(rows, f"vaccination_second_{objective}_normalized", scale)),
        "vaccine_total": np.where(infeasible, np.nan, 100 * vaccine_total),
        "vaccine_targeting": np.where(infeasible, np.nan, layout._targeting_excess(vaccine, age_contacts, population)),
        "buffer_third_final": grid(rows, f"buffer_third_{objective}_normalized", scale),
        "buffer_total": grid(rows, "buffer_closure_total", 100),
        "buffer_setting_preference": (100 * (transition @ preference_weights)).reshape(r0.shape),
        # The separate refinement preview retains its historical targeting panel.
        "buffer_targeting": layout._targeting_excess((transition @ nonhome_contacts) / age_contacts, age_contacts, population).reshape(r0.shape),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=720)
    parser.add_argument("--setting-preference-only", action="store_true", help="redraw the initial and transitional closure allocation figures")
    args = parser.parse_args(argv)
    if args.dpi < 72:
        parser.error("--dpi must be at least 72")

    started = datetime.now(timezone.utc)
    data, metadata, mixing, sources = _checked_inputs()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.labelsize": 6})
    cases = []
    for suffix, objective in CASES:
        rows = data.loc[data["objective"] == objective].sort_values(["total_index", "r0_index"])
        panels = _panels(rows, metadata, mixing, objective)
        panels["buffer_targeting"] = panels.pop("buffer_setting_preference")
        is_deaths = objective == "deaths"
        maximum = max(float(np.nanmax(panels[key])) for key in BURDEN_KEYS)
        burden_maximum = float(MaxNLocator(nbins=7).tick_values(0, maximum)[-1]) if is_deaths else 100.0
        norms = {"burden": Normalize(0, burden_maximum), "resource": Normalize(0, 100), "targeting": Normalize(-15, 15)}
        setting_keys = ("npi_targeting", "buffer_targeting")
        if any(np.max(np.abs(panels[key])) > norms["targeting"].vmax for key in setting_keys):
            raise ValueError("closure setting preference exceeds the shared color scale")
        threshold_colors = {"buffer_targeting": ("#005fa8", "#27323a")}
        if is_deaths:
            threshold_colors.update({key: ("#55dfff", "#f5f2e8") for key in BURDEN_KEYS})
        outcome = "deaths" if is_deaths else "final size"
        output_root = owned(f"figures/plots/vaccination_and_transitional_npi_closure_{suffix}")
        figures = []
        titles = {"npi_targeting": "On-intervention closure allocation", "buffer_total": "Transitional closure intensity",
                  "buffer_targeting": "Transitional closure allocation"}
        for filename, specs in layout._figure_specs("closure_deaths" if is_deaths else "closure_cumulative", outcome):
            setting_figure = any(key in setting_keys for key, _, _ in specs)
            if args.setting_preference_only and not setting_figure:
                continue
            owned(output_root / filename)
            specs = tuple((key, titles.get(key, title), kind) for key, title, kind in specs)
            path = layout._save(
                panels, filename, specs, norms, args.dpi, output_root=output_root,
                burden_label=OBJECTIVES[objective]["colorbar"], interior_contour_labels=True,
                label_regions=True, intervention_label="Closure", threshold_colors=threshold_colors,
                targeting_label="Setting preference (pp)" if setting_figure else "Contact preference (pp)",
            )
            figures.append(record(path))
            print(path.relative_to(layout.ROOT).as_posix(), flush=True)
        cases.append({
            "objective": objective, "grid_cells": len(rows),
            "buffer_selection_disagreement_cells": int(rows["buffer_selection_agreement"].eq(False).sum()),
            "vaccination_statuses": {str(key): int(value) for key, value in rows["vaccination_status"].value_counts().items()},
            "colorbar_limits": {key: [norm.vmin, norm.vmax] for key, norm in norms.items()},
            "setting_weights": dict(zip(SETTINGS, panels["setting_weights"].tolist(), strict=True)),
            "figures": figures,
        })

    if any(record(source["path"]) != source for source in sources):
        raise ValueError("a scientific input changed during rendering")
    validation = json.loads((RESULT_ROOT / "validation.json").read_text(encoding="utf-8"))
    receipt = owned(f"analysis_pipeline/logs/vaccination_transition_panels/closure_render_{started:%Y%m%dT%H%M%S%fZ}.json")
    write_json(receipt, {
        "status": "complete", "started_at_utc": started.isoformat(), "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "dpi": args.dpi, "sources": sources, "scientific_code_sha256": metadata["code_sha256"],
        "source_validation": {key: validation[key] for key in ("status", "error_count", "warnings")},
        "closure_total": "contact-volume-weighted mean across school, work and other",
        "setting_preference_only": args.setting_preference_only,
        "closure_setting_preference": "100 * (non-home contact-volume-weighted closure mean - equal-setting closure mean)",
        "onset_r0": "saved open R0 times the closure-to-open contact spectral-radius ratio",
        "smoothing": False, "optimization_or_epidemic_integration": False,
        "renderers": [record(Path(__file__)), record(Path(layout.__file__))], "cases": cases,
    })
    print(receipt.relative_to(layout.ROOT).as_posix(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
