"""Render validated equal-setting closure results under figures/tmp."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

from analysis_pipeline.scripts import plot_closure_vaccination_transition_panels as fixed
from analysis_pipeline.scripts import plot_npi_off_screening_v6_c as comparison
from analysis_pipeline.scripts import plot_screening_v6_cumulative_panels as heatmaps
from analysis_pipeline.scripts.plot_free_intervention_final_states import _load_validated_summary as load_free_summary
from analysis_pipeline.scripts.plot_npi_off_closure import PREFERENCE_LABEL
from analysis_pipeline.scripts.plot_vaccination_transition_panels import BURDEN_KEYS
from experiments.screening_transition_examples.run import owned, record, write_json
from src.data_loaders import load_age_region_mixing_inputs

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np


FIGURE_ROOT = heatmaps.ROOT / "figures" / "tmp" / "closure_equal_settings"
LOG_ROOT = heatmaps.ROOT / "analysis_pipeline" / "logs" / "closure_equal_settings"
FIXED_ROOT = heatmaps.ROOT / "outputs" / "first_opt_dynamics" / "v2_equal_settings"
FREE_ROOT = heatmaps.ROOT / "outputs" / "second_wave_dynamics" / "v1_equal_settings"
CONFIG_ROOT = heatmaps.ROOT / "config" / "experiments"
FIXED_CONFIG = CONFIG_ROOT / "first_opt_dynamics_v2_equal_settings.json"
FREE_CONFIG = CONFIG_ROOT / "second_wave_dynamics_v1_equal_settings.json"
SETTINGS = fixed.SETTINGS
LABELS = tuple(setting.title() for setting in SETTINGS)
OBJECTIVES = tuple(objective for _, objective in fixed.CASES)
WEIGHTS = np.full(len(SETTINGS), 1 / len(SETTINGS))
RESOURCE_LABEL = "Contact reduction (%)"
LAYOUT = comparison.ComparisonLayout(
    allocation_labels=LABELS,
    allocation_xlabel=RESOURCE_LABEL,
    allocation_max=100,
    total_ylabel="Mean closure (%)",
    total_suffix="closure_total",
    total_upper=102,
    preference_ticks=(-15, -10, -5, 0, 5, 10, 15),
)


def _config(config_path: Path, metadata: dict) -> dict:
    if record(config_path)["sha256"] != metadata["config_sha256"]:
        raise ValueError(f"configuration for {metadata['version']} differs from its validation receipt")
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if tuple(config["study"]["objectives"]) != OBJECTIVES:
        raise ValueError("expected the cumulative-infection and death optimization grids")
    return config


def _fixed_figures(dpi: int, *, setting_preference_only: bool = False) -> tuple[list[Path], list[dict], dict]:
    data, metadata, mixing, sources = fixed._checked_inputs(result_root=FIXED_ROOT, config_path=FIXED_CONFIG, objectives=OBJECTIVES)
    config = _config(FIXED_CONFIG, metadata)
    if config["study"].get("closure_resource_basis") != "equal_settings" or metadata.get("closure_resource_basis") != "equal_settings":
        raise ValueError("fixed closure configuration and run must declare equal-setting resources")
    counts = len(OBJECTIVES) * heatmaps.CELL_COUNT
    for stage in ("fixed", "continuation"):
        gate = json.loads((FIXED_ROOT / f"{stage}_validation.json").read_text(encoding="utf-8"))
        if gate["validated_cell_count"] != counts or gate["expected_cell_count"] != counts:
            raise ValueError(f"{stage} gate does not cover the complete equal-setting grids")
    gate = json.loads((FIXED_ROOT / "validation.json").read_text(encoding="utf-8"))
    if gate["summary_rows"] != counts or gate["age_distribution_rows"] != counts * 5 * 8:
        raise ValueError("aggregate validation does not cover the complete equal-setting grids and age distributions")

    output = []
    for suffix, objective in fixed.CASES:
        rows = data.loc[data["objective"] == objective].sort_values(["total_index", "r0_index"])
        panels = fixed._panels(rows, metadata, mixing, objective, result_root=FIXED_ROOT, resource_weights=WEIGHTS)
        panels["buffer_targeting"] = panels.pop("buffer_setting_preference")
        prefix = "closure_deaths" if suffix == "d" else "closure_cumulative"
        figure_root = owned(FIGURE_ROOT / f"vaccination_and_transitional_npi_closure_{suffix}")
        threshold_colors = {"vaccine_total": ("#ffed66", "#f5f2e8"), "buffer_targeting": ("#005fa8", "#27323b")}
        for key, data_prefix in (("npi_targeting", "first_opt"), ("buffer_targeting", "buffer")):
            policies = rows[[f"{data_prefix}_closure_{setting}" for setting in SETTINGS]].to_numpy(dtype=float)
            saved_total = rows[f"{data_prefix}_contact_volume_closure_total"].to_numpy(dtype=float)
            if not np.allclose(policies @ panels["setting_weights"], saved_total, rtol=0, atol=1e-9):
                raise ValueError(f"{data_prefix} contact-volume total does not match its saved setting allocation")
            if not np.allclose(panels[key].ravel(), 100 * (saved_total - policies.mean(axis=1)), rtol=0, atol=1e-7):
                raise ValueError(f"{data_prefix} setting preference does not match the saved total and equal-setting mean")

        outcome = "deaths" if suffix == "d" else "final size"
        maximum = max(float(np.nanmax(panels[key])) for key in BURDEN_KEYS)
        burden_max = float(MaxNLocator(nbins=7).tick_values(0, maximum)[-1]) if suffix == "d" else 100.0
        norms = {"burden": Normalize(0, burden_max), "resource": Normalize(0, 100), "targeting": Normalize(-15, 15)}
        if any(np.max(np.abs(panels[key])) > norms["targeting"].vmax for key in ("npi_targeting", "buffer_targeting")):
            raise ValueError("fixed closure setting preference exceeds the shared color scale")
        if suffix == "d":
            threshold_colors.update({key: ("#55dfff", "#f5f2e8") for key in BURDEN_KEYS})

        setting_specs = {
            f"{prefix}_npi_on_contact_targeting.png": (f"{prefix}_npi_on_allocation.png", (("npi_targeting", "On-intervention allocation", "targeting"),)),
            f"{prefix}_buffer_and_targeting.png": (f"{prefix}_buffer_and_allocation.png", (
                ("buffer_total", "Transitional mean closure", "resource"), ("buffer_targeting", "Transitional-NPI allocation", "targeting"),
            )),
        }
        for filename, plots in heatmaps._figure_specs(prefix, outcome):
            setting_figure = filename in setting_specs
            if setting_preference_only and not setting_figure:
                continue
            filename, plots = setting_specs.get(filename, (filename, plots))
            owned(figure_root / filename)
            output.append(heatmaps._save(
                panels, filename, plots, norms, dpi, output_root=figure_root,
                burden_label=fixed.OBJECTIVES[objective]["colorbar"], interior_contour_labels=True,
                label_regions=True, intervention_label="Initial mean closure", threshold_colors=threshold_colors,
                targeting_label=PREFERENCE_LABEL if setting_figure else "Contact preference (pp)",
                colorbar_labels={"buffer_total": "Mean closure (%)"},
            ))
    return output, sources, gate


def _free_figures(dpi: int, *, setting_preference_only: bool = False) -> tuple[list[Path], list[dict], dict]:
    source_paths = [FREE_CONFIG, heatmaps.CONTACT_PATH]
    source_paths.extend(FREE_ROOT / name for name in ("summary.csv", "run_metadata.json", "validation.json"))
    sources = [record(path) for path in source_paths]
    data, summary_sha256, metadata = load_free_summary(FREE_ROOT, "second_wave_dynamics", FREE_ROOT.name, objectives=OBJECTIVES)
    config = _config(FREE_CONFIG, metadata)
    if config["study"].get("resource_basis") != "equal_settings":
        raise ValueError("free closure source does not declare equal-setting resources")
    contact_sha256 = comparison._checked_contact_hash(metadata)
    mixing = load_age_region_mixing_inputs(heatmaps.CONTACT_PATH, "840", contact_variant="reciprocal")
    volumes = mixing.contact_rates_by_setting[1:].sum(axis=-1) @ mixing.populations
    weights = volumes / volumes.sum()
    if not np.allclose(data[[f"resource_weight_{setting}" for setting in SETTINGS]], WEIGHTS, rtol=0, atol=1e-9):
        raise ValueError("free closure allocation weights disagree with equal-setting resources")
    if not np.allclose(data[[f"contact_weight_{setting}" for setting in SETTINGS]], weights, rtol=0, atol=1e-9):
        raise ValueError("free closure contact weights disagree with baseline contact volumes")
    gate = json.loads((FREE_ROOT / "validation.json").read_text(encoding="utf-8"))
    if gate["cell_count"] != len(OBJECTIVES) * heatmaps.GRID_SIZE or gate["expected_cell_count"] != gate["cell_count"]:
        raise ValueError("free closure validation does not cover both complete objective grids")

    output = []
    for suffix, objective in fixed.CASES:
        rows = data.loc[data["objective"] == objective].sort_values("r0_index")
        on, off, total = comparison._matched_allocations(rows, "closure", SETTINGS, WEIGHTS)
        for rates, policy in ((on, "matched_total_first_opt"), (off, "second_opt")):
            if not np.allclose(rates @ weights, rows[f"{policy}_contact_total"], rtol=0, atol=1e-9):
                raise ValueError(f"free closure {policy} contact total differs from its saved setting rates")
        preference_on, preference_off = (100 * (rates @ (weights - WEIGHTS)) for rates in (on, off))
        if any(np.max(np.abs(values)) > LAYOUT.preference_ticks[-1] for values in (preference_on, preference_off)):
            raise ValueError("free closure setting preference exceeds the shared axis range")
        figure_root = owned(FIGURE_ROOT / f"npi_off_closure_{suffix}")
        description = (
            f"{objective} objective. The three setting rates have equal weight in the closure total. "
            f"Validated {FREE_ROOT.name} summary SHA-256: {summary_sha256}; contact input SHA-256: {contact_sha256}"
        )
        if not setting_preference_only:
            output.extend(comparison._render_comparison(rows, total, None, None, (100 * on, 100 * off), objective=objective,
                                                       layout=LAYOUT, figure_root=figure_root, source=description, preference_source="", dpi=dpi))
        preference_source = f"Setting preference = 100 times the contact-weighted mean minus the equal-setting mean. R0=1 is omitted. {description}"
        with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 6.5, "axes.labelsize": 7, "legend.fontsize": 5.8}):
            output.append(comparison._contact_preference(
                rows["r0"].to_numpy(dtype=float), preference_on, preference_off, comparison.STRATEGY_MARKER_INDEX,
                LAYOUT.preference_ticks, owned(figure_root / f"{figure_root.name}_setting_allocations.png"), preference_source, dpi,
                ylabel=PREFERENCE_LABEL, legend_location="lower right",
            ))
    return output, sources, gate


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=("fixed", "free", "both"), default="both")
    parser.add_argument("--setting-preference-only", action="store_true", help="redraw only the six setting preference figures")
    parser.add_argument("--dpi", type=int, default=720)
    args = parser.parse_args(argv)
    if args.dpi < 72:
        parser.error("--dpi must be at least 72")

    started = datetime.now(timezone.utc)
    original_root = heatmaps.ROOT / "figures" / "plots"
    original_names = [f"vaccination_and_transitional_npi_closure_{suffix}" for suffix, _ in fixed.CASES]
    original_names += [f"npi_off_closure_{suffix}" for suffix, _ in fixed.CASES]
    original_figures = [record(path) for name in original_names for path in sorted((original_root / name).glob("*.png"))]
    if len(original_figures) != 20:
        raise ValueError("expected twenty curated closure figures to verify")

    families = (("fixed", _fixed_figures, 4 if args.setting_preference_only else 12),
                ("free", _free_figures, 2 if args.setting_preference_only else 8))
    results = {}
    for name, render, expected_figures in families:
        if args.family not in (name, "both"):
            continue
        with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 6, "axes.labelsize": 6}):
            paths, sources, validation = render(args.dpi, setting_preference_only=args.setting_preference_only)
        if len(set(paths)) != expected_figures:
            raise ValueError(f"{name} closure renderer did not create {expected_figures} distinct figures")
        if any(record(source["path"]) != source for source in sources):
            raise ValueError(f"a {name} scientific input changed during rendering")
        results[name] = {
            "sources": sources, "figures": [record(path) for path in paths],
            "validation": {key: validation[key] for key in ("status", "error_count", "warning_count")},
        }
        for path in paths:
            print(path.relative_to(heatmaps.ROOT).as_posix(), flush=True)

    if any(record(figure["path"]) != figure for figure in original_figures):
        raise ValueError("a curated closure figure changed during preview rendering")
    scope = f"preference_{args.family}" if args.setting_preference_only else args.family
    receipt = owned(LOG_ROOT / f"render_{scope}_{started:%Y%m%dT%H%M%S%fZ}.json")
    write_json(receipt, {
        "status": "complete", "started_at_utc": started.isoformat(), "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "dpi": args.dpi, "resource_basis": "equal-setting mean", "smoothing": False,
        "setting_preference": "100 * (contact-weighted closure total - equal-setting closure total)",
        "results": results, "unchanged_curated_figures": original_figures,
    })
    print(receipt.relative_to(heatmaps.ROOT).as_posix(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
