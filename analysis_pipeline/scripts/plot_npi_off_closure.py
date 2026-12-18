"""Draw outcome, resource and allocation comparisons for free closure."""

from __future__ import annotations

import argparse
from pathlib import Path

from analysis_pipeline.scripts.plot_free_intervention_final_states import CLOSURE_STUDY, _load_validated_summary
from analysis_pipeline.scripts import plot_npi_off_screening_v6_c_compact as compact
from analysis_pipeline.scripts.plot_npi_off_screening_v6_c import OBJECTIVE, _checked_contact_hash, _matched_allocations, _save
from analysis_pipeline.scripts.plot_screening_v6_cumulative_panels import CONTACT_PATH
import matplotlib.pyplot as plt
import numpy as np

from src.data_loaders import load_age_region_mixing_inputs


ROOT = Path(__file__).resolve().parents[2]
SETTINGS = ("school", "work", "other")
PREFERENCE_LABEL = "Setting preference (pp)"


def _stacked_allocations(r0: np.ndarray, on: np.ndarray, off: np.ndarray, weights: np.ndarray, output: Path, source: str, dpi: int) -> Path:
    # At R0=1 a nontrivial allocation is not identifiable.
    r0 = r0[1:]
    bar_width = 0.88 * np.min(np.diff(r0))
    colors = ("#5E4C8D", "#D98C6B", "#4F8C90")
    figure, axes = plt.subplots(1, 2, figsize=(6.4, 2.55), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.125, right=0.983, bottom=0.169, top=0.785, wspace=0.12)
    for axis, rates, title in zip(axes, (off, on), ("Post-withdrawal optimized", "On-intervention optimized"), strict=True):
        contributions = 100 * rates[1:] * weights
        bottom = np.zeros(len(r0))
        for setting, color, heights in zip(SETTINGS, colors, contributions.T, strict=True):
            axis.bar(r0, heights, bottom=bottom, width=bar_width, color=color, linewidth=0, snap=False, label=setting.title())
            bottom += heights
        axis.set_title(title, fontsize=10, pad=5)
        axis.set_xlim(r0[0] - bar_width, r0[-1] + bar_width)
        axis.set_xticks((1.1, 3, 5, 7, 9, 11), ("1.1", "3", "5", "7", "9", "11"))
        axis.set_ylim(0, 100)
        axis.set_yticks((0, 25, 50, 75, 100))
        axis.set_xlabel(r"$R_0$", fontsize=9.5, labelpad=2)
        axis.tick_params(labelsize=8.5, length=2.5, width=0.65, pad=2)
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#d0d0d0", linewidth=0.4, alpha=0.65)
        axis.set_axisbelow(True)

    axes[0].set_ylabel("Closure intensity\n(% of non-home contacts)", fontsize=9, labelpad=4)
    axes[1].tick_params(axis="y", left=False)
    handles, labels = axes[0].get_legend_handles_labels()
    center = (figure.subplotpars.left + figure.subplotpars.right) / 2
    figure.legend(handles, labels, ncol=len(SETTINGS), loc="upper center", bbox_to_anchor=(center, 0.99),
                  frameon=False, fontsize=9, handlelength=1.2, handletextpad=0.5)
    width, height = figure.get_size_inches()
    height_px = int(compact.FINAL_STATES_SIZE[1] * dpi)
    width_px = round(width * height_px / height)
    render_dpi = height_px / height
    # Agg truncates to integer pixels, so keep each dimension just above its target.
    figure.set_size_inches((width_px + 0.01) / render_dpi, (height_px + 0.01) / render_dpi)
    return _save(figure, output, source, dpi, render_dpi=render_dpi)


def render(dpi: int = compact.DEFAULT_DPI, *, objective: str = OBJECTIVE, setting_preference_only: bool = False, stacked_allocations: bool = False) -> list[Path]:
    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    if objective not in (OBJECTIVE, "deaths"):
        raise ValueError("objective must be cumulative_infections or deaths")
    _, study, version, result_root = CLOSURE_STUDY
    data, summary_sha256, metadata = _load_validated_summary(result_root, study, version)
    contact_sha256 = _checked_contact_hash(metadata)
    rows = data.loc[data["objective"] == objective].sort_values("r0_index")

    mixing = load_age_region_mixing_inputs(CONTACT_PATH, "840", contact_variant="reciprocal")
    if tuple(mixing.setting_names) != ("home", *SETTINGS) or len(mixing.age_labels) != 8:
        raise ValueError("expected the matching US eight-age contacts by setting")
    setting_contacts = mixing.contact_rates_by_setting.sum(axis=-1)
    contacts = setting_contacts.sum(axis=0)
    population = mixing.populations
    non_home_contacts = setting_contacts[1:]
    setting_volumes = non_home_contacts @ population
    weights = setting_volumes / setting_volumes.sum()
    recorded_weights = rows[[f"resource_weight_{setting}" for setting in SETTINGS]].to_numpy(dtype=float)
    if np.any(contacts <= 0) or not np.allclose(recorded_weights, weights, rtol=0, atol=1e-9):
        raise ValueError("saved closure resource weights disagree with contact-volume weights")

    on, off, total = _matched_allocations(rows, "closure", SETTINGS, weights)
    preference_on = 100 * (on @ weights - on.mean(axis=-1))
    preference_off = 100 * (off @ weights - off.mean(axis=-1))

    suffix = "d" if objective == "deaths" else "c"
    figure_root = ROOT / "figures" / "plots" / f"npi_off_closure_{suffix}"
    source = f"{objective} objective. Validated free-closure v1 summary SHA-256: {summary_sha256}; contact input SHA-256: {contact_sha256}"
    preference_source = (
        "Setting preference = 100 times the contact-volume-weighted mean minus the equal-setting mean "
        f"of the three school, work, and other closure rates. R0=1 is omitted. {source}"
    )
    total_source = f"Post-withdrawal optimized contact-weighted closure intensity; R0=1 is omitted. {source}"
    allocation_source = (
        "R0=4 and 8 closure allocations: each horizontal bar equals the closure rate multiplied by the setting's "
        f"share of non-home contacts, expressed in percent. {source}"
    )
    r0 = rows["r0"].to_numpy(dtype=float)
    prefix = figure_root.name
    with plt.rc_context():
        compact._style()
        if stacked_allocations:
            stacked_source = (
                "School, work, and other closure contributions as percentages of total baseline non-home contacts. "
                "The two strategies have the same contact-weighted total closure at each R0. R0=1 is omitted. "
                f"{source}"
            )
            return [_stacked_allocations(r0, on, off, weights, figure_root / f"{prefix}_stacked_allocations.png", stacked_source, dpi)]
        # High closure preference at low R0 reaches the legend in the screening layout.
        preference = compact._strategy_preference(r0, preference_on, preference_off, compact.STRATEGY_MARKER_INDEX,
                                                  figure_root / f"{prefix}_contact_preference.png", preference_source,
                                                  dpi, ylabel=PREFERENCE_LABEL, top=0.84)
        if setting_preference_only:
            return [preference]
        return [
            compact._final_states(rows, r0, compact.MARKER_INDEX, objective, figure_root / f"{prefix}_final_states.png", source, dpi),
            compact._intervention_total(r0, total, compact.STRATEGY_MARKER_INDEX, figure_root / f"{prefix}_closure_total.png",
                                        total_source, dpi, ylabel="Closure intensity\n(% of non-home contacts)", ticks=(0, 25, 50, 75, 100)),
            preference,
            compact._allocations(rows, weights, figure_root / f"{prefix}_r0_4_8_allocations.png", allocation_source, dpi,
                                 control="closure", groups=SETTINGS, labels=("School", "Work", "Other"),
                                 xlabel="Closure allocation (% of non-home contacts)", ticks=(0, 25, 50)),
        ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi", type=int, default=compact.DEFAULT_DPI)
    parser.add_argument("--objective", choices=(OBJECTIVE, "deaths"), default=OBJECTIVE)
    outputs = parser.add_mutually_exclusive_group()
    outputs.add_argument("--setting-preference-only", action="store_true", help="redraw only the setting preference comparison")
    outputs.add_argument("--stacked-allocations", action="store_true", help="draw only the stacked allocation comparison")
    args = parser.parse_args(argv)
    for path in render(args.dpi, objective=args.objective, setting_preference_only=args.setting_preference_only,
                       stacked_allocations=args.stacked_allocations):
        print(path.relative_to(ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
