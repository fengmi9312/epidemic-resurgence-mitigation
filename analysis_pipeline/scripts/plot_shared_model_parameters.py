"""Render the shared manuscript model-input figures and parameter table."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os

from experiments.screening_transition_examples.run import owned, record, write_json

OUTPUT = owned("figures/plots/shared_model_parameters")
LOGS = owned("analysis_pipeline/logs/shared_model_parameters")
os.environ["MPLCONFIGDIR"] = str(owned(LOGS / "matplotlib"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.patches import FancyArrowPatch
from matplotlib.transforms import Bbox
import numpy as np

from experiments.first_opt_screening_dynamics.configuration import load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_profiles import SCREENING_PROFILES
from src.age_region_closure.calculations import nonhome_closure_resource_weights
from src.epidemiology import generation_interval_pmf_from_survival, weibull_survival


PROFILES = ("v5", "v6", "v7")
SCREENING_CONFIGS = {
    version: owned(f"config/experiments/first_opt_screening_dynamics_{version}.json")
    for version in PROFILES
}
CLOSURE_CONFIG = owned("config/experiments/first_opt_dynamics_v2.json")
SETTING_COLORS = ("#427482", "#5e8f77", "#c89251", "#786b9c")
PROFILE_LABELS = {
    "v5": "Higher effectiveness",
    "v6": "Reference",
    "v7": "Lower effectiveness",
}
PROFILE_STYLES = {
    "v5": ("#bb6448", "--", 1.9),
    "v6": ("#186582", "-", 2.6),
    "v7": ("#7b679b", "-.", 1.9),
}
DPI = 300


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def save_plot(figure, name, title, *, bbox_inches=None):
    path = owned(OUTPUT / f"{name}.png")
    figure.savefig(path, dpi=DPI, bbox_inches=bbox_inches, metadata={"Title": title})
    plt.close(figure)
    return path


def age_ticks(axis, positions, labels):
    axis.set_xticks(positions, [label.replace("-", "–") for label in labels], rotation=42, ha="right")
    axis.tick_params(axis="x", labelsize=9)


def contact_heatmap(axis, values, ages, norm):
    image = axis.imshow(values, origin="lower", cmap="viridis", norm=norm, interpolation="none")
    positions = np.arange(len(ages))
    age_ticks(axis, positions, ages)
    axis.set_yticks(positions, [label.replace("-", "–") for label in ages])
    axis.tick_params(axis="both", length=0, labelsize=9)
    return image


def clean_axes(axis):
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#e2e8eb", linewidth=0.65)


def population_and_contacts(context):
    mixing = context.mixing
    ages = mixing.age_labels
    positions = np.arange(len(ages))
    figure = plt.figure(figsize=(12.6, 7.85))
    age_xlabel = "Age group (years)"
    overview = figure.add_gridspec(1, 7, left=.058, right=.9834, bottom=.635, top=.946, width_ratios=(1, .47, 1, .55, 1, .420, 1), wspace=0)
    overview_axes = [figure.add_subplot(overview[column]) for column in (0, 2, 4, 6)]
    pop_ax, ifr_ax, matrix_ax, daily_ax = overview_axes
    for axis in overview_axes:
        axis.set_box_aspect(1)
        axis.set_xlabel(age_xlabel)
        axis.xaxis.set_label_coords(.5, -.253)

    pop_ax.bar(positions, 100 * mixing.populations, color="#377b8d", width=.76)
    pop_ax.set(title="Age distribution", ylabel="Population share (%)", ylim=(0, 16))
    pop_ax.set_yticks([0, 5, 10, 15])
    age_ticks(pop_ax, positions, ages)
    clean_axes(pop_ax)
    age_transform = pop_ax.get_xaxis_transform()
    for index, label in enumerate(context.screening_group_labels):
        group = positions[context.model_age_to_screening_group == index]
        left, right = group[0] - .33, group[-1] + .33
        pop_ax.plot([left, left, right, right], [-.34, -.365, -.365, -.34], transform=age_transform, clip_on=False, color="#67777f", lw=.85)
        pop_ax.text(group.mean(), -.395, label.replace("-", "–"), transform=age_transform, ha="center", va="top", fontsize=9)
    pop_ax.text(.5, -.476, "Screening age bands", transform=pop_ax.transAxes, ha="center", va="top", fontsize=9.5)

    baseline_contacts = mixing.contact_rates_by_setting.sum(axis=0)
    np.testing.assert_allclose(baseline_contacts, mixing.total_contact_rates)
    tick_step = 3
    upper_limit = tick_step * int(np.ceil(baseline_contacts.max() / tick_step))
    contact_norm = Normalize(vmin=0, vmax=upper_limit)
    baseline_image = contact_heatmap(matrix_ax, baseline_contacts, ages, contact_norm)
    matrix_ax.set(title="Baseline total contact matrix", ylabel="Participant age (years)")

    stack = np.zeros_like(positions, dtype=float)
    for setting, color, daily_contacts in zip(mixing.setting_names, SETTING_COLORS, mixing.contact_rates_by_setting.sum(axis=2), strict=True):
        daily_ax.bar(positions, daily_contacts, bottom=stack, width=.76, label=setting.title(), color=color)
        stack += daily_contacts
    np.testing.assert_allclose(stack, mixing.total_contact_rates.sum(axis=1))
    daily_ax.set(title="Daily contacts by age", ylabel="Contacts per person per day")
    daily_ax.set_yticks([0, 5, 10, 15, 20])
    daily_ax.tick_params(axis="y", pad=2)
    daily_ax.yaxis.labelpad = 2
    age_ticks(daily_ax, positions, ages)
    daily_ax.legend(ncols=4, bbox_to_anchor=(.5, -.32), loc="upper center", frameon=False, fontsize=8.5, handlelength=.9, handletextpad=.55, columnspacing=.6)
    clean_axes(daily_ax)
    fatality_risk(ifr_ax, context)

    settings = figure.add_gridspec(1, 4, left=.058, right=.918, bottom=.108, top=.422, wspace=.23)
    setting_axes = [figure.add_subplot(cell) for cell in settings]
    for index, (axis, name, contacts) in enumerate(zip(setting_axes, mixing.setting_names, mixing.contact_rates_by_setting, strict=True)):
        contact_heatmap(axis, contacts, ages, contact_norm)
        axis.set_title(name.title(), loc="center")
        if index == 0:
            axis.set_ylabel("Participant age (years)")
        else:
            axis.tick_params(labelleft=False)
    for left_ax, right_ax in zip(setting_axes[:-1], setting_axes[1:], strict=True):
        left, right = left_ax.get_position(), right_ax.get_position()
        figure.text((left.x1 + right.x0) / 2, (left.y0 + left.y1) / 2, "+", ha="center", va="center", fontsize=19, color="#485961")
    for heatmap_ax, colorbar_pad in ((matrix_ax, .005), (setting_axes[-1], .010)):
        bounds = heatmap_ax.get_position()
        color_axis = figure.add_axes([bounds.x1 + colorbar_pad, bounds.y0, .010, bounds.height])
        colorbar = figure.colorbar(baseline_image, cax=color_axis, ticks=range(0, upper_limit + 1, tick_step))
        if heatmap_ax is setting_axes[-1]:
            colorbar.set_label("Contacts per person per day", fontsize=9.5)
        color_axis.tick_params(labelsize=9, pad=2, length=3)
    figure.text(.489, .040, age_xlabel, ha="center")

    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    figure_height = figure.bbox.height
    upper_edge = min(axis.get_tightbbox(renderer).y0 for axis in overview_axes) / figure_height
    lower_edge = max(axis.get_tightbbox(renderer).y1 for axis in setting_axes) / figure_height
    row_gap = upper_edge - lower_edge
    bracket_y = lower_edge + .65 * row_gap
    centers = [axis.get_position().x0 + axis.get_position().width / 2 for axis in setting_axes]
    cap_y = lower_edge + .14 * row_gap
    inner_y = lower_edge + .38 * row_gap
    bracket = [[(centers[0], cap_y), (centers[0], bracket_y), (centers[-1], bracket_y), (centers[-1], cap_y)]]
    bracket.extend([(center, bracket_y), (center, inner_y)] for center in centers[1:-1])
    figure.add_artist(LineCollection(bracket, colors="#485961", linewidths=1.35, transform=figure.transFigure))
    matrix_bounds = matrix_ax.get_position()
    target_x = matrix_bounds.x0 + matrix_bounds.width / 2
    label_bottom = matrix_ax.xaxis.label.get_window_extent(renderer).y0
    target_y = (label_bottom - 3 * figure.dpi / 72) / figure_height
    arrow = FancyArrowPatch((target_x, bracket_y), (target_x, target_y), arrowstyle="-|>", mutation_scale=12, shrinkA=0, shrinkB=0, linewidth=1.25, color="#485961", transform=figure.transFigure)
    figure.add_artist(arrow)
    content = figure.get_tightbbox(renderer).padded(.05)
    vertical_trim = Bbox.from_extents(0, content.y0, figure.get_figwidth(), content.y1)
    return save_plot(figure, "population_and_contacts", "Age distribution, reciprocal contacts and infection fatality risk", bbox_inches=vertical_trim)


def infection_timing(configs, contexts):
    model_settings = configs["v6"].model
    dt = model_settings.time_step_days
    time = np.arange(model_settings.survival_steps) * dt
    survival = weibull_survival(model_settings.weibull_shape, model_settings.weibull_scale_days, n_steps=time.size, step_size=dt)
    pmf = generation_interval_pmf_from_survival(survival, survival, atol=0.0)[:, 0]
    np.testing.assert_allclose(pmf.sum(), 1., atol=1e-14)
    np.testing.assert_allclose(pmf, contexts["v6"].model.infectiousness_kernel[:, 0] / contexts["v6"].model.infectiousness_kernel[:, 0].sum())
    figure, ((survival_ax, generation_ax), (screening_ax, reduction_ax)) = plt.subplots(2, 2, figsize=(10.5, 7.2), layout="constrained")
    figure.get_layout_engine().set(w_pad=.075, h_pad=.07, hspace=.09, wspace=.11)
    survival_ax.plot(time, 100 * survival, color="#795588", lw=2.25)
    survival_ax.set(title="Baseline survival function", xlabel="Elapsed time (days)", ylabel="Survival probability (%)", xlim=(0, 15), ylim=(0, 104))
    generation_ax.plot((np.arange(pmf.size) + .5) * dt, pmf / dt, color="#3a8672", lw=2.25)
    generation_ax.set(title="Baseline generation interval", xlabel="Generation interval (days)", ylabel=r"Probability density (day$^{-1}$)", xlim=(0, 15), ylim=(0, None))
    generation_ax.set_yticks([0, .05, .1, .15, .2])

    intensities = np.linspace(0.0, 1.0, 101)
    measured = {}
    for version in PROFILES:
        model = contexts[version].model
        color, style, width = PROFILE_STYLES[version]
        expected = SCREENING_PROFILES[version].effective_infectiousness_reduction_percent
        label = f"{PROFILE_LABELS[version]} ({expected}%)"
        unit_survival = model.screening_unit_survival[:time.size, 0]
        screening_ax.plot(time, 100 * unit_survival, color=color, ls=style, lw=width, label=label)
        baseline = model.effective_infectiousness[0]
        reduced = np.array([model.effective_infectiousness_for_screening(np.full(4, u))[0] for u in intensities])
        response = 100 * (1 - reduced / baseline)
        np.testing.assert_allclose(response[[0, -1]], [0, expected], atol=1e-8)
        if np.any(np.diff(response) < 0):
            raise ValueError(f"{version} screening response decreases")
        reduction_ax.plot(100 * intensities, response, color=color, ls=style, lw=width, label=label)
        reduction_ax.scatter([100], [response[-1]], s=27, color=color, zorder=3)
        measured[version] = {"uniform_50_percent_reduction": response[50], "uniform_100_percent_reduction": response[-1]}
    screening_ax.set(title="Full-intensity screening", xlabel="Time since infection (days)", ylabel="Undetected and unisolated (%)", xlim=(0, 10), ylim=(0, 104))
    screening_ax.legend(loc="upper right", frameon=False, handlelength=2.9, title="Effective infectiousness reduction", title_fontsize=9.5, alignment="left")
    reduction_ax.set(title="Reduction in effective infectiousness", xlabel="Uniform screening intensity (%)", ylabel="Reduction from no screening (%)", xlim=(0, 103), ylim=(0, 104))
    reduction_ax.legend(loc="lower right", frameon=False, handlelength=2.9, title="At full screening intensity", title_fontsize=9.5, alignment="left")
    reduction_ax.set_xticks([0, 25, 50, 75, 100])
    for axis in (survival_ax, screening_ax, reduction_ax):
        axis.set_yticks([0, 25, 50, 75, 100])
    for axis in figure.axes:
        clean_axes(axis)
    figure.canvas.draw()
    return save_plot(figure, "infection_timing_and_screening", "Infection timing and calibrated screening profiles"), measured


def fatality_risk(axis, context):
    positions = np.arange(context.ifr.size)
    ifr = 100 * context.ifr
    axis.scatter(positions, ifr, s=36, color="#377b8d", edgecolor="white", linewidth=.65, zorder=3)
    edge_alignment = {positions[0]: "left", positions[-1]: "right"}
    for x, risk in zip(positions, ifr, strict=True):
        axis.annotate(f"{risk:.3g}%", (x, risk), xytext=(0, 6), ha=edge_alignment.get(x, "center"), textcoords="offset points", fontsize=8)
    axis.set(title="Infection fatality risk", ylabel="Infection fatality risk (%)", yscale="log", xlim=(-.6, len(positions) - .4), ylim=(.0008, 25))
    age_ticks(axis, positions, context.mixing.age_labels)
    axis.set_yticks([.001, .01, .1, 1, 10], ["0.001", "0.01", "0.1", "1", "10"])
    axis.tick_params(axis="y", labelsize=9, pad=2)
    axis.yaxis.labelpad = 2
    clean_axes(axis)


def parameter_table(configs, closure, context, weights, population_year):
    config = configs["v6"]
    model, vaccine = config.model, config.vaccination
    closure_grid = closure["study"]["closure_total"]
    closure_end = closure_grid["start"] + (closure_grid["count"] - 1) * closure_grid["step"]
    r0_step = config.r0_values[1] - config.r0_values[0]
    screening_step = config.screening_totals[1] - config.screening_totals[0]
    clocks_end = (model.survival_steps - 1) * model.time_step_days
    ages = ", ".join(age.replace("-", "–") for age in context.mixing.age_labels)
    bands = ", ".join(age.replace("-", "–") for age in config.screening.group_labels)
    rows = [
        ("Population and mixing", f"United States ({config.region_code}), {population_year}", "WPP 2019 population and Prem et al. (2017) contacts with population-weighted reciprocity."),
        ("Model age groups (years)", ages, "Population, contacts and age-specific infection fatality risk."),
        ("Baseline infection and removal clocks", f"Weibull shape {model.weibull_shape:g}, scale {model.weibull_scale_days:g} days", "Both clocks use the same generation-time calibration from Ferretti et al. (2020)."),
        ("Time grid for survival inputs", f"{model.time_step_days:g} days, 0–{clocks_end:g} days, {model.survival_steps:,} samples", "The model appends a terminal zero to the baseline survival input."),
        ("Initial infected fraction", f"{model.initial_infection:.1%}", "Standard fixed-intensity runs. Named scenarios can specify their own initial states."),
        ("Later-wave final states", "Infinitesimal reintroduction", "Major-outbreak final state conditional on reintroduction after a terminal phase."),
        ("Baseline $R_0$ grid", f"{config.r0_values[0]:g}–{config.r0_values[-1]:g}, step {r0_step:.1f}", "Fixed-intensity parameter sweeps."),
        ("Screening age bands (years)", bands, "One normalized screening intensity in [0, 1] per band."),
        ("Overall screening intensity grid", f"{config.screening_totals[0]:.0%}–{config.screening_totals[-1]:.0%}, step {100 * screening_step:g} pp", "Population-weighted mean of the age-specific intensities."),
    ]
    for version in ("v6", "v5", "v7"):
        screening = configs[version].screening
        reduction = SCREENING_PROFILES[version].effective_infectiousness_reduction_percent
        rows.append((f"{PROFILE_LABELS[version]} screening profile ({version})", f"Weibull shape {screening.weibull_shape:g}, scale {screening.weibull_scale_days:.6f} days", f"Full intensity reduces effective infectiousness by {reduction}%."))
    setting_weights = ", ".join(f"{name} {weight:.2%}" for name, weight in zip(context.mixing.setting_names[1:], weights, strict=True))
    rows += [
        ("Age-specific IFR", "Levin et al. (2020) age curve", "Aggregated into the model age groups using US population weights. See Fig. S1."),
        ("Baseline non-home contact shares", setting_weights, "Weights for computing overall closure intensity. Home contacts remain open."),
        ("Overall closure intensity grid", f"{closure_grid['start']:.0%}–{closure_end:.0%}, step {100 * closure_grid['step']:g} pp", "Contact-volume-weighted mean of setting-specific contact reductions."),
        ("Vaccine efficacy", f"{vaccine.efficacy:.0%}", "Fraction effectively protected among vaccinated susceptible individuals."),
        ("Minimum-vaccination threshold", f"$R_{{\\mathrm{{eff}}}}^{{\\mathrm{{post}}}} \\leq {vaccine.rt_target:g}$", "Reproduction-number target immediately after vaccination and withdrawal."),
    ]
    lines = ["# Shared model parameters", "", "| Parameter | Value | Scope or definition |", "|---|---|---|"]
    lines += [f"| {name} | {value} | {description} |" for name, value, description in rows]
    lines += [
        "", "## Figure sources", "",
        "- **S1** — The baseline total contact matrix is the elementwise sum of the Home, School, Work and Other matrices. Each entry is the mean daily contact rate from the participant age in the row to the contacted age in the column. The stacked bars sum each setting matrix across contacted ages and show how the settings contribute to each participant age group's daily contacts. [Reciprocal US contacts and population](../../../data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/complete.metadata.json)",
        "- **S2** — [v6](../../../config/experiments/first_opt_screening_dynamics_v6.json), [v5](../../../config/experiments/first_opt_screening_dynamics_v5.json), and [v7](../../../config/experiments/first_opt_screening_dynamics_v7.json). The generation-interval density uses the normalized model kernel. Screening reduction is evaluated with the same intensity in every band.",
        "- **S1 IFR** — The underlying IFR curve is a cross-population metaregression. [Configured age-specific risk input](../../../" + config.input_paths["risk_weights"].relative_to(config.config_path.parents[2]).as_posix() + ")",
        "- **Closure and vaccination** — [Contact-weighted closure configuration](../../../config/experiments/first_opt_dynamics_v2.json) and the vaccination settings in the screening configurations above.",
        "",
    ]
    path = owned(OUTPUT / "table_s1_shared_model_parameters.md")
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def main():
    started = datetime.now(timezone.utc)
    configs = {version: load_settings(path) for version, path in SCREENING_CONFIGS.items()}
    primary = configs["v6"]
    closure = read_json(CLOSURE_CONFIG)
    for config in configs.values():
        if config.input_paths != primary.input_paths or config.model != primary.model:
            raise ValueError("screening profiles do not share the same baseline model inputs")
    for key in ("mixing_dataset", "risk_weights"):
        if owned(closure["inputs"][key]) != primary.input_paths[key]:
            raise ValueError(f"closure and screening do not share {key}")
    for key in ("initial_infection", "time_step_days", "survival_steps", "weibull_shape", "weibull_scale_days"):
        if closure["model"][key] != getattr(primary.model, key):
            raise ValueError(f"closure and screening differ on {key}")
    for key in ("efficacy", "rt_target"):
        if closure["vaccination"][key] != getattr(primary.vaccination, key):
            raise ValueError(f"closure and screening differ on vaccine {key}")

    input_records = {key: record(path) for key, path in primary.input_paths.items()}
    for key in ("mixing_validation", "risk_validation"):
        if read_json(primary.input_paths[key])["status"] != "valid":
            raise ValueError(f"formal {key} is not valid")
    risk_metadata = read_json(primary.input_paths["risk_metadata"])
    if risk_metadata["outputs"]["model_age_yll_weights"]["sha256"] != input_records["risk_weights"]["sha256"]:
        raise ValueError("age-specific IFR input differs from its formal fingerprint")
    mixing_metadata = read_json(primary.input_paths["mixing_metadata"])
    population_year = mixing_metadata["population_reference_year"]
    contexts = {version: build_experiment_context(config, target_r0=config.r0_values[0]) for version, config in configs.items()}
    context = contexts["v6"]
    weights = nonhome_closure_resource_weights(context.model)
    if np.any(context.ifr <= 0):
        raise ValueError("all displayed age-specific IFR values must be positive")
    np.testing.assert_allclose(context.mixing.populations.sum(), 1.)
    np.testing.assert_allclose(weights.sum(), 1.)
    flows = context.mixing.populations[None, :, None] * context.mixing.contact_rates_by_setting
    np.testing.assert_allclose(flows, flows.transpose(0, 2, 1), atol=1e-12)

    owned(OUTPUT).mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10.5, "axes.titlesize": 12.5, "axes.titleweight": "medium", "axes.titlelocation": "center", "axes.titlepad": 9, "axes.linewidth": .85, "axes.labelpad": 4}):
        population = population_and_contacts(context)
        timing, reductions = infection_timing(configs, contexts)
        table = parameter_table(configs, closure, context, weights, population_year)

    receipt = LOGS / f"render_{started:%Y%m%dT%H%M%S%fZ}.json"
    write_json(receipt, {
        "status": "complete",
        "configs": [record(path) for path in (*SCREENING_CONFIGS.values(), CLOSURE_CONFIG)],
        "inputs": input_records,
        "region_code": context.mixing.region_code,
        "population_reference_year": population_year,
        "age_labels": context.mixing.age_labels,
        "age_ifr_fractions": context.ifr,
        "screening_reduction_checks": reductions,
        "nonhome_closure_weights": dict(zip(context.mixing.setting_names[1:], weights, strict=True)),
        "artifacts": [record(path) for path in (population, timing, table)],
    })
    print(receipt)


if __name__ == "__main__":
    main()
