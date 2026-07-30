# %% [markdown]
# # United States age-setting closure under a fixed contact-reduction budget
#
# This validation uses the eight-age-group United States inputs. Home remains
# open, while closure is allocated across school, work, and other settings.
# For every baseline R0 and budget fraction, the population-weighted contact
# reduction is fixed exactly:
#
# \[
# a_{school}c_{school}+a_{work}c_{work}+a_{other}c_{other}=T,
# \qquad a_s=p^T M_s 1.
# \]
#
# The first-opt policy minimizes the first terminal removed fraction. The
# second-opt policy minimizes the cumulative terminal removed fraction after
# complete reopening. Both policies are cross-evaluated on both outcomes.

# %%
from itertools import product
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import Bounds, LinearConstraint, direct, shgo


def find_project_root() -> Path:
    """Find the repository root from either the project or notebook directory."""
    for candidate in (Path.cwd(), *Path.cwd().parents):
        if (candidate / "src").is_dir() and (candidate / "data_assets").is_dir():
            return candidate.resolve()
    raise RuntimeError("Project root not found")


ROOT = find_project_root()
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.age_region_closure import predict_age_region_closure_final_states
from src.data_loaders import EXPECTED_SETTING_NAMES, load_age_region_mixing_inputs
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value
from src.models import nm_sir_age_region_closure


DATA_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v3" / "complete.npz"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "us_age_region_fixed_contact_budget_grid"

REGION = "840"
CONTACT_VARIANT = "reciprocal"
INITIAL_INFECTION = 0.002
OPEN_CLOSURE = np.zeros(4, dtype=float)
TARGET_R0_VALUES = np.linspace(1.1, 10.0, 51)
CONTACT_REDUCTION_FRACTIONS = np.linspace(0.0, 1.0, 51)
SHOW_FIGURES_INLINE = False

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
SHGO_ITERATIONS = 8
SHGO_LOCAL_MAX_EVALUATIONS = 500
SHGO_LOCAL_FINAL_RADIUS = 1e-6
DIRECT_FALLBACK_MAX_EVALUATIONS = 3000
DIRECT_FALLBACK_LENGTH_TOLERANCE = 1e-3
FEASIBILITY_TOLERANCE = 1e-10
INFEASIBLE_OBJECTIVE = 2.0

# Set ASWD_NOTEBOOK_SMOKE=1 for a quick verification that does not write output.
SMOKE_MODE = os.environ.get("ASWD_NOTEBOOK_SMOKE", "0") == "1"
study_r0_values = np.array([1.1, 10.0], dtype=float) if SMOKE_MODE else TARGET_R0_VALUES
study_budget_fractions = np.array([0.0, 0.5, 1.0], dtype=float) if SMOKE_MODE else CONTACT_REDUCTION_FRACTIONS
SAVE_OUTPUTS = not SMOKE_MODE


# %% [markdown]
# ## 1. Load the United States inputs and define contact volume

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
if setting_names != EXPECTED_SETTING_NAMES:
    raise ValueError(f"Expected setting order {EXPECTED_SETTING_NAMES}, found {setting_names}")
if data.region_code != REGION:
    raise RuntimeError(f"Expected United States M49 code {REGION}, found {data.region_code}")

setting_to_index = {name: index for index, name in enumerate(setting_names)}
home_index = setting_to_index["home"]
closable_names = ("school", "work", "other")
closable_indices = np.array([setting_to_index[name] for name in closable_names], dtype=int)
population_weights = np.asarray(data.populations, dtype=float)

contact_volume_by_setting = np.einsum("i,sij->s", population_weights, data.contact_rates_by_setting)
closable_contact_volumes = contact_volume_by_setting[closable_indices]
total_contact_volume = float(contact_volume_by_setting.sum())
maximum_closable_contact_reduction = float(closable_contact_volumes.sum())

if np.any(closable_contact_volumes <= 0.0):
    raise RuntimeError("Every closable setting must have positive baseline contact volume")
if not np.isclose(population_weights.sum(), 1.0):
    raise RuntimeError("Population weights must sum to one")

contact_definition = pd.DataFrame({
    "setting": setting_names,
    "baseline_contacts_per_person_day": contact_volume_by_setting,
    "baseline_contact_share": contact_volume_by_setting / total_contact_volume,
    "closure_status": ["fixed open" if name == "home" else "optimized" for name in setting_names],
})
display(contact_definition)


# %% [markdown]
# The budget fraction is relative to the maximum contact volume that can be
# removed from school, work, and other while home stays open. A fraction of one
# therefore means `(home, school, work, other) = (0, 1, 1, 1)`.

# %% [markdown]
# ## 2. Build and calibrate the model

# %%
def build_model(k: float) -> nm_sir_age_region_closure:
    """Build the United States age-structured model at one transmission scale."""
    return nm_sir_age_region_closure(
        i0=INITIAL_INFECTION,
        contact_rates_by_setting=data.contact_rates_by_setting,
        population_counts=data.population_counts,
        age_labels=data.age_labels,
        region_name=data.region_name,
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
    )


def baseline_r0(model: nm_sir_age_region_closure) -> float:
    """Return the spectral-radius R0 of the all-open baseline."""
    susceptible = np.ones(len(data.age_labels), dtype=float)
    return effective_reproduction_number(susceptible, model.get_attr("totmat"), model.get_attr("lambda_eff"))


model_at_k1 = build_model(k=1.0)
r0_at_k1 = baseline_r0(model_at_k1)
if not np.isfinite(r0_at_k1) or r0_at_k1 <= 0.0:
    raise RuntimeError("The all-open R0 at k=1 must be finite and positive")


# %% [markdown]
# ## 3. Exact fixed-budget geometry and objective evaluation

# %%
eliminated_local_index = int(np.argmax(closable_contact_volumes))
kept_local_indices = np.array([index for index in range(len(closable_names)) if index != eliminated_local_index], dtype=int)
eliminated_contact_volume = float(closable_contact_volumes[eliminated_local_index])
kept_contact_volumes = closable_contact_volumes[kept_local_indices]


def closure_from_reduced(reduced, target_reduction: float):
    """Reconstruct one exactly budget-feasible four-setting closure."""
    reduced_array = np.asarray(reduced, dtype=float)
    if reduced_array.shape != (2,) or np.any(~np.isfinite(reduced_array)):
        return None
    closable_closure = np.empty(3, dtype=float)
    closable_closure[kept_local_indices] = reduced_array
    eliminated_value = (target_reduction - kept_contact_volumes @ reduced_array) / eliminated_contact_volume
    closable_closure[eliminated_local_index] = eliminated_value
    if np.any(closable_closure < -FEASIBILITY_TOLERANCE) or np.any(closable_closure > 1.0 + FEASIBILITY_TOLERANCE):
        return None
    closable_closure = np.clip(closable_closure, 0.0, 1.0)
    closure = OPEN_CLOSURE.copy()
    closure[closable_indices] = closable_closure
    return closure


def closure_from_unit_square(unit_point, target_reduction: float) -> np.ndarray:
    """Map the unit square onto the capped-simplex budget surface."""
    unit_array = np.asarray(unit_point, dtype=float)
    if unit_array.shape != (2,) or np.any(~np.isfinite(unit_array)):
        raise ValueError("unit_point must be a finite vector of length two")
    unit_array = np.clip(unit_array, 0.0, 1.0)
    capacities = closable_contact_volumes
    first_lower = max(0.0, target_reduction - capacities[1] - capacities[2])
    first_upper = min(float(capacities[0]), target_reduction)
    first = first_lower + unit_array[0] * (first_upper - first_lower)
    remaining = target_reduction - first
    second_lower = max(0.0, remaining - capacities[2])
    second_upper = min(float(capacities[1]), remaining)
    second = second_lower + unit_array[1] * (second_upper - second_lower)
    contributions = np.array([first, second, remaining - second], dtype=float)
    closable_closure = np.clip(contributions / capacities, 0.0, 1.0)
    closure = OPEN_CLOSURE.copy()
    closure[closable_indices] = closable_closure
    return closure


def feasible_vertices(target_reduction: float) -> tuple[np.ndarray, ...]:
    """Enumerate vertices of the plane-box intersection in closure space."""
    vertices = []
    for solved_index in range(3):
        fixed_indices = [index for index in range(3) if index != solved_index]
        for fixed_values in product((0.0, 1.0), repeat=2):
            closable_closure = np.zeros(3, dtype=float)
            closable_closure[fixed_indices] = fixed_values
            remaining = target_reduction - closable_contact_volumes[fixed_indices] @ np.asarray(fixed_values, dtype=float)
            closable_closure[solved_index] = remaining / closable_contact_volumes[solved_index]
            if np.any(closable_closure < -FEASIBILITY_TOLERANCE) or np.any(closable_closure > 1.0 + FEASIBILITY_TOLERANCE):
                continue
            closure = OPEN_CLOSURE.copy()
            closure[closable_indices] = np.clip(closable_closure, 0.0, 1.0)
            if not any(np.allclose(closure, existing, atol=1e-12, rtol=0.0) for existing in vertices):
                vertices.append(closure)
    return tuple(vertices)


def build_outcome_evaluator(model):
    """Return a shared closure evaluator and its R0-local prediction cache."""
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    cache = {}

    def evaluate(closure):
        closure_array = np.asarray(closure, dtype=float)
        if closure_array.shape != (4,) or np.any(~np.isfinite(closure_array)):
            raise ValueError("closure must be a finite vector of length four")
        if np.any(closure_array < -FEASIBILITY_TOLERANCE) or np.any(closure_array > 1.0 + FEASIBILITY_TOLERANCE):
            raise ValueError("closure must lie in [0, 1]")
        if abs(float(closure_array[home_index])) > FEASIBILITY_TOLERANCE:
            raise ValueError("home closure must remain zero")
        closure_array = np.clip(closure_array, 0.0, 1.0)
        key = tuple(np.round(closure_array, decimals=14))
        if key not in cache:
            result = predict_age_region_closure_final_states(
                model,
                initial_state,
                open_parameters,
                (closure_array, OPEN_CLOSURE),
                **PREDICTION_KWARGS,
            )
            cache[key] = (
                float(final_state_value(result.cumulative[0], population_weights)),
                float(final_state_value(result.final, population_weights)),
            )
        return cache[key]

    return evaluate, cache


def optimize_fixed_budget(evaluate, target_reduction: float, objective_index: int) -> dict:
    """Globally search one fixed-budget first- or second-final objective."""
    if objective_index not in (0, 1):
        raise ValueError("objective_index must be 0 for first-final or 1 for second-final")
    budget_fraction = target_reduction / maximum_closable_contact_reduction
    if np.isclose(budget_fraction, 0.0, atol=FEASIBILITY_TOLERANCE, rtol=0.0):
        closure = OPEN_CLOSURE.copy()
        return {"closure": closure, "value": evaluate(closure)[objective_index], "source": "unique endpoint", "success": True, "nfev": 1, "message": "Zero reduction has one feasible policy"}
    if np.isclose(budget_fraction, 1.0, atol=FEASIBILITY_TOLERANCE, rtol=0.0):
        closure = OPEN_CLOSURE.copy()
        closure[closable_indices] = 1.0
        return {"closure": closure, "value": evaluate(closure)[objective_index], "source": "unique endpoint", "success": True, "nfev": 1, "message": "Maximum reduction has one feasible policy"}

    candidates = [("uniform", np.r_[0.0, np.full(3, budget_fraction)])]
    candidates.extend(("vertex", closure) for closure in feasible_vertices(target_reduction))
    reduced_bounds = Bounds(np.zeros(2), np.ones(2))
    reduced_constraint = LinearConstraint(kept_contact_volumes, target_reduction - eliminated_contact_volume, target_reduction)

    def reduced_objective(reduced):
        closure = closure_from_reduced(reduced, target_reduction)
        return INFEASIBLE_OBJECTIVE if closure is None else evaluate(closure)[objective_index]

    shgo_success = False
    shgo_message = ""
    shgo_nfev = 0
    try:
        shgo_result = shgo(
            reduced_objective,
            reduced_bounds,
            constraints=reduced_constraint,
            iters=SHGO_ITERATIONS,
            sampling_method="simplicial",
            minimizer_kwargs={
                "method": "COBYQA",
                "bounds": reduced_bounds,
                "constraints": reduced_constraint,
                "options": {"maxfev": SHGO_LOCAL_MAX_EVALUATIONS, "final_tr_radius": SHGO_LOCAL_FINAL_RADIUS},
            },
        )
        shgo_success = bool(shgo_result.success)
        shgo_message = str(shgo_result.message)
        shgo_nfev = int(shgo_result.nfev)
        if shgo_result.x is not None:
            shgo_closure = closure_from_reduced(shgo_result.x, target_reduction)
            if shgo_closure is not None:
                candidates.append(("SHGO", shgo_closure))
    except (RuntimeError, ValueError) as error:
        shgo_message = f"SHGO raised {type(error).__name__}: {error}"

    direct_success = False
    direct_message = "not needed"
    direct_nfev = 0
    if not shgo_success:
        direct_result = direct(
            lambda unit_point: evaluate(closure_from_unit_square(unit_point, target_reduction))[objective_index],
            Bounds(np.zeros(2), np.ones(2)),
            locally_biased=False,
            eps=1e-4,
            maxfun=DIRECT_FALLBACK_MAX_EVALUATIONS,
            maxiter=DIRECT_FALLBACK_MAX_EVALUATIONS,
            len_tol=DIRECT_FALLBACK_LENGTH_TOLERANCE,
        )
        direct_success = bool(direct_result.success)
        direct_message = str(direct_result.message)
        direct_nfev = int(direct_result.nfev)
        candidates.append(("DIRECT fallback", closure_from_unit_square(direct_result.x, target_reduction)))

    scored_candidates = [(source, closure, evaluate(closure)[objective_index]) for source, closure in candidates]
    source, closure, value = min(scored_candidates, key=lambda item: item[2])
    achieved_reduction = float(closable_contact_volumes @ closure[closable_indices])
    if not np.isclose(achieved_reduction, target_reduction, atol=1e-9, rtol=0.0):
        raise RuntimeError("The selected closure violates the fixed contact-reduction budget")
    return {
        "closure": closure.copy(),
        "value": float(value),
        "source": source,
        "success": shgo_success or direct_success,
        "nfev": shgo_nfev + direct_nfev,
        "message": f"SHGO: {shgo_message}; DIRECT: {direct_message}",
    }


def contact_reallocation_fraction(first_closure, second_closure, target_reduction: float) -> float:
    """Return the fraction of the fixed contact budget reassigned by a policy change."""
    if target_reduction <= FEASIBILITY_TOLERANCE:
        return 0.0
    weighted_difference = closable_contact_volumes * np.abs(np.asarray(first_closure)[closable_indices] - np.asarray(second_closure)[closable_indices])
    return float(np.clip(0.5 * weighted_difference.sum() / target_reduction, 0.0, 1.0))


# %% [markdown]
# ## 4. Optimize the R0-budget grid

# %%
grid_shape = (len(study_r0_values), len(study_budget_fractions))
first_opt_closures = np.empty((*grid_shape, 4), dtype=float)
second_opt_closures = np.empty((*grid_shape, 4), dtype=float)
first_opt_first_final = np.empty(grid_shape, dtype=float)
first_opt_second_final = np.empty(grid_shape, dtype=float)
second_opt_first_final = np.empty(grid_shape, dtype=float)
second_opt_second_final = np.empty(grid_shape, dtype=float)
strategy_difference = np.empty(grid_shape, dtype=float)

policy_rows = []
optimizer_rows = []
calibration_rows = []

for r0_index, target_r0 in enumerate(study_r0_values):
    k = float(target_r0 / r0_at_k1)
    model = build_model(k=k)
    achieved_r0 = baseline_r0(model)
    if not np.isclose(achieved_r0, target_r0, atol=1e-10, rtol=1e-10):
        raise RuntimeError(f"R0 calibration failed for target {target_r0}")
    evaluate, objective_cache = build_outcome_evaluator(model)

    for budget_index, budget_fraction in enumerate(study_budget_fractions):
        target_reduction = float(budget_fraction * maximum_closable_contact_reduction)
        first_search = optimize_fixed_budget(evaluate, target_reduction, objective_index=0)
        second_search = optimize_fixed_budget(evaluate, target_reduction, objective_index=1)

        search_candidates = (first_search, second_search)
        first_selected = min(search_candidates, key=lambda item: evaluate(item["closure"])[0])
        second_selected = min(search_candidates, key=lambda item: evaluate(item["closure"])[1])
        first_closure = np.asarray(first_selected["closure"], dtype=float)
        second_closure = np.asarray(second_selected["closure"], dtype=float)
        first_policy_outcomes = evaluate(first_closure)
        second_policy_outcomes = evaluate(second_closure)

        first_opt_closures[r0_index, budget_index] = first_closure
        second_opt_closures[r0_index, budget_index] = second_closure
        first_opt_first_final[r0_index, budget_index] = first_policy_outcomes[0]
        first_opt_second_final[r0_index, budget_index] = first_policy_outcomes[1]
        second_opt_first_final[r0_index, budget_index] = second_policy_outcomes[0]
        second_opt_second_final[r0_index, budget_index] = second_policy_outcomes[1]
        strategy_difference[r0_index, budget_index] = contact_reallocation_fraction(first_closure, second_closure, target_reduction)

        first_residual = float(closable_contact_volumes @ first_closure[closable_indices] - target_reduction)
        second_residual = float(closable_contact_volumes @ second_closure[closable_indices] - target_reduction)
        policy_rows.append({
            "target_R0": target_r0,
            "achieved_R0": achieved_r0,
            "k": k,
            "contact_reduction_fraction_of_closable_settings": budget_fraction,
            "contact_reduction_fraction_of_all_contacts": target_reduction / total_contact_volume,
            "contact_reduction_per_person_day": target_reduction,
            "first_opt_home_closure": first_closure[home_index],
            "first_opt_school_closure": first_closure[setting_to_index["school"]],
            "first_opt_work_closure": first_closure[setting_to_index["work"]],
            "first_opt_other_closure": first_closure[setting_to_index["other"]],
            "first_opt_first_final_R": first_policy_outcomes[0],
            "first_opt_second_final_R": first_policy_outcomes[1],
            "first_opt_budget_residual": first_residual,
            "second_opt_home_closure": second_closure[home_index],
            "second_opt_school_closure": second_closure[setting_to_index["school"]],
            "second_opt_work_closure": second_closure[setting_to_index["work"]],
            "second_opt_other_closure": second_closure[setting_to_index["other"]],
            "second_opt_first_final_R": second_policy_outcomes[0],
            "second_opt_second_final_R": second_policy_outcomes[1],
            "second_opt_budget_residual": second_residual,
            "contact_reallocation_fraction": strategy_difference[r0_index, budget_index],
            "first_objective_regret_of_second_opt": second_policy_outcomes[0] - first_policy_outcomes[0],
            "second_objective_regret_of_first_opt": first_policy_outcomes[1] - second_policy_outcomes[1],
        })
        for optimized_target, search in (("first_final", first_search), ("second_final", second_search)):
            optimizer_rows.append({
                "target_R0": target_r0,
                "contact_reduction_fraction": budget_fraction,
                "optimized_target": optimized_target,
                "selected_source": search["source"],
                "success": search["success"],
                "function_evaluations": search["nfev"],
                "message": search["message"],
            })

    calibration_rows.append({
        "target_R0": target_r0,
        "achieved_R0": achieved_r0,
        "R0_at_k1": r0_at_k1,
        "k": k,
        "unique_two_phase_predictions": len(objective_cache),
    })
    print(f"Completed R0 {r0_index + 1}/{len(study_r0_values)}: {target_r0:.4f}")

policy_grid = pd.DataFrame(policy_rows)
optimizer_audit = pd.DataFrame(optimizer_rows)
calibration_audit = pd.DataFrame(calibration_rows)

if np.max(np.abs(policy_grid[["first_opt_budget_residual", "second_opt_budget_residual"]].to_numpy())) > 1e-9:
    raise RuntimeError("At least one selected policy violates its fixed contact-reduction budget")
if np.any(first_opt_closures[..., home_index] != 0.0) or np.any(second_opt_closures[..., home_index] != 0.0):
    raise RuntimeError("Home closure changed despite being fixed open")
if np.any(policy_grid["first_objective_regret_of_second_opt"] < -1e-8):
    raise RuntimeError("The reported first-opt policy is worse than the second-search candidate")
if np.any(policy_grid["second_objective_regret_of_first_opt"] < -1e-8):
    raise RuntimeError("The reported second-opt policy is worse than the first-search candidate")

display(policy_grid.head())
display(optimizer_audit.groupby(["optimized_target", "success"], dropna=False).size().rename("runs"))


# %% [markdown]
# ## 5. Four outcome heatmaps and the policy-difference heatmap

# The policy difference is
#
# \[
# d(c^{(1)},c^{(2)})=
# \frac{\sum_s a_s|c_s^{(1)}-c_s^{(2)}|}{2T}.
# \]
#
# It is the fraction of the fixed contact-reduction budget that must be moved
# between settings to transform first-opt into second-opt. It lies in `[0, 1]`;
# at zero budget it is defined as zero.

# %%
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


outcome_panels = (
    (first_opt_first_final, "First-opt: first final R"),
    (first_opt_second_final, "First-opt: second final R"),
    (second_opt_first_final, "Second-opt: first final R"),
    (second_opt_second_final, "Second-opt: second final R"),
)
outcome_min = min(float(values.min()) for values, _ in outcome_panels)
outcome_max = max(float(values.max()) for values, _ in outcome_panels)

outcome_figure, outcome_axes = plt.subplots(2, 2, figsize=(13.0, 9.0), sharex=True, sharey=True, constrained_layout=True)
for axis, (values, title) in zip(outcome_axes.ravel(), outcome_panels, strict=True):
    outcome_image = axis.pcolormesh(study_budget_fractions, study_r0_values, values, shading="nearest", cmap="viridis", vmin=outcome_min, vmax=outcome_max)
    axis.set_title(title)
    axis.set_xlabel("Contact reduction / maximum closable contact volume")
    axis.set_ylabel("Baseline R0")
outcome_figure.suptitle(f"Fixed-contact closure outcomes: {data.region_name} (home closure = 0)")
outcome_figure.colorbar(outcome_image, ax=outcome_axes.ravel().tolist(), label="Population-weighted cumulative final R")

difference_figure, difference_axis = plt.subplots(figsize=(8.8, 6.5), constrained_layout=True)
difference_image = difference_axis.pcolormesh(study_budget_fractions, study_r0_values, strategy_difference, shading="nearest", cmap="magma", vmin=0.0, vmax=1.0)
difference_axis.set_title(f"First-opt versus second-opt contact reallocation: {data.region_name}")
difference_axis.set_xlabel("Contact reduction / maximum closable contact volume")
difference_axis.set_ylabel("Baseline R0")
difference_figure.colorbar(difference_image, ax=difference_axis, label="Fraction of fixed contact-reduction budget reallocated")

first_final_first_minus_second = first_opt_first_final - second_opt_first_final
second_final_first_minus_second = first_opt_second_final - second_opt_second_final
row_difference_panels = (
    (first_final_first_minus_second, "First final: first-opt minus second-opt"),
    (second_final_first_minus_second, "Second final: first-opt minus second-opt"),
)
row_difference_limit = max(float(np.max(np.abs(values))) for values, _ in row_difference_panels)
row_difference_limit = max(row_difference_limit, np.finfo(float).eps)

row_difference_figure, row_difference_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
for axis, (values, title) in zip(row_difference_axes, row_difference_panels, strict=True):
    row_difference_image = axis.pcolormesh(
        study_budget_fractions,
        study_r0_values,
        values,
        shading="nearest",
        cmap="coolwarm",
        vmin=-row_difference_limit,
        vmax=row_difference_limit,
    )
    axis.set_title(title)
    axis.set_xlabel("Contact reduction / maximum closable contact volume")
    axis.set_ylabel("Baseline R0")
row_difference_figure.suptitle(f"First row minus second row: {data.region_name}")
row_difference_figure.colorbar(row_difference_image, ax=row_difference_axes.tolist(), label="Difference in population-weighted cumulative final R")

requested_curve_r0s = np.r_[1.1, np.arange(2.0, 11.0)]
curve_r0_indices = np.unique([int(np.argmin(np.abs(study_r0_values - requested_r0))) for requested_r0 in requested_curve_r0s])
curve_colors = plt.cm.viridis(np.linspace(0.0, 1.0, len(curve_r0_indices)))

budget_curve_figure, budget_curve_axis = plt.subplots(figsize=(9.0, 6.2), constrained_layout=True)
for color, r0_index in zip(curve_colors, curve_r0_indices, strict=True):
    curve = first_opt_second_final[r0_index]
    minimum_index = int(np.argmin(curve))
    budget_curve_axis.plot(study_budget_fractions, curve, color=color, linewidth=1.8, label=f"R0 = {study_r0_values[r0_index]:.2f}")
    budget_curve_axis.scatter(study_budget_fractions[minimum_index], curve[minimum_index], color=color, edgecolor="black", linewidth=0.5, s=34, zorder=3)
budget_curve_axis.set_title("First-opt policy: cumulative final R after reopening")
budget_curve_axis.set_xlabel("Contact reduction / maximum closable contact volume")
budget_curve_axis.set_ylabel("Population-weighted cumulative final R")
budget_curve_axis.set_xlim(float(study_budget_fractions[0]), float(study_budget_fractions[-1]))
budget_curve_axis.set_ylim(0.0, 1.0)
budget_curve_axis.grid(alpha=0.25)
budget_curve_axis.legend(ncol=2, fontsize=9)

if SHOW_FIGURES_INLINE:
    display(outcome_figure)
    display(difference_figure)
    display(row_difference_figure)
    display(budget_curve_figure)


# %% [markdown]
# ## 6. Export auditable results

# %%
if SAVE_OUTPUTS:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    contact_definition.to_csv(OUTPUT_DIR / "contact_reduction_definition.csv", index=False)
    calibration_audit.to_csv(OUTPUT_DIR / "calibration_audit.csv", index=False)
    policy_grid.to_csv(OUTPUT_DIR / "policy_grid.csv", index=False)
    optimizer_audit.to_csv(OUTPUT_DIR / "optimizer_audit.csv", index=False)
    np.savez_compressed(
        OUTPUT_DIR / "analysis_arrays.npz",
        target_R0_values=study_r0_values,
        contact_reduction_fractions=study_budget_fractions,
        contact_volume_by_setting=contact_volume_by_setting,
        maximum_closable_contact_reduction=maximum_closable_contact_reduction,
        first_opt_closures=first_opt_closures,
        second_opt_closures=second_opt_closures,
        first_opt_first_final=first_opt_first_final,
        first_opt_second_final=first_opt_second_final,
        second_opt_first_final=second_opt_first_final,
        second_opt_second_final=second_opt_second_final,
        strategy_difference=strategy_difference,
        first_final_first_minus_second=first_final_first_minus_second,
        second_final_first_minus_second=second_final_first_minus_second,
        setting_names=np.asarray(setting_names),
        age_labels=np.asarray(data.age_labels),
        population_counts=data.population_counts,
        contact_rates_by_setting=data.contact_rates_by_setting,
        contact_variant=data.contact_variant,
        region_code=data.region_code,
        region_name=data.region_name,
        dataset_version="v3",
        population_year=2015,
        R0_at_k1=r0_at_k1,
    )
    outcome_figure.savefig(OUTPUT_DIR / "first_second_outcome_heatmaps.png", dpi=200, bbox_inches="tight")
    difference_figure.savefig(OUTPUT_DIR / "strategy_difference_heatmap.png", dpi=200, bbox_inches="tight")
    row_difference_figure.savefig(OUTPUT_DIR / "first_minus_second_opt_outcome_heatmaps.png", dpi=200, bbox_inches="tight")
    budget_curve_figure.savefig(OUTPUT_DIR / "first_opt_second_final_budget_curves.png", dpi=200, bbox_inches="tight")
    print(f"Saved the {len(study_r0_values)} x {len(study_budget_fractions)} fixed-contact budget study to {OUTPUT_DIR}")
else:
    print("Smoke validation completed without writing notebook outputs")

plt.close(outcome_figure)
plt.close(difference_figure)
plt.close(row_difference_figure)
plt.close(budget_curve_figure)

# %%
