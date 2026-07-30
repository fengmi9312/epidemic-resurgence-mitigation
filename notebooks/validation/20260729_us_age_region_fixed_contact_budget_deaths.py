# %% [markdown]
# # United States age-setting closure optimized for expected COVID-19 deaths
#
# This validation keeps home open and allocates a fixed population-weighted
# contact reduction across school, work, and other. It compares two policies:
#
# - `wave1-death-opt`: minimize expected deaths after the controlled first wave;
# - `two-wave-death-opt`: minimize cumulative expected deaths after full reopening.
#
# Age-specific infection-fatality ratios (IFRs) use the pre-vaccine
# meta-regression from Levin et al. (2020):
#
# \[
# \log_{10}(IFR_{percent})=-3.27+0.0524\,age.
# \]
#
# The continuous curve is evaluated for the WPP 2015 five-year age groups and
# population-weighted into the model's eight age groups. Ages outside the
# paper's reported 5--95 range are clipped to that range. These are exploratory
# expected deaths under a fixed IFR assumption, not contemporary forecasts.

# %%
from itertools import product
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import Bounds, direct, shgo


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
WPP_PATH = ROOT / "data_assets" / "raw" / "population_by_age" / "WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "us_age_region_fixed_contact_budget_deaths"

REGION = "840"
POPULATION_YEAR = 2015
CONTACT_VARIANT = "reciprocal"
INITIAL_INFECTION = 0.002
OPEN_CLOSURE = np.zeros(4, dtype=float)
TARGET_R0_VALUES = np.linspace(1.1, 10.0, 21)
CONTACT_REDUCTION_FRACTIONS = np.linspace(0.0, 1.0, 21)
SHOW_FIGURES_INLINE = False

IFR_LOG10_INTERCEPT = -3.27
IFR_LOG10_AGE_SLOPE = 0.0524
IFR_VALID_AGE_RANGE = (5.0, 95.0)
IFR_SOURCE_DOI = "https://doi.org/10.1007/s10654-020-00698-1"

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
SHGO_ITERATIONS = 8
SHGO_LOCAL_MAX_EVALUATIONS = 500
SHGO_LOCAL_FINAL_RADIUS = 1e-6
DIRECT_FALLBACK_MAX_EVALUATIONS = 3000
DIRECT_FALLBACK_LENGTH_TOLERANCE = 1e-3
FEASIBILITY_TOLERANCE = 1e-10

# Set ASWD_NOTEBOOK_SMOKE=1 for a quick verification that writes no outputs.
SMOKE_MODE = os.environ.get("ASWD_NOTEBOOK_SMOKE", "0") == "1"
study_r0_values = np.array([1.1, 10.0], dtype=float) if SMOKE_MODE else TARGET_R0_VALUES
study_budget_fractions = np.array([0.0, 0.5, 1.0], dtype=float) if SMOKE_MODE else CONTACT_REDUCTION_FRACTIONS
SAVE_OUTPUTS = not SMOKE_MODE


# %% [markdown]
# ## 1. Load contact inputs and derive eight-group IFRs

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
if setting_names != EXPECTED_SETTING_NAMES:
    raise ValueError(f"Expected setting order {EXPECTED_SETTING_NAMES}, found {setting_names}")

SOURCE_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"])
SOURCE_AGE_MIDPOINTS = np.clip(np.r_[np.arange(2.5, 100.0, 5.0), 102.5], *IFR_VALID_AGE_RANGE)


def load_wpp_population_counts(path: Path, country_code: int, year: int) -> np.ndarray:
    """Load one country's five-year population counts from the local WPP workbook."""
    columns = ["Country code", "Reference date (as of 1 July)", *SOURCE_AGE_LABELS]
    frame = pd.read_excel(path, sheet_name="ESTIMATES", header=16, usecols=columns)
    codes = pd.to_numeric(frame["Country code"], errors="coerce")
    years = pd.to_numeric(frame["Reference date (as of 1 July)"], errors="coerce")
    selected = frame.loc[(codes == country_code) & (years == year)]
    if len(selected) != 1:
        raise RuntimeError(f"Expected one WPP row for country {country_code} in {year}, found {len(selected)}")
    counts = selected.loc[:, SOURCE_AGE_LABELS].apply(pd.to_numeric, errors="raise").iloc[0].to_numpy(dtype=float) * 1000.0
    if counts.shape != (21,) or np.any(~np.isfinite(counts)) or np.any(counts <= 0.0):
        raise RuntimeError("WPP five-year population counts are invalid")
    return counts


def levin_ifr_fraction(age) -> np.ndarray:
    """Evaluate the Levin et al. pre-vaccine IFR curve as a probability."""
    clipped_age = np.clip(np.asarray(age, dtype=float), *IFR_VALID_AGE_RANGE)
    return np.power(10.0, IFR_LOG10_INTERCEPT + IFR_LOG10_AGE_SLOPE * clipped_age) / 100.0


def aggregate_ifr_to_model_groups(source_counts: np.ndarray, source_ifr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Population-weight five-year IFRs into the model's seven decades and 70+ group."""
    membership = np.zeros((21, 8), dtype=float)
    membership[np.arange(14), np.arange(14) // 2] = 1.0
    membership[np.arange(14, 21), 7] = 1.0
    grouped_counts = membership.T @ source_counts
    grouped_ifr = membership.T @ (source_counts * source_ifr) / grouped_counts
    return grouped_counts, grouped_ifr


source_population_counts = load_wpp_population_counts(WPP_PATH, country_code=int(REGION), year=POPULATION_YEAR)
source_ifr = levin_ifr_fraction(SOURCE_AGE_MIDPOINTS)
aggregated_population_counts, age_group_ifr = aggregate_ifr_to_model_groups(source_population_counts, source_ifr)

if tuple(data.age_labels) != ("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+"):
    raise RuntimeError(f"Unexpected model age groups: {data.age_labels}")
if not np.allclose(aggregated_population_counts, data.population_counts, atol=0.5, rtol=1e-12):
    raise RuntimeError("The IFR aggregation population does not match the model population")
if np.any(age_group_ifr <= 0.0) or np.any(age_group_ifr >= 1.0):
    raise RuntimeError("Every aggregated IFR must lie strictly between zero and one")

population_counts = np.asarray(data.population_counts, dtype=float)
population_weights = np.asarray(data.populations, dtype=float)
total_population = float(population_counts.sum())
mortality_weights = population_weights * age_group_ifr

mortality_definition = pd.DataFrame({
    "age_group": data.age_labels,
    "population_count_2015": population_counts,
    "population_share": population_weights,
    "ifr_fraction": age_group_ifr,
    "ifr_percent": 100.0 * age_group_ifr,
    "expected_deaths_per_100k_infections": 100000.0 * age_group_ifr,
})
display(mortality_definition)


# %% [markdown]
# IFR is an infection-fatality ratio, not a case-fatality ratio or an observed
# population mortality rate. The calculation assumes IFR is unchanged by the
# closure allocation, epidemic wave, healthcare load, treatment, and calendar
# time. Death delay is not modelled because only terminal cumulative deaths are
# compared.

# %% [markdown]
# ## 2. Define contact-reduction budgets and calibrate baseline R0

# %%
setting_to_index = {name: index for index, name in enumerate(setting_names)}
home_index = setting_to_index["home"]
closable_names = ("school", "work", "other")
closable_indices = np.array([setting_to_index[name] for name in closable_names], dtype=int)

contact_volume_by_setting = np.einsum("i,sij->s", population_weights, data.contact_rates_by_setting)
closable_contact_volumes = contact_volume_by_setting[closable_indices]
total_contact_volume = float(contact_volume_by_setting.sum())
maximum_closable_contact_reduction = float(closable_contact_volumes.sum())
if np.any(closable_contact_volumes <= 0.0):
    raise RuntimeError("Every closable setting must have positive baseline contact volume")

contact_definition = pd.DataFrame({
    "setting": setting_names,
    "baseline_contacts_per_person_day": contact_volume_by_setting,
    "baseline_contact_share": contact_volume_by_setting / total_contact_volume,
    "closure_status": ["fixed open" if name == "home" else "optimized" for name in setting_names],
})
display(contact_definition)


def build_model(k: float) -> nm_sir_age_region_closure:
    """Build the United States age-structured model at one transmission scale."""
    return nm_sir_age_region_closure(
        i0=INITIAL_INFECTION,
        contact_rates_by_setting=data.contact_rates_by_setting,
        population_counts=population_counts,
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
# ## 3. Exact fixed-budget policy map and expected-death evaluator

# %%
def closure_from_unit_square(unit_point, target_reduction: float) -> np.ndarray:
    """Map the unit square onto the exactly feasible capped-simplex budget surface."""
    unit_array = np.clip(np.asarray(unit_point, dtype=float), 0.0, 1.0)
    if unit_array.shape != (2,) or np.any(~np.isfinite(unit_array)):
        raise ValueError("unit_point must be a finite vector of length two")
    capacities = closable_contact_volumes
    first_lower = max(0.0, target_reduction - capacities[1] - capacities[2])
    first_upper = min(float(capacities[0]), target_reduction)
    first = first_lower + unit_array[0] * (first_upper - first_lower)
    remaining = target_reduction - first
    second_lower = max(0.0, remaining - capacities[2])
    second_upper = min(float(capacities[1]), remaining)
    second = second_lower + unit_array[1] * (second_upper - second_lower)
    contributions = np.array([first, second, remaining - second], dtype=float)
    closure = OPEN_CLOSURE.copy()
    closure[closable_indices] = np.clip(contributions / capacities, 0.0, 1.0)
    return closure


def feasible_vertices(target_reduction: float) -> tuple[np.ndarray, ...]:
    """Enumerate vertices of the fixed-budget plane intersected with the closure box."""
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
    """Return a cached evaluator for deaths and cumulative infection burden."""
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    initial_cumulative = np.asarray(initial_state.total - initial_state.susceptible, dtype=float)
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
            first_cumulative = np.asarray(result.cumulative[0], dtype=float)
            final_cumulative = np.asarray(result.final, dtype=float)
            reconstructed_final = initial_cumulative + np.asarray(result.incremental[0], dtype=float) + np.asarray(result.incremental[1], dtype=float)
            if not np.allclose(final_cumulative, reconstructed_final, atol=1e-9, rtol=1e-9):
                raise RuntimeError("Two-wave cumulative and incremental states disagree")
            first_death_rate = float(mortality_weights @ first_cumulative)
            two_wave_death_rate = float(mortality_weights @ final_cumulative)
            if first_death_rate < -1e-12 or two_wave_death_rate + 1e-12 < first_death_rate:
                raise RuntimeError("Expected deaths must be non-negative and cumulative")
            cache[key] = (
                first_death_rate,
                two_wave_death_rate,
                float(final_state_value(first_cumulative, population_weights)),
                float(final_state_value(final_cumulative, population_weights)),
            )
        return cache[key]

    return evaluate, cache


def optimize_fixed_budget(evaluate, target_reduction: float, objective_index: int) -> dict:
    """Globally search one fixed-budget first- or two-wave death objective."""
    if objective_index not in (0, 1):
        raise ValueError("objective_index must be 0 for first-wave deaths or 1 for two-wave deaths")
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
    unit_bounds = Bounds(np.zeros(2), np.ones(2))

    def objective(unit_point):
        return evaluate(closure_from_unit_square(unit_point, target_reduction))[objective_index]

    shgo_success = False
    shgo_message = ""
    shgo_nfev = 0
    try:
        shgo_result = shgo(
            objective,
            unit_bounds,
            iters=SHGO_ITERATIONS,
            sampling_method="simplicial",
            minimizer_kwargs={
                "method": "COBYQA",
                "bounds": unit_bounds,
                "options": {"maxfev": SHGO_LOCAL_MAX_EVALUATIONS, "final_tr_radius": SHGO_LOCAL_FINAL_RADIUS},
            },
        )
        shgo_success = bool(shgo_result.success)
        shgo_message = str(shgo_result.message)
        shgo_nfev = int(shgo_result.nfev)
        local_points = getattr(shgo_result, "xl", None)
        if local_points is None and shgo_result.x is not None:
            local_points = np.asarray(shgo_result.x, dtype=float)[None, :]
        if local_points is not None:
            candidates.extend(("SHGO", closure_from_unit_square(point, target_reduction)) for point in np.atleast_2d(local_points))
    except (RuntimeError, ValueError) as error:
        shgo_message = f"SHGO raised {type(error).__name__}: {error}"

    direct_success = False
    direct_message = "not needed"
    direct_nfev = 0
    if not shgo_success:
        direct_result = direct(
            objective,
            unit_bounds,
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
    """Return the fraction of fixed contact reduction moved between settings."""
    if target_reduction <= FEASIBILITY_TOLERANCE:
        return 0.0
    weighted_difference = closable_contact_volumes * np.abs(np.asarray(first_closure)[closable_indices] - np.asarray(second_closure)[closable_indices])
    return float(np.clip(0.5 * weighted_difference.sum() / target_reduction, 0.0, 1.0))


# %% [markdown]
# ## 4. Optimize the R0-budget grid

# %%
grid_shape = (len(study_r0_values), len(study_budget_fractions))
wave1_opt_closures = np.empty((*grid_shape, 4), dtype=float)
two_wave_opt_closures = np.empty((*grid_shape, 4), dtype=float)
wave1_opt_wave1_deaths_per_100k = np.empty(grid_shape, dtype=float)
wave1_opt_two_wave_deaths_per_100k = np.empty(grid_shape, dtype=float)
two_wave_opt_wave1_deaths_per_100k = np.empty(grid_shape, dtype=float)
two_wave_opt_two_wave_deaths_per_100k = np.empty(grid_shape, dtype=float)
wave1_opt_wave1_final_R = np.empty(grid_shape, dtype=float)
wave1_opt_two_wave_final_R = np.empty(grid_shape, dtype=float)
two_wave_opt_wave1_final_R = np.empty(grid_shape, dtype=float)
two_wave_opt_two_wave_final_R = np.empty(grid_shape, dtype=float)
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
        wave1_search = optimize_fixed_budget(evaluate, target_reduction, objective_index=0)
        two_wave_search = optimize_fixed_budget(evaluate, target_reduction, objective_index=1)

        search_candidates = (wave1_search, two_wave_search)
        wave1_selected = min(search_candidates, key=lambda item: evaluate(item["closure"])[0])
        two_wave_selected = min(search_candidates, key=lambda item: evaluate(item["closure"])[1])
        wave1_closure = np.asarray(wave1_selected["closure"], dtype=float)
        two_wave_closure = np.asarray(two_wave_selected["closure"], dtype=float)
        wave1_outcomes = evaluate(wave1_closure)
        two_wave_outcomes = evaluate(two_wave_closure)

        wave1_opt_closures[r0_index, budget_index] = wave1_closure
        two_wave_opt_closures[r0_index, budget_index] = two_wave_closure
        wave1_opt_wave1_deaths_per_100k[r0_index, budget_index] = 100000.0 * wave1_outcomes[0]
        wave1_opt_two_wave_deaths_per_100k[r0_index, budget_index] = 100000.0 * wave1_outcomes[1]
        two_wave_opt_wave1_deaths_per_100k[r0_index, budget_index] = 100000.0 * two_wave_outcomes[0]
        two_wave_opt_two_wave_deaths_per_100k[r0_index, budget_index] = 100000.0 * two_wave_outcomes[1]
        wave1_opt_wave1_final_R[r0_index, budget_index] = wave1_outcomes[2]
        wave1_opt_two_wave_final_R[r0_index, budget_index] = wave1_outcomes[3]
        two_wave_opt_wave1_final_R[r0_index, budget_index] = two_wave_outcomes[2]
        two_wave_opt_two_wave_final_R[r0_index, budget_index] = two_wave_outcomes[3]
        strategy_difference[r0_index, budget_index] = contact_reallocation_fraction(wave1_closure, two_wave_closure, target_reduction)

        wave1_residual = float(closable_contact_volumes @ wave1_closure[closable_indices] - target_reduction)
        two_wave_residual = float(closable_contact_volumes @ two_wave_closure[closable_indices] - target_reduction)
        policy_rows.append({
            "target_R0": target_r0,
            "achieved_R0": achieved_r0,
            "k": k,
            "contact_reduction_fraction_of_closable_settings": budget_fraction,
            "contact_reduction_fraction_of_all_contacts": target_reduction / total_contact_volume,
            "contact_reduction_per_person_day": target_reduction,
            **{f"wave1_death_opt_{name}_closure": wave1_closure[setting_to_index[name]] for name in setting_names},
            **{f"two_wave_death_opt_{name}_closure": two_wave_closure[setting_to_index[name]] for name in setting_names},
            "wave1_death_opt_wave1_deaths_per_100k": 100000.0 * wave1_outcomes[0],
            "wave1_death_opt_two_wave_deaths_per_100k": 100000.0 * wave1_outcomes[1],
            "two_wave_death_opt_wave1_deaths_per_100k": 100000.0 * two_wave_outcomes[0],
            "two_wave_death_opt_two_wave_deaths_per_100k": 100000.0 * two_wave_outcomes[1],
            "wave1_death_opt_wave1_expected_deaths": total_population * wave1_outcomes[0],
            "wave1_death_opt_two_wave_expected_deaths": total_population * wave1_outcomes[1],
            "two_wave_death_opt_wave1_expected_deaths": total_population * two_wave_outcomes[0],
            "two_wave_death_opt_two_wave_expected_deaths": total_population * two_wave_outcomes[1],
            "wave1_death_opt_wave1_final_R": wave1_outcomes[2],
            "wave1_death_opt_two_wave_final_R": wave1_outcomes[3],
            "two_wave_death_opt_wave1_final_R": two_wave_outcomes[2],
            "two_wave_death_opt_two_wave_final_R": two_wave_outcomes[3],
            "wave1_death_opt_budget_residual": wave1_residual,
            "two_wave_death_opt_budget_residual": two_wave_residual,
            "contact_reallocation_fraction": strategy_difference[r0_index, budget_index],
            "wave1_death_regret_per_100k": 100000.0 * (two_wave_outcomes[0] - wave1_outcomes[0]),
            "two_wave_death_regret_per_100k": 100000.0 * (wave1_outcomes[1] - two_wave_outcomes[1]),
        })
        for optimized_target, search in (("wave1_deaths", wave1_search), ("two_wave_deaths", two_wave_search)):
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

residual_columns = ["wave1_death_opt_budget_residual", "two_wave_death_opt_budget_residual"]
if np.max(np.abs(policy_grid[residual_columns].to_numpy())) > 1e-9:
    raise RuntimeError("At least one selected policy violates its fixed contact-reduction budget")
if np.any(wave1_opt_closures[..., home_index] != 0.0) or np.any(two_wave_opt_closures[..., home_index] != 0.0):
    raise RuntimeError("Home closure changed despite being fixed open")
if np.any(policy_grid["wave1_death_regret_per_100k"] < -1e-6):
    raise RuntimeError("The wave1-death-opt policy is worse than the cross-search candidate")
if np.any(policy_grid["two_wave_death_regret_per_100k"] < -1e-6):
    raise RuntimeError("The two-wave-death-opt policy is worse than the cross-search candidate")

display(policy_grid.head())
display(optimizer_audit.groupby(["optimized_target", "success"], dropna=False).size().rename("runs"))


# %% [markdown]
# ## 5. Visualize mortality outcomes and policies

# %%
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


death_panels = (
    (wave1_opt_wave1_deaths_per_100k, "Wave1-death-opt: deaths after wave 1"),
    (wave1_opt_two_wave_deaths_per_100k, "Wave1-death-opt: cumulative deaths after reopening"),
    (two_wave_opt_wave1_deaths_per_100k, "Two-wave-death-opt: deaths after wave 1"),
    (two_wave_opt_two_wave_deaths_per_100k, "Two-wave-death-opt: cumulative deaths after reopening"),
)
death_min = min(float(values.min()) for values, _ in death_panels)
death_max = max(float(values.max()) for values, _ in death_panels)

death_figure, death_axes = plt.subplots(2, 2, figsize=(13.5, 9.0), sharex=True, sharey=True, constrained_layout=True)
for axis, (values, title) in zip(death_axes.ravel(), death_panels, strict=True):
    death_image = axis.pcolormesh(study_budget_fractions, study_r0_values, values, shading="nearest", cmap="magma", vmin=death_min, vmax=death_max)
    axis.set_title(title)
    axis.set_xlabel("Contact reduction / maximum closable contact volume")
    axis.set_ylabel("Baseline R0")
death_figure.suptitle(f"Expected COVID-19 deaths under fixed-contact closure: {data.region_name}")
death_figure.colorbar(death_image, ax=death_axes.ravel().tolist(), label="Expected deaths per 100,000 population")

closure_figure, closure_axes = plt.subplots(2, 3, figsize=(15.0, 8.0), sharex=True, sharey=True, constrained_layout=True)
for row_index, (closures, policy_name) in enumerate(((wave1_opt_closures, "Wave1-death-opt"), (two_wave_opt_closures, "Two-wave-death-opt"))):
    for column_index, setting_name in enumerate(closable_names):
        setting_index = setting_to_index[setting_name]
        closure_image = closure_axes[row_index, column_index].pcolormesh(
            study_budget_fractions,
            study_r0_values,
            closures[..., setting_index],
            shading="nearest",
            cmap="viridis",
            vmin=0.0,
            vmax=1.0,
        )
        closure_axes[row_index, column_index].set_title(f"{policy_name}: {setting_name}")
        closure_axes[row_index, column_index].set_xlabel("Contact-reduction fraction")
        closure_axes[row_index, column_index].set_ylabel("Baseline R0")
closure_figure.colorbar(closure_image, ax=closure_axes.ravel().tolist(), label="Closure intensity")

wave1_regret = policy_grid["wave1_death_regret_per_100k"].to_numpy().reshape(grid_shape)
two_wave_regret = policy_grid["two_wave_death_regret_per_100k"].to_numpy().reshape(grid_shape)
difference_figure, difference_axes = plt.subplots(1, 3, figsize=(16.0, 5.0), sharex=True, sharey=True, constrained_layout=True)
difference_panels = (
    (strategy_difference, "Contact budget reallocated", "magma", 0.0, 1.0, "Fraction"),
    (wave1_regret, "Wave-1 mortality cost of two-wave policy", "inferno", 0.0, None, "Deaths per 100,000"),
    (two_wave_regret, "Two-wave mortality cost of wave-1 policy", "inferno", 0.0, None, "Deaths per 100,000"),
)
for axis, (values, title, cmap, vmin, vmax, label) in zip(difference_axes, difference_panels, strict=True):
    image = axis.pcolormesh(study_budget_fractions, study_r0_values, values, shading="nearest", cmap=cmap, vmin=vmin, vmax=vmax)
    axis.set_title(title)
    axis.set_xlabel("Contact-reduction fraction")
    axis.set_ylabel("Baseline R0")
    difference_figure.colorbar(image, ax=axis, label=label)

ifr_figure, ifr_axis = plt.subplots(figsize=(8.5, 5.2), constrained_layout=True)
ifr_axis.bar(data.age_labels, 100000.0 * age_group_ifr, color="tab:red", alpha=0.8)
ifr_axis.set_yscale("log")
ifr_axis.set_title("Pre-vaccine age-specific IFR used in the exploratory mortality objective")
ifr_axis.set_xlabel("Age group")
ifr_axis.set_ylabel("Expected deaths per 100,000 infections (log scale)")
ifr_axis.grid(axis="y", which="both", alpha=0.25)

if SHOW_FIGURES_INLINE:
    display(ifr_figure)
    display(death_figure)
    display(closure_figure)
    display(difference_figure)


# %% [markdown]
# ## 6. Export auditable results

# %%
mortality_assumptions = {
    "objective": "expected COVID-19 deaths from age-specific infections",
    "ifr_definition": "infection-fatality ratio; probability of death conditional on infection",
    "ifr_source": "Levin et al. (2020), European Journal of Epidemiology",
    "ifr_source_doi": IFR_SOURCE_DOI,
    "ifr_formula": "log10(IFR_percent) = -3.27 + 0.0524 * age",
    "ifr_reported_age_range": list(IFR_VALID_AGE_RANGE),
    "age_outside_reported_range": "representative five-year midpoint clipped to [5, 95]",
    "aggregation": "WPP 2015 population-weighted from 21 five-year groups to the model's eight groups",
    "wave_definition": "first terminal wave under closure, followed by complete reopening conditional on reintroduction",
    "counting": "cumulative states include infections present at intervention start; the second cumulative state is not added to the first",
    "limitations": [
        "pre-vaccine IFR benchmark",
        "IFR held fixed across policies and waves",
        "no infection-to-death delay",
        "no healthcare-capacity, treatment, variant, vaccination, or comorbidity effects",
    ],
}

if SAVE_OUTPUTS:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    mortality_definition.to_csv(OUTPUT_DIR / "mortality_definition.csv", index=False)
    contact_definition.to_csv(OUTPUT_DIR / "contact_reduction_definition.csv", index=False)
    calibration_audit.to_csv(OUTPUT_DIR / "calibration_audit.csv", index=False)
    policy_grid.to_csv(OUTPUT_DIR / "policy_grid.csv", index=False)
    optimizer_audit.to_csv(OUTPUT_DIR / "optimizer_audit.csv", index=False)
    with (OUTPUT_DIR / "mortality_assumptions.json").open("w", encoding="utf-8") as handle:
        json.dump(mortality_assumptions, handle, ensure_ascii=False, indent=2)
    np.savez_compressed(
        OUTPUT_DIR / "analysis_arrays.npz",
        target_R0_values=study_r0_values,
        contact_reduction_fractions=study_budget_fractions,
        age_group_ifr=age_group_ifr,
        population_counts=population_counts,
        contact_volume_by_setting=contact_volume_by_setting,
        maximum_closable_contact_reduction=maximum_closable_contact_reduction,
        wave1_opt_closures=wave1_opt_closures,
        two_wave_opt_closures=two_wave_opt_closures,
        wave1_opt_wave1_deaths_per_100k=wave1_opt_wave1_deaths_per_100k,
        wave1_opt_two_wave_deaths_per_100k=wave1_opt_two_wave_deaths_per_100k,
        two_wave_opt_wave1_deaths_per_100k=two_wave_opt_wave1_deaths_per_100k,
        two_wave_opt_two_wave_deaths_per_100k=two_wave_opt_two_wave_deaths_per_100k,
        wave1_opt_wave1_final_R=wave1_opt_wave1_final_R,
        wave1_opt_two_wave_final_R=wave1_opt_two_wave_final_R,
        two_wave_opt_wave1_final_R=two_wave_opt_wave1_final_R,
        two_wave_opt_two_wave_final_R=two_wave_opt_two_wave_final_R,
        strategy_difference=strategy_difference,
        wave1_death_regret_per_100k=wave1_regret,
        two_wave_death_regret_per_100k=two_wave_regret,
        setting_names=np.asarray(setting_names),
        age_labels=np.asarray(data.age_labels),
        contact_rates_by_setting=data.contact_rates_by_setting,
        region_code=data.region_code,
        region_name=data.region_name,
        contact_variant=data.contact_variant,
        population_year=POPULATION_YEAR,
        R0_at_k1=r0_at_k1,
    )
    ifr_figure.savefig(OUTPUT_DIR / "age_specific_ifr.png", dpi=200, bbox_inches="tight")
    death_figure.savefig(OUTPUT_DIR / "death_outcome_heatmaps.png", dpi=200, bbox_inches="tight")
    closure_figure.savefig(OUTPUT_DIR / "optimal_closure_heatmaps.png", dpi=200, bbox_inches="tight")
    difference_figure.savefig(OUTPUT_DIR / "policy_difference_and_regret_heatmaps.png", dpi=200, bbox_inches="tight")
    print(f"Saved the {len(study_r0_values)} x {len(study_budget_fractions)} mortality study to {OUTPUT_DIR}")
else:
    print("Smoke validation completed without writing notebook outputs")

plt.close(ifr_figure)
plt.close(death_figure)
plt.close(closure_figure)
plt.close(difference_figure)

# %%
