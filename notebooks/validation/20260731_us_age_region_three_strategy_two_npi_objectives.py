# %% [markdown]
# # United States: three policy paths, two NPI families, and three outcomes
#
# This unified validation uses the United States eight-age-group transmission
# model and compares two temporary NPI mechanisms:
#
# - closure: three decisions for school, work, and other; home stays open;
# - screening: four policy age bands (0-19, 20-39, 40-59, 60+) expanded to the
#   model's eight ten-year age groups.
#
# For every baseline R0, normalized total NPI, and outcome objective,
# it evaluates three policy paths:
#
# 1. direct: a fixed-total first-stage NPI optimized for the final outcome
#    after complete reopening;
# 2. vaccination: a fixed-total first-stage NPI optimized for its first
#    terminal outcome, followed by minimum susceptible-targeted vaccination
#    making complete reopening satisfy R_eff <= 1;
# 3. buffer: the same first-stage optimum followed by an unconstrained buffer
#    NPI from the same NPI family, then complete reopening.
#
# The objectives are cumulative infections, expected deaths, and undiscounted
# expected years of life lost (YLL). Deaths use the pre-vaccine Levin et al.
# age-IFR curve. YLL combines that IFR with the United States 2019 period life
# table. These are exploratory mechanism comparisons, not contemporary
# forecasts or policy recommendations.
#
# The heatmap x-axis is normalized total NPI. Closure total is contact volume
# removed; screening total is the population-weighted four-band screening rate.
# Both are normalized to their own feasible maximum. Equal fractions do not represent equal financial,
# operational, or welfare costs across the two mechanisms.

# %%
from dataclasses import dataclass
from itertools import product
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import Bounds, brentq, direct, minimize, shgo
from scipy.stats import qmc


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
from src.final_state import epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model
from src.models import nm_sir_age_region_closure, nm_sir_age_region_screening
from src.optimizers import minimize_multistart, minimize_problem
from src.prevaccination import build_rt_target_prevaccination_problem, prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination, total_prevaccination
from src.screening import predict_screening_final_states


# %% [markdown]
# ## 1. Study configuration

# %%
DATA_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v3" / "complete.npz"
WPP_PATH = ROOT / "data_assets" / "raw" / "population_by_age" / "WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"
BASE_OUTPUT_DIR = ROOT / "notebooks" / "outputs" / "us_age_region_three_strategy_two_npi_objectives"

REGION = "840"
POPULATION_YEAR = 2015
CONTACT_VARIANT = "reciprocal"
INITIAL_INFECTION = 0.002
TARGET_R0_VALUES = np.linspace(1.1, 10.0, 50)
NPI_TOTAL_FRACTIONS = np.linspace(0.0, 1.0, 50)
PATH_KEYS = ("direct", "vaccination", "buffer")
PATH_LABELS = ("Direct reopening", "Vaccination before reopening", "Buffer NPI, then reopening")

SURVIVAL_STEP_SIZE = 0.01
SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=SURVIVAL_STEP_SIZE)
INFECTION_AGE = np.arange(SURVIVAL.size, dtype=float) * SURVIVAL_STEP_SIZE
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}

SCREENING_RATE_CAP = 1.5
SCREENING_HAZARD_PER_RATE_DAY = 0.30
SCREENING_SURVIVAL_UNIT = np.exp(-SCREENING_HAZARD_PER_RATE_DAY * INFECTION_AGE)

VACCINE_EFFICACY = 0.90
REOPEN_RT_TARGET = 1.0
VACCINE_FEASIBILITY_TOLERANCE = 1e-7
VACCINE_SOLVER_OPTIONS = {"maxiter": 1000, "ftol": 1e-10, "disp": False}
RANDOM_SEED = 20260731

FEASIBILITY_TOLERANCE = 1e-9
BUFFER_RT_TOLERANCE = 1e-8
BUFFER_TIE_TOLERANCE_REPORTED = 1e-5
BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED = 1e-3
SHOW_FIGURES_INLINE = False

# Quick mode keeps the scientific model unchanged while reducing the grid and
# search effort. Set ASWD_NOTEBOOK_SAVE_QUICK=1 to write into a separate quick
# subdirectory without touching a completed full run.
QUICK_MODE = os.environ.get("ASWD_NOTEBOOK_QUICK", "0") == "1"
SAVE_QUICK_OUTPUTS = os.environ.get("ASWD_NOTEBOOK_SAVE_QUICK", "0") == "1"
NPI_FILTER = os.environ.get("ASWD_NPI_FILTER", "").strip()
OBJECTIVE_FILTER = os.environ.get("ASWD_OBJECTIVE_FILTER", "").strip()
SHARD_NAME = os.environ.get("ASWD_SHARD_NAME", "").strip()
study_r0_values = np.array([1.1, 10.0], dtype=float) if QUICK_MODE else TARGET_R0_VALUES
study_budget_fractions = np.array([0.0, 1.0], dtype=float) if QUICK_MODE else NPI_TOTAL_FRACTIONS
SAVE_OUTPUTS = (not QUICK_MODE) or SAVE_QUICK_OUTPUTS
if QUICK_MODE:
    OUTPUT_DIR = BASE_OUTPUT_DIR / "quick"
elif SHARD_NAME:
    OUTPUT_DIR = BASE_OUTPUT_DIR / "_shards" / SHARD_NAME
else:
    OUTPUT_DIR = BASE_OUTPUT_DIR

SHGO_ITERATIONS = 1 if QUICK_MODE else 4
SHGO_LOCAL_MAX_EVALUATIONS = 60 if QUICK_MODE else 300
DIRECT_FALLBACK_MAX_EVALUATIONS = 300 if QUICK_MODE else 2000
BUFFER_SOBOL_POWER = 2 if QUICK_MODE else 5
BUFFER_LOCAL_MAX_EVALUATIONS = 50 if QUICK_MODE else 180
VACCINE_RANDOM_STARTS = 1 if QUICK_MODE else 4


# %% [markdown]
# ## 2. Contact data, mortality, and YLL weights
#
# The model terminal vector contains cumulative infected fractions within each
# of eight age groups. Scalar outcomes are therefore linear scores of that
# vector. IFR and YLL are first constructed on the local WPP five-year groups
# and only then population-weighted into the eight model groups.

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
age_labels = tuple(data.age_labels)
expected_age_labels = ("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")
if setting_names != EXPECTED_SETTING_NAMES:
    raise RuntimeError(f"Expected setting order {EXPECTED_SETTING_NAMES}, found {setting_names}")
if age_labels != expected_age_labels:
    raise RuntimeError(f"Unexpected model age groups: {age_labels}")

population_counts = np.asarray(data.population_counts, dtype=float)
population_weights = np.asarray(data.populations, dtype=float)
total_population = float(population_counts.sum())
n_ages = len(age_labels)

SOURCE_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"])
SOURCE_AGE_MIDPOINTS = np.r_[np.arange(2.5, 100.0, 5.0), 100.0]
IFR_LOG10_INTERCEPT = -3.27
IFR_LOG10_AGE_SLOPE = 0.0524
IFR_VALID_AGE_RANGE = (5.0, 95.0)
IFR_SOURCE_DOI = "https://doi.org/10.1007/s10654-020-00698-1"

# Published five-year anchors from Table 1 / Table A of United States Life
# Tables, 2019, total population, both sexes. Linear interpolation is used at
# five-year population-band midpoints; the open 100+ band uses e_100.
LIFE_TABLE_ANCHOR_AGES = np.arange(0.0, 101.0, 5.0)
LIFE_TABLE_ANCHOR_YEARS = np.array(
    [78.8, 74.4, 69.4, 64.5, 59.6, 54.9, 50.2, 45.5, 40.9, 36.3, 31.8, 27.5, 23.5, 19.6, 15.9, 12.4, 9.3, 6.7, 4.6, 3.2, 2.2],
    dtype=float,
)
LIFE_TABLE_SOURCE = "Arias E, Xu JQ. United States Life Tables, 2019. NVSR 70(19), 2022."
LIFE_TABLE_PDF = "https://www.cdc.gov/nchs/data/nvsr/nvsr70/nvsr70-19.pdf"
LIFE_TABLE_XLSX = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Publications/NVSR/70-19/Table01.xlsx"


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


source_population_counts = load_wpp_population_counts(WPP_PATH, country_code=int(REGION), year=POPULATION_YEAR)
source_ifr_ages = np.clip(SOURCE_AGE_MIDPOINTS, *IFR_VALID_AGE_RANGE)
source_ifr = levin_ifr_fraction(source_ifr_ages)
source_remaining_life_years = np.interp(SOURCE_AGE_MIDPOINTS, LIFE_TABLE_ANCHOR_AGES, LIFE_TABLE_ANCHOR_YEARS)
source_yll_per_infection = source_ifr * source_remaining_life_years

source_to_model = np.zeros((len(SOURCE_AGE_LABELS), n_ages), dtype=float)
source_to_model[np.arange(14), np.arange(14) // 2] = 1.0
source_to_model[np.arange(14, 21), 7] = 1.0
aggregated_population_counts = source_to_model.T @ source_population_counts
age_group_ifr = source_to_model.T @ (source_population_counts * source_ifr) / aggregated_population_counts
age_group_yll_per_infection = source_to_model.T @ (source_population_counts * source_yll_per_infection) / aggregated_population_counts
age_group_yll_per_death = age_group_yll_per_infection / age_group_ifr

if not np.allclose(aggregated_population_counts, population_counts, atol=0.5, rtol=1e-12):
    raise RuntimeError("The WPP risk-weight aggregation population does not match the model population")
if np.any(age_group_ifr <= 0.0) or np.any(age_group_ifr >= 1.0):
    raise RuntimeError("Every aggregated IFR must lie strictly between zero and one")
if np.any(age_group_yll_per_infection <= 0.0):
    raise RuntimeError("Every aggregated expected YLL weight must be positive")


@dataclass(frozen=True)
class ObjectiveSpec:
    key: str
    label: str
    weights: np.ndarray
    report_scale: float
    report_unit: str

    def score(self, cumulative_state) -> float:
        return float(self.weights @ np.asarray(cumulative_state, dtype=float))

    def report(self, cumulative_state) -> float:
        return self.report_scale * self.score(cumulative_state)


OBJECTIVES = (
    ObjectiveSpec("infections", "Cumulative infections", population_weights.copy(), 100.0, "percent of population"),
    ObjectiveSpec("deaths", "Expected deaths", population_weights * age_group_ifr, 100000.0, "deaths per 100,000 population"),
    ObjectiveSpec("yll", "Expected years of life lost", population_weights * age_group_yll_per_infection, 100000.0, "YLL per 100,000 population"),
)
if OBJECTIVE_FILTER:
    OBJECTIVES = tuple(objective for objective in OBJECTIVES if objective.key == OBJECTIVE_FILTER)
    if not OBJECTIVES:
        raise ValueError(f"Unknown ASWD_OBJECTIVE_FILTER={OBJECTIVE_FILTER!r}")
OBJECTIVE_KEYS = tuple(objective.key for objective in OBJECTIVES)

source_age_risk_definition = pd.DataFrame(
    {
        "source_age_group": SOURCE_AGE_LABELS,
        "representative_age": SOURCE_AGE_MIDPOINTS,
        "ifr_evaluation_age": source_ifr_ages,
        "population_count_2015": source_population_counts,
        "model_age_group": [age_labels[int(np.argmax(row))] for row in source_to_model],
        "ifr_fraction": source_ifr,
        "remaining_life_expectancy_years": source_remaining_life_years,
        "expected_yll_per_infection": source_yll_per_infection,
    }
)
age_risk_definition = pd.DataFrame(
    {
        "model_age_group": age_labels,
        "population_count_2015": population_counts,
        "population_share": population_weights,
        "ifr_fraction": age_group_ifr,
        "expected_yll_per_infection": age_group_yll_per_infection,
        "expected_yll_per_death": age_group_yll_per_death,
    }
)
display(age_risk_definition)


# %% [markdown]
# ## 3. NPI adapters and normalized resource spaces
#
# A screening decision remains four-dimensional. The expansion vector is
# (theta_0, theta_0, theta_1, theta_1, theta_2, theta_2, theta_3, theta_3);
# the disease and contact model itself is never aggregated to four states.

# %%
setting_to_index = {name: index for index, name in enumerate(setting_names)}
home_index = setting_to_index["home"]
closable_names = ("school", "work", "other")
closable_indices = np.array([setting_to_index[name] for name in closable_names], dtype=int)
contact_volume_by_setting = np.einsum("i,sij->s", population_weights, data.contact_rates_by_setting)
closable_contact_volumes = contact_volume_by_setting[closable_indices]
if np.any(closable_contact_volumes <= 0.0):
    raise RuntimeError("Every closable setting must have positive baseline contact volume")

SCREENING_BAND_LABELS = ("0-19", "20-39", "40-59", "60+")
SCREENING_BAND_INDEX = np.repeat(np.arange(len(SCREENING_BAND_LABELS)), 2)
screening_band_population_weights = np.bincount(SCREENING_BAND_INDEX, weights=population_weights, minlength=4)


@dataclass(frozen=True)
class NpiSpec:
    key: str
    label: str
    control_labels: tuple[str, ...]
    upper_bounds: np.ndarray
    resource_weights: np.ndarray
    resource_unit: str
    total_axis_label: str

    @property
    def n_controls(self) -> int:
        return len(self.control_labels)

    @property
    def maximum_resource(self) -> float:
        return float(self.resource_weights @ self.upper_bounds)

    @property
    def open_policy(self) -> np.ndarray:
        return np.zeros(self.n_controls, dtype=float)


NPI_SPECS = (
    NpiSpec(
        key="closure",
        label="Setting closure",
        control_labels=closable_names,
        upper_bounds=np.ones(len(closable_names), dtype=float),
        resource_weights=closable_contact_volumes.copy(),
        resource_unit="contacts removed per person-day",
        total_axis_label="Closure NPI total / maximum closable contact volume",
    ),
    NpiSpec(
        key="screening",
        label="Four-band screening",
        control_labels=SCREENING_BAND_LABELS,
        upper_bounds=np.full(len(SCREENING_BAND_LABELS), SCREENING_RATE_CAP, dtype=float),
        resource_weights=screening_band_population_weights.copy(),
        resource_unit="population-weighted screening rate",
        total_axis_label="Screening NPI total / maximum population-weighted screening rate",
    ),
)
if NPI_FILTER:
    NPI_SPECS = tuple(spec for spec in NPI_SPECS if spec.key == NPI_FILTER)
    if not NPI_SPECS:
        raise ValueError(f"Unknown ASWD_NPI_FILTER={NPI_FILTER!r}")
NPI_KEYS = tuple(spec.key for spec in NPI_SPECS)


def expand_policy(spec: NpiSpec, policy) -> np.ndarray:
    """Map one reduced policy into the control vector required by its model."""
    reduced = np.asarray(policy, dtype=float).reshape(-1)
    if reduced.shape != (spec.n_controls,) or np.any(~np.isfinite(reduced)):
        raise ValueError(f"{spec.key} policy must be a finite length-{spec.n_controls} vector")
    if np.any(reduced < -FEASIBILITY_TOLERANCE) or np.any(reduced > spec.upper_bounds + FEASIBILITY_TOLERANCE):
        raise ValueError(f"{spec.key} policy is outside its bounds")
    reduced = np.clip(reduced, 0.0, spec.upper_bounds)
    if spec.key == "closure":
        full = np.zeros(len(setting_names), dtype=float)
        full[closable_indices] = reduced
        return full
    if spec.key == "screening":
        return reduced[SCREENING_BAND_INDEX]
    raise ValueError(f"Unknown NPI type: {spec.key}")


npi_definition_rows = []
for spec in NPI_SPECS:
    for control_index, control_label in enumerate(spec.control_labels):
        npi_definition_rows.append(
            {
                "npi": spec.key,
                "npi_label": spec.label,
                "control": control_label,
                "upper_bound": spec.upper_bounds[control_index],
                "resource_weight": spec.resource_weights[control_index],
                "maximum_total_resource": spec.maximum_resource,
                "resource_unit": spec.resource_unit,
                "budget_comparability_note": "Fractions are comparable only within an NPI family",
            }
        )
npi_definition = pd.DataFrame(npi_definition_rows)
display(npi_definition)


# %% [markdown]
# ## 4. Model contexts and cached path evaluators

# %%
@dataclass(frozen=True)
class ModelContext:
    target_r0: float
    achieved_r0: float
    model: object
    initial_state: object
    open_parameters: object
    terminal_open_parameters: object


def build_model(spec: NpiSpec, k: float):
    """Build one NPI-specific model with an identical all-open baseline."""
    common = {
        "i0": INITIAL_INFECTION,
        "contact_rates_by_setting": data.contact_rates_by_setting,
        "population_counts": population_counts,
        "age_labels": age_labels,
        "region_name": data.region_name,
        "k": k,
        "srv_inf": SURVIVAL,
        "srv_rem": SURVIVAL,
    }
    if spec.key == "closure":
        return nm_sir_age_region_closure(**common)
    if spec.key == "screening":
        return nm_sir_age_region_screening(**common, srv_screening_unit=SCREENING_SURVIVAL_UNIT)
    raise ValueError(f"Unknown NPI type: {spec.key}")


def open_reproduction_number(model) -> float:
    """Return the all-open or unscreened spectral-radius R0."""
    return effective_reproduction_number(np.ones(n_ages), model.get_attr("totmat"), model.get_attr("lambda_eff"))


r0_at_k1_by_npi = {}
for spec in NPI_SPECS:
    r0_at_k1_by_npi[spec.key] = open_reproduction_number(build_model(spec, k=1.0))
reference_r0_at_k1 = next(iter(r0_at_k1_by_npi.values()))
if not np.allclose(tuple(r0_at_k1_by_npi.values()), reference_r0_at_k1, atol=1e-12, rtol=1e-12):
    raise RuntimeError("The two NPI models do not share an identical all-open R0")


def build_context(spec: NpiSpec, target_r0: float) -> ModelContext:
    """Build and verify one calibrated model context."""
    k = float(target_r0 / r0_at_k1_by_npi[spec.key])
    model = build_model(spec, k=k)
    achieved_r0 = open_reproduction_number(model)
    if not np.isclose(achieved_r0, target_r0, atol=1e-10, rtol=1e-10):
        raise RuntimeError(f"R0 calibration failed for {spec.key} at target {target_r0}")
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    return ModelContext(
        target_r0=float(target_r0),
        achieved_r0=float(achieved_r0),
        model=model,
        initial_state=initial_state,
        open_parameters=open_parameters,
        terminal_open_parameters=final_state_parameters_after_terminal(open_parameters),
    )


def predict_policy_sequence(spec: NpiSpec, context: ModelContext, initial_state, open_parameters, policies):
    """Run an ordered sequence of reduced NPI policies."""
    expanded = tuple(expand_policy(spec, policy) for policy in policies)
    if spec.key == "closure":
        return predict_age_region_closure_final_states(context.model, initial_state, open_parameters, expanded, **PREDICTION_KWARGS)
    return predict_screening_final_states(context.model, initial_state, open_parameters, expanded, **PREDICTION_KWARGS)


def policy_cache_key(policy) -> tuple[float, ...]:
    return tuple(np.round(np.asarray(policy, dtype=float), decimals=12))


def deterministic_vaccine_seed(spec: NpiSpec, first_cumulative) -> int:
    """Derive a shard-invariant RNG seed from the NPI family and first state."""
    rounded_state = np.round(np.asarray(first_cumulative, dtype="<f8"), decimals=11)
    digest = hashlib.sha256()
    digest.update(str(RANDOM_SEED).encode("ascii"))
    digest.update(spec.key.encode("ascii"))
    digest.update(rounded_state.tobytes())
    return int.from_bytes(digest.digest()[:4], byteorder="little", signed=False)


def build_initial_policy_evaluator(spec: NpiSpec, context: ModelContext):
    """Cache eight-age first-terminal and reopened states by reduced policy."""
    cache = {}

    def evaluate(policy):
        reduced = np.asarray(policy, dtype=float).reshape(-1)
        key = policy_cache_key(reduced)
        if key not in cache:
            result = predict_policy_sequence(spec, context, context.initial_state, context.open_parameters, (reduced, spec.open_policy))
            first = np.asarray(result.cumulative[0], dtype=float)
            final = np.asarray(result.final, dtype=float)
            if np.any(first < -1e-10) or np.any(final > 1.0 + 1e-10) or np.any(final < first - 1e-9):
                raise RuntimeError("An initial-policy terminal state violates cumulative-state bounds")
            susceptible_after_first = np.asarray(context.initial_state.total, dtype=float) - first
            reopen_rt = effective_reproduction_number(
                susceptible_after_first,
                context.open_parameters.transmission_matrix,
                context.open_parameters.effective_infectiousness,
            )
            cache[key] = {"first": first, "final": final, "reopen_rt": float(reopen_rt)}
        return cache[key]

    return evaluate, cache


# %% [markdown]
# ## 5. Generic exact-budget search
#
# Both NPI families use the same capped-simplex constraint
# resource_weights @ policy = target. The unit-cube map below satisfies the
# equality exactly and reduces the search dimension from d to d-1.

# %%
def policy_from_unit_cube(spec: NpiSpec, unit_point, target_resource: float) -> np.ndarray:
    """Map a unit cube onto one exactly feasible capped-simplex surface."""
    unit = np.clip(np.asarray(unit_point, dtype=float).reshape(-1), 0.0, 1.0)
    if unit.shape != (spec.n_controls - 1,):
        raise ValueError("unit_point has the wrong dimension")
    capacities = spec.resource_weights * spec.upper_bounds
    contributions = np.zeros(spec.n_controls, dtype=float)
    remaining = float(target_resource)
    for index in range(spec.n_controls - 1):
        future_capacity = float(capacities[index + 1 :].sum())
        lower = max(0.0, remaining - future_capacity)
        upper = min(float(capacities[index]), remaining)
        contributions[index] = lower + unit[index] * (upper - lower)
        remaining -= contributions[index]
    contributions[-1] = remaining
    return np.clip(contributions / spec.resource_weights, 0.0, spec.upper_bounds)


def feasible_budget_vertices(spec: NpiSpec, target_resource: float) -> tuple[np.ndarray, ...]:
    """Enumerate box-plane intersection vertices for one fixed resource."""
    vertices = []
    for solved_index in range(spec.n_controls):
        fixed_indices = np.array([index for index in range(spec.n_controls) if index != solved_index], dtype=int)
        for binary_values in product((0.0, 1.0), repeat=spec.n_controls - 1):
            policy = np.zeros(spec.n_controls, dtype=float)
            policy[fixed_indices] = spec.upper_bounds[fixed_indices] * np.asarray(binary_values, dtype=float)
            remaining = target_resource - float(spec.resource_weights[fixed_indices] @ policy[fixed_indices])
            policy[solved_index] = remaining / spec.resource_weights[solved_index]
            if np.any(policy < -FEASIBILITY_TOLERANCE) or np.any(policy > spec.upper_bounds + FEASIBILITY_TOLERANCE):
                continue
            policy = np.clip(policy, 0.0, spec.upper_bounds)
            if not any(np.allclose(policy, existing, atol=1e-12, rtol=0.0) for existing in vertices):
                vertices.append(policy)
    return tuple(vertices)


def optimize_fixed_budget(spec: NpiSpec, evaluate, objective: ObjectiveSpec, phase: str, budget_fraction: float) -> dict:
    """Search a first-terminal or reopened outcome on an exact resource surface."""
    if phase not in ("first", "final"):
        raise ValueError("phase must be first or final")
    target_resource = float(budget_fraction * spec.maximum_resource)
    if np.isclose(budget_fraction, 0.0, atol=FEASIBILITY_TOLERANCE, rtol=0.0):
        policy = spec.open_policy
        return {
            "policy": policy,
            "value": objective.score(evaluate(policy)[phase]),
            "source": "unique zero-budget endpoint",
            "success": True,
            "nfev": 1,
            "message": "No resource has one feasible policy",
            "budget_residual": 0.0,
        }
    if np.isclose(budget_fraction, 1.0, atol=FEASIBILITY_TOLERANCE, rtol=0.0):
        policy = spec.upper_bounds.copy()
        return {
            "policy": policy,
            "value": objective.score(evaluate(policy)[phase]),
            "source": "unique maximum-budget endpoint",
            "success": True,
            "nfev": 1,
            "message": "Maximum resource has one feasible policy",
            "budget_residual": 0.0,
        }

    candidates = {}

    def add_candidate(source: str, candidate) -> None:
        policy = np.asarray(candidate, dtype=float).reshape(-1)
        if policy.shape != (spec.n_controls,) or np.any(~np.isfinite(policy)):
            return
        policy = np.clip(policy, 0.0, spec.upper_bounds)
        residual = float(spec.resource_weights @ policy - target_resource)
        if abs(residual) <= FEASIBILITY_TOLERANCE:
            candidates.setdefault(policy_cache_key(policy), []).append(source)

    add_candidate("uniform", budget_fraction * spec.upper_bounds)
    for vertex in feasible_budget_vertices(spec, target_resource):
        add_candidate("vertex", vertex)

    unit_bounds = Bounds(np.zeros(spec.n_controls - 1), np.ones(spec.n_controls - 1))

    def objective_function(unit_point) -> float:
        policy = policy_from_unit_cube(spec, unit_point, target_resource)
        return objective.score(evaluate(policy)[phase])

    shgo_success = False
    shgo_message = "not run"
    shgo_nfev = 0
    try:
        result = shgo(
            objective_function,
            unit_bounds,
            iters=SHGO_ITERATIONS,
            sampling_method="simplicial",
            minimizer_kwargs={
                "method": "COBYQA",
                "bounds": unit_bounds,
                "options": {"maxfev": SHGO_LOCAL_MAX_EVALUATIONS, "final_tr_radius": 1e-6},
            },
        )
        shgo_success = bool(result.success)
        shgo_message = str(result.message)
        shgo_nfev = int(result.nfev)
        points = getattr(result, "xl", None)
        if points is None and result.x is not None:
            points = np.asarray(result.x, dtype=float)[None, :]
        if points is not None:
            for point in np.atleast_2d(points):
                add_candidate("SHGO", policy_from_unit_cube(spec, point, target_resource))
    except (RuntimeError, ValueError, FloatingPointError) as error:
        shgo_message = f"{type(error).__name__}: {error}"

    direct_success = False
    direct_message = "not needed"
    direct_nfev = 0
    if not shgo_success:
        try:
            result = direct(
                objective_function,
                unit_bounds,
                locally_biased=False,
                eps=1e-4,
                maxfun=DIRECT_FALLBACK_MAX_EVALUATIONS,
                maxiter=DIRECT_FALLBACK_MAX_EVALUATIONS,
                len_tol=1e-3,
            )
            direct_success = bool(result.success)
            direct_message = str(result.message)
            direct_nfev = int(result.nfev)
            add_candidate("DIRECT fallback", policy_from_unit_cube(spec, result.x, target_resource))
        except (RuntimeError, ValueError, FloatingPointError) as error:
            direct_message = f"{type(error).__name__}: {error}"

    scored = []
    for key, sources in candidates.items():
        policy = np.asarray(key, dtype=float)
        scored.append((objective.score(evaluate(policy)[phase]), " + ".join(sources), policy))
    if not scored:
        raise RuntimeError(f"No feasible {spec.key} fixed-budget candidate was produced")
    value, source, policy = min(scored, key=lambda item: item[0])
    residual = float(spec.resource_weights @ policy - target_resource)
    if abs(residual) > FEASIBILITY_TOLERANCE:
        raise RuntimeError("The selected fixed-budget policy violates its resource equality")
    return {
        "policy": policy.copy(),
        "value": float(value),
        "source": source,
        "success": shgo_success or direct_success,
        "nfev": shgo_nfev + direct_nfev,
        "message": f"SHGO: {shgo_message}; DIRECT: {direct_message}",
        "budget_residual": residual,
    }


# %% [markdown]
# ## 6. Vaccination and buffer subproblems
#
# Coverage is the fraction of each model age group represented by vaccine
# doses. The model applies efficacy times coverage directly to susceptibility,
# so this is a susceptible-targeted coverage equivalent. Once the optimized
# allocation makes complete reopening subcritical, the plotted vaccination
# outcome is the first terminal disease burden: the deterministic framework
# does not count vanishing minor chains after reintroduction.
#
# The buffer is unconstrained in total resource but retains the same control
# family as the first-stage NPI. Zero buffer is always a candidate, and
# resource is only a secondary tie-break among numerically tied final outcomes.

# %%
vaccine_efficacy_by_age = np.full(n_ages, VACCINE_EFFICACY, dtype=float)


def vaccine_rt(coverage, susceptible, transmission_matrix, effective_infectiousness) -> float:
    """Return complete-reopening R_eff after one vaccine allocation."""
    return reproduction_number_after_prevaccination(
        coverage,
        vaccine_efficacy_by_age,
        susceptible=susceptible,
        transmission_matrix=transmission_matrix,
        effective_infectiousness=effective_infectiousness,
    )


def move_vaccine_candidate_to_feasibility(candidate, upper_bounds, susceptible, transmission_matrix, effective_infectiousness) -> np.ndarray:
    """Move one bounded coverage vector toward the feasible upper-bound point."""
    candidate = np.asarray(candidate, dtype=float)
    if vaccine_rt(candidate, susceptible, transmission_matrix, effective_infectiousness) <= REOPEN_RT_TARGET:
        return candidate.copy()
    lower_scale = 0.0
    upper_scale = 1.0
    for _ in range(80):
        middle_scale = 0.5 * (lower_scale + upper_scale)
        middle = candidate + middle_scale * (upper_bounds - candidate)
        if vaccine_rt(middle, susceptible, transmission_matrix, effective_infectiousness) <= REOPEN_RT_TARGET:
            upper_scale = middle_scale
        else:
            lower_scale = middle_scale
    return candidate + upper_scale * (upper_bounds - candidate)


def solve_minimum_vaccine(susceptible, transmission_matrix, effective_infectiousness, seed: int) -> dict:
    """Find the best validated minimum population-weighted coverage for R_eff <= 1."""
    susceptible = np.asarray(susceptible, dtype=float)
    upper_bounds = prevaccination_coverage_upper_bounds(susceptible, vaccine_efficacy_by_age)
    rt_before = effective_reproduction_number(susceptible, transmission_matrix, effective_infectiousness)
    if rt_before <= REOPEN_RT_TARGET + 1e-12:
        return {
            "coverage": np.zeros(n_ages, dtype=float),
            "total": 0.0,
            "rt_before": float(rt_before),
            "rt_after": float(rt_before),
            "status": "not_required",
            "best_start": "zero",
            "valid_runs": 0,
            "objective_spread": 0.0,
            "used_gradient": True,
        }

    rt_at_upper = vaccine_rt(upper_bounds, susceptible, transmission_matrix, effective_infectiousness)
    if rt_at_upper > REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE:
        return {
            "coverage": np.full(n_ages, np.nan),
            "total": np.nan,
            "rt_before": float(rt_before),
            "rt_after": float(rt_at_upper),
            "status": "infeasible_at_bounds",
            "best_start": "none",
            "valid_runs": 0,
            "objective_spread": np.nan,
            "used_gradient": False,
        }

    radial_start = move_vaccine_candidate_to_feasibility(
        np.zeros(n_ages),
        upper_bounds,
        susceptible,
        transmission_matrix,
        effective_infectiousness,
    )
    rng = np.random.default_rng(seed)
    random_starts = tuple(
        (
            f"random feasible {start_index + 1}",
            move_vaccine_candidate_to_feasibility(
                upper_bounds * rng.random(n_ages),
                upper_bounds,
                susceptible,
                transmission_matrix,
                effective_infectiousness,
            ),
        )
        for start_index in range(VACCINE_RANDOM_STARTS)
    )
    starts = (
        ("radial feasible", radial_start),
        ("full upper bounds", upper_bounds),
        ("zero", np.zeros(n_ages, dtype=float)),
        *random_starts,
    )
    last_error = None

    for use_gradient in (True, False):
        try:
            problem = build_rt_target_prevaccination_problem(
                vaccine_efficacy_by_age,
                susceptible=susceptible,
                transmission_matrix=transmission_matrix,
                effective_infectiousness=effective_infectiousness,
                populations=population_weights,
                rt_target=REOPEN_RT_TARGET,
                initial=radial_start,
                use_gradient=use_gradient,
            )
            lower = np.array([bound[0] for bound in problem.bounds], dtype=float)
            upper = np.array([bound[1] for bound in problem.bounds], dtype=float)

            def result_is_valid(result) -> bool:
                solution = np.asarray(result.solution, dtype=float)
                if solution.shape != (n_ages,) or np.any(solution < lower - 1e-8) or np.any(solution > upper + 1e-8):
                    return False
                rt_after = vaccine_rt(solution, susceptible, transmission_matrix, effective_infectiousness)
                return rt_after <= REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE

            multistart = minimize_multistart(
                problem,
                starts,
                optimizer=minimize_problem,
                result_validator=result_is_valid,
                method="SLSQP",
                tol=1e-10,
                options=VACCINE_SOLVER_OPTIONS,
            )
            solution = np.asarray(multistart.best_result.solution, dtype=float)
            valid_scores = np.asarray([run.score for run in multistart.runs if run.valid], dtype=float)
            return {
                "coverage": solution,
                "total": total_prevaccination(solution, population_weights),
                "rt_before": float(rt_before),
                "rt_after": vaccine_rt(solution, susceptible, transmission_matrix, effective_infectiousness),
                "status": "optimized",
                "best_start": multistart.best_name,
                "valid_runs": int(valid_scores.size),
                "objective_spread": float(valid_scores.max() - valid_scores.min()),
                "used_gradient": use_gradient,
            }
        except (RuntimeError, ValueError) as error:
            last_error = error
    raise RuntimeError(f"Minimum-vaccine optimization failed with and without the analytic gradient: {last_error}")


def build_buffer_evaluator(spec: NpiSpec, context: ModelContext, first_cumulative, direct_reopened_cumulative):
    """Cache buffer-terminal and post-buffer reopened states by reduced policy."""
    first_cumulative = np.asarray(first_cumulative, dtype=float)
    direct_reopened_cumulative = np.asarray(direct_reopened_cumulative, dtype=float)
    state_after_first = epidemic_state_after_terminal(context.initial_state, first_cumulative)
    cache = {}

    def evaluate(policy):
        reduced = np.clip(np.asarray(policy, dtype=float).reshape(-1), 0.0, spec.upper_bounds)
        if reduced.shape != (spec.n_controls,):
            raise ValueError("buffer policy has the wrong dimension")
        key = policy_cache_key(reduced)
        if key not in cache:
            if np.allclose(reduced, 0.0, atol=1e-14, rtol=0.0):
                buffer_state = direct_reopened_cumulative.copy()
                final_state = direct_reopened_cumulative.copy()
            else:
                result = predict_policy_sequence(
                    spec,
                    context,
                    state_after_first,
                    context.terminal_open_parameters,
                    (reduced, spec.open_policy),
                )
                buffer_state = np.asarray(result.cumulative[0], dtype=float)
                final_state = np.asarray(result.final, dtype=float)
            susceptible_after_buffer = np.asarray(state_after_first.total, dtype=float) - buffer_state
            reopen_rt = effective_reproduction_number(
                susceptible_after_buffer,
                context.open_parameters.transmission_matrix,
                context.open_parameters.effective_infectiousness,
            )
            if np.any(buffer_state < first_cumulative - 1e-9) or np.any(final_state < buffer_state - 1e-9):
                raise RuntimeError("A buffer sequence violates cumulative-state ordering")
            cache[key] = {
                "buffer": buffer_state,
                "final": final_state,
                "reopen_rt": float(reopen_rt),
            }
        return cache[key]

    return evaluate, cache


def optimize_buffer_policy(spec: NpiSpec, evaluate, objective: ObjectiveSpec, first_policy, reopen_rt_after_first: float, warm_starts=()) -> dict:
    """Search the unconstrained same-family buffer policy box."""
    zero = spec.open_policy
    if reopen_rt_after_first <= REOPEN_RT_TARGET + BUFFER_RT_TOLERANCE:
        outcome = evaluate(zero)
        return {
            "policy": zero,
            "buffer_state": outcome["buffer"],
            "final_state": outcome["final"],
            "reopen_rt": outcome["reopen_rt"],
            "resource_fraction": 0.0,
            "value": objective.score(outcome["final"]),
            "source": "not required: direct reopening is subcritical",
            "status": "not_required",
            "candidate_count": 1,
            "threshold_root_count": 0,
            "local_successes": 0,
            "strict_best_value": objective.score(outcome["final"]),
            "near_resource_fraction_low": 0.0,
            "near_resource_fraction_high": 0.0,
        }

    candidates = {}

    def add_candidate(source: str, candidate) -> None:
        policy = np.asarray(candidate, dtype=float).reshape(-1)
        if policy.shape == (spec.n_controls,) and np.all(np.isfinite(policy)):
            policy = np.clip(policy, 0.0, spec.upper_bounds)
            candidates.setdefault(policy_cache_key(policy), []).append(source)

    add_candidate("zero", zero)
    add_candidate("full bounds", spec.upper_bounds)
    add_candidate("first-stage policy", first_policy)
    for fraction in (0.25, 0.50, 0.75):
        add_candidate(f"uniform {fraction:.2f}", fraction * spec.upper_bounds)
    sobol_design = qmc.Sobol(d=spec.n_controls, scramble=False).random_base2(m=BUFFER_SOBOL_POWER)
    for design_index, point in enumerate(sobol_design):
        add_candidate(f"Sobol {design_index + 1}", point * spec.upper_bounds)
    for warm_index, warm_start in enumerate(warm_starts):
        add_candidate(f"neighbor warm {warm_index + 1}", warm_start)

    normalized_directions = np.vstack((np.eye(spec.n_controls), np.ones((1, spec.n_controls))))
    threshold_roots = []
    for direction_index, direction in enumerate(normalized_directions):
        ray_end = direction * spec.upper_bounds
        lower_value = evaluate(zero)["reopen_rt"] - REOPEN_RT_TARGET
        upper_value = evaluate(ray_end)["reopen_rt"] - REOPEN_RT_TARGET
        if abs(lower_value) <= BUFFER_RT_TOLERANCE:
            root = zero.copy()
        elif abs(upper_value) <= BUFFER_RT_TOLERANCE:
            root = ray_end
        elif lower_value * upper_value < 0.0:
            try:
                scale = brentq(
                    lambda value: evaluate(value * ray_end)["reopen_rt"] - REOPEN_RT_TARGET,
                    0.0,
                    1.0,
                    xtol=1e-9,
                    rtol=1e-10,
                    maxiter=100,
                )
                root = scale * ray_end
            except (RuntimeError, ValueError):
                continue
        else:
            continue
        threshold_roots.append(root)
        add_candidate(f"R_eff threshold ray {direction_index + 1}", root)

    def policy_score(policy) -> float:
        return objective.score(evaluate(policy)["final"])

    preliminary = sorted(
        ((policy_score(np.asarray(key, dtype=float)), np.asarray(key, dtype=float)) for key in candidates),
        key=lambda item: item[0],
    )
    local_successes = 0
    for local_index, (_, start) in enumerate(preliminary[:2]):
        method = "SLSQP" if local_index == 0 else "COBYQA"
        options = (
            {"maxiter": BUFFER_LOCAL_MAX_EVALUATIONS, "ftol": 1e-10, "disp": False}
            if method == "SLSQP"
            else {"maxfev": BUFFER_LOCAL_MAX_EVALUATIONS, "initial_tr_radius": 0.15, "final_tr_radius": 1e-6, "disp": False}
        )
        try:
            result = minimize(
                policy_score,
                x0=start,
                method=method,
                bounds=Bounds(np.zeros(spec.n_controls), spec.upper_bounds),
                options=options,
            )
        except (RuntimeError, ValueError):
            continue
        if np.all(np.isfinite(result.x)):
            local_successes += int(bool(result.success))
            add_candidate(f"{method} polish {local_index + 1}", result.x)

    scored = []
    for key, sources in candidates.items():
        policy = np.asarray(key, dtype=float)
        outcome = evaluate(policy)
        scored.append(
            {
                "policy": policy,
                "buffer_state": outcome["buffer"],
                "final_state": outcome["final"],
                "reopen_rt": outcome["reopen_rt"],
                "resource_fraction": float(spec.resource_weights @ policy / spec.maximum_resource),
                "value": objective.score(outcome["final"]),
                "source": " + ".join(sources),
            }
        )
    strict_best = min(candidate["value"] for candidate in scored)
    raw_tolerance = BUFFER_TIE_TOLERANCE_REPORTED / objective.report_scale
    tied = [candidate for candidate in scored if candidate["value"] <= strict_best + raw_tolerance]
    selected = min(tied, key=lambda candidate: (candidate["resource_fraction"], candidate["value"]))
    near_raw_tolerance = BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED / objective.report_scale
    near = [candidate for candidate in scored if candidate["value"] <= strict_best + near_raw_tolerance]
    selected.update(
        {
            "status": "best_validated" if local_successes > 0 else "candidate_only",
            "candidate_count": len(scored),
            "threshold_root_count": len(threshold_roots),
            "local_successes": local_successes,
            "strict_best_value": float(strict_best),
            "near_resource_fraction_low": float(min(candidate["resource_fraction"] for candidate in near)),
            "near_resource_fraction_high": float(max(candidate["resource_fraction"] for candidate in near)),
        }
    )
    return selected


# %% [markdown]
# ## 7. Run the unified grid
#
# The caches store eight-age terminal states, not objective scalars. This lets
# all three objectives cross-evaluate every optimized policy without rerunning
# the epidemic model.

# %%
n_npi = len(NPI_SPECS)
n_objectives = len(OBJECTIVES)
n_paths = len(PATH_KEYS)
n_r0 = len(study_r0_values)
n_budget = len(study_budget_fractions)
max_controls = max(spec.n_controls for spec in NPI_SPECS)

# Policy-origin index 0 is first-terminal-optimal and index 1 is direct-path-optimal.
POLICY_ORIGIN_KEYS = ("first_wave", "direct")
first_stage_policies = np.full((n_npi, n_objectives, 2, n_r0, n_budget, max_controls), np.nan)
first_stage_first_states = np.full((n_npi, n_objectives, 2, n_r0, n_budget, n_ages), np.nan)
first_stage_reopened_states = np.full_like(first_stage_first_states, np.nan)
path_states = np.full((n_npi, n_objectives, n_paths, n_r0, n_budget, n_ages), np.nan)

vaccine_coverages = np.full((n_npi, n_objectives, n_r0, n_budget, n_ages), np.nan)
vaccine_totals = np.full((n_npi, n_objectives, n_r0, n_budget), np.nan)
vaccine_rt_before = np.full_like(vaccine_totals, np.nan)
vaccine_rt_after = np.full_like(vaccine_totals, np.nan)

buffer_policies = np.full((n_npi, n_objectives, n_r0, n_budget, max_controls), np.nan)
buffer_terminal_states = np.full((n_npi, n_objectives, n_r0, n_budget, n_ages), np.nan)
buffer_resource_fractions = np.full((n_npi, n_objectives, n_r0, n_budget), np.nan)
buffer_reopen_rt = np.full_like(buffer_resource_fractions, np.nan)
buffer_strict_best_values = np.full_like(buffer_resource_fractions, np.nan)
buffer_near_resource_low = np.full_like(buffer_resource_fractions, np.nan)
buffer_near_resource_high = np.full_like(buffer_resource_fractions, np.nan)
achieved_r0_values = np.full((n_npi, n_r0), np.nan)

fixed_optimizer_rows = []
vaccine_optimizer_rows = []
buffer_optimizer_rows = []

for r0_index, target_r0 in enumerate(study_r0_values):
    for npi_index, spec in enumerate(NPI_SPECS):
        context = build_context(spec, float(target_r0))
        achieved_r0_values[npi_index, r0_index] = context.achieved_r0
        evaluate_initial, initial_cache = build_initial_policy_evaluator(spec, context)
        vaccine_cache = {}

        for budget_index, budget_fraction in enumerate(study_budget_fractions):
            for objective_index, objective in enumerate(OBJECTIVES):
                first_solution = optimize_fixed_budget(spec, evaluate_initial, objective, "first", float(budget_fraction))
                direct_solution = optimize_fixed_budget(spec, evaluate_initial, objective, "final", float(budget_fraction))
                first_record = evaluate_initial(first_solution["policy"])
                direct_record = evaluate_initial(direct_solution["policy"])

                control_slice = slice(0, spec.n_controls)
                first_stage_policies[npi_index, objective_index, 0, r0_index, budget_index, control_slice] = first_solution["policy"]
                first_stage_policies[npi_index, objective_index, 1, r0_index, budget_index, control_slice] = direct_solution["policy"]
                first_stage_first_states[npi_index, objective_index, 0, r0_index, budget_index] = first_record["first"]
                first_stage_first_states[npi_index, objective_index, 1, r0_index, budget_index] = direct_record["first"]
                first_stage_reopened_states[npi_index, objective_index, 0, r0_index, budget_index] = first_record["final"]
                first_stage_reopened_states[npi_index, objective_index, 1, r0_index, budget_index] = direct_record["final"]

                path_states[npi_index, objective_index, 0, r0_index, budget_index] = direct_record["final"]
                path_states[npi_index, objective_index, 1, r0_index, budget_index] = first_record["first"]

                for origin, solution in (("first_wave", first_solution), ("direct", direct_solution)):
                    fixed_optimizer_rows.append(
                        {
                            "npi": spec.key,
                            "policy_origin": origin,
                            "policy_origin_objective": objective.key,
                            "target_r0": target_r0,
                            "achieved_r0": context.achieved_r0,
                            "budget_fraction": budget_fraction,
                            "source": solution["source"],
                            "success": solution["success"],
                            "nfev": solution["nfev"],
                            "objective_raw": solution["value"],
                            "objective_reported": objective.report_scale * solution["value"],
                            "objective_unit": objective.report_unit,
                            "budget_residual": solution["budget_residual"],
                            "message": solution["message"],
                            "unique_initial_policy_evaluations_so_far": len(initial_cache),
                        }
                    )

                first_state_key = tuple(np.round(first_record["first"], decimals=11))
                if first_state_key not in vaccine_cache:
                    susceptible_after_first = np.asarray(context.initial_state.total, dtype=float) - first_record["first"]
                    vaccine_cache[first_state_key] = solve_minimum_vaccine(
                        susceptible_after_first,
                        context.open_parameters.transmission_matrix,
                        context.open_parameters.effective_infectiousness,
                        seed=deterministic_vaccine_seed(spec, first_record["first"]),
                    )
                vaccine_solution = vaccine_cache[first_state_key]
                if vaccine_solution["status"] == "infeasible_at_bounds":
                    raise RuntimeError(f"Vaccination cannot reach R_eff <= 1 for {spec.key}, R0={target_r0}, budget={budget_fraction}")
                vaccine_coverages[npi_index, objective_index, r0_index, budget_index] = vaccine_solution["coverage"]
                vaccine_totals[npi_index, objective_index, r0_index, budget_index] = vaccine_solution["total"]
                vaccine_rt_before[npi_index, objective_index, r0_index, budget_index] = vaccine_solution["rt_before"]
                vaccine_rt_after[npi_index, objective_index, r0_index, budget_index] = vaccine_solution["rt_after"]
                vaccine_optimizer_rows.append(
                    {
                        "npi": spec.key,
                        "policy_origin_objective": objective.key,
                        "target_r0": target_r0,
                        "budget_fraction": budget_fraction,
                        "status": vaccine_solution["status"],
                        "best_start": vaccine_solution["best_start"],
                        "valid_runs": vaccine_solution["valid_runs"],
                        "objective_spread": vaccine_solution["objective_spread"],
                        "used_analytic_gradient": vaccine_solution["used_gradient"],
                        "total_population_weighted_coverage": vaccine_solution["total"],
                        "reopen_rt_before": vaccine_solution["rt_before"],
                        "reopen_rt_after": vaccine_solution["rt_after"],
                    }
                )

                evaluate_buffer, buffer_cache = build_buffer_evaluator(spec, context, first_record["first"], first_record["final"])
                warm_starts = []
                if budget_index > 0:
                    previous = buffer_policies[npi_index, objective_index, r0_index, budget_index - 1, control_slice]
                    if np.all(np.isfinite(previous)):
                        warm_starts.append(previous)
                if r0_index > 0:
                    previous = buffer_policies[npi_index, objective_index, r0_index - 1, budget_index, control_slice]
                    if np.all(np.isfinite(previous)):
                        warm_starts.append(previous)
                buffer_solution = optimize_buffer_policy(
                    spec,
                    evaluate_buffer,
                    objective,
                    first_solution["policy"],
                    first_record["reopen_rt"],
                    warm_starts=warm_starts,
                )
                buffer_policies[npi_index, objective_index, r0_index, budget_index, control_slice] = buffer_solution["policy"]
                buffer_terminal_states[npi_index, objective_index, r0_index, budget_index] = buffer_solution["buffer_state"]
                buffer_resource_fractions[npi_index, objective_index, r0_index, budget_index] = buffer_solution["resource_fraction"]
                buffer_reopen_rt[npi_index, objective_index, r0_index, budget_index] = buffer_solution["reopen_rt"]
                buffer_strict_best_values[npi_index, objective_index, r0_index, budget_index] = buffer_solution["strict_best_value"]
                buffer_near_resource_low[npi_index, objective_index, r0_index, budget_index] = buffer_solution["near_resource_fraction_low"]
                buffer_near_resource_high[npi_index, objective_index, r0_index, budget_index] = buffer_solution["near_resource_fraction_high"]
                path_states[npi_index, objective_index, 2, r0_index, budget_index] = buffer_solution["final_state"]
                buffer_optimizer_rows.append(
                    {
                        "npi": spec.key,
                        "policy_origin_objective": objective.key,
                        "target_r0": target_r0,
                        "budget_fraction": budget_fraction,
                        "status": buffer_solution["status"],
                        "source": buffer_solution["source"],
                        "candidate_count": buffer_solution["candidate_count"],
                        "threshold_root_count": buffer_solution["threshold_root_count"],
                        "local_successes": buffer_solution["local_successes"],
                        "unique_buffer_evaluations": len(buffer_cache),
                        "objective_raw": buffer_solution["value"],
                        "objective_reported": objective.report_scale * buffer_solution["value"],
                        "objective_unit": objective.report_unit,
                        "resource_fraction_of_family_maximum": buffer_solution["resource_fraction"],
                        "near_resource_fraction_low": buffer_solution["near_resource_fraction_low"],
                        "near_resource_fraction_high": buffer_solution["near_resource_fraction_high"],
                        "near_optimal_tolerance_reported": BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED,
                        "complete_reopening_rt_after_buffer": buffer_solution["reopen_rt"],
                    }
                )

        print(
            f"Completed {spec.key} at R0 {target_r0:.3f}: "
            f"{len(initial_cache)} unique initial policies, {len(vaccine_cache)} unique vaccine states"
        )

if np.any(~np.isfinite(path_states)):
    raise RuntimeError("At least one path state was not populated")
if np.any(path_states < -1e-9) or np.any(path_states > 1.0 + 1e-9):
    raise RuntimeError("A path state lies outside [0, 1]")
if np.any(vaccine_rt_after > REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE):
    raise RuntimeError("A vaccination solution violates the reopening R_eff target")
if np.any(buffer_resource_fractions < -1e-10) or np.any(buffer_resource_fractions > 1.0 + 1e-10):
    raise RuntimeError("A buffer resource fraction lies outside [0, 1]")
if np.any(buffer_terminal_states < first_stage_first_states[:, :, 0] - 1e-9):
    raise RuntimeError("A buffer terminal state precedes its first-stage terminal state")
for npi_index in range(n_npi):
    for objective_index, objective in enumerate(OBJECTIVES):
        first_opt_direct = np.einsum(
            "rba,a->rb",
            first_stage_reopened_states[npi_index, objective_index, 0],
            objective.weights,
        )
        post_buffer = np.einsum(
            "rba,a->rb",
            path_states[npi_index, objective_index, 2],
            objective.weights,
        )
        if np.any(post_buffer > first_opt_direct + BUFFER_TIE_TOLERANCE_REPORTED / objective.report_scale):
            raise RuntimeError("A selected buffer policy is worse than its zero-buffer direct-reopening candidate")


# %% [markdown]
# ## 8. Tidy results and cross-objective evaluation
#
# The figures use the diagonal comparison: a policy optimized for infections is
# evaluated on infections, and likewise for deaths and YLL. The long table also
# cross-evaluates every policy-origin objective against all three outcomes, so
# objective mismatch can be studied without additional model runs.

# %%
strategy_outcome_rows = []
policy_grid_rows = []
first_stage_allocation_rows = []
downstream_action_rows = []

for npi_index, spec in enumerate(NPI_SPECS):
    control_slice = slice(0, spec.n_controls)
    for origin_objective_index, origin_objective in enumerate(OBJECTIVES):
        for r0_index, target_r0 in enumerate(study_r0_values):
            for budget_index, budget_fraction in enumerate(study_budget_fractions):
                diagonal_values = {}
                for path_index, (path_key, path_label) in enumerate(zip(PATH_KEYS, PATH_LABELS, strict=True)):
                    state = path_states[npi_index, origin_objective_index, path_index, r0_index, budget_index]
                    for evaluation_objective in OBJECTIVES:
                        raw_value = evaluation_objective.score(state)
                        strategy_outcome_rows.append(
                            {
                                "npi": spec.key,
                                "npi_label": spec.label,
                                "policy_origin_objective": origin_objective.key,
                                "evaluation_path": path_key,
                                "evaluation_path_label": path_label,
                                "evaluation_objective": evaluation_objective.key,
                                "target_r0": target_r0,
                                "budget_fraction": budget_fraction,
                                "outcome_raw": raw_value,
                                "outcome_reported": evaluation_objective.report_scale * raw_value,
                                "outcome_unit": evaluation_objective.report_unit,
                                "is_objective_matched": evaluation_objective.key == origin_objective.key,
                            }
                        )
                    diagonal_values[path_key] = origin_objective.report(state)

                first_prefix_reopened = first_stage_reopened_states[
                    npi_index, origin_objective_index, 0, r0_index, budget_index
                ]
                policy_grid_rows.append(
                    {
                        "npi": spec.key,
                        "policy_origin_objective": origin_objective.key,
                        "target_r0": target_r0,
                        "achieved_r0": achieved_r0_values[npi_index, r0_index],
                        "budget_fraction": budget_fraction,
                        "outcome_unit": origin_objective.report_unit,
                        "direct_outcome": diagonal_values["direct"],
                        "vaccination_outcome": diagonal_values["vaccination"],
                        "buffer_outcome": diagonal_values["buffer"],
                        "first_opt_then_direct_outcome": origin_objective.report(first_prefix_reopened),
                        "minimum_vaccine_coverage_fraction": vaccine_totals[
                            npi_index, origin_objective_index, r0_index, budget_index
                        ],
                        "buffer_resource_fraction_of_family_maximum": buffer_resource_fractions[
                            npi_index, origin_objective_index, r0_index, budget_index
                        ],
                        "reopen_rt_before_vaccine": vaccine_rt_before[
                            npi_index, origin_objective_index, r0_index, budget_index
                        ],
                        "reopen_rt_after_vaccine": vaccine_rt_after[
                            npi_index, origin_objective_index, r0_index, budget_index
                        ],
                        "complete_reopening_rt_after_buffer": buffer_reopen_rt[
                            npi_index, origin_objective_index, r0_index, budget_index
                        ],
                    }
                )

                for origin_index, policy_origin in enumerate(POLICY_ORIGIN_KEYS):
                    policy = first_stage_policies[
                        npi_index, origin_objective_index, origin_index, r0_index, budget_index, control_slice
                    ]
                    for control_index, control_label in enumerate(spec.control_labels):
                        first_stage_allocation_rows.append(
                            {
                                "npi": spec.key,
                                "policy_origin": policy_origin,
                                "policy_origin_objective": origin_objective.key,
                                "target_r0": target_r0,
                                "budget_fraction": budget_fraction,
                                "control": control_label,
                                "control_value": policy[control_index],
                                "resource_contribution": spec.resource_weights[control_index] * policy[control_index],
                                "resource_contribution_fraction_of_family_maximum": (
                                    spec.resource_weights[control_index] * policy[control_index] / spec.maximum_resource
                                ),
                            }
                        )

                coverage = vaccine_coverages[npi_index, origin_objective_index, r0_index, budget_index]
                for age_index, age_label in enumerate(age_labels):
                    downstream_action_rows.append(
                        {
                            "npi": spec.key,
                            "policy_origin_objective": origin_objective.key,
                            "target_r0": target_r0,
                            "budget_fraction": budget_fraction,
                            "action": "vaccination",
                            "control": age_label,
                            "control_value": coverage[age_index],
                            "population_weighted_contribution": population_weights[age_index] * coverage[age_index],
                        }
                    )
                buffer_policy = buffer_policies[
                    npi_index, origin_objective_index, r0_index, budget_index, control_slice
                ]
                for control_index, control_label in enumerate(spec.control_labels):
                    downstream_action_rows.append(
                        {
                            "npi": spec.key,
                            "policy_origin_objective": origin_objective.key,
                            "target_r0": target_r0,
                            "budget_fraction": budget_fraction,
                            "action": "buffer_npi",
                            "control": control_label,
                            "control_value": buffer_policy[control_index],
                            "population_weighted_contribution": (
                                spec.resource_weights[control_index] * buffer_policy[control_index] / spec.maximum_resource
                            ),
                        }
                    )

strategy_outcomes = pd.DataFrame(strategy_outcome_rows)
policy_grid = pd.DataFrame(policy_grid_rows)
first_stage_allocations = pd.DataFrame(first_stage_allocation_rows)
downstream_actions = pd.DataFrame(downstream_action_rows)
fixed_optimizer_audit = pd.DataFrame(fixed_optimizer_rows)
vaccine_optimizer_audit = pd.DataFrame(vaccine_optimizer_rows)
buffer_optimizer_audit = pd.DataFrame(buffer_optimizer_rows)

objective_weight_rows = []
for objective in OBJECTIVES:
    for age_index, age_label in enumerate(age_labels):
        objective_weight_rows.append(
            {
                "objective": objective.key,
                "objective_label": objective.label,
                "model_age_group": age_label,
                "raw_weight": objective.weights[age_index],
                "report_scale": objective.report_scale,
                "report_unit": objective.report_unit,
            }
        )
objective_definition = pd.DataFrame(objective_weight_rows)

display(policy_grid.head(12))


# %% [markdown]
# ## 9. Reference-notebook figure sets
#
# The exported figures reproduce the result contracts of the fixed-budget grid
# and first-opt buffer/vaccination notebooks for each NPI-objective pair. The
# compact atlas helpers are retained only for optional interactive inspection;
# they are not written as study results.

# %%
def reported_path_grid(npi_index: int, origin_objective_index: int, path_index: int, evaluation_objective_index: int | None = None) -> np.ndarray:
    """Return one R0-by-budget reported-outcome grid."""
    evaluation_index = origin_objective_index if evaluation_objective_index is None else evaluation_objective_index
    objective = OBJECTIVES[evaluation_index]
    states = path_states[npi_index, origin_objective_index, path_index]
    raw = np.einsum("rba,a->rb", states, objective.weights)
    return objective.report_scale * raw


def format_grid_axis(axis, *, show_xlabel: bool, show_ylabel: bool) -> None:
    if show_xlabel:
        axis.set_xlabel("Normalized NPI total / family maximum")
    if show_ylabel:
        axis.set_ylabel("Baseline R0")
    if QUICK_MODE:
        axis.set_xlim(float(NPI_TOTAL_FRACTIONS[0]), float(NPI_TOTAL_FRACTIONS[-1]))
        axis.set_ylim(float(TARGET_R0_VALUES[0]), float(TARGET_R0_VALUES[-1]))


def make_outcome_atlas(npi_index: int):
    spec = NPI_SPECS[npi_index]
    figure, axes = plt.subplots(
        n_objectives,
        n_paths,
        figsize=(14.5, 11.5),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    for objective_index, objective in enumerate(OBJECTIVES):
        row_values = [reported_path_grid(npi_index, objective_index, path_index) for path_index in range(n_paths)]
        row_min = float(min(values.min() for values in row_values))
        row_max = float(max(values.max() for values in row_values))
        if np.isclose(row_min, row_max):
            row_max = row_min + 1.0
        images = []
        for path_index, values in enumerate(row_values):
            image = axes[objective_index, path_index].pcolormesh(
                study_budget_fractions,
                study_r0_values,
                values,
                shading="nearest",
                cmap="viridis",
                vmin=row_min,
                vmax=row_max,
            )
            images.append(image)
            if objective_index == 0:
                axes[objective_index, path_index].set_title(PATH_LABELS[path_index])
            if path_index == 0:
                axes[objective_index, path_index].text(
                    -0.22,
                    0.5,
                    objective.label,
                    transform=axes[objective_index, path_index].transAxes,
                    rotation=90,
                    va="center",
                    ha="center",
                    fontsize=11,
                )
            format_grid_axis(
                axes[objective_index, path_index],
                show_xlabel=objective_index == n_objectives - 1,
                show_ylabel=path_index == 0,
            )
        figure.colorbar(images[0], ax=axes[objective_index, :], label=objective.report_unit, shrink=0.88)
    figure.suptitle(f"{spec.label}: matched-objective outcomes across three policy paths", fontsize=15)
    return figure


def make_difference_atlas(npi_index: int):
    spec = NPI_SPECS[npi_index]
    comparison_paths = (1, 2)
    figure, axes = plt.subplots(
        n_objectives,
        len(comparison_paths),
        figsize=(10.5, 11.0),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    for objective_index, objective in enumerate(OBJECTIVES):
        direct_values = reported_path_grid(npi_index, objective_index, 0)
        differences = [
            reported_path_grid(npi_index, objective_index, path_index) - direct_values
            for path_index in comparison_paths
        ]
        limit = float(max(np.max(np.abs(values)) for values in differences))
        if limit < 1e-12:
            limit = 1.0
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
        images = []
        for column_index, (path_index, values) in enumerate(zip(comparison_paths, differences, strict=True)):
            image = axes[objective_index, column_index].pcolormesh(
                study_budget_fractions,
                study_r0_values,
                values,
                shading="nearest",
                cmap="RdBu_r",
                norm=norm,
            )
            images.append(image)
            if objective_index == 0:
                axes[objective_index, column_index].set_title(f"{PATH_LABELS[path_index]} minus direct")
            if column_index == 0:
                axes[objective_index, column_index].text(
                    -0.25,
                    0.5,
                    objective.label,
                    transform=axes[objective_index, column_index].transAxes,
                    rotation=90,
                    va="center",
                    ha="center",
                    fontsize=11,
                )
            format_grid_axis(
                axes[objective_index, column_index],
                show_xlabel=objective_index == n_objectives - 1,
                show_ylabel=column_index == 0,
            )
        figure.colorbar(images[0], ax=axes[objective_index, :], label=f"Difference in {objective.report_unit}", shrink=0.88)
    figure.suptitle(f"{spec.label}: outcome difference relative to path-aware direct reopening", fontsize=15)
    return figure


def make_resource_atlas(npi_index: int):
    spec = NPI_SPECS[npi_index]
    vaccine_values = 100.0 * vaccine_totals[npi_index]
    buffer_values = 100.0 * buffer_resource_fractions[npi_index]
    vaccine_max = max(1.0, float(np.nanmax(vaccine_values)))
    buffer_max = max(1.0, float(np.nanmax(buffer_values)))
    figure, axes = plt.subplots(
        n_objectives,
        2,
        figsize=(10.5, 11.0),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    vaccine_images = []
    buffer_images = []
    for objective_index, objective in enumerate(OBJECTIVES):
        vaccine_image = axes[objective_index, 0].pcolormesh(
            study_budget_fractions,
            study_r0_values,
            vaccine_values[objective_index],
            shading="nearest",
            cmap="viridis",
            vmin=0.0,
            vmax=vaccine_max,
        )
        buffer_image = axes[objective_index, 1].pcolormesh(
            study_budget_fractions,
            study_r0_values,
            buffer_values[objective_index],
            shading="nearest",
            cmap="magma",
            vmin=0.0,
            vmax=buffer_max,
        )
        vaccine_images.append(vaccine_image)
        buffer_images.append(buffer_image)
        if objective_index == 0:
            axes[objective_index, 0].set_title("Minimum vaccine coverage")
            axes[objective_index, 1].set_title("Selected buffer NPI resource")
        axes[objective_index, 0].text(
            -0.25,
            0.5,
            objective.label,
            transform=axes[objective_index, 0].transAxes,
            rotation=90,
            va="center",
            ha="center",
            fontsize=11,
        )
        for column_index in range(2):
            format_grid_axis(
                axes[objective_index, column_index],
                show_xlabel=objective_index == n_objectives - 1,
                show_ylabel=column_index == 0,
            )
    figure.colorbar(vaccine_images[0], ax=axes[:, 0], label="Population-weighted coverage (%)", shrink=0.88)
    figure.colorbar(buffer_images[0], ax=axes[:, 1], label="Fraction of NPI-family maximum (%)", shrink=0.88)
    figure.suptitle(f"{spec.label}: downstream action required after the first-wave optimum", fontsize=15)
    return figure


def make_representative_allocation_figure(npi_index: int):
    spec = NPI_SPECS[npi_index]
    downstream_intensity = np.nanmean(
        vaccine_totals[npi_index] + buffer_resource_fractions[npi_index],
        axis=0,
    )
    r0_index, budget_index = np.unravel_index(
        int(np.nanargmax(downstream_intensity)),
        downstream_intensity.shape,
    )
    figure, axes = plt.subplots(n_objectives, 3, figsize=(15.0, 10.5), constrained_layout=True)
    control_x = np.arange(spec.n_controls)
    age_x = np.arange(n_ages)
    for objective_index, objective in enumerate(OBJECTIVES):
        first_policy = first_stage_policies[npi_index, objective_index, 0, r0_index, budget_index, : spec.n_controls]
        direct_policy = first_stage_policies[npi_index, objective_index, 1, r0_index, budget_index, : spec.n_controls]
        coverage = vaccine_coverages[npi_index, objective_index, r0_index, budget_index]
        buffer_policy = buffer_policies[npi_index, objective_index, r0_index, budget_index, : spec.n_controls]

        axes[objective_index, 0].bar(control_x - 0.18, direct_policy, width=0.36, label="direct-path optimum")
        axes[objective_index, 0].bar(control_x + 0.18, first_policy, width=0.36, label="first-wave prefix")
        axes[objective_index, 0].set_xticks(control_x, spec.control_labels, rotation=25, ha="right")
        axes[objective_index, 0].set_ylim(0.0, 1.05 * float(spec.upper_bounds.max()))

        axes[objective_index, 1].bar(age_x, coverage, color="#3b82f6")
        axes[objective_index, 1].set_xticks(age_x, age_labels, rotation=35, ha="right")
        axes[objective_index, 1].set_ylim(0.0, 1.0)

        axes[objective_index, 2].bar(control_x, buffer_policy, color="#b45309")
        axes[objective_index, 2].set_xticks(control_x, spec.control_labels, rotation=25, ha="right")
        axes[objective_index, 2].set_ylim(0.0, 1.05 * float(spec.upper_bounds.max()))
        axes[objective_index, 0].set_ylabel(objective.label)

        if objective_index == 0:
            axes[objective_index, 0].set_title("Fixed-budget initial NPI")
            axes[objective_index, 1].set_title("Vaccination coverage by age")
            axes[objective_index, 2].set_title("Selected buffer NPI")
            axes[objective_index, 0].legend(frameon=False, fontsize=9)

    selected_r0 = study_r0_values[r0_index]
    selected_budget = study_budget_fractions[budget_index]
    figure.suptitle(
        f"{spec.label}: representative allocations at R0={selected_r0:.2f}, normalized NPI total={selected_budget:.2f}",
        fontsize=15,
    )
    return figure


def score_state_grid(states, objective: ObjectiveSpec) -> np.ndarray:
    """Return a reported R0-by-budget outcome grid from eight-age states."""
    return objective.report_scale * np.einsum("rba,a->rb", np.asarray(states, dtype=float), objective.weights)


def assert_npi_total_r0_grid(values, name: str) -> np.ndarray:
    """Validate the heatmap contract: rows are R0 and columns are NPI total."""
    grid = np.asarray(values, dtype=float)
    expected_shape = (len(study_r0_values), len(study_budget_fractions))
    if grid.shape != expected_shape:
        raise RuntimeError(f"{name} has shape {grid.shape}; expected R0-by-NPI-total shape {expected_shape}")
    return grid


def format_npi_total_r0_axis(axis, spec: NpiSpec) -> None:
    """Apply the common heatmap axes: x=NPI total and y=baseline R0."""
    axis.set_xlabel(spec.total_axis_label)
    axis.set_ylabel("Baseline R0")
    if QUICK_MODE:
        axis.set_xlim(float(NPI_TOTAL_FRACTIONS[0]), float(NPI_TOTAL_FRACTIONS[-1]))
        axis.set_ylim(float(TARGET_R0_VALUES[0]), float(TARGET_R0_VALUES[-1]))


def fixed_budget_derived_arrays(npi_index: int, objective_index: int) -> dict[str, np.ndarray]:
    """Reproduce the fixed-budget notebook's first-opt/second-opt contract."""
    spec = NPI_SPECS[npi_index]
    objective = OBJECTIVES[objective_index]
    first_opt_policy = first_stage_policies[npi_index, objective_index, 0, ..., : spec.n_controls]
    second_opt_policy = first_stage_policies[npi_index, objective_index, 1, ..., : spec.n_controls]
    first_opt_first = score_state_grid(first_stage_first_states[npi_index, objective_index, 0], objective)
    first_opt_second = score_state_grid(first_stage_reopened_states[npi_index, objective_index, 0], objective)
    second_opt_first = score_state_grid(first_stage_first_states[npi_index, objective_index, 1], objective)
    second_opt_second = score_state_grid(first_stage_reopened_states[npi_index, objective_index, 1], objective)
    strategy_difference = np.zeros((n_r0, n_budget), dtype=float)
    for budget_index, budget_fraction in enumerate(study_budget_fractions):
        target_resource = float(budget_fraction * spec.maximum_resource)
        if target_resource <= FEASIBILITY_TOLERANCE:
            continue
        weighted_difference = spec.resource_weights[None, :] * np.abs(
            first_opt_policy[:, budget_index] - second_opt_policy[:, budget_index]
        )
        strategy_difference[:, budget_index] = np.clip(
            0.5 * weighted_difference.sum(axis=1) / target_resource,
            0.0,
            1.0,
        )
    return {
        "first_opt_policy": first_opt_policy,
        "second_opt_policy": second_opt_policy,
        "first_opt_first": first_opt_first,
        "first_opt_second": first_opt_second,
        "second_opt_first": second_opt_first,
        "second_opt_second": second_opt_second,
        "strategy_difference": strategy_difference,
        "first_final_first_minus_second": first_opt_first - second_opt_first,
        "second_final_first_minus_second": first_opt_second - second_opt_second,
    }


def buffer_derived_arrays(npi_index: int, objective_index: int) -> dict[str, np.ndarray]:
    """Reproduce the buffer/vaccination notebook's scalar grid contract."""
    objective = OBJECTIVES[objective_index]
    first_state = first_stage_first_states[npi_index, objective_index, 0]
    direct_state = first_stage_reopened_states[npi_index, objective_index, 0]
    buffer_state = buffer_terminal_states[npi_index, objective_index]
    reopened_state = path_states[npi_index, objective_index, 2]
    first_value = score_state_grid(first_state, objective)
    direct_value = score_state_grid(direct_state, objective)
    buffer_value = score_state_grid(buffer_state, objective)
    reopened_value = score_state_grid(reopened_state, objective)
    return {
        "first_terminal": first_value,
        "direct_reopened": direct_value,
        "buffer_terminal": buffer_value,
        "post_buffer_reopened": reopened_value,
        "buffer_increment": buffer_value - first_value,
        "post_buffer_increment": reopened_value - buffer_value,
        "improvement_over_direct": direct_value - reopened_value,
    }


def make_fixed_budget_reference_figures(npi_index: int, objective_index: int) -> dict[str, plt.Figure]:
    """Create the four figures produced by the fixed-budget reference notebook."""
    spec = NPI_SPECS[npi_index]
    objective = OBJECTIVES[objective_index]
    arrays = fixed_budget_derived_arrays(npi_index, objective_index)
    outcome_panels = (
        (arrays["first_opt_first"], "First-opt: first terminal"),
        (arrays["first_opt_second"], "First-opt: reopened terminal"),
        (arrays["second_opt_first"], "Second-opt: first terminal"),
        (arrays["second_opt_second"], "Second-opt: reopened terminal"),
    )
    outcome_min = min(float(values.min()) for values, _ in outcome_panels)
    outcome_max = max(float(values.max()) for values, _ in outcome_panels)
    if np.isclose(outcome_min, outcome_max):
        outcome_max = outcome_min + 1.0
    outcome_figure, outcome_axes = plt.subplots(2, 2, figsize=(13.0, 9.0), sharex=True, sharey=True, constrained_layout=True)
    for axis, (values, title) in zip(outcome_axes.ravel(), outcome_panels, strict=True):
        outcome_image = axis.pcolormesh(
            study_budget_fractions,
            study_r0_values,
            assert_npi_total_r0_grid(values, title),
            shading="nearest",
            cmap="viridis",
            vmin=outcome_min,
            vmax=outcome_max,
        )
        axis.set_title(title)
        format_npi_total_r0_axis(axis, spec)
    outcome_figure.suptitle(f"{spec.label}: first-opt and second-opt {objective.label.lower()}")
    outcome_figure.colorbar(outcome_image, ax=outcome_axes.ravel().tolist(), label=objective.report_unit)

    strategy_figure, strategy_axis = plt.subplots(figsize=(8.8, 6.5), constrained_layout=True)
    strategy_image = strategy_axis.pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(arrays["strategy_difference"], "strategy difference"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
        vmax=1.0,
    )
    strategy_axis.set_title(f"First-opt versus second-opt resource reallocation: {spec.label}")
    format_npi_total_r0_axis(strategy_axis, spec)
    strategy_figure.colorbar(strategy_image, ax=strategy_axis, label="Fraction of fixed NPI resource reallocated")

    difference_panels = (
        (arrays["first_final_first_minus_second"], "First terminal: first-opt minus second-opt"),
        (arrays["second_final_first_minus_second"], "Reopened terminal: first-opt minus second-opt"),
    )
    difference_limit = max(float(np.max(np.abs(values))) for values, _ in difference_panels)
    difference_limit = max(difference_limit, np.finfo(float).eps)
    difference_figure, difference_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
    for axis, (values, title) in zip(difference_axes, difference_panels, strict=True):
        difference_image = axis.pcolormesh(
            study_budget_fractions,
            study_r0_values,
            assert_npi_total_r0_grid(values, title),
            shading="nearest",
            cmap="coolwarm",
            vmin=-difference_limit,
            vmax=difference_limit,
        )
        axis.set_title(title)
        format_npi_total_r0_axis(axis, spec)
    difference_figure.suptitle(f"First-opt minus second-opt outcomes: {spec.label}, {objective.label.lower()}")
    difference_figure.colorbar(difference_image, ax=difference_axes.tolist(), label=f"Difference in {objective.report_unit}")

    requested_curve_r0s = np.r_[1.1, np.arange(2.0, 11.0)]
    curve_r0_indices = np.unique(
        [int(np.argmin(np.abs(study_r0_values - requested_r0))) for requested_r0 in requested_curve_r0s]
    )
    curve_colors = plt.cm.viridis(np.linspace(0.0, 1.0, len(curve_r0_indices)))
    curve_figure, curve_axis = plt.subplots(figsize=(9.0, 6.2), constrained_layout=True)
    for color, r0_index in zip(curve_colors, curve_r0_indices, strict=True):
        curve = arrays["first_opt_second"][r0_index]
        minimum_index = int(np.argmin(curve))
        curve_axis.plot(
            study_budget_fractions,
            curve,
            color=color,
            linewidth=1.8,
            label=f"R0 = {study_r0_values[r0_index]:.2f}",
        )
        curve_axis.scatter(
            study_budget_fractions[minimum_index],
            curve[minimum_index],
            color=color,
            edgecolor="black",
            linewidth=0.5,
            s=34,
            zorder=3,
        )
    curve_axis.set_title("First-opt policy: reopened terminal outcome")
    curve_axis.set_xlabel(spec.total_axis_label)
    curve_axis.set_ylabel(objective.report_unit)
    curve_axis.set_xlim(float(study_budget_fractions[0]), float(study_budget_fractions[-1]))
    curve_axis.grid(alpha=0.25)
    curve_axis.legend(ncol=2, fontsize=9)
    return {
        "first_second_outcome_heatmaps.png": outcome_figure,
        "strategy_difference_heatmap.png": strategy_figure,
        "first_minus_second_opt_outcome_heatmaps.png": difference_figure,
        "first_opt_second_final_budget_curves.png": curve_figure,
    }


def make_buffer_reference_figures(npi_index: int, objective_index: int) -> dict[str, plt.Figure]:
    """Create the seven figures produced by the buffer/vaccination reference notebook."""
    spec = NPI_SPECS[npi_index]
    objective = OBJECTIVES[objective_index]
    arrays = buffer_derived_arrays(npi_index, objective_index)
    vaccine_figure, vaccine_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
    rt_values = vaccine_rt_before[npi_index, objective_index]
    rt_image = vaccine_axes[0].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(rt_values, "R_eff before vaccination"),
        shading="nearest",
        cmap="viridis",
    )
    if float(rt_values.min()) <= REOPEN_RT_TARGET <= float(rt_values.max()):
        vaccine_axes[0].contour(
            study_budget_fractions,
            study_r0_values,
            rt_values,
            levels=[REOPEN_RT_TARGET],
            colors="white",
            linewidths=1.4,
        )
    vaccine_axes[0].set_title("Complete-reopening R_eff before vaccination")
    coverage_image = vaccine_axes[1].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(vaccine_totals[npi_index, objective_index], "minimum vaccine total"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
    )
    vaccine_axes[1].set_title("Best validated susceptible-targeted coverage equivalent")
    for axis in vaccine_axes:
        format_npi_total_r0_axis(axis, spec)
    vaccine_figure.colorbar(rt_image, ax=vaccine_axes[0], label="R_eff")
    vaccine_figure.colorbar(coverage_image, ax=vaccine_axes[1], label="Population-weighted coverage equivalent")
    vaccine_figure.suptitle(f"Vaccination after first-opt {spec.label.lower()}: {objective.label.lower()}")

    total_figure, total_axis = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)
    total_image = total_axis.pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(buffer_resource_fractions[npi_index, objective_index], "buffer NPI total"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
        vmax=1.0,
    )
    total_axis.set_title(f"Best-validated buffer {spec.label.lower()} total")
    format_npi_total_r0_axis(total_axis, spec)
    total_figure.colorbar(total_image, ax=total_axis, label="Buffer resource / NPI-family maximum")

    allocation_figure, allocation_axes = plt.subplots(
        1,
        spec.n_controls,
        figsize=(5.2 * spec.n_controls, 5.2),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    allocation_axes = np.atleast_1d(allocation_axes)
    for control_index, (axis, control_label) in enumerate(zip(allocation_axes, spec.control_labels, strict=True)):
        allocation_image = axis.pcolormesh(
            study_budget_fractions,
            study_r0_values,
            assert_npi_total_r0_grid(
                buffer_policies[npi_index, objective_index, ..., control_index],
                f"buffer {control_label} allocation",
            ),
            shading="nearest",
            cmap="viridis",
            vmin=0.0,
            vmax=float(spec.upper_bounds[control_index]),
        )
        axis.set_title(f"Buffer {control_label}")
        format_npi_total_r0_axis(axis, spec)
    allocation_figure.colorbar(allocation_image, ax=allocation_axes.tolist(), label="Buffer control intensity")
    allocation_figure.suptitle(f"Unconstrained buffer allocation: {spec.label}, {objective.label.lower()}")

    outcome_figure, outcome_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
    outcome_min = float(min(arrays["buffer_terminal"].min(), arrays["post_buffer_reopened"].min()))
    outcome_max = float(max(arrays["buffer_terminal"].max(), arrays["post_buffer_reopened"].max()))
    if np.isclose(outcome_min, outcome_max):
        outcome_max = outcome_min + 1.0
    terminal_image = outcome_axes[0].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(arrays["buffer_terminal"], "buffer terminal outcome"),
        shading="nearest",
        cmap="viridis",
        vmin=outcome_min,
        vmax=outcome_max,
    )
    outcome_axes[0].set_title("Terminal outcome under best-validated buffer")
    reopened_image = outcome_axes[1].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(arrays["post_buffer_reopened"], "post-buffer reopened outcome"),
        shading="nearest",
        cmap="viridis",
        vmin=outcome_min,
        vmax=outcome_max,
    )
    outcome_axes[1].set_title("Terminal outcome after buffer removal")
    for axis in outcome_axes:
        format_npi_total_r0_axis(axis, spec)
    outcome_figure.colorbar(terminal_image, ax=outcome_axes[0], label=objective.report_unit)
    outcome_figure.colorbar(reopened_image, ax=outcome_axes[1], label=objective.report_unit)
    outcome_figure.suptitle(f"Buffer and reopened outcomes: {spec.label}, {objective.label.lower()}")

    increment_figure, increment_axes = plt.subplots(1, 3, figsize=(16.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
    increment_panels = (
        (arrays["buffer_increment"], "Increment during buffer phase", objective.report_unit),
        (arrays["post_buffer_increment"], "Increment after buffer removal", objective.report_unit),
        (arrays["improvement_over_direct"], "Improvement over direct reopening", objective.report_unit),
    )
    for axis, (values, title, unit) in zip(increment_axes, increment_panels, strict=True):
        increment_image = axis.pcolormesh(
            study_budget_fractions,
            study_r0_values,
            assert_npi_total_r0_grid(values, title),
            shading="nearest",
            cmap="magma",
            vmin=0.0,
        )
        axis.set_title(title)
        format_npi_total_r0_axis(axis, spec)
        increment_figure.colorbar(increment_image, ax=axis, label=unit)
    increment_figure.suptitle(f"Buffer-path increments: {spec.label}, {objective.label.lower()}")

    improvement_figure, improvement_axis = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)
    improvement_image = improvement_axis.pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(arrays["improvement_over_direct"], "improvement over direct reopening"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
    )
    improvement_axis.set_title("First-opt direct-reopening outcome minus post-buffer outcome")
    format_npi_total_r0_axis(improvement_axis, spec)
    improvement_figure.colorbar(improvement_image, ax=improvement_axis, label=f"Reduction in {objective.report_unit}")

    near_figure, near_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
    near_low_image = near_axes[0].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(buffer_near_resource_low[npi_index, objective_index], "near-optimal NPI total lower bound"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
        vmax=1.0,
    )
    near_axes[0].set_title("Smallest near-optimal candidate total")
    near_high_image = near_axes[1].pcolormesh(
        study_budget_fractions,
        study_r0_values,
        assert_npi_total_r0_grid(buffer_near_resource_high[npi_index, objective_index], "near-optimal NPI total upper bound"),
        shading="nearest",
        cmap="magma",
        vmin=0.0,
        vmax=1.0,
    )
    near_axes[1].set_title("Largest near-optimal candidate total")
    for axis in near_axes:
        format_npi_total_r0_axis(axis, spec)
    near_figure.colorbar(near_low_image, ax=near_axes[0], label="Fraction of NPI-family maximum")
    near_figure.colorbar(near_high_image, ax=near_axes[1], label="Fraction of NPI-family maximum")
    near_figure.suptitle(
        f"Candidate range within {BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED:g} reported outcome units of best"
    )
    return {
        "minimum_vaccine_coverage_heatmap.png": vaccine_figure,
        f"buffer_{spec.key}_total_heatmap.png": total_figure,
        f"buffer_{spec.key}_allocation_heatmaps.png": allocation_figure,
        "buffer_terminal_reopening_outcomes_heatmaps.png": outcome_figure,
        "buffer_increment_heatmaps.png": increment_figure,
        "first_opt_second_final_minus_buffer_removal_final_heatmap.png": improvement_figure,
        "buffer_candidate_near_optimal_total_range_heatmaps.png": near_figure,
    }


figure_relative_paths = []
if SAVE_OUTPUTS:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
for npi_index, spec in enumerate(NPI_SPECS):
    for objective_index, objective in enumerate(OBJECTIVES):
        relative_directory = Path(spec.key) / objective.key
        combo_figures = {
            **make_fixed_budget_reference_figures(npi_index, objective_index),
            **make_buffer_reference_figures(npi_index, objective_index),
        }
        for filename, figure in combo_figures.items():
            relative_path = relative_directory / filename
            figure_relative_paths.append(relative_path)
            if SAVE_OUTPUTS:
                figure_path = OUTPUT_DIR / relative_path
                figure_path.parent.mkdir(parents=True, exist_ok=True)
                figure.savefig(figure_path, dpi=200, bbox_inches="tight")
            if SHOW_FIGURES_INLINE:
                display(figure)
            plt.close(figure)


# %% [markdown]
# ## 10. Export

# %%
def sha256_file(path: Path) -> str:
    """Return a reproducibility hash without loading the whole file at once."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def current_git_commit() -> str | None:
    """Return the current commit when Git metadata is available."""
    result = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return result.stdout.strip() if result.returncode == 0 else None


def control_column_name(control_label: str) -> str:
    """Return a stable CSV-safe control suffix."""
    return control_label.lower().replace("+", "_plus").replace("-", "_").replace(" ", "_")


def build_combo_tables(npi_index: int, objective_index: int) -> dict[str, pd.DataFrame]:
    """Build reference-style fixed-budget, vaccine, and buffer tables."""
    spec = NPI_SPECS[npi_index]
    objective = OBJECTIVES[objective_index]
    fixed = fixed_budget_derived_arrays(npi_index, objective_index)
    buffer = buffer_derived_arrays(npi_index, objective_index)
    fixed_rows = []
    grid_rows = []
    buffer_state_rows = []
    vaccine_rows = []
    calibration_rows = []
    for r0_index, target_r0 in enumerate(study_r0_values):
        calibration_rows.append(
            {
                "target_R0": target_r0,
                "achieved_R0": achieved_r0_values[npi_index, r0_index],
                "R0_at_k1": r0_at_k1_by_npi[spec.key],
                "k": target_r0 / r0_at_k1_by_npi[spec.key],
            }
        )
        for budget_index, budget_fraction in enumerate(study_budget_fractions):
            target_resource = float(budget_fraction * spec.maximum_resource)
            first_policy = fixed["first_opt_policy"][r0_index, budget_index]
            second_policy = fixed["second_opt_policy"][r0_index, budget_index]
            buffer_policy = buffer_policies[npi_index, objective_index, r0_index, budget_index, : spec.n_controls]
            first_residual = float(spec.resource_weights @ first_policy - target_resource)
            second_residual = float(spec.resource_weights @ second_policy - target_resource)
            fixed_row = {
                "target_R0": target_r0,
                "achieved_R0": achieved_r0_values[npi_index, r0_index],
                "k": target_r0 / r0_at_k1_by_npi[spec.key],
                "fixed_npi_budget_fraction": budget_fraction,
                "fixed_npi_resource_native": target_resource,
                "fixed_npi_resource_unit": spec.resource_unit,
                "first_opt_first_final": fixed["first_opt_first"][r0_index, budget_index],
                "first_opt_second_final": fixed["first_opt_second"][r0_index, budget_index],
                "first_opt_budget_residual": first_residual,
                "second_opt_first_final": fixed["second_opt_first"][r0_index, budget_index],
                "second_opt_second_final": fixed["second_opt_second"][r0_index, budget_index],
                "second_opt_budget_residual": second_residual,
                "resource_reallocation_fraction": fixed["strategy_difference"][r0_index, budget_index],
                "first_objective_regret_of_second_opt": (
                    fixed["second_opt_first"][r0_index, budget_index]
                    - fixed["first_opt_first"][r0_index, budget_index]
                ),
                "second_objective_regret_of_first_opt": (
                    fixed["first_opt_second"][r0_index, budget_index]
                    - fixed["second_opt_second"][r0_index, budget_index]
                ),
                "outcome_unit": objective.report_unit,
            }
            for control_index, control_label in enumerate(spec.control_labels):
                suffix = control_column_name(control_label)
                fixed_row[f"first_opt_{suffix}"] = first_policy[control_index]
                fixed_row[f"second_opt_{suffix}"] = second_policy[control_index]
            fixed_rows.append(fixed_row)

            first_state = first_stage_first_states[npi_index, objective_index, 0, r0_index, budget_index]
            direct_state = first_stage_reopened_states[npi_index, objective_index, 0, r0_index, budget_index]
            buffer_state = buffer_terminal_states[npi_index, objective_index, r0_index, budget_index]
            reopened_state = path_states[npi_index, objective_index, 2, r0_index, budget_index]
            coverage = vaccine_coverages[npi_index, objective_index, r0_index, budget_index]
            susceptible_after_first = np.ones(n_ages, dtype=float) - first_state
            susceptible_after_vaccine = susceptible_after_first - vaccine_efficacy_by_age * coverage
            grid_row = {
                "target_R0": target_r0,
                "achieved_R0": achieved_r0_values[npi_index, r0_index],
                "first_stage_npi_budget_fraction": budget_fraction,
                "first_terminal_outcome": buffer["first_terminal"][r0_index, budget_index],
                "direct_reopening_outcome_without_buffer": buffer["direct_reopened"][r0_index, budget_index],
                "direct_reopening_increment_without_buffer": (
                    buffer["direct_reopened"][r0_index, budget_index]
                    - buffer["first_terminal"][r0_index, budget_index]
                ),
                "reopen_R_eff_before_vaccine": vaccine_rt_before[npi_index, objective_index, r0_index, budget_index],
                "minimum_susceptible_targeted_vaccine_coverage_equivalent": vaccine_totals[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "reopen_R_eff_after_vaccine": vaccine_rt_after[npi_index, objective_index, r0_index, budget_index],
                "buffer_resource_fraction_of_family_maximum": buffer_resource_fractions[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "buffer_candidate_near_optimal_total_low_fraction": buffer_near_resource_low[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "buffer_candidate_near_optimal_total_high_fraction": buffer_near_resource_high[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "buffer_candidate_near_optimal_tolerance_reported": BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED,
                "buffer_terminal_outcome": buffer["buffer_terminal"][r0_index, budget_index],
                "buffer_phase_increment": buffer["buffer_increment"][r0_index, budget_index],
                "post_buffer_reopening_outcome": buffer["post_buffer_reopened"][r0_index, budget_index],
                "post_buffer_reopening_increment": buffer["post_buffer_increment"][r0_index, budget_index],
                "improvement_over_direct_reopening": buffer["improvement_over_direct"][r0_index, budget_index],
                "post_buffer_reopening_strict_best_candidate_objective_raw": buffer_strict_best_values[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "complete_reopening_R_eff_at_buffer_terminal_state": buffer_reopen_rt[
                    npi_index, objective_index, r0_index, budget_index
                ],
                "outcome_unit": objective.report_unit,
            }
            for control_index, control_label in enumerate(spec.control_labels):
                suffix = control_column_name(control_label)
                grid_row[f"first_stage_{suffix}"] = first_policy[control_index]
                grid_row[f"buffer_{suffix}"] = buffer_policy[control_index]
            grid_rows.append(grid_row)

            for age_index, age_label in enumerate(age_labels):
                buffer_state_rows.append(
                    {
                        "target_R0": target_r0,
                        "first_stage_npi_budget_fraction": budget_fraction,
                        "age_group": age_label,
                        "population_count": population_counts[age_index],
                        "population_share": population_weights[age_index],
                        "first_terminal_cumulative_infected_fraction_within_age": first_state[age_index],
                        "direct_reopening_cumulative_infected_fraction_within_age": direct_state[age_index],
                        "buffer_terminal_cumulative_infected_fraction_within_age": buffer_state[age_index],
                        "post_buffer_reopening_cumulative_infected_fraction_within_age": reopened_state[age_index],
                        "buffer_phase_incremental_infected_fraction_within_age": buffer_state[age_index] - first_state[age_index],
                        "post_buffer_reopening_incremental_infected_fraction_within_age": reopened_state[age_index] - buffer_state[age_index],
                    }
                )
                dose_contribution = population_weights[age_index] * coverage[age_index]
                total_coverage = vaccine_totals[npi_index, objective_index, r0_index, budget_index]
                vaccine_rows.append(
                    {
                        "target_R0": target_r0,
                        "first_stage_npi_budget_fraction": budget_fraction,
                        "age_group": age_label,
                        "population_count": population_counts[age_index],
                        "population_share": population_weights[age_index],
                        "vaccine_efficacy": vaccine_efficacy_by_age[age_index],
                        "coverage_equivalent_within_age": coverage[age_index],
                        "population_weighted_dose_contribution": dose_contribution,
                        "share_of_all_doses": 0.0 if total_coverage <= 0.0 else dose_contribution / total_coverage,
                        "effective_susceptible_reduction_within_age": vaccine_efficacy_by_age[age_index] * coverage[age_index],
                        "susceptible_fraction_after_vaccine": susceptible_after_vaccine[age_index],
                        "equivalent_dose_count": population_counts[age_index] * coverage[age_index],
                    }
                )
    fixed_table = pd.DataFrame(fixed_rows)
    grid_table = pd.DataFrame(grid_rows)
    return {
        "policy_grid": fixed_table,
        "calibration_audit": pd.DataFrame(calibration_rows),
        "optimizer_audit": fixed_optimizer_audit.loc[
            (fixed_optimizer_audit["npi"] == spec.key)
            & (fixed_optimizer_audit["policy_origin_objective"] == objective.key)
        ].reset_index(drop=True),
        "vaccine_optimizer_audit": vaccine_optimizer_audit.loc[
            (vaccine_optimizer_audit["npi"] == spec.key)
            & (vaccine_optimizer_audit["policy_origin_objective"] == objective.key)
        ].reset_index(drop=True),
        "buffer_optimizer_audit": buffer_optimizer_audit.loc[
            (buffer_optimizer_audit["npi"] == spec.key)
            & (buffer_optimizer_audit["policy_origin_objective"] == objective.key)
        ].reset_index(drop=True),
        "grid_summary": grid_table,
        "buffer_summary": grid_table.copy(),
        "buffer_states_by_age": pd.DataFrame(buffer_state_rows),
        "vaccine_allocation_by_age": pd.DataFrame(vaccine_rows),
    }


assumptions = {
    "study_scope": "exploratory mechanism comparison, not a forecast",
    "region_code": REGION,
    "population_year": POPULATION_YEAR,
    "contact_variant": CONTACT_VARIANT,
    "model_age_groups": list(age_labels),
    "screening_policy_age_groups": list(SCREENING_BAND_LABELS),
    "screening_expansion_index": SCREENING_BAND_INDEX.tolist(),
    "npi_budget_interpretation": {
        "closure": "fraction of maximum school/work/other contact-volume reduction with home open",
        "screening": "fraction of maximum population-weighted four-band screening rate",
        "cross_npi_warning": "equal normalized fractions are not equal operational or welfare costs",
    },
    "policy_paths": {
        "direct": "path-aware fixed-budget first-stage NPI, then complete reopening",
        "vaccination": "first-wave-optimal NPI, minimum susceptible-targeted vaccine coverage for reopened R_eff <= 1",
        "buffer": "first-wave-optimal NPI, unconstrained same-family buffer NPI, then complete reopening",
    },
    "vaccination": {
        "efficacy": VACCINE_EFFICACY,
        "rt_target": REOPEN_RT_TARGET,
        "outcome_rule": "after threshold vaccination, no deterministic renewed major outbreak is counted",
        "coverage_interpretation": "susceptible-targeted coverage equivalent",
    },
    "screening": {
        "rate_cap": SCREENING_RATE_CAP,
        "unit_rate_additional_detection_isolation_hazard_per_day": SCREENING_HAZARD_PER_RATE_DAY,
    },
    "ifr": {
        "source": "Levin et al. 2020 age meta-regression",
        "doi": IFR_SOURCE_DOI,
        "formula": "log10(IFR_percent) = -3.27 + 0.0524 * age",
        "evaluation_age_rule": "five-year midpoint clipped to 5-95 years",
    },
    "yll": {
        "name": "undiscounted expected YLL using the US 2019 period life table",
        "life_table_source": LIFE_TABLE_SOURCE,
        "pdf": LIFE_TABLE_PDF,
        "machine_readable_table": LIFE_TABLE_XLSX,
        "scope": "US total population, both sexes, all origins and races",
        "interpolation": "linear interpolation of published five-year e_x anchors at WPP band midpoints; 100+ uses e_100",
        "aggregation": "population-weight IFR times remaining-life product before aggregation to eight model groups",
        "discount_rate": 0.0,
        "age_weighting": False,
    },
    "limitations": [
        "WPP 2015 population, CDC 2019 life table, and the epidemic mechanism are not a same-year forecasting system",
        "general-population life expectancy is not adjusted for comorbidity or frailty among COVID-19 deaths",
        "no infection-to-death delay, healthcare overload, treatment change, long COVID, or vaccine adverse event is modeled",
        "the eight-age model assumes a common infection fraction within each model age group",
    ],
}

run_metadata = {
    "mode": "quick" if QUICK_MODE else "full",
    "saved_outputs": SAVE_OUTPUTS,
    "git_commit": current_git_commit(),
    "target_r0_values": study_r0_values.tolist(),
    "budget_fractions": study_budget_fractions.tolist(),
    "random_seed": RANDOM_SEED,
    "prediction_kwargs": PREDICTION_KWARGS,
    "shgo_iterations": SHGO_ITERATIONS,
    "buffer_sobol_power": BUFFER_SOBOL_POWER,
    "data_files": {
        str(DATA_PATH.relative_to(ROOT)): sha256_file(DATA_PATH),
        str(WPP_PATH.relative_to(ROOT)): sha256_file(WPP_PATH),
    },
}

if SAVE_OUTPUTS:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    source_age_risk_definition.to_csv(OUTPUT_DIR / "source_age_risk_definition.csv", index=False)
    age_risk_definition.to_csv(OUTPUT_DIR / "age_risk_definition.csv", index=False)
    objective_definition.to_csv(OUTPUT_DIR / "objective_definition.csv", index=False)
    npi_definition.to_csv(OUTPUT_DIR / "npi_definition.csv", index=False)
    policy_grid.to_csv(OUTPUT_DIR / "policy_grid.csv", index=False)
    strategy_outcomes.to_csv(OUTPUT_DIR / "strategy_outcomes.csv", index=False)
    first_stage_allocations.to_csv(OUTPUT_DIR / "first_stage_allocations.csv", index=False)
    downstream_actions.to_csv(OUTPUT_DIR / "downstream_actions.csv", index=False)
    fixed_optimizer_audit.to_csv(OUTPUT_DIR / "fixed_budget_optimizer_audit.csv", index=False)
    vaccine_optimizer_audit.to_csv(OUTPUT_DIR / "vaccine_optimizer_audit.csv", index=False)
    buffer_optimizer_audit.to_csv(OUTPUT_DIR / "buffer_optimizer_audit.csv", index=False)
    pd.DataFrame(
        {
            "relative_path": [str(path).replace("\\", "/") for path in figure_relative_paths],
            "npi": [path.parts[0] for path in figure_relative_paths],
            "objective": [path.parts[1] for path in figure_relative_paths],
            "filename": [path.name for path in figure_relative_paths],
        }
    ).to_csv(OUTPUT_DIR / "figure_manifest.csv", index=False)
    for npi_index, spec in enumerate(NPI_SPECS):
        for objective_index, objective in enumerate(OBJECTIVES):
            combo_directory = OUTPUT_DIR / spec.key / objective.key
            combo_directory.mkdir(parents=True, exist_ok=True)
            combo_tables = build_combo_tables(npi_index, objective_index)
            combo_tables["policy_grid"].to_csv(combo_directory / "policy_grid.csv", index=False)
            combo_tables["calibration_audit"].to_csv(combo_directory / "calibration_audit.csv", index=False)
            combo_tables["optimizer_audit"].to_csv(combo_directory / "optimizer_audit.csv", index=False)
            combo_tables["vaccine_optimizer_audit"].to_csv(
                combo_directory / "vaccine_optimizer_audit.csv",
                index=False,
            )
            combo_tables["buffer_optimizer_audit"].to_csv(
                combo_directory / "buffer_optimizer_audit.csv",
                index=False,
            )
            combo_tables["grid_summary"].to_csv(combo_directory / "grid_summary.csv", index=False)
            combo_tables["buffer_summary"].to_csv(combo_directory / "buffer_summary.csv", index=False)
            combo_tables["buffer_states_by_age"].to_csv(combo_directory / "buffer_states_by_age.csv", index=False)
            combo_tables["vaccine_allocation_by_age"].to_csv(combo_directory / "vaccine_allocation_by_age.csv", index=False)
            npi_definition.loc[npi_definition["npi"] == spec.key].to_csv(
                combo_directory / "npi_resource_definition.csv",
                index=False,
            )
            fixed = fixed_budget_derived_arrays(npi_index, objective_index)
            buffer = buffer_derived_arrays(npi_index, objective_index)
            np.savez_compressed(
                combo_directory / "analysis_arrays.npz",
                target_R0_values=study_r0_values,
                achieved_R0_values=achieved_r0_values[npi_index],
                npi_budget_fractions=study_budget_fractions,
                npi_key=spec.key,
                objective_key=objective.key,
                objective_report_unit=objective.report_unit,
                objective_weights=objective.weights,
                objective_report_scale=objective.report_scale,
                control_labels=np.asarray(spec.control_labels),
                control_upper_bounds=spec.upper_bounds,
                resource_weights=spec.resource_weights,
                maximum_resource=spec.maximum_resource,
                first_opt_policies=fixed["first_opt_policy"],
                second_opt_policies=fixed["second_opt_policy"],
                first_opt_first_final=fixed["first_opt_first"],
                first_opt_second_final=fixed["first_opt_second"],
                second_opt_first_final=fixed["second_opt_first"],
                second_opt_second_final=fixed["second_opt_second"],
                strategy_difference=fixed["strategy_difference"],
                first_final_first_minus_second=fixed["first_final_first_minus_second"],
                second_final_first_minus_second=fixed["second_final_first_minus_second"],
                first_opt_first_cumulative_by_age=first_stage_first_states[npi_index, objective_index, 0],
                first_susceptible_by_age=1.0 - first_stage_first_states[npi_index, objective_index, 0],
                first_opt_reopened_cumulative_by_age=first_stage_reopened_states[npi_index, objective_index, 0],
                second_opt_first_cumulative_by_age=first_stage_first_states[npi_index, objective_index, 1],
                second_opt_reopened_cumulative_by_age=first_stage_reopened_states[npi_index, objective_index, 1],
                reopen_R_eff_before_vaccine=vaccine_rt_before[npi_index, objective_index],
                minimum_vaccine_coverage_by_age=vaccine_coverages[npi_index, objective_index],
                minimum_vaccine_total=vaccine_totals[npi_index, objective_index],
                reopen_R_eff_after_vaccine=vaccine_rt_after[npi_index, objective_index],
                vaccine_efficacy_by_age=vaccine_efficacy_by_age,
                reopen_R_eff_target=REOPEN_RT_TARGET,
                buffer_policies=buffer_policies[npi_index, objective_index, ..., : spec.n_controls],
                buffer_resource_fraction_of_family_maximum=buffer_resource_fractions[npi_index, objective_index],
                buffer_cumulative_by_age=buffer_terminal_states[npi_index, objective_index],
                post_buffer_reopening_cumulative_by_age=path_states[npi_index, objective_index, 2],
                first_terminal_outcome=buffer["first_terminal"],
                direct_reopening_outcome_without_buffer=buffer["direct_reopened"],
                buffer_terminal_outcome=buffer["buffer_terminal"],
                post_buffer_reopening_outcome=buffer["post_buffer_reopened"],
                buffer_phase_increment=buffer["buffer_increment"],
                post_buffer_reopening_increment=buffer["post_buffer_increment"],
                improvement_over_direct_reopening=buffer["improvement_over_direct"],
                buffer_strict_best_candidate_objective_raw=buffer_strict_best_values[npi_index, objective_index],
                complete_reopening_R_eff_at_buffer_terminal_state=buffer_reopen_rt[npi_index, objective_index],
                buffer_candidate_near_optimal_total_low_fraction=buffer_near_resource_low[npi_index, objective_index],
                buffer_candidate_near_optimal_total_high_fraction=buffer_near_resource_high[npi_index, objective_index],
                buffer_near_optimal_tolerance_reported=BUFFER_NEAR_OPTIMAL_TOLERANCE_REPORTED,
                buffer_objective_tie_tolerance_reported=BUFFER_TIE_TOLERANCE_REPORTED,
                age_labels=np.asarray(age_labels),
                population_counts=population_counts,
                population_weights=population_weights,
                age_group_ifr=age_group_ifr,
                age_group_yll_per_infection=age_group_yll_per_infection,
            )
    with (OUTPUT_DIR / "assumptions.json").open("w", encoding="utf-8") as stream:
        json.dump(assumptions, stream, ensure_ascii=False, indent=2)
    with (OUTPUT_DIR / "run_metadata.json").open("w", encoding="utf-8") as stream:
        json.dump(run_metadata, stream, ensure_ascii=False, indent=2)
    np.savez_compressed(
        OUTPUT_DIR / "analysis_arrays.npz",
        npi_keys=np.asarray(NPI_KEYS),
        objective_keys=np.asarray(OBJECTIVE_KEYS),
        path_keys=np.asarray(PATH_KEYS),
        policy_origin_keys=np.asarray(POLICY_ORIGIN_KEYS),
        target_r0_values=study_r0_values,
        achieved_r0_values=achieved_r0_values,
        budget_fractions=study_budget_fractions,
        first_stage_policies=first_stage_policies,
        first_stage_first_states=first_stage_first_states,
        first_stage_reopened_states=first_stage_reopened_states,
        path_states=path_states,
        vaccine_coverages=vaccine_coverages,
        vaccine_totals=vaccine_totals,
        vaccine_rt_before=vaccine_rt_before,
        vaccine_rt_after=vaccine_rt_after,
        buffer_policies=buffer_policies,
        buffer_terminal_states=buffer_terminal_states,
        buffer_resource_fractions=buffer_resource_fractions,
        buffer_reopen_rt=buffer_reopen_rt,
        buffer_strict_best_values=buffer_strict_best_values,
        buffer_near_resource_low=buffer_near_resource_low,
        buffer_near_resource_high=buffer_near_resource_high,
        objective_weights=np.stack([objective.weights for objective in OBJECTIVES]),
        objective_report_scales=np.asarray([objective.report_scale for objective in OBJECTIVES]),
        age_labels=np.asarray(age_labels),
        screening_policy_age_labels=np.asarray(SCREENING_BAND_LABELS),
        screening_band_index=SCREENING_BAND_INDEX,
        population_counts=population_counts,
        population_weights=population_weights,
        age_group_ifr=age_group_ifr,
        age_group_yll_per_infection=age_group_yll_per_infection,
        contact_volume_by_setting=contact_volume_by_setting,
        contact_rates_by_setting=data.contact_rates_by_setting,
    )
    print(f"Saved unified {'quick' if QUICK_MODE else 'full'} results to {OUTPUT_DIR}")
else:
    print("Quick validation completed without writing notebook outputs")

# %%
