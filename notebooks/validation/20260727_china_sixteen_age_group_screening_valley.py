# %% [markdown]
# # Near-optimal screening policies for the China 16-age-group model
#
# This validation uses China 2015 age populations and reciprocal Prem-style
# setting-specific contact rates. The epidemic natural history, baseline
# `R0 = 3`, unit screening survival, and screening-rate bounds remain modelling
# assumptions. Screening is applied during the first epidemic phase and removed
# completely before the reopened second phase.
#
# A 16-dimensional grid is impossible. The notebook therefore combines:
#
# 1. scrambled Sobol prescreening and diverse multi-start L-BFGS-B;
# 2. exact final-state gradients for local refinement;
# 3. canonical-objective radial boundary sampling inside
#    `second_final <= best_found + epsilon`;
# 4. secondary selection of minimum-intensity and fairness-oriented policies;
# 5. PCA and epidemic diagnostics for interpretable near-optimal relations.

# %%
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import brentq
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

from src.data_loaders import load_age_region_mixing_inputs
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient
from src.models import nm_sir_age_region_screening
from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_irprop_plus, minimize_problem
from src.screening import predict_screening_final_states


DATA_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v2" / "complete.npz"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "china_sixteen_age_group_screening_valley"

REGION = "China"
CONTACT_VARIANT = "reciprocal"
POPULATION_REFERENCE_YEAR = 2015
TARGET_R0 = 3.0
INITIAL_INFECTION = 0.002
STEP_SIZE = 0.01
SCREENING_HAZARD_PER_UNIT = 0.30
SCREENING_RATE_UPPER_BOUND = 1.5
NEAR_OPTIMAL_EPSILON = 1e-3
RANDOM_SEED = 20260727

SOBOL_PRESCREEN_SIZE = 256
LOCAL_START_COUNT = 4
LOCAL_START_MIN_DISTANCE = 0.30
RANDOM_RAY_DIRECTION_COUNT = 48
RAY_SCAN_STEPS = 32
RAY_INTERIOR_FRACTIONS = (0.25, 0.50, 0.75, 1.00)
MAX_SECONDARY_STARTS = 3
INCUMBENT_UPDATE_TOLERANCE = 1e-7
MAX_STABILIZATION_PASSES = 4
SHOW_FIGURES_INLINE = False

PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
STRICT_PREDICTION_KWARGS = {"ctol": 1e-10, "max_iter": 100000}
LBFGSB_OPTIONS = {"maxiter": 40, "ftol": 1e-8, "gtol": 1e-5, "maxls": 10, "disp": False}
SLSQP_OPTIONS = {"maxiter": 200, "ftol": 1e-8, "disp": False}
IRPROP_AUDIT_OPTIONS = {
    "initial_step": 0.01,
    "increase_factor": 1.2,
    "decrease_factor": 0.5,
    "min_step": 1e-5,
    "max_step": 0.05,
    "gradient_tolerance": 1e-5,
    "objective_increase_tolerance": 1e-8,
    "max_iterations": 30,
}

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 1. Load the real age population and contact inputs

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
age_labels = tuple(data.age_labels)
n_groups = len(age_labels)
if n_groups != 16:
    raise RuntimeError(f"Expected 16 age groups, found {n_groups}")

population_counts = np.asarray(data.population_counts, dtype=float)
populations = np.asarray(data.populations, dtype=float)
population_total = float(population_counts.sum())

input_summary = pd.DataFrame({
    "region": [data.region_name],
    "region_code": [data.region_code],
    "population_reference_year": [POPULATION_REFERENCE_YEAR],
    "population_total": [population_total],
    "age_groups": [n_groups],
    "contact_variant": [data.contact_variant],
    "screening_hazard_per_unit_per_day": [SCREENING_HAZARD_PER_UNIT],
    "screening_rate_upper_bound": [SCREENING_RATE_UPPER_BOUND],
})
display(input_summary)

# %% [markdown]
# ## 2. Build and calibrate the age-structured screening model

# %%
SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=STEP_SIZE)
INFECTION_AGE = np.arange(SURVIVAL.size, dtype=float) * STEP_SIZE
SCREENING_SURVIVAL_UNIT = np.exp(-SCREENING_HAZARD_PER_UNIT * INFECTION_AGE)
ZERO_SCREENING = np.zeros(n_groups, dtype=float)
BOUNDS = [(0.0, SCREENING_RATE_UPPER_BOUND)] * n_groups


def build_model(k: float) -> nm_sir_age_region_screening:
    """Build the China 16-age screening model at one transmission scale."""
    return nm_sir_age_region_screening(
        i0=INITIAL_INFECTION,
        contact_rates_by_setting=data.contact_rates_by_setting,
        population_counts=population_counts,
        age_labels=age_labels,
        region_name=data.region_name,
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
        srv_screening_unit=SCREENING_SURVIVAL_UNIT,
        chunk_size=500,
    )


def open_r0(candidate_model: nm_sir_age_region_screening) -> float:
    """Return the all-open spectral-radius R0."""
    return effective_reproduction_number(np.ones(n_groups), candidate_model.get_attr("totmat"), candidate_model.get_attr("lambda_eff"))


model_at_k1 = build_model(k=1.0)
r0_at_k1 = open_r0(model_at_k1)
k = TARGET_R0 / r0_at_k1
model = build_model(k=k)
achieved_r0 = open_r0(model)
initial_state = epidemic_state_from_model(model)
open_parameters = final_state_parameters_from_model(model)

assert np.isclose(achieved_r0, TARGET_R0, atol=1e-10, rtol=1e-10)
assert np.allclose(model.get_attr("populations"), populations, atol=1e-12, rtol=1e-12)

display(pd.DataFrame({"target_R0": [TARGET_R0], "R0_at_k1": [r0_at_k1], "k": [k], "achieved_R0": [achieved_r0]}))

# %% [markdown]
# ## 3. Define the exact reopened second-final objective

# %%
def predict_policy(screening_rates, prediction_kwargs=None):
    """Predict first and reopened second terminal states for one rate vector."""
    options = PREDICTION_KWARGS if prediction_kwargs is None else prediction_kwargs
    return predict_screening_final_states(model, initial_state, open_parameters, (screening_rates, ZERO_SCREENING), **options)


def second_final_value(screening_rates):
    """Return population-weighted cumulative removed fraction after reopening."""
    return final_state_value(predict_policy(screening_rates).final, populations)


def outcome_variance_value(screening_rates):
    """Return weighted variance of group-specific reopened terminal fractions."""
    second_state = predict_policy(screening_rates).final
    mean = final_state_value(second_state, populations)
    return final_state_value((second_state - mean) ** 2, populations)


def build_cached_exact_problem(initial) -> OptimizationProblem:
    """Build a box problem that shares one exact value-and-gradient cache."""
    cache = {"point": None, "value": None, "gradient": None}

    def evaluate(candidate):
        point = np.asarray(candidate, dtype=float).reshape(-1)
        if cache["point"] is None or not np.array_equal(point, cache["point"]):
            gradient, value = final_state_value_and_gradient(point, second_final_value, return_value=True)
            cache.update(point=point.copy(), value=float(value), gradient=np.asarray(gradient, dtype=float))
        return cache["value"], cache["gradient"]

    return OptimizationProblem(
        initial=np.asarray(initial, dtype=float),
        objective=lambda candidate: evaluate(candidate)[0],
        gradient=lambda candidate: evaluate(candidate)[1].copy(),
        bounds=BOUNDS,
    )


exact_problem = build_cached_exact_problem(np.full(n_groups, 0.5))

# %% [markdown]
# ## 4. Sobol prescreening and diverse local refinement
#
# The result is called `best-found`; this finite search does not prove a global
# optimum in 16 dimensions.

# %%
sobol_engine = qmc.Sobol(d=n_groups, scramble=True, seed=RANDOM_SEED)
sobol_points = qmc.scale(sobol_engine.random_base2(m=int(np.log2(SOBOL_PRESCREEN_SIZE))), np.zeros(n_groups), np.full(n_groups, SCREENING_RATE_UPPER_BOUND))
anchor_points = np.vstack([
    np.zeros(n_groups),
    np.full(n_groups, 0.25),
    np.full(n_groups, 0.50),
    np.full(n_groups, 0.75),
    np.full(n_groups, 1.00),
    np.full(n_groups, SCREENING_RATE_UPPER_BOUND),
])
prescreen_points = np.vstack([anchor_points, sobol_points])
prescreen_values = np.asarray([float(second_final_value(point)) for point in prescreen_points])
print(f"Completed {len(prescreen_points)} Sobol/anchor prescreen evaluations")


def select_diverse_elite_indices(points: np.ndarray, scores: np.ndarray, count: int, minimum_distance: float) -> np.ndarray:
    """Select low-score starts while avoiding nearly duplicated points."""
    selected = []
    scaled = points / SCREENING_RATE_UPPER_BOUND
    for index in np.argsort(scores):
        if not selected or min(np.linalg.norm(scaled[index] - scaled[chosen]) for chosen in selected) >= minimum_distance:
            selected.append(int(index))
        if len(selected) == count:
            break
    if len(selected) < count:
        for index in np.argsort(scores):
            if int(index) not in selected:
                selected.append(int(index))
            if len(selected) == count:
                break
    return np.asarray(selected, dtype=int)


local_start_indices = select_diverse_elite_indices(prescreen_points, prescreen_values, LOCAL_START_COUNT, LOCAL_START_MIN_DISTANCE)
local_starts = [(f"elite_{rank:02d}", prescreen_points[index]) for rank, index in enumerate(local_start_indices)]
local_runs = []
prescreen_best_index = int(np.argmin(prescreen_values))
local_candidates = [("prescreen_best", prescreen_points[prescreen_best_index].copy(), float(prescreen_values[prescreen_best_index]))]
for start_name, start in local_starts:
    result = minimize_problem(exact_problem.with_initial(start), method="L-BFGS-B", tol=1e-9, options=LBFGSB_OPTIONS)
    solution = np.clip(np.asarray(result.solution, dtype=float), 0.0, SCREENING_RATE_UPPER_BOUND)
    canonical_value = float(second_final_value(solution))
    valid = bool(np.all(np.isfinite(solution)) and np.isfinite(canonical_value))
    local_runs.append({
        "start": start_name,
        "prescreen_value": float(second_final_value(start)),
        "success": bool(result.success),
        "valid": valid,
        "iterations": int(result.nit),
        "function_evaluations": int(result.nfev),
        "canonical_second_final_R": canonical_value,
        "weighted_intensity_T": float(solution @ populations),
        "message": str(result.message),
        **{f"start_nu_{label}": float(start[index]) for index, label in enumerate(age_labels)},
        **{f"solution_nu_{label}": float(solution[index]) for index, label in enumerate(age_labels)},
    })
    if valid:
        local_candidates.append((f"L-BFGS-B:{start_name}", solution, canonical_value))
    print(f"Completed local start {len(local_runs)}/{len(local_starts)}: {start_name}, valid={valid}, second_final={canonical_value:.9f}")

if not local_candidates:
    raise RuntimeError("All 16-age local optimizer runs failed")

preaudit_name, preaudit_solution, _preaudit_value = min(local_candidates, key=lambda item: item[2])
audit_result = minimize_irprop_plus(exact_problem.with_initial(preaudit_solution), **IRPROP_AUDIT_OPTIONS)
audit_solution = np.asarray(audit_result.solution, dtype=float)
audit_value = float(second_final_value(audit_solution))
audit_valid = bool(np.all(np.isfinite(audit_solution)) and np.isfinite(audit_value))
if audit_valid:
    local_candidates.append(("iRprop+ audit", audit_solution, audit_value))
local_runs.append({
    "start": f"iRprop+ audit from {preaudit_name}",
    "prescreen_value": float(second_final_value(preaudit_solution)),
    "success": bool(audit_result.success),
    "valid": audit_valid,
    "iterations": int(audit_result.nit),
    "function_evaluations": int(audit_result.nfev),
    "canonical_second_final_R": audit_value,
    "weighted_intensity_T": float(audit_solution @ populations),
    "message": str(audit_result.message),
    **{f"start_nu_{label}": float(preaudit_solution[index]) for index, label in enumerate(age_labels)},
    **{f"solution_nu_{label}": float(audit_solution[index]) for index, label in enumerate(age_labels)},
})
print(f"Completed iRprop+ audit: success={audit_result.success}, second_final={audit_value:.9f}")

best_method, best_found_solution, best_found_value = min(local_candidates, key=lambda item: item[2])
best_found_solution = np.asarray(best_found_solution, dtype=float)
near_optimal_limit = float(best_found_value + NEAR_OPTIMAL_EPSILON)
optimizer_runs = pd.DataFrame(local_runs)

# %% [markdown]
# ## 5. Sample the near-optimal policy boundary
#
# Starting from the current best-found policy, each ray is followed until it
# first reaches either the exact regret boundary or a box bound. Coordinate,
# age-trend and random directions expose many distinct nearby policies without
# turning every direction into a costly 16-dimensional constrained problem.
# The result is a representative radial sample, not an enumeration of every
# point in the high-dimensional near-optimal set.

# %%
def normalized_direction(direction) -> np.ndarray:
    """Return one finite nonzero Euclidean-unit direction."""
    vector = np.asarray(direction, dtype=float).reshape(-1)
    norm = float(np.linalg.norm(vector))
    if vector.shape != (n_groups,) or not np.isfinite(norm) or norm == 0.0:
        raise ValueError("direction must be a finite nonzero length-16 vector")
    return vector / norm


ray_directions = []
for index, label in enumerate(age_labels):
    unit = np.zeros(n_groups)
    unit[index] = 1.0
    ray_directions.extend([(f"increase_{label}", unit), (f"decrease_{label}", -unit)])
ray_directions.extend([
    ("increase_population_weighted", populations),
    ("decrease_population_weighted", -populations),
    ("younger_to_older", np.linspace(-1.0, 1.0, n_groups)),
    ("older_to_younger", np.linspace(1.0, -1.0, n_groups)),
])
random_generator = np.random.default_rng(RANDOM_SEED)
ray_directions.extend((f"random_{index:02d}", random_generator.normal(size=n_groups)) for index in range(RANDOM_RAY_DIRECTION_COUNT))


def maximum_box_step(origin: np.ndarray, direction: np.ndarray) -> float:
    """Return the largest non-negative ray step that remains inside the box."""
    positive = direction > 0.0
    negative = direction < 0.0
    candidates = []
    if np.any(positive):
        candidates.extend(((SCREENING_RATE_UPPER_BOUND - origin[positive]) / direction[positive]).tolist())
    if np.any(negative):
        candidates.extend(((0.0 - origin[negative]) / direction[negative]).tolist())
    positive_candidates = [float(value) for value in candidates if np.isfinite(value) and value > 1e-12]
    return min(positive_candidates) if positive_candidates else 0.0


def trace_near_optimal_ray(origin: np.ndarray, limit: float, direction_name: str, direction) -> tuple[list[tuple[str, np.ndarray, float]], dict[str, float]] | None:
    """Trace one ray to its first detected regret-boundary or box-bound hit."""
    vector = normalized_direction(direction)
    vector[(origin <= 1e-12) & (vector < 0.0)] = 0.0
    vector[(origin >= SCREENING_RATE_UPPER_BOUND - 1e-12) & (vector > 0.0)] = 0.0
    if float(np.linalg.norm(vector)) <= 1e-12:
        return None
    vector = normalized_direction(vector)
    maximum_step = maximum_box_step(origin, vector)
    if maximum_step <= 0.0:
        return None

    origin_value = float(second_final_value(origin))
    evaluated = []

    def evaluate_step(distance: float, label: str) -> float:
        point = np.clip(origin + float(distance) * vector, 0.0, SCREENING_RATE_UPPER_BOUND)
        value = float(second_final_value(point))
        evaluated.append((f"{direction_name}:{label}", point, value))
        return value - limit

    previous_step = 0.0
    previous_gap = origin_value - limit
    boundary_step = maximum_step
    hit_regret_boundary = False
    for scan_index, step in enumerate(np.linspace(0.0, maximum_step, RAY_SCAN_STEPS + 1)[1:], start=1):
        gap = evaluate_step(float(step), f"scan_{scan_index:02d}")
        if gap > 0.0 and previous_gap <= 0.0:
            boundary_step = float(brentq(lambda distance: evaluate_step(distance, f"root_{len(evaluated):03d}"), previous_step, float(step), xtol=1e-7, rtol=1e-10, maxiter=100))
            hit_regret_boundary = True
            break
        previous_step = float(step)
        previous_gap = gap

    samples = [candidate for candidate in evaluated if candidate[2] <= limit + 1e-7]
    for fraction in RAY_INTERIOR_FRACTIONS:
        point = np.clip(origin + float(fraction) * boundary_step * vector, 0.0, SCREENING_RATE_UPPER_BOUND)
        value = float(second_final_value(point))
        if value <= limit + 1e-7:
            samples.append((f"{direction_name}:{fraction:.2f}", point, value))
    boundary_point = np.clip(origin + boundary_step * vector, 0.0, SCREENING_RATE_UPPER_BOUND)
    boundary_value = float(second_final_value(boundary_point))
    boundary_record = {
        "direction": direction_name,
        "origin_second_final_R": origin_value,
        "near_optimal_limit": limit,
        "boundary_step": boundary_step,
        "maximum_box_step": maximum_step,
        "hit_regret_boundary": hit_regret_boundary,
        "boundary_detection": f"first_sign_change_on_{RAY_SCAN_STEPS}_step_scan",
        "second_final_R": boundary_value,
        "gap_to_limit": boundary_value - limit,
        "regret_from_origin": boundary_value - origin_value,
        **{f"direction_{label}": float(vector[index]) for index, label in enumerate(age_labels)},
        **{f"nu_{label}": float(boundary_point[index]) for index, label in enumerate(age_labels)},
    }
    return samples, boundary_record


def sample_near_optimal_rays(origin: np.ndarray, limit: float) -> tuple[list[tuple[str, np.ndarray, float]], pd.DataFrame]:
    """Return interior ray samples and an auditable boundary table."""
    samples = [("best_found", np.asarray(origin, dtype=float).copy(), float(second_final_value(origin)))]
    boundary_records = []
    for direction_index, (direction_name, direction) in enumerate(ray_directions):
        try:
            traced = trace_near_optimal_ray(origin, limit, direction_name, direction)
        except Exception as error:
            traced = None
            boundary_records.append({"direction": direction_name, "error": f"{type(error).__name__}: {error}"})
        if traced is not None:
            direction_samples, boundary_record = traced
            samples.extend(direction_samples)
            boundary_records.append(boundary_record)
        if direction_index == 0 or (direction_index + 1) % 20 == 0 or direction_index + 1 == len(ray_directions):
            print(f"Completed {direction_index + 1}/{len(ray_directions)} near-optimal rays")
    return samples, pd.DataFrame(boundary_records)

# %% [markdown]
# ## 6. Select minimum-intensity and fairness-oriented policies

# %%
def weighted_intensity(screening_rates) -> float:
    """Return population-weighted screening intensity."""
    return float(np.asarray(screening_rates, dtype=float) @ populations)


def weighted_intensity_gradient(_screening_rates) -> np.ndarray:
    """Return the constant weighted-intensity gradient."""
    return populations.copy()


def allocation_variance(screening_rates) -> float:
    """Return population-weighted variance of age-specific intensities."""
    rates = np.asarray(screening_rates, dtype=float)
    mean = float(rates @ populations)
    return float(((rates - mean) ** 2) @ populations)


def allocation_variance_gradient(screening_rates) -> np.ndarray:
    """Return the analytic gradient of allocation variance."""
    rates = np.asarray(screening_rates, dtype=float)
    mean = float(rates @ populations)
    return 2.0 * populations * (rates - mean)


outcome_cache = {"point": None, "value": None, "gradient": None}


def evaluate_outcome_variance(screening_rates) -> tuple[float, np.ndarray]:
    """Return cached exact outcome-variance value and gradient."""
    point = np.asarray(screening_rates, dtype=float).reshape(-1)
    if outcome_cache["point"] is None or not np.array_equal(point, outcome_cache["point"]):
        gradient, value = final_state_value_and_gradient(point, outcome_variance_value, return_value=True)
        outcome_cache.update(point=point.copy(), value=float(value), gradient=np.asarray(gradient, dtype=float))
    return outcome_cache["value"], outcome_cache["gradient"]


def outcome_variance_cached(screening_rates) -> float:
    """Return cached exact reopened outcome variance."""
    return evaluate_outcome_variance(screening_rates)[0]


def outcome_variance_gradient(screening_rates) -> np.ndarray:
    """Return cached exact gradient of reopened outcome variance."""
    return evaluate_outcome_variance(screening_rates)[1].copy()


def select_secondary_starts(samples: list[tuple[str, np.ndarray, float]], objective) -> list[tuple[str, np.ndarray]]:
    """Select distinct low-objective feasible starts from the radial sample."""
    scored = sorted(((float(objective(point)), name, np.asarray(point, dtype=float)) for name, point, _value in samples), key=lambda item: item[0])
    selected = [("best_found", best_found_solution.copy())]
    for _score, name, point in scored:
        if min(np.linalg.norm(point - existing[1]) for existing in selected) >= 0.05:
            selected.append((name, point.copy()))
        if len(selected) == MAX_SECONDARY_STARTS:
            break
    return selected


def solve_secondary_policy(policy_name: str, objective, gradient, samples: list[tuple[str, np.ndarray, float]], constraint: OptimizationConstraint) -> tuple[np.ndarray, list[dict[str, object]], list[tuple[str, np.ndarray, float]]]:
    """Refine one secondary policy from targeted starts with a sampled fallback."""
    starts = select_secondary_starts(samples, objective)
    fallback_name, fallback_point = min(((name, point) for name, point, _value in samples), key=lambda item: float(objective(item[1])))
    candidates = [(f"sample:{fallback_name}", np.asarray(fallback_point, dtype=float), float(objective(fallback_point)))]
    epidemic_candidates = []
    audit_rows = []
    for start_name, start in starts:
        problem = OptimizationProblem(initial=start, objective=objective, gradient=gradient, bounds=BOUNDS, constraints=(constraint,))
        try:
            result = minimize_problem(problem, method="SLSQP", tol=1e-9, options=SLSQP_OPTIONS)
        except Exception as error:
            audit_rows.append({"policy": policy_name, "start": start_name, "success": False, "valid": False, "error": f"{type(error).__name__}: {error}"})
            continue
        solution = np.clip(np.asarray(result.solution, dtype=float), 0.0, SCREENING_RATE_UPPER_BOUND)
        epidemic_value = float(second_final_value(solution))
        criterion_value = float(objective(solution))
        constraint_slack = float(near_optimal_limit - epidemic_value)
        valid = bool(result.success and np.all(np.isfinite(solution)) and np.isfinite(criterion_value) and constraint_slack >= -1e-7)
        if np.all(np.isfinite(solution)) and np.isfinite(epidemic_value):
            epidemic_candidates.append((f"{policy_name}:{start_name}", solution.copy(), epidemic_value))
        audit_rows.append({
            "policy": policy_name,
            "start": start_name,
            "success": bool(result.success),
            "valid": valid,
            "iterations": int(result.nit),
            "function_evaluations": int(result.nfev),
            "criterion_value": criterion_value,
            "second_final_R": epidemic_value,
            "constraint_slack": constraint_slack,
            "message": str(result.message),
            **{f"solution_nu_{label}": float(solution[index]) for index, label in enumerate(age_labels)},
        })
        if valid:
            candidates.append((f"SLSQP:{start_name}", solution, criterion_value))
    _method, best_solution, _score = min(candidates, key=lambda item: item[2])
    return np.asarray(best_solution, dtype=float), audit_rows, epidemic_candidates


secondary_optimizer_rows = []
stabilization_rows = []
stabilized = False
for stabilization_pass in range(MAX_STABILIZATION_PASSES):
    incumbent_before = float(best_found_value)
    near_optimal_limit = float(best_found_value + NEAR_OPTIMAL_EPSILON)
    ray_samples, ray_boundaries = sample_near_optimal_rays(best_found_solution, near_optimal_limit)
    ray_best_name, ray_best_solution, ray_best_value = min(ray_samples, key=lambda item: item[2])
    if ray_best_value < best_found_value - INCUMBENT_UPDATE_TOLERANCE:
        best_method = f"radial sample:{ray_best_name}"
        best_found_solution = np.asarray(ray_best_solution, dtype=float)
        best_found_value = float(ray_best_value)
        stabilization_rows.append({"pass": stabilization_pass + 1, "incumbent_before": incumbent_before, "near_optimal_limit": near_optimal_limit, "ray_best": ray_best_value, "secondary_best": np.nan, "action": "update_from_radial_sample", "incumbent_after": best_found_value, "source": best_method})
        continue

    near_optimal_constraint = OptimizationConstraint(
        kind="ineq",
        function=lambda rates: near_optimal_limit - exact_problem.objective(rates),
        gradient=lambda rates: -exact_problem.gradient(rates),
    )
    minimum_T_solution, minimum_T_rows, minimum_T_epidemic = solve_secondary_policy("minimum_T", weighted_intensity, weighted_intensity_gradient, ray_samples, near_optimal_constraint)
    allocation_fair_solution, allocation_rows, allocation_epidemic = solve_secondary_policy("allocation_fair", allocation_variance, allocation_variance_gradient, ray_samples, near_optimal_constraint)
    outcome_fair_solution, outcome_rows, outcome_epidemic = solve_secondary_policy("outcome_fair", outcome_variance_cached, outcome_variance_gradient, ray_samples, near_optimal_constraint)
    for row in minimum_T_rows + allocation_rows + outcome_rows:
        row["stabilization_pass"] = stabilization_pass + 1
        secondary_optimizer_rows.append(row)
    discovered = minimum_T_epidemic + allocation_epidemic + outcome_epidemic + [
        ("minimum_T", minimum_T_solution, float(second_final_value(minimum_T_solution))),
        ("allocation_fair", allocation_fair_solution, float(second_final_value(allocation_fair_solution))),
        ("outcome_fair", outcome_fair_solution, float(second_final_value(outcome_fair_solution))),
    ]
    discovered_name, discovered_solution, discovered_value = min(discovered, key=lambda item: item[2])
    if discovered_value < best_found_value - INCUMBENT_UPDATE_TOLERANCE:
        best_method = f"secondary search:{discovered_name}"
        best_found_solution = np.asarray(discovered_solution, dtype=float)
        best_found_value = float(discovered_value)
        stabilization_rows.append({"pass": stabilization_pass + 1, "incumbent_before": incumbent_before, "near_optimal_limit": near_optimal_limit, "ray_best": ray_best_value, "secondary_best": discovered_value, "action": "update_from_secondary_endpoint", "incumbent_after": best_found_value, "source": best_method})
        continue
    stabilization_rows.append({"pass": stabilization_pass + 1, "incumbent_before": incumbent_before, "near_optimal_limit": near_optimal_limit, "ray_best": ray_best_value, "secondary_best": discovered_value, "action": "stable", "incumbent_after": best_found_value, "source": best_method})
    stabilized = True
    break

if not stabilized:
    raise RuntimeError("The best-found reference did not stabilize; increase MAX_STABILIZATION_PASSES before interpreting the near-optimal set")
near_optimal_limit = float(best_found_value + NEAR_OPTIMAL_EPSILON)
secondary_optimizer_runs = pd.DataFrame(secondary_optimizer_rows)
stabilization_history = pd.DataFrame(stabilization_rows)
representative_solutions = {
    "best_found": best_found_solution,
    "minimum_T": minimum_T_solution,
    "allocation_fair": allocation_fair_solution,
    "outcome_fair": outcome_fair_solution,
}

analysis_summary = pd.DataFrame({
    "best_method": [best_method],
    "best_found_second_final_R": [best_found_value],
    "near_optimal_epsilon": [NEAR_OPTIMAL_EPSILON],
    "near_optimal_limit": [near_optimal_limit],
    "weighted_intensity_T": [float(best_found_solution @ populations)],
    "radial_sample_points": [len(ray_samples)],
    "stabilization_passes": [len(stabilization_rows)],
})
display(analysis_summary)

# %% [markdown]
# ## 7. Diagnose the near-optimal set and fit affine relations

# %%
def policy_diagnostics(screening_rates) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    """Return scalar diagnostics and model-derived vectors for one policy."""
    rates = np.asarray(screening_rates, dtype=float)
    result = predict_policy(rates)
    first_state = np.asarray(result.cumulative[0], dtype=float)
    second_state = np.asarray(result.cumulative[1], dtype=float)
    lambda_eff = np.asarray(model.calc_effective_infectiousness_from_screening(rates), dtype=float)
    first_value = float(first_state @ populations)
    second_value = float(second_state @ populations)
    mean_rate = float(rates @ populations)
    mean_second = float(second_state @ populations)
    diagnostics = {
        "first_final_R": first_value,
        "second_final_R": second_value,
        "regret": second_value - best_found_value,
        "weighted_intensity_T": mean_rate,
        "allocation_variance": float(((rates - mean_rate) ** 2) @ populations),
        "outcome_variance": float(((second_state - mean_second) ** 2) @ populations),
        "screening_R0": effective_reproduction_number(np.ones(n_groups), open_parameters.transmission_matrix, lambda_eff),
        "reopen_R": effective_reproduction_number(1.0 - first_state, open_parameters.transmission_matrix, open_parameters.effective_infectiousness),
        "weighted_lambda_eff": float(lambda_eff @ populations),
    }
    return diagnostics, first_state, second_state, lambda_eff


candidate_records = [("best_found", "epidemic optimum", "best_found", best_found_solution)]
candidate_records.extend((name, "radial sample", name.split(":", 1)[0], solution) for name, solution, _value in ray_samples)
candidate_records.extend((name, "representative", f"representative:{name}", solution) for name, solution in representative_solutions.items())

deduplicated_records = []
for name, source, sampling_group, point in candidate_records:
    point = np.asarray(point, dtype=float)
    if not any(np.linalg.norm(point - existing[3]) <= 1e-6 for existing in deduplicated_records):
        deduplicated_records.append((name, source, sampling_group, point))

near_optimal_rows = []
near_optimal_rates = []
near_optimal_first_states = []
near_optimal_second_states = []
near_optimal_lambdas = []
for name, source, sampling_group, point in deduplicated_records:
    diagnostics, first_state, second_state, lambda_eff = policy_diagnostics(point)
    if diagnostics["second_final_R"] <= near_optimal_limit + 1e-7:
        near_optimal_rows.append({"name": name, "source": source, "sampling_group": sampling_group, **diagnostics, **{f"nu_{label}": point[index] for index, label in enumerate(age_labels)}})
        near_optimal_rates.append(point)
        near_optimal_first_states.append(first_state)
        near_optimal_second_states.append(second_state)
        near_optimal_lambdas.append(lambda_eff)

near_optimal_policies = pd.DataFrame(near_optimal_rows)
near_optimal_rates = np.asarray(near_optimal_rates, dtype=float)
near_optimal_first_states = np.asarray(near_optimal_first_states, dtype=float)
near_optimal_second_states = np.asarray(near_optimal_second_states, dtype=float)
near_optimal_lambdas = np.asarray(near_optimal_lambdas, dtype=float)
if near_optimal_rates.shape[0] < n_groups + 1:
    raise RuntimeError("Fewer than 17 distinct policies were found, so a 16-dimensional affine relation is not identifiable")


def pca_relation(matrix: np.ndarray, sampling_groups: np.ndarray, space: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Fit one descriptive affine relation and audit it on held-out rays."""
    values = np.asarray(matrix, dtype=float)
    groups = np.asarray(sampling_groups, dtype=str)
    unique_groups = np.unique(groups)
    shuffled_groups = np.random.default_rng(RANDOM_SEED).permutation(unique_groups)
    training_group_count = min(unique_groups.size, max(1, int(np.ceil(0.8 * unique_groups.size))))
    training_groups = set(shuffled_groups[:training_group_count])
    training_mask = np.asarray([group in training_groups for group in groups])
    while int(training_mask.sum()) < n_groups + 1 and training_group_count < unique_groups.size:
        training_groups.add(shuffled_groups[training_group_count])
        training_group_count += 1
        training_mask = np.asarray([group in training_groups for group in groups])
    training = values[training_mask]
    held_out = values[~training_mask]
    if training.shape[0] < n_groups + 1:
        raise RuntimeError(f"Too few training policies to identify a 16-dimensional affine relation in {space}")
    center = training.mean(axis=0)
    centered_training = training - center
    _left, singular_values, right_vectors = np.linalg.svd(centered_training, full_matrices=False)
    variance = singular_values ** 2
    explained = variance / variance.sum() if float(variance.sum()) > 0.0 else np.zeros_like(variance)
    spectrum = pd.DataFrame({
        "space": space,
        "component": np.arange(1, singular_values.size + 1),
        "singular_value": singular_values,
        "explained_variance_ratio": explained,
        "cumulative_explained_variance": np.cumsum(explained),
    })
    normal = right_vectors[-1]
    if normal[int(np.argmax(np.abs(normal)))] < 0.0:
        normal = -normal
    intercept = float(normal @ center)
    training_residuals = training @ normal - intercept
    held_out_residuals = held_out @ normal - intercept if held_out.size else np.asarray([], dtype=float)
    coordinate_scale = float(np.sqrt(np.mean(np.var(training, axis=0))))
    coefficients = pd.DataFrame({
        "space": space,
        "age_group": age_labels,
        "coefficient": normal,
        "center": center,
        "intercept": intercept,
    })
    summary = pd.DataFrame({
        "space": [space],
        "equation": ["sum_i coefficient_i * x_i = intercept"],
        "training_points": [training.shape[0]],
        "held_out_points": [held_out.shape[0]],
        "training_ray_groups": [training_group_count],
        "held_out_ray_groups": [unique_groups.size - training_group_count],
        "training_residual_standard_deviation": [float(training_residuals.std(ddof=0))],
        "training_max_abs_residual": [float(np.max(np.abs(training_residuals)))],
        "held_out_residual_standard_deviation": [float(held_out_residuals.std(ddof=0)) if held_out_residuals.size else np.nan],
        "held_out_max_abs_residual": [float(np.max(np.abs(held_out_residuals))) if held_out_residuals.size else np.nan],
        "coordinate_rms_scale": [coordinate_scale],
        "held_out_normalized_residual_standard_deviation": [float(held_out_residuals.std(ddof=0) / coordinate_scale) if held_out_residuals.size and coordinate_scale > 0.0 else np.nan],
        "smallest_component_explained_variance_ratio": [float(explained[-1])],
    })
    scores = (values - center) @ right_vectors[:2].T
    return spectrum, coefficients, summary, scores


sampling_groups = near_optimal_policies["sampling_group"].to_numpy(dtype=str)
rate_spectrum, rate_relation, rate_relation_summary, rate_scores = pca_relation(near_optimal_rates, sampling_groups, "screening_rates")
lambda_spectrum, lambda_relation, lambda_relation_summary, lambda_scores = pca_relation(near_optimal_lambdas, sampling_groups, "effective_infectiousness")
susceptible_spectrum, susceptible_relation, susceptible_relation_summary, susceptible_scores = pca_relation(1.0 - near_optimal_first_states, sampling_groups, "first_terminal_susceptible")
pca_spectrum = pd.concat([rate_spectrum, lambda_spectrum, susceptible_spectrum], ignore_index=True)
affine_relations = pd.concat([rate_relation, lambda_relation, susceptible_relation], ignore_index=True)
affine_relation_summary = pd.concat([rate_relation_summary, lambda_relation_summary, susceptible_relation_summary], ignore_index=True)

mechanistic_columns = ("reopen_R", "screening_R0", "first_final_R", "weighted_lambda_eff", "weighted_intensity_T")
mechanistic_rows = []
for column in mechanistic_columns:
    values = near_optimal_policies[column].to_numpy(dtype=float)
    mean = float(values.mean())
    mechanistic_rows.append({
        "quantity": column,
        "mean": mean,
        "standard_deviation": float(values.std(ddof=0)),
        "coefficient_of_variation": float(values.std(ddof=0) / abs(mean)) if mean != 0.0 else np.nan,
        "minimum": float(values.min()),
        "maximum": float(values.max()),
        "range": float(values.max() - values.min()),
    })
mechanistic_diagnostics = pd.DataFrame(mechanistic_rows)

representative_rows = []
for name, solution in representative_solutions.items():
    diagnostics, _first, _second, _lambda = policy_diagnostics(solution)
    strict_second_final = float(final_state_value(predict_policy(solution, STRICT_PREDICTION_KWARGS).final, populations))
    representative_rows.append({
        "policy": name,
        **diagnostics,
        "strict_second_final_R": strict_second_final,
        "strict_minus_canonical": strict_second_final - diagnostics["second_final_R"],
        "near_optimal_slack": near_optimal_limit - diagnostics["second_final_R"],
        **{f"nu_{label}": solution[index] for index, label in enumerate(age_labels)},
    })
representative_strategies = pd.DataFrame(representative_rows)
if np.any(representative_strategies["near_optimal_slack"] < -1e-7):
    raise RuntimeError("At least one representative policy violates the exact near-optimal constraint")
if float(near_optimal_policies["regret"].min()) < -INCUMBENT_UPDATE_TOLERANCE:
    raise RuntimeError("The sampled set contains a materially better policy than the stabilized best-found reference")
if float(representative_strategies["strict_minus_canonical"].abs().max()) > 1e-6:
    warnings.warn("Strict and canonical second-final predictions differ by more than 1e-6", RuntimeWarning)

display(representative_strategies[["policy", "second_final_R", "regret", "weighted_intensity_T", "allocation_variance", "outcome_variance", "reopen_R"]])
display(mechanistic_diagnostics)

# %% [markdown]
# ## 8. Plot policy profiles and near-optimal-set diagnostics

# %%
if not SHOW_FIGURES_INLINE:
    import matplotlib

    matplotlib.use("Agg")
import matplotlib.pyplot as plt


age_positions = np.arange(n_groups)
profile_fig, profile_ax = plt.subplots(figsize=(12, 6), constrained_layout=True)
for name, solution in representative_solutions.items():
    profile_ax.plot(age_positions, solution, marker="o", linewidth=1.6, markersize=4, label=name)
profile_ax.set_xticks(age_positions, age_labels, rotation=45, ha="right")
profile_ax.set_xlabel("Age group")
profile_ax.set_ylabel(r"Screening intensity $\nu_i$")
profile_ax.set_title("Representative near-optimal screening allocations")
profile_ax.grid(axis="y", alpha=0.25)
profile_ax.legend()
profile_fig.savefig(OUTPUT_DIR / "representative_age_profiles.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(profile_fig)

pca_fig, pca_ax = plt.subplots(figsize=(8.5, 6.5), constrained_layout=True)
pca_scatter = pca_ax.scatter(rate_scores[:, 0], rate_scores[:, 1], c=near_optimal_policies["weighted_intensity_T"], cmap="viridis", s=45, edgecolors="black", linewidths=0.35)
pca_ax.set_xlabel("Screening-rate PC1 score")
pca_ax.set_ylabel("Screening-rate PC2 score")
pca_ax.set_title("Representative sample of the near-optimal policy set")
pca_fig.colorbar(pca_scatter, ax=pca_ax, label="Weighted screening intensity T")
pca_fig.savefig(OUTPUT_DIR / "near_optimal_pca_projection.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(pca_fig)

tradeoff_fig, tradeoff_axes = plt.subplots(1, 2, figsize=(13, 5.5), constrained_layout=True)
tradeoff_scatter = tradeoff_axes[0].scatter(near_optimal_policies["weighted_intensity_T"], near_optimal_policies["allocation_variance"], c=near_optimal_policies["regret"], cmap="magma", s=45, edgecolors="black", linewidths=0.35)
tradeoff_axes[0].set_xlabel("Weighted screening intensity T")
tradeoff_axes[0].set_ylabel("Allocation variance")
tradeoff_axes[0].set_title("Resource-equity trade-off inside the near-optimal set")
tradeoff_fig.colorbar(tradeoff_scatter, ax=tradeoff_axes[0], label="Second-final regret")
tradeoff_axes[1].scatter(near_optimal_policies["weighted_intensity_T"], near_optimal_policies["reopen_R"], c=near_optimal_policies["regret"], cmap="magma", s=45, edgecolors="black", linewidths=0.35)
tradeoff_axes[1].set_xlabel("Weighted screening intensity T")
tradeoff_axes[1].set_ylabel("Reopening effective R")
tradeoff_axes[1].set_title("Mechanistic diagnostic across near-optimal policies")
for axis in tradeoff_axes:
    axis.grid(alpha=0.25)
tradeoff_fig.savefig(OUTPUT_DIR / "near_optimal_tradeoffs.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(tradeoff_fig)

spectrum_fig, spectrum_ax = plt.subplots(figsize=(9, 5.5), constrained_layout=True)
for space, frame in pca_spectrum.groupby("space", sort=False):
    spectrum_ax.plot(frame["component"], frame["explained_variance_ratio"], marker="o", linewidth=1.4, label=space)
spectrum_ax.set_yscale("log")
spectrum_ax.set_xlabel("Principal component")
spectrum_ax.set_ylabel("Explained variance ratio (log scale)")
spectrum_ax.set_title("Effective dimensionality of the sampled near-optimal set")
spectrum_ax.grid(alpha=0.25)
spectrum_ax.legend()
spectrum_fig.savefig(OUTPUT_DIR / "near_optimal_pca_spectrum.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(spectrum_fig)

# %% [markdown]
# ## 9. Export auditable numerical results

# %%
prescreen_frame = pd.DataFrame(prescreen_points, columns=[f"nu_{label}" for label in age_labels])
prescreen_frame.insert(0, "second_final_R", prescreen_values)
prescreen_frame.insert(0, "selected_for_local_optimization", False)
prescreen_frame.loc[local_start_indices, "selected_for_local_optimization"] = True

input_summary.to_csv(OUTPUT_DIR / "input_summary.csv", index=False)
analysis_summary.to_csv(OUTPUT_DIR / "analysis_summary.csv", index=False)
prescreen_frame.to_csv(OUTPUT_DIR / "sobol_prescreen.csv", index=False)
optimizer_runs.to_csv(OUTPUT_DIR / "optimizer_runs.csv", index=False)
secondary_optimizer_runs.to_csv(OUTPUT_DIR / "secondary_optimizer_runs.csv", index=False)
stabilization_history.to_csv(OUTPUT_DIR / "stabilization_history.csv", index=False)
ray_boundaries.to_csv(OUTPUT_DIR / "radial_boundaries.csv", index=False)
near_optimal_policies.to_csv(OUTPUT_DIR / "near_optimal_points.csv", index=False)
representative_strategies.to_csv(OUTPUT_DIR / "representative_strategies.csv", index=False)
pca_spectrum.to_csv(OUTPUT_DIR / "pca_spectrum.csv", index=False)
affine_relations.to_csv(OUTPUT_DIR / "affine_relations.csv", index=False)
affine_relation_summary.to_csv(OUTPUT_DIR / "affine_relation_summary.csv", index=False)
mechanistic_diagnostics.to_csv(OUTPUT_DIR / "mechanistic_diagnostics.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "analysis_arrays.npz",
    age_labels=np.asarray(age_labels),
    population_counts=population_counts,
    populations=populations,
    contact_rates_by_setting=data.contact_rates_by_setting,
    best_found_solution=best_found_solution,
    best_found_value=best_found_value,
    near_optimal_epsilon=NEAR_OPTIMAL_EPSILON,
    near_optimal_rates=near_optimal_rates,
    near_optimal_first_states=near_optimal_first_states,
    near_optimal_second_states=near_optimal_second_states,
    near_optimal_effective_infectiousness=near_optimal_lambdas,
)

print(f"Saved China 16-age near-optimal screening analysis to {OUTPUT_DIR}")

# %%
