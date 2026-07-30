# %% [markdown]
# # First-opt buffer closure and post-wave vaccination
#
# This validation starts from the archived `51 x 51` United States closure
# study.  For each baseline R0 and fixed contact-reduction budget, it reuses the
# stored policy that minimizes the first-wave cumulative infected fraction.
# It does not rerun the closure optimization.
#
# Two separate counterfactual questions are then evaluated:
#
# 1. At the first-wave terminal state, what is the minimum age-specific vaccine
#    coverage equivalent needed to make complete reopening satisfy
#    `R_eff <= 1`?
# 2. Without vaccination, what unconstrained school/work/other buffer closure
#    should follow that first terminal state so that cumulative infections are
#    smallest after the buffer is completely removed?
#
# Thus every archived R0-budget cell defines a three-phase counterfactual:
# archived first-opt closure -> optimized buffer closure -> complete reopening.
# Home remains open and the buffer has no total-contact constraint.
# As elsewhere in the project, a non-trivial phase after a terminal state is
# the major-outbreak outcome conditional on an arbitrarily small reintroduction;
# the model does not make an infection-free population restart spontaneously.

# %%
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import brentq, minimize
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
from src.final_state import epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value
from src.models import nm_sir_age_region_closure
from src.optimizers import minimize_multistart, minimize_problem
from src.prevaccination import build_rt_target_prevaccination_problem, prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination, susceptible_after_prevaccination, total_prevaccination


DATA_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v3" / "complete.npz"
SOURCE_ARRAYS_PATH = ROOT / "outputs" / "notebook_outputs" / "us_age_region_fixed_contact_budget_grid" / "analysis_arrays.npz"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "us_age_region_first_opt_buffer_vaccination"

REGION = "840"
CONTACT_VARIANT = "reciprocal"
INITIAL_INFECTION = 0.002
OPEN_CLOSURE = np.zeros(4, dtype=float)
VACCINE_EFFICACY = 0.90
REOPEN_RT_TARGET = 1.0
BUFFER_ACTIVE_RT_TOLERANCE = 1e-10
BUFFER_OBJECTIVE_TIE_TOLERANCE = 1e-8
BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE = 1e-5
BUFFER_ROOT_RT_TOLERANCE = 1e-8
BUFFER_SLSQP_OPTIONS = {"maxiter": 200, "ftol": 1e-10, "disp": False}
BUFFER_COBYQA_OPTIONS = {"maxfev": 160, "initial_tr_radius": 0.15, "final_tr_radius": 1e-6, "disp": False}
SHOW_FIGURES_INLINE = False

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
VACCINE_SOLVER_TOLERANCE = 1e-10
VACCINE_FEASIBILITY_TOLERANCE = 1e-7
VACCINE_SOLVER_OPTIONS = {"maxiter": 1000, "ftol": 1e-10, "disp": False}
VACCINE_RANDOM_SEED = 20260730
VACCINE_RANDOM_STARTS = 4

# Set ASWD_NOTEBOOK_SMOKE=1 for a quick verification that does not write output.
SMOKE_MODE = os.environ.get("ASWD_NOTEBOOK_SMOKE", "0") == "1"
SAVE_OUTPUTS = not SMOKE_MODE


# %% [markdown]
# ## 1. Load and verify the archived first-opt grid

# %%
if not SOURCE_ARRAYS_PATH.is_file():
    raise FileNotFoundError(f"Run the fixed-contact budget grid first: {SOURCE_ARRAYS_PATH}")

with np.load(SOURCE_ARRAYS_PATH, allow_pickle=False) as source_file:
    source = {name: source_file[name].copy() for name in source_file.files}

required_source_fields = {
    "target_R0_values",
    "contact_reduction_fractions",
    "contact_volume_by_setting",
    "maximum_closable_contact_reduction",
    "first_opt_closures",
    "first_opt_first_final",
    "first_opt_second_final",
    "setting_names",
    "age_labels",
    "population_counts",
    "contact_rates_by_setting",
    "contact_variant",
    "region_code",
    "region_name",
    "population_year",
    "R0_at_k1",
}
missing_fields = sorted(required_source_fields.difference(source))
if missing_fields:
    raise RuntimeError(f"Archived analysis is missing fields: {missing_fields}")

all_r0_values = np.asarray(source["target_R0_values"], dtype=float)
all_budget_fractions = np.asarray(source["contact_reduction_fractions"], dtype=float)
all_first_opt_closures = np.asarray(source["first_opt_closures"], dtype=float)
all_source_first_final = np.asarray(source["first_opt_first_final"], dtype=float)
all_source_reopened_final = np.asarray(source["first_opt_second_final"], dtype=float)

if SMOKE_MODE:
    r0_source_indices = np.unique(np.array([0, len(all_r0_values) // 2, len(all_r0_values) - 1], dtype=int))
    budget_source_indices = np.unique(np.array([0, len(all_budget_fractions) // 2, len(all_budget_fractions) - 1], dtype=int))
else:
    r0_source_indices = np.arange(len(all_r0_values), dtype=int)
    budget_source_indices = np.arange(len(all_budget_fractions), dtype=int)

study_r0_values = all_r0_values[r0_source_indices]
study_budget_fractions = all_budget_fractions[budget_source_indices]
first_opt_closures = all_first_opt_closures[np.ix_(r0_source_indices, budget_source_indices, np.arange(4))]
source_first_final = all_source_first_final[np.ix_(r0_source_indices, budget_source_indices)]
source_reopened_final = all_source_reopened_final[np.ix_(r0_source_indices, budget_source_indices)]

data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
age_labels = tuple(data.age_labels)
population_counts = np.asarray(data.population_counts, dtype=float)
population_weights = np.asarray(data.populations, dtype=float)
setting_to_index = {name: index for index, name in enumerate(setting_names)}
home_index = setting_to_index["home"]
closable_names = ("school", "work", "other")
closable_indices = np.array([setting_to_index[name] for name in closable_names], dtype=int)

if setting_names != EXPECTED_SETTING_NAMES or setting_names != tuple(source["setting_names"].tolist()):
    raise RuntimeError("Setting names no longer match the archived closure grid")
if age_labels != tuple(source["age_labels"].tolist()):
    raise RuntimeError("Age groups no longer match the archived closure grid")
if data.region_code != str(source["region_code"].item()) or data.region_code != REGION:
    raise RuntimeError("Region identity no longer matches the archived closure grid")
if data.contact_variant != str(source["contact_variant"].item()) or data.contact_variant != CONTACT_VARIANT:
    raise RuntimeError("Contact variant no longer matches the archived closure grid")
if int(source["population_year"].item()) != 2015:
    raise RuntimeError("Expected the archived 2015 population inputs")
np.testing.assert_allclose(population_counts, source["population_counts"], atol=0.0, rtol=0.0)
np.testing.assert_allclose(data.contact_rates_by_setting, source["contact_rates_by_setting"], atol=0.0, rtol=0.0)

contact_volume_by_setting = np.asarray(source["contact_volume_by_setting"], dtype=float)
closable_contact_volumes = contact_volume_by_setting[closable_indices]
maximum_closable_contact_reduction = float(source["maximum_closable_contact_reduction"].item())
total_contact_volume = float(contact_volume_by_setting.sum())
r0_at_k1 = float(source["R0_at_k1"].item())

expected_grid_shape = (len(study_r0_values), len(study_budget_fractions))
if first_opt_closures.shape != (*expected_grid_shape, 4):
    raise RuntimeError("Archived first-opt closure array has an unexpected shape")
if np.any(first_opt_closures < -1e-12) or np.any(first_opt_closures > 1.0 + 1e-12):
    raise RuntimeError("Archived first-opt closures must lie in [0, 1]")
if np.any(np.abs(first_opt_closures[..., home_index]) > 1e-12):
    raise RuntimeError("Home closure changed despite being fixed open")

achieved_reductions = np.einsum("rbs,s->rb", first_opt_closures[..., closable_indices], closable_contact_volumes)
target_reductions = study_budget_fractions[None, :] * maximum_closable_contact_reduction
if np.max(np.abs(achieved_reductions - target_reductions)) > 1e-9:
    raise RuntimeError("An archived first-opt policy violates its fixed contact-reduction budget")

contact_definition = pd.DataFrame({
    "setting": setting_names,
    "baseline_contacts_per_person_day": contact_volume_by_setting,
    "baseline_contact_share": contact_volume_by_setting / total_contact_volume,
    "closure_status": ["fixed open" if name == "home" else "optimized in archived first-opt grid" for name in setting_names],
})
display(contact_definition)


# %% [markdown]
# ## 2. Recompute age-specific terminal states

# The archived file contains scalar population-weighted outcomes and complete
# closure vectors.  Age-specific first and reopened terminal states must be
# recomputed because they are required by the vaccination problem.

# %%
def build_model(k: float) -> nm_sir_age_region_closure:
    """Build the United States age-structured model at one transmission scale."""
    return nm_sir_age_region_closure(
        i0=INITIAL_INFECTION,
        contact_rates_by_setting=data.contact_rates_by_setting,
        population_counts=population_counts,
        age_labels=age_labels,
        region_name=data.region_name,
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
    )


def baseline_r0(model: nm_sir_age_region_closure) -> float:
    """Return the all-open spectral-radius R0."""
    return effective_reproduction_number(np.ones(len(age_labels)), model.get_attr("totmat"), model.get_attr("lambda_eff"))


grid_shape = expected_grid_shape
n_ages = len(age_labels)
first_cumulative_by_age = np.empty((*grid_shape, n_ages), dtype=float)
reopened_cumulative_by_age = np.empty((*grid_shape, n_ages), dtype=float)
first_susceptible_by_age = np.empty((*grid_shape, n_ages), dtype=float)
first_final = np.empty(grid_shape, dtype=float)
reopened_final = np.empty(grid_shape, dtype=float)
reopened_increment = np.empty(grid_shape, dtype=float)
reopen_rt_before_vaccine = np.empty(grid_shape, dtype=float)
achieved_r0_values = np.empty(len(study_r0_values), dtype=float)
open_transmission_matrices = []
open_effective_infectiousness = []

for r0_index, target_r0 in enumerate(study_r0_values):
    model = build_model(k=float(target_r0 / r0_at_k1))
    achieved_r0_values[r0_index] = baseline_r0(model)
    if not np.isclose(achieved_r0_values[r0_index], target_r0, atol=1e-10, rtol=1e-10):
        raise RuntimeError(f"R0 calibration failed for target {target_r0}")
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    open_transmission_matrices.append(np.asarray(open_parameters.transmission_matrix, dtype=float).copy())
    open_effective_infectiousness.append(np.asarray(open_parameters.effective_infectiousness, dtype=float).copy())

    for budget_index, closure in enumerate(first_opt_closures[r0_index]):
        result = predict_age_region_closure_final_states(model, initial_state, open_parameters, (closure, OPEN_CLOSURE), **PREDICTION_KWARGS)
        first_state = np.asarray(result.cumulative[0], dtype=float)
        reopened_state = np.asarray(result.final, dtype=float)
        state_after_first = epidemic_state_after_terminal(initial_state, first_state)
        susceptible_after_first = np.asarray(state_after_first.susceptible, dtype=float)

        first_cumulative_by_age[r0_index, budget_index] = first_state
        reopened_cumulative_by_age[r0_index, budget_index] = reopened_state
        first_susceptible_by_age[r0_index, budget_index] = susceptible_after_first
        first_final[r0_index, budget_index] = float(final_state_value(first_state, population_weights))
        reopened_final[r0_index, budget_index] = float(final_state_value(reopened_state, population_weights))
        reopened_increment[r0_index, budget_index] = reopened_final[r0_index, budget_index] - first_final[r0_index, budget_index]
        reopen_rt_before_vaccine[r0_index, budget_index] = effective_reproduction_number(susceptible_after_first, open_parameters.transmission_matrix, open_parameters.effective_infectiousness)

    print(f"Recomputed states for R0 {r0_index + 1}/{len(study_r0_values)}: {target_r0:.4f}")

open_transmission_matrices = np.asarray(open_transmission_matrices, dtype=float)
open_effective_infectiousness = np.asarray(open_effective_infectiousness, dtype=float)
np.testing.assert_allclose(first_final, source_first_final, atol=2e-8, rtol=2e-8)
np.testing.assert_allclose(reopened_final, source_reopened_final, atol=2e-8, rtol=2e-8)

if np.any(first_cumulative_by_age < -1e-10) or np.any(reopened_cumulative_by_age > 1.0 + 1e-10):
    raise RuntimeError("A recomputed cumulative state lies outside [0, 1]")
if np.any(reopened_cumulative_by_age < first_cumulative_by_age - 1e-9):
    raise RuntimeError("A reopened cumulative state is smaller than its first-wave state")


# %% [markdown]
# ## 3. Best validated vaccination solution before complete reopening

# `coverage[i]` is the fraction of age group `i` represented by vaccine doses.
# The existing pre-vaccination model applies
# `susceptible_after = susceptible_before - efficacy * coverage`; therefore the
# result is an idealized susceptible-targeted coverage equivalent.  It should
# not be interpreted as random vaccination of people with unknown immune status.
# "No renewed outbreak" means that an arbitrarily small reintroduction does not
# enter the deterministic major-outbreak branch after complete reopening.
# Here "minimum" denotes the smallest feasible result found by deterministic
# multistart SLSQP, not a mathematical certificate of the eight-dimensional
# global optimum.

# %%
vaccine_efficacy_by_age = np.full(n_ages, VACCINE_EFFICACY, dtype=float)
vaccine_rng = np.random.default_rng(VACCINE_RANDOM_SEED)


def vaccine_rt(coverage, susceptible, transmission_matrix, effective_infectiousness) -> float:
    """Return complete-reopening R_eff after one vaccine allocation."""
    return reproduction_number_after_prevaccination(
        coverage,
        vaccine_efficacy_by_age,
        susceptible=susceptible,
        transmission_matrix=transmission_matrix,
        effective_infectiousness=effective_infectiousness,
    )


def move_to_feasibility(candidate, upper_bounds, susceptible, transmission_matrix, effective_infectiousness) -> np.ndarray:
    """Move one bounded candidate toward the feasible upper-bound point."""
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


def solve_minimum_vaccine(susceptible, transmission_matrix, effective_infectiousness) -> dict:
    """Minimize population-weighted coverage subject to complete-reopening R_eff <= 1."""
    susceptible = np.asarray(susceptible, dtype=float)
    upper_bounds = prevaccination_coverage_upper_bounds(susceptible, vaccine_efficacy_by_age)
    rt_before = effective_reproduction_number(susceptible, transmission_matrix, effective_infectiousness)
    if rt_before <= REOPEN_RT_TARGET + 1e-12:
        zero = np.zeros(n_ages, dtype=float)
        return {"coverage": zero, "total": 0.0, "rt_after": rt_before, "status": "not_required", "best_start": "zero", "valid_runs": 0, "objective_spread": 0.0, "used_gradient": True}

    rt_at_upper = vaccine_rt(upper_bounds, susceptible, transmission_matrix, effective_infectiousness)
    if rt_at_upper > REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE:
        return {"coverage": np.full(n_ages, np.nan), "total": np.nan, "rt_after": rt_at_upper, "status": "infeasible_at_bounds", "best_start": "none", "valid_runs": 0, "objective_spread": np.nan, "used_gradient": False}

    radial_start = move_to_feasibility(np.zeros(n_ages), upper_bounds, susceptible, transmission_matrix, effective_infectiousness)
    random_starts = tuple(
        (
            f"random feasible {start_index + 1}",
            move_to_feasibility(upper_bounds * vaccine_rng.random(n_ages), upper_bounds, susceptible, transmission_matrix, effective_infectiousness),
        )
        for start_index in range(VACCINE_RANDOM_STARTS)
    )
    starts = (("radial feasible", radial_start), ("full upper bounds", upper_bounds), ("zero", np.zeros(n_ages, dtype=float)), *random_starts)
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
                return vaccine_rt(solution, susceptible, transmission_matrix, effective_infectiousness) <= REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE

            multistart = minimize_multistart(
                problem,
                starts,
                optimizer=minimize_problem,
                result_validator=result_is_valid,
                method="SLSQP",
                tol=VACCINE_SOLVER_TOLERANCE,
                options=VACCINE_SOLVER_OPTIONS,
            )
            solution = np.asarray(multistart.best_result.solution, dtype=float)
            valid_scores = np.array([run.score for run in multistart.runs if run.valid], dtype=float)
            return {
                "coverage": solution,
                "total": total_prevaccination(solution, population_weights),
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


minimum_vaccine_coverage = np.empty((*grid_shape, n_ages), dtype=float)
minimum_vaccine_total = np.empty(grid_shape, dtype=float)
reopen_rt_after_vaccine = np.empty(grid_shape, dtype=float)
vaccine_status = np.empty(grid_shape, dtype="U24")
vaccine_best_start = np.empty(grid_shape, dtype="U24")
vaccine_valid_runs = np.empty(grid_shape, dtype=int)
vaccine_objective_spread = np.empty(grid_shape, dtype=float)
vaccine_used_gradient = np.empty(grid_shape, dtype=bool)

for r0_index, target_r0 in enumerate(study_r0_values):
    transmission_matrix = open_transmission_matrices[r0_index]
    effective_infectiousness = open_effective_infectiousness[r0_index]
    for budget_index in range(len(study_budget_fractions)):
        solution = solve_minimum_vaccine(first_susceptible_by_age[r0_index, budget_index], transmission_matrix, effective_infectiousness)
        minimum_vaccine_coverage[r0_index, budget_index] = solution["coverage"]
        minimum_vaccine_total[r0_index, budget_index] = solution["total"]
        reopen_rt_after_vaccine[r0_index, budget_index] = solution["rt_after"]
        vaccine_status[r0_index, budget_index] = solution["status"]
        vaccine_best_start[r0_index, budget_index] = solution["best_start"]
        vaccine_valid_runs[r0_index, budget_index] = solution["valid_runs"]
        vaccine_objective_spread[r0_index, budget_index] = solution["objective_spread"]
        vaccine_used_gradient[r0_index, budget_index] = solution["used_gradient"]
    print(f"Solved vaccination for R0 {r0_index + 1}/{len(study_r0_values)}: {target_r0:.4f}")

if np.any(vaccine_status == "infeasible_at_bounds"):
    raise RuntimeError("At least one grid cell cannot reach R_eff <= 1 within the vaccine bounds")
if np.any(minimum_vaccine_coverage < -1e-8) or np.any(minimum_vaccine_coverage > 1.0 + 1e-8):
    raise RuntimeError("A vaccine allocation lies outside [0, 1]")
if np.any(vaccine_efficacy_by_age * minimum_vaccine_coverage > first_susceptible_by_age + 1e-8):
    raise RuntimeError("A vaccine allocation removes more susceptible mass than is available")
if np.any(reopen_rt_after_vaccine > REOPEN_RT_TARGET + VACCINE_FEASIBILITY_TOLERANCE):
    raise RuntimeError("A reported vaccine solution does not satisfy the reopening R_eff target")
if np.any(minimum_vaccine_total[reopen_rt_before_vaccine <= REOPEN_RT_TARGET + 1e-12] > 1e-12):
    raise RuntimeError("A positive vaccine amount was assigned where vaccination is not required")


# %% [markdown]
# ## 4. Optimize one unconstrained buffer closure at every archived grid cell

# The buffer has three free controls: school, work, and other. Home remains
# open. There is deliberately no contact-budget constraint. Candidate points
# are generated from a deterministic 64-point Sobol design, seven rays through
# the three-dimensional box, and neighboring grid solutions, followed by local
# polishing. Threshold roots are only candidate generators; the selected
# solution is always scored by the original objective: cumulative infection
# after the buffer is completely removed.
#
# The objective can have a nearly flat valley. We therefore report both the
# strict best validated candidate and the contact-volume range among candidates
# within `BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE` of it. The displayed allocation is
# chosen from candidates tied to numerical tolerance, with smaller contact loss
# used only as a secondary tie-break.

# %%
BUFFER_RAY_DIRECTIONS = np.asarray(
    ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0, 1.0, 0.0), (1.0, 0.0, 1.0), (0.0, 1.0, 1.0), (1.0, 1.0, 1.0)),
    dtype=float,
)
BUFFER_BOUNDS = [(0.0, 1.0)] * len(closable_indices)
BUFFER_GLOBAL_DESIGN = qmc.Sobol(d=len(closable_indices), scramble=False).random_base2(m=6)


def full_buffer_closure(reduced_closure) -> np.ndarray:
    """Insert a three-setting buffer vector into the four-setting closure."""
    reduced = np.clip(np.asarray(reduced_closure, dtype=float).reshape(-1), 0.0, 1.0)
    if reduced.shape != (len(closable_indices),):
        raise ValueError("reduced_closure must contain school, work, and other")
    closure = OPEN_CLOSURE.copy()
    closure[closable_indices] = reduced
    return closure


def buffer_contact_reduction(reduced_closure) -> float:
    """Return the buffer's contact reduction per person-day."""
    return float(closable_contact_volumes @ np.asarray(reduced_closure, dtype=float))


def build_buffer_evaluator(model, state_after_first, terminal_open_parameters, direct_reopened_state):
    """Build one cached buffer-then-reopen evaluator from a fixed first terminal state."""
    cache = {}
    direct_state = np.asarray(direct_reopened_state, dtype=float).copy()

    def evaluate(reduced_closure):
        reduced = np.clip(np.asarray(reduced_closure, dtype=float).reshape(-1), 0.0, 1.0)
        key = tuple(np.round(reduced, 12))
        if key not in cache:
            if np.all(reduced == 0.0):
                buffer_state = direct_state.copy()
                reopened_state = direct_state.copy()
            else:
                result = predict_age_region_closure_final_states(
                    model,
                    state_after_first,
                    terminal_open_parameters,
                    (full_buffer_closure(reduced), OPEN_CLOSURE),
                    **PREDICTION_KWARGS,
                )
                buffer_state = np.asarray(result.cumulative[0], dtype=float)
                reopened_state = np.asarray(result.cumulative[1], dtype=float)
            buffer_value = float(final_state_value(buffer_state, population_weights))
            reopened_value = float(final_state_value(reopened_state, population_weights))
            susceptible_after_buffer = np.asarray(state_after_first.total, dtype=float) - buffer_state
            reopen_rt = effective_reproduction_number(
                susceptible_after_buffer,
                terminal_open_parameters.transmission_matrix,
                terminal_open_parameters.effective_infectiousness,
            )
            cache[key] = (buffer_state, reopened_state, buffer_value, reopened_value, float(reopen_rt))
        return cache[key]

    return evaluate, cache


def optimize_buffer_closure(evaluate, first_reduced_closure, warm_starts=()) -> dict:
    """Return the best validated unconstrained buffer closure for one grid cell."""
    candidate_sources = {}

    def add_candidate(source, candidate):
        reduced = np.clip(np.asarray(candidate, dtype=float).reshape(-1), 0.0, 1.0)
        if reduced.shape == (len(closable_indices),) and np.all(np.isfinite(reduced)):
            key = tuple(np.round(reduced, 10))
            candidate_sources.setdefault(key, []).append(str(source))

    zero = np.zeros(len(closable_indices), dtype=float)
    add_candidate("zero", zero)
    add_candidate("all closed", np.ones(len(closable_indices), dtype=float))
    add_candidate("archived first-opt", first_reduced_closure)
    for uniform_value in (0.25, 0.50, 0.75):
        add_candidate(f"uniform {uniform_value:.2f}", np.full(len(closable_indices), uniform_value))
    for design_index, design_point in enumerate(BUFFER_GLOBAL_DESIGN):
        add_candidate(f"Sobol box point {design_index + 1}", design_point)
    for warm_index, warm_start in enumerate(warm_starts):
        add_candidate(f"neighbor warm {warm_index + 1}", warm_start)

    threshold_roots = []
    for ray_index, direction in enumerate(BUFFER_RAY_DIRECTIONS):
        lower_value = evaluate(zero)[4] - 1.0
        upper_value = evaluate(direction)[4] - 1.0
        if abs(lower_value) <= BUFFER_ROOT_RT_TOLERANCE:
            root = zero.copy()
        elif abs(upper_value) <= BUFFER_ROOT_RT_TOLERANCE:
            root = direction.copy()
        elif lower_value * upper_value < 0.0:
            try:
                root_scale = brentq(lambda scale: evaluate(scale * direction)[4] - 1.0, 0.0, 1.0, xtol=1e-9, rtol=1e-10, maxiter=100)
                root = root_scale * direction
            except (RuntimeError, ValueError):
                continue
        else:
            continue
        threshold_roots.append(root)
        add_candidate(f"threshold ray {ray_index + 1}", root)

    constrained_successes = 0
    root_ranking = sorted(threshold_roots, key=lambda candidate: evaluate(candidate)[3])
    for root_index, root in enumerate(root_ranking[:3]):
        try:
            result = minimize(
                lambda candidate: evaluate(candidate)[2],
                x0=root,
                method="SLSQP",
                bounds=BUFFER_BOUNDS,
                constraints=({"type": "eq", "fun": lambda candidate: evaluate(candidate)[4] - 1.0},),
                options=BUFFER_SLSQP_OPTIONS,
            )
        except (RuntimeError, ValueError):
            continue
        if np.all(np.isfinite(result.x)) and abs(evaluate(result.x)[4] - 1.0) <= 1e-5:
            constrained_successes += int(bool(result.success))
            add_candidate(f"threshold polish {root_index + 1}", result.x)

    preliminarily_scored = sorted(
        ((evaluate(np.asarray(key, dtype=float))[3], np.asarray(key, dtype=float)) for key in candidate_sources),
        key=lambda item: item[0],
    )
    local_successes = 0
    for local_index, (_, start) in enumerate(preliminarily_scored[:3]):
        method = "SLSQP" if local_index == 0 else "COBYQA"
        options = BUFFER_SLSQP_OPTIONS if method == "SLSQP" else BUFFER_COBYQA_OPTIONS
        try:
            result = minimize(lambda candidate: evaluate(candidate)[3], x0=start, method=method, bounds=BUFFER_BOUNDS, options=options)
        except (RuntimeError, ValueError):
            continue
        if np.all(np.isfinite(result.x)):
            local_successes += int(bool(result.success))
            add_candidate(f"raw-objective {method} {local_index + 1}", result.x)

    scored = []
    for key, sources in candidate_sources.items():
        reduced = np.asarray(key, dtype=float)
        outcome = evaluate(reduced)
        scored.append({
            "reduced": reduced,
            "source": " + ".join(sources),
            "buffer_state": outcome[0],
            "reopened_state": outcome[1],
            "buffer_value": outcome[2],
            "reopened_value": outcome[3],
            "reopen_rt_after_buffer": outcome[4],
            "contact_reduction": buffer_contact_reduction(reduced),
        })

    strict_best_value = min(candidate["reopened_value"] for candidate in scored)
    tied = [candidate for candidate in scored if candidate["reopened_value"] <= strict_best_value + BUFFER_OBJECTIVE_TIE_TOLERANCE]
    selected = min(tied, key=lambda candidate: (candidate["contact_reduction"], candidate["reopened_value"]))
    near = [candidate for candidate in scored if candidate["reopened_value"] <= strict_best_value + BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE]
    selected.update({
        "strict_best_value": float(strict_best_value),
        "near_contact_reduction_low": float(min(candidate["contact_reduction"] for candidate in near)),
        "near_contact_reduction_high": float(max(candidate["contact_reduction"] for candidate in near)),
        "candidate_count": len(scored),
        "threshold_root_count": len(threshold_roots),
        "constrained_successes": constrained_successes,
        "local_successes": local_successes,
    })
    return selected


buffer_closures = np.empty((*grid_shape, 4), dtype=float)
buffer_cumulative_by_age = np.empty((*grid_shape, n_ages), dtype=float)
buffer_reopened_cumulative_by_age = np.empty((*grid_shape, n_ages), dtype=float)
buffer_final = np.empty(grid_shape, dtype=float)
buffer_reopened_final = np.empty(grid_shape, dtype=float)
first_to_buffer_increment = np.empty(grid_shape, dtype=float)
buffer_to_reopen_increment = np.empty(grid_shape, dtype=float)
buffer_reopen_rt = np.empty(grid_shape, dtype=float)
buffer_contact_reduction_per_person_day = np.empty(grid_shape, dtype=float)
buffer_contact_reduction_fraction = np.empty(grid_shape, dtype=float)
buffer_contact_reduction_fraction_all_contacts = np.empty(grid_shape, dtype=float)
buffer_near_total_low = np.empty(grid_shape, dtype=float)
buffer_near_total_high = np.empty(grid_shape, dtype=float)
buffer_strict_best_objective = np.empty(grid_shape, dtype=float)
buffer_solver_source = np.empty(grid_shape, dtype="U256")
buffer_solver_status = np.empty(grid_shape, dtype="U32")
buffer_solver_nfev = np.empty(grid_shape, dtype=int)
buffer_candidate_count = np.empty(grid_shape, dtype=int)
buffer_threshold_root_count = np.empty(grid_shape, dtype=int)
buffer_constrained_successes = np.empty(grid_shape, dtype=int)
buffer_local_successes = np.empty(grid_shape, dtype=int)

for r0_index, target_r0 in enumerate(study_r0_values):
    model = build_model(k=float(target_r0 / r0_at_k1))
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    terminal_open_parameters = final_state_parameters_after_terminal(open_parameters)

    for budget_index in range(len(study_budget_fractions)):
        first_state = first_cumulative_by_age[r0_index, budget_index]
        state_after_first = epidemic_state_after_terminal(initial_state, first_state)
        direct_state = reopened_cumulative_by_age[r0_index, budget_index]
        evaluate, objective_cache = build_buffer_evaluator(model, state_after_first, terminal_open_parameters, direct_state)

        if reopen_rt_before_vaccine[r0_index, budget_index] <= 1.0 + BUFFER_ACTIVE_RT_TOLERANCE:
            reduced = np.zeros(len(closable_indices), dtype=float)
            outcome = evaluate(reduced)
            solution = {
                "reduced": reduced,
                "source": "not required: complete-reopening R_eff <= 1",
                "buffer_state": outcome[0],
                "reopened_state": outcome[1],
                "buffer_value": outcome[2],
                "reopened_value": outcome[3],
                "reopen_rt_after_buffer": outcome[4],
                "contact_reduction": 0.0,
                "strict_best_value": outcome[3],
                "near_contact_reduction_low": 0.0,
                "near_contact_reduction_high": 0.0,
                "candidate_count": 1,
                "threshold_root_count": 0,
                "constrained_successes": 0,
                "local_successes": 0,
            }
            status = "not required"
        else:
            warm_starts = []
            if budget_index > 0:
                warm_starts.append(buffer_closures[r0_index, budget_index - 1, closable_indices])
            if r0_index > 0:
                warm_starts.append(buffer_closures[r0_index - 1, budget_index, closable_indices])
            solution = optimize_buffer_closure(evaluate, first_opt_closures[r0_index, budget_index, closable_indices], warm_starts)
            solution["nfev"] = len(objective_cache)
            status = "best validated" if solution["constrained_successes"] + solution["local_successes"] > 0 else "candidate only"

        closure = full_buffer_closure(solution["reduced"])
        buffer_closures[r0_index, budget_index] = closure
        buffer_cumulative_by_age[r0_index, budget_index] = solution["buffer_state"]
        buffer_reopened_cumulative_by_age[r0_index, budget_index] = solution["reopened_state"]
        buffer_final[r0_index, budget_index] = solution["buffer_value"]
        buffer_reopened_final[r0_index, budget_index] = solution["reopened_value"]
        first_to_buffer_increment[r0_index, budget_index] = solution["buffer_value"] - first_final[r0_index, budget_index]
        buffer_to_reopen_increment[r0_index, budget_index] = solution["reopened_value"] - solution["buffer_value"]
        buffer_reopen_rt[r0_index, budget_index] = solution["reopen_rt_after_buffer"]
        buffer_contact_reduction_per_person_day[r0_index, budget_index] = solution["contact_reduction"]
        buffer_contact_reduction_fraction[r0_index, budget_index] = solution["contact_reduction"] / maximum_closable_contact_reduction
        buffer_contact_reduction_fraction_all_contacts[r0_index, budget_index] = solution["contact_reduction"] / total_contact_volume
        buffer_near_total_low[r0_index, budget_index] = solution["near_contact_reduction_low"] / maximum_closable_contact_reduction
        buffer_near_total_high[r0_index, budget_index] = solution["near_contact_reduction_high"] / maximum_closable_contact_reduction
        buffer_strict_best_objective[r0_index, budget_index] = solution["strict_best_value"]
        buffer_solver_source[r0_index, budget_index] = solution["source"]
        buffer_solver_status[r0_index, budget_index] = status
        buffer_solver_nfev[r0_index, budget_index] = int(solution.get("nfev", 0))
        buffer_candidate_count[r0_index, budget_index] = int(solution["candidate_count"])
        buffer_threshold_root_count[r0_index, budget_index] = int(solution["threshold_root_count"])
        buffer_constrained_successes[r0_index, budget_index] = int(solution["constrained_successes"])
        buffer_local_successes[r0_index, budget_index] = int(solution["local_successes"])

    active_count = int(np.count_nonzero(reopen_rt_before_vaccine[r0_index] > 1.0 + BUFFER_ACTIVE_RT_TOLERANCE))
    print(f"Solved buffer closure for R0 {r0_index + 1}/{len(study_r0_values)}: {target_r0:.4f} ({active_count} active cells)")

buffer_improvement_over_direct_reopening = reopened_final - buffer_reopened_final

if np.any(buffer_closures < -1e-10) or np.any(buffer_closures > 1.0 + 1e-10):
    raise RuntimeError("A buffer closure lies outside [0, 1]")
if np.any(np.abs(buffer_closures[..., home_index]) > 1e-12):
    raise RuntimeError("The buffer changed home closure")
if np.any(buffer_cumulative_by_age < first_cumulative_by_age - 1e-8):
    raise RuntimeError("A buffer terminal state is smaller than its first terminal state")
if np.any(buffer_reopened_cumulative_by_age < buffer_cumulative_by_age - 1e-8):
    raise RuntimeError("A post-buffer reopened state is smaller than its buffer terminal state")
if np.any(buffer_reopened_final > reopened_final + 1e-7):
    raise RuntimeError("A best-validated buffer is worse than using no buffer")
if np.any(buffer_improvement_over_direct_reopening < -1e-7):
    raise RuntimeError("A reported buffer has a negative improvement over direct reopening")
if np.any(buffer_reopened_final > buffer_strict_best_objective + BUFFER_OBJECTIVE_TIE_TOLERANCE + 1e-10):
    raise RuntimeError("The tie-broken buffer exceeds the allowed objective tolerance")

sample_cells = sorted({(0, 0), (len(study_r0_values) // 2, len(study_budget_fractions) // 2), (len(study_r0_values) - 1, len(study_budget_fractions) - 1)})
for r0_index, budget_index in sample_cells:
    model = build_model(k=float(study_r0_values[r0_index] / r0_at_k1))
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    full_sequence = predict_age_region_closure_final_states(
        model,
        initial_state,
        open_parameters,
        (first_opt_closures[r0_index, budget_index], buffer_closures[r0_index, budget_index], OPEN_CLOSURE),
        **PREDICTION_KWARGS,
    )
    np.testing.assert_allclose(full_sequence.cumulative[0], first_cumulative_by_age[r0_index, budget_index], atol=2e-8, rtol=2e-8)
    np.testing.assert_allclose(full_sequence.cumulative[1], buffer_cumulative_by_age[r0_index, budget_index], atol=2e-8, rtol=2e-8)
    np.testing.assert_allclose(full_sequence.cumulative[2], buffer_reopened_cumulative_by_age[r0_index, budget_index], atol=2e-8, rtol=2e-8)


# %% [markdown]
# ## 5. Auditable tables

# %%
grid_rows = []
buffer_state_rows = []
vaccine_rows = []
for r0_index, target_r0 in enumerate(study_r0_values):
    for budget_index, budget_fraction in enumerate(study_budget_fractions):
        first_closure = first_opt_closures[r0_index, budget_index]
        buffer_closure = buffer_closures[r0_index, budget_index]
        vaccine_coverage = minimum_vaccine_coverage[r0_index, budget_index]
        vaccine_total = minimum_vaccine_total[r0_index, budget_index]
        post_vaccine_susceptible = susceptible_after_prevaccination(first_susceptible_by_age[r0_index, budget_index], vaccine_coverage, vaccine_efficacy_by_age)
        grid_rows.append({
            "target_R0": target_r0,
            "achieved_R0": achieved_r0_values[r0_index],
            "first_stage_contact_reduction_fraction_of_closable_settings": budget_fraction,
            "first_stage_contact_reduction_fraction_of_all_contacts": budget_fraction * maximum_closable_contact_reduction / total_contact_volume,
            "first_stage_contact_reduction_per_person_day": budget_fraction * maximum_closable_contact_reduction,
            "first_stage_home_closure": first_closure[setting_to_index["home"]],
            "first_stage_school_closure": first_closure[setting_to_index["school"]],
            "first_stage_work_closure": first_closure[setting_to_index["work"]],
            "first_stage_other_closure": first_closure[setting_to_index["other"]],
            "first_terminal_cumulative_infected_fraction": first_final[r0_index, budget_index],
            "direct_reopening_cumulative_infected_fraction_without_buffer": reopened_final[r0_index, budget_index],
            "direct_reopening_incremental_infected_fraction_without_buffer": reopened_increment[r0_index, budget_index],
            "reopen_R_eff_before_vaccine": reopen_rt_before_vaccine[r0_index, budget_index],
            "best_validated_susceptible_targeted_vaccine_coverage_equivalent": minimum_vaccine_total[r0_index, budget_index],
            "reopen_R_eff_after_vaccine": reopen_rt_after_vaccine[r0_index, budget_index],
            "vaccine_solver_status": vaccine_status[r0_index, budget_index],
            "vaccine_solver_best_start": vaccine_best_start[r0_index, budget_index],
            "vaccine_solver_valid_runs": vaccine_valid_runs[r0_index, budget_index],
            "vaccine_solver_objective_spread": vaccine_objective_spread[r0_index, budget_index],
            "vaccine_solver_used_analytic_gradient": vaccine_used_gradient[r0_index, budget_index],
            "buffer_contact_reduction_fraction_of_maximum_closable": buffer_contact_reduction_fraction[r0_index, budget_index],
            "buffer_contact_reduction_fraction_of_all_contacts": buffer_contact_reduction_fraction_all_contacts[r0_index, budget_index],
            "buffer_contact_reduction_per_person_day": buffer_contact_reduction_per_person_day[r0_index, budget_index],
            "buffer_candidate_near_optimal_total_low_fraction": buffer_near_total_low[r0_index, budget_index],
            "buffer_candidate_near_optimal_total_high_fraction": buffer_near_total_high[r0_index, budget_index],
            "buffer_candidate_near_optimal_objective_tolerance": BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE,
            "buffer_home_closure": buffer_closure[setting_to_index["home"]],
            "buffer_school_closure": buffer_closure[setting_to_index["school"]],
            "buffer_work_closure": buffer_closure[setting_to_index["work"]],
            "buffer_other_closure": buffer_closure[setting_to_index["other"]],
            "buffer_terminal_cumulative_infected_fraction": buffer_final[r0_index, budget_index],
            "buffer_phase_incremental_infected_fraction": first_to_buffer_increment[r0_index, budget_index],
            "post_buffer_reopening_cumulative_infected_fraction": buffer_reopened_final[r0_index, budget_index],
            "post_buffer_reopening_incremental_infected_fraction": buffer_to_reopen_increment[r0_index, budget_index],
            "improvement_over_direct_reopening": buffer_improvement_over_direct_reopening[r0_index, budget_index],
            "post_buffer_reopening_strict_best_candidate_objective": buffer_strict_best_objective[r0_index, budget_index],
            "complete_reopening_R_eff_at_buffer_terminal_state": buffer_reopen_rt[r0_index, budget_index],
            "buffer_solver_status": buffer_solver_status[r0_index, budget_index],
            "buffer_solver_selected_source": buffer_solver_source[r0_index, budget_index],
            "buffer_solver_unique_evaluations": buffer_solver_nfev[r0_index, budget_index],
            "buffer_solver_candidate_count": buffer_candidate_count[r0_index, budget_index],
            "buffer_solver_threshold_root_count": buffer_threshold_root_count[r0_index, budget_index],
            "buffer_solver_successful_threshold_polishes": buffer_constrained_successes[r0_index, budget_index],
            "buffer_solver_successful_local_polishes": buffer_local_successes[r0_index, budget_index],
        })
        for age_index, age_label in enumerate(age_labels):
            buffer_state_rows.append({
                "target_R0": target_r0,
                "first_stage_contact_reduction_fraction": budget_fraction,
                "age_group": age_label,
                "population_count": population_counts[age_index],
                "population_share": population_weights[age_index],
                "first_terminal_cumulative_infected_fraction_within_age": first_cumulative_by_age[r0_index, budget_index, age_index],
                "buffer_terminal_cumulative_infected_fraction_within_age": buffer_cumulative_by_age[r0_index, budget_index, age_index],
                "post_buffer_reopening_cumulative_infected_fraction_within_age": buffer_reopened_cumulative_by_age[r0_index, budget_index, age_index],
                "buffer_phase_incremental_infected_fraction_within_age": buffer_cumulative_by_age[r0_index, budget_index, age_index] - first_cumulative_by_age[r0_index, budget_index, age_index],
                "post_buffer_reopening_incremental_infected_fraction_within_age": buffer_reopened_cumulative_by_age[r0_index, budget_index, age_index] - buffer_cumulative_by_age[r0_index, budget_index, age_index],
            })

            dose_contribution = population_weights[age_index] * vaccine_coverage[age_index]
            vaccine_rows.append({
                "target_R0": target_r0,
                "first_stage_contact_reduction_fraction": budget_fraction,
                "age_group": age_label,
                "population_count": population_counts[age_index],
                "population_share": population_weights[age_index],
                "vaccine_efficacy": vaccine_efficacy_by_age[age_index],
                "coverage_equivalent_within_age": vaccine_coverage[age_index],
                "population_weighted_dose_contribution": dose_contribution,
                "share_of_all_doses": 0.0 if vaccine_total <= 0.0 else dose_contribution / vaccine_total,
                "effective_susceptible_reduction_within_age": vaccine_efficacy_by_age[age_index] * vaccine_coverage[age_index],
                "susceptible_fraction_after_vaccine": post_vaccine_susceptible[age_index],
                "equivalent_dose_count": population_counts[age_index] * vaccine_coverage[age_index],
            })

grid_summary = pd.DataFrame(grid_rows)
buffer_summary = grid_summary[[
    "target_R0",
    "achieved_R0",
    "first_stage_contact_reduction_fraction_of_closable_settings",
    "first_terminal_cumulative_infected_fraction",
    "buffer_contact_reduction_fraction_of_maximum_closable",
    "buffer_contact_reduction_fraction_of_all_contacts",
    "buffer_contact_reduction_per_person_day",
    "buffer_candidate_near_optimal_total_low_fraction",
    "buffer_candidate_near_optimal_total_high_fraction",
    "buffer_home_closure",
    "buffer_school_closure",
    "buffer_work_closure",
    "buffer_other_closure",
    "buffer_terminal_cumulative_infected_fraction",
    "buffer_phase_incremental_infected_fraction",
    "direct_reopening_cumulative_infected_fraction_without_buffer",
    "post_buffer_reopening_cumulative_infected_fraction",
    "post_buffer_reopening_incremental_infected_fraction",
    "improvement_over_direct_reopening",
    "complete_reopening_R_eff_at_buffer_terminal_state",
    "buffer_solver_status",
    "buffer_solver_selected_source",
    "buffer_solver_unique_evaluations",
    "buffer_solver_candidate_count",
    "buffer_solver_threshold_root_count",
    "buffer_solver_successful_threshold_polishes",
    "buffer_solver_successful_local_polishes",
]].copy()
buffer_states_by_age = pd.DataFrame(buffer_state_rows)
vaccine_allocation_by_age = pd.DataFrame(vaccine_rows)

display(buffer_summary.head())
display(vaccine_allocation_by_age.head(2 * n_ages))


# %% [markdown]
# ## 6. Figures

# Every panel below uses the archived first-stage contact budget on the x-axis
# and baseline R0 on the y-axis. Each buffer value was optimized independently
# after the corresponding archived first-opt terminal state.

# %%
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


vaccine_figure, vaccine_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
rt_image = vaccine_axes[0].pcolormesh(study_budget_fractions, study_r0_values, reopen_rt_before_vaccine, shading="nearest", cmap="viridis")
vaccine_axes[0].contour(study_budget_fractions, study_r0_values, reopen_rt_before_vaccine, levels=[1.0], colors="white", linewidths=1.4)
vaccine_axes[0].set_title("Complete-reopening R_eff before vaccination")
coverage_image = vaccine_axes[1].pcolormesh(study_budget_fractions, study_r0_values, minimum_vaccine_total, shading="nearest", cmap="magma", vmin=0.0)
vaccine_axes[1].set_title("Best validated susceptible-targeted coverage equivalent")
for axis in vaccine_axes:
    axis.set_xlabel("Contact reduction / maximum closable contact volume")
    axis.set_ylabel("Baseline R0")
vaccine_figure.colorbar(rt_image, ax=vaccine_axes[0], label="R_eff")
vaccine_figure.colorbar(coverage_image, ax=vaccine_axes[1], label="Population-weighted coverage equivalent")
vaccine_figure.suptitle(f"Vaccination after archived first-opt closure: {data.region_name}")

buffer_total_figure, buffer_total_axis = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)
buffer_total_image = buffer_total_axis.pcolormesh(study_budget_fractions, study_r0_values, buffer_contact_reduction_fraction, shading="nearest", cmap="magma", vmin=0.0, vmax=1.0)
buffer_total_axis.set_title("Best-validated buffer closure total")
buffer_total_axis.set_xlabel("First-stage contact reduction / maximum closable contact volume")
buffer_total_axis.set_ylabel("Baseline R0")
buffer_total_figure.colorbar(buffer_total_image, ax=buffer_total_axis, label="Buffer contact reduction / maximum closable contact volume")

buffer_allocation_figure, buffer_allocation_axes = plt.subplots(1, 3, figsize=(16.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
for axis, setting_name in zip(buffer_allocation_axes, closable_names, strict=True):
    allocation_image = axis.pcolormesh(
        study_budget_fractions,
        study_r0_values,
        buffer_closures[..., setting_to_index[setting_name]],
        shading="nearest",
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
    )
    axis.set_title(f"Buffer {setting_name} closure")
    axis.set_xlabel("First-stage contact-reduction fraction")
    axis.set_ylabel("Baseline R0")
buffer_allocation_figure.colorbar(allocation_image, ax=buffer_allocation_axes.tolist(), label="Closure intensity")
buffer_allocation_figure.suptitle(f"Buffer allocation with no total-budget constraint; home fixed open: {data.region_name}")

buffer_outcome_figure, buffer_outcome_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
buffer_terminal_image = buffer_outcome_axes[0].pcolormesh(study_budget_fractions, study_r0_values, buffer_final, shading="nearest", cmap="viridis", vmin=0.0, vmax=1.0)
buffer_outcome_axes[0].set_title("Final state under best-validated buffer")
reopened_terminal_image = buffer_outcome_axes[1].pcolormesh(study_budget_fractions, study_r0_values, buffer_reopened_final, shading="nearest", cmap="viridis", vmin=0.0, vmax=1.0)
buffer_outcome_axes[1].set_title("Final state after buffer removal")
for axis in buffer_outcome_axes:
    axis.set_xlabel("First-stage contact-reduction fraction")
    axis.set_ylabel("Baseline R0")
buffer_outcome_figure.colorbar(buffer_terminal_image, ax=buffer_outcome_axes[0], label="Population-weighted cumulative infected fraction")
buffer_outcome_figure.colorbar(reopened_terminal_image, ax=buffer_outcome_axes[1], label="Population-weighted cumulative infected fraction")
buffer_outcome_figure.suptitle("The two terminal states produced by the best-validated buffer closure")

buffer_increment_figure, buffer_increment_axes = plt.subplots(1, 3, figsize=(16.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
first_to_buffer_image = buffer_increment_axes[0].pcolormesh(study_budget_fractions, study_r0_values, first_to_buffer_increment, shading="nearest", cmap="magma", vmin=0.0)
buffer_increment_axes[0].set_title("Increment during buffer phase")
buffer_to_reopen_image = buffer_increment_axes[1].pcolormesh(study_budget_fractions, study_r0_values, buffer_to_reopen_increment, shading="nearest", cmap="magma", vmin=0.0)
buffer_increment_axes[1].set_title("Increment after buffer removal")
buffer_benefit_image = buffer_increment_axes[2].pcolormesh(study_budget_fractions, study_r0_values, buffer_improvement_over_direct_reopening, shading="nearest", cmap="magma", vmin=0.0)
buffer_increment_axes[2].set_title("Improvement over direct reopening")
for axis in buffer_increment_axes:
    axis.set_xlabel("First-stage contact-reduction fraction")
    axis.set_ylabel("Baseline R0")
buffer_increment_figure.colorbar(first_to_buffer_image, ax=buffer_increment_axes[0], label="Population-weighted incremental infected fraction")
buffer_increment_figure.colorbar(buffer_to_reopen_image, ax=buffer_increment_axes[1], label="Population-weighted incremental infected fraction")
buffer_increment_figure.colorbar(buffer_benefit_image, ax=buffer_increment_axes[2], label="Direct-open final minus buffer-path final")

buffer_difference_figure, buffer_difference_axis = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)
buffer_difference_image = buffer_difference_axis.pcolormesh(
    study_budget_fractions,
    study_r0_values,
    buffer_improvement_over_direct_reopening,
    shading="nearest",
    cmap="magma",
    vmin=0.0,
)
buffer_difference_axis.set_title("First-opt: second final R - final state after buffer removal")
buffer_difference_axis.set_xlabel("First-stage contact reduction / maximum closable contact volume")
buffer_difference_axis.set_ylabel("Baseline R0")
buffer_difference_figure.colorbar(buffer_difference_image, ax=buffer_difference_axis, label="Reduction in population-weighted cumulative infected fraction")

buffer_near_figure, buffer_near_axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharex=True, sharey=True, constrained_layout=True)
near_low_image = buffer_near_axes[0].pcolormesh(study_budget_fractions, study_r0_values, buffer_near_total_low, shading="nearest", cmap="magma", vmin=0.0, vmax=1.0)
buffer_near_axes[0].set_title("Smallest near-optimal candidate total")
near_high_image = buffer_near_axes[1].pcolormesh(study_budget_fractions, study_r0_values, buffer_near_total_high, shading="nearest", cmap="magma", vmin=0.0, vmax=1.0)
buffer_near_axes[1].set_title("Largest near-optimal candidate total")
for axis in buffer_near_axes:
    axis.set_xlabel("First-stage contact-reduction fraction")
    axis.set_ylabel("Baseline R0")
buffer_near_figure.colorbar(near_low_image, ax=buffer_near_axes[0], label="Fraction of maximum closable contact volume")
buffer_near_figure.colorbar(near_high_image, ax=buffer_near_axes[1], label="Fraction of maximum closable contact volume")
buffer_near_figure.suptitle(f"Candidate range within {BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE:g} of the best reopened final state")

if SHOW_FIGURES_INLINE:
    display(vaccine_figure)
    display(buffer_total_figure)
    display(buffer_allocation_figure)
    display(buffer_outcome_figure)
    display(buffer_increment_figure)
    display(buffer_difference_figure)
    display(buffer_near_figure)


# %% [markdown]
# ## 7. Export results

# %%
if SAVE_OUTPUTS:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    contact_definition.to_csv(OUTPUT_DIR / "contact_reduction_definition.csv", index=False)
    grid_summary.to_csv(OUTPUT_DIR / "grid_summary.csv", index=False)
    buffer_summary.to_csv(OUTPUT_DIR / "buffer_summary.csv", index=False)
    buffer_states_by_age.to_csv(OUTPUT_DIR / "buffer_states_by_age.csv", index=False)
    vaccine_allocation_by_age.to_csv(OUTPUT_DIR / "vaccine_allocation_by_age.csv", index=False)
    np.savez_compressed(
        OUTPUT_DIR / "analysis_arrays.npz",
        target_R0_values=study_r0_values,
        achieved_R0_values=achieved_r0_values,
        contact_reduction_fractions=study_budget_fractions,
        first_opt_closures=first_opt_closures,
        first_cumulative_by_age=first_cumulative_by_age,
        first_susceptible_by_age=first_susceptible_by_age,
        reopened_cumulative_by_age=reopened_cumulative_by_age,
        first_cumulative_infected_fraction=first_final,
        reopened_cumulative_infected_fraction=reopened_final,
        reopened_incremental_infected_fraction=reopened_increment,
        reopen_R_eff_before_vaccine=reopen_rt_before_vaccine,
        minimum_vaccine_coverage_by_age=minimum_vaccine_coverage,
        minimum_vaccine_total=minimum_vaccine_total,
        reopen_R_eff_after_vaccine=reopen_rt_after_vaccine,
        vaccine_status=vaccine_status,
        vaccine_best_start=vaccine_best_start,
        vaccine_valid_runs=vaccine_valid_runs,
        vaccine_objective_spread=vaccine_objective_spread,
        vaccine_used_analytic_gradient=vaccine_used_gradient,
        vaccine_efficacy_by_age=vaccine_efficacy_by_age,
        reopen_R_eff_target=REOPEN_RT_TARGET,
        buffer_closures=buffer_closures,
        buffer_cumulative_by_age=buffer_cumulative_by_age,
        post_buffer_reopening_cumulative_by_age=buffer_reopened_cumulative_by_age,
        buffer_terminal_cumulative_infected_fraction=buffer_final,
        post_buffer_reopening_cumulative_infected_fraction=buffer_reopened_final,
        buffer_phase_incremental_infected_fraction=first_to_buffer_increment,
        post_buffer_reopening_incremental_infected_fraction=buffer_to_reopen_increment,
        improvement_over_direct_reopening=buffer_improvement_over_direct_reopening,
        complete_reopening_R_eff_at_buffer_terminal_state=buffer_reopen_rt,
        buffer_contact_reduction_per_person_day=buffer_contact_reduction_per_person_day,
        buffer_contact_reduction_fraction_of_maximum_closable=buffer_contact_reduction_fraction,
        buffer_contact_reduction_fraction_of_all_contacts=buffer_contact_reduction_fraction_all_contacts,
        buffer_candidate_near_optimal_total_low_fraction=buffer_near_total_low,
        buffer_candidate_near_optimal_total_high_fraction=buffer_near_total_high,
        buffer_strict_best_candidate_objective=buffer_strict_best_objective,
        buffer_solver_source=buffer_solver_source,
        buffer_solver_status=buffer_solver_status,
        buffer_solver_unique_evaluations=buffer_solver_nfev,
        buffer_solver_candidate_count=buffer_candidate_count,
        buffer_solver_threshold_root_count=buffer_threshold_root_count,
        buffer_solver_successful_threshold_polishes=buffer_constrained_successes,
        buffer_solver_successful_local_polishes=buffer_local_successes,
        buffer_objective_tie_tolerance=BUFFER_OBJECTIVE_TIE_TOLERANCE,
        buffer_near_optimal_objective_tolerance=BUFFER_NEAR_OPTIMAL_ABS_TOLERANCE,
        setting_names=np.asarray(setting_names),
        age_labels=np.asarray(age_labels),
        population_counts=population_counts,
        population_weights=population_weights,
        contact_volume_by_setting=contact_volume_by_setting,
        maximum_closable_contact_reduction=maximum_closable_contact_reduction,
        source_analysis_arrays=str(SOURCE_ARRAYS_PATH.relative_to(ROOT)),
        region_code=data.region_code,
        region_name=data.region_name,
        contact_variant=data.contact_variant,
        population_year=2015,
    )
    vaccine_figure.savefig(OUTPUT_DIR / "minimum_vaccine_coverage_heatmap.png", dpi=200, bbox_inches="tight")
    buffer_total_figure.savefig(OUTPUT_DIR / "buffer_closure_total_heatmap.png", dpi=200, bbox_inches="tight")
    buffer_allocation_figure.savefig(OUTPUT_DIR / "buffer_closure_allocation_heatmaps.png", dpi=200, bbox_inches="tight")
    buffer_outcome_figure.savefig(OUTPUT_DIR / "buffer_terminal_reopening_outcomes_heatmaps.png", dpi=200, bbox_inches="tight")
    buffer_increment_figure.savefig(OUTPUT_DIR / "buffer_increment_heatmaps.png", dpi=200, bbox_inches="tight")
    buffer_difference_figure.savefig(OUTPUT_DIR / "first_opt_second_final_minus_buffer_removal_final_heatmap.png", dpi=200, bbox_inches="tight")
    buffer_near_figure.savefig(OUTPUT_DIR / "buffer_candidate_near_optimal_total_range_heatmaps.png", dpi=200, bbox_inches="tight")
    obsolete_output_names = (
        "buffer_budget_selection.png",
        "buffer_closure_strategy_by_r0.png",
        "buffer_first_reopened_outcomes_by_r0.png",
        "buffer_minimum_vaccine_by_r0.png",
        "buffer_vaccine_allocation_by_age.csv",
        "buffer_vaccine_allocation_by_age.png",
        "buffer_states_by_age.png",
    )
    for obsolete_name in obsolete_output_names:
        obsolete_path = OUTPUT_DIR / obsolete_name
        if obsolete_path.is_file():
            obsolete_path.unlink()
    print(f"Saved 51x51 buffer-closure and vaccination results to {OUTPUT_DIR}")
else:
    print("Smoke validation completed without writing notebook outputs")

plt.close(vaccine_figure)
plt.close(buffer_total_figure)
plt.close(buffer_allocation_figure)
plt.close(buffer_outcome_figure)
plt.close(buffer_increment_figure)
plt.close(buffer_difference_figure)
plt.close(buffer_near_figure)

# %%
