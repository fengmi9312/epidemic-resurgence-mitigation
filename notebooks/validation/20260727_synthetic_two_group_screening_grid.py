# %% [markdown]
# # Exact two-group screening landscape
#
# This validation notebook evaluates two independent continuous screening rates
# on a complete 101 x 101 grid. Screening is applied during the first epidemic
# phase and then removed completely before a possible second wave. Both first
# and reopened second terminal states are computed by the exact zero-memory
# final-state API; no interpolation table and no `lambda_arr` reconstruction is
# used in the grid or optimizer. It also compares first-wave- and second-wave-
# optimal allocations under the same population-weighted screening total and
# redraws the second-final landscape in the mechanistic coordinates
# `Delta lambda_eff,i = lambda_eff,i(0) - lambda_eff,i(nu_i)`.

# %%
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import curve_fit, minimize_scalar


def find_project_root() -> Path:
    """Find the repository root from either the project or notebook directory."""
    for candidate in (Path.cwd(), *Path.cwd().parents):
        if (candidate / "src").is_dir() and (candidate / "data_assets").is_dir():
            return candidate.resolve()
    raise RuntimeError("Project root not found")


ROOT = find_project_root()
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient
from src.models import nm_sir_age_region_screening
from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_irprop_plus, minimize_multistart, minimize_problem
from src.screening import predict_screening_final_states


OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "synthetic_two_group_screening_valley"

GROUP_LABELS = ("Group 1", "Group 2")
POPULATION_COUNTS = np.array([55.0, 45.0])
TOTAL_CONTACT_RATES = np.array([[4.5, 3.0], [11.0 / 3.0, 4.0]])
SETTING_WEIGHTS = np.array([0.28, 0.18, 0.31, 0.23])
CONTACT_RATES_BY_SETTING = SETTING_WEIGHTS[:, None, None] * TOTAL_CONTACT_RATES[None, :, :]

TARGET_R0 = 3.0
INITIAL_INFECTION = np.array([0.002, 0.003])
STEP_SIZE = 0.01
SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=STEP_SIZE)
INFECTION_AGE = np.arange(SURVIVAL.size, dtype=float) * STEP_SIZE

# Psi_screen^(1)(tau) = exp(-0.99*tau), so intensity nu_i gives
# Psi_screen,i(tau) = exp(-0.99*nu_i*tau), an effective screening hazard of
# 0.99*nu_i per day.
SCREENING_SURVIVAL_UNIT = np.exp(-0.99 * INFECTION_AGE)
NU_VALUES = np.linspace(0.0, 1.5, 101)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
SHOW_FIGURES_INLINE = False

OPTIMIZER_STARTS = (
    ("(0, 0)", np.array([0.0, 0.0])),
    ("(1.5, 1.5)", np.array([1.5, 1.5])),
    ("(0.75, 0.75)", np.array([0.75, 0.75])),
    ("(0.75, 0.30)", np.array([0.75, 0.30])),
    ("(0.30, 0.75)", np.array([0.30, 0.75])),
)
IRPROP_OPTIONS = {
    "initial_step": 0.01,
    "increase_factor": 1.2,
    "decrease_factor": 0.5,
    "min_step": 1e-5,
    "max_step": 0.05,
    "gradient_tolerance": 1e-5,
    "objective_increase_tolerance": 1e-8,
    "max_iterations": 500,
}

NEAR_OPTIMAL_EPSILON = 1e-3
NEAR_OPTIMAL_SENSITIVITY = (1e-4, 5e-4, 1e-3, 5e-3)
PROFILE_REFINEMENT_XTOL = 1e-7
PROFILE_INDEX_STEP = 2
MAX_SECONDARY_STARTS = 4
SECONDARY_OPTIMIZER_OPTIONS = {"maxiter": 300, "ftol": 1e-10, "disp": False}

FIXED_TOTAL_VALUES = np.linspace(0.0, NU_VALUES[-1], 31)
FIXED_TOTAL_SCAN_POINTS = 101
FIXED_TOTAL_REFINEMENT_XTOL = 1e-8

# %% [markdown]
# ## 1. Build and calibrate the synthetic two-group model
#
# The two groups have unequal population weights and an asymmetric contact-rate
# matrix satisfying population reciprocity, `p_1 M_12 = p_2 M_21`. The open
# model is recalibrated to `TARGET_R0`. Under the chosen unit screening survival,
# `nu_i = 1` means an additional constant detection and effective-isolation
# hazard of 0.99 per day for group `i`.

# %%
def build_model(k: float) -> nm_sir_age_region_screening:
    """Build the two-group screening model at one transmission scale."""
    return nm_sir_age_region_screening(
        i0=INITIAL_INFECTION,
        contact_rates_by_setting=CONTACT_RATES_BY_SETTING,
        population_counts=POPULATION_COUNTS,
        age_labels=GROUP_LABELS,
        region_name="Synthetic two-group population",
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
        srv_screening_unit=SCREENING_SURVIVAL_UNIT,
        chunk_size=500,
    )


def open_r0(model: nm_sir_age_region_screening) -> float:
    """Return the spectral-radius R0 of the unscreened model."""
    return effective_reproduction_number(np.ones(2), model.get_attr("totmat"), model.get_attr("lambda_eff"))


model_at_k1 = build_model(k=1.0)
r0_at_k1 = open_r0(model_at_k1)
k = TARGET_R0 / r0_at_k1
model = build_model(k=k)
achieved_r0 = open_r0(model)
populations = np.asarray(model.get_attr("populations"), dtype=float)

assert np.isclose(achieved_r0, TARGET_R0, atol=1e-10, rtol=1e-10)
assert np.allclose(model.calc_effective_infectiousness_from_screening(np.zeros(2)), model.get_attr("lambda_eff"), atol=1e-12, rtol=1e-12)
assert np.isclose(populations[0] * TOTAL_CONTACT_RATES[0, 1], populations[1] * TOTAL_CONTACT_RATES[1, 0], atol=1e-12, rtol=0.0)

display(pd.DataFrame({
    "target_R0": [TARGET_R0],
    "R0_at_k1": [r0_at_k1],
    "k": [k],
    "achieved_R0": [achieved_r0],
}))
display(pd.DataFrame(TOTAL_CONTACT_RATES, index=GROUP_LABELS, columns=GROUP_LABELS))

# %% [markdown]
# ## 2. Evaluate the exact first- and second-final grids
#
# The x coordinate is `nu_1` and the y coordinate is `nu_2`. The first phase
# uses `(nu_1, nu_2)` and the reopened phase uses `(0, 0)`. The reported second
# final state is cumulative across both phases and uses the major-outbreak branch
# conditional on reintroduction after the first terminal state.

# %%
initial_state = epidemic_state_from_model(model)
open_parameters = final_state_parameters_from_model(model)
zero_screening = np.zeros(2)
lambda_arr_before = model.get_attr("lambda_arr").copy()


def terminal_values(screening_rates):
    """Return population-weighted first and reopened second terminal values."""
    result = predict_screening_final_states(model, initial_state, open_parameters, (screening_rates, zero_screening), **PREDICTION_KWARGS)
    return final_state_value(result.cumulative[0], populations), final_state_value(result.cumulative[1], populations)


def first_final_value(screening_rates):
    """Return the controlled first-final objective with its input backend."""
    return terminal_values(screening_rates)[0]


def second_final_value(screening_rates):
    """Return the cumulative reopened second-final objective with its input backend."""
    return terminal_values(screening_rates)[1]


first_final_grid = np.empty((NU_VALUES.size, NU_VALUES.size), dtype=float)
second_final_grid = np.empty_like(first_final_grid)
for y_index, nu_2 in enumerate(NU_VALUES):
    for x_index, nu_1 in enumerate(NU_VALUES):
        first_value, second_value = terminal_values(np.array([nu_1, nu_2]))
        first_final_grid[y_index, x_index] = float(first_value)
        second_final_grid[y_index, x_index] = float(second_value)
    if y_index == 0 or (y_index + 1) % 10 == 0 or y_index + 1 == NU_VALUES.size:
        print(f"Completed {y_index + 1}/{NU_VALUES.size} rows")

assert np.all(np.isfinite(first_final_grid))
assert np.all(np.isfinite(second_final_grid))
assert np.array_equal(model.get_attr("lambda_arr"), lambda_arr_before)


def grid_minimum(values: np.ndarray) -> tuple[np.ndarray, float]:
    """Return the finite-grid global minimizer and its value."""
    y_index, x_index = np.unravel_index(np.argmin(values), values.shape)
    return np.array([NU_VALUES[x_index], NU_VALUES[y_index]]), float(values[y_index, x_index])


first_grid_solution, first_grid_value = grid_minimum(first_final_grid)
second_grid_solution, second_grid_value = grid_minimum(second_final_grid)
nu_1_mesh, nu_2_mesh = np.meshgrid(NU_VALUES, NU_VALUES)

open_lambda_eff = np.asarray(model.get_attr("lambda_eff"), dtype=float)
lambda_eff_at_intensity = np.vstack([
    np.asarray(model.calc_effective_infectiousness_from_screening(np.full(2, nu)), dtype=float)
    for nu in NU_VALUES
])
lambda_eff_reduction_values = (open_lambda_eff[None, :] - lambda_eff_at_intensity).T
delta_lambda_eff_1_values = lambda_eff_reduction_values[0]
delta_lambda_eff_2_values = lambda_eff_reduction_values[1]
delta_lambda_eff_1_mesh, delta_lambda_eff_2_mesh = np.meshgrid(delta_lambda_eff_1_values, delta_lambda_eff_2_values)

assert np.all(lambda_eff_reduction_values >= -1e-12)
assert np.all(np.diff(lambda_eff_reduction_values, axis=1) >= -1e-12)


def lambda_eff_reduction(screening_rates) -> np.ndarray:
    """Return each group's absolute reduction in effective infectiousness."""
    screened = np.asarray(model.calc_effective_infectiousness_from_screening(screening_rates), dtype=float)
    return open_lambda_eff - screened

# %% [markdown]
# ## 3. Optimize the same exact objectives
#
# Both objectives use iRprop+ with exact Torch gradients propagated through
# `nu -> lambda_eff -> first final -> reopened second final`. Five fixed starts
# are used because the reopened objective has a narrow threshold valley and is
# not globally smooth there. The exhaustive-grid point is global only on the
# evaluated 101 x 101 lattice. The best successful local run estimates the
# continuous box minimum and can therefore be slightly lower than the lattice
# minimum; neither result is used to claim a unique continuous global minimum.

# %%
def build_exact_gradient_problem(value_function) -> OptimizationProblem:
    """Build one cached exact-value/exact-gradient box problem."""
    cache = {"point": None, "value": None, "gradient": None}

    def evaluate(candidate):
        point = np.asarray(candidate, dtype=float).reshape(-1)
        if cache["point"] is None or not np.array_equal(point, cache["point"]):
            gradient, value = final_state_value_and_gradient(point, value_function, return_value=True)
            cache.update(point=point.copy(), value=float(value), gradient=np.asarray(gradient, dtype=float))
        return cache["value"], cache["gradient"]

    return OptimizationProblem(
        initial=OPTIMIZER_STARTS[0][1],
        objective=lambda candidate: evaluate(candidate)[0],
        gradient=lambda candidate: evaluate(candidate)[1].copy(),
        bounds=[(NU_VALUES[0], NU_VALUES[-1])] * 2,
    )


def optimize_value(value_function):
    """Run fixed-start exact-gradient iRprop+ and retain the best valid run."""
    problem = build_exact_gradient_problem(value_function)
    return minimize_multistart(problem, OPTIMIZER_STARTS, optimizer=minimize_irprop_plus, **IRPROP_OPTIONS)


first_optimization = optimize_value(first_final_value)
second_optimization = optimize_value(second_final_value)
first_optimizer_solution = np.asarray(first_optimization.best_result.solution, dtype=float)
second_optimizer_solution = np.asarray(second_optimization.best_result.solution, dtype=float)
first_optimizer_value = float(first_final_value(first_optimizer_solution))
second_optimizer_value = float(second_final_value(second_optimizer_solution))

comparison = pd.DataFrame([
    {"target": "first final", "method": "101x101 exhaustive-grid minimum", "nu_1": first_grid_solution[0], "nu_2": first_grid_solution[1], "value": first_grid_value},
    {"target": "first final", "method": f"best iRprop+ start {first_optimization.best_name}", "nu_1": first_optimizer_solution[0], "nu_2": first_optimizer_solution[1], "value": first_optimizer_value},
    {"target": "second final", "method": "101x101 exhaustive-grid minimum", "nu_1": second_grid_solution[0], "nu_2": second_grid_solution[1], "value": second_grid_value},
    {"target": "second final", "method": f"best iRprop+ start {second_optimization.best_name}", "nu_1": second_optimizer_solution[0], "nu_2": second_optimizer_solution[1], "value": second_optimizer_value},
])
display(comparison)

# %% [markdown]
# ## 4. Heatmaps and three-dimensional surfaces
#
# Each figure marks the minimum on the evaluated grid with a white star and the
# best corresponding optimizer solution with a red X. All figures are saved
# even when inline display is disabled, which avoids overloading the VS Code
# notebook UI.

# %%
if not SHOW_FIGURES_INLINE:
    import matplotlib

    matplotlib.use("Agg")
import matplotlib.pyplot as plt


OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def save_heatmap(values: np.ndarray, *, target_label: str, grid_solution: np.ndarray, optimizer_solution: np.ndarray, optimizer_label: str, filename: str) -> None:
    """Save one nu-by-nu heatmap with both minimizer markers."""
    fig, ax = plt.subplots(figsize=(8.5, 7), constrained_layout=True)
    image = ax.pcolormesh(NU_VALUES, NU_VALUES, values, shading="nearest", cmap="viridis")
    ax.scatter(*grid_solution, marker="*", s=210, c="white", edgecolors="black", linewidths=0.8, label="101x101 grid minimum", zorder=3, clip_on=False)
    ax.scatter(*optimizer_solution, marker="X", s=90, c="red", edgecolors="black", linewidths=0.7, label=optimizer_label, zorder=4, clip_on=False)
    ax.set_title(f"{target_label}: exact two-group screening (baseline R0 = {TARGET_R0:.2f})")
    ax.set_xlabel(r"Screening intensity $\nu_1$")
    ax.set_ylabel(r"Screening intensity $\nu_2$")
    half_step = 0.5 * (NU_VALUES[1] - NU_VALUES[0])
    ax.set_xlim(NU_VALUES[0] - half_step, NU_VALUES[-1] + half_step)
    ax.set_ylim(NU_VALUES[0] - half_step, NU_VALUES[-1] + half_step)
    ax.set_aspect("equal")
    ax.legend(loc="upper left")
    fig.colorbar(image, ax=ax, label=f"Population-weighted {target_label.lower()}")
    fig.savefig(OUTPUT_DIR / filename, dpi=200, bbox_inches="tight")
    if SHOW_FIGURES_INLINE:
        plt.show()
    plt.close(fig)


def coordinate_edges(coordinates: np.ndarray) -> np.ndarray:
    """Return cell edges for a strictly increasing non-uniform centre grid."""
    values = np.asarray(coordinates, dtype=float)
    if values.ndim != 1 or values.size < 2 or np.any(np.diff(values) <= 0.0):
        raise ValueError("coordinates must be a strictly increasing 1D array")
    midpoints = 0.5 * (values[:-1] + values[1:])
    edges = np.concatenate(([values[0] - (midpoints[0] - values[0])], midpoints, [values[-1] + (values[-1] - midpoints[-1])]))
    if values[0] >= 0.0:
        edges[0] = max(0.0, edges[0])
    return edges


def save_lambda_reduction_heatmap(values: np.ndarray, *, grid_solution: np.ndarray, optimizer_solution: np.ndarray, filename: str) -> None:
    """Save the second-final grid against exact groupwise lambda_eff reductions."""
    x_edges = coordinate_edges(delta_lambda_eff_1_values)
    y_edges = coordinate_edges(delta_lambda_eff_2_values)
    grid_coordinates = lambda_eff_reduction(grid_solution)
    optimizer_coordinates = lambda_eff_reduction(optimizer_solution)

    fig, ax = plt.subplots(figsize=(8.5, 7), constrained_layout=True)
    image = ax.pcolormesh(x_edges, y_edges, values, shading="flat", cmap="viridis")
    ax.scatter(*grid_coordinates, marker="*", s=210, c="white", edgecolors="black", linewidths=0.8, label="101x101 grid minimum", zorder=3, clip_on=False)
    ax.scatter(*optimizer_coordinates, marker="X", s=90, c="red", edgecolors="black", linewidths=0.7, label="Best iRprop+ solution", zorder=4, clip_on=False)
    ax.set_title(fr"Second final R by $\Delta\lambda_{{\mathrm{{eff}}}}$ (baseline R0 = {TARGET_R0:.2f})")
    ax.set_xlabel(r"Group 1 reduction $\Delta\lambda_{\mathrm{eff},1}=\lambda_{\mathrm{eff},1}(0)-\lambda_{\mathrm{eff},1}(\nu_1)$")
    ax.set_ylabel(r"Group 2 reduction $\Delta\lambda_{\mathrm{eff},2}=\lambda_{\mathrm{eff},2}(0)-\lambda_{\mathrm{eff},2}(\nu_2)$")
    ax.set_xlim(x_edges[0], x_edges[-1])
    ax.set_ylim(y_edges[0], y_edges[-1])
    ax.set_aspect("equal")
    ax.legend(loc="upper left")
    fig.colorbar(image, ax=ax, label="Population-weighted second final R")
    fig.savefig(OUTPUT_DIR / filename, dpi=200, bbox_inches="tight")
    if SHOW_FIGURES_INLINE:
        plt.show()
    plt.close(fig)


def save_surface(values: np.ndarray, *, target_label: str, grid_solution: np.ndarray, grid_value: float, optimizer_solution: np.ndarray, optimizer_value: float, optimizer_label: str, filename: str) -> None:
    """Save one complete 3D surface with both minimizer markers."""
    fig = plt.figure(figsize=(10, 8), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_surface(nu_1_mesh, nu_2_mesh, values, rcount=values.shape[0], ccount=values.shape[1], cmap="viridis", edgecolor="none", antialiased=True)
    ax.scatter(grid_solution[0], grid_solution[1], grid_value, marker="*", s=180, c="white", edgecolors="black", linewidths=0.8, depthshade=False, label="101x101 grid minimum")
    ax.scatter(optimizer_solution[0], optimizer_solution[1], optimizer_value, marker="X", s=80, c="red", edgecolors="black", linewidths=0.7, depthshade=False, label=optimizer_label)
    ax.set_title(f"{target_label} surface: exact two-group screening (baseline R0 = {TARGET_R0:.2f})")
    ax.set_xlabel(r"Screening intensity $\nu_1$", labelpad=10)
    ax.set_ylabel(r"Screening intensity $\nu_2$", labelpad=10)
    ax.set_zlabel(f"Population-weighted {target_label.lower()}", labelpad=10)
    half_step = 0.5 * (NU_VALUES[1] - NU_VALUES[0])
    ax.set_xlim(NU_VALUES[0] - half_step, NU_VALUES[-1] + half_step)
    ax.set_ylim(NU_VALUES[0] - half_step, NU_VALUES[-1] + half_step)
    ax.set_box_aspect((1.0, 1.0, 0.65))
    ax.view_init(elev=30, azim=-135)
    ax.legend(loc="upper left")
    fig.colorbar(surface, ax=ax, shrink=0.65, pad=0.10, label=f"Population-weighted {target_label.lower()}")
    fig.savefig(OUTPUT_DIR / filename, dpi=200, bbox_inches="tight")
    if SHOW_FIGURES_INLINE:
        plt.show()
    plt.close(fig)


save_heatmap(first_final_grid, target_label="First final R", grid_solution=first_grid_solution, optimizer_solution=first_optimizer_solution, optimizer_label="Best iRprop+ solution", filename="first_final_heatmap.png")
save_heatmap(second_final_grid, target_label="Second final R", grid_solution=second_grid_solution, optimizer_solution=second_optimizer_solution, optimizer_label="Best iRprop+ solution", filename="second_final_heatmap.png")
save_lambda_reduction_heatmap(second_final_grid, grid_solution=second_grid_solution, optimizer_solution=second_optimizer_solution, filename="second_final_heatmap_lambda_eff_reduction.png")
save_surface(first_final_grid, target_label="First final R", grid_solution=first_grid_solution, grid_value=first_grid_value, optimizer_solution=first_optimizer_solution, optimizer_value=first_optimizer_value, optimizer_label="Best iRprop+ solution", filename="first_final_surface_3d.png")
save_surface(second_final_grid, target_label="Second final R", grid_solution=second_grid_solution, grid_value=second_grid_value, optimizer_solution=second_optimizer_solution, optimizer_value=second_optimizer_value, optimizer_label="Best iRprop+ solution", filename="second_final_surface_3d.png")

# %% [markdown]
# ## 5. Compare first-opt and second-opt at the same screening total
#
# For every population-weighted total `T`, both policies satisfy exactly
#
# `p_1 * nu_1 + p_2 * nu_2 = T`, with `0 <= nu_i <= 1.5`.
#
# In two groups this feasible set is a line segment, so it can be audited more
# transparently than with a generic constrained optimizer. We scan the complete
# line, identify all resolved local minima, and refine the best candidates with
# bounded scalar optimization. First-opt and second-opt are then cross-evaluated
# under both terminal-state objectives. The uniform policy `(T, T)` is included
# as a feasible baseline because the population weights sum to one.

# %%
def fixed_total_nu_1_bounds(total: float) -> tuple[float, float]:
    """Return the exact feasible nu_1 interval at one weighted total."""
    p_1, p_2 = populations
    lower_bound, upper_bound = float(NU_VALUES[0]), float(NU_VALUES[-1])
    lower = max(lower_bound, (total - p_2 * upper_bound) / p_1)
    upper = min(upper_bound, (total - p_2 * lower_bound) / p_1)
    if lower > upper + 1e-12:
        raise ValueError(f"No feasible screening allocation for T={total}")
    return float(np.clip(lower, lower_bound, upper_bound)), float(np.clip(upper, lower_bound, upper_bound))


def fixed_total_policy(total: float, nu_1: float) -> np.ndarray:
    """Map the free coordinate nu_1 to an exactly capacity-feasible policy."""
    nu_2 = (total - populations[0] * nu_1) / populations[1]
    policy = np.array([nu_1, nu_2], dtype=float)
    policy[np.abs(policy) < 1e-13] = 0.0
    policy[np.abs(policy - NU_VALUES[-1]) < 1e-13] = NU_VALUES[-1]
    return policy


def fixed_total_optima(total: float) -> dict[str, np.ndarray | float]:
    """Find and cross-evaluate first- and second-final optima at one total."""
    lower, upper = fixed_total_nu_1_bounds(total)
    scan_nu_1 = np.linspace(lower, upper, FIXED_TOTAL_SCAN_POINTS) if upper > lower else np.array([lower])
    evaluation_cache: dict[float, tuple[np.ndarray, np.ndarray]] = {}

    def evaluate_nu_1(nu_1: float) -> tuple[np.ndarray, np.ndarray]:
        key = float(nu_1)
        if key not in evaluation_cache:
            policy = fixed_total_policy(total, key)
            outcomes = np.asarray(terminal_values(policy), dtype=float)
            evaluation_cache[key] = (policy, outcomes)
        return evaluation_cache[key]

    scan_outcomes = np.vstack([evaluate_nu_1(nu_1)[1] for nu_1 in scan_nu_1])

    def refine_target(target_index: int) -> tuple[np.ndarray, np.ndarray]:
        target_values = scan_outcomes[:, target_index]
        candidates = [evaluate_nu_1(scan_nu_1[index]) for index in range(scan_nu_1.size)]
        local_indices = [
            index
            for index in range(1, scan_nu_1.size - 1)
            if target_values[index] <= target_values[index - 1] and target_values[index] <= target_values[index + 1]
        ]
        local_indices = sorted(local_indices, key=lambda index: target_values[index])[:8]
        for index in local_indices:
            result = minimize_scalar(
                lambda nu_1: evaluate_nu_1(float(nu_1))[1][target_index],
                bounds=(float(scan_nu_1[index - 1]), float(scan_nu_1[index + 1])),
                method="bounded",
                options={"xatol": FIXED_TOTAL_REFINEMENT_XTOL},
            )
            candidates.append(evaluate_nu_1(float(result.x)))
        return min(candidates, key=lambda item: item[1][target_index])

    first_candidate = refine_target(0)
    second_candidate = refine_target(1)
    uniform_candidate = (np.full(2, total, dtype=float), np.asarray(terminal_values(np.full(2, total, dtype=float)), dtype=float))
    candidates = (first_candidate, second_candidate, uniform_candidate)
    first_policy, first_outcomes = min(candidates, key=lambda item: item[1][0])
    second_policy, second_outcomes = min(candidates, key=lambda item: item[1][1])
    uniform_policy, uniform_outcomes = uniform_candidate

    first_shares = populations * first_policy / total if total > 0.0 else np.full(2, np.nan)
    second_shares = populations * second_policy / total if total > 0.0 else np.full(2, np.nan)
    capacity_residuals = np.array([
        populations @ first_policy - total,
        populations @ second_policy - total,
        populations @ uniform_policy - total,
    ])
    if np.max(np.abs(capacity_residuals)) > 1e-10:
        raise RuntimeError(f"Fixed-total policy violates its capacity at T={total}")
    first_regret = float(second_outcomes[0] - first_outcomes[0])
    second_regret = float(first_outcomes[1] - second_outcomes[1])
    if min(first_regret, second_regret) < -1e-9:
        raise RuntimeError(f"Fixed-total cross-evaluation found a better candidate than its declared optimum at T={total}")

    return {
        "first_opt_policy": first_policy,
        "first_opt_outcomes": first_outcomes,
        "second_opt_policy": second_policy,
        "second_opt_outcomes": second_outcomes,
        "uniform_policy": uniform_policy,
        "uniform_outcomes": uniform_outcomes,
        "first_opt_shares": first_shares,
        "second_opt_shares": second_shares,
        "first_regret_using_second_opt": max(0.0, first_regret),
        "second_regret_using_first_opt": max(0.0, second_regret),
        "allocation_distance": float(0.5 * np.nansum(np.abs(first_shares - second_shares))) if total > 0.0 else 0.0,
    }


fixed_total_rows = []
for total in FIXED_TOTAL_VALUES:
    result = fixed_total_optima(float(total))
    first_policy = np.asarray(result["first_opt_policy"], dtype=float)
    second_policy = np.asarray(result["second_opt_policy"], dtype=float)
    uniform_policy = np.asarray(result["uniform_policy"], dtype=float)
    first_outcomes = np.asarray(result["first_opt_outcomes"], dtype=float)
    second_outcomes = np.asarray(result["second_opt_outcomes"], dtype=float)
    uniform_outcomes = np.asarray(result["uniform_outcomes"], dtype=float)
    first_shares = np.asarray(result["first_opt_shares"], dtype=float)
    second_shares = np.asarray(result["second_opt_shares"], dtype=float)
    fixed_total_rows.append({
        "weighted_intensity_T": total,
        "first_opt_nu_1": first_policy[0],
        "first_opt_nu_2": first_policy[1],
        "first_opt_first_final_R": first_outcomes[0],
        "first_opt_second_final_R": first_outcomes[1],
        "second_opt_nu_1": second_policy[0],
        "second_opt_nu_2": second_policy[1],
        "second_opt_first_final_R": second_outcomes[0],
        "second_opt_second_final_R": second_outcomes[1],
        "uniform_nu_1": uniform_policy[0],
        "uniform_nu_2": uniform_policy[1],
        "uniform_first_final_R": uniform_outcomes[0],
        "uniform_second_final_R": uniform_outcomes[1],
        "first_opt_group_1_resource_share": first_shares[0],
        "first_opt_group_2_resource_share": first_shares[1],
        "second_opt_group_1_resource_share": second_shares[0],
        "second_opt_group_2_resource_share": second_shares[1],
        "first_regret_using_second_opt": result["first_regret_using_second_opt"],
        "second_regret_using_first_opt": result["second_regret_using_first_opt"],
        "allocation_distance": result["allocation_distance"],
    })
    print(f"Completed fixed-total comparison at T={total:.3f}")

fixed_total_comparison = pd.DataFrame(fixed_total_rows)
display(fixed_total_comparison.iloc[np.unique(np.linspace(0, len(fixed_total_comparison) - 1, 7, dtype=int))])

fixed_fig, fixed_axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
fixed_axes[0, 0].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["first_opt_first_final_R"], ".-", label="first-opt")
fixed_axes[0, 0].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["second_opt_first_final_R"], ".-", label="second-opt")
fixed_axes[0, 0].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["uniform_first_final_R"], "--", label="uniform")
fixed_axes[0, 0].set_ylabel("Population-weighted first final R")
fixed_axes[0, 0].set_title("First-final outcome")

fixed_axes[0, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["first_opt_second_final_R"], ".-", label="first-opt")
fixed_axes[0, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["second_opt_second_final_R"], ".-", label="second-opt")
fixed_axes[0, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["uniform_second_final_R"], "--", label="uniform")
fixed_axes[0, 1].set_ylabel("Population-weighted second final R")
fixed_axes[0, 1].set_title("Second-final outcome")

fixed_axes[1, 0].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["first_regret_using_second_opt"], ".-", label="First regret of second-opt")
fixed_axes[1, 0].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["second_regret_using_first_opt"], ".-", label="Second regret of first-opt")
fixed_axes[1, 0].set_ylabel("Cross-objective regret")
fixed_axes[1, 0].set_title("Cost of optimizing the other wave")
allocation_axis = fixed_axes[1, 0].twinx()
allocation_axis.plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["allocation_distance"], "k--", linewidth=1.2, label="Allocation distance")
allocation_axis.set_ylabel("Allocation distance")
regret_lines, regret_labels = fixed_axes[1, 0].get_legend_handles_labels()
allocation_lines, allocation_labels = allocation_axis.get_legend_handles_labels()
fixed_axes[1, 0].legend(regret_lines + allocation_lines, regret_labels + allocation_labels, fontsize=8)

fixed_axes[1, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["first_opt_group_1_resource_share"], ".-", label="first-opt: Group 1")
fixed_axes[1, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["first_opt_group_2_resource_share"], ".-", label="first-opt: Group 2")
fixed_axes[1, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["second_opt_group_1_resource_share"], ".--", label="second-opt: Group 1")
fixed_axes[1, 1].plot(fixed_total_comparison["weighted_intensity_T"], fixed_total_comparison["second_opt_group_2_resource_share"], ".--", label="second-opt: Group 2")
fixed_axes[1, 1].set_ylim(-0.02, 1.02)
fixed_axes[1, 1].set_ylabel(r"Resource share $p_i\nu_i/T$")
fixed_axes[1, 1].set_title("How the two objectives allocate the same total")

for axis in fixed_axes.flat:
    axis.set_xlabel(r"Population-weighted screening total $T=p^\mathsf{T}\nu$")
    axis.grid(alpha=0.25)
    if axis is not fixed_axes[1, 0]:
        axis.legend(fontsize=8)
fixed_fig.suptitle("First-opt versus second-opt under identical screening totals")
fixed_fig.savefig(OUTPUT_DIR / "fixed_total_first_vs_second_opt.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(fixed_fig)

# %% [markdown]
# ## 6. Export numerical results

# %%
grid_results = pd.DataFrame({
    "nu_1": nu_1_mesh.ravel(),
    "nu_2": nu_2_mesh.ravel(),
    "delta_lambda_eff_1": delta_lambda_eff_1_mesh.ravel(),
    "delta_lambda_eff_2": delta_lambda_eff_2_mesh.ravel(),
    "first_final_R": first_final_grid.ravel(),
    "second_final_R": second_final_grid.ravel(),
})
grid_results.to_csv(OUTPUT_DIR / "final_state_grids.csv", index=False)
comparison.to_csv(OUTPUT_DIR / "optimizer_comparison.csv", index=False)
fixed_total_comparison.to_csv(OUTPUT_DIR / "fixed_total_policy_comparison.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "final_state_grids.npz",
    nu_values=NU_VALUES,
    first_final_R=first_final_grid,
    second_final_R=second_final_grid,
    population_counts=POPULATION_COUNTS,
    total_contact_rates=TOTAL_CONTACT_RATES,
    setting_weights=SETTING_WEIGHTS,
    contact_rates_by_setting=CONTACT_RATES_BY_SETTING,
    target_R0=TARGET_R0,
    k=k,
    first_grid_solution=first_grid_solution,
    second_grid_solution=second_grid_solution,
    first_optimizer_solution=first_optimizer_solution,
    second_optimizer_solution=second_optimizer_solution,
    lambda_eff_reduction_values=lambda_eff_reduction_values,
    fixed_total_values=FIXED_TOTAL_VALUES,
)

print(f"Saved grids, optimizer comparisons, three heatmaps, and two 3D surfaces to {OUTPUT_DIR}")

# %% [markdown]
# ## 7. Extract and interpret the near-optimal valley
#
# A valley centreline is obtained twice: first by fixing `nu_1` and refining
# the best `nu_2`, then in the reverse direction. The two profiles guard against
# a nearly vertical or folded segment. Every policy choice is subsequently
# refined under the original exact constraint
# `second_final <= best_found + NEAR_OPTIMAL_EPSILON`; fitted relationships are
# diagnostic only and never replace the epidemic objective.

# %%
def refine_profile_with_fixed_nu_1(nu_1_index: int) -> dict[str, float | str]:
    """Refine the best nu_2 in the grid cell surrounding one fixed nu_1."""
    nu_1 = float(NU_VALUES[nu_1_index])
    grid_index = int(np.argmin(second_final_grid[:, nu_1_index]))
    lower = float(NU_VALUES[max(0, grid_index - 1)])
    upper = float(NU_VALUES[min(NU_VALUES.size - 1, grid_index + 1)])
    grid_point = np.array([nu_1, NU_VALUES[grid_index]], dtype=float)
    candidates = [(grid_point, float(second_final_grid[grid_index, nu_1_index]))]
    if upper > lower:
        result = minimize_scalar(lambda nu_2: float(second_final_value(np.array([nu_1, nu_2]))), bounds=(lower, upper), method="bounded", options={"xatol": PROFILE_REFINEMENT_XTOL})
        candidates.append((np.array([nu_1, result.x], dtype=float), float(result.fun)))
    point, value = min(candidates, key=lambda item: item[1])
    return {"profile_source": "fixed_nu_1", "nu_1": point[0], "nu_2": point[1], "second_final_R": value}


def refine_profile_with_fixed_nu_2(nu_2_index: int) -> dict[str, float | str]:
    """Refine the best nu_1 in the grid cell surrounding one fixed nu_2."""
    nu_2 = float(NU_VALUES[nu_2_index])
    grid_index = int(np.argmin(second_final_grid[nu_2_index, :]))
    lower = float(NU_VALUES[max(0, grid_index - 1)])
    upper = float(NU_VALUES[min(NU_VALUES.size - 1, grid_index + 1)])
    grid_point = np.array([NU_VALUES[grid_index], nu_2], dtype=float)
    candidates = [(grid_point, float(second_final_grid[nu_2_index, grid_index]))]
    if upper > lower:
        result = minimize_scalar(lambda nu_1: float(second_final_value(np.array([nu_1, nu_2]))), bounds=(lower, upper), method="bounded", options={"xatol": PROFILE_REFINEMENT_XTOL})
        candidates.append((np.array([result.x, nu_2], dtype=float), float(result.fun)))
    point, value = min(candidates, key=lambda item: item[1])
    return {"profile_source": "fixed_nu_2", "nu_1": point[0], "nu_2": point[1], "second_final_R": value}


profile_indices = np.unique(np.append(np.arange(0, NU_VALUES.size, PROFILE_INDEX_STEP), NU_VALUES.size - 1))
profile_rows = [refine_profile_with_fixed_nu_1(int(index)) for index in profile_indices]
profile_rows.extend(refine_profile_with_fixed_nu_2(int(index)) for index in profile_indices)
profile_points = pd.DataFrame(profile_rows)
profile_points["rounded_nu_1"] = profile_points["nu_1"].round(7)
profile_points["rounded_nu_2"] = profile_points["nu_2"].round(7)
profile_points = profile_points.sort_values("second_final_R").drop_duplicates(["rounded_nu_1", "rounded_nu_2"]).drop(columns=["rounded_nu_1", "rounded_nu_2"]).reset_index(drop=True)

best_candidates = [(second_optimizer_solution, second_optimizer_value), (second_grid_solution, second_grid_value)]
best_candidates.extend((row[["nu_1", "nu_2"]].to_numpy(dtype=float), float(row["second_final_R"])) for _, row in profile_points.iterrows())
best_found_solution, best_found_value = min(best_candidates, key=lambda item: item[1])
best_found_solution = np.asarray(best_found_solution, dtype=float)
near_optimal_limit = float(best_found_value + NEAR_OPTIMAL_EPSILON)


def screening_policy_diagnostics(screening_rates) -> dict[str, float]:
    """Evaluate epidemiological, resource, and equity diagnostics for one policy."""
    rates = np.asarray(screening_rates, dtype=float)
    result = predict_screening_final_states(model, initial_state, open_parameters, (rates, zero_screening), **PREDICTION_KWARGS)
    first_state = np.asarray(result.cumulative[0], dtype=float)
    second_state = np.asarray(result.cumulative[1], dtype=float)
    first_value = float(first_state @ populations)
    second_value = float(second_state @ populations)
    total_intensity = float(rates @ populations)
    allocation_variance = float(((rates - total_intensity) ** 2) @ populations)
    outcome_variance = float(((second_state - second_value) ** 2) @ populations)
    screened_infectiousness = np.asarray(model.calc_effective_infectiousness_from_screening(rates), dtype=float)
    screening_r0 = effective_reproduction_number(np.ones(2), open_parameters.transmission_matrix, screened_infectiousness)
    reopen_r = effective_reproduction_number(1.0 - first_state, open_parameters.transmission_matrix, open_parameters.effective_infectiousness)
    return {
        "first_final_R": first_value,
        "second_final_R": second_value,
        "regret": second_value - best_found_value,
        "weighted_intensity_T": total_intensity,
        "allocation_variance": allocation_variance,
        "outcome_variance": outcome_variance,
        "screening_R0": screening_r0,
        "reopen_R": reopen_r,
        "weighted_lambda_eff": float(screened_infectiousness @ populations),
    }


profile_diagnostics = pd.concat([
    profile_points,
    pd.DataFrame([screening_policy_diagnostics(row[["nu_1", "nu_2"]].to_numpy(dtype=float)) for _, row in profile_points.iterrows()]).drop(columns=["second_final_R"]),
], axis=1)
profile_diagnostics["near_optimal"] = profile_diagnostics["second_final_R"] <= near_optimal_limit + 1e-12
near_optimal_profile = profile_diagnostics.loc[profile_diagnostics["near_optimal"]].copy()
if near_optimal_profile.empty:
    raise RuntimeError("The refined valley contains no point inside the configured near-optimal tolerance")


def weighted_intensity(screening_rates) -> float:
    """Return population-weighted screening intensity."""
    return float(np.asarray(screening_rates, dtype=float) @ populations)


def weighted_intensity_gradient(_screening_rates) -> np.ndarray:
    """Return the constant gradient of weighted screening intensity."""
    return populations.copy()


def allocation_variance(screening_rates) -> float:
    """Return population-weighted variance of group screening intensities."""
    rates = np.asarray(screening_rates, dtype=float)
    mean = float(rates @ populations)
    return float(((rates - mean) ** 2) @ populations)


def allocation_variance_gradient(screening_rates) -> np.ndarray:
    """Return the analytic gradient of weighted allocation variance."""
    rates = np.asarray(screening_rates, dtype=float)
    mean = float(rates @ populations)
    return 2.0 * populations * (rates - mean)


def outcome_variance(screening_rates) -> float:
    """Return population-weighted variance of group-specific second-final states."""
    result = predict_screening_final_states(model, initial_state, open_parameters, (np.asarray(screening_rates, dtype=float), zero_screening), **PREDICTION_KWARGS)
    second_state = np.asarray(result.final, dtype=float)
    mean = float(second_state @ populations)
    return float(((second_state - mean) ** 2) @ populations)


near_optimal_objective = build_exact_gradient_problem(second_final_value)
near_optimal_constraint = OptimizationConstraint(
    kind="ineq",
    function=lambda rates: near_optimal_limit - near_optimal_objective.objective(rates),
    gradient=lambda rates: -near_optimal_objective.gradient(rates),
)
feasible_points = near_optimal_profile[["nu_1", "nu_2"]].to_numpy(dtype=float)
start_indices = np.unique(np.linspace(0, len(feasible_points) - 1, min(MAX_SECONDARY_STARTS - 1, len(feasible_points)), dtype=int))
secondary_starts = [("best_found", best_found_solution)]
secondary_starts.extend((f"valley_{index:02d}", feasible_points[index]) for index in start_indices)


def solve_secondary_policy(objective, gradient=None):
    """Minimize one secondary criterion inside the exact near-optimal set."""
    problem = OptimizationProblem(initial=best_found_solution, objective=objective, gradient=gradient, bounds=[(NU_VALUES[0], NU_VALUES[-1])] * 2, constraints=(near_optimal_constraint,))

    def optimizer(candidate_problem):
        return minimize_problem(candidate_problem, method="SLSQP", tol=1e-10, options=SECONDARY_OPTIMIZER_OPTIONS)

    return minimize_multistart(
        problem,
        secondary_starts,
        optimizer=optimizer,
        result_validator=lambda result: near_optimal_constraint.function(result.solution) >= -1e-7,
    )


minimum_intensity_result = solve_secondary_policy(weighted_intensity, weighted_intensity_gradient)
print("Completed minimum-T selection")
allocation_fair_result = solve_secondary_policy(allocation_variance, allocation_variance_gradient)
print("Completed allocation-fair selection")
outcome_fair_result = solve_secondary_policy(outcome_variance)
print("Completed outcome-fair selection")

representative_solutions = {
    "best_found": best_found_solution,
    "minimum_T": np.asarray(minimum_intensity_result.best_result.solution, dtype=float),
    "allocation_fair": np.asarray(allocation_fair_result.best_result.solution, dtype=float),
    "outcome_fair": np.asarray(outcome_fair_result.best_result.solution, dtype=float),
}
representative_rows = []
for policy_name, policy in representative_solutions.items():
    diagnostics = screening_policy_diagnostics(policy)
    representative_rows.append({"policy": policy_name, "nu_1": policy[0], "nu_2": policy[1], **diagnostics, "near_optimal_slack": near_optimal_limit - diagnostics["second_final_R"]})
representative_strategies = pd.DataFrame(representative_rows)
if np.any(representative_strategies["near_optimal_slack"] < -1e-7):
    raise RuntimeError("At least one secondary policy violates the exact near-optimal constraint")
display(representative_strategies)

# %% [markdown]
# ### Fit simple geometric relations and test mechanistic invariants

# %%
fit_points = near_optimal_profile.loc[near_optimal_profile["profile_source"] == "fixed_nu_1"].sort_values("nu_1")
if len(fit_points) < 6:
    raise RuntimeError("Too few fixed-nu_1 valley points are available for relationship fitting")
fit_x = fit_points["nu_1"].to_numpy(dtype=float)
fit_y = fit_points["nu_2"].to_numpy(dtype=float)


def inverse_relation(x, scale: float, shift: float, offset: float):
    """Return a shifted reciprocal curve used as one descriptive candidate."""
    return scale / (x + shift) + offset


relationship_models = {
    "linear": (np.polyfit(fit_x, fit_y, deg=1), lambda x, parameters: np.polyval(parameters, x)),
    "quadratic": (np.polyfit(fit_x, fit_y, deg=2), lambda x, parameters: np.polyval(parameters, x)),
}
inverse_parameters, _ = curve_fit(inverse_relation, fit_x, fit_y, p0=(0.25, 0.10, 0.0), bounds=([-10.0, 1e-6, -10.0], [10.0, 10.0, 10.0]), maxfev=50000)
relationship_models["shifted_reciprocal"] = (inverse_parameters, lambda x, parameters: inverse_relation(x, *parameters))

relationship_rows = []
for model_name, (parameters, predictor) in relationship_models.items():
    fitted = np.asarray(predictor(fit_x, parameters), dtype=float)
    residual = fitted - fit_y
    padded_parameters = np.full(3, np.nan)
    padded_parameters[: len(parameters)] = parameters
    relationship_rows.append({
        "model": model_name,
        "parameter_0": padded_parameters[0],
        "parameter_1": padded_parameters[1],
        "parameter_2": padded_parameters[2],
        "rmse_nu_2": float(np.sqrt(np.mean(residual ** 2))),
        "max_abs_error_nu_2": float(np.max(np.abs(residual))),
    })
relationship_fits = pd.DataFrame(relationship_rows).sort_values("rmse_nu_2").reset_index(drop=True)

mechanistic_columns = ("reopen_R", "screening_R0", "first_final_R", "weighted_lambda_eff", "weighted_intensity_T")
mechanistic_rows = []
for column in mechanistic_columns:
    values = near_optimal_profile[column].to_numpy(dtype=float)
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
display(relationship_fits)
display(mechanistic_diagnostics)

# %% [markdown]
# ### Visualize the valley, fitted relation, and secondary choices

# %%
choice_styles = {
    "best_found": {"marker": "*", "color": "white", "size": 210},
    "minimum_T": {"marker": "P", "color": "tab:orange", "size": 110},
    "allocation_fair": {"marker": "s", "color": "tab:cyan", "size": 90},
    "outcome_fair": {"marker": "D", "color": "tab:red", "size": 85},
}

valley_fig, valley_ax = plt.subplots(figsize=(9, 7), constrained_layout=True)
valley_image = valley_ax.pcolormesh(NU_VALUES, NU_VALUES, second_final_grid, shading="nearest", cmap="viridis")
contour_levels = [best_found_value + epsilon for epsilon in NEAR_OPTIMAL_SENSITIVITY if best_found_value + epsilon < float(second_final_grid.max())]
valley_contours = valley_ax.contour(nu_1_mesh, nu_2_mesh, second_final_grid, levels=contour_levels, colors="white", linewidths=0.8, alpha=0.8)
valley_ax.clabel(valley_contours, fmt=lambda level: f"regret={level - best_found_value:.0e}", fontsize=8)
valley_ax.plot(profile_diagnostics["nu_1"], profile_diagnostics["nu_2"], ".", color="0.65", markersize=3, label="Bidirectional profile minima")
valley_ax.plot(near_optimal_profile["nu_1"], near_optimal_profile["nu_2"], ".", color="tab:cyan", markersize=6, label=fr"Valley points: regret $\leq {NEAR_OPTIMAL_EPSILON:g}$")
for _, row in representative_strategies.iterrows():
    style = choice_styles[row["policy"]]
    valley_ax.scatter(row["nu_1"], row["nu_2"], marker=style["marker"], s=style["size"], c=style["color"], edgecolors="black", linewidths=0.8, label=row["policy"], zorder=5)
valley_ax.set_xlabel(r"Screening intensity $\nu_1$")
valley_ax.set_ylabel(r"Screening intensity $\nu_2$")
valley_ax.set_title("Second-final near-optimal valley and secondary policy choices")
valley_ax.set_aspect("equal")
valley_ax.legend(loc="upper right", fontsize=8)
valley_fig.colorbar(valley_image, ax=valley_ax, label="Population-weighted second final R")
valley_fig.savefig(OUTPUT_DIR / "second_final_valley_and_choices.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(valley_fig)

fit_fig, fit_ax = plt.subplots(figsize=(8.5, 5.5), constrained_layout=True)
fit_ax.scatter(fit_x, fit_y, s=22, color="black", label="Refined valley centerline")
fit_x_dense = np.linspace(float(fit_x.min()), float(fit_x.max()), 500)
for model_name, (parameters, predictor) in relationship_models.items():
    rmse = float(relationship_fits.loc[relationship_fits["model"] == model_name, "rmse_nu_2"].iloc[0])
    fit_ax.plot(fit_x_dense, predictor(fit_x_dense, parameters), linewidth=1.5, label=f"{model_name} (RMSE={rmse:.3g})")
fit_ax.set_xlabel(r"Screening intensity $\nu_1$")
fit_ax.set_ylabel(r"Valley-center $\nu_2$")
fit_ax.set_title("Descriptive fits to the near-optimal valley")
fit_ax.legend()
fit_ax.grid(alpha=0.25)
fit_fig.savefig(OUTPUT_DIR / "valley_relationship_fits.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(fit_fig)

diagnostic_fig, diagnostic_axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
diagnostic_specs = (
    ("regret", "Second-final regret"),
    ("weighted_intensity_T", "Weighted intensity T"),
    ("allocation_variance", "Allocation variance"),
    ("reopen_R", "Reopening effective R minus 1"),
)
ordered_profile = near_optimal_profile.sort_values("nu_1")
for axis, (column, label) in zip(diagnostic_axes.flat, diagnostic_specs):
    plotted_values = ordered_profile[column] - 1.0 if column == "reopen_R" else ordered_profile[column]
    axis.plot(ordered_profile["nu_1"], plotted_values, ".-", linewidth=0.8, markersize=3)
    if column == "reopen_R":
        axis.axhline(0.0, color="black", linewidth=0.8, alpha=0.5)
    axis.set_xlabel(r"Screening intensity $\nu_1$")
    axis.set_ylabel(label)
    axis.grid(alpha=0.25)
diagnostic_fig.suptitle("Diagnostics along the near-optimal valley")
diagnostic_fig.savefig(OUTPUT_DIR / "valley_diagnostics.png", dpi=200, bbox_inches="tight")
if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(diagnostic_fig)

sensitivity_rows = []
for epsilon in NEAR_OPTIMAL_SENSITIVITY:
    selected = profile_diagnostics.loc[profile_diagnostics["second_final_R"] <= best_found_value + epsilon + 1e-12]
    sensitivity_rows.append({
        "epsilon": epsilon,
        "profile_point_count": len(selected),
        "nu_1_min": float(selected["nu_1"].min()) if len(selected) else np.nan,
        "nu_1_max": float(selected["nu_1"].max()) if len(selected) else np.nan,
        "nu_2_min": float(selected["nu_2"].min()) if len(selected) else np.nan,
        "nu_2_max": float(selected["nu_2"].max()) if len(selected) else np.nan,
    })
near_optimal_sensitivity = pd.DataFrame(sensitivity_rows)

profile_diagnostics.to_csv(OUTPUT_DIR / "valley_centerline.csv", index=False)
relationship_fits.to_csv(OUTPUT_DIR / "valley_relationship_fits.csv", index=False)
mechanistic_diagnostics.to_csv(OUTPUT_DIR / "valley_mechanistic_diagnostics.csv", index=False)
representative_strategies.to_csv(OUTPUT_DIR / "representative_strategies.csv", index=False)
near_optimal_sensitivity.to_csv(OUTPUT_DIR / "near_optimal_sensitivity.csv", index=False)
print(f"Saved valley analysis and secondary policy choices to {OUTPUT_DIR}")

# %% [markdown]
# ## 8. Rotate the second-final surface interactively
#
# Run this cell in the VS Code notebook after the grid has been computed. The
# widget backend supports left-drag rotation and mouse-wheel zoom. This cell
# only redraws the existing `second_final_grid`; it does not rerun the model.

# %%
from IPython import get_ipython


ipython_shell = get_ipython()
if ipython_shell is None:
    print("Interactive rotation is available when this file is run as notebook cells in VS Code.")
else:
    try:
        ipython_shell.run_line_magic("matplotlib", "widget")
    except (ImportError, RuntimeError) as exc:
        raise RuntimeError("Install ipympl in the selected kernel with: python -m pip install ipympl") from exc

    interactive_fig = plt.figure(figsize=(10, 8), constrained_layout=True)
    interactive_ax = interactive_fig.add_subplot(111, projection="3d")
    interactive_surface = interactive_ax.plot_surface(
        nu_1_mesh,
        nu_2_mesh,
        second_final_grid,
        rcount=second_final_grid.shape[0],
        ccount=second_final_grid.shape[1],
        cmap="viridis",
        edgecolor="none",
        antialiased=True,
    )
    interactive_ax.scatter(second_grid_solution[0], second_grid_solution[1], second_grid_value, marker="*", s=180, c="white", edgecolors="black", linewidths=0.8, depthshade=False, label="101x101 grid minimum")
    interactive_ax.scatter(second_optimizer_solution[0], second_optimizer_solution[1], second_optimizer_value, marker="X", s=80, c="red", edgecolors="black", linewidths=0.7, depthshade=False, label="Best iRprop+ solution")
    interactive_ax.set_title(f"Second final R surface: exact two-group screening (baseline R0 = {TARGET_R0:.2f})")
    interactive_ax.set_xlabel(r"Screening intensity $\nu_1$", labelpad=10)
    interactive_ax.set_ylabel(r"Screening intensity $\nu_2$", labelpad=10)
    interactive_ax.set_zlabel("Population-weighted second final R", labelpad=10)
    interactive_half_step = 0.5 * (NU_VALUES[1] - NU_VALUES[0])
    interactive_ax.set_xlim(NU_VALUES[0] - interactive_half_step, NU_VALUES[-1] + interactive_half_step)
    interactive_ax.set_ylim(NU_VALUES[0] - interactive_half_step, NU_VALUES[-1] + interactive_half_step)
    interactive_ax.set_box_aspect((1.0, 1.0, 0.65))
    interactive_ax.view_init(elev=30, azim=-135)
    interactive_ax.legend(loc="upper left")
    interactive_fig.colorbar(interactive_surface, ax=interactive_ax, shrink=0.65, pad=0.10, label="Population-weighted second final R")
    plt.show()

# After rotating the widget, run the following two lines in another cell to
# record the current camera angles or save exactly the displayed view:
# print(interactive_ax.elev, interactive_ax.azim)
# interactive_fig.savefig(OUTPUT_DIR / "second_final_surface_3d_custom_view.png", dpi=200, bbox_inches="tight")

# %%
