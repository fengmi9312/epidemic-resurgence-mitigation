# %% [markdown]
# # Double-sided contact closure on a hard-coded two-province subsystem
#
# This notebook follows the same calculation, optimization, plotting, and
# export workflow as `20260719_synthetic_two_province_contact_grid.py`. The
# two-province open contact matrix is still derived from the manually specified
# residence matrix
#
# ```text
# [[0.8, 0.4],
#  [0.2, 0.6]]
# ```
#
# but the intervention acts directly on both endpoints of the open contact
# matrix. For closure vector `c`, remaining activity is `1 - c` and
#
# ```text
# C(c) = D(1 - c) @ C0 @ D(1 - c).
# ```
#
# Population, effective density, labels, R0 calibration, final-state
# calculations, and optimization otherwise remain identical to the template.

# %%
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display


def find_project_root() -> Path:
    """Find the repository root from either the project or notebook directory."""
    for candidate in (Path.cwd(), *Path.cwd().parents):
        if (candidate / "src").is_dir() and (candidate / "data_assets").is_dir():
            return candidate.resolve()
    raise RuntimeError("Project root not found")


ROOT = find_project_root()
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.data_loaders import load_spatial_mixing_inputs
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, predict_final_state_sequence
from src.models import nm_sir_contact_closure
from src.optimizers import OptimizationProblem, minimize_irprop_plus


DATA_PATH = ROOT / "data_assets" / "processed" / "spatial_mixing_inputs" / "province_level" / "direct_formula" / "v1" / "complete.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "synthetic_two_province_contact_closure_grid"

PROVINCE_CODES = ("440000", "370000")
PROVINCE_PLOT_LABELS = ("Guangdong", "Shandong")
HARDCODED_RESIDENCE = np.asarray([
    [0.98, 0.28],
    [0.02, 0.72],
], dtype=float)
TARGET_R0 = 3.0
INITIAL_INFECTION = 0.002
CLOSURE_VALUES = np.linspace(0.0, 1.0, 301)
CLOSURE_BUDGET = 0.35

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-12, "max_iter": 100000}
IRPROP_INITIAL = np.zeros(2)
IRPROP_LABEL = "iRprop+ from (0, 0)"
FINITE_DIFFERENCE_STEP = 1e-4
SHOW_FIGURES_INLINE = False
IRPROP_OPTIONS = {
    "initial_step": 0.01,
    "increase_factor": 1.2,
    "decrease_factor": 0.5,
    "min_step": 1e-6,
    "max_step": 0.1,
    "gradient_tolerance": 1e-6,
    "objective_increase_tolerance": 1e-8,
    "max_iterations": 500,
}

if len(PROVINCE_CODES) != 2 or len(PROVINCE_PLOT_LABELS) != 2:
    raise ValueError("Exactly two province codes and two plot labels are required")

# %% [markdown]
# ## 1. Build the hard-coded two-province open baseline
#
# `HARDCODED_RESIDENCE` and the empirical population and density inputs define
# the open contact matrix
# `C0 = R.T @ diag(effective_density / (R @ populations)) @ R`.
# The intervention applied later is the double-sided direct-contact
# transformation `C(c) = D(1-c) @ C0 @ D(1-c)`.

# %%
complete_data = load_spatial_mixing_inputs(DATA_PATH)
code_to_index = {str(code): index for index, code in enumerate(complete_data.city_codes)}
missing_codes = [code for code in PROVINCE_CODES if code not in code_to_index]
if missing_codes:
    raise ValueError(f"Province codes are absent from the complete workbook: {missing_codes}")

selected_indices = np.asarray([code_to_index[code] for code in PROVINCE_CODES], dtype=int)

population_counts = complete_data.population_counts[selected_indices].copy()
populations = population_counts / population_counts.sum()
effective_density = complete_data.effective_density[selected_indices].copy()
province_names = complete_data.city_names[selected_indices].copy()
province_names_zh = complete_data.city_names_zh[selected_indices].copy()
residence = HARDCODED_RESIDENCE.copy()

present_population = residence @ populations
derived_contacts = residence.T @ ((effective_density / present_population)[:, None] * residence)
assert residence.shape == (2, 2)
assert np.all(np.isfinite(residence)) and np.all(residence >= 0.0)
assert np.allclose(residence.sum(axis=0), 1.0, atol=1e-12, rtol=0.0)
assert not np.isclose(residence[0, 0], residence[1, 1])
assert np.isclose(populations.sum(), 1.0, atol=1e-12, rtol=0.0)
assert np.all(present_population > 0.0)
assert np.all(np.isfinite(effective_density)) and np.all(effective_density > 0.0)

subset_summary = complete_data.cities.iloc[selected_indices][["city_code", "city_name_zh", "population_counts"]].reset_index(drop=True)
subset_summary["subsystem_population_fraction"] = populations
subset_summary["effective_density"] = effective_density

display(subset_summary)
display(pd.DataFrame(residence, index=province_names_zh, columns=province_names_zh))
display(pd.DataFrame(derived_contacts, index=province_names_zh, columns=province_names_zh))

# %% [markdown]
# ## 2. Calibrate the two-province baseline to the target R0
#
# `k` is recalibrated after substituting the hard-coded residence matrix, so
# `TARGET_R0` refers to this two-province all-open contact baseline.

# %%
def build_model(k: float) -> nm_sir_contact_closure:
    """Build the two-province contact-closure model at one transmission scale."""
    return nm_sir_contact_closure(
        i0=[INITIAL_INFECTION,0],
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
        residence=residence,
        population_counts=population_counts,
        effective_density=effective_density,
        city_names=province_names,
    )


def baseline_r0(model: nm_sir_contact_closure) -> float:
    """Return the spectral-radius R0 of the all-open baseline."""
    return effective_reproduction_number(np.ones(2), model.get_attr("totmat"), model.get_attr("lambda_eff"))


base_model = build_model(k=1.0)
assert np.allclose(base_model.get_attr("contacts"), derived_contacts, atol=1e-12, rtol=1e-12)

r0_at_k1 = baseline_r0(base_model)
k = TARGET_R0 / r0_at_k1
model = build_model(k=k)
achieved_r0 = baseline_r0(model)
assert np.allclose(model.get_attr("contacts"), derived_contacts, atol=1e-12, rtol=1e-12)
zero_closure_parameters = model.calc_param_from_contact_closure_strategy(np.zeros(2))
assert np.allclose(zero_closure_parameters["contacts"], model.get_attr("contacts"), atol=1e-12, rtol=1e-12)
assert np.allclose(zero_closure_parameters["totmat"], model.get_attr("totmat"), atol=1e-12, rtol=1e-12)
closure_check = np.asarray([0.25, 0.60])
activity_check = 1.0 - closure_check
closure_check_parameters = model.calc_param_from_contact_closure_strategy(closure_check)
expected_check_contacts = activity_check[:, None] * derived_contacts * activity_check[None, :]
expected_check_totmat = k * expected_check_contacts * populations[None, :]
assert np.allclose(closure_check_parameters["contacts"], expected_check_contacts, atol=1e-12, rtol=1e-12)
assert np.allclose(closure_check_parameters["totmat"], expected_check_totmat, atol=1e-12, rtol=1e-12)
assert np.isclose(achieved_r0, TARGET_R0, atol=1e-10, rtol=1e-10)

display(pd.DataFrame({"target_R0": [TARGET_R0], "R0_at_k1": [r0_at_k1], "k": [k], "achieved_R0": [achieved_r0]}))

# %% [markdown]
# ## 3. Evaluate the full double-sided contact-closure grid
#
# The first province is the x coordinate and the second province is the y
# coordinate. At every pair `c`, contacts are transformed as
# `C(c) = D(1-c) @ C0 @ D(1-c)`. Each cell is the resident-population-weighted
# cumulative removed fraction after the controlled first wave and the reopened
# second wave. When reopening is supercritical, the final-size solver selects
# its largest solution. This represents a major second outbreak triggered by
# an infinitesimal reintroduction, rather than a permanently infection-free
# system.

# %%
def evaluate_final_state_grids(model: nm_sir_contact_closure, closure_values: np.ndarray, *, show_progress: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate first and second final R for every contact-closure pair."""
    values = np.asarray(closure_values, dtype=float)
    if values.ndim != 1 or np.any(values < 0.0) or np.any(values > 1.0):
        raise ValueError("closure_values must be a 1D array contained in [0, 1]")
    weights = np.asarray(model.get_attr("populations"), dtype=float)
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    reopen_parameters = final_state_parameters_after_terminal(open_parameters)

    first_final = np.empty((len(values), len(values)), dtype=float)
    second_final = np.empty((len(values), len(values)), dtype=float)
    for y_index, closure_y in enumerate(values):
        for x_index, closure_x in enumerate(values):
            strategy = np.asarray([closure_x, closure_y], dtype=float)
            controlled_matrix = model.calc_param_from_contact_closure_strategy(strategy)["totmat"]
            controlled_parameters = open_parameters.updated(transmission_matrix=controlled_matrix)
            final_states = predict_final_state_sequence(state, (controlled_parameters, reopen_parameters), **PREDICTION_KWARGS)
            first_final[y_index, x_index] = final_state_value(final_states[0], weights)
            second_final[y_index, x_index] = final_state_value(final_states.final, weights)
        if show_progress and (y_index == 0 or (y_index + 1) % 10 == 0 or y_index + 1 == len(values)):
            print(f"Completed {y_index + 1}/{len(values)} rows")
    return first_final, second_final


first_final_grid, second_final_grid = evaluate_final_state_grids(model, CLOSURE_VALUES)
if not np.all(np.isfinite(first_final_grid)) or not np.all(np.isfinite(second_final_grid)):
    raise RuntimeError("The final-state grids contain non-finite values")
second_minus_first_final_grid = second_final_grid - first_final_grid
if np.min(second_minus_first_final_grid) < -1e-8:
    raise RuntimeError("The second-minus-first final-state grid contains materially negative values")

minimum_y_index, minimum_x_index = np.unravel_index(np.argmin(second_final_grid), second_final_grid.shape)
minimum_closure_x = CLOSURE_VALUES[minimum_x_index]
minimum_closure_y = CLOSURE_VALUES[minimum_y_index]
minimum_second_final = second_final_grid[minimum_y_index, minimum_x_index]

closure_x_mesh, closure_y_mesh = np.meshgrid(CLOSURE_VALUES, CLOSURE_VALUES)
grid_results = pd.DataFrame({
    "closure_x": closure_x_mesh.ravel(),
    "closure_y": closure_y_mesh.ravel(),
    "first_final_R": first_final_grid.ravel(),
    "second_final_R": second_final_grid.ravel(),
    "second_minus_first_final_R": second_minus_first_final_grid.ravel(),
})

display(pd.DataFrame({
    "x_province": [f"{PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})"],
    "y_province": [f"{PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})"],
    "optimal_closure_x": [minimum_closure_x],
    "optimal_closure_y": [minimum_closure_y],
    "minimum_second_final_R": [minimum_second_final],
}))

# %% [markdown]
# ## 4. Compare one iRprop+ start with the exhaustive grid
#
# The optimizer starts once at `(1, 1)`. Its objective and box-aware finite-
# difference gradient use the same NumPy final-state prediction and the same
# double-sided contact transformation as the grid. iRprop+ is a local
# optimizer, so its result is reported against the exhaustive grid rather than
# assumed to be the global minimum.

# %%
optimizer_state = epidemic_state_from_model(model)
optimizer_open_parameters = final_state_parameters_from_model(model)
optimizer_reopen_parameters = final_state_parameters_after_terminal(optimizer_open_parameters)
optimizer_weights = np.asarray(model.get_attr("populations"), dtype=float)
optimizer_gradient_cache = {"strategy": None, "gradient": None}


def second_final_value(strategy) -> float:
    """Return the reopened second-final objective for contact closure."""
    controlled_matrix = model.calc_param_from_contact_closure_strategy(strategy)["totmat"]
    controlled_parameters = optimizer_open_parameters.updated(transmission_matrix=controlled_matrix)
    final_states = predict_final_state_sequence(optimizer_state, (controlled_parameters, optimizer_reopen_parameters), **PREDICTION_KWARGS)
    return float(final_state_value(final_states.final, optimizer_weights))


def bounded_finite_difference_gradient(function, strategy: np.ndarray, *, step: float, lower: float = 0.0, upper: float = 1.0) -> np.ndarray:
    """Estimate a box-aware gradient using centered or one-sided secants."""
    strategy = np.asarray(strategy, dtype=float).reshape(-1)
    gradient = np.empty_like(strategy)
    for index in range(strategy.size):
        left = strategy.copy()
        right = strategy.copy()
        left[index] = max(lower, strategy[index] - step)
        right[index] = min(upper, strategy[index] + step)
        width = right[index] - left[index]
        gradient[index] = 0.0 if width == 0.0 else (function(right) - function(left)) / width
    return gradient


def cached_second_final_gradient(strategy: np.ndarray) -> np.ndarray:
    """Return one cached finite-difference gradient for optimizer callbacks."""
    strategy = np.asarray(strategy, dtype=float).reshape(-1)
    if optimizer_gradient_cache["strategy"] is None or not np.array_equal(strategy, optimizer_gradient_cache["strategy"]):
        optimizer_gradient_cache["strategy"] = strategy.copy()
        optimizer_gradient_cache["gradient"] = bounded_finite_difference_gradient(second_final_value, strategy, step=FINITE_DIFFERENCE_STEP)
    return optimizer_gradient_cache["gradient"].copy()


optimizer_initial_gradient = cached_second_final_gradient(IRPROP_INITIAL)
optimizer_problem = OptimizationProblem(
    initial=IRPROP_INITIAL,
    objective=second_final_value,
    gradient=cached_second_final_gradient,
    bounds=[(0.0, 1.0), (0.0, 1.0)],
)
optimizer_result = minimize_irprop_plus(optimizer_problem, **IRPROP_OPTIONS)
optimizer_solution = np.asarray(optimizer_result.solution, dtype=float)
optimizer_second_final = float(second_final_value(optimizer_solution))
optimizer_returned_gradient = cached_second_final_gradient(optimizer_solution)

nearest_x_index = int(np.argmin(np.abs(CLOSURE_VALUES - optimizer_solution[0])))
nearest_y_index = int(np.argmin(np.abs(CLOSURE_VALUES - optimizer_solution[1])))
nearest_grid_closure = np.asarray([CLOSURE_VALUES[nearest_x_index], CLOSURE_VALUES[nearest_y_index]])
nearest_grid_second_final = second_final_grid[nearest_y_index, nearest_x_index]
coordinate_inf_error = float(np.max(np.abs(optimizer_solution - np.asarray([minimum_closure_x, minimum_closure_y]))))
objective_gap = optimizer_second_final - minimum_second_final

optimizer_comparison = pd.DataFrame([
    {
        "method": f"{len(CLOSURE_VALUES)}x{len(CLOSURE_VALUES)} grid",
        "closure_x": minimum_closure_x,
        "closure_y": minimum_closure_y,
        "second_final_R": minimum_second_final,
        "success": True,
        "iterations": 0,
        "message": "Exhaustive grid minimum",
    },
    {
        "method": IRPROP_LABEL,
        "closure_x": optimizer_solution[0],
        "closure_y": optimizer_solution[1],
        "second_final_R": optimizer_second_final,
        "success": optimizer_result.success,
        "iterations": optimizer_result.nit,
        "message": optimizer_result.message,
    },
])
optimizer_diagnostics = pd.DataFrame({
    "finite_difference_step": [FINITE_DIFFERENCE_STEP],
    "initial_gradient_x": [optimizer_initial_gradient[0]],
    "initial_gradient_y": [optimizer_initial_gradient[1]],
    "nearest_grid_x": [nearest_grid_closure[0]],
    "nearest_grid_y": [nearest_grid_closure[1]],
    "nearest_grid_second_final_R": [nearest_grid_second_final],
    "coordinate_inf_error": [coordinate_inf_error],
    "optimizer_minus_grid_objective": [objective_gap],
    "returned_gradient_x": [optimizer_returned_gradient[0]],
    "returned_gradient_y": [optimizer_returned_gradient[1]],
    "returned_gradient_inf_norm": [np.max(np.abs(optimizer_returned_gradient))],
    "final_step_x": [optimizer_result.step_sizes[0]],
    "final_step_y": [optimizer_result.step_sizes[1]],
})
display(optimizer_comparison)
display(optimizer_diagnostics)

# %% [markdown]
# ## 5. Heatmap
#
# All figures are always saved. The dashed line marks the population-weighted
# closure budget `p @ c = CLOSURE_BUDGET`. Set `SHOW_FIGURES_INLINE = True` only when an
# inline preview is needed; keeping it false avoids sending large renderings to
# VS Code during a full run.

# %%
if not SHOW_FIGURES_INLINE:
    import matplotlib

    matplotlib.use("Agg")
import matplotlib.pyplot as plt


OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
heatmap_fig, heatmap_ax = plt.subplots(figsize=(8.5, 7), constrained_layout=True)
image = heatmap_ax.pcolormesh(
    CLOSURE_VALUES,
    CLOSURE_VALUES,
    second_final_grid,
    shading="nearest",
    cmap="viridis",
)
budget_x = CLOSURE_VALUES
budget_y = (CLOSURE_BUDGET - populations[0] * budget_x) / populations[1]
budget_is_visible = (budget_y >= CLOSURE_VALUES[0]) & (budget_y <= CLOSURE_VALUES[-1])
# heatmap_ax.plot(budget_x[budget_is_visible], budget_y[budget_is_visible], color="black", linewidth=3.5, zorder=3)
# heatmap_ax.plot(budget_x[budget_is_visible], budget_y[budget_is_visible], color="white", linestyle="--", linewidth=2.0, label=f"Population-weighted closure budget = {CLOSURE_BUDGET:g}", zorder=4)
heatmap_ax.scatter(minimum_closure_x, minimum_closure_y, marker="*", s=150, c="white", edgecolors="black", linewidths=0.8, label="Grid minimum")
heatmap_ax.scatter(optimizer_solution[0], optimizer_solution[1], marker="X", s=100, c="red", edgecolors="black", linewidths=0.7, label=IRPROP_LABEL)
heatmap_ax.set_title(f"Second final R after reopening: double-sided contact closure (baseline R0 = {TARGET_R0:.2f})")
heatmap_ax.set_xlabel(f"Contact closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})")
heatmap_ax.set_ylabel(f"Contact closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})")
heatmap_ax.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
heatmap_ax.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
heatmap_ax.set_aspect("equal")
heatmap_ax.set_xticks(np.linspace(0.0, 1.0, 6))
heatmap_ax.set_yticks(np.linspace(0.0, 1.0, 6))
heatmap_ax.legend(loc="upper left")
heatmap_fig.colorbar(image, ax=heatmap_ax, label="Population-weighted second final R")
heatmap_fig.savefig(OUTPUT_DIR / "second_final_heatmap.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(heatmap_fig)

# %% [markdown]
# ## 6. First-final three-dimensional surface
#
# This surface shows the cumulative terminal removed fraction after the
# double-sided contact-closure first wave only. It uses the same axes, view,
# and full evaluated grid as the second-final surface below.

# %%
first_surface_fig = plt.figure(figsize=(10, 8), constrained_layout=True)
first_surface_ax = first_surface_fig.add_subplot(111, projection="3d")
first_surface = first_surface_ax.plot_surface(closure_x_mesh, closure_y_mesh, first_final_grid, rcount=first_final_grid.shape[0], ccount=first_final_grid.shape[1], cmap="viridis", edgecolor="none", antialiased=True)
first_surface_ax.set_title(f"First final R surface: double-sided contact closure (baseline R0 = {TARGET_R0:.2f})")
first_surface_ax.set_xlabel(f"Contact closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})", labelpad=10)
first_surface_ax.set_ylabel(f"Contact closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})", labelpad=10)
first_surface_ax.set_zlabel("Population-weighted first final R", labelpad=10)
first_surface_ax.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
first_surface_ax.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
first_surface_ax.set_box_aspect((1.0, 1.0, 0.65))
first_surface_ax.view_init(elev=30, azim=-135)
first_surface_fig.colorbar(first_surface, ax=first_surface_ax, shrink=0.65, pad=0.10, label="Population-weighted first final R")
first_surface_fig.savefig(OUTPUT_DIR / "first_final_surface_3d.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(first_surface_fig)

# %% [markdown]
# ## 7. Second-final three-dimensional surface
#
# The surface uses the same contact-closure grid as the heatmap. Its height and
# color both represent the population-weighted second final R. Explicit row and
# row and column counts prevent Matplotlib from implicitly downsampling the
# evaluated grid
# grid.

# %%
surface_fig = plt.figure(figsize=(10, 8), constrained_layout=True)
surface_ax = surface_fig.add_subplot(111, projection="3d")
surface = surface_ax.plot_surface(closure_x_mesh, closure_y_mesh, second_final_grid, rcount=second_final_grid.shape[0], ccount=second_final_grid.shape[1], cmap="viridis", edgecolor="none", antialiased=True)
surface_ax.scatter(minimum_closure_x, minimum_closure_y, minimum_second_final, marker="*", s=120, c="red", edgecolors="black", linewidths=0.6, depthshade=False, label="Grid minimum")
surface_ax.scatter(optimizer_solution[0], optimizer_solution[1], optimizer_second_final, marker="X", s=90, c="cyan", edgecolors="black", linewidths=0.6, depthshade=False, label=IRPROP_LABEL)
surface_ax.set_title(f"Second final R surface: double-sided contact closure (baseline R0 = {TARGET_R0:.2f})")
surface_ax.set_xlabel(f"Contact closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})", labelpad=10)
surface_ax.set_ylabel(f"Contact closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})", labelpad=10)
surface_ax.set_zlabel("Population-weighted second final R", labelpad=10)
surface_ax.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
surface_ax.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
surface_ax.set_box_aspect((1.0, 1.0, 0.65))
surface_ax.view_init(elev=30, azim=-135)
surface_ax.legend(loc="upper left")
surface_fig.colorbar(surface, ax=surface_ax, shrink=0.65, pad=0.10, label="Population-weighted second final R")
surface_fig.savefig(OUTPUT_DIR / "second_final_surface_3d.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(surface_fig)

# %% [markdown]
# ## 8. Second-minus-first final heatmap and three-dimensional surface
#
# Because `second_final_R` is cumulative across both waves, subtracting
# `first_final_R` isolates the additional population-weighted removed fraction
# accumulated after reopening during the second wave.

# %%
difference_heatmap_fig, difference_heatmap_ax = plt.subplots(figsize=(8.5, 7), constrained_layout=True)
difference_image = difference_heatmap_ax.pcolormesh(
    CLOSURE_VALUES,
    CLOSURE_VALUES,
    second_minus_first_final_grid,
    shading="nearest",
    cmap="viridis",
)
difference_heatmap_ax.set_title(f"Second minus first final R: double-sided contact closure (baseline R0 = {TARGET_R0:.2f})")
difference_heatmap_ax.set_xlabel(f"Contact closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})")
difference_heatmap_ax.set_ylabel(f"Contact closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})")
difference_heatmap_ax.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
difference_heatmap_ax.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
difference_heatmap_ax.set_aspect("equal")
difference_heatmap_ax.set_xticks(np.linspace(0.0, 1.0, 6))
difference_heatmap_ax.set_yticks(np.linspace(0.0, 1.0, 6))
difference_heatmap_fig.colorbar(difference_image, ax=difference_heatmap_ax, label="Population-weighted second minus first final R")
difference_heatmap_fig.savefig(OUTPUT_DIR / "second_minus_first_final_heatmap.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(difference_heatmap_fig)

difference_surface_fig = plt.figure(figsize=(10, 8), constrained_layout=True)
difference_surface_ax = difference_surface_fig.add_subplot(111, projection="3d")
difference_surface = difference_surface_ax.plot_surface(closure_x_mesh, closure_y_mesh, second_minus_first_final_grid, rcount=second_minus_first_final_grid.shape[0], ccount=second_minus_first_final_grid.shape[1], cmap="viridis", edgecolor="none", antialiased=True)
difference_surface_ax.set_title(f"Second minus first final R surface: double-sided contact closure (baseline R0 = {TARGET_R0:.2f})")
difference_surface_ax.set_xlabel(f"Contact closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})", labelpad=10)
difference_surface_ax.set_ylabel(f"Contact closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})", labelpad=10)
difference_surface_ax.set_zlabel("Population-weighted second minus first final R", labelpad=10)
difference_surface_ax.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
difference_surface_ax.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
difference_surface_ax.set_box_aspect((1.0, 1.0, 0.65))
difference_surface_ax.view_init(elev=30, azim=-135)
difference_surface_fig.colorbar(difference_surface, ax=difference_surface_ax, shrink=0.65, pad=0.10, label="Population-weighted second minus first final R")
difference_surface_fig.savefig(OUTPUT_DIR / "second_minus_first_final_surface_3d.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(difference_surface_fig)

# %% [markdown]
# ## 9. Export the grids and optimizer comparison
#
# This final cell is separate from the calculation and display, so the heatmap
# and 3D surfaces remain available in the notebook even if the output location
# is changed or temporarily unavailable.

# %%
grid_results.to_csv(OUTPUT_DIR / "final_state_grids.csv", index=False)
grid_results[["closure_x", "closure_y", "first_final_R"]].to_csv(OUTPUT_DIR / "first_final_grid.csv", index=False)
grid_results[["closure_x", "closure_y", "second_final_R"]].to_csv(OUTPUT_DIR / "second_final_grid.csv", index=False)
grid_results[["closure_x", "closure_y", "second_minus_first_final_R"]].to_csv(OUTPUT_DIR / "second_minus_first_final_grid.csv", index=False)
optimizer_comparison.to_csv(OUTPUT_DIR / "irprop_plus_comparison.csv", index=False)
optimizer_diagnostics.to_csv(OUTPUT_DIR / "irprop_plus_diagnostics.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "second_final_grid.npz",
    closure_values=CLOSURE_VALUES,
    first_final_R=first_final_grid,
    second_final_R=second_final_grid,
    second_minus_first_final_R=second_minus_first_final_grid,
    hardcoded_residence=residence,
    derived_contacts=derived_contacts,
    effective_density=effective_density,
    province_codes=np.asarray(PROVINCE_CODES),
    province_names_zh=province_names_zh,
    target_R0=TARGET_R0,
    k=k,
    closure_model="double-sided contact closure C(c)=D(1-c)@C0@D(1-c)",
    irprop_initial=IRPROP_INITIAL,
    irprop_solution=optimizer_solution,
    irprop_second_final_R=optimizer_second_final,
    irprop_success=optimizer_result.success,
    irprop_iterations=optimizer_result.nit,
)

print(f"Saved contact-closure first/second/difference grids, optimizer comparison, heatmaps, and 3D surfaces to {OUTPUT_DIR}")

# %%
