# %% [markdown]
# # Two-province unconstrained closure grid
#
# This notebook evaluates every pair of closure levels for a two-province
# subsystem. The two closure coordinates vary independently over 101 values
# from 0 to 1, so there is no closure-budget constraint. Exactly
# `101 x 101 = 10,201` strategies are evaluated, and one iRprop+ run from
# `(0, 0)` is compared with the exhaustive-grid minimum.
#
# The default subsystem contains Guangdong and Shandong, the two most populous
# units in the current province workbook. After selecting their 2 x 2 residence
# block, each column is renormalized to sum to one. The resulting model is
# therefore a closed two-province conditional subsystem; it is not the same as
# keeping the other 29 provinces in the model with zero closure.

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
from src.models import nm_sir_residence_closure
from src.optimizers import OptimizationProblem, minimize_irprop_plus


DATA_PATH = ROOT / "data_assets" / "processed" / "spatial_mixing_inputs" / "province_level" / "direct_formula" / "v1" / "complete.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "two_province_closure_grid"

PROVINCE_CODES = ("440000", "370000")
PROVINCE_PLOT_LABELS = ("Guangdong", "Shandong")
TARGET_R0 = 3.0
INITIAL_INFECTION = 0.002
CLOSURE_VALUES = np.linspace(0.0, 1.0, 101)

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
IRPROP_INITIAL = np.zeros(2)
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
# ## 1. Build the closed two-province subsystem
#
# Residence columns describe where residents of each origin province are
# present. Restricting the full matrix to two provinces removes destinations
# outside the subsystem, so the selected columns are conditioned on the
# retained destinations and renormalized. `retained_residence_share` reports
# how much of each original column was retained before this normalization.

# %%
complete_data = load_spatial_mixing_inputs(DATA_PATH)

code_to_index = {str(code): index for index, code in enumerate(complete_data.city_codes)}
missing_codes = [code for code in PROVINCE_CODES if code not in code_to_index]
if missing_codes:
    raise ValueError(f"Province codes are absent from the complete workbook: {missing_codes}")

selected_indices = np.asarray([code_to_index[code] for code in PROVINCE_CODES], dtype=int)
residence = complete_data.residence[np.ix_(selected_indices, selected_indices)].copy()
retained_residence_share = residence.sum(axis=0)
if np.any(retained_residence_share <= 0.0):
    raise ValueError("Each selected province must retain positive residence mass in the subsystem")
residence /= retained_residence_share[None, :]

population_counts = complete_data.population_counts[selected_indices].copy()
populations = population_counts / population_counts.sum()
effective_density = complete_data.effective_density[selected_indices].copy()
province_names = complete_data.city_names[selected_indices].copy()
province_names_zh = complete_data.city_names_zh[selected_indices].copy()

subset_summary = complete_data.cities.iloc[selected_indices][["city_code", "city_name_zh", "population_counts"]].reset_index(drop=True)
subset_summary["subsystem_population_fraction"] = populations
subset_summary["retained_residence_share"] = retained_residence_share

assert residence.shape == (2, 2)
assert np.allclose(residence.sum(axis=0), 1.0, atol=1e-12, rtol=0.0)
assert np.isclose(populations.sum(), 1.0, atol=1e-12, rtol=0.0)

display(subset_summary)
display(pd.DataFrame(residence, index=province_names_zh, columns=province_names_zh))

# %% [markdown]
# ## 2. Calibrate the two-province baseline to the target R0
#
# `k` is recalibrated after subsetting, so `TARGET_R0` refers to the open
# baseline of this two-province system rather than to the original 31-province
# model.

# %%
def build_model(k: float) -> nm_sir_residence_closure:
    """Build the two-province closure model at one transmission scale."""
    return nm_sir_residence_closure(
        i0=INITIAL_INFECTION,
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
        residence=residence,
        population_counts=population_counts,
        effective_density=effective_density,
        city_names=province_names,
    )


def baseline_r0(model: nm_sir_residence_closure) -> float:
    """Return the spectral-radius R0 of the all-open baseline."""
    return effective_reproduction_number(np.ones(2), model.get_attr("totmat"), model.get_attr("lambda_eff"))


base_model = build_model(k=1.0)
r0_at_k1 = baseline_r0(base_model)
k = TARGET_R0 / r0_at_k1
model = build_model(k=k)
achieved_r0 = baseline_r0(model)

expected_contacts = residence.T @ ((effective_density / (residence @ populations))[:, None] * residence)
assert np.allclose(model.get_attr("contacts"), expected_contacts, atol=1e-10, rtol=1e-10)
assert np.isclose(achieved_r0, TARGET_R0, atol=1e-10, rtol=1e-10)

display(pd.DataFrame({"target_R0": [TARGET_R0], "R0_at_k1": [r0_at_k1], "k": [k], "achieved_R0": [achieved_r0]}))

# %% [markdown]
# ## 3. Evaluate all 10,201 closure pairs
#
# The first province is the x coordinate and the second province is the y
# coordinate. Each cell is the resident-population-weighted cumulative removed
# fraction after the controlled first wave and the reopened second wave.
# When reopening is supercritical, the final-size solver selects its largest
# solution. This represents a major second outbreak triggered by an
# infinitesimal reintroduction, rather than a permanently infection-free system.

# %%
def evaluate_second_final_grid(model: nm_sir_residence_closure, closure_values: np.ndarray, *, show_progress: bool = True) -> np.ndarray:
    """Evaluate second final R for every independent pair of closure values."""
    values = np.asarray(closure_values, dtype=float)
    if values.ndim != 1 or np.any(values < 0.0) or np.any(values > 1.0):
        raise ValueError("closure_values must be a 1D array contained in [0, 1]")
    weights = np.asarray(model.get_attr("populations"), dtype=float)
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    reopen_parameters = final_state_parameters_after_terminal(open_parameters)

    second_final = np.empty((len(values), len(values)), dtype=float)
    for y_index, closure_y in enumerate(values):
        for x_index, closure_x in enumerate(values):
            strategy = np.asarray([closure_x, closure_y], dtype=float)
            controlled_matrix = model.calc_param_from_residence_closure_strategy(strategy)["totmat"]
            controlled_parameters = open_parameters.updated(transmission_matrix=controlled_matrix)
            final_states = predict_final_state_sequence(state, (controlled_parameters, reopen_parameters), **PREDICTION_KWARGS)
            second_final[y_index, x_index] = final_state_value(final_states.final, weights)
        if show_progress and (y_index == 0 or (y_index + 1) % 10 == 0 or y_index + 1 == len(values)):
            print(f"Completed {y_index + 1}/{len(values)} rows")
    return second_final


second_final_grid = evaluate_second_final_grid(model, CLOSURE_VALUES)
if not np.all(np.isfinite(second_final_grid)):
    raise RuntimeError("The grid contains non-finite second-final values")

minimum_y_index, minimum_x_index = np.unravel_index(np.argmin(second_final_grid), second_final_grid.shape)
minimum_closure_x = CLOSURE_VALUES[minimum_x_index]
minimum_closure_y = CLOSURE_VALUES[minimum_y_index]
minimum_second_final = second_final_grid[minimum_y_index, minimum_x_index]

closure_x_mesh, closure_y_mesh = np.meshgrid(CLOSURE_VALUES, CLOSURE_VALUES)
grid_results = pd.DataFrame({
    "closure_x": closure_x_mesh.ravel(),
    "closure_y": closure_y_mesh.ravel(),
    "second_final_R": second_final_grid.ravel(),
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
# The optimizer starts once at `(0, 0)`. Its objective and box-aware finite-
# difference gradient use the same NumPy final-state prediction as the grid.
# iRprop+ is a local optimizer, so its result is reported against the exhaustive
# grid rather than assumed to be the global minimum.

# %%
optimizer_state = epidemic_state_from_model(model)
optimizer_open_parameters = final_state_parameters_from_model(model)
optimizer_reopen_parameters = final_state_parameters_after_terminal(optimizer_open_parameters)
optimizer_weights = np.asarray(model.get_attr("populations"), dtype=float)
optimizer_gradient_cache = {"strategy": None, "gradient": None}


def second_final_value(strategy) -> float:
    """Return the reopened second-final objective for one closure strategy."""
    controlled_matrix = model.calc_param_from_residence_closure_strategy(strategy)["totmat"]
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
        "method": "101x101 grid",
        "closure_x": minimum_closure_x,
        "closure_y": minimum_closure_y,
        "second_final_R": minimum_second_final,
        "success": True,
        "iterations": 0,
        "message": "Exhaustive grid minimum",
    },
    {
        "method": "iRprop+ from (0, 0)",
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
# Both figures are always saved. Set `SHOW_FIGURES_INLINE = True` only when an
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
heatmap_ax.scatter(minimum_closure_x, minimum_closure_y, marker="*", s=150, c="white", edgecolors="black", linewidths=0.8, label="Grid minimum")
heatmap_ax.scatter(optimizer_solution[0], optimizer_solution[1], marker="X", s=100, c="red", edgecolors="black", linewidths=0.7, label="iRprop+ from (0, 0)")
heatmap_ax.set_title(f"Second final R after reopening (baseline R0 = {TARGET_R0:.2f})")
heatmap_ax.set_xlabel(f"Activity closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})")
heatmap_ax.set_ylabel(f"Activity closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})")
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
# ## 6. Three-dimensional surface
#
# The surface uses the same grid as the heatmap. Its height and color both
# represent the population-weighted second final R. Explicit row and column
# counts prevent Matplotlib from implicitly downsampling the 101 x 101 grid.

# %%
surface_fig = plt.figure(figsize=(10, 8), constrained_layout=True)
surface_ax = surface_fig.add_subplot(111, projection="3d")
surface = surface_ax.plot_surface(closure_x_mesh, closure_y_mesh, second_final_grid, rcount=second_final_grid.shape[0], ccount=second_final_grid.shape[1], cmap="viridis", edgecolor="none", antialiased=True)
surface_ax.scatter(minimum_closure_x, minimum_closure_y, minimum_second_final, marker="*", s=120, c="red", edgecolors="black", linewidths=0.6, depthshade=False, label="Grid minimum")
surface_ax.scatter(optimizer_solution[0], optimizer_solution[1], optimizer_second_final, marker="X", s=90, c="cyan", edgecolors="black", linewidths=0.6, depthshade=False, label="iRprop+ from (0, 0)")
surface_ax.set_title(f"Second final R surface after reopening (baseline R0 = {TARGET_R0:.2f})")
surface_ax.set_xlabel(f"Activity closure in {PROVINCE_PLOT_LABELS[0]} ({PROVINCE_CODES[0]})", labelpad=10)
surface_ax.set_ylabel(f"Activity closure in {PROVINCE_PLOT_LABELS[1]} ({PROVINCE_CODES[1]})", labelpad=10)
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
# ## 7. Export the grid and optimizer comparison
#
# This final cell is separate from the calculation and display, so the heatmap
# and 3D surface remain available in the notebook even if the output location
# is changed or temporarily unavailable.

# %%
grid_results.to_csv(OUTPUT_DIR / "second_final_grid.csv", index=False)
optimizer_comparison.to_csv(OUTPUT_DIR / "irprop_plus_comparison.csv", index=False)
optimizer_diagnostics.to_csv(OUTPUT_DIR / "irprop_plus_diagnostics.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "second_final_grid.npz",
    closure_values=CLOSURE_VALUES,
    second_final_R=second_final_grid,
    province_codes=np.asarray(PROVINCE_CODES),
    province_names_zh=province_names_zh,
    target_R0=TARGET_R0,
    k=k,
    irprop_initial=IRPROP_INITIAL,
    irprop_solution=optimizer_solution,
    irprop_second_final_R=optimizer_second_final,
    irprop_success=optimizer_result.success,
    irprop_iterations=optimizer_result.nit,
)

print(f"Saved grid, optimizer comparison, heatmap, and 3D surface to {OUTPUT_DIR}")

# %%
