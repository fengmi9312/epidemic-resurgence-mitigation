# %% [markdown]
# # DIRECT optimization of United States age-setting closure
#
# This validation uses the eight-age-group United States inputs derived from
# Prem et al. setting-specific contact rates and the 2015 WPP population. Home
# and work closure remain fixed at zero. DIRECT optimizes school and other
# closure during the first phase, after which all four settings reopen. The
# objective is the population-weighted cumulative final removed fraction after
# the reopened phase, conditional on infinitesimal reintroduction when the
# reopened state is supercritical.

# %%
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from IPython.display import display
from scipy.optimize import Bounds, direct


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
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "us_age_region_closure_direct"

REGION = "840"
CONTACT_VARIANT = "reciprocal"
TARGET_R0 = 3.0
INITIAL_INFECTION = 0.002
OPEN_CLOSURE = np.zeros(4, dtype=float)
HEATMAP_CLOSURE_VALUES = np.linspace(0.0, 1.0, 101)
SHOW_FIGURES_INLINE = False

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
DIRECT_MAX_FUNCTION_EVALUATIONS = 10000
DIRECT_MAX_ITERATIONS = 2000
DIRECT_EPSILON = 1e-4
DIRECT_LENGTH_TOLERANCE = 1e-4

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 1. Load United States 2015 age populations and setting-specific contacts

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
if setting_names != EXPECTED_SETTING_NAMES:
    raise ValueError(f"Expected setting order {EXPECTED_SETTING_NAMES}, found {setting_names}")
setting_to_index = {name: index for index, name in enumerate(setting_names)}

if data.region_code != REGION:
    raise RuntimeError(f"Expected United States M49 code {REGION}, found {data.region_code}")

input_summary = pd.DataFrame({
    "region": [data.region_name],
    "region_code": [data.region_code],
    "population_year": [2015],
    "age_groups": [len(data.age_labels)],
    "contact_variant": [data.contact_variant],
    "fixed_zero_closures": ["home, work"],
    "optimized_closures": ["school, other"],
})
display(input_summary)

# %% [markdown]
# ## 2. Calibrate the all-open baseline to R0 = 3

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


base_model = build_model(k=1.0)
r0_at_k1 = baseline_r0(base_model)
k = TARGET_R0 / r0_at_k1
model = build_model(k=k)
achieved_r0 = baseline_r0(model)

open_parameters_from_strategy = model.calc_param_from_age_region_closure_strategy(OPEN_CLOSURE)
assert np.allclose(open_parameters_from_strategy["contact_rates"], data.total_contact_rates, atol=1e-12, rtol=1e-12)
assert np.allclose(open_parameters_from_strategy["totmat"], model.get_attr("totmat"), atol=1e-12, rtol=1e-12)
assert np.isclose(achieved_r0, TARGET_R0, atol=1e-10, rtol=1e-10)

calibration_summary = pd.DataFrame({
    "target_R0": [TARGET_R0],
    "R0_at_k1": [r0_at_k1],
    "k": [k],
    "achieved_R0": [achieved_r0],
})
display(calibration_summary)

# %% [markdown]
# ## 3. Optimize school and other closure with DIRECT

# %%
initial_state = epidemic_state_from_model(model)
open_parameters = final_state_parameters_from_model(model)
population_weights = np.asarray(model.get_attr("populations"), dtype=float)
school_index = setting_to_index["school"]
other_index = setting_to_index["other"]
home_index = setting_to_index["home"]
work_index = setting_to_index["work"]
objective_cache: dict[tuple[float, float], float] = {}


def closure_from_school_other(values) -> np.ndarray:
    """Build `(home, school, work, other)` closure with home and work open."""
    pair = np.asarray(values, dtype=float)
    if pair.ndim != 1 or pair.size != 2:
        raise ValueError("school_other_closure must be a one-dimensional vector of length two")
    if np.any(~np.isfinite(pair)) or np.any(pair < -1e-12) or np.any(pair > 1.0 + 1e-12):
        raise ValueError("school and other closure values must be finite and lie in [0, 1]")
    pair = np.clip(pair, 0.0, 1.0)
    closure = OPEN_CLOSURE.copy()
    closure[school_index] = pair[0]
    closure[other_index] = pair[1]
    if closure[home_index] != 0.0 or closure[work_index] != 0.0:
        raise RuntimeError("home and work closure must remain fixed at zero")
    return closure


def second_final_objective(values) -> float:
    """Return reopened cumulative final R for one school/other closure pair."""
    closure = closure_from_school_other(values)
    key = (float(closure[school_index]), float(closure[other_index]))
    cached = objective_cache.get(key)
    if cached is not None:
        return cached
    final_states = predict_age_region_closure_final_states(
        model,
        initial_state,
        open_parameters,
        (closure, OPEN_CLOSURE),
        **PREDICTION_KWARGS,
    )
    value = float(final_state_value(final_states.final, population_weights))
    if not np.isfinite(value):
        raise RuntimeError(f"Non-finite second-final objective at school/other closure {key}")
    objective_cache[key] = value
    return value


direct_result = direct(
    second_final_objective,
    Bounds([0.0, 0.0], [1.0, 1.0]),
    eps=DIRECT_EPSILON,
    maxfun=DIRECT_MAX_FUNCTION_EVALUATIONS,
    maxiter=DIRECT_MAX_ITERATIONS,
    locally_biased=False,
    len_tol=DIRECT_LENGTH_TOLERANCE,
)
direct_solution = np.clip(np.asarray(direct_result.x, dtype=float), 0.0, 1.0)
direct_value = second_final_objective(direct_solution)

if direct_solution.shape != (2,) or not np.all(np.isfinite(direct_solution)):
    raise RuntimeError("DIRECT returned an invalid school/other closure solution")

display(pd.DataFrame({
    "method": ["DIRECT"],
    "school_closure": [direct_solution[0]],
    "other_closure": [direct_solution[1]],
    "second_final_R": [direct_value],
    "success": [bool(direct_result.success)],
    "function_evaluations": [int(direct_result.nfev)],
    "message": [str(direct_result.message)],
}))

# %% [markdown]
# ## 4. Evaluate an independent 101 x 101 heatmap grid

# %%
closure_values = np.asarray(HEATMAP_CLOSURE_VALUES, dtype=float)
second_final_grid = np.empty((len(closure_values), len(closure_values)), dtype=float)

for other_value_index, other_closure in enumerate(closure_values):
    for school_value_index, school_closure in enumerate(closure_values):
        second_final_grid[other_value_index, school_value_index] = second_final_objective((school_closure, other_closure))
    if other_value_index == 0 or (other_value_index + 1) % 10 == 0 or other_value_index + 1 == len(closure_values):
        print(f"Heatmap grid: completed {other_value_index + 1}/{len(closure_values)} rows")

if not np.all(np.isfinite(second_final_grid)):
    raise RuntimeError("The second-final heatmap contains non-finite values")

grid_other_index, grid_school_index = np.unravel_index(np.argmin(second_final_grid), second_final_grid.shape)
grid_solution = np.array([closure_values[grid_school_index], closure_values[grid_other_index]], dtype=float)
grid_value = float(second_final_grid[grid_other_index, grid_school_index])
best_observed_value = min(direct_value, grid_value)

optimization_summary = pd.DataFrame([
    {
        "method": "DIRECT",
        "school_closure": direct_solution[0],
        "other_closure": direct_solution[1],
        "second_final_R": direct_value,
        "gap_from_best_observed": direct_value - best_observed_value,
        "function_evaluations": int(direct_result.nfev),
        "success": bool(direct_result.success),
        "message": str(direct_result.message),
    },
    {
        "method": f"{len(closure_values)}x{len(closure_values)} grid",
        "school_closure": grid_solution[0],
        "other_closure": grid_solution[1],
        "second_final_R": grid_value,
        "gap_from_best_observed": grid_value - best_observed_value,
        "function_evaluations": int(second_final_grid.size),
        "success": True,
        "message": "Independent regular-grid check",
    },
])
display(optimization_summary)

school_mesh, other_mesh = np.meshgrid(closure_values, closure_values, indexing="xy")
grid_results = pd.DataFrame({
    "home_closure": np.zeros(second_final_grid.size, dtype=float),
    "school_closure": school_mesh.ravel(),
    "work_closure": np.zeros(second_final_grid.size, dtype=float),
    "other_closure": other_mesh.ravel(),
    "second_final_R": second_final_grid.ravel(),
})

# %% [markdown]
# ## 5. Plot the second-final heatmap and both minima

# %%
if not SHOW_FIGURES_INLINE:
    import matplotlib

    matplotlib.use("Agg")
import matplotlib.pyplot as plt


heatmap_fig, axis = plt.subplots(figsize=(8.4, 7.0), constrained_layout=True)
image = axis.pcolormesh(
    closure_values,
    closure_values,
    second_final_grid,
    shading="nearest",
    cmap="viridis",
)
axis.scatter(
    grid_solution[0],
    grid_solution[1],
    marker="*",
    s=190,
    c="white",
    edgecolors="black",
    linewidths=0.9,
    clip_on=False,
    zorder=3,
    label=f"{len(closure_values)}x{len(closure_values)} grid minimum",
)
axis.scatter(
    direct_solution[0],
    direct_solution[1],
    marker="X",
    s=110,
    c="red",
    edgecolors="black",
    linewidths=0.8,
    clip_on=False,
    zorder=4,
    label="DIRECT solution",
)
axis.set_title(
    f"Second final R after reopening: {data.region_name}\n"
    f"home = work = 0, baseline R0 = {TARGET_R0:.2f}"
)
axis.set_xlabel("School closure")
axis.set_ylabel("Other closure")
axis.set_xlim(closure_values[0] - 0.02, closure_values[-1] + 0.02)
axis.set_ylim(closure_values[0] - 0.02, closure_values[-1] + 0.02)
axis.set_aspect("equal")
axis.set_xticks(np.linspace(0.0, 1.0, 6))
axis.set_yticks(np.linspace(0.0, 1.0, 6))
axis.legend(loc="upper left")
heatmap_fig.colorbar(image, ax=axis, label="Population-weighted cumulative second final R")
heatmap_fig.savefig(OUTPUT_DIR / "second_final_heatmap.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(heatmap_fig)

# %% [markdown]
# ## 6. Export the DIRECT audit and heatmap grid

# %%
optimization_summary.to_csv(OUTPUT_DIR / "optimization_summary.csv", index=False)
grid_results.to_csv(OUTPUT_DIR / "second_final_grid.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "second_final_grid.npz",
    closure_values=closure_values,
    second_final_grid=second_final_grid,
    direct_solution=direct_solution,
    direct_value=direct_value,
    grid_solution=grid_solution,
    grid_value=grid_value,
    age_labels=np.asarray(data.age_labels),
    population_counts=data.population_counts,
    contact_rates_by_setting=data.contact_rates_by_setting,
    setting_names=np.asarray(setting_names),
    contact_variant=data.contact_variant,
    region_code=data.region_code,
    region_name=data.region_name,
    dataset_version="v3",
    population_year=2015,
    target_R0=TARGET_R0,
    achieved_R0=achieved_r0,
    k=k,
)

print(f"Saved the DIRECT audit, grid, and second-final heatmap to {OUTPUT_DIR}")

# %%
