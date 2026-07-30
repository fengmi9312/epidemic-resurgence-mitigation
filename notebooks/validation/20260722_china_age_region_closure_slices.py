# %% [markdown]
# # Pairwise setting-closure slices for the China age-structured model
#
# The four closure coordinates use the fixed order
# `(home, school, work, other)`. This validation keeps home closure at zero and
# examines the three two-dimensional planes obtained by also fixing one of
# school, work, or other closure at zero:
#
# 1. `home = school = 0`, varying work and other;
# 2. `home = work = 0`, varying school and other;
# 3. `home = other = 0`, varying school and work.
#
# Each cell applies the selected closure during the first wave and then sets all
# four closure coordinates to zero during the reopened second phase. The plotted
# value is the population-weighted cumulative final removed fraction after that
# second phase, conditional on infinitesimal reintroduction when reopening is
# supercritical.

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

from src.age_region_closure import predict_age_region_closure_final_states
from src.data_loaders import EXPECTED_SETTING_NAMES, load_age_region_mixing_inputs
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import epidemic_state_from_model, final_state_parameters_from_model, final_state_value
from src.models import nm_sir_age_region_closure


DATA_PATH = ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "prem2017_wpp2019" / "v2" / "complete.npz"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "china_age_region_closure_slices"

REGION = "China"
CONTACT_VARIANT = "reciprocal"
TARGET_R0 = 3.0
INITIAL_INFECTION = 0.002
CLOSURE_VALUES = np.linspace(0.0, 1.0, 101)
OPEN_CLOSURE = np.zeros(4, dtype=float)
SHOW_FIGURES_INLINE = False

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}

SLICE_SPECS = (
    {"key": "home_school_zero", "fixed": ("home", "school"), "x": "work", "y": "other"},
    {"key": "home_work_zero", "fixed": ("home", "work"), "x": "school", "y": "other"},
    {"key": "home_other_zero", "fixed": ("home", "other"), "x": "school", "y": "work"},
)
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 1. Load China 2015 age populations and setting-specific contact rates

# %%
data = load_age_region_mixing_inputs(DATA_PATH, REGION, contact_variant=CONTACT_VARIANT)
setting_names = tuple(data.setting_names)
if setting_names != EXPECTED_SETTING_NAMES:
    raise ValueError(f"Expected setting order {EXPECTED_SETTING_NAMES}, found {setting_names}")
setting_to_index = {name: index for index, name in enumerate(setting_names)}

for spec in SLICE_SPECS:
    names = (*spec["fixed"], spec["x"], spec["y"])
    if len(set(names)) != 4 or set(names) != set(setting_names):
        raise ValueError(f"Invalid closure slice specification: {spec}")

input_summary = pd.DataFrame({
    "region": [data.region_name],
    "region_code": [data.region_code],
    "population_year": [2015],
    "age_groups": [len(data.age_labels)],
    "contact_variant": [data.contact_variant],
    "setting_order": [", ".join(setting_names)],
})
display(input_summary)

# %% [markdown]
# ## 2. Calibrate the all-open age-structured baseline to R0 = 3

# %%
def build_model(k: float) -> nm_sir_age_region_closure:
    """Build the China age-structured model at one transmission scale."""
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

display(pd.DataFrame({"target_R0": [TARGET_R0], "R0_at_k1": [r0_at_k1], "k": [k], "achieved_R0": [achieved_r0]}))

# %% [markdown]
# ## 3. Evaluate the three 101 x 101 second-final slices

# %%
initial_state = epidemic_state_from_model(model)
open_parameters = final_state_parameters_from_model(model)
population_weights = np.asarray(model.get_attr("populations"), dtype=float)


def evaluate_second_final_slice(x_setting: str, y_setting: str, closure_values: np.ndarray, *, show_progress: bool = True) -> np.ndarray:
    """Evaluate one two-setting slice while all other closure values stay zero."""
    values = np.asarray(closure_values, dtype=float)
    if values.ndim != 1 or np.any(values < 0.0) or np.any(values > 1.0):
        raise ValueError("closure_values must be a 1D array contained in [0, 1]")
    x_index = setting_to_index[x_setting]
    y_index = setting_to_index[y_setting]
    result_grid = np.empty((len(values), len(values)), dtype=float)

    for y_value_index, y_closure in enumerate(values):
        for x_value_index, x_closure in enumerate(values):
            first_phase_closure = OPEN_CLOSURE.copy()
            first_phase_closure[x_index] = x_closure
            first_phase_closure[y_index] = y_closure
            final_states = predict_age_region_closure_final_states(
                model,
                initial_state,
                open_parameters,
                (first_phase_closure, OPEN_CLOSURE),
                **PREDICTION_KWARGS,
            )
            result_grid[y_value_index, x_value_index] = final_state_value(final_states.final, population_weights)
        if show_progress and (y_value_index == 0 or (y_value_index + 1) % 10 == 0 or y_value_index + 1 == len(values)):
            print(f"{x_setting} x {y_setting}: completed {y_value_index + 1}/{len(values)} rows")
    return result_grid


second_final_grids = {
    spec["key"]: evaluate_second_final_slice(spec["x"], spec["y"], CLOSURE_VALUES)
    for spec in SLICE_SPECS
}
if any(not np.all(np.isfinite(grid)) for grid in second_final_grids.values()):
    raise RuntimeError("At least one second-final slice contains non-finite values")
expected_grid_shape = (len(CLOSURE_VALUES), len(CLOSURE_VALUES))
if any(grid.shape != expected_grid_shape for grid in second_final_grids.values()):
    raise RuntimeError(f"Every second-final slice must have shape {expected_grid_shape}")
open_baseline_values = np.asarray([grid[0, 0] for grid in second_final_grids.values()])
if not np.allclose(open_baseline_values, open_baseline_values[0], atol=1e-12, rtol=1e-12):
    raise RuntimeError("The three slices disagree at their common all-open point")

closure_x_mesh, closure_y_mesh = np.meshgrid(CLOSURE_VALUES, CLOSURE_VALUES)
minimum_rows = []
grid_frames = []
for spec in SLICE_SPECS:
    grid = second_final_grids[spec["key"]]
    minimum_y_index, minimum_x_index = np.unravel_index(np.argmin(grid), grid.shape)
    closure_columns = {f"{name}_closure": np.zeros(grid.size, dtype=float) for name in setting_names}
    closure_columns[f"{spec['x']}_closure"] = closure_x_mesh.ravel()
    closure_columns[f"{spec['y']}_closure"] = closure_y_mesh.ravel()
    minimum_rows.append({
        "slice": spec["key"],
        "fixed_zero_closures": ", ".join(spec["fixed"]),
        "x_setting": spec["x"],
        "y_setting": spec["y"],
        "optimal_x_closure": CLOSURE_VALUES[minimum_x_index],
        "optimal_y_closure": CLOSURE_VALUES[minimum_y_index],
        "minimum_second_final_R": grid[minimum_y_index, minimum_x_index],
    })
    grid_frames.append(pd.DataFrame({
        "slice": spec["key"],
        "fixed_zero_closures": ", ".join(spec["fixed"]),
        "x_setting": spec["x"],
        "y_setting": spec["y"],
        "x_closure": closure_x_mesh.ravel(),
        "y_closure": closure_y_mesh.ravel(),
        **closure_columns,
        "second_final_R": grid.ravel(),
    }))

minimum_results = pd.DataFrame(minimum_rows)
grid_results = pd.concat(grid_frames, ignore_index=True)
display(minimum_results)

# %% [markdown]
# ## 4. Plot the three second-final heatmaps on one shared color scale

# %%
if not SHOW_FIGURES_INLINE:
    import matplotlib

    matplotlib.use("Agg")
import matplotlib.pyplot as plt


shared_vmin = min(float(grid.min()) for grid in second_final_grids.values())
shared_vmax = max(float(grid.max()) for grid in second_final_grids.values())

heatmap_fig, axes = plt.subplots(1, 3, figsize=(18, 5.8), constrained_layout=True)
for axis, spec, minimum in zip(axes, SLICE_SPECS, minimum_rows):
    grid = second_final_grids[spec["key"]]
    image = axis.pcolormesh(CLOSURE_VALUES, CLOSURE_VALUES, grid, shading="nearest", cmap="viridis", vmin=shared_vmin, vmax=shared_vmax)
    axis.scatter(minimum["optimal_x_closure"], minimum["optimal_y_closure"], marker="*", s=130, c="white", edgecolors="black", linewidths=0.8, clip_on=False, zorder=3, label="Grid minimum")
    axis.set_title(f"{spec['fixed'][0]} = {spec['fixed'][1]} = 0")
    axis.set_xlabel(f"{spec['x'].capitalize()} closure")
    axis.set_ylabel(f"{spec['y'].capitalize()} closure")
    axis.set_xlim(CLOSURE_VALUES[0] - 0.02, CLOSURE_VALUES[-1] + 0.02)
    axis.set_ylim(CLOSURE_VALUES[0] - 0.02, CLOSURE_VALUES[-1] + 0.02)
    axis.set_aspect("equal")
    axis.set_xticks(np.linspace(0.0, 1.0, 6))
    axis.set_yticks(np.linspace(0.0, 1.0, 6))
    axis.legend(loc="upper left")

heatmap_fig.suptitle(f"Second final R after reopening: {data.region_name} age-setting closure (baseline R0 = {TARGET_R0:.2f})", fontsize=15)
heatmap_fig.colorbar(image, ax=axes, shrink=0.88, pad=0.02, label="Population-weighted second final R")
heatmap_fig.savefig(OUTPUT_DIR / "second_final_pairwise_heatmaps.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(heatmap_fig)

# %% [markdown]
# ## 5. Plot the three second-final three-dimensional surfaces

# %%
surface_fig, surface_axes = plt.subplots(1, 3, figsize=(20, 6.5), subplot_kw={"projection": "3d"}, constrained_layout=True)
for axis, spec, minimum in zip(surface_axes, SLICE_SPECS, minimum_rows):
    grid = second_final_grids[spec["key"]]
    surface = axis.plot_surface(
        closure_x_mesh,
        closure_y_mesh,
        grid,
        rcount=grid.shape[0],
        ccount=grid.shape[1],
        cmap="viridis",
        vmin=shared_vmin,
        vmax=shared_vmax,
        edgecolor="none",
        antialiased=True,
    )
    axis.scatter(
        minimum["optimal_x_closure"],
        minimum["optimal_y_closure"],
        minimum["minimum_second_final_R"],
        marker="*",
        s=110,
        c="red",
        edgecolors="black",
        linewidths=0.6,
        depthshade=False,
        label="Grid minimum",
    )
    axis.set_title(f"{spec['fixed'][0]} = {spec['fixed'][1]} = 0")
    axis.set_xlabel(f"{spec['x'].capitalize()} closure", labelpad=8)
    axis.set_ylabel(f"{spec['y'].capitalize()} closure", labelpad=8)
    axis.set_xlim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
    axis.set_ylim(CLOSURE_VALUES[0], CLOSURE_VALUES[-1])
    axis.set_zlim(shared_vmin, shared_vmax)
    axis.set_box_aspect((1.0, 1.0, 0.7))
    axis.view_init(elev=28, azim=45)
    axis.legend(loc="upper left")

surface_fig.suptitle(f"Second final R after reopening: {data.region_name} age-setting closure (baseline R0 = {TARGET_R0:.2f})", fontsize=15)
surface_fig.colorbar(surface, ax=surface_axes, shrink=0.65, pad=0.06, label="Population-weighted second final R")
surface_fig.savefig(OUTPUT_DIR / "second_final_pairwise_surfaces_3d.png", dpi=200, bbox_inches="tight")

if SHOW_FIGURES_INLINE:
    plt.show()
plt.close(surface_fig)

# %% [markdown]
# ## 6. Export the evaluated slices

# %%
minimum_results.to_csv(OUTPUT_DIR / "slice_minima.csv", index=False)
grid_results.to_csv(OUTPUT_DIR / "second_final_pairwise_grids.csv", index=False)
np.savez_compressed(
    OUTPUT_DIR / "second_final_pairwise_grids.npz",
    closure_values=CLOSURE_VALUES,
    home_school_zero=second_final_grids["home_school_zero"],
    home_work_zero=second_final_grids["home_work_zero"],
    home_other_zero=second_final_grids["home_other_zero"],
    setting_names=np.asarray(setting_names),
    age_labels=np.asarray(data.age_labels),
    population_counts=data.population_counts,
    contact_rates_by_setting=data.contact_rates_by_setting,
    contact_variant=data.contact_variant,
    population_year=2015,
    target_R0=TARGET_R0,
    achieved_R0=achieved_r0,
    k=k,
)

print(f"Saved the three second-final closure slices, shared-scale heatmap, and three-dimensional surfaces to {OUTPUT_DIR}")

# %%
