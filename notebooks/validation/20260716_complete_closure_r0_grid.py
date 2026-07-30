# %% [markdown]
# # Province-level closure x R0 validation
#
# This notebook uses the 31-province spatial-mixing inputs. For every
# `(R0, closure budget)` pair, it optimizes two objectives:
#
# - `first_opt`: minimize the population-weighted first-wave final removed state.
# - `second_opt`: minimize the population-weighted second-wave final removed state.
#   This is the cumulative state after both waves, not only new removals in wave 2.
#
# The budget is the exact resident-population-weighted quantity
# `closure @ populations == closure_budget`. These are explicit modeling choices:
# closure controls activity-location intensity, while its budget is weighted by
# resident population rather than effective presence `residence @ populations`.
#
# Each objective is solved from one uniform and several random feasible initial
# strategies. The successful solution with the smallest objective is retained.

# %%
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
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
from src.final_state import epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient, predict_final_state, predict_final_state_sequence
from src.models import nm_sir_residence_closure
from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_multistart, minimize_problem


DATA_PATH = ROOT / "data_assets" / "processed" / "spatial_mixing_inputs" / "province_level" / "direct_formula" / "v1" / "complete.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "notebook_outputs" / "province_closure_r0_grid"

R0_VALUES = np.linspace(1.1, 6.1, 10)
CLOSURE_BUDGETS = np.linspace(0.1, 1.0, 10)
INITIAL_INFECTION = 0.002

SURVIVAL = weibull_survival(shape=2.0, scale=5.0, n_steps=3001, step_size=0.01)
PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
OPTIMIZER_OPTIONS = {"maxiter": 1000, "ftol": 1e-8, "disp": False}
OPTIMIZER_TOL = 1e-8
N_INITIAL_STRATEGIES = 5
RANDOM_SEED = 20260716
FEASIBILITY_TOL = 1e-6
RNG = np.random.default_rng(RANDOM_SEED)

# %% [markdown]
# ## 1. Load the province inputs and calibrate k

# %%
data = load_spatial_mixing_inputs(DATA_PATH)
populations = np.asarray(data.populations, dtype=float)
n_provinces = data.n_groups

if n_provinces != 31:
    raise ValueError(f"Expected 31 province-level units, found {n_provinces}")
if not np.isclose(populations.sum(), 1.0, atol=1e-12, rtol=0.0):
    raise ValueError("Population fractions must sum to one")


def build_model(k: float) -> nm_sir_residence_closure:
    """Build the province-level closure model for one transmission scale."""
    return nm_sir_residence_closure(
        i0=INITIAL_INFECTION,
        k=k,
        srv_inf=SURVIVAL,
        srv_rem=SURVIVAL,
        residence=data.residence,
        population_counts=data.population_counts,
        effective_density=data.effective_density,
        city_names=data.city_names,
    )


base_model = build_model(k=1.0)
assert np.allclose(base_model.get_attr("contacts"), data.contacts, atol=1e-8, rtol=1e-8)

r0_at_k1 = effective_reproduction_number(np.ones(n_provinces), base_model.get_attr("totmat"), base_model.get_attr("lambda_eff"))
K_VALUES = R0_VALUES / r0_at_k1

display(pd.DataFrame({"target_R0": R0_VALUES, "k": K_VALUES}))

# %%
fig, axes = plt.subplots(1, 2, figsize=(15, 6), constrained_layout=True)

contact_values = np.ma.masked_less_equal(base_model.get_attr("contacts"), 0.0)
contact_cmap = plt.colormaps["viridis"].copy()
contact_cmap.set_bad("white")
contact_image = axes[0].imshow(
    contact_values,
    aspect="auto",
    cmap=contact_cmap,
    norm=LogNorm(vmin=float(contact_values.min()), vmax=float(contact_values.max())),
)
axes[0].set_title("Province contact matrix at k = 1")
axes[0].set_xlabel("Residence province index")
axes[0].set_ylabel("Residence province index")
fig.colorbar(contact_image, ax=axes[0], label="Contact intensity (log scale)")

province_indices = np.arange(n_provinces)
axes[1].bar(province_indices, populations, width=0.8)
axes[1].set_title("Province population distribution")
axes[1].set_xlabel("Province")
axes[1].set_ylabel("Population fraction")
axes[1].set_xticks(province_indices, data.city_names_zh, rotation=90, fontsize=7)

plt.show()

# %% [markdown]
# ## 2. Simple multi-start SLSQP
#
# The closure budget is an equality constraint:
# `closure @ populations == closure_budget`.
# Random initial strategies are shifted and clipped until they satisfy this
# constraint. No priority starts, warm starts, screening, KKT filtering, or
# continuity repair is used.

# %%
def random_feasible_strategy(closure_budget: float) -> np.ndarray:
    """Generate one random strategy with the exact population-weighted budget."""
    if np.isclose(closure_budget, 0.0):
        return np.zeros(n_provinces)
    if np.isclose(closure_budget, 1.0):
        return np.ones(n_provinces)

    raw = RNG.random(n_provinces)
    lower_shift, upper_shift = -1.0, 1.0
    for _ in range(80):
        shift = 0.5 * (lower_shift + upper_shift)
        strategy = np.clip(raw + shift, 0.0, 1.0)
        if strategy @ populations < closure_budget:
            lower_shift = shift
        else:
            upper_shift = shift
    return np.clip(raw + 0.5 * (lower_shift + upper_shift), 0.0, 1.0)


def make_initial_strategies(closure_budget: float) -> list[tuple[str, np.ndarray]]:
    """Return one uniform and several random feasible initial strategies."""
    if np.isclose(closure_budget, 0.0) or np.isclose(closure_budget, 1.0):
        endpoint = np.full(n_provinces, closure_budget, dtype=float)
        return [("unique_endpoint", endpoint)]

    starts = [("uniform", np.full(n_provinces, closure_budget, dtype=float))]
    starts.extend((f"random_{index}", random_feasible_strategy(closure_budget)) for index in range(1, N_INITIAL_STRATEGIES))
    return starts


def closure_budget_constraint(closure_budget: float) -> OptimizationConstraint:
    """Return the exact population-weighted closure constraint."""
    return OptimizationConstraint(kind="eq", function=lambda strategy: float(np.asarray(strategy) @ populations - closure_budget), gradient=lambda _strategy: populations.copy())


def closure_objective_value(model: nm_sir_residence_closure, state, open_parameters, strategy, fstate: str):
    """Assemble an external first- or second-final-state objective."""
    controlled_matrix = model.calc_param_from_residence_closure_strategy(strategy)["totmat"]
    controlled_parameters = open_parameters.updated(transmission_matrix=controlled_matrix)
    if fstate == "first":
        final_state = predict_final_state(state, controlled_parameters, **PREDICTION_KWARGS)
        return final_state_value(final_state, populations)
    if fstate == "second":
        reopen_parameters = final_state_parameters_after_terminal(open_parameters)
        final_states = predict_final_state_sequence(state, (controlled_parameters, reopen_parameters), **PREDICTION_KWARGS)
        return final_state_value(final_states.final, populations)
    raise ValueError("fstate must be 'first' or 'second'")


def closure_gradient(model: nm_sir_residence_closure, state, open_parameters, strategy: np.ndarray, fstate: str) -> np.ndarray:
    """Differentiate the explicitly assembled external objective."""
    return final_state_value_and_gradient(strategy, lambda strategy_t: closure_objective_value(model, state, open_parameters, strategy_t, fstate))


def run_closure_problem_from_multiple_starts(model: nm_sir_residence_closure, closure_budget: float, fstate: str) -> tuple[np.ndarray, float, str, list[dict]]:
    """Build one closure problem and send its starts to the generic optimizer."""
    starts = make_initial_strategies(closure_budget)
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    objective_function = lambda strategy: closure_objective_value(model, state, open_parameters, strategy, fstate)
    gradient_function = lambda strategy: closure_gradient(model, state, open_parameters, strategy, fstate)

    if len(starts) == 1:
        start_name, strategy = starts[0]
        objective = float(objective_function(strategy))
        budget_residual = abs(float(strategy @ populations - closure_budget))
        valid = bool(
            strategy.shape == (n_provinces,)
            and np.all(np.isfinite(strategy))
            and np.isfinite(objective)
            and np.all(strategy >= -FEASIBILITY_TOL)
            and np.all(strategy <= 1.0 + FEASIBILITY_TOL)
            and budget_residual <= FEASIBILITY_TOL
        )
        if not valid:
            raise RuntimeError(f"The unique endpoint is invalid for fstate={fstate}, budget={closure_budget:.3f}")
        row = {
            "run_index": 1,
            "start_name": start_name,
            "success": True,
            "objective": objective,
            "iterations": 0,
            "budget_residual": budget_residual,
            "message": "Unique feasible endpoint",
            "selected": True,
        }
        return strategy, objective, start_name, [row]

    problem = OptimizationProblem(initial=starts[0][1], objective=objective_function, gradient=gradient_function, bounds=[(0.0, 1.0)] * n_provinces, constraints=(closure_budget_constraint(closure_budget),))

    def result_is_valid(result) -> bool:
        strategy = np.asarray(result.solution, dtype=float)
        budget_residual = abs(float(strategy @ populations - closure_budget))
        objective = float(objective_function(strategy))
        return bool(np.isfinite(objective) and np.all(np.isfinite(strategy)) and np.all(strategy >= -FEASIBILITY_TOL) and np.all(strategy <= 1.0 + FEASIBILITY_TOL) and budget_residual <= FEASIBILITY_TOL)

    multistart = minimize_multistart(problem, starts, optimizer=minimize_problem, result_validator=result_is_valid, score=lambda result: objective_function(result.solution), method="SLSQP", tol=OPTIMIZER_TOL, options=OPTIMIZER_OPTIONS)
    run_rows = []
    for run_index, run in enumerate(multistart.runs, start=1):
        if run.result is None:
            budget_residual = np.nan
            iterations = -1
            message = run.error
        else:
            strategy = np.asarray(run.result.solution, dtype=float)
            budget_residual = abs(float(strategy @ populations - closure_budget))
            iterations = int(run.result.nit)
            message = str(run.result.message)
        run_rows.append({
            "run_index": run_index,
            "start_name": run.name,
            "success": run.valid,
            "objective": run.score,
            "iterations": iterations,
            "budget_residual": budget_residual,
            "message": message,
            "selected": run_index - 1 == multistart.best_run_index,
        })
    return np.asarray(multistart.best_result.solution, dtype=float), multistart.best_score, multistart.best_name, run_rows

# %% [markdown]
# ## 3. Optimize the 10 x 10 grid

# %%
strategy_names = ("first_opt", "second_opt")
fstate_names = ("first", "second")
strategy_shape = (len(strategy_names), len(R0_VALUES), len(CLOSURE_BUDGETS), n_provinces)
result_shape = strategy_shape[:-1]

closure_strategies = np.full(strategy_shape, np.nan)
first_final_states = np.full(strategy_shape, np.nan)
second_final_states = np.full(strategy_shape, np.nan)
objective_values = np.full(result_shape, np.nan)
selected_start_names = np.full(result_shape, "", dtype="<U32")
multistart_rows = []

for r0_index, (target_r0, k) in enumerate(zip(R0_VALUES, K_VALUES, strict=True)):
    model = build_model(k)
    epidemic_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    reopen_parameters = final_state_parameters_after_terminal(open_parameters)
    for budget_index, closure_budget in enumerate(CLOSURE_BUDGETS):
        for strategy_index, fstate in enumerate(fstate_names):
            best_strategy, best_objective, best_start_name, run_rows = run_closure_problem_from_multiple_starts(model, closure_budget, fstate)

            closure_strategies[strategy_index, r0_index, budget_index] = best_strategy
            objective_values[strategy_index, r0_index, budget_index] = best_objective
            selected_start_names[strategy_index, r0_index, budget_index] = best_start_name
            controlled_matrix = model.calc_param_from_residence_closure_strategy(best_strategy)["totmat"]
            controlled_parameters = open_parameters.updated(transmission_matrix=controlled_matrix)
            terminal_states = predict_final_state_sequence(epidemic_state, (controlled_parameters, reopen_parameters), **PREDICTION_KWARGS)
            first_final_states[strategy_index, r0_index, budget_index] = terminal_states[0]
            second_final_states[strategy_index, r0_index, budget_index] = terminal_states.final

            for row in run_rows:
                multistart_rows.append({
                    "R0": target_r0,
                    "k": k,
                    "closure_budget": closure_budget,
                    "objective_name": fstate,
                    **row,
                })

        print(
            f"R0={target_r0:.2f}, budget={closure_budget:.2f}: "
            f"first={objective_values[0, r0_index, budget_index]:.6f}, "
            f"second={objective_values[1, r0_index, budget_index]:.6f}"
        )

# %% [markdown]
# ## 4. Summarize and save results

# %%
first_R = np.einsum("srbg,g->srb", first_final_states, populations)
second_R = np.einsum("srbg,g->srb", second_final_states, populations)

summary_rows = []
province_frames = []

for r0_index, (target_r0, k) in enumerate(zip(R0_VALUES, K_VALUES, strict=True)):
    for budget_index, closure_budget in enumerate(CLOSURE_BUDGETS):
        summary_row = {"R0": target_r0, "k": k, "closure_budget": closure_budget}

        for strategy_index, strategy_name in enumerate(strategy_names):
            summary_row.update({
                f"{strategy_name}_objective": objective_values[strategy_index, r0_index, budget_index],
                f"{strategy_name}_selected_start": selected_start_names[strategy_index, r0_index, budget_index],
                f"{strategy_name}_first_S": 1.0 - first_R[strategy_index, r0_index, budget_index],
                f"{strategy_name}_first_I": 0.0,
                f"{strategy_name}_first_R": first_R[strategy_index, r0_index, budget_index],
                f"{strategy_name}_second_S": 1.0 - second_R[strategy_index, r0_index, budget_index],
                f"{strategy_name}_second_I": 0.0,
                f"{strategy_name}_second_R": second_R[strategy_index, r0_index, budget_index],
            })

            province_frame = data.cities[["city_index", "city_code", "city_name_zh", "city_name_model"]].copy()
            province_frame = province_frame.rename(columns={
                "city_index": "province_index",
                "city_code": "province_code",
                "city_name_zh": "province_name_zh",
                "city_name_model": "province_name_model",
            })
            province_frame.insert(0, "strategy", strategy_name)
            province_frame.insert(0, "closure_budget", closure_budget)
            province_frame.insert(0, "R0", target_r0)
            province_frame["population_fraction"] = populations
            province_frame["closure"] = closure_strategies[strategy_index, r0_index, budget_index]
            province_frame["first_R"] = first_final_states[strategy_index, r0_index, budget_index]
            province_frame["second_R"] = second_final_states[strategy_index, r0_index, budget_index]
            province_frames.append(province_frame)

        summary_rows.append(summary_row)

pair_summary = pd.DataFrame(summary_rows)
province_level_results = pd.concat(province_frames, ignore_index=True)
multistart_results = pd.DataFrame(multistart_rows)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
pair_summary.to_csv(OUTPUT_DIR / "pair_summary.csv", index=False, encoding="utf-8-sig")
province_level_results.to_csv(OUTPUT_DIR / "province_level_results.csv", index=False, encoding="utf-8-sig")
multistart_results.to_csv(OUTPUT_DIR / "multistart_results.csv", index=False, encoding="utf-8-sig")
np.savez_compressed(
    OUTPUT_DIR / "grid_arrays.npz",
    r0_values=R0_VALUES,
    closure_budgets=CLOSURE_BUDGETS,
    k_values=K_VALUES,
    closure_strategies=closure_strategies,
    first_final_states=first_final_states,
    second_final_states=second_final_states,
    objective_values=objective_values,
    selected_start_names=selected_start_names,
)

display(pair_summary)
display(multistart_results.groupby(["objective_name", "start_name"])["selected"].agg(["sum", "count"]))

# %% [markdown]
# ## 5. Heatmaps

# %%
fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True)
heatmap_values = (first_R, second_R)
heatmap_titles = ("First final R", "Second final R")

for strategy_index, strategy_name in enumerate(strategy_names):
    for state_index, (values, title) in enumerate(zip(heatmap_values, heatmap_titles, strict=True)):
        ax = axes[strategy_index, state_index]
        image = ax.imshow(values[strategy_index], origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.0)
        ax.set_title(f"{strategy_name}: {title}")
        ax.set_xlabel("Closure budget")
        ax.set_ylabel("R0")
        ax.set_xticks(range(len(CLOSURE_BUDGETS)), [f"{value:.1f}" for value in CLOSURE_BUDGETS])
        ax.set_yticks(range(len(R0_VALUES)), [f"{value:.2f}" for value in R0_VALUES])
        fig.colorbar(image, ax=ax)

fig.savefig(OUTPUT_DIR / "closure_r0_heatmaps.png", dpi=200, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 6. First and second final states by closure budget

# %%
line_plot_specs = (
    (first_R, "First final R", "first_final_by_closure.png"),
    (second_R, "Second final R", "second_final_by_closure.png"),
)

for values, figure_title, output_name in line_plot_specs:
    fig, axes = plt.subplots(2, 5, figsize=(18, 7), sharex=True, sharey=True, constrained_layout=True)
    for ax, r0_index in zip(axes.flat, range(len(R0_VALUES)), strict=True):
        ax.plot(CLOSURE_BUDGETS, values[0, r0_index], marker="o", markersize=3, label="first_opt")
        ax.plot(CLOSURE_BUDGETS, values[1, r0_index], marker="o", markersize=3, label="second_opt")
        ax.set_title(f"R0 = {R0_VALUES[r0_index]:.2f}")
        ax.set_xlim(CLOSURE_BUDGETS[0], CLOSURE_BUDGETS[-1])
        ax.set_ylim(0.0, 1.0)
        ax.grid(alpha=0.25)

    axes.flat[0].legend()
    fig.suptitle(f"{figure_title}: first_opt vs second_opt")
    fig.supxlabel("Closure budget")
    fig.supylabel(figure_title)
    fig.savefig(OUTPUT_DIR / output_name, dpi=200, bbox_inches="tight")
    plt.show()

# %% [markdown]
# ## 7. Population-weighted strategy correlations

# %%
def weighted_pearson_correlation(x: np.ndarray, y: np.ndarray, weights: np.ndarray) -> float:
    """Return population-weighted Pearson correlation across provinces."""
    normalized_weights = weights / weights.sum()
    x_centered = x - x @ normalized_weights
    y_centered = y - y @ normalized_weights
    x_variance = np.sum(normalized_weights * x_centered**2)
    y_variance = np.sum(normalized_weights * y_centered**2)
    if x_variance <= 1e-20 or y_variance <= 1e-20:
        return np.nan
    covariance = np.sum(normalized_weights * x_centered * y_centered)
    return float(covariance / np.sqrt(x_variance * y_variance))


effective_presence = np.asarray(data.residence @ populations).ravel()
first_presence_correlation = np.full((len(R0_VALUES), len(CLOSURE_BUDGETS)), np.nan)
second_presence_correlation = np.full_like(first_presence_correlation, np.nan)
first_second_correlation = np.full_like(first_presence_correlation, np.nan)

for r0_index in range(len(R0_VALUES)):
    for budget_index in range(len(CLOSURE_BUDGETS)):
        first_strategy = closure_strategies[0, r0_index, budget_index]
        second_strategy = closure_strategies[1, r0_index, budget_index]
        first_presence_correlation[r0_index, budget_index] = weighted_pearson_correlation(first_strategy, effective_presence, populations)
        second_presence_correlation[r0_index, budget_index] = weighted_pearson_correlation(second_strategy, effective_presence, populations)
        first_second_correlation[r0_index, budget_index] = weighted_pearson_correlation(first_strategy, second_strategy, populations)

fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharex=True, sharey=True, constrained_layout=True)
correlation_values = (first_presence_correlation, second_presence_correlation, first_second_correlation)
correlation_titles = ("first_opt vs R @ p", "second_opt vs R @ p", "first_opt vs second_opt")
correlation_cmap = plt.colormaps["coolwarm"].copy()
correlation_cmap.set_bad("lightgray")

for ax, values, title in zip(axes, correlation_values, correlation_titles, strict=True):
    image = ax.imshow(values, origin="lower", aspect="auto", cmap=correlation_cmap, vmin=-1.0, vmax=1.0)
    ax.set_title(title)
    ax.set_xlabel("Closure budget")
    ax.set_xticks(range(len(CLOSURE_BUDGETS)), [f"{value:.1f}" for value in CLOSURE_BUDGETS])
    ax.set_yticks(range(len(R0_VALUES)), [f"{value:.2f}" for value in R0_VALUES])

axes[0].set_ylabel("R0")
fig.colorbar(image, ax=axes, label="Population-weighted Pearson correlation")
fig.savefig(OUTPUT_DIR / "strategy_correlations.png", dpi=200, bbox_inches="tight")
plt.show()

# %%
fig, ax = plt.subplots(figsize=(12, 4), constrained_layout=True)
ax.bar(province_indices, effective_presence, width=0.8)
ax.set_title("Effective present population: R @ p")
ax.set_xlabel("Province")
ax.set_ylabel("Population fraction")
ax.set_xticks(province_indices, data.city_names_zh, rotation=90, fontsize=7)
fig.savefig(OUTPUT_DIR / "effective_presence_by_province.png", dpi=200, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 8. First versus second final state under second-opt
#
# This cell reads the saved pair-level results, so it can be rerun without
# repeating any optimization.

# %%
saved_pair_summary = pd.read_csv(OUTPUT_DIR / "pair_summary.csv")
required_columns = {"R0", "closure_budget", "second_opt_first_R", "second_opt_second_R"}
missing_columns = required_columns - set(saved_pair_summary.columns)
if missing_columns:
    raise ValueError(f"pair_summary.csv is missing columns: {sorted(missing_columns)}")
if saved_pair_summary.duplicated(["R0", "closure_budget"]).any():
    raise ValueError("pair_summary.csv contains duplicate R0 and closure-budget pairs")

saved_r0_values = np.sort(saved_pair_summary["R0"].unique())
n_columns = 4
n_rows = int(np.ceil(len(saved_r0_values) / n_columns))
fig, axes = plt.subplots(n_rows, n_columns, figsize=(16, 3.2 * n_rows), sharex=True, sharey=True, constrained_layout=True, squeeze=False)

for ax, target_r0 in zip(axes.flat, saved_r0_values):
    panel = saved_pair_summary.loc[np.isclose(saved_pair_summary["R0"], target_r0)].sort_values("closure_budget")
    ax.plot(panel["closure_budget"], panel["second_opt_first_R"], marker="o", markersize=3, label="First final R")
    ax.plot(panel["closure_budget"], panel["second_opt_second_R"], marker="s", markersize=3, label="Second final R")
    ax.set_title(f"R0 = {target_r0:.2f}")
    ax.set_xlim(panel["closure_budget"].min(), panel["closure_budget"].max())
    ax.set_ylim(0.0, 1.0)
    ax.grid(alpha=0.25)

for ax in axes.flat[len(saved_r0_values):]:
    ax.set_visible(False)

axes.flat[0].legend()
fig.suptitle("Second-opt: first final R vs second final R")
fig.supxlabel("Closure budget")
fig.supylabel("Population-weighted final R")
fig.savefig(OUTPUT_DIR / "second_opt_first_vs_second_final.png", dpi=200, bbox_inches="tight")
plt.show()
