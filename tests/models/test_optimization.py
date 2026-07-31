"""Tests for external optimization workflows assembled from retained NPI models."""

from __future__ import annotations

from itertools import product

import numpy as np

from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, FinalStateParameters, epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient, predict_final_state, predict_final_state_sequence
from src.models import nm_sir_age_region_closure
from src.prevaccination import build_rt_target_prevaccination_problem, reproduction_number_after_prevaccination, total_prevaccination
from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_problem
from ._survival import make_weibull_survival


PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
SOLVER_OPTIONS = {"maxiter": 300, "ftol": 1e-10}
SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])
SETTING_COST_WEIGHTS = np.full(4, 0.25)


def make_optimization_model() -> nm_sir_age_region_closure:
    """Return an age-setting closure model with nontrivial outbreaks."""
    survival = make_weibull_survival()
    return nm_sir_age_region_closure(i0=np.array([0.002, 0.002]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.4, srv_inf=survival, srv_rem=survival, chunk_size=500)


def closure_budget_constraint(cost_weights: np.ndarray, budget: float) -> OptimizationConstraint:
    """Return a solver-independent weighted setting-closure budget constraint."""
    cost_weights = np.asarray(cost_weights, dtype=float).reshape(-1)
    return OptimizationConstraint(kind="ineq", function=lambda closure: float(budget - np.asarray(closure, dtype=float) @ cost_weights), gradient=lambda _closure: -cost_weights.copy())


def grid_closure_candidates(cost_weights: np.ndarray, budget: float, *, step: float = 0.25, upper: np.ndarray | None = None):
    """Yield deterministic feasible controls under the same weighted budget."""
    cost_weights = np.asarray(cost_weights, dtype=float).reshape(-1)
    values = np.arange(0.0, 1.0 + step / 2.0, step)
    for coordinates in product(values, repeat=cost_weights.size):
        closure = np.asarray(coordinates, dtype=float)
        if upper is not None and np.any(closure > upper + 1e-12):
            continue
        if float(closure @ cost_weights) <= budget + 1e-12:
            yield closure


def grid_minimum(objective, cost_weights: np.ndarray, budget: float, *, step: float = 0.25, upper: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Return the best grid candidate under the same closure constraints."""
    best_value = np.inf
    best_closure = None
    for closure in grid_closure_candidates(cost_weights, budget, step=step, upper=upper):
        value = float(objective(closure))
        if value < best_value:
            best_value = value
            best_closure = closure.copy()
    if best_closure is None:
        raise AssertionError("grid search produced no feasible closure candidates")
    return best_value, best_closure


def age_region_closure_matrix(model: nm_sir_age_region_closure, closure):
    """Return the transmission matrix implied by setting-specific closure."""
    return model.calc_param_from_age_region_closure_strategy(closure)["totmat"]


def age_region_closure_parameters(model: nm_sir_age_region_closure, open_parameters: FinalStateParameters, closure) -> FinalStateParameters:
    """Return complete phase parameters after setting-specific closure."""
    return open_parameters.updated(transmission_matrix=age_region_closure_matrix(model, closure))


def first_objective_and_gradient(model: nm_sir_age_region_closure, state: EpidemicState, open_parameters: FinalStateParameters, population_weights: np.ndarray):
    """Build external first-final objective and gradient callbacks."""
    objective = lambda closure: final_state_value(predict_final_state(state, age_region_closure_parameters(model, open_parameters, closure), **PREDICTION_KWARGS), population_weights)
    gradient = lambda closure: final_state_value_and_gradient(closure, lambda closure_t: final_state_value(predict_final_state(state, age_region_closure_parameters(model, open_parameters, closure_t), **PREDICTION_KWARGS), population_weights))
    return objective, gradient


def reopened_objective_and_gradient(model: nm_sir_age_region_closure, state: EpidemicState, open_parameters: FinalStateParameters, population_weights: np.ndarray, *, preceding_parameters: tuple[FinalStateParameters, ...] = ()):
    """Build callbacks for prior phases, one controlled phase, then reopening."""
    def value(closure):
        controlled_parameters = age_region_closure_parameters(model, open_parameters, closure)
        if preceding_parameters:
            controlled_parameters = final_state_parameters_after_terminal(controlled_parameters)
        phases = (*preceding_parameters, controlled_parameters, final_state_parameters_after_terminal(open_parameters))
        return final_state_value(predict_final_state_sequence(state, phases, **PREDICTION_KWARGS).final, population_weights)

    objective = value
    gradient = lambda closure: final_state_value_and_gradient(closure, value)
    return objective, gradient


def solve_first_outbreak_closure(model: nm_sir_age_region_closure, state: EpidemicState, open_parameters: FinalStateParameters, population_weights: np.ndarray, budget: float):
    """Optimize age-setting closure externally for the first final state."""
    objective, gradient = first_objective_and_gradient(model, state, open_parameters, population_weights)
    problem = OptimizationProblem(initial=np.full(4, 0.45), objective=objective, gradient=gradient, bounds=[(0.0, 1.0)] * 4, constraints=(closure_budget_constraint(SETTING_COST_WEIGHTS, budget),))
    return minimize_problem(problem, method="SLSQP", options=SOLVER_OPTIONS)


def test_second_outbreak_closure_optimizer_is_best_under_budget_grid():
    """The external second-outbreak optimizer should beat feasible grid controls."""
    model = make_optimization_model()
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    population_weights = model.get_attr("populations")
    budget = 0.5
    objective, gradient = reopened_objective_and_gradient(model, state, open_parameters, population_weights)

    problem = OptimizationProblem(initial=np.full(4, 0.45), objective=objective, gradient=gradient, bounds=[(0.0, 1.0)] * 4, constraints=(closure_budget_constraint(SETTING_COST_WEIGHTS, budget),))
    result = minimize_problem(problem, method="SLSQP", options=SOLVER_OPTIONS)
    grid_value, _ = grid_minimum(objective, SETTING_COST_WEIGHTS, budget)
    no_closure_value = objective(np.zeros(4))

    assert result.success
    assert result.solution @ SETTING_COST_WEIGHTS <= budget + 1e-8
    assert result.fun <= grid_value + 1e-8
    assert result.fun < no_closure_value


def test_first_outbreak_closure_then_minimum_prevac_blocks_reopened_growth():
    """First minimize closure outbreak, then minimize vaccine needed for Rt <= 1."""
    model = make_optimization_model()
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    population_weights = model.get_attr("populations")
    budget = 0.5
    first_objective, _ = first_objective_and_gradient(model, state, open_parameters, population_weights)

    first_result = solve_first_outbreak_closure(model, state, open_parameters, population_weights, budget)
    first_grid_value, _ = grid_minimum(first_objective, SETTING_COST_WEIGHTS, budget)
    first_parameters = age_region_closure_parameters(model, open_parameters, first_result.solution)
    first_terminal = predict_final_state(state, first_parameters, **PREDICTION_KWARGS)
    susceptible_after_first = np.asarray(epidemic_state_after_terminal(state, first_terminal).susceptible)
    efficacy = np.array([0.9, 0.9])
    reopened_matrix = open_parameters.transmission_matrix
    effective_infectiousness = open_parameters.effective_infectiousness

    rt_before_prevaccination = effective_reproduction_number(susceptible_after_first, reopened_matrix, effective_infectiousness)
    prevaccination_problem = build_rt_target_prevaccination_problem(efficacy, susceptible=susceptible_after_first, transmission_matrix=reopened_matrix, effective_infectiousness=effective_infectiousness, populations=population_weights, rt_target=1.0)
    prevaccination_result = minimize_problem(prevaccination_problem, method="SLSQP", tol=1e-10, options=SOLVER_OPTIONS)
    prevaccination_solution = prevaccination_result.solution

    def vaccine_rt(prevaccination):
        try:
            return reproduction_number_after_prevaccination(prevaccination, efficacy, susceptible=susceptible_after_first, transmission_matrix=reopened_matrix, effective_infectiousness=effective_infectiousness)
        except ValueError:
            return np.inf

    prevaccination_rt = vaccine_rt(prevaccination_solution)
    total_coverage = total_prevaccination(prevaccination_solution, population_weights)
    feasible_grid_totals = []
    for prevaccination in grid_closure_candidates(np.zeros(2), 0.0, step=0.01):
        if vaccine_rt(prevaccination) <= 1.0 + 1e-9:
            feasible_grid_totals.append(float(prevaccination @ population_weights))
    grid_total = min(feasible_grid_totals)

    assert first_result.success
    assert first_result.fun <= first_grid_value + 1e-8
    assert rt_before_prevaccination > 1.0
    assert prevaccination_result.success
    assert prevaccination_rt <= 1.0 + 1e-6
    assert np.all(prevaccination_solution * efficacy <= susceptible_after_first + 1e-10)
    assert total_coverage <= grid_total + 1e-8


def test_three_phase_closure_then_relaxed_closure_then_reopening_is_best_under_grid():
    """Optimize the middle control in a closure, relaxed-closure, reopen sequence."""
    model = make_optimization_model()
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    population_weights = model.get_attr("populations")
    budget = 0.5
    first_objective, _ = first_objective_and_gradient(model, state, open_parameters, population_weights)

    first_result = solve_first_outbreak_closure(model, state, open_parameters, population_weights, budget)
    first_grid_value, _ = grid_minimum(first_objective, SETTING_COST_WEIGHTS, budget)
    first_parameters = age_region_closure_parameters(model, open_parameters, first_result.solution)
    first_terminal = predict_final_state(state, first_parameters, **PREDICTION_KWARGS)
    relaxed_budget = float(first_result.solution @ SETTING_COST_WEIGHTS) * 0.6
    objective, gradient = reopened_objective_and_gradient(model, state, open_parameters, population_weights, preceding_parameters=(first_parameters,))

    relaxed_problem = OptimizationProblem(initial=np.minimum(np.full(4, 0.3), first_result.solution), objective=objective, gradient=gradient, bounds=[(0.0, float(value)) for value in first_result.solution], constraints=(closure_budget_constraint(SETTING_COST_WEIGHTS, relaxed_budget),))
    relaxed_result = minimize_problem(relaxed_problem, method="SLSQP", options=SOLVER_OPTIONS)
    grid_value, _ = grid_minimum(objective, SETTING_COST_WEIGHTS, relaxed_budget, upper=first_result.solution)
    relaxed_parameters = final_state_parameters_after_terminal(age_region_closure_parameters(model, open_parameters, relaxed_result.solution))
    three_phase_sequence = predict_final_state_sequence(state, (first_parameters, relaxed_parameters, final_state_parameters_after_terminal(open_parameters)), **PREDICTION_KWARGS)
    relaxed_terminal = three_phase_sequence[1]
    reopened_terminal = three_phase_sequence.final

    assert first_result.success
    assert first_result.fun <= first_grid_value + 1e-8
    assert len(three_phase_sequence) == 3
    assert relaxed_result.success
    assert relaxed_result.solution @ SETTING_COST_WEIGHTS <= relaxed_budget + 1e-8
    assert np.all(relaxed_result.solution <= first_result.solution + 1e-8)
    assert relaxed_terminal @ population_weights > first_terminal @ population_weights + 0.1
    assert reopened_terminal @ population_weights >= relaxed_terminal @ population_weights - 1e-8
    assert np.isclose(relaxed_result.fun, reopened_terminal @ population_weights)
    assert relaxed_result.fun <= grid_value + 1e-8
