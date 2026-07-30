"""Tests for external optimization workflows assembled from model parameters."""

from __future__ import annotations

import numpy as np

from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, FinalStateParameters, epidemic_state_after_terminal, epidemic_state_from_model, final_state_parameters_after_terminal, final_state_parameters_from_model, final_state_value, final_state_value_and_gradient, predict_final_state, predict_final_state_sequence
from src.models import nm_sir_residence_closure
from src.prevaccination import build_rt_target_prevaccination_problem, reproduction_number_after_prevaccination, total_prevaccination
from src.optimizers import OptimizationConstraint, OptimizationProblem, minimize_problem
from ._survival import make_weibull_survival


PREDICTION_KWARGS = {"ctol": 1e-8, "max_iter": 50000}
SOLVER_OPTIONS = {"maxiter": 300, "ftol": 1e-10}


def make_optimization_model() -> nm_sir_residence_closure:
    """Return a residence-closure model with nontrivial outbreaks."""
    survival = make_weibull_survival()
    return nm_sir_residence_closure(i0=np.array([0.002, 0.002]), residence=np.array([[0.8, 0.2], [0.1, 0.9]]), population_counts=np.array([60.0, 40.0]), effective_density=np.array([1.0, 1.5]), city_names=("City A (Province X)", "City B (Province X)"), k=2.0, srv_inf=survival, srv_rem=survival, chunk_size=500)


def closure_budget_constraint(weights: np.ndarray, budget: float) -> OptimizationConstraint:
    """Return a solver-independent weighted closure-budget constraint."""
    weights = np.asarray(weights, dtype=float).reshape(-1)
    return OptimizationConstraint(kind="ineq", function=lambda closure: float(budget - np.asarray(closure, dtype=float) @ weights), gradient=lambda _closure: -weights.copy())


def grid_closure_candidates(weights: np.ndarray, budget: float, *, step: float = 0.05, upper: np.ndarray | None = None):
    """Yield deterministic feasible closure candidates for independent comparison."""
    values = np.arange(0.0, 1.0 + step / 2.0, step)
    for first in values:
        for second in values:
            closure = np.array([first, second], dtype=float)
            if upper is not None and np.any(closure > upper + 1e-12):
                continue
            if float(closure @ weights) <= budget + 1e-12:
                yield closure


def grid_minimum(objective, weights: np.ndarray, budget: float, *, step: float = 0.05, upper: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Return the best grid candidate under the same closure constraints."""
    best_value = np.inf
    best_closure = None
    for closure in grid_closure_candidates(weights, budget, step=step, upper=upper):
        value = float(objective(closure))
        if value < best_value:
            best_value = value
            best_closure = closure.copy()
    if best_closure is None:
        raise AssertionError("grid search produced no feasible closure candidates")
    return best_value, best_closure


def residence_closure_matrix(model: nm_sir_residence_closure, closure):
    """Return the transmission matrix implied by residence closure."""
    return model.calc_param_from_residence_closure_strategy(closure)["totmat"]


def residence_closure_parameters(model: nm_sir_residence_closure, open_parameters: FinalStateParameters, closure) -> FinalStateParameters:
    """Return complete phase parameters after residence closure."""
    return open_parameters.updated(transmission_matrix=residence_closure_matrix(model, closure))


def first_objective_and_gradient(model: nm_sir_residence_closure, state: EpidemicState, open_parameters: FinalStateParameters, weights: np.ndarray):
    """Build external first-final objective and gradient callbacks."""
    objective = lambda closure: final_state_value(predict_final_state(state, residence_closure_parameters(model, open_parameters, closure), **PREDICTION_KWARGS), weights)
    gradient = lambda closure: final_state_value_and_gradient(closure, lambda closure_t: final_state_value(predict_final_state(state, residence_closure_parameters(model, open_parameters, closure_t), **PREDICTION_KWARGS), weights))
    return objective, gradient


def reopened_objective_and_gradient(model: nm_sir_residence_closure, state: EpidemicState, open_parameters: FinalStateParameters, weights: np.ndarray, *, preceding_parameters: tuple[FinalStateParameters, ...] = ()):
    """Build callbacks for prior phases, one controlled phase, then reopening."""
    def value(closure):
        controlled_parameters = residence_closure_parameters(model, open_parameters, closure)
        if preceding_parameters:
            controlled_parameters = final_state_parameters_after_terminal(controlled_parameters)
        phases = (*preceding_parameters, controlled_parameters, final_state_parameters_after_terminal(open_parameters))
        return final_state_value(predict_final_state_sequence(state, phases, **PREDICTION_KWARGS).final, weights)

    objective = value
    gradient = lambda closure: final_state_value_and_gradient(closure, value)
    return objective, gradient


def solve_first_outbreak_closure(model: nm_sir_residence_closure, state: EpidemicState, open_parameters: FinalStateParameters, weights: np.ndarray, budget: float):
    """Optimize closure externally for the first final state."""
    objective, gradient = first_objective_and_gradient(model, state, open_parameters, weights)
    problem = OptimizationProblem(initial=np.array([0.45, 0.45]), objective=objective, gradient=gradient, bounds=[(0.0, 1.0), (0.0, 1.0)], constraints=(closure_budget_constraint(weights, budget),))
    return minimize_problem(problem, method="SLSQP", options=SOLVER_OPTIONS)


def test_second_outbreak_closure_optimizer_is_best_under_budget_grid():
    """The external second-outbreak optimizer should beat feasible grid controls."""
    model = make_optimization_model()
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    weights = model.get_attr("populations")
    budget = 0.5
    objective, gradient = reopened_objective_and_gradient(model, state, open_parameters, weights)

    problem = OptimizationProblem(initial=np.array([0.45, 0.45]), objective=objective, gradient=gradient, bounds=[(0.0, 1.0), (0.0, 1.0)], constraints=(closure_budget_constraint(weights, budget),))
    result = minimize_problem(problem, method="SLSQP", options=SOLVER_OPTIONS)
    grid_value, _ = grid_minimum(objective, weights, budget)
    no_closure_value = objective(np.zeros(2))

    assert result.success
    assert result.solution @ weights <= budget + 1e-8
    assert result.fun <= grid_value + 1e-8
    assert result.fun < no_closure_value


def test_first_outbreak_closure_then_minimum_prevac_blocks_reopened_growth():
    """First minimize closure outbreak, then minimize vaccine needed for Rt <= 1."""
    model = make_optimization_model()
    state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model)
    weights = model.get_attr("populations")
    budget = 0.5
    first_objective, _ = first_objective_and_gradient(model, state, open_parameters, weights)

    first_result = solve_first_outbreak_closure(model, state, open_parameters, weights, budget)
    first_grid_value, _ = grid_minimum(first_objective, weights, budget)
    first_parameters = residence_closure_parameters(model, open_parameters, first_result.solution)
    first_terminal = predict_final_state(state, first_parameters, **PREDICTION_KWARGS)
    susceptible_after_first = np.asarray(epidemic_state_after_terminal(state, first_terminal).susceptible)
    efficacy = np.array([0.9, 0.9])
    reopened_matrix = open_parameters.transmission_matrix
    effective_infectiousness = open_parameters.effective_infectiousness

    rt_before_prevaccination = effective_reproduction_number(susceptible_after_first, reopened_matrix, effective_infectiousness)
    prevaccination_problem = build_rt_target_prevaccination_problem(efficacy, susceptible=susceptible_after_first, transmission_matrix=reopened_matrix, effective_infectiousness=effective_infectiousness, populations=weights, rt_target=1.0)
    prevaccination_result = minimize_problem(prevaccination_problem, method="SLSQP", tol=1e-10, options=SOLVER_OPTIONS)
    prevaccination_solution = prevaccination_result.solution

    def vaccine_rt(prevaccination):
        try:
            return reproduction_number_after_prevaccination(prevaccination, efficacy, susceptible=susceptible_after_first, transmission_matrix=reopened_matrix, effective_infectiousness=effective_infectiousness)
        except ValueError:
            return np.inf

    prevaccination_rt = vaccine_rt(prevaccination_solution)
    total_coverage = total_prevaccination(prevaccination_solution, weights)
    feasible_grid_totals = []
    for prevaccination in grid_closure_candidates(np.zeros(2), 0.0, step=0.01):
        if vaccine_rt(prevaccination) <= 1.0 + 1e-9:
            feasible_grid_totals.append(float(prevaccination @ weights))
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
    weights = model.get_attr("populations")
    budget = 0.5
    first_objective, _ = first_objective_and_gradient(model, state, open_parameters, weights)

    first_result = solve_first_outbreak_closure(model, state, open_parameters, weights, budget)
    first_grid_value, _ = grid_minimum(first_objective, weights, budget)
    first_parameters = residence_closure_parameters(model, open_parameters, first_result.solution)
    first_terminal = predict_final_state(state, first_parameters, **PREDICTION_KWARGS)
    relaxed_budget = float(first_result.solution @ weights) * 0.6
    objective, gradient = reopened_objective_and_gradient(model, state, open_parameters, weights, preceding_parameters=(first_parameters,))

    relaxed_problem = OptimizationProblem(initial=np.array([0.3, 0.3]), objective=objective, gradient=gradient, bounds=[(0.0, float(first_result.solution[0])), (0.0, float(first_result.solution[1]))], constraints=(closure_budget_constraint(weights, relaxed_budget),))
    relaxed_result = minimize_problem(relaxed_problem, method="SLSQP", options=SOLVER_OPTIONS)
    grid_value, _ = grid_minimum(objective, weights, relaxed_budget, upper=first_result.solution)
    relaxed_parameters = final_state_parameters_after_terminal(residence_closure_parameters(model, open_parameters, relaxed_result.solution))
    three_phase_sequence = predict_final_state_sequence(state, (first_parameters, relaxed_parameters, final_state_parameters_after_terminal(open_parameters)), **PREDICTION_KWARGS)
    relaxed_terminal = three_phase_sequence[1]
    reopened_terminal = three_phase_sequence.final

    assert first_result.success
    assert first_result.fun <= first_grid_value + 1e-8
    assert len(three_phase_sequence) == 3
    assert relaxed_result.success
    assert relaxed_result.solution @ weights <= relaxed_budget + 1e-8
    assert np.all(relaxed_result.solution <= first_result.solution + 1e-8)
    assert relaxed_terminal @ weights > first_terminal @ weights + 0.1
    assert reopened_terminal @ weights >= relaxed_terminal @ weights - 1e-8
    assert np.isclose(relaxed_result.fun, reopened_terminal @ weights)
    assert relaxed_result.fun <= grid_value + 1e-8
