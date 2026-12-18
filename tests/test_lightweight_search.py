"""Generic repeated-search contracts, independent of epidemic models."""

from importlib import import_module
from importlib.util import find_spec
from itertools import combinations, permutations, product
from types import SimpleNamespace

import numpy as np
import pytest

from src.optimizers import OptimizationConstraint, OptimizationProblem


@pytest.fixture
def lightweight():
    return import_module("src.optimizers.search")


def test_public_exports_share_the_generic_backend(lightweight):
    import src.optimizers as optimizers

    for name in ("OptimizationConstraint", "OptimizationProblem", "RepeatedSearchResult", "deterministic_cell_seed", "minimize_de_restarts", "minimize_slsqp_multistart"):
        assert getattr(optimizers, name) is getattr(lightweight, name)
    assert set(optimizers.__all__) == {
        "OptimizationConstraint", "OptimizationProblem", "RepeatedSearchResult",
        "closure_resource_weights", "deterministic_cell_seed", "fixed_total_screening_starts",
        "fixed_total_starts", "minimize_de_restarts", "minimize_slsqp_multistart",
        "screening_resource_weights",
    }


def test_legacy_optimizer_modules_and_public_symbols_are_absent():
    import src.optimizers as optimizers

    legacy_names = {
        "BestValidatedResult", "CandidateAudit", "CandidateProposal", "GlobalSearchContext", "IRpropPlusResult", "MethodAudit", "MethodProposal",
        "MultiStartResult", "OptimizationRun", "Optimizer", "OptimizerResult", "SearchDomain", "SearchMethod", "level_set_candidates",
        "audit_candidate", "minimize_best_validated", "minimize_irprop_plus", "minimize_multistart", "minimize_problem",
        "scipy_differential_evolution_method", "scipy_direct_method", "scipy_local_method",
        "scipy_shgo_method", "search_domain_from_resource_chart",
    }
    assert legacy_names.isdisjoint(optimizers.__all__)
    assert all(not hasattr(optimizers, name) for name in legacy_names)
    assert find_spec("src.optimizers.global_search") is None
    assert find_spec("src.optimizers.irprop_plus") is None
    assert find_spec("src.optimizers.multistart") is None
    assert find_spec("src.optimizers._bounds") is None
    assert find_spec("src.optimizers.candidate_validation") is None
    assert find_spec("src.optimizers.scipy_backend") is None
    assert find_spec("src.optimizers.lightweight") is None
    assert find_spec("src.optimizers.resource_domain") is None
    assert find_spec("src.optimizers.seeding") is None
    assert find_spec("src.optimizers.specification") is None


def test_deterministic_cell_seed_is_stable_and_cell_local(lightweight):
    key = {"r0": np.float64(2.1), "closure": np.array([0.2, 0.3, 0.4])}
    first = lightweight.deterministic_cell_seed(key, "de", base_seed=7)

    assert first == lightweight.deterministic_cell_seed({"closure": [0.2, 0.3, 0.4], "r0": 2.1}, "de", base_seed=np.int64(7))
    assert first != lightweight.deterministic_cell_seed(key, "local", base_seed=7)
    assert 0 <= first <= 2**32 - 1


def test_generic_de_search_supports_nonunit_bounds_and_four_dimensions(lightweight):
    target = np.array([-1.5, 12.0, 4.0, -7.0])
    problem = OptimizationProblem(initial=[-1.0, 11.0, 3.0, -8.0], objective=lambda value: float(np.sum((value - target) ** 2)), bounds=[(-3.0, -1.0), (10.0, 15.0), (2.0, 8.0), (-10.0, -5.0)])
    result = lightweight.minimize_de_restarts(problem, seeds=[11, 22], de_options={"maxiter": 3, "popsize": 4}, local_options={"ftol": 1e-12})
    assert result.search_agreement
    np.testing.assert_allclose(result.solution, target, atol=1e-5)
    assert result.fun < 1e-10 and result.elapsed_seconds >= 0
    assert len(result.run_best_scores) == 2


def test_generic_multistart_supports_equality_and_inequality_constraints(lightweight):
    target = np.array([-1.0, 3.0])
    equality = OptimizationConstraint("eq", lambda value: float(value.sum() - 2.0), lambda _value: np.ones(2))
    inequality = OptimizationConstraint("ineq", lambda value: float(value[1] - 1.5), lambda _value: np.array([0.0, 1.0]))
    problem = OptimizationProblem(initial=[0.0, 2.0], objective=lambda value: float(np.sum((value - target) ** 2)), bounds=[(-3.0, 3.0), (0.0, 5.0)], constraints=(equality, inequality))
    result = lightweight.minimize_slsqp_multistart(problem, [[0.0, 2.0], [-2.0, 4.0]], local_options={"ftol": 1e-12})
    assert result.search_agreement
    np.testing.assert_allclose(result.solution, target, atol=1e-5)
    assert abs(equality.function(result.solution)) < 1e-8 and inequality.function(result.solution) >= 0


def test_de_runs_each_distinct_seed_once_and_refines_without_builtin_polish(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[-1.0, 12.0], objective=lambda value: float((value[0] + 1.0) ** 2 + (value[1] - 12.0) ** 2), bounds=[(-2.0, 4.0), (10.0, 20.0)])
    de_calls, local_calls = [], []

    def de(objective, bounds, **options):
        np.testing.assert_array_equal(bounds, problem.bounds)
        de_calls.append(options)
        assert options["polish"] is False and options["workers"] == 1
        return SimpleNamespace(x=np.array([-1.0, 12.0]), success=False, fun=-100.0)

    def local(candidate_problem, initial, **options):
        local_calls.append((candidate_problem, np.asarray(initial), options))
        return SimpleNamespace(x=np.asarray(initial).copy(), success=False)

    monkeypatch.setattr(lightweight, "differential_evolution", de)
    monkeypatch.setattr(lightweight, "_run_slsqp", local)
    result = lightweight.minimize_de_restarts(problem, seeds=[7, 8, 9])
    assert [options["seed"] for options in de_calls] == [7, 8, 9]
    assert len(local_calls) == 3
    assert all(options["options"] == {"maxiter": 150, "ftol": 1e-11, "eps": 1e-7} for _problem, _initial, options in local_calls)
    assert result.search_agreement and result.fun == 0.0
    assert result.run_best_scores == (0.0, 0.0, 0.0)
    assert result.errors == ("SLSQP did not converge",) * 3


@pytest.mark.parametrize("seeds", [[], [1, 1], [True, 2], [1.5, 2], [-1, 2]])
def test_de_rejects_invalid_or_repeated_seeds_before_solving(lightweight, monkeypatch, seeds):
    problem = OptimizationProblem(initial=[0.0], objective=lambda value: float(value[0] ** 2), bounds=[(-1.0, 1.0)])
    monkeypatch.setattr(lightweight, "differential_evolution", lambda *_args, **_kwargs: pytest.fail("invalid seeds must fail before search"))
    with pytest.raises((TypeError, ValueError)):
        lightweight.minimize_de_restarts(problem, seeds=seeds)


@pytest.mark.parametrize("bounds", [None, [(-np.inf, 1.0)], [(0.0, np.inf)]])
def test_de_requires_a_finite_box(lightweight, bounds):
    problem = OptimizationProblem(initial=[0.0], objective=lambda value: float(value[0] ** 2), bounds=bounds)
    with pytest.raises(ValueError):
        lightweight.minimize_de_restarts(problem, seeds=[1, 2])


def test_de_rejects_constraints_instead_of_silently_ignoring_them(lightweight):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)], constraints=(OptimizationConstraint("eq", lambda value: float(value[0] - 0.5)),))
    with pytest.raises(ValueError):
        lightweight.minimize_de_restarts(problem, seeds=[1, 2])


@pytest.mark.parametrize("options", [{"workers": 2}, {"polish": True}, {"seed": 42}, {"maxiter": -1}, {"popsize": 0}, {"tol": float("nan")}, {"atol": -1.0}])
def test_invalid_de_options_do_not_become_failed_repeat_results(lightweight, options):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    with pytest.raises((TypeError, ValueError)):
        lightweight.minimize_de_restarts(problem, seeds=[1, 2], de_options=options)


@pytest.mark.parametrize("options", [{"method": "BFGS"}, {"disp": False}, {"finite_diff_rel_step": 1e-6}, {"maxiter": -1}, {"ftol": -1.0}, {"eps": float("nan")}])
def test_invalid_local_options_fail_before_search(lightweight, options):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    with pytest.raises((TypeError, ValueError)):
        lightweight.minimize_slsqp_multistart(problem, [[0.5]], local_options=options)


@pytest.mark.parametrize("failed_repeats", [1, 2, 3])
def test_de_exception_isolated_per_repeat_and_all_failed_is_explicit(lightweight, monkeypatch, failed_repeats):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0] ** 2), bounds=[(0.0, 1.0)])
    calls = []

    def de(_objective, _bounds, **options):
        calls.append(options["seed"])
        if len(calls) <= failed_repeats:
            raise RuntimeError("deliberate bounded test failure")
        return SimpleNamespace(x=np.array([0.2]), success=False)

    monkeypatch.setattr(lightweight, "differential_evolution", de)
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda _problem, initial, **_options: SimpleNamespace(x=np.asarray(initial).copy(), success=False))
    if failed_repeats == 3:
        with pytest.raises(RuntimeError):
            lightweight.minimize_de_restarts(problem, seeds=[1, 2, 3])
    else:
        result = lightweight.minimize_de_restarts(problem, seeds=[1, 2, 3])
        assert result.search_agreement is (failed_repeats == 1)
        assert result.run_best_scores[:failed_repeats] == (None,) * failed_repeats
        assert len(result.run_best_scores) == 3
    assert calls == [1, 2, 3]


@pytest.mark.parametrize("raw", [[1.5], [float("nan")], [float("inf")], [0.1, 0.2]])
def test_invalid_de_incumbent_never_wins(lightweight, monkeypatch, raw):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    monkeypatch.setattr(lightweight, "differential_evolution", lambda *_args, **_kwargs: SimpleNamespace(x=np.asarray(raw), success=True, fun=-100.0))
    with pytest.raises(RuntimeError):
        lightweight.minimize_de_restarts(problem, seeds=[1, 2])


@pytest.mark.parametrize("raw", [[0.1], [0.9], [2.0], [float("nan")]])
def test_failed_slsqp_preserves_strictly_valid_start_and_records_diagnostic(lightweight, monkeypatch, raw):
    problem = OptimizationProblem(initial=[0.2], objective=lambda _value: -100.0, bounds=[(0.0, 1.0)])
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda *_args, **_kwargs: SimpleNamespace(x=np.asarray(raw), success=False, status=9, message="Iteration limit reached", fun=-1000.0))
    result = lightweight.minimize_slsqp_multistart(problem, [[0.2]], strict_objective=lambda value: float(value[0]))
    assert result.fun == 0.2
    np.testing.assert_array_equal(result.solution, [0.2])
    assert result.errors == ("SLSQP did not converge (status=9, Iteration limit reached)",)
    assert not result.search_agreement


def test_successful_slsqp_candidate_participates_in_selection(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[0.8], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda *_args, **_kwargs: SimpleNamespace(x=np.array([0.1]), success=True, status=0, message="Optimization terminated successfully"))
    result = lightweight.minimize_slsqp_multistart(problem, [[0.8]], allow_singleton_agreement=True)
    assert result.fun == 0.1
    np.testing.assert_array_equal(result.solution, [0.1])
    assert result.errors == (None,)
    assert result.search_agreement


def test_local_constraint_violation_cannot_win_after_reported_success(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[0.2, 0.8], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)] * 2, constraints=(OptimizationConstraint("eq", lambda value: float(value.sum() - 1)),))
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda *_args, **_kwargs: SimpleNamespace(x=np.zeros(2), solution=np.array([0.0, 1.0]), success=True, fun=0.0))
    result = lightweight.minimize_slsqp_multistart(problem, [[0.2, 0.8]])
    np.testing.assert_array_equal(result.solution, [0.2, 0.8])
    assert result.fun == 0.2


def test_local_exception_retains_valid_start_and_continues_other_starts(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[0.2], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    calls = []

    def local(_problem, initial, **_options):
        calls.append(float(initial[0]))
        if len(calls) == 1:
            raise RuntimeError("deliberate local exception")
        return SimpleNamespace(x=np.array([0.1]), success=True)

    monkeypatch.setattr(lightweight, "_run_slsqp", local)
    result = lightweight.minimize_slsqp_multistart(problem, [[0.2], [0.8]])
    assert calls == [0.2, 0.8] and result.run_best_scores == (0.2, 0.1)
    assert result.fun == 0.1 and not result.search_agreement


def test_duplicate_starts_do_not_create_false_agreement_and_singleton_is_opt_in(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[0.2], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    calls = []

    def local(_problem, initial, **_options):
        calls.append(np.asarray(initial).copy())
        return SimpleNamespace(x=np.asarray(initial).copy(), success=True)

    monkeypatch.setattr(lightweight, "_run_slsqp", local)
    repeated = lightweight.minimize_slsqp_multistart(problem, [[0.2], [0.2], [0.2]])
    assert len(calls) == 1 and len(repeated.run_best_scores) == 1 and not repeated.search_agreement
    singleton = lightweight.minimize_slsqp_multistart(problem, [[0.2]], allow_singleton_agreement=True)
    assert singleton.search_agreement


def test_agreement_compares_run_best_values_not_the_number_of_retained_candidates(lightweight, monkeypatch):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda _problem, initial, **_options: SimpleNamespace(x=np.asarray(initial).copy(), success=True))
    result = lightweight.minimize_slsqp_multistart(problem, [[0.5], [0.5 + 5e-7], [0.7]], agreement_tolerance=1e-6)
    assert result.search_agreement and result.fun == 0.5 and len(result.run_best_scores) == 3
    separated = lightweight.minimize_slsqp_multistart(problem, [[0.5], [0.5 + 2e-6]], agreement_tolerance=1e-6)
    assert not separated.search_agreement


@pytest.mark.parametrize("strict_score", [float("nan"), float("inf")])
def test_nonfinite_strict_objective_never_creates_a_successful_result(lightweight, monkeypatch, strict_score):
    problem = OptimizationProblem(initial=[0.5], objective=lambda value: float(value[0]), bounds=[(0.0, 1.0)])
    monkeypatch.setattr(lightweight, "_run_slsqp", lambda *_args, **_kwargs: SimpleNamespace(x=np.array([0.0]), success=True))
    with pytest.raises(RuntimeError):
        lightweight.minimize_slsqp_multistart(problem, [[0.5], [0.8]], strict_objective=lambda _value: strict_score)


@pytest.mark.parametrize("weights,initial", [([0.2, 0.3, 0.5], [0.2, 0.5, 0.8]), ([0.01, 0.09, 0.9], [1.0, 0.0, 0.4]), ([1 / 3] * 3, [0.0, 1.0, 0.5])])
def test_fixed_total_starts_preserve_closure_incumbent_uniform_and_feasibility(weights, initial):
    from src.optimizers import fixed_total_starts

    weights, initial = np.array(weights), np.array(initial)
    total = float(weights @ initial)
    starts = fixed_total_starts(weights, total, initial=initial)
    assert 1 <= len(starts) <= 8
    np.testing.assert_array_equal(starts[0], initial)
    assert any(np.allclose(policy, total, rtol=0.0, atol=1e-12) for policy in starts)
    for index, policy in enumerate(starts):
        assert policy.shape == (3,)
        assert np.all((0.0 <= policy) & (policy <= 1.0))
        assert float(weights @ policy) == pytest.approx(total, abs=1e-9)
        assert all(not np.allclose(policy, other, rtol=0.0, atol=1e-12) for other in starts[index + 1:])


@pytest.mark.parametrize("total", [0.0, 1.0])
def test_fixed_total_starts_return_only_one_endpoint(total):
    from src.optimizers import fixed_total_starts

    starts = fixed_total_starts([0.2, 0.3, 0.5], total, initial=np.full(3, total))
    assert len(starts) == 1
    np.testing.assert_array_equal(starts[0], np.full(3, total))


def test_fixed_total_starts_respect_the_start_budget():
    from src.optimizers import fixed_total_starts

    weights, initial = np.array([0.2, 0.3, 0.5]), np.array([0.5, 1.0, 0.2])
    total = float(weights @ initial)
    starts = fixed_total_starts(weights, total, initial=initial, max_starts=3)
    assert 1 <= len(starts) <= 3
    np.testing.assert_array_equal(starts[0], initial)
    assert all(float(weights @ policy) == pytest.approx(total, abs=1e-9) for policy in starts)


def test_fixed_total_starts_cover_hexagon_vertices_edges_and_nearby_starts():
    from src.optimizers import fixed_total_starts

    weights = np.full(3, 1.0 / 3.0)
    total = 0.5
    uniform = np.full(3, total)
    vertices = [np.asarray(values, dtype=float) for values in sorted(set(permutations((0.0, 0.5, 1.0))))]
    vertex_pairs = list(combinations(vertices, 2))
    edge_length = min(np.linalg.norm(left - right) for left, right in vertex_pairs)
    edge_midpoints = [0.5 * (left + right) for left, right in vertex_pairs if np.isclose(np.linalg.norm(left - right), edge_length)]

    starts = fixed_total_starts(weights, total, max_starts=32)

    assert len(starts) == 32
    for base in [uniform, *vertices, *edge_midpoints]:
        assert any(np.allclose(start, base, rtol=0.0, atol=1e-12) for start in starts)
    for vertex in vertices:
        neighbor = 0.999 * vertex + 0.001 * uniform
        nested_neighbor = 0.999001 * vertex + 0.000999 * uniform
        assert any(np.allclose(start, neighbor, rtol=0.0, atol=1e-12) for start in starts)
        assert any(np.allclose(start, nested_neighbor, rtol=0.0, atol=1e-12) for start in starts)
    for midpoint in edge_midpoints:
        neighbor = 0.999 * midpoint + 0.001 * uniform
        assert any(np.allclose(start, neighbor, rtol=0.0, atol=1e-12) for start in starts)
    assert all(float(weights @ start) == pytest.approx(total, abs=1e-9) for start in starts)
    assert all(not np.allclose(start, other, rtol=0.0, atol=1e-12) for index, start in enumerate(starts) for other in starts[index + 1:])


def test_closure_resource_weights_are_validated_and_copied():
    from src.optimizers import closure_resource_weights

    source = np.array([0.2, 0.3, 0.5])
    weights = closure_resource_weights(source)
    source[0] = 0.9
    np.testing.assert_array_equal(weights, [0.2, 0.3, 0.5])


@pytest.mark.parametrize("weights", [[0.2, 0.8], [0.2, 0.3, 0.6], [0.2, 0.0, 0.8], [0.2, np.nan, 0.8]])
def test_closure_resource_weights_reject_invalid_values(weights):
    from src.optimizers import closure_resource_weights

    with pytest.raises(ValueError):
        closure_resource_weights(weights)


def test_fixed_total_screening_starts_prioritize_incumbent_and_cover_hypercube_section_vertices():
    from src.optimizers import fixed_total_screening_starts

    weights = np.array([0.1, 0.2, 0.3, 0.4])
    initial = np.array([0.2, 0.4, 0.6, 0.8])
    total = float(weights @ initial)
    starts = fixed_total_screening_starts(weights, total, initial=initial, max_starts=128)

    np.testing.assert_array_equal(starts[0], initial)
    assert any(np.allclose(start, total, rtol=0.0, atol=1e-12) for start in starts)
    for solved_index in range(4):
        fixed_indices = [index for index in range(4) if index != solved_index]
        for fixed_values in product((0.0, 1.0), repeat=3):
            vertex = np.zeros(4)
            vertex[fixed_indices] = fixed_values
            vertex[solved_index] = (total - weights[fixed_indices] @ vertex[fixed_indices]) / weights[solved_index]
            if np.all((-1e-10 <= vertex) & (vertex <= 1.0 + 1e-10)):
                assert any(np.allclose(start, np.clip(vertex, 0.0, 1.0), rtol=0.0, atol=1e-12) for start in starts)

    assert any(np.all((0.0 < start) & (start < 1.0)) and not np.allclose(start, total) for start in starts)
    assert all(start.shape == (4,) and np.all((0.0 <= start) & (start <= 1.0)) for start in starts)
    assert all(float(weights @ start) == pytest.approx(total, abs=1e-9) for start in starts)
    assert all(not np.allclose(start, other, rtol=0.0, atol=1e-12) for index, start in enumerate(starts) for other in starts[index + 1:])


@pytest.mark.parametrize("total", [0.0, 1.0])
def test_fixed_total_screening_starts_return_one_canonical_endpoint(total):
    from src.optimizers import fixed_total_screening_starts

    starts = fixed_total_screening_starts([0.1, 0.2, 0.3, 0.4], total, initial=np.full(4, total), max_starts=99)
    assert len(starts) == 1
    np.testing.assert_array_equal(starts[0], np.full(4, total))


def test_fixed_total_screening_starts_respect_budget_and_are_deterministic():
    from src.optimizers import fixed_total_screening_starts

    weights = np.full(4, 0.25)
    first = fixed_total_screening_starts(weights, 0.5, max_starts=7)
    second = fixed_total_screening_starts(weights, 0.5, max_starts=7)
    assert len(first) == 7
    for left, right in zip(first, second, strict=True):
        np.testing.assert_array_equal(left, right)
        assert float(weights @ left) == pytest.approx(0.5, abs=1e-9)


def test_screening_resource_weights_are_validated_and_copied():
    from src.optimizers import screening_resource_weights

    source = np.array([0.1, 0.2, 0.3, 0.4])
    weights = screening_resource_weights(source)
    source[0] = 0.9
    np.testing.assert_array_equal(weights, [0.1, 0.2, 0.3, 0.4])


@pytest.mark.parametrize("weights", [[0.2, 0.3, 0.5], [0.1, 0.2, 0.3, 0.5], [0.1, 0.2, 0.0, 0.7], [0.1, 0.2, np.nan, 0.7]])
def test_screening_resource_weights_reject_invalid_values(weights):
    from src.optimizers import screening_resource_weights

    with pytest.raises(ValueError):
        screening_resource_weights(weights)


@pytest.mark.parametrize("total", [-0.01, 1.01, np.nan, True, [0.5]])
def test_fixed_total_screening_starts_reject_invalid_totals(total):
    from src.optimizers import fixed_total_screening_starts

    with pytest.raises((TypeError, ValueError)):
        fixed_total_screening_starts([0.1, 0.2, 0.3, 0.4], total)


@pytest.mark.parametrize("max_starts", [0, -1, 1.5, True])
def test_fixed_total_screening_starts_reject_invalid_budgets(max_starts):
    from src.optimizers import fixed_total_screening_starts

    with pytest.raises(ValueError):
        fixed_total_screening_starts([0.1, 0.2, 0.3, 0.4], 0.5, max_starts=max_starts)


@pytest.mark.parametrize("initial", [[0.1, 0.2, 0.3], [0.2] * 4, [0.2, 0.2, 0.2, np.nan], [-0.1, 0.0, 0.0, 0.0]])
def test_fixed_total_screening_starts_reject_invalid_incumbents(initial):
    from src.optimizers import fixed_total_screening_starts

    with pytest.raises(ValueError):
        fixed_total_screening_starts([0.1, 0.2, 0.3, 0.4], 0.5, initial=initial)
