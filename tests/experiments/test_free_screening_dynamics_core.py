"""Core contracts for the formal United States free-screening experiment."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings
from experiments.free_screening_dynamics import model as screening_model
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluation, PolicyEvaluator, build_experiment_context
from src.data_loaders import EXPECTED_AGE_LABELS
from src.final_state import EpidemicState, FinalStateParameters


def _synthetic_context(*, target_r0: float = 2.0) -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1_000.0
    population_weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll = np.linspace(0.02, 1.6, 8)
    model = SimpleNamespace(effective_infectiousness_for_screening=lambda rates: 1.0 - 0.5 * np.asarray(rates)[[0, 0, 1, 1, 2, 2, 3, 3]])
    return ExperimentContext(
        mixing=SimpleNamespace(region_name="Synthetic United States", contact_variant="reciprocal", age_labels=EXPECTED_AGE_LABELS),
        model=model,
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.full(8, 0.998), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=np.eye(8), effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
        population_counts=population_counts,
        population_weights=population_weights,
        ifr=ifr,
        yll_per_infection=yll,
        objective_weights={
            "cumulative_infections": population_weights,
            "deaths": population_weights * ifr,
            "yll": population_weights * yll,
        },
        screening_group_labels=("0-19", "20-39", "40-59", "60+"),
        model_age_to_screening_group=np.array([0, 0, 1, 1, 2, 2, 3, 3]),
        screening_resource_weights=np.array([3.0, 7.0, 11.0, 15.0]) / 36.0,
        screening_weibull_shape=3.0,
        screening_weibull_scale_days=2.6153859309891234,
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def test_configuration_declares_303_cells_and_explicit_screening_science():
    settings = load_settings()

    assert settings.name == "free_screening_dynamics"
    assert settings.version == "v5"
    assert settings.region_code == "840"
    assert settings.contact_variant == "reciprocal"
    assert settings.objectives == OBJECTIVES == ("cumulative_infections", "deaths", "yll")
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.expected_cell_count == 303
    assert settings.screening.group_labels == ("0-19", "20-39", "40-59", "60+")
    assert settings.screening.model_age_to_screening_group == (0, 0, 1, 1, 2, 2, 3, 3)
    assert settings.screening.bounds == ((0.0, 1.0),) * 4
    assert settings.screening.weibull_shape == 3.0
    assert settings.screening.weibull_scale_days == 2.6153859309891234
    assert settings.output_root == PROJECT_ROOT / "outputs" / "free_screening_dynamics" / "v5"
    assert settings.log_root == PROJECT_ROOT / "logs" / "free_screening_dynamics" / "v5"
    assert len(code_sha256(settings.config_path)) == 64


def test_policy_evaluator_uses_screening_then_open_phases_with_zero_memory(monkeypatch):
    settings = load_settings()
    context = _synthetic_context()
    first = np.linspace(0.05, 0.40, 8)
    second = first + np.linspace(0.02, 0.16, 8)
    calls = []

    def fake_sequence(initial_state, phase_parameters, *, ctol, max_iter):
        calls.append((initial_state, phase_parameters, ctol, max_iter))
        return SimpleNamespace(cumulative=(first, second))

    monkeypatch.setattr(screening_model, "predict_final_state_sequence", fake_sequence)
    evaluator = PolicyEvaluator(context, settings)
    policy = np.array([0.2, 0.4, 0.6, 0.8])
    evaluation = evaluator.evaluate(policy)
    cached = evaluator.evaluate(policy)

    assert cached is evaluation
    assert len(calls) == 1
    initial_state, parameters, ctol, max_iter = calls[0]
    assert initial_state is context.initial_state
    assert parameters[1] is context.open_parameters
    np.testing.assert_allclose(parameters[0].effective_infectiousness, context.model.effective_infectiousness_for_screening(policy))
    np.testing.assert_allclose(parameters[1].effective_infectiousness, np.ones(8))
    np.testing.assert_array_equal(parameters[0].memory_term, np.zeros(8))
    np.testing.assert_array_equal(parameters[1].memory_term, np.zeros(8))
    assert ctol == settings.model.search_ctol
    assert max_iter == settings.model.max_final_state_iterations
    assert evaluator.objective("cumulative_infections", "second")(policy) == pytest.approx(context.population_weights @ second)
    with pytest.raises(ValueError, match="four-variable"):
        evaluator.evaluate([0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        evaluator.evaluate([0.1, 0.2, 0.3, 1.01])


def test_policy_evaluation_payload_matches_free_closure_terminal_fields():
    context = _synthetic_context()
    first = np.linspace(0.05, 0.40, 8)
    second = first + np.linspace(0.02, 0.16, 8)
    normalized = {objective: tuple(float(weights @ state) for state in (first, second)) for objective, weights in context.objective_weights.items()}
    absolute = {objective: tuple(context.total_population * value for value in values) for objective, values in normalized.items()}
    rates = np.array([0.2, 0.4, 0.6, 0.8])

    payload = PolicyEvaluation(rates, (first, second), normalized, absolute).as_dict(context)

    assert payload["screening_rates"] == rates.tolist()
    assert payload["screening_total"] == pytest.approx(context.screening_resource_weights @ rates)
    assert tuple(payload["phases"]) == ("first", "second")
    for phase_index, phase in enumerate(("first", "second")):
        state = (first, second)[phase_index]
        phase_payload = payload["phases"][phase]
        infections = context.population_counts * state
        np.testing.assert_allclose(phase_payload["cumulative_infection_fraction_by_age"], state)
        np.testing.assert_allclose(phase_payload["cumulative_infections_by_age"], infections)
        np.testing.assert_allclose(phase_payload["expected_deaths_by_age"], infections * context.ifr)
        np.testing.assert_allclose(phase_payload["expected_yll_by_age"], infections * context.yll_per_infection)
        assert phase_payload["absolute_totals"]["cumulative_infections"] == pytest.approx(infections.sum())


def test_real_context_aggregates_eight_age_weights_into_four_screening_pairs():
    settings = load_settings()
    missing = [path for path in settings.input_paths.values() if not path.is_file()]
    if missing:
        pytest.skip("formal United States inputs are not present in this checkout")

    context = build_experiment_context(settings, target_r0=2.0)

    assert context.mixing.region_code == "840"
    assert context.mixing.contact_variant == "reciprocal"
    assert context.screening_group_labels == settings.screening.group_labels
    np.testing.assert_array_equal(context.model_age_to_screening_group, settings.screening.model_age_to_screening_group)
    expected = np.array([context.population_weights[2 * index : 2 * index + 2].sum() for index in range(4)])
    np.testing.assert_allclose(context.screening_resource_weights, expected, rtol=0.0, atol=1e-15)
    assert context.screening_resource_weights.sum() == pytest.approx(1.0)
    assert context.screening_weibull_shape == 3.0
    assert context.screening_weibull_scale_days == settings.screening.weibull_scale_days
    assert context.model.screening_unit_survival[100, 0] == pytest.approx(np.exp(-((1.0 / settings.screening.weibull_scale_days) ** 3)), rel=0.0, abs=1e-15)
    retained_infectiousness = context.model.effective_infectiousness_for_screening(np.ones(4)) / context.model.effective_infectiousness
    np.testing.assert_allclose(retained_infectiousness, 0.1, rtol=0.0, atol=1e-12)
    np.testing.assert_array_equal(context.open_parameters.memory_term, np.zeros(8))
    assert context.achieved_r0 == pytest.approx(2.0, rel=1e-10, abs=1e-10)
