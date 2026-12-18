"""Scientific contracts for the arbitrary-R0 terminal penalty sweep."""

import inspect
import json
from types import SimpleNamespace

import numpy as np
import pytest

import experiments.screening_penalty_case_study.terminal_sweep as terminal


class ToyEvaluation:
    def __init__(self, rates, totals):
        self.screening_rates = np.asarray(rates, dtype=float)
        self.normalized_totals = totals

    def as_dict(self, context):
        phases = {}
        for phase_index, phase in enumerate(("first", "second")):
            cumulative = np.full(8, self.normalized_totals["cumulative_infections"][phase_index] / 8.0)
            phases[phase] = {
                "cumulative_infection_fraction_by_age": cumulative.tolist(),
                "cumulative_infections_by_age": (1000.0 * cumulative).tolist(),
                "expected_deaths_by_age": (10.0 * cumulative).tolist(),
                "expected_yll_by_age": (100.0 * cumulative).tolist(),
                "normalized_totals": {name: values[phase_index] for name, values in self.normalized_totals.items()},
                "absolute_totals": {name: 1000.0 * values[phase_index] for name, values in self.normalized_totals.items()},
            }
        return {"screening_rates": self.screening_rates.tolist(), "screening_total": float(np.mean(self.screening_rates)), "phases": phases}


class CurrentR0Evaluator:
    strict_calls = []

    def __init__(self, context, settings):
        self.context = context

    def evaluate(self, rates, *, strict=False):
        rates = np.asarray(rates, dtype=float)
        CurrentR0Evaluator.strict_calls.append((self.context.target_r0, rates.copy(), strict))
        optimum = self.context.target_r0 / 5.0
        second = 1.0 + float(np.sum((rates - optimum) ** 2))
        totals = {name: (0.5 * second, second) for name in terminal.OBJECTIVES}
        return ToyEvaluation(rates, totals)


def _candidate(rates, totals, origin):
    rates = np.asarray(rates, dtype=float)
    weights = np.full(4, 0.25)
    return terminal.TerminalCandidate(rates, ToyEvaluation(rates, totals), terminal.penalty_values(rates, weights), [origin])


def test_independent_search_recomputes_proposal_scores_at_current_r0(monkeypatch):
    CurrentR0Evaluator.strict_calls = []
    monkeypatch.setattr(terminal, "PolicyEvaluator", CurrentR0Evaluator)

    def baseline_search(score, proposals, *_args):
        selected = min(proposals, key=score)
        value = score(selected)
        return selected, {
            "method": "toy",
            "de_runs": [{"normalized_objective": value}],
            "relative_agreement_tolerance": 1e-4,
        }

    def penalty_search(score, baseline, *_args):
        score(baseline)
        return baseline.copy(), {"method": "toy", "successful_local_runs": 1, "global_optimality_certified": False}

    monkeypatch.setattr(terminal, "_baseline_search", baseline_search)
    monkeypatch.setattr(terminal, "_penalty_search", penalty_search)
    proposals = np.asarray([[0.2] * 4, [0.8] * 4])
    context = SimpleNamespace(target_r0=4.0, screening_resource_weights=np.full(4, 0.25))
    result = terminal.optimize_terminal_objective(
        context,
        SimpleNamespace(version="v6"),
        "deaths",
        proposals,
        loss_caps=(0.01,),
        baseline_repeats=1,
        de_maxiter=1,
        de_popsize=1,
        penalty_starts=1,
        local_maxiter=1,
    )

    np.testing.assert_allclose(result["proposal_scores_at_current_r0"], [2.44, 1.0])
    np.testing.assert_allclose(result["policies"][0]["screening_rates"], [0.8] * 4)
    assert result["r0"] == 4.0
    assert all(strict for _r0, _rates, strict in CurrentR0Evaluator.strict_calls)
    assert "scores" not in inspect.signature(terminal.optimize_terminal_objective).parameters


def test_proposal_deduplication_is_stable_and_does_not_use_quadratic_helper(monkeypatch):
    monkeypatch.setattr(terminal, "_unique_rates", lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError("quadratic helper used")))
    proposals = np.vstack([np.tile([0.1, 0.2, 0.3, 0.4], (5000, 1)), [0.4, 0.3, 0.2, 0.1]])

    unique = terminal._validated_proposals(proposals)

    np.testing.assert_allclose(unique, [[0.1, 0.2, 0.3, 0.4], [0.4, 0.3, 0.2, 0.1]])


def test_shared_selection_exposes_63_unique_feasible_identities_and_all_age_arrays():
    baseline_totals = {name: (1.0, 1.0) for name in terminal.OBJECTIVES}
    infection_candidate = {
        "cumulative_infections": (0.50, 1.01),
        "deaths": (0.90, 1.06),
        "yll": (0.80, 1.06),
    }
    severe_outcome_candidate = {
        "cumulative_infections": (0.70, 1.06),
        "deaths": (0.40, 1.01),
        "yll": (0.30, 1.01),
    }
    candidates = [
        _candidate([0.5, 0.5, 0.5, 0.5], baseline_totals, {"type": "baseline"}),
        _candidate([0.4, 0.5, 0.6, 0.7], infection_candidate, {"type": "infection"}),
        _candidate([0.7, 0.6, 0.5, 0.4], severe_outcome_candidate, {"type": "severe"}),
    ]
    context = SimpleNamespace()
    policies = terminal.select_terminal_policies(context, candidates)

    identities = {(row["objective"], row["kind"], row["loss_cap"]) for row in policies}
    assert len(policies) == len(identities) == 63
    assert all(row["feasible"] for row in policies)
    assert all(row["actual_relative_loss"] <= row["loss_cap"] + terminal.FEASIBILITY_TOLERANCE for row in policies if row["loss_cap"] is not None)
    assert all(set(row["penalties"]) == set(terminal.TERMINAL_PENALTIES) for row in policies)
    age_fields = ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age")
    assert all(len(row["evaluation"]["phases"][phase][field]) == 8 for row in policies for phase in ("first", "second") for field in age_fields)

    at_one_percent = {
        row["objective"]: row
        for row in policies
        if row["kind"] == terminal.FIRST_FINAL and row["loss_cap"] == pytest.approx(0.01)
    }
    np.testing.assert_allclose(at_one_percent["cumulative_infections"]["screening_rates"], [0.4, 0.5, 0.6, 0.7])
    np.testing.assert_allclose(at_one_percent["deaths"]["screening_rates"], [0.7, 0.6, 0.5, 0.4])
    np.testing.assert_allclose(at_one_percent["yll"]["screening_rates"], [0.7, 0.6, 0.5, 0.4])


def test_rescore_api_accepts_rates_only_and_uses_strict_current_context(monkeypatch):
    CurrentR0Evaluator.strict_calls = []
    monkeypatch.setattr(terminal, "PolicyEvaluator", CurrentR0Evaluator)
    context = SimpleNamespace(target_r0=2.0, screening_resource_weights=np.full(4, 0.25))
    candidates = terminal.rescore_terminal_candidates(context, SimpleNamespace(version="v6"), [[0.2] * 4, [0.4] * 4])

    assert [candidate.score("yll") for candidate in candidates] == pytest.approx([1.16, 1.0])
    assert [call[0] for call in CurrentR0Evaluator.strict_calls] == [2.0, 2.0]
    assert all(call[2] for call in CurrentR0Evaluator.strict_calls)
    with pytest.raises(ValueError, match="N-by-4"):
        terminal.rescore_terminal_candidates(context, SimpleNamespace(version="v6"), {"rates": [[0.4] * 4], "scores": [0.0]})


def test_in_memory_runner_uses_sweep_settings_and_returns_complete_cell(monkeypatch):
    CurrentR0Evaluator.strict_calls = []
    monkeypatch.setattr(terminal, "PolicyEvaluator", CurrentR0Evaluator)

    def main_search(context, settings, objective, proposal_rates, **options):
        assert settings.version == "v6"
        assert options["loss_caps"] == terminal.DEFAULT_LOSS_CAPS
        return {
            "objective": objective,
            "candidate_screening_rates": [[0.4] * 4, [0.5] * 4],
            "policies": [
                {
                    "kind": "baseline",
                    "loss_cap": None,
                    "screening_rates": [0.4] * 4,
                    "search": {"all_de_restarts_agree": objective != "deaths"},
                },
                {
                    "kind": "total",
                    "loss_cap": 0.001,
                    "screening_rates": [0.5] * 4,
                    "search": {"successful_local_runs": 0 if objective == "yll" else 1},
                },
            ],
        }

    def first_final_search(context, settings, objective, baseline_rates, candidate_rates, **options):
        assert len(candidate_rates) == 2
        return {
            "objective": objective,
            "candidate_screening_rates": [np.asarray(rates).tolist() for rates in candidate_rates],
            "policies": [
                {
                    "kind": terminal.FIRST_FINAL,
                    "loss_cap": 0.005,
                    "screening_rates": [0.4] * 4,
                    "search": {"successful_local_runs": 0 if objective == "cumulative_infections" else 1},
                }
            ],
        }

    monkeypatch.setattr(terminal, "optimize_terminal_objective", main_search)
    monkeypatch.setattr(terminal, "optimize_terminal_first_final", first_final_search)
    base = SimpleNamespace(version="v6")
    settings = SimpleNamespace(
        version="v6",
        base=base,
        objectives=terminal.OBJECTIVES,
        penalties=terminal.TERMINAL_PENALTIES,
        r0_values=(2.0,),
        loss_caps=terminal.DEFAULT_LOSS_CAPS,
        baseline_repeats=1,
        de_maxiter=1,
        de_popsize=1,
        penalty_starts=1,
        local_maxiter=1,
        shared_local_maxiter=0,
        shared_refinement_rounds=1,
        default_workers=1,
        seed=7,
    )
    context = SimpleNamespace(target_r0=2.0, screening_resource_weights=np.full(4, 0.25))
    result = terminal.run_terminal_sweep(context, settings)

    assert result["policy_count"] == 63
    assert result["candidate_count"] == len(result["candidate_screening_rates"])
    assert result["penalties"] == list(terminal.TERMINAL_PENALTIES)
    assert result["selection_diagnostics"]["shared_refinement_local_maxiter"] == 0
    assert result["candidate_contract"].endswith("no external scores or trajectories are consumed")
    assert result["warnings"] == [
        "deaths__baseline:independent_de_restarts_do_not_agree_at_declared_tolerance",
        "yll__total__loss_001000ppm:no_successful_local_runs_feasible_candidate_retained",
        "cumulative_infections__first_final__loss_005000ppm:no_successful_local_runs_feasible_candidate_retained",
    ]
    json.dumps(result, allow_nan=False)


def test_final_shared_refinement_always_uses_first_final_augmented_pool(monkeypatch):
    CurrentR0Evaluator.strict_calls = []
    monkeypatch.setattr(terminal, "PolicyEvaluator", CurrentR0Evaluator)

    def main_search(context, settings, objective, proposal_rates, **options):
        return {
            "objective": objective,
            "candidate_screening_rates": [[0.4] * 4, [0.5] * 4],
            "policies": [{"kind": "baseline", "loss_cap": None, "screening_rates": [0.4] * 4, "search": {"all_de_restarts_agree": True}}],
            "baseline_normalized_objective": 1.0,
        }

    def first_final_search(context, settings, objective, baseline_rates, candidate_rates, **options):
        return {
            "objective": objective,
            "candidate_screening_rates": [[0.4] * 4, [0.5] * 4],
            "policies": [{"kind": terminal.FIRST_FINAL, "loss_cap": 0.001, "screening_rates": [0.4] * 4, "search": {"successful_local_runs": 1}}],
        }

    def refinement(pool, initial, objective, baseline, cap, kind, maxiter):
        return {"objective": objective, "kind": kind, "loss_cap": cap, "retained_feasible": True}

    monkeypatch.setattr(terminal, "optimize_terminal_objective", main_search)
    monkeypatch.setattr(terminal, "optimize_terminal_first_final", first_final_search)
    monkeypatch.setattr(terminal, "_refine_shared_candidate", refinement)
    settings = SimpleNamespace(
        version="v6",
        base=SimpleNamespace(version="v6"),
        objectives=terminal.OBJECTIVES,
        penalties=terminal.TERMINAL_PENALTIES,
        r0_values=(2.0,),
        loss_caps=terminal.DEFAULT_LOSS_CAPS,
        baseline_repeats=1,
        de_maxiter=1,
        de_popsize=1,
        penalty_starts=1,
        local_maxiter=1,
        shared_local_maxiter=1,
        shared_refinement_rounds=1,
        default_workers=1,
        seed=7,
    )
    context = SimpleNamespace(target_r0=2.0, screening_resource_weights=np.full(4, 0.25))

    result = terminal.run_terminal_sweep(context, settings)

    final = result["selection_diagnostics"]["final_shared_refinements"]
    expected = {
        (objective, kind, cap)
        for objective in terminal.OBJECTIVES
        for kind, cap in [("baseline", None), *((kind, cap) for kind in terminal.TERMINAL_PENALTIES for cap in terminal.DEFAULT_LOSS_CAPS)]
    }
    assert len(final) == len(expected) == 63
    assert {(row["objective"], row["kind"], row["loss_cap"]) for row in final} == expected
    assert not result["selection_diagnostics"]["baseline_improved_during_first_final"]


def test_warning_summary_retains_failed_shared_refinement():
    raw = [
        {
            "objective": objective,
            "policies": [{"kind": "baseline", "loss_cap": None, "search": {"all_de_restarts_agree": True}}],
        }
        for objective in terminal.OBJECTIVES
    ]
    warnings = terminal._search_warnings(
        raw,
        [{"objective": objective, "policies": []} for objective in terminal.OBJECTIVES],
        [{"objective": "deaths", "kind": "fairness", "loss_cap": 0.01, "retained_feasible": False}],
        [],
    )
    assert warnings == ["shared_main_refinement_0000:deaths/fairness/0.01:candidate_not_retained"]
