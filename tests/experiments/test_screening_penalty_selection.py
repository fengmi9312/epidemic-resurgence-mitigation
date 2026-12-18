"""Shared-pool selection removes cross-policy and cross-objective domination."""

from types import SimpleNamespace

import numpy as np
import pytest

from experiments.screening_penalty_case_study import selection


def candidate(scores, penalties, marker):
    return selection.Candidate(np.full(4, marker), SimpleNamespace(normalized_totals={name: (score, score) for name, score in zip(selection.OBJECTIVES, scores, strict=True)}), dict(zip(selection.PENALTIES, penalties, strict=True)))


def test_fairness_candidate_can_replace_dominated_total_candidate():
    baseline = candidate([1, 1, 1], [0.3, 0.3, 0.3], 0.1)
    total = candidate([1.0099999999, 1, 1], [0.223416, 0.2, 0.2], 0.2)
    fairness = candidate([1.0099998959, 1, 1], [0.2202755, 0.1, 0.1], 0.3)
    assert selection._best_candidate([baseline, total, fairness], "cumulative_infections", 1.0, 0.01, "total") is fairness


def test_shared_baseline_improvement_tightens_caps_for_every_candidate():
    original = candidate([1, 1, 1], [0.4, 0.4, 0.4], 0.1)
    improved = candidate([0.99, 1, 1], [0.3, 0.3, 0.3], 0.2)
    old_feasible = candidate([1.005, 1, 1], [0.1, 0.1, 0.1], 0.3)
    assert selection._best_candidate([original, improved, old_feasible], "cumulative_infections", 0.99, 0.01, "total") is improved


def test_penalty_tie_uses_lower_burden_and_never_exactly_dominated_point():
    higher_burden = candidate([1.001, 1, 1], [0.2, 0.2, 0.2], 0.1)
    lower_burden = candidate([1.0001, 1, 1], [0.2 + 0.5e-9, 0.2, 0.2], 0.2)
    dominated = candidate([1.0001, 1, 1], [0.2 + 0.8e-9, 0.2, 0.2], 0.3)
    assert selection._best_candidate([higher_burden, lower_burden, dominated], "cumulative_infections", 1.0, 0.01, "total") is lower_burden


def test_cross_objective_candidates_are_evaluated_for_selected_objective():
    infection_policy = candidate([1.009, 1.02, 1.02], [0.1, 0.1, 0.1], 0.1)
    death_policy = candidate([1.005, 1.001, 1.01], [0.05, 0.05, 0.05], 0.2)
    assert selection._best_candidate([infection_policy, death_policy], "cumulative_infections", 1.0, 0.01, "age") is death_policy


def test_undefined_share_penalty_is_never_selected():
    empty = candidate([1, 1, 1], [0.0, None, None], 0.0)
    defined = candidate([1, 1, 1], [0.1, 0.1, 0.1], 0.1)
    assert selection._best_candidate([empty, defined], "deaths", 1.0, 0.01, "fairness") is defined


def test_failed_local_result_preserves_initial_point_in_shared_pool(monkeypatch):
    initial = candidate([1, 1, 1], [0.4, 0.4, 0.4], 0.4)
    recorded = [initial]

    def add(rates, origin):
        infeasible = candidate([1.5, 1.5, 1.5], [0.0, None, None], 0.0)
        recorded.append(infeasible)
        return infeasible

    monkeypatch.setattr(selection, "minimize", lambda *args, **kwargs: SimpleNamespace(x=np.zeros(4), success=False, status=9, message="limit", nit=1, nfev=1))
    diagnostic = selection._refine_candidate(initial, "deaths", 1.0, 0.01, "total", add, np.full(4, 0.25), 1)
    assert not diagnostic["success"]
    assert selection._best_candidate(recorded, "deaths", 1.0, 0.01, "total") is initial
