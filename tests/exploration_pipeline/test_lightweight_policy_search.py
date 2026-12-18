"""Numerical contracts for the small prototype search adapters."""

import numpy as np
import pytest

from exploration_pipeline.prototypes.lightweight_policy_search import lightweight_box_search


def test_box_adapter_preserves_finite_bounds_and_strict_score():
    objective = lambda policy: float((policy[0] - 0.3) ** 2)
    result = lightweight_box_search(objective, ((0.0, 1.0),), seed=7, repeats=2, maxiter=2, popsize=4, strict_objective=lambda policy: objective(policy) + 2.0)
    assert result.success and result.search_agreement
    np.testing.assert_allclose(result.x, [0.3], atol=1e-6)
    assert result.fun == pytest.approx(2.0, abs=1e-10)
