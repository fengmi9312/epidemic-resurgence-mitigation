"""Tests for the intentionally narrow public model surface."""

from __future__ import annotations

import src.models as models


def test_public_models_include_only_baseline_and_two_retained_npis():
    """Retired closure strategies must not return to the active package API."""
    assert models.__all__ == ["nm_sir", "nm_sir_age_region_closure", "nm_sir_age_region_screening"]
    assert not hasattr(models, "nm_sir_residence_closure")
    assert not hasattr(models, "nm_sir_contact_closure")
    assert not hasattr(models, "nm_sir_left_contact_closure")
