"""Shared pytest fixtures for model tests."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest


def find_repo_root(start: Path) -> Path:
    """Find the repository root from a nested test file."""
    for path in (start, *start.parents):
        if (path / "src" / "models").is_dir():
            return path
    raise RuntimeError("could not find repository root containing src/models")


REPO_ROOT = find_repo_root(Path(__file__).resolve())
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.models import AgeRegionClosureModel


@pytest.fixture
def age_closure_model() -> AgeRegionClosureModel:
    """Small age-region closure model for fast deterministic core checks."""
    population_counts = np.array([60.0, 40.0])
    population_fractions = population_counts / population_counts.sum()
    direct_contacts = np.array([[1.0, 0.3], [0.2, 0.8]])
    setting_rates = np.zeros((4, 2, 2), dtype=float)
    setting_rates[0] = direct_contacts * population_fractions[None, :]
    return AgeRegionClosureModel(i0=np.array([0.01, 0.02]), contact_rates_by_setting=setting_rates, population_counts=population_counts, age_labels=("younger", "older"), region_name="Synthetic", k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)
