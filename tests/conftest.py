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

from src.models import nm_sir, nm_sir_contact_closure, nm_sir_left_contact_closure, nm_sir_residence_closure


@pytest.fixture
def sir_model() -> nm_sir:
    """Small direct-contact SIR model for fast deterministic checks."""
    return nm_sir(i0=np.array([0.01, 0.02]), populations=np.array([0.6, 0.4]), contacts=np.array([[1.0, 0.3], [0.2, 0.8]]), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)


@pytest.fixture
def residence_closure_model() -> nm_sir_residence_closure:
    """Small residence-based closure model with two groups."""
    return nm_sir_residence_closure(i0=np.array([0.01, 0.02]), residence=np.array([[0.8, 0.2], [0.1, 0.9]]), population_counts=np.array([60.0, 40.0]), effective_density=np.array([1.0, 1.5]), city_names=("City A (Province X)", "City B (Province X)"), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)


@pytest.fixture
def contact_closure_model() -> nm_sir_contact_closure:
    """Small direct-contact closure model with two groups."""
    return nm_sir_contact_closure(i0=np.array([0.01, 0.02]), populations=np.array([0.6, 0.4]), contacts=np.array([[1.2, 0.6], [0.4, 0.9]]), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)


@pytest.fixture
def left_contact_closure_model() -> nm_sir_left_contact_closure:
    """Small left-sided direct-contact closure model with two groups."""
    return nm_sir_left_contact_closure(i0=np.array([0.01, 0.02]), populations=np.array([0.6, 0.4]), contacts=np.array([[1.2, 0.6], [0.4, 0.9]]), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)
