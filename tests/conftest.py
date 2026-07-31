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

from src.models import nm_sir


@pytest.fixture
def sir_model() -> nm_sir:
    """Small direct-contact SIR model for fast deterministic checks."""
    return nm_sir(i0=np.array([0.01, 0.02]), populations=np.array([0.6, 0.4]), contacts=np.array([[1.0, 0.3], [0.2, 0.8]]), k=0.5, srv_inf=np.array([1.0, 0.7, 0.2, 0.0]), srv_rem=np.array([1.0, 0.8, 0.4, 0.0]), chunk_size=2)
