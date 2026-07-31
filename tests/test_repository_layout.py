"""Regression tests for domain-owned runtime artifact directories."""

from __future__ import annotations

from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]


def test_runtime_artifact_directories_are_owned_by_their_domains():
    """Every active workflow domain should expose its assigned artifact roots."""
    expected_directories = (
        "data_pipeline/logs",
        "tests/logs",
        "notebooks/logs",
        "notebooks/outputs",
        "experiments/logs",
        "experiments/outputs",
    )
    for relative_path in expected_directories:
        assert (REPOSITORY_ROOT / relative_path).is_dir(), relative_path


def test_repository_root_has_no_shared_runtime_artifact_or_smoke_test_tree():
    """Root-level artifact buckets and the retired test tier must stay absent."""
    for relative_path in ("logs", "outputs", "smoke_tests"):
        assert not (REPOSITORY_ROOT / relative_path).exists(), relative_path
