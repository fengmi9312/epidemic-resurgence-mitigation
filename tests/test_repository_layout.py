"""Regression tests for domain-owned runtime artifact directories."""

from __future__ import annotations

import json
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]


def test_runtime_artifact_directories_are_owned_by_their_domains():
    """Every active workflow domain should expose its assigned artifact roots."""
    expected_directories = (
        "data_pipeline/logs",
        "tests/logs",
        "logs",
        "outputs",
        "exploration_pipeline/prototypes",
        "exploration_pipeline/logs",
        "exploration_pipeline/outputs",
        "analysis_pipeline/scripts",
        "analysis_pipeline/logs",
        "analysis_pipeline/outputs",
        "figures",
        "references",
    )
    for relative_path in expected_directories:
        assert (REPOSITORY_ROOT / relative_path).is_dir(), relative_path


def test_literature_library_exposes_its_collection_contract():
    """The curated evidence layer should retain its index and per-paper records."""
    reference_root = REPOSITORY_ROOT / "references"
    assert (reference_root / "README.md").is_file()
    paper_directories = sorted(path for path in reference_root.iterdir() if path.is_dir() and not path.name.startswith("."))
    assert len(paper_directories) == 14
    for paper_directory in paper_directories:
        assert (paper_directory / "summary.md").is_file()
        metadata = json.loads((paper_directory / "source_metadata.json").read_text(encoding="utf-8"))
        assert f"{paper_directory.name}.pdf" in {record["filename"] for record in metadata["files"]}


def test_retired_runtime_artifact_and_smoke_test_trees_stay_absent():
    """Legacy domain-local experiment buckets and the retired test tier stay absent."""
    for relative_path in ("notebooks", "experiments/logs", "experiments/outputs", "smoke_tests"):
        assert not (REPOSITORY_ROOT / relative_path).exists(), relative_path
