"""Regression checks for the active data-only Snakemake entry point."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_snakefile_includes_only_the_active_data_rules():
    source = (ROOT / "Snakefile").read_text(encoding="utf-8")

    assert 'include: "workflow/rules/data.smk"' in source
    assert "experiments.smk" not in source
    assert source.count("include:") == 1
