"""Validate an age-region mixing NPZ and write a JSON receipt."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from data_pipeline.file_ops import repository_display_path, require_writable_repo_output
from src.data_loaders import EXPECTED_AGE_LABELS, load_age_region_mixing_dataset


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    dataset = load_age_region_mixing_dataset(args.input)
    excluded_names = sorted(
        str(item["source_region_name"])
        for item in dataset.metadata.get("excluded_regions", [])
    )
    if dataset.metadata.get("population_reference_year") != 2015:
        raise ValueError("age-region dataset must use the configured 2015 WPP population")
    if dataset.metadata.get("schema_version") != "3.0" or dataset.age_labels != EXPECTED_AGE_LABELS:
        raise ValueError("active age-region preprocessing must produce the v3 eight-age-group contract")
    if excluded_names != ["Andorra", "Monaco"]:
        raise ValueError("age-region metadata must explicitly record Andorra and Monaco as exclusions")
    profile = dataset.metadata.get("profile")
    if profile != "complete" or dataset.n_regions != 150:
        raise ValueError("age-region dataset must be the complete 150-region catalogue")
    receipt = {
        "status": "valid",
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "npz": repository_display_path(dataset.source_path),
        "profile": profile,
        "schema_version": dataset.metadata.get("schema_version"),
        "region_count": dataset.n_regions,
        "age_count": dataset.n_ages,
        "setting_names": list(dataset.setting_names),
        "contact_variants": list(dataset.metadata["contact_variants"]),
        "default_contact_variant": dataset.default_contact_variant,
        "reciprocal_max_normalized_imbalance": dataset.reciprocal_max_normalized_imbalance,
        "population_reference_year": dataset.metadata.get("population_reference_year"),
        "excluded_regions": excluded_names,
    }
    output = require_writable_repo_output(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
