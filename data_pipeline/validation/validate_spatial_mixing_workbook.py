"""Validate a processed spatial-mixing input workbook and write a JSON receipt."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.data_loaders import load_spatial_mixing_inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    data = load_spatial_mixing_inputs(args.input)
    receipt = {
        "status": "valid",
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "workbook": str(data.source_path),
        "profile": data.metadata.get("profile"),
        "schema_version": data.metadata.get("schema_version"),
        "spatial_unit_level": data.metadata.get("spatial_unit_level", "city"),
        "group_count": data.n_groups,
        "city_count": data.n_groups,
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
