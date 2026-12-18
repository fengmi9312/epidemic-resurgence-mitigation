"""Result-only grid and colour checks for the isolated Sequential repair plotter."""
from __future__ import annotations

import hashlib
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COMBINATIONS = set(product(("v5", "v6", "v7"), (2.0, 5.0, 8.0, 11.0), ("cumulative_infections", "deaths", "yll")))
FIELDS = ("row_id", "profile", "r0", "objective", "total_index", "budget_index", "initial_intensity", "vaccine_budget", "vmin", "B_final", "sequential_final", "source_sequential_final", "sequential_npi_total", "sequential_vaccine_used", "sequential_vaccine_preference_pp", "sequential_npi_preference_pp", "B_audit_gap", "C_audit_gap", "warning_count")


def owned(path, owner):
    path, owner = Path(path).absolute(), Path(owner).absolute()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner) or path.resolve() != path or owner.resolve() != owner:
        raise ValueError("plot path escapes its repository owner or follows a link")
    return path


def read_json(path):
    return json.loads(owned(path, ROOT).read_text(encoding="utf-8"))


def record(path):
    path = owned(path, ROOT)
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": digest, "bytes": path.stat().st_size}


def check_record(value, expected_path):
    if value != record(expected_path):
        raise ValueError(f"validated artifact changed: {expected_path.name}")


def verify_frame(frame):
    import numpy as np
    import pandas as pd

    if not set(FIELDS).issubset(frame.columns) or len(frame) != 367236:
        raise ValueError("summary schema or full cell count differs")
    numeric = [key for key in FIELDS if key not in ("row_id", "profile", "objective", "vmin")]
    if not np.isfinite(frame[numeric].to_numpy(float)).all() or frame[["row_id", "profile", "objective"]].isna().any().any():
        raise ValueError("summary contains missing or non-finite plot data")
    if set(frame.groupby(["profile", "r0", "objective"]).groups) != COMBINATIONS:
        raise ValueError("summary must contain exactly the 36 expected combinations")
    if frame.row_id.nunique() != 3636:
        raise ValueError("summary row identity count differs")
    expected = pd.MultiIndex.from_product([range(101), range(101)], names=["budget_index", "total_index"])
    for _, rows in frame.groupby(["profile", "r0", "objective"], sort=True):
        keys = rows.set_index(["budget_index", "total_index"]).index
        if len(rows) != 10201 or not keys.is_unique or not keys.sort_values().equals(expected):
            raise ValueError("each figure requires one complete 101-by-101 grid")
        groups = rows.groupby("total_index")
        if groups.row_id.nunique().ne(1).any() or groups.vmin.nunique(dropna=False).ne(1).any():
            raise ValueError("row identity or Vmin varies with vaccine budget")
    if frame.groupby("row_id")[["profile", "r0", "objective", "total_index"]].nunique().ne(1).any().any():
        raise ValueError("one row identity names multiple coordinates")
    if not np.array_equal(frame.initial_intensity.to_numpy(), frame.total_index.to_numpy() / 100) or not np.array_equal(frame.vaccine_budget.to_numpy(), frame.budget_index.to_numpy() / 100):
        raise ValueError("fraction coordinates differ from integer grid indices")
    thresholds = frame.vmin.dropna().to_numpy(float)
    if not np.isfinite(thresholds).all() or np.any(thresholds < 0):
        raise ValueError("invalid Vmin reference")
    if (frame[["B_final", "sequential_final", "source_sequential_final"]] < -1e-12).any().any():
        raise ValueError("negative epidemic burden")
    if (frame.sequential_vaccine_used < -1e-12).any() or (frame.sequential_vaccine_used > frame.vaccine_budget + 1e-10).any() or (frame.sequential_npi_total < -1e-12).any() or (frame.sequential_npi_total > 1 + 1e-10).any():
        raise ValueError("infeasible vaccine or NPI totals")
    gaps = frame[["B_audit_gap", "C_audit_gap"]].to_numpy(float)
    if (gaps < 0).any() or (gaps > 1e-6).any() or (frame.warning_count < 0).any() or (frame.warning_count % 1 != 0).any():
        raise ValueError("summary scientific audit or warning counts failed")
    return frame


def colour_scales(frame):
    import numpy as np

    scales = {}
    for objective, rows in frame.groupby("objective"):
        factor = 100.0 if objective == "cumulative_infections" else 100000.0
        improvement = factor * (rows.source_sequential_final - rows.sequential_final)
        preference = np.abs(rows[["sequential_vaccine_preference_pp", "sequential_npi_preference_pp"]].to_numpy()).max()
        scales[objective] = {"burden": max(1e-12, float(factor * rows.sequential_final.max())),
                             "improvement": max(1e-12, float(np.abs(improvement).max())),
                             "preference": max(5.0, float(5 * np.ceil(preference / 5)))}
    return scales

