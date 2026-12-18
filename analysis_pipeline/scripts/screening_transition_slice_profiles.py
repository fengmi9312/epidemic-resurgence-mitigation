"""Load validated screening slices and their saved within-age susceptibility."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from analysis_pipeline.scripts import plot_screening_v6_cumulative_panels as heatmap
from analysis_pipeline.scripts.plot_vaccination_transition_panels import CASES, _source_records
from analysis_pipeline.scripts.screening_policy_dependency_refinement import apply_latest, companion
from analysis_pipeline.scripts.screening_transition_objective_refinement import apply_refinement
from experiments.first_opt_screening_dynamics.configuration import load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import owned, record


PROFILE_R0 = 4
PROFILE_PHASES = (("first_opt", "first"), ("buffer_screening", "second_under_buffer"))
SUMMARY_PHASES = ("first_opt_first", "buffer_second")
TRANSITION_REFINEMENT = "objective_threshold_ray_multistart_refinement"


def _raw_profiles(path, objective, r0_index, total_indices, age_labels):
    columns = [
        "objective", "r0_index", "total_index", "pathway", "phase",
        "age_index", "age_group", "cumulative_infection_fraction",
    ]
    chunks = []
    for chunk in pd.read_csv(path, usecols=columns, chunksize=200_000):
        chunks.append(chunk.loc[chunk["objective"].eq(objective) & chunk["r0_index"].eq(r0_index)])
    table = pd.concat(chunks, ignore_index=True).set_index(["pathway", "phase", "total_index", "age_index"])
    phases = pd.MultiIndex.from_tuples(PROFILE_PHASES)
    table = table.loc[table.index.droplevel(["total_index", "age_index"]).isin(phases)]
    expected = pd.MultiIndex.from_tuples(
        [(pathway, phase, total, age) for pathway, phase in PROFILE_PHASES
         for total in total_indices for age in range(len(age_labels))],
        names=table.index.names,
    )
    if not table.index.is_unique or len(table) != len(expected) or not expected.isin(table.index).all():
        raise ValueError(f"{path} lacks the two complete terminal age profiles")
    table = table.reindex(expected)
    if not np.array_equal(table["age_group"].to_numpy(), np.tile(age_labels, len(PROFILE_PHASES) * len(total_indices))):
        raise ValueError(f"{path} age groups do not match the model's age ordering")
    return table["cumulative_infection_fraction"].to_numpy().reshape(len(PROFILE_PHASES), len(total_indices), len(age_labels))


def _check_profiles(cumulative, rows, objective_weights):
    if not np.isfinite(cumulative).all() or np.any((cumulative < 0) | (cumulative > 1)):
        raise ValueError("terminal age-specific cumulative infections must be in [0, 1]")
    if np.any(cumulative[1] < cumulative[0] - 1e-10):
        raise ValueError("age-specific cumulative infections decrease during transitional screening")
    for metric, weights in objective_weights.items():
        columns = [f"{phase}_{metric}_normalized" for phase in SUMMARY_PHASES]
        np.testing.assert_allclose(cumulative @ weights, rows[columns].to_numpy().T, rtol=0, atol=1e-10)


def _read_cell(source, case, r0_index, total_index):
    if record(source["path"]) != source:
        raise ValueError(f"refinement checkpoint changed: {source['path']}")
    cell = json.loads(owned(source["path"]).read_text(encoding="utf-8"))
    if (cell["case"], cell["r0_index"], cell["total_index"], cell["adopted"]) != (case, r0_index, total_index, True):
        raise ValueError(f"wrong refinement checkpoint: {source['path']}")
    return cell


def load_screening_profiles(version, suffix, objective):
    """Return the curated summary, onset grid and both R0=4 susceptibility profiles."""
    if (version, suffix, objective) not in CASES:
        raise ValueError("unsupported curated screening case")
    case = f"{version}_{suffix}"
    root = heatmap.RESULT_ROOT.with_name(version)
    config = heatmap.CONFIG_PATH.with_name(f"first_opt_screening_dynamics_{version}.json")
    sources = _source_records(root, config)
    base, metadata = heatmap._checked_inputs(objective, apply_refinement=False, result_root=root, config_path=config)
    for item in metadata["inputs"]:
        source = {key: item[key] for key in ("path", "bytes", "sha256")}
        if record(source["path"]) != source:
            raise ValueError(f"model input differs from the validated run: {source['path']}")
        sources.append(source)
    age_path = root / "age_distributions.csv.gz"
    age_record = {key: metadata["artifacts"]["age_distributions"][key] for key in ("path", "bytes", "sha256")}
    if record(age_path) != age_record:
        raise ValueError(f"age distribution differs from the validated run: {age_path}")
    context = build_experiment_context(load_settings(config), PROFILE_R0)
    ages = tuple(context.mixing.age_labels)
    profile_rows = base.loc[base["r0"].eq(PROFILE_R0)]
    r0_index, = profile_rows["r0_index"].unique()
    indices = profile_rows["total_index"].to_numpy(dtype=int)
    cumulative = _raw_profiles(age_path, objective, r0_index, indices, ages)
    _check_profiles(cumulative, profile_rows, context.objective_weights)

    rows, refinement = apply_refinement(base, case)
    revision = owned(refinement["revision_path"])
    sources.extend([*refinement["artifacts"], record(revision / "run_metadata.json"), record(revision / "validation.json")])
    manifest = json.loads((revision / "cell_manifest.json").read_text(encoding="utf-8"))
    cells = {Path(item["path"]).name: item for item in manifest}
    if len(cells) != len(manifest):
        raise ValueError("duplicate checkpoint names in the objective refinement")
    refined_rows = rows.loc[rows["r0_index"].eq(r0_index)]
    for total_index in refined_rows.loc[refined_rows["buffer_method"].eq(TRANSITION_REFINEMENT), "total_index"]:
        source = cells[f"r{r0_index:03d}_i{total_index:03d}.json"]
        cell = _read_cell(source, case, r0_index, total_index)
        np.testing.assert_allclose(cumulative[0, total_index], cell["first_by_age"], rtol=0, atol=1e-10)
        cumulative[1, total_index] = cell["second_by_age"]
        sources.append(source)

    if case in ("v5_c", "v6_d") and companion(case).is_dir():
        folder = companion(case)
        rows, latest = apply_latest(rows, case)
        sources.extend([record(folder / "run_metadata.json"), record(folder / "validation.json")])
        sources.extend(latest[key] for key in ("manifest", "summary", "independent_review", "source_request"))
        manifest = json.loads((folder / "cell_manifest.json").read_text(encoding="utf-8"))
        for entry in manifest:
            if entry["r0_index"] != r0_index:
                continue
            total_index, source = entry["total_index"], entry["raw"]
            cell = _read_cell(source, case, r0_index, total_index)
            cumulative[0, total_index] = cell["first_by_age"]
            if cell["transition"] is not None:
                cumulative[1, total_index] = cell["transition"]["second_by_age"]
            sources.append(source)

    _check_profiles(cumulative, rows.loc[rows["r0_index"].eq(r0_index)], context.objective_weights)
    allocations = rows[[f"first_opt_screening_{band}" for band in heatmap.SCREENING_BANDS]].to_numpy(dtype=float)
    onset_grid = heatmap._screened_onset_r0(rows, allocations, config_path=config)
    unique_sources = {item["path"]: item for item in sources}
    return rows, onset_grid, 100 * (1 - cumulative), ages, list(unique_sources.values())
