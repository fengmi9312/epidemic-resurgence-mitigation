"""Load the formal fixed-total closure slices and their saved age endpoints."""

import numpy as np
import pandas as pd

from analysis_pipeline.scripts import plot_closure_vaccination_transition_panels as closure


PROFILE_R0 = 4
PHASES = (("first_opt", "first"), ("buffer_closure", "second_under_buffer"))


def load_closure_profiles():
    data, metadata, mixing, sources = closure._checked_inputs()
    age_path = closure.RESULT_ROOT / "age_distributions.csv.gz"
    age_receipt = metadata["artifacts"]["age_distributions"]
    age_record = next(item for item in sources if item["path"] == age_path.relative_to(closure.layout.ROOT).as_posix())
    if not all(age_receipt[key] == age_record[key] for key in ("path", "bytes", "sha256")) or age_receipt["rows"] != len(data) * 5 * len(mixing.age_labels):
        raise ValueError("closure age table differs from its validated metadata")

    labels = tuple(mixing.age_labels)
    indices = np.arange(closure.layout.GRID_SIZE)
    ages = np.arange(len(labels))
    columns = ["objective", "r0", "r0_index", "total_index", "pathway", "phase", "age_index", "age_group",
               "population_count", "cumulative_infection_fraction", "expected_deaths", "expected_yll"]
    selected_chunks = []
    for chunk in pd.read_csv(age_path, usecols=columns, chunksize=200_000):
        selected_chunks.append(chunk.loc[chunk["r0"].eq(PROFILE_R0) & chunk["objective"].isin(objective for _, objective in closure.CASES)])
    age_rows = pd.concat(selected_chunks, ignore_index=True)
    keys = ["total_index", "age_index"]
    roster = pd.MultiIndex.from_product((indices, ages), names=keys)
    age_shape = (len(indices), len(ages))
    for suffix, objective in closure.CASES:
        rows = data.loc[data["objective"].eq(objective)].sort_values(["total_index", "r0_index"])
        panels = closure._panels(rows, metadata, mixing, objective)
        r0_slice = rows.loc[rows["r0"].eq(PROFILE_R0)]
        r0_index, = r0_slice["r0_index"].unique()
        if not np.array_equal(r0_slice["total_index"], indices):
            raise ValueError("closure R0=4 does not cover the full intervention grid")

        cumulative = []
        for (pathway, phase), summary_prefix in zip(PHASES, ("first_opt_first", "buffer_second"), strict=True):
            phase_rows = age_rows.loc[
                age_rows["objective"].eq(objective) & age_rows["pathway"].eq(pathway) & age_rows["phase"].eq(phase)
            ].set_index(keys).sort_index()
            if not phase_rows.index.equals(roster) or not phase_rows["r0_index"].eq(r0_index).all():
                raise ValueError(f"closure {objective} {phase} age endpoints have missing or unexpected coordinates")
            if not np.array_equal(phase_rows["age_group"].to_numpy(), np.tile(labels, len(indices))):
                raise ValueError("closure age endpoint labels differ from the contact input")
            if not np.array_equal(phase_rows["population_count"].to_numpy().reshape(age_shape),
                                  np.broadcast_to(mixing.population_counts, age_shape)):
                raise ValueError("closure age endpoint populations differ from the contact input")

            infections = phase_rows["cumulative_infection_fraction"].to_numpy().reshape(age_shape)
            if not np.isfinite(infections).all() or np.any((infections < 0) | (infections > 1)):
                raise ValueError("closure endpoint infection fractions must be in [0, 1]")
            np.testing.assert_allclose(infections @ mixing.populations,
                                       r0_slice[f"{summary_prefix}_cumulative_infections_normalized"], rtol=0, atol=1e-10)
            for field, metric in (("expected_deaths", "deaths"), ("expected_yll", "yll")):
                values = phase_rows[field].to_numpy().reshape(age_shape).sum(axis=1) / mixing.population_counts.sum()
                np.testing.assert_allclose(values, r0_slice[f"{summary_prefix}_{metric}_normalized"], rtol=0, atol=1e-10)
            cumulative.append(infections)
        if np.any(cumulative[1] < cumulative[0] - 1e-10):
            raise ValueError(f"closure {objective} age infections decrease after initial intervention")
        yield suffix, objective, rows, panels["onset_r0"], 100 * (1 - np.stack(cumulative)), labels, sources
