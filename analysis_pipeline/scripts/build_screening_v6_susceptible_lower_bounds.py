"""Extract age-specific susceptible lower bounds from the v6 final-state figures."""

from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

from analysis_pipeline.scripts.plot_free_intervention_final_states import _load_validated_summary
from experiments.screening_boundary_grid.full_space import ROOT, checked, publish_json, read_json, record


RESULTS = ROOT / "outputs/free_screening_dynamics/v6"
REFERENCE = ROOT / "logs/free_screening_susceptible_ensemble/lower_bound_v1/reference_bounds.json"
OBJECTIVES = (("cumulative_infections", "c"), ("deaths", "d"))
AGE_LABELS = ("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")


def build_reference_bounds() -> dict:
    summary, summary_sha256, metadata = _load_validated_summary(RESULTS, "free_screening_dynamics", "v6")
    summary = summary.set_index(["objective", "r0_index"], verify_integrity=True)
    metadata_path = RESULTS / "run_metadata.json"
    validation_path = RESULTS / "validation.json"
    validation = read_json(validation_path)
    age_path = RESULTS / "age_distributions.csv"
    age_record = record(age_path)
    age_hash = age_record["sha256"]
    age = pd.read_csv(age_path, float_precision="round_trip")
    if (
        age_hash != metadata["artifacts"]["age_distributions"]["sha256"]
        or age_hash != validation["artifacts"]["age_distributions"]["sha256"]
        or len(age) != metadata["artifacts"]["age_distribution_rows"]
        or len(age) != validation["artifacts"]["age_distributions"]["rows"]
    ):
        raise ValueError("age-distribution aggregate differs from the v6 validation receipts")

    contact, = (item for item in metadata["inputs"] if item["name"] == "mixing_dataset")
    contact_record = record(ROOT / contact["path"])
    if contact_record != {key: contact[key] for key in contact_record}:
        raise ValueError("contact data differ from the v6 figure inputs")
    sources = [record(RESULTS / "summary.csv"), age_record, record(metadata_path), record(validation_path), contact_record]
    terminal_age = age.loc[(age["policy"] == "second_opt") & (age["phase"] == "second")]
    cases = []
    for objective, suffix in OBJECTIVES:
        name = f"npi_off_screening_v6_{suffix}"
        figure = ROOT / "figures/plots" / name / f"{name}_final_states.png"
        with Image.open(figure) as image:
            description = image.info.get("Description", "")
        if summary_sha256 not in description or contact_record["sha256"] not in description:
            raise ValueError(f"{figure.name} provenance differs from the validated v6 data")
        sources.append(record(figure))

        for r0 in range(2, 12):
            r0_index = 10 * (r0 - 1)
            row = summary.loc[(objective, r0_index)]
            selected = terminal_age.loc[
                (terminal_age["objective"] == objective) & (terminal_age["r0_index"] == r0_index)
            ].sort_values("age_index")
            if (
                float(row["r0"]) != r0
                or not (selected["r0"] == r0).all()
                or tuple(selected["age_index"]) != tuple(range(len(AGE_LABELS)))
                or tuple(selected["age_group"]) != AGE_LABELS
            ):
                raise ValueError(f"missing or mismatched v6 ages for {objective} at R0={r0}")
            infected = selected["cumulative_infection_fraction"].to_numpy(dtype=float)
            population = selected["population_count"].to_numpy(dtype=float)
            deaths = selected["expected_deaths"].to_numpy(dtype=float)
            if (
                not np.isfinite([infected, population, deaths]).all()
                or np.any((infected < 0) | (infected > 1))
                or np.any(population <= 0)
                or np.any(deaths < 0)
            ):
                raise ValueError(f"invalid endpoint fractions for {objective} at R0={r0}")
            np.testing.assert_allclose(
                [population @ infected / population.sum(), deaths.sum() / population.sum()],
                [row["second_opt_second_cumulative_infections_normalized"], row["second_opt_second_deaths_normalized"]],
                rtol=0,
                atol=1e-13,
            )
            cell_path = RESULTS / "cells" / f"{objective}__r0_{10 * r0:03d}.json"
            cell = read_json(cell_path)
            if (
                cell["status"] != "complete" or cell["context"]["target_r0"] != r0
                or tuple(cell["context"]["age_labels"]) != AGE_LABELS or cell["result"]["objective"] != objective
            ):
                raise ValueError(f"{cell_path.name} has a different source identity")
            phase = cell["result"]["second_opt"]["evaluation"]["phases"]["second"]
            np.testing.assert_allclose(infected, phase["cumulative_infection_fraction_by_age"], rtol=0, atol=1e-14)
            sources.append(record(cell_path))
            cases.append({"objective": objective, "r0": r0, "susceptible": (1 - infected).tolist()})

    return {
        "status": "complete",
        "study": "free_screening_dynamics",
        "version": "v6",
        "policy": "second_opt",
        "phase": "second",
        "age_labels": list(AGE_LABELS),
        "source_records": sources,
        "cases": cases,
    }


def main() -> None:
    if checked(REFERENCE) != REFERENCE:
        raise ValueError(f"lower-bound receipt must stay at {REFERENCE}")
    bounds = build_reference_bounds()
    publish_json(REFERENCE, bounds)
    receipt = record(REFERENCE)
    print(f"{receipt['path']} ({len(bounds['cases'])} cases, SHA-256 {receipt['sha256']})")


if __name__ == "__main__":
    main()
