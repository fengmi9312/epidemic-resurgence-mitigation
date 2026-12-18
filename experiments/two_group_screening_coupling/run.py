"""Evaluate the full two-group v6 screening landscape across contact couplings."""

from __future__ import annotations

import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.screening_transition_examples.run import owned, record, write_json
from src.final_state import EpidemicState, FinalStateParameters, predict_final_state_sequence

from .model import AGE_PARTITIONS, COUPLINGS, DEFAULT_R0, SUPPORTED_R0, build_cases, run_version


LEVELS = np.linspace(0.0, 1.0, 101)
OBJECTIVES = {"cumulative_infections": "final_infections", "deaths": "final_deaths"}
RESIDUAL_LIMIT = 1e-9


def radius(matrix):
    """Perron eigenvalue for one or more nonnegative two-by-two matrices."""
    a, b = matrix[..., 0, 0], matrix[..., 0, 1]
    c, d = matrix[..., 1, 0], matrix[..., 1, 1]
    return .5 * (a + d + np.sqrt((a - d)**2 + 4 * b * c))


def independent_check(state, open_parameters, effective, on, final, ctol, max_iter):
    """At zero coupling, reconcile both phases against the scalar model."""
    for age in range(2):
        group = slice(age, age + 1)
        scalar_state = EpidemicState(state.total[group], state.susceptible[group], state.removed[group])
        scalar_open = FinalStateParameters(
            open_parameters.transmission_matrix[group, group], open_parameters.effective_infectiousness[group],
            open_parameters.memory_term[group],
        )
        expected = np.asarray([
            [values[0] for values in predict_final_state_sequence(
                scalar_state, (scalar_open.updated(effective_infectiousness=e[age:age + 1]), scalar_open),
                ctol=ctol, max_iter=max_iter,
            ).cumulative]
            for e in effective
        ])
        actual = np.column_stack((on[..., age].take(0, axis=1 - age), final[..., age].take(0, axis=1 - age)))
        np.testing.assert_allclose(actual, expected, atol=2e-9, rtol=0)
        for phase in (on, final):
            np.testing.assert_allclose(phase[..., age], np.broadcast_to(
                np.expand_dims(phase[..., age].take(0, axis=1 - age), axis=1 - age), phase.shape[:2]
            ), atol=2e-9, rtol=0)


def evaluate_coupling(arguments):
    coupling, initial, opened, effective, weights, group_ifr, ctol, max_iter, expected_r0, age_columns = arguments
    grid_size = len(LEVELS)
    rates, rate2 = np.meshgrid(LEVELS, LEVELS, indexing="ij")
    infectiousness = np.stack(
        tuple(np.broadcast_to(values, (grid_size, grid_size)) for values in (effective[:, 0, None], effective[None, :, 1])),
        axis=-1,
    )
    cumulative = np.empty((grid_size, grid_size, 2, 2))
    for i, j in np.ndindex(grid_size, grid_size):
        screened = opened.updated(effective_infectiousness=infectiousness[i, j])
        result = predict_final_state_sequence(initial, (screened, opened), ctol=ctol, max_iter=max_iter)
        cumulative[i, j] = result.cumulative
    on, final = cumulative[:, :, 0], cumulative[:, :, 1]

    transmission = opened.transmission_matrix
    unscreened = transmission * opened.effective_infectiousness[None, :]
    under_screening = transmission[None, None, :, :] * infectiousness[..., None, :]
    initial_cumulative = initial.total - initial.susceptible
    on_force = np.einsum("...ab,...b->...a", under_screening, on - initial.removed) + transmission @ opened.memory_term
    post_force = np.einsum("ab,...b->...a", unscreened, final - on)
    on_residual = np.max(np.abs(on - (initial_cumulative - initial.susceptible * np.expm1(-on_force))))
    post_residual = np.max(np.abs(final - (on - (initial.total - on) * np.expm1(-post_force))))
    post_reff = radius((initial.total - on)[..., :, None] * unscreened)
    terminal_reff = radius((initial.total - final)[..., :, None] * unscreened)
    onset_r0 = radius(initial.total[:, None] * under_screening)

    if (
        not np.isfinite(cumulative).all()
        or float(max(on_residual, post_residual)) > RESIDUAL_LIMIT
        or np.any(on < initial_cumulative - 1e-10)
        or np.any(final < on - 1e-10)
        or np.any(final > initial.total + 1e-10)
        or not np.isclose(onset_r0[0, 0], expected_r0, rtol=0, atol=1e-10)
        or np.max(terminal_reff) > 1 + 1e-8
        or not np.allclose(final[post_reff <= 1], on[post_reff <= 1], atol=1e-10, rtol=0)
    ):
        raise ValueError(f"phase endpoints fail scientific validation at coupling {coupling}")
    np.testing.assert_allclose(final[0, 0], on[0, 0], rtol=0, atol=1e-10)
    if coupling == 0:
        np.testing.assert_array_equal(transmission - np.diag(np.diag(transmission)), 0)
        independent_check(initial, opened, effective, on, final, ctol, max_iter)

    infection_weights = np.asarray(weights)
    death_weights = infection_weights * np.asarray(group_ifr)
    younger, older = age_columns
    frame = pd.DataFrame({
        "coupling": coupling, f"u_{younger}": rates.ravel(), f"u_{older}": rate2.ravel(),
        "screening_total": (rates * infection_weights[0] + rate2 * infection_weights[1]).ravel(),
        "onset_r0": onset_r0.ravel(), "post_withdrawal_reff": post_reff.ravel(), "terminal_reff": terminal_reff.ravel(),
        f"on_infections_{younger}": on[..., 0].ravel(), f"on_infections_{older}": on[..., 1].ravel(),
        f"final_infections_{younger}": final[..., 0].ravel(), f"final_infections_{older}": final[..., 1].ravel(),
        "on_infections": (on @ infection_weights).ravel(), "final_infections": (final @ infection_weights).ravel(),
        "on_deaths": (on @ death_weights).ravel(), "final_deaths": (final @ death_weights).ravel(),
    })
    return frame, {"coupling": coupling, "rows": len(frame), "open_r0": float(onset_r0[0, 0]),
                   "on_residual": float(on_residual), "final_residual": float(post_residual),
                   "maximum_terminal_reff": float(terminal_reff.max())}


def publish_json(path, payload, *, producer_fields=()):
    if path.exists():
        previous = json.loads(path.read_text(encoding="utf-8"))
        # Preserve the provenance of an existing, identical result.
        if ({key: val for key, val in previous.items() if key not in producer_fields}
                != {key: val for key, val in payload.items() if key not in producer_fields}):
            raise FileExistsError(f"existing experiment record differs: {path}")
    else:
        write_json(path, payload)


def run(workers, age_cutoff=40, target_r0=DEFAULT_R0, couplings=COUPLINGS):
    partition = AGE_PARTITIONS[age_cutoff]
    axes = tuple(f"u_{group}" for group in partition.columns)
    output = owned(f"outputs/two_group_screening_coupling/{run_version(age_cutoff, target_r0, couplings)}")
    landscape = owned(output / "landscape.csv.gz")
    metadata_path = owned(output / "metadata.json")
    validation_path = owned(output / "validation.json")
    parameters, cases = build_cases(age_cutoff, target_r0, couplings)
    effective = np.array([cases[0].screening_effective((u, u)) for u in LEVELS])
    np.testing.assert_allclose(effective[0], cases[0].open_parameters.effective_infectiousness, rtol=0, atol=1e-12)
    np.testing.assert_allclose(cases[0].screening_effective((LEVELS[17], LEVELS[88])),
                               [effective[17, 0], effective[88, 1]], rtol=0, atol=1e-12)
    r0 = float(parameters["r0"])
    arguments = [
        (case.coupling, case.initial_state, case.open_parameters, effective, parameters["population_weights"],
         parameters["group_ifr"], parameters["strict_ctol"], parameters["max_final_state_iterations"], r0, partition.columns)
        for case in cases
    ]
    outcomes = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(cases))) as pool:
        submitted = {pool.submit(evaluate_coupling, args): args[0] for args in arguments}
        for future in as_completed(submitted):
            coupling = submitted[future]
            outcomes[coupling] = future.result()
            print(f"Validated {len(outcomes[coupling][0]):,} policies at coupling {coupling:g}.", flush=True)
    couplings = [float(case.coupling) for case in cases]
    frame = pd.concat([outcomes[coupling][0] for coupling in couplings], ignore_index=True)
    expected = len(couplings) * len(LEVELS)**2
    if len(frame) != expected or frame.duplicated(["coupling", *axes]).any():
        raise ValueError("the coupling grids have missing or repeated policies")
    minima = []
    for coupling in couplings:
        grid = outcomes[coupling][0]
        for objective, field in OBJECTIVES.items():
            row = grid.loc[grid[field].idxmin()]
            minima.append({"coupling": coupling, "objective": objective, axes[0]: float(row[axes[0]]),
                           axes[1]: float(row[axes[1]]), "value": float(row[field]),
                           "post_withdrawal_reff": float(row["post_withdrawal_reff"])})

    inputs = parameters["source_records"]
    if any(record(item["path"]) != item for item in inputs):
        raise ValueError("an accepted population, contact or v6 parameter source changed")
    output.mkdir(parents=True, exist_ok=True)
    contents = gzip.compress(frame.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    if landscape.exists():
        if landscape.read_bytes() != contents:
            raise FileExistsError("existing two-group landscape differs")
    else:
        pending = owned(landscape.with_suffix(".gz.tmp"))
        with pending.open("xb") as stream:
            stream.write(contents)
        pending.replace(owned(landscape))
    metadata = {
        **parameters, "screening_levels": LEVELS.tolist(),
        "effective_infectiousness_by_screening_level": effective.tolist(),
        "case_parameters": [
            {"coupling": case.coupling, "contact_matrix": case.contact_matrix.tolist(),
             "transmission_scale": case.transmission_scale,
             "open_next_generation_matrix": (
                 case.open_parameters.transmission_matrix * case.open_parameters.effective_infectiousness[None, :]
             ).tolist()}
            for case in cases
        ],
        "phase_contract": "v6 terminal screening with the original initial seed, then complete withdrawal with infinitesimal reintroduction in each group",
        "burden_units": "cumulative infections and deaths per total population, including the initial seed",
        "runner": record(Path(__file__).resolve()),
        "model_builder": record(Path(__file__).with_name("model.py")),
    }
    publish_json(metadata_path, metadata, producer_fields=("runner", "model_builder"))
    validation = {
        "status": "valid", "error_count": 0, "rows": expected, "grid_points_per_axis": len(LEVELS),
        "target_r0": r0, "couplings": couplings, "age_groups": list(partition.labels), "minima": minima,
        "case_checks": [outcomes[coupling][1] for coupling in couplings],
        "zero_coupling_scalar_check": "passed" if 0.0 in couplings else "not_applicable",
        "files": {path.name: record(path) for path in (landscape, metadata_path)},
    }
    publish_json(validation_path, validation)
    print(f"Validated and saved {expected:,} policies for both objectives at {landscape}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--age-cutoff", type=int, choices=sorted(AGE_PARTITIONS), default=40)
    parser.add_argument("--r0", type=float, choices=SUPPORTED_R0, default=DEFAULT_R0)
    parser.add_argument("--couplings", type=float, nargs="+", default=COUPLINGS, metavar="K",
                        help="five or six distinct contact coupling coefficients")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    options = parser.parse_args()
    if options.workers < 1:
        parser.error("--workers must be positive")
    run(options.workers, options.age_cutoff, options.r0, tuple(options.couplings))
