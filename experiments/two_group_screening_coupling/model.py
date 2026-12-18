"""Build two-age United States final-state cases using the v6 screening response."""

from dataclasses import dataclass
from functools import partial
from typing import Callable
import json

import numpy as np
from numpy.typing import ArrayLike, NDArray

from experiments.free_screening_dynamics.configuration import PROJECT_ROOT, ExperimentSettings, load_settings
from experiments.free_screening_dynamics.model import build_experiment_context
from experiments.screening_transition_examples.run import record
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, FinalStateParameters
from src.models import AgeRegionScreeningModel


COUPLINGS = (1.0, 0.8, 0.6, 0.4, 0.2, 0.0)
DEFAULT_R0 = 3.0
SUPPORTED_R0 = (DEFAULT_R0, 4.0)
CONFIG = PROJECT_ROOT / "config/experiments/free_screening_dynamics_v6.json"


@dataclass(frozen=True)
class AgePartition:
    younger_bin_count: int
    labels: tuple[str, str]
    columns: tuple[str, str]
    output_version: str


AGE_PARTITIONS = {
    40: AgePartition(4, ("0–39", "40+"), ("0_39", "40_plus"), "v1"),
    30: AgePartition(3, ("0–29", "30+"), ("0_29", "30_plus"), "v1_age30"),
}


def coupling_variant(couplings: tuple[float, ...]) -> str:
    if len(couplings) not in (5, 6) or len(set(couplings)) != len(couplings) or any(not 0 <= value <= 1 for value in couplings):
        raise ValueError("pass five or six distinct coupling coefficients between 0 and 1")
    if tuple(couplings) == COUPLINGS:
        return ""
    values = (str(float(value or 0)).removesuffix(".0") for value in couplings)
    return "k_" + "_".join(values)


def run_version(age_cutoff: int, target_r0: float, couplings: tuple[float, ...] = COUPLINGS) -> str:
    if target_r0 not in SUPPORTED_R0:
        raise ValueError(f"target R0 must be one of {SUPPORTED_R0}")
    version = AGE_PARTITIONS[age_cutoff].output_version
    if target_r0 != DEFAULT_R0:
        version = f"{version}_r0_{target_r0:g}"
    variant = coupling_variant(couplings)
    return f"{version}_{variant}" if variant else version


@dataclass(frozen=True)
class CouplingCase:
    coupling: float
    contact_matrix: NDArray[np.float64]
    transmission_scale: float
    initial_state: EpidemicState
    open_parameters: FinalStateParameters
    screening_effective: Callable[[ArrayLike], NDArray[np.float64]]


def _validated_sources(settings: ExperimentSettings) -> list[dict]:
    root = settings.output_root
    metadata_path = root / settings.metadata_filename
    validation_path = root / settings.validation_filename
    with metadata_path.open(encoding="utf-8") as stream:
        metadata = json.load(stream)
    with validation_path.open(encoding="utf-8") as stream:
        validation = json.load(stream)
    config_record = record(CONFIG)
    if (
        (metadata["study"], metadata["version"]) != ("free_screening_dynamics", "v6")
        or metadata["status"] not in ("complete", "complete_with_warnings")
        or validation["status"] not in ("valid", "valid_with_warnings")
        or validation["error_count"] != 0
        or metadata["config_sha256"] != config_record["sha256"]
        or validation["config_sha256"] != config_record["sha256"]
        or validation["code_sha256"] != metadata["code_sha256"]
    ):
        raise ValueError("v6 configuration and input provenance differ from the accepted free-screening run")
    inputs = {item["name"]: item for item in metadata["inputs"]}
    sources = [config_record, record(metadata_path), record(validation_path)]
    for name, path in sorted(settings.input_paths.items()):
        source = record(path)
        if inputs[name] != {"name": name, **source}:
            raise ValueError(f"v6 input differs from the accepted run: {name}")
        sources.append(source)
    return sources


def _screening_effective(model: AgeRegionScreeningModel, rates: ArrayLike) -> NDArray[np.float64]:
    rates = np.asarray(rates, dtype=float)
    if rates.shape != (2,):
        raise ValueError("two independently controlled screening rates are required")
    # Sample the same v6 response kernel at two independent rates. The
    # reference band's age membership is immaterial to this response.
    effective = model.effective_infectiousness_for_screening(np.repeat(rates, 2))
    return effective[::4]


def build_cases(age_cutoff: int = 40, target_r0: float = DEFAULT_R0, couplings: tuple[float, ...] = COUPLINGS) -> tuple[dict, tuple[CouplingCase, ...]]:
    """Return shared metadata and independently R0-calibrated coupling cases."""
    settings = load_settings(CONFIG)
    sources = _validated_sources(settings)
    reference = build_experiment_context(settings, target_r0)
    partition = AGE_PARTITIONS[age_cutoff]
    age_count = len(reference.population_counts)
    membership = np.repeat(np.eye(2), (partition.younger_bin_count, age_count - partition.younger_bin_count), axis=0)
    counts = membership.T @ reference.population_counts
    within_group_weights = reference.population_counts[:, None] * membership / counts
    weights = counts / counts.sum()
    ifr = within_group_weights.T @ reference.ifr
    # At nested age boundaries, population-weighted contact flows add exactly.
    contact = within_group_weights.T @ reference.mixing.total_contact_rates @ membership
    flows = counts[:, None] * contact
    np.testing.assert_allclose(flows, flows.T, rtol=1e-12, atol=1e-8)
    np.testing.assert_allclose(np.sum(flows), reference.population_counts @ reference.mixing.total_contact_rates.sum(axis=1), rtol=1e-12)
    np.testing.assert_allclose(weights @ ifr, reference.population_weights @ reference.ifr, rtol=1e-12)

    initial = reference.initial_state
    for values in (initial.total, initial.susceptible, initial.removed):
        np.testing.assert_array_equal(values, np.full(age_count, values[0]))
    representatives = [0, partition.younger_bin_count]
    initial_state = EpidemicState(initial.total[representatives], initial.susceptible[representatives], initial.removed[representatives])
    open_effective = reference.open_parameters.effective_infectiousness
    np.testing.assert_array_equal(open_effective, np.full(age_count, open_effective[0]))
    effective = open_effective[representatives]
    screening_effective = partial(_screening_effective, reference.model)
    np.testing.assert_allclose(screening_effective([0., 0.]), effective, rtol=0, atol=1e-12)
    np.testing.assert_allclose(screening_effective([1., 0.]), effective * [0.2, 1.0], rtol=1e-10)
    np.testing.assert_allclose(screening_effective([0., 1.]), effective * [1.0, 0.2], rtol=1e-10)

    cases = []
    for coupling in couplings:
        contact_matrix = contact * [[1.0, coupling], [coupling, 1.0]]
        coupled_flows = counts[:, None] * contact_matrix
        np.testing.assert_allclose(coupled_flows, coupled_flows.T, rtol=1e-12, atol=1e-8)
        # Beta scales contacts. Effective infectiousness enters the
        # reproduction calculation separately.
        scale = target_r0 / effective_reproduction_number(np.ones(2), contact_matrix, effective)
        parameters = FinalStateParameters(scale * contact_matrix, effective.copy(), np.zeros(2))
        np.testing.assert_allclose(
            effective_reproduction_number(np.ones(2), parameters.transmission_matrix, effective),
            target_r0, rtol=0, atol=1e-12,
        )
        cases.append(CouplingCase(coupling, contact_matrix, float(scale), initial_state, parameters, screening_effective))

    metadata = {
        "r0": target_r0,
        "region_code": settings.region_code,
        "screening_version": settings.version,
        "couplings": list(couplings),
        "age_labels": list(partition.labels),
        "population_counts": counts.tolist(),
        "population_weights": weights.tolist(),
        "group_ifr": ifr.tolist(),
        "baseline_contact_matrix": contact.tolist(),
        "contact_aggregation": "sum USA reciprocal per-person contacts as population-weighted flows across the eight accepted Prem/WPP groups",
        "source_records": sources,
        "strict_ctol": settings.model.strict_ctol,
        "max_final_state_iterations": settings.model.max_final_state_iterations,
    }
    return metadata, tuple(cases)
