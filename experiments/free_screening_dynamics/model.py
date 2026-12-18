"""United States inputs and two-terminal-state screening evaluation."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from typing import Callable

import numpy as np
from numpy.typing import NDArray

from src.data_loaders import EXPECTED_AGE_LABELS, AgeRegionMixingInputs, load_age_region_mixing_inputs
from src.epidemiology import effective_reproduction_number, weibull_survival
from src.final_state import EpidemicState, FinalStateParameters, epidemic_state_from_model, final_state_parameters_from_model, predict_final_state_sequence
from src.models import AgeRegionScreeningModel

from .configuration import ExperimentSettings, OBJECTIVES


PHASES = ("first", "second")


def _immutable(value) -> NDArray[np.float64]:
    array = np.asarray(value, dtype=float).copy()
    array.setflags(write=False)
    return array


def _immutable_int(value) -> NDArray[np.int64]:
    array = np.asarray(value, dtype=np.int64).copy()
    array.setflags(write=False)
    return array


@dataclass(frozen=True)
class ExperimentContext:
    mixing: AgeRegionMixingInputs
    model: AgeRegionScreeningModel
    initial_state: EpidemicState
    open_parameters: FinalStateParameters
    population_counts: NDArray[np.float64]
    population_weights: NDArray[np.float64]
    ifr: NDArray[np.float64]
    yll_per_infection: NDArray[np.float64]
    objective_weights: dict[str, NDArray[np.float64]]
    screening_group_labels: tuple[str, ...]
    model_age_to_screening_group: NDArray[np.int64]
    screening_resource_weights: NDArray[np.float64]
    screening_weibull_shape: float
    screening_weibull_scale_days: float
    target_r0: float
    achieved_r0: float
    reference_r0_at_k1: float
    transmission_scale: float

    @property
    def total_population(self) -> float:
        return float(self.population_counts.sum())


@dataclass(frozen=True)
class PolicyEvaluation:
    screening_rates: NDArray[np.float64]
    cumulative_states: tuple[NDArray[np.float64], NDArray[np.float64]]
    normalized_totals: dict[str, tuple[float, float]]
    absolute_totals: dict[str, tuple[float, float]]

    def phase_payload(self, context: ExperimentContext, phase_index: int) -> dict:
        cumulative = self.cumulative_states[phase_index]
        infections = context.population_counts * cumulative
        deaths = infections * context.ifr
        yll = infections * context.yll_per_infection
        return {
            "cumulative_infection_fraction_by_age": cumulative.tolist(),
            "cumulative_infections_by_age": infections.tolist(),
            "expected_deaths_by_age": deaths.tolist(),
            "expected_yll_by_age": yll.tolist(),
            "normalized_totals": {objective: self.normalized_totals[objective][phase_index] for objective in OBJECTIVES},
            "absolute_totals": {objective: self.absolute_totals[objective][phase_index] for objective in OBJECTIVES},
        }

    def as_dict(self, context: ExperimentContext) -> dict:
        return {
            "screening_rates": self.screening_rates.tolist(),
            "screening_total": float(context.screening_resource_weights @ self.screening_rates),
            "phases": {phase: self.phase_payload(context, index) for index, phase in enumerate(PHASES)},
        }


class PolicyEvaluator:
    """Evaluate screening in phase one and its complete withdrawal in phase two."""

    def __init__(self, context: ExperimentContext, settings: ExperimentSettings) -> None:
        self.context = context
        self.bounds = np.asarray(settings.screening.bounds, dtype=float)
        self.search_ctol = settings.model.search_ctol
        self.strict_ctol = settings.model.strict_ctol
        self.max_iterations = settings.model.max_final_state_iterations
        if self.bounds.shape != (4, 2):
            raise ValueError("screening bounds must contain four lower/upper pairs")
        if np.any(np.asarray(context.open_parameters.memory_term, dtype=float) != 0.0):
            raise ValueError("open final-state parameters must carry explicit zero infection-age memory")
        self._cache: dict[tuple[bytes, float], PolicyEvaluation] = {}

    def evaluate(self, screening_rates, *, strict: bool = False) -> PolicyEvaluation:
        policy = np.asarray(screening_rates, dtype=float).reshape(-1)
        if policy.shape != (4,) or np.any(~np.isfinite(policy)) or np.any(policy < self.bounds[:, 0]) or np.any(policy > self.bounds[:, 1]):
            raise ValueError("screening_rates must be a finite four-variable vector in [0, 1]")
        ctol = self.strict_ctol if strict else self.search_ctol
        key = (policy.tobytes(), ctol)
        if key in self._cache:
            return self._cache[key]

        screened_parameters = self.context.open_parameters.updated(effective_infectiousness=self.context.model.effective_infectiousness_for_screening(policy))
        prediction = predict_final_state_sequence(
            self.context.initial_state,
            (screened_parameters, self.context.open_parameters),
            ctol=ctol,
            max_iter=self.max_iterations,
        )
        cumulative = tuple(np.asarray(state, dtype=float).reshape(-1).copy() for state in prediction.cumulative)
        if len(cumulative) != 2 or any(state.shape != self.context.population_counts.shape for state in cumulative):
            raise RuntimeError("policy evaluation must return two eight-age cumulative states")
        tolerance = 64.0 * np.finfo(float).eps
        if np.any(cumulative[0] < -tolerance) or np.any(cumulative[1] < cumulative[0] - tolerance) or np.any(cumulative[1] > 1.0 + tolerance):
            raise RuntimeError("policy evaluation returned invalid cumulative terminal states")
        cumulative = tuple(np.clip(state, 0.0, 1.0) for state in cumulative)
        normalized = {objective: tuple(float(weights @ state) for state in cumulative) for objective, weights in self.context.objective_weights.items()}
        absolute = {objective: tuple(self.context.total_population * value for value in values) for objective, values in normalized.items()}
        result = PolicyEvaluation(policy.copy(), (cumulative[0], cumulative[1]), normalized, absolute)
        self._cache[key] = result
        return result

    def objective(self, objective: str, phase: str, *, strict: bool = False) -> Callable[[NDArray[np.float64]], float]:
        if objective not in OBJECTIVES:
            raise ValueError(f"unknown objective: {objective}")
        if phase not in PHASES:
            raise ValueError(f"unknown phase: {phase}")
        phase_index = PHASES.index(phase)
        return lambda screening_rates: self.evaluate(screening_rates, strict=strict).normalized_totals[objective][phase_index]


def _load_risk_arrays(path, mixing: AgeRegionMixingInputs) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    required = {"region_code", "age_group", "population_count", "ifr_fraction", "expected_yll_per_infection_years"}
    rows: dict[str, dict[str, str]] = {}
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"risk-weight CSV is missing columns: {sorted(required.difference(reader.fieldnames or ()))}")
        for row in reader:
            if str(row["region_code"]).strip().zfill(3) != mixing.region_code:
                continue
            age = str(row["age_group"]).strip()
            if age in rows:
                raise ValueError(f"duplicate risk row for {mixing.region_code}/{age}")
            rows[age] = row
    if set(rows) != set(mixing.age_labels):
        raise ValueError("risk weights do not contain the selected region's eight age groups in model order")
    population = np.array([float(rows[age]["population_count"]) for age in mixing.age_labels])
    if not np.allclose(population, mixing.population_counts, rtol=1e-12, atol=0.5):
        raise ValueError("risk and contact datasets have inconsistent population counts")
    ifr = np.array([float(rows[age]["ifr_fraction"]) for age in mixing.age_labels])
    yll = np.array([float(rows[age]["expected_yll_per_infection_years"]) for age in mixing.age_labels])
    if np.any(~np.isfinite(ifr)) or np.any((ifr < 0.0) | (ifr > 1.0)) or np.any(~np.isfinite(yll)) or np.any(yll < 0.0):
        raise ValueError("risk weights must be finite and non-negative; IFR must not exceed one")
    return _immutable(ifr), _immutable(yll)


def _open_r0(model: AgeRegionScreeningModel) -> float:
    return effective_reproduction_number(np.ones(model.n_groups), model.transmission_matrix, model.effective_infectiousness)


def _screening_unit_survival(settings: ExperimentSettings) -> NDArray[np.float64]:
    survival = weibull_survival(
        settings.screening.weibull_shape,
        settings.screening.weibull_scale_days,
        n_steps=settings.model.survival_steps,
        step_size=settings.model.time_step_days,
    )
    # The configured Weibull profile can underflow to exact zero in its
    # numerically irrelevant far tail. Keep a positive floor so
    # q(tau) ** intensity stays continuous as intensity approaches zero.
    return np.maximum(survival, np.finfo(float).tiny)


def _model(mixing: AgeRegionMixingInputs, settings: ExperimentSettings, transmission_scale: float, survival) -> AgeRegionScreeningModel:
    return AgeRegionScreeningModel(
        i0=settings.model.initial_infection,
        contact_rates_by_setting=mixing.contact_rates_by_setting,
        population_counts=mixing.population_counts,
        age_labels=mixing.age_labels,
        region_name=mixing.region_name,
        k=transmission_scale,
        srv_inf=survival,
        srv_rem=survival,
        srv_screening_unit=_screening_unit_survival(settings),
    )


def build_experiment_context(settings: ExperimentSettings, target_r0: float) -> ExperimentContext:
    """Load United States inputs and calibrate the unscreened model to one R0."""
    mixing = load_age_region_mixing_inputs(settings.input_paths["mixing_dataset"], settings.region_code, contact_variant=settings.contact_variant)
    if mixing.age_labels != EXPECTED_AGE_LABELS:
        raise ValueError(f"the formal experiment requires age groups {EXPECTED_AGE_LABELS}")
    if tuple(mixing.setting_names) != ("home", "school", "work", "other"):
        raise ValueError("the formal experiment requires home/school/work/other contact matrices")
    if not np.isfinite(target_r0) or target_r0 <= 0.0:
        raise ValueError("target_r0 must be finite and positive")

    survival = weibull_survival(
        settings.model.weibull_shape,
        settings.model.weibull_scale_days,
        n_steps=settings.model.survival_steps,
        step_size=settings.model.time_step_days,
    )
    ifr, yll = _load_risk_arrays(settings.input_paths["risk_weights"], mixing)
    reference_model = _model(mixing, settings, 1.0, survival)
    reference_r0 = _open_r0(reference_model)
    scale = float(target_r0) / reference_r0
    model = _model(mixing, settings, scale, survival)
    achieved_r0 = _open_r0(model)
    if not np.isclose(achieved_r0, target_r0, rtol=1e-10, atol=1e-10):
        raise RuntimeError(f"R0 calibration failed: target={target_r0}, achieved={achieved_r0}")

    group_labels = tuple(model.screening_group_labels)
    model_age_to_group = _immutable_int(model.screening_group_index)
    if group_labels != settings.screening.group_labels or tuple(model_age_to_group) != settings.screening.model_age_to_screening_group:
        raise RuntimeError("configured screening groups do not match AgeRegionScreeningModel")
    population_counts = _immutable(mixing.population_counts)
    population_weights = _immutable(mixing.populations)
    screening_resource_weights = _immutable(np.bincount(model_age_to_group, weights=population_weights, minlength=len(group_labels)))
    objective_weights = {
        "cumulative_infections": population_weights,
        "deaths": _immutable(population_weights * ifr),
        "yll": _immutable(population_weights * yll),
    }
    initial_state = epidemic_state_from_model(model)
    open_parameters = final_state_parameters_from_model(model, memory_term=np.zeros(model.n_groups, dtype=float))
    return ExperimentContext(
        mixing=mixing,
        model=model,
        initial_state=initial_state,
        open_parameters=open_parameters,
        population_counts=population_counts,
        population_weights=population_weights,
        ifr=ifr,
        yll_per_infection=yll,
        objective_weights=objective_weights,
        screening_group_labels=group_labels,
        model_age_to_screening_group=model_age_to_group,
        screening_resource_weights=screening_resource_weights,
        screening_weibull_shape=settings.screening.weibull_shape,
        screening_weibull_scale_days=settings.screening.weibull_scale_days,
        target_r0=float(target_r0),
        achieved_r0=float(achieved_r0),
        reference_r0_at_k1=float(reference_r0),
        transmission_scale=scale,
    )


__all__ = ["ExperimentContext", "PHASES", "PolicyEvaluation", "PolicyEvaluator", "build_experiment_context"]
