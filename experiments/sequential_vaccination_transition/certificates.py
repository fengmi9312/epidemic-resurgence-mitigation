"""Strict, target-specific vaccination-first certificates without optimization.

The initial cumulative burden is a lower bound because known burden weights
are nonnegative and cumulative infections cannot decrease. Attainment is only
asserted within the independently checked terminal/equation/metric tolerances.
A separate B-zero certificate uses uniqueness of feasible vaccination instead.
Neither certificate establishes a blanket exact/global numerical optimum.
"""
from __future__ import annotations

import hashlib
import json
import time

import numpy as np

from experiments.joint_vaccination_transition.engine import policy_vector
from experiments.joint_vaccination_transition.validation import OBJECTIVES, STATE_ATOL, _validate_source, validate_method
from src.epidemiology import effective_reproduction_number
from .optimization import StrictStageEvaluation, _baseline, _identity, array_sha256


class CertificateError(RuntimeError):
    """A source, contract or numerical failure with retained partial evidence."""
    def __init__(self, diagnostic):
        super().__init__(diagnostic["message"])
        self.diagnostic = diagnostic


def _sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def _clock():
    return time.perf_counter(), time.process_time()


def _elapsed(start):
    return {"wall_seconds": time.perf_counter() - start[0], "cpu_seconds": time.process_time() - start[1]}


def _metrics(context, settings, source, policy, scale):
    first, second, third, protected = (np.asarray(value, dtype=float) for value in (source["first8"], policy["second8"], policy["third8"], policy["protected8"]))
    total = np.asarray(context.initial_state.total, dtype=float) - protected
    matrix = np.asarray(context.open_parameters.transmission_matrix, dtype=float)
    screened = np.asarray(context.model.effective_infectiousness_for_screening(policy["screening4"]), dtype=float)
    opened = np.asarray(context.open_parameters.effective_infectiousness, dtype=float)
    transition_residual = np.max(np.abs(total - (total - first) * np.exp(-(matrix @ (screened * (second - first)))) - second))
    withdrawal_residual = np.max(np.abs(total - (total - second) * np.exp(-(matrix @ (opened * (third - second)))) - third))
    weights = np.asarray(context.objective_weights[source["objective"]], dtype=float)
    floor = float(weights @ first)
    objective = float(weights @ third)
    metrics = {"transition_equation_residual": float(transition_residual), "withdrawal_equation_residual": float(withdrawal_residual),
               "maximum_transition_state_change": float(np.max(np.abs(second - first))), "maximum_final_state_change": float(np.max(np.abs(third - first))),
               "initial_burden_lower_bound_per_capita": floor, "objective_per_capita": objective,
               "signed_lower_bound_gap_per_capita": objective - floor, "signed_lower_bound_scaled_gap": (objective - floor) / scale,
               "selected_objective_record_error": abs(float(policy["objective_per_capita"]) - objective),
               "post_transition_rt": float(effective_reproduction_number(total - second, matrix, opened)),
               "persistent_protection_error": float(np.max(np.abs(protected - settings.vaccination.efficacy * np.asarray(policy["coverage8"])))),
               "population_weighted_vaccine_used": float(np.asarray(context.population_weights) @ policy["coverage8"])}
    if not all(np.isfinite(value) for value in metrics.values()):
        raise ValueError("non-finite certificate metrics")
    return metrics


def _tolerances(context, objective):
    return {"state_atol": STATE_ATOL, "equation_residual_atol": STATE_ATOL,
            "burden_per_capita_atol": STATE_ATOL * max(float(np.sum(np.abs(context.objective_weights[objective]))), 1e-12),
            "protection_atol": 1e-11, "reproduction_number_atol": 1e-9, "source_budget_trigger_atol": 1e-12, "maximum_scaled_gap": 1e-6}


def _attains(metrics, tolerances):
    return (metrics["maximum_transition_state_change"] <= tolerances["state_atol"]
            and metrics["maximum_final_state_change"] <= tolerances["state_atol"]
            and abs(metrics["signed_lower_bound_gap_per_capita"]) <= tolerances["burden_per_capita_atol"]
            and metrics["post_transition_rt"] <= 1 + tolerances["reproduction_number_atol"]
            and max(0.0, metrics["signed_lower_bound_scaled_gap"]) <= tolerances["maximum_scaled_gap"])


def try_certificate(context, settings, source, cell, stage, fixed=None):
    """Return a proved certificate or None; numerical/contract errors raise.

Vmin merely triggers a candidate check after independent source validation.
B preserves its original target-repaired no-NPI baseline. C checks only its
own frozen B and zero NPI and never displaces a better or tied nonzero baseline.
"""
    started = _clock()
    phase, timings, record, ev = "source_validation", {}, None, None
    try:
        if stage not in ("B", "C"):
            raise ValueError("certificate stage must be B or C")
        if stage == "B" and fixed is not None:
            raise ValueError("B certificate cannot receive downstream vaccination")
        _validate_source(context, settings, source)
        objective = source["objective"]
        if objective not in OBJECTIVES:
            raise ValueError("unknown certificate objective")
        weights = [np.asarray(context.objective_weights[name], dtype=float) for name in OBJECTIVES]
        if any(w.shape != (8,) or not np.isfinite(w).all() for w in weights):
            raise ValueError("invalid burden objective weights")
        if any(np.any(w < 0) for w in weights):
            return None
        ev = StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], stage, fixed)
        baseline = _baseline(ev, cell)
        identity = {**_identity(source, cell, stage, fixed), "source_cell_sha256": _sha(cell)}
        if not np.isfinite(ev.score_scale) or ev.score_scale <= 0:
            raise ValueError("invalid selected-objective scale")
        timings[phase] = _elapsed(started)
        zero_unique = stage == "B" and cell["vaccine_budget"] == 0
        if zero_unique:
            population_weights = np.asarray(context.population_weights, dtype=float)
            if not np.isfinite(population_weights).all() or np.any(population_weights <= 0):
                return None
            if np.any(baseline != 0):
                raise ValueError("zero-budget baseline did not repair to its unique feasible zero policy")
            kind = "unique_zero_budget_vaccination"
            candidate = baseline.copy()
        else:
            if source["vmin"] is None or ev.budget + 1e-12 < source["vmin"]:
                return None
            kind = "initial_burden_lower_bound"
            candidate = baseline.copy() if stage == "B" or np.all(baseline[8:] == 0) else np.r_[ev.fixed, np.zeros(4)]
        phase, phase_started = "baseline_replay", _clock()
        baseline_score = ev.evaluate(baseline, strict=True)[0]
        timings[phase] = _elapsed(phase_started)
        phase, phase_started = "candidate_replay_and_proof", _clock()
        candidate_score = ev.evaluate(candidate, strict=True)[0]
        if not ev.feasible(candidate):
            raise ValueError("certificate candidate violates target feasibility")
        if stage == "C" and not np.array_equal(candidate, baseline) and baseline_score <= candidate_score:
            return None
        record = ev.record((candidate_score, candidate, "sequential_" + stage + "_" + kind))
        validation = validate_method(context, settings, source, ev.budget, record)
        metrics, tolerances = _metrics(context, settings, source, record, ev.score_scale), _tolerances(context, objective)
        if max(metrics["transition_equation_residual"], metrics["withdrawal_equation_residual"]) > tolerances["equation_residual_atol"]:
            raise ValueError("certificate fails independent final-size equation residual")
        if metrics["selected_objective_record_error"] > tolerances["burden_per_capita_atol"] or metrics["persistent_protection_error"] > tolerances["protection_atol"]:
            raise ValueError("certificate metric or persistent-protection record mismatch")
        attained = _attains(metrics, tolerances)
        if kind == "initial_burden_lower_bound" and not attained:
            return None
        if ev.numerical_failures:
            raise ValueError("certificate encountered a numerical evaluation failure")
        timings[phase] = _elapsed(phase_started)
        return {"schema_version": "1.0", **identity, "certificate_kind": kind, "status": "valid_with_warnings", "error_count": 0, "errors": [],
                "warnings": ["certificate_is_target_specific_and_tolerance_bounded"], "policy": record, "baseline_policy": baseline.tolist(),
                "initial_strict_scaled_score": baseline_score, "final_strict_scaled_score": candidate_score,
                "numerical_evaluation_failure_count": 0, "numerical_failures": [], "source_vmin": source["vmin"],
                "lower_bound": {"definition": "nonnegative burden weights applied to the initial cumulative-infection state", "attained_within_tolerances": attained,
                                "proof_scope": "unique_feasible_B_vaccination" if zero_unique else "initial_burden_attained_within_terminal_tolerances"},
                "proof_checks": {"source_independently_validated": True, "Vmin_is_only_a_trigger": True, "original_target_baseline_preserved_on_ties": True,
                                 "positive_population_weights": bool(np.all(np.asarray(context.population_weights) > 0)),
                                 "nonnegative_known_burden_weights": all(np.all(w >= 0) for w in weights),
                                 "fixed_target_B_preserved": stage == "C", "optimizer_executed": False},
                "metrics": metrics, "tolerances": tolerances, "strict_policy_validation": validation, "timings": timings, **_elapsed(started),
                "global_optimality_certified": False, "secondary_selection_applied": False}
    except Exception as exc:
        raise CertificateError({"status": "failed", "operation": "try_certificate", "stage": stage, "phase": phase, "exception_type": type(exc).__name__,
                                "message": str(exc), "policy": record, "timings": timings, "numerical_failures": [] if ev is None else ev.numerical_failures,
                                **_elapsed(started)}) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def validate_certificate(context, settings, source, cell, certificate, fixed=None):
    """Fresh source/candidate replay, proof and immutable-field validation."""
    started = _clock()
    try:
        stage = certificate["stage"]
        rebuilt = try_certificate(context, settings, source, cell, stage, fixed)
        if rebuilt is None:
            raise ValueError("saved certificate is not independently provable")
        if set(certificate) != set(rebuilt):
            raise ValueError("certificate schema changed")
        for key in rebuilt.keys() - {"policy", "metrics", "strict_policy_validation", "timings", "wall_seconds", "cpu_seconds"}:
            if certificate[key] != rebuilt[key]:
                raise ValueError("certificate source/selection/proof binding differs: " + key)
        if not np.array_equal(policy_vector(certificate["policy"]), policy_vector(rebuilt["policy"])):
            raise ValueError("certificate policy differs from its target-specific candidate")
        if certificate["policy"]["selected_method"] != rebuilt["policy"]["selected_method"]:
            raise ValueError("certificate selected method changed")
        validation = validate_method(context, settings, source, cell["vaccine_budget"], certificate["policy"])
        scale = float(np.sum(context.objective_weights[source["objective"]]))
        metrics = _metrics(context, settings, source, certificate["policy"], scale)
        if metrics != certificate["metrics"]:
            raise ValueError("saved certificate metrics do not match its policy")
        if abs(certificate["policy"]["objective_per_capita"] / scale - certificate["final_strict_scaled_score"]) > 1e-10:
            raise ValueError("certificate policy objective differs from its strict score")
        if certificate["certificate_kind"] == "initial_burden_lower_bound" and not _attains(metrics, rebuilt["tolerances"]):
            raise ValueError("saved policy does not attain the declared lower bound")
        for value in (certificate["wall_seconds"], certificate["cpu_seconds"], *certificate["strict_policy_validation"].values(), *(value for timing in certificate["timings"].values() for value in timing.values())):
            if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value) or value < 0:
                raise ValueError("invalid certificate timing/validation diagnostic")
        if set(certificate["strict_policy_validation"]) != {"maximum_replay_error", "maximum_equation_residual"} or max(certificate["strict_policy_validation"].values()) > STATE_ATOL:
            raise ValueError("saved strict validation gate failed")
        gap = 0.0 if certificate["certificate_kind"] == "unique_zero_budget_vaccination" else max(0.0, metrics["signed_lower_bound_scaled_gap"])
        return {**_identity(source, cell, stage, fixed), "certificate_kind": certificate["certificate_kind"], "certificate_sha256": _sha(certificate),
                "status": "valid_with_warnings", "error_count": 0, "errors": [], "warnings": list(certificate["warnings"]),
                "policy": certificate["policy"], "final_strict_scaled_score": rebuilt["final_strict_scaled_score"],
                "numerical_evaluation_failure_count": 0, "numerical_failures": [], "expected_distinct_starts": 0, "attempted_distinct_starts": 0,
                "coverage_basis": "analytical_certificate_no_optimizer_starts", "scaled_gap": gap, "direct_reuse_scaled_gap": 0.0,
                "strict_policy_validation": validation, "fresh_certificate_proof": True, "optimizer_executed": False,
                "global_optimality_certified": False, "secondary_selection_applied": False, **_elapsed(started)}
    except Exception as exc:
        if isinstance(exc, CertificateError):
            diagnostic = {"cause": exc.diagnostic}
        else:
            diagnostic = {}
        raise CertificateError({"status": "failed", "operation": "validate_certificate", "exception_type": type(exc).__name__, "message": str(exc), **diagnostic, **_elapsed(started)}) from exc
