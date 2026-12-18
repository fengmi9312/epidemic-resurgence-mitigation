"""Multigroup epidemic final-size equations."""

from __future__ import annotations

from collections.abc import Callable
from typing import Literal
import warnings

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import sparse
from scipy.optimize import brentq
from scipy.sparse.linalg import ArpackNoConvergence, MatrixRankWarning, eigs, spsolve

_MultigroupBranch = Literal["largest", "smallest"]


def _nonnegative_scalar(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a finite non-negative number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite non-negative number") from exc
    if not np.isfinite(result) or result < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number")
    return result


def _positive_integer(value: int, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a positive integer")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a positive integer") from exc
    if not np.isfinite(numeric) or not numeric.is_integer() or numeric < 1.0:
        raise ValueError(f"{name} must be a positive integer")
    return int(numeric)


def _finite_vector(value: ArrayLike, *, name: str) -> NDArray[np.float64]:
    array = np.asarray(value, dtype=float)
    if array.ndim != 1 or array.size == 0:
        raise ValueError(f"{name} must be a non-empty 1D array")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array


def _solve_scalar_final_size(*, susceptible: float, removed: float, initial_cumulative: float, matrix_value: float, force_offset: float, initial_value: float, atol: float) -> float:
    """Solve the one-group equation without slow near-threshold iteration."""
    force_at_lower = (
        matrix_value * (initial_cumulative - removed) + force_offset
    )
    force_tolerance = 64.0 * np.finfo(float).eps * max(
        1.0,
        abs(matrix_value * (initial_cumulative - removed)),
        abs(force_offset),
    )
    if force_at_lower < -force_tolerance:
        raise ValueError("cumulative force at the physical lower bound must be non-negative")
    if force_at_lower < 0.0:
        force_at_lower = 0.0

    if force_at_lower == 0.0:
        threshold_ratio = susceptible * matrix_value
        starts_at_trivial_root = initial_value <= initial_cumulative + max(atol, 1e-15)
        if starts_at_trivial_root or threshold_ratio <= 1.0:
            return initial_cumulative

        transformed_lower = (threshold_ratio - 1.0) / threshold_ratio

        def zero_seed_residual(value: float) -> float:
            return value + threshold_ratio * np.expm1(-value)

        transformed_root = brentq(
            zero_seed_residual,
            transformed_lower,
            threshold_ratio,
            xtol=np.nextafter(0.0, 1.0),
            rtol=4.0 * np.finfo(float).eps,
            maxiter=300,
        )
        return float(initial_cumulative + transformed_root / matrix_value)

    def seeded_residual(additional_cumulative: float) -> float:
        return float(
            additional_cumulative
            + susceptible
            * np.expm1(
                -force_at_lower - matrix_value * additional_cumulative
            )
        )

    additional_root = brentq(
        seeded_residual,
        0.0,
        susceptible,
        xtol=np.nextafter(0.0, 1.0),
        rtol=4.0 * np.finfo(float).eps,
        maxiter=300,
    )
    return float(initial_cumulative + additional_root)


def _safeguarded_newton_candidate(
    *,
    current: NDArray[np.float64],
    residual: NDArray[np.float64],
    force: NDArray[np.float64],
    total: NDArray[np.float64],
    initial_cumulative: NDArray[np.float64],
    susceptible: NDArray[np.float64],
    matrix,
    branch: _MultigroupBranch,
    atol: float,
    fixed_point: Callable[
        [NDArray[np.float64]],
        tuple[NDArray[np.float64], NDArray[np.float64]],
    ],
) -> tuple[NDArray[np.float64], NDArray[np.float64]] | None:
    """Try one branch-preserving, bounded Newton step."""
    n_groups = current.size
    order_tolerance = max(
        atol,
        64.0 * np.finfo(float).eps * float(np.max(total)),
    )
    from_upper = branch == "largest" and bool(
        np.all(residual >= -order_tolerance)
    )
    from_lower = branch == "smallest" and bool(
        np.all(residual <= order_tolerance)
    )
    if not (from_upper or from_lower):
        return None

    remaining_susceptible = susceptible * np.exp(-force)
    if sparse.issparse(matrix):
        jacobian = sparse.eye(n_groups, format="csr") - sparse.diags(
            remaining_susceptible
        ) @ matrix
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", MatrixRankWarning)
                newton_step = spsolve(jacobian, -residual)
        except (MatrixRankWarning, RuntimeError, ValueError):
            return None
    else:
        jacobian = np.eye(n_groups) - remaining_susceptible[:, None] * matrix
        try:
            newton_step = np.linalg.solve(jacobian, -residual)
        except np.linalg.LinAlgError:
            return None
    if not np.all(np.isfinite(newton_step)):
        return None

    residual_norm = float(np.max(np.abs(residual)))
    damping = 1.0
    for _ in range(24):
        candidate = current + damping * np.asarray(newton_step, dtype=float)
        if (
            np.any(candidate < initial_cumulative - order_tolerance)
            or np.any(candidate > total + order_tolerance)
            or (from_upper and np.any(candidate > current + order_tolerance))
            or (from_lower and np.any(candidate < current - order_tolerance))
        ):
            damping *= 0.5
            continue
        candidate = np.clip(candidate, initial_cumulative, total)
        try:
            candidate_updated, _ = fixed_point(candidate)
        except (FloatingPointError, ValueError):
            damping *= 0.5
            continue
        candidate_residual = candidate - candidate_updated
        preserves_order = (
            from_upper and np.all(candidate_residual >= -order_tolerance)
        ) or (
            from_lower and np.all(candidate_residual <= order_tolerance)
        )
        if preserves_order and float(np.max(np.abs(candidate_residual))) < residual_norm:
            return candidate, np.asarray(newton_step, dtype=float)
        damping *= 0.5
    return None


def _spectral_radius(matrix) -> float:
    """Return the spectral radius used by the zero-seed threshold test."""
    if sparse.issparse(matrix):
        n_groups = matrix.shape[0]
        if n_groups <= 512:
            values = np.linalg.eigvals(matrix.toarray())
        else:
            try:
                values = eigs(
                    matrix,
                    k=1,
                    which="LM",
                    return_eigenvectors=False,
                    maxiter=max(1_000, 10 * n_groups),
                )
            except ArpackNoConvergence as exc:
                if exc.eigenvalues is None or len(exc.eigenvalues) == 0:
                    raise RuntimeError("could not evaluate the epidemic threshold") from exc
                values = exc.eigenvalues
    else:
        values = np.linalg.eigvals(matrix)
    radius = float(np.max(np.abs(values)))
    if not np.isfinite(radius):
        raise FloatingPointError("epidemic-threshold spectral radius is non-finite")
    return radius


def solve_multigroup_final_size(
    *,
    total: ArrayLike,
    susceptible: ArrayLike,
    removed: ArrayLike,
    next_generation_matrix: ArrayLike,
    cumulative_force_offset: ArrayLike | None = None,
    branch: _MultigroupBranch = "largest",
    initial_guess: ArrayLike | None = None,
    atol: float = 1e-12,
    rtol: float = 1e-8,
    max_iterations: int = 10_000,
) -> NDArray[np.float64]:
    """Solve a non-negative multigroup final-size fixed-point equation."""
    total_array = _finite_vector(total, name="total")
    susceptible_array = _finite_vector(susceptible, name="susceptible")
    removed_array = _finite_vector(removed, name="removed")
    if susceptible_array.shape != total_array.shape or removed_array.shape != total_array.shape:
        raise ValueError("total, susceptible, and removed must have the same shape")
    if np.any(total_array <= 0.0):
        raise ValueError("total must be strictly positive")
    if np.any(susceptible_array < 0.0) or np.any(removed_array < 0.0):
        raise ValueError("susceptible and removed must be non-negative")
    initial_cumulative = total_array - susceptible_array
    if np.any(initial_cumulative < removed_array - 1e-12):
        raise ValueError("removed cannot exceed initial cumulative infected mass")

    n_groups = total_array.size
    if sparse.issparse(next_generation_matrix):
        matrix = next_generation_matrix.astype(float).tocsr()
        if matrix.shape != (n_groups, n_groups):
            raise ValueError("next_generation_matrix has the wrong shape")
        if not np.all(np.isfinite(matrix.data)) or np.any(matrix.data < 0.0):
            raise ValueError("next_generation_matrix must be finite and non-negative")
    else:
        matrix = np.asarray(next_generation_matrix, dtype=float)
        if matrix.shape != (n_groups, n_groups):
            raise ValueError("next_generation_matrix has the wrong shape")
        if not np.all(np.isfinite(matrix)) or np.any(matrix < 0.0):
            raise ValueError("next_generation_matrix must be finite and non-negative")

    offset = (
        np.zeros(n_groups, dtype=float)
        if cumulative_force_offset is None
        else _finite_vector(cumulative_force_offset, name="cumulative_force_offset")
    )
    if offset.shape != total_array.shape:
        raise ValueError("cumulative_force_offset must match the group vectors")
    if branch not in ("largest", "smallest"):
        raise ValueError("branch must be 'largest' or 'smallest'")
    atol = _nonnegative_scalar(atol, name="atol")
    rtol = _nonnegative_scalar(rtol, name="rtol")
    max_iterations = _positive_integer(max_iterations, name="max_iterations")

    if initial_guess is None:
        current = total_array.copy() if branch == "largest" else initial_cumulative.copy()
    else:
        current = _finite_vector(initial_guess, name="initial_guess")
        if current.shape != total_array.shape:
            raise ValueError("initial_guess must match the group vectors")
        if np.any(current < initial_cumulative - atol) or np.any(current > total_array + atol):
            raise ValueError("initial_guess must lie between initial cumulative mass and total")

    force_at_lower = (
        np.asarray(matrix @ (initial_cumulative - removed_array), dtype=float).ravel()
        + offset
    )
    if np.all(force_at_lower == 0.0):
        if branch == "smallest" or np.array_equal(current, initial_cumulative):
            return initial_cumulative.copy()
        linearization = (
            sparse.diags(susceptible_array) @ matrix
            if sparse.issparse(matrix)
            else susceptible_array[:, None] * matrix
        )
        if _spectral_radius(linearization) <= 1.0 + 1e-12:
            return initial_cumulative.copy()

    def fixed_point(value: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        force = np.asarray(matrix @ (value - removed_array), dtype=float).ravel() + offset
        with np.errstate(over="raise", invalid="raise"):
            mapped = initial_cumulative - susceptible_array * np.expm1(-force)
        if not np.all(np.isfinite(mapped)):
            raise FloatingPointError("final-size iteration produced non-finite values")
        physical_tolerance = max(atol, 1e-12)
        if (
            np.any(mapped < initial_cumulative - physical_tolerance)
            or np.any(mapped > total_array + physical_tolerance)
        ):
            raise ValueError("final-size equation produced values outside physical bounds")
        return mapped, force

    if n_groups == 1:
        scalar_result = _solve_scalar_final_size(
            susceptible=float(susceptible_array[0]),
            removed=float(removed_array[0]),
            initial_cumulative=float(initial_cumulative[0]),
            matrix_value=float(matrix[0, 0]),
            force_offset=float(offset[0]),
            initial_value=float(current[0]),
            atol=atol,
        )
        return np.array([scalar_result], dtype=float)

    for iteration in range(max_iterations):
        updated, force = fixed_point(current)
        residual = current - updated
        newton_result = None
        if iteration >= 8:
            newton_result = _safeguarded_newton_candidate(
                current=current,
                residual=residual,
                force=force,
                total=total_array,
                initial_cumulative=initial_cumulative,
                susceptible=susceptible_array,
                matrix=matrix,
                branch=branch,
                atol=atol,
                fixed_point=fixed_point,
            )
        if newton_result is not None:
            candidate, estimated_correction = newton_result
            state_tolerance = atol + rtol * np.abs(candidate)
            if np.all(np.abs(estimated_correction) <= state_tolerance):
                return np.clip(candidate, initial_cumulative, total_array)
            current = candidate
            continue
        if np.all(np.abs(residual) <= atol + rtol * np.abs(current)):
            return np.clip(updated, initial_cumulative, total_array)
        current = updated
    raise RuntimeError("multigroup final-size solver did not converge within max_iterations")


__all__ = ["solve_multigroup_final_size"]
