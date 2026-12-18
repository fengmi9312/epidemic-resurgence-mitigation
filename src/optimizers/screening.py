"""Feasible starts for four-group screening at a fixed weighted total."""

from __future__ import annotations

from itertools import combinations, product

import numpy as np


def screening_resource_weights(value) -> np.ndarray:
    """Validate normalized positive weights for the four screening groups."""
    weights = np.asarray(value, dtype=float)
    if weights.shape != (4,) or np.any(~np.isfinite(weights)) or np.any(weights <= 0.0):
        raise ValueError("screening resource weights must be four finite positive values")
    if not np.isclose(float(weights.sum()), 1.0, rtol=0.0, atol=1e-10):
        raise ValueError("screening resource weights must sum to one")
    return weights.copy()


def fixed_total_screening_starts(weights, total: float, *, initial=None, max_starts: int = 32) -> list[np.ndarray]:
    """Return deterministic feasible starts on ``weights @ screening == total``.

    The vertices of this three-dimensional polytope are found by fixing three
    screening controls at zero or one and solving for the fourth. The optional
    incumbent is retained first, followed by the uniform policy, every vertex,
    and deterministic convex combinations of feasible points.
    """
    weights = screening_resource_weights(weights)
    if isinstance(total, (bool, np.bool_, str, bytes)) or np.ndim(total) != 0 or not np.isfinite(total) or not 0.0 <= float(total) <= 1.0:
        raise ValueError("screening total must be a finite value in [0, 1]")
    if isinstance(max_starts, (bool, np.bool_)) or not isinstance(max_starts, (int, np.integer)) or int(max_starts) < 1:
        raise ValueError("max_starts must be a positive integer")
    total = float(total)

    incumbent = None
    if initial is not None:
        incumbent = np.asarray(initial, dtype=float)
        if incumbent.shape != (4,) or np.any(~np.isfinite(incumbent)):
            raise ValueError("initial must be a finite vector of length 4")
        if np.any(incumbent < 0.0) or np.any(incumbent > 1.0) or not np.isclose(float(weights @ incumbent), total, rtol=0.0, atol=1e-9):
            raise ValueError("initial must lie in [0, 1] and satisfy the screening total")
        incumbent = incumbent.copy()

    if total == 0.0 or total == 1.0:
        return [np.full(4, total, dtype=float)]

    vertices: list[np.ndarray] = []
    for solved_index in range(4):
        fixed_indices = [index for index in range(4) if index != solved_index]
        for fixed_values in product((0.0, 1.0), repeat=3):
            policy = np.zeros(4, dtype=float)
            policy[fixed_indices] = fixed_values
            policy[solved_index] = (total - float(weights[fixed_indices] @ policy[fixed_indices])) / weights[solved_index]
            if np.all(policy >= -1e-10) and np.all(policy <= 1.0 + 1e-10):
                policy = np.clip(policy, 0.0, 1.0)
                if not any(np.allclose(policy, vertex, rtol=0.0, atol=1e-12) for vertex in vertices):
                    vertices.append(policy)
    vertices.sort(key=lambda policy: tuple(float(value) for value in policy))

    uniform = np.full(4, total, dtype=float)
    candidates = ([] if incumbent is None else [incumbent]) + [uniform, *vertices]
    candidates.extend(0.5 * (left + right) for left, right in combinations(vertices, 2))
    for vertex in vertices:
        candidates.extend(alpha * vertex + (1.0 - alpha) * uniform for alpha in (0.25, 0.75, 0.9, 0.99))
    for left, right in combinations(vertices, 2):
        candidates.append((left + 2.0 * right) / 3.0)
        candidates.append((2.0 * left + right) / 3.0)

    starts: list[np.ndarray] = []
    for policy in candidates:
        if np.any(policy < 0.0) or np.any(policy > 1.0) or not np.isclose(float(weights @ policy), total, rtol=0.0, atol=1e-9):
            continue
        if not any(np.allclose(policy, existing, rtol=0.0, atol=1e-12) for existing in starts):
            starts.append(np.asarray(policy, dtype=float).copy())
        if len(starts) == int(max_starts):
            break
    return starts


__all__ = ["fixed_total_screening_starts", "screening_resource_weights"]
