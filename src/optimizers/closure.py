"""Feasible starting policies for the three closure controls."""

from __future__ import annotations

from itertools import product

import numpy as np


def closure_resource_weights(value) -> np.ndarray:
    """Validate normalized school/work/other contact-volume weights."""
    weights = np.asarray(value, dtype=float)
    if weights.shape != (3,) or np.any(~np.isfinite(weights)) or np.any(weights <= 0.0):
        raise ValueError("resource weights must be three finite positive values")
    if not np.isclose(float(weights.sum()), 1.0, rtol=0.0, atol=1e-10):
        raise ValueError("resource weights must sum to one")
    return weights.copy()


def fixed_total_starts(weights, total: float, *, initial=None, max_starts: int = 8) -> list[np.ndarray]:
    """Return distinct feasible starts on ``weights @ closure == total``.

    The feasible set is a plane cutting the three-dimensional unit cube. Its
    vertices arise by fixing two controls at zero or one and solving for the
    third. Starts prioritize the optional incumbent, the uniform interior
    point, every polygon vertex, and adjacent polygon-edge midpoints. Each base
    point is followed by a distinct 99.9/0.1 feasible neighbor when the caller's
    start budget permits it; vertices also receive a nested nearby start before
    edge neighborhoods are added.
    """
    weights = closure_resource_weights(weights)
    if isinstance(total, (bool, np.bool_, str, bytes)) or not np.isfinite(total) or not 0.0 <= float(total) <= 1.0:
        raise ValueError("closure total must be a finite value in [0, 1]")
    if isinstance(max_starts, (bool, np.bool_)) or not isinstance(max_starts, (int, np.integer)) or int(max_starts) < 1:
        raise ValueError("max_starts must be a positive integer")
    total = float(total)

    base_starts: list[np.ndarray] = []
    if initial is not None:
        base_starts.append(np.asarray(initial, dtype=float))
    uniform = np.full(3, total, dtype=float)
    base_starts.append(uniform)

    vertices: list[np.ndarray] = []
    for solved_index in range(3):
        fixed_indices = [index for index in range(3) if index != solved_index]
        for fixed_values in product((0.0, 1.0), repeat=2):
            policy = np.zeros(3, dtype=float)
            policy[fixed_indices] = fixed_values
            policy[solved_index] = (total - float(weights[fixed_indices] @ policy[fixed_indices])) / weights[solved_index]
            if np.all(policy >= -1e-10) and np.all(policy <= 1.0 + 1e-10):
                policy = np.clip(policy, 0.0, 1.0)
                if not any(np.allclose(policy, vertex, rtol=0.0, atol=1e-12) for vertex in vertices):
                    vertices.append(policy)

    if len(vertices) > 2:
        center = np.mean(vertices, axis=0)
        reference = np.eye(3)[int(np.argmin(np.abs(weights)))]
        plane_x = np.cross(weights, reference)
        plane_x /= np.linalg.norm(plane_x)
        plane_y = np.cross(weights, plane_x)
        vertices.sort(key=lambda vertex: float(np.arctan2((vertex - center) @ plane_y, (vertex - center) @ plane_x)))

    edge_midpoints = [0.5 * (vertex + vertices[(index + 1) % len(vertices)]) for index, vertex in enumerate(vertices)] if len(vertices) > 1 else []
    base_starts.extend(vertices)
    base_starts.extend(edge_midpoints)

    nearby_starts: list[np.ndarray] = []
    if initial is not None:
        nearby_starts.append(0.999 * np.asarray(initial, dtype=float) + 0.001 * uniform)
    if vertices:
        nearby_starts.append(0.999 * uniform + 0.001 * vertices[0])
    nearby_starts.extend(0.999 * vertex + 0.001 * uniform for vertex in vertices)
    nearby_starts.extend(0.999001 * vertex + 0.000999 * uniform for vertex in vertices)
    nearby_starts.extend(0.999 * midpoint + 0.001 * uniform for midpoint in edge_midpoints)
    candidates = [*base_starts, *nearby_starts]

    starts = []
    for policy in candidates:
        if policy.shape != (3,) or np.any(~np.isfinite(policy)):
            if policy is candidates[0] and initial is not None:
                raise ValueError("initial must be a finite vector of length 3")
            continue
        if np.any(policy < -1e-10) or np.any(policy > 1.0 + 1e-10) or not np.isclose(float(weights @ policy), total, rtol=0.0, atol=1e-9):
            if policy is candidates[0] and initial is not None:
                raise ValueError("initial must lie in [0, 1] and satisfy the closure total")
            continue
        policy = np.clip(policy, 0.0, 1.0)
        if not any(np.allclose(policy, existing, rtol=0.0, atol=1e-12) for existing in starts):
            starts.append(policy)
        if len(starts) == int(max_starts):
            break
    return starts


__all__ = ["closure_resource_weights", "fixed_total_starts"]
