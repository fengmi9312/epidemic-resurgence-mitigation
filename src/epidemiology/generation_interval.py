"""Generation-interval calculations shared by epidemic models.

Raw survival inputs default to ``tail_policy="append_zero"`` so their result
matches the model's input normalization. Pass ``"preserve"`` explicitly when
the observed sampling window must remain truncated.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .survival import TailPolicy, as_survival_matrix, hazard_from_survival, validate_survival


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


def _survival_pair(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None, tail_policy: TailPolicy, atol: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    infection = validate_survival(infection_survival, name="infection_survival", atol=atol)
    removal = validate_survival(removal_survival, name="removal_survival", atol=atol)

    observed_groups = [array.shape[1] for array in (infection, removal) if array.ndim == 2]
    if len(set(observed_groups)) > 1:
        raise ValueError("infection_survival and removal_survival must have the same group count")
    inferred_groups = observed_groups[0] if observed_groups else 1
    if n_groups is not None:
        n_groups = _positive_integer(n_groups, name="n_groups")
        if observed_groups and n_groups != inferred_groups:
            raise ValueError("n_groups does not match the grouped survival inputs")
        inferred_groups = n_groups

    infection_matrix = as_survival_matrix(
        infection,
        n_groups=inferred_groups,
        tail_policy=tail_policy,
        name="infection_survival",
        atol=atol,
    )
    removal_matrix = as_survival_matrix(
        removal,
        n_groups=inferred_groups,
        tail_policy=tail_policy,
        name="removal_survival",
        atol=atol,
    )
    return infection_matrix, removal_matrix


def infectiousness_kernel_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return infection-age hazards weighted by removal survival.

    The result always has shape ``(elapsed_time, group)``. Its time length is
    the shorter of the infection-hazard and removal-survival windows.
    """
    infection, removal = _survival_pair(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    infection_hazard = hazard_from_survival(infection, name="infection_survival", atol=atol)
    length = min(infection_hazard.shape[0], removal.shape[0])
    kernel = infection_hazard[:length] * removal[:length]
    return np.clip(kernel, 0.0, 1.0)


def effective_infectiousness_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", allow_infinite: bool = False, atol: float = 1e-12) -> NDArray[np.float64]:
    """Return ``-sum(log(1 - kernel))`` for every population group."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    if not allow_infinite and np.any(kernel >= 1.0):
        raise ValueError("the infectiousness kernel must be strictly below 1")
    with np.errstate(divide="ignore"):
        return -np.log1p(-kernel).sum(axis=0)


def generation_interval_pmf_from_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Normalize the infectiousness kernel into a generation-interval PMF."""
    kernel = infectiousness_kernel_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    total = kernel.sum(axis=0)
    if np.any(total <= float(atol)):
        raise ValueError("each group must have positive infectiousness mass")
    return kernel / total[None, :]


def generation_interval_survival(infection_survival: ArrayLike, removal_survival: ArrayLike, *, n_groups: int | None = None, tail_policy: TailPolicy = "append_zero", atol: float = 1e-12) -> NDArray[np.float64]:
    """Return generation-interval survival curves with a terminal zero row."""
    pmf = generation_interval_pmf_from_survival(
        infection_survival,
        removal_survival,
        n_groups=n_groups,
        tail_policy=tail_policy,
        atol=atol,
    )
    result = np.concatenate(
        [np.ones((1, pmf.shape[1]), dtype=float), 1.0 - np.cumsum(pmf, axis=0)],
        axis=0,
    )
    result = np.clip(result, 0.0, 1.0)
    result[-1] = 0.0
    return result
