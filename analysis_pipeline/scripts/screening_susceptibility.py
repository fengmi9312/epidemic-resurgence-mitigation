"""Read validated full-space screening results and draw empirical violins."""

from types import FunctionType

import numpy as np

from experiments.screening_boundary_grid.full_space import CAPS, MANIFEST, OUTPUT, ROOT, read_json, record, verify_manifest


TOLERANCE_CONFIGURATION_SOURCE = "experiments/second_wave_dynamics/configuration.py"
FROZEN_TOLERANCE_CONFIGURATION = ROOT / "config/experiments/screening_tolerances_v1.second_wave_configuration.py.txt"


def verify_saved_tolerance_manifest(verifier, *args):
    configuration = {**record(FROZEN_TOLERANCE_CONFIGURATION), "path": TOLERANCE_CONFIGURATION_SOURCE}

    def record_source(path):
        if path == ROOT / TOLERANCE_CONFIGURATION_SOURCE:
            return configuration
        return record(path)

    # The manifests pin the verifiers' source code. Reuse their checks with a
    # local source lookup so the native experiment verifiers keep their live paths.
    globals_for_verification = {**verifier.__globals__, "record": record_source}
    verify = FunctionType(verifier.__code__, globals_for_verification, argdefs=verifier.__defaults__)
    return verify(*args)


def load_tolerance_data(*fields, use_frozen_configuration=False):
    if use_frozen_configuration:
        manifest = verify_saved_tolerance_manifest(verify_manifest, MANIFEST)
    else:
        manifest = verify_manifest(MANIFEST)
    validation = read_json(OUTPUT / "validation.json")
    aggregate = read_json(OUTPUT / "aggregate.json")
    if (
        validation["status"] != "valid"
        or validation["error_count"]
        or validation["point_count"] != 101 ** 4
        or validation["manifest_sha256"] != record(MANIFEST)["sha256"]
        or record(OUTPUT / "aggregate.json") != validation["aggregate"]
        or record(OUTPUT / "feasible.npz") != aggregate["feasible"]
    ):
        raise ValueError("a synchronized, valid full-space aggregate is required")
    with np.load(OUTPUT / "feasible.npz", allow_pickle=False) as arrays:
        final = arrays["post_final"]
        data = tuple(final if field == "post_final" else arrays[field] for field in fields)
    masks = [final <= (1 + cap) * manifest["reference_score"] for cap in CAPS]
    counts = [int(mask.sum()) for mask in masks]
    if counts != validation["counts"]:
        raise ValueError("plot tolerance counts differ from the accepted aggregate")
    return manifest, validation, data, masks, counts


def load_accepted_data():
    manifest, validation, (age, total), masks, counts = load_tolerance_data("susceptible_on_by_age", "susceptible_on_total")
    return manifest, validation, age, total, masks, counts


def load_tolerance_allocations():
    manifest, validation, (indices,), masks, counts = load_tolerance_data("indices")
    allocations = screening_rates_from_indices(indices, manifest["grid_count"], len(masks[0]))
    return manifest, validation, allocations, masks, counts


def screening_rates_from_indices(indices, grid_count, policy_count):
    grid_max = grid_count - 1
    if (
        indices.shape != (policy_count, 4)
        or not np.issubdtype(indices.dtype, np.integer)
        or np.any(indices < 0)
        or np.any(indices > grid_max)
    ):
        raise ValueError("invalid screening coordinates in the accepted aggregate")
    return indices / grid_max


def empirical_violin(axis, position, values, count, color, width, bin_width, *, bounds=(0., 100.)):
    lower, upper = bounds
    edges = np.arange(lower, upper + bin_width / 2, bin_width)
    histogram, _ = np.histogram(values, bins=edges)
    if int(histogram.sum()) != count:
        raise ValueError("empirical violin omitted an accepted point")
    occupied = np.flatnonzero(histogram)
    first, last = int(occupied[0]), int(occupied[-1])
    centers = (edges[first:last + 1] + edges[first + 1:last + 2]) / 2
    y = np.r_[values.min(), np.clip(centers, values.min(), values.max()), values.max()]
    half_width = width * np.r_[0, histogram[first:last + 1], 0] / histogram.max()
    axis.fill_betweenx(y, position - half_width, position + half_width, facecolor=color, alpha=.65, edgecolor="none", zorder=3)
    low, q1, median, q3, high = np.quantile(values, (0, .25, .5, .75, 1))
    axis.plot([position, position], [low, high], color=color, linewidth=.7, zorder=4)
    axis.plot([position, position], [q1, q3], color=color, linewidth=3, solid_capstyle="round", zorder=5)
    axis.plot(position, median, "o", markersize=4.2, markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.1, zorder=6)
    return [float(x) for x in (low, q1, median, q3, high)]
