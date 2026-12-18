"""Draw the curated screening and closure transition slices and age profiles."""

import hashlib
import json

import numpy as np
from PIL import Image

from analysis_pipeline.scripts import plot_screening_v6_final_state_r0_slices as reference
from analysis_pipeline.scripts.closure_transition_slice_profiles import PHASES as CLOSURE_PHASES, load_closure_profiles
from analysis_pipeline.scripts.plot_vaccination_transition_panels import CASES as SCREENING_CASES
from analysis_pipeline.scripts.screening_transition_slice_profiles import load_screening_profiles
from experiments.screening_transition_examples.run import owned, record, write_json


PLOTS = owned("figures/plots")
PREVIOUS_RECEIPT = owned("analysis_pipeline/logs/vaccination_transition_panels/final_state_r0_slice_sets_proportional.json")
RECEIPT = owned(PREVIOUS_RECEIPT.with_name("final_state_r0_slice_sets_susceptible_r0_4.json"))
R0_VALUES = reference.R0_VALUES
PROFILE_R0 = reference.PROFILE_R0


def slice_arrays(rows, total_column, objective, onset, profiles, ages):
    grid = reference.heatmap._grid
    r0 = grid(rows, "r0")
    total = grid(rows, total_column)
    if not np.allclose(r0, np.linspace(1, 11, 101), rtol=0, atol=1e-12) or not np.allclose(total, np.linspace(0, 1, 101)[:, None], rtol=0, atol=1e-12):
        raise ValueError("slice inputs do not cover the expected heatmap coordinates")
    if onset.shape != r0.shape or profiles.shape != (2, len(total), 8) or len(ages) != 8:
        raise ValueError("onset and endpoint arrays must align with the eight-age slice grid")
    if not np.isfinite(profiles).all() or np.any((profiles < -1e-10) | (profiles > 100 + 1e-10)) or np.any(profiles[1] > profiles[0] + 1e-9):
        raise ValueError("invalid susceptible proportions for the two terminal phases")
    indices = np.searchsorted(r0[0], R0_VALUES)
    if not np.allclose(r0[0, indices], R0_VALUES, rtol=0, atol=1e-10):
        raise ValueError("requested R0 values do not lie on the heatmap grid")
    intensity = 100 * total[:, 0]
    field = f"buffer_third_{objective}_normalized"
    burden = grid(rows, field, reference.heatmap.OBJECTIVES[objective]["scale"])[:, indices]
    if not np.isfinite(burden).all() or np.any(burden < 0):
        raise ValueError("invalid post-transition final burden on the slice grid")

    post = grid(rows, "vaccination_rt_before")
    if not np.allclose(post, grid(rows, "buffer_rt_before"), rtol=0, atol=1e-9):
        raise ValueError("the two pathways disagree on reproduction after lifting the initial intervention")
    thresholds = {
        name: [reference.crossings_at_one(intensity, trajectory) for trajectory in values[:, indices].T]
        for (name, _, _), values in zip(reference.THRESHOLD_STYLES, (post, onset), strict=True)
    }
    profile_index = R0_VALUES.index(PROFILE_R0)
    lower, = thresholds["initial_withdrawal"][profile_index]
    before_crossing = thresholds["initial_onset"][profile_index]
    if len(before_crossing) == 0 and np.all(onset[:, indices[profile_index]] > 1):
        upper = intensity[-1]
    else:
        upper, = before_crossing
    selected = (intensity >= lower) & (intensity <= upper)
    if not selected.any() or any(np.any(values[selected, indices[profile_index]] < 1 - 1e-10) for values in (post, onset)):
        raise ValueError(f"R0={PROFILE_R0} interval must contain validated intensities between the two thresholds")
    return field, intensity, burden, thresholds, [float(lower), float(upper)], selected


def cases():
    for version, suffix, objective in SCREENING_CASES:
        folder = f"vaccination_and_transitional_npi_screening_{version}_{suffix}"
        token = "cumulative" if objective == "cumulative_infections" else objective
        path = PLOTS / folder / f"screening_{version}_{token}_final_state_r0_slices.png"
        yield owned(path), "screening", objective, load_screening_profiles(version, suffix, objective)
    for suffix, objective, *data in load_closure_profiles():
        folder = f"vaccination_and_transitional_npi_closure_{suffix}"
        token = "cumulative" if objective == "cumulative_infections" else objective
        path = PLOTS / folder / f"closure_{token}_final_state_r0_slices.png"
        yield owned(path), "closure", objective, tuple(data)


def render_case(path, intervention, objective, data, size, layout_scale):
    rows, onset, profiles, ages, sources = data
    total_column = {"screening": "target_screening_total", "closure": "target_closure_total"}[intervention]
    field, intensity, burden, thresholds, window, selected = slice_arrays(rows, total_column, objective, onset, profiles, ages)
    image, markers = reference.draw(
        size, intensity, burden, thresholds, intensity[selected], profiles[:, selected], ages,
        objective=objective, intervention=intervention, layout_scale=layout_scale,
    )
    return image, {
        "figure": {"path": path.relative_to(reference.heatmap.ROOT).as_posix(), "bytes": len(image),
                   "sha256": hashlib.sha256(image).hexdigest()},
        "sources": sources, "objective": objective, "intervention": intervention, "post_transition_field": field,
        "threshold_markers": markers, "profile_r0": PROFILE_R0, "profile_window_percent": window,
        "profile_intensity_percent": intensity[selected].tolist(), "age_labels": list(ages),
        "profile_phases": [list(phase) for phase in (reference.PROFILE_PHASES if intervention == "screening" else CLOSURE_PHASES)],
        "susceptible_percent": profiles[:, selected].tolist(),
    }


def render():
    previous = json.loads(PREVIOUS_RECEIPT.read_text(encoding="utf-8"))
    size = tuple(previous["pixels"])
    layout_scale = float(previous["layout_scale"])
    previous_figures = {item["figure"]["path"]: item["figure"] for item in previous["cases"]}
    accepted = json.loads(RECEIPT.read_text(encoding="utf-8")) if RECEIPT.exists() else None
    accepted_figures = {item["figure"]["path"]: item["figure"] for item in accepted["cases"]} if accepted else previous_figures
    current_reference = record(reference.FIGURE)
    current = json.loads(reference.RECEIPT.read_text(encoding="utf-8"))
    if previous["status"] != "complete" or current["status"] != "complete" or current_reference != current["figure"]:
        raise ValueError("require the accepted proportional suite and the accepted three-panel v6 layout")
    staged = []
    for path, intervention, objective, data in cases():
        old = record(path)
        with Image.open(path) as layout:
            if layout.size != size:
                raise ValueError(f"existing figure does not have the recorded canvas size: {path}")
        image, entry = render_case(path, intervention, objective, data, size, layout_scale)
        if old not in (accepted_figures[old["path"]], entry["figure"]):
            raise FileExistsError(f"existing figure differs from the accepted version: {path}")
        staged.append((path, old, image, entry))
        print(f"Checked {path.parent.name}: {len(entry['profile_intensity_percent'])} R0=4 profiles per phase.", flush=True)
    if {item["figure"]["path"] for _, _, _, item in staged} != set(previous_figures):
        raise ValueError("suite membership differs from the six proportional predecessors")
    if record(reference.FIGURE) != current_reference or any(
        record(item["path"]) != item for _, _, _, entry in staged for item in entry["sources"]
    ):
        raise ValueError("a reference figure or scientific input changed during rendering")
    receipt = {
        "status": "complete", "plotter": record(__file__), "shared_renderer": record(reference.__file__),
        "previous_layout_receipt": record(PREVIOUS_RECEIPT), "reference_figure": current_reference,
        "reference_pixels": current["pixels"], "pixels": list(size), "layout_scale": layout_scale, "dpi": reference.DPI,
        "r0": list(R0_VALUES), "cases": [entry for _, _, _, entry in staged],
    }
    if accepted is not None and accepted != receipt:
        raise FileExistsError(f"existing three-panel suite receipt differs: {RECEIPT}")
    for path, old, image, entry in staged:
        if record(path) != old:
            raise ValueError(f"figure changed during rendering: {path}")
        if old != entry["figure"]:
            pending = owned(path.with_suffix(".png.tmp"))
            with pending.open("xb") as stream:
                stream.write(image)
            pending.replace(owned(path))
        print(entry["figure"]["path"], flush=True)
    if accepted is None:
        write_json(RECEIPT, receipt)


if __name__ == "__main__":
    render()
