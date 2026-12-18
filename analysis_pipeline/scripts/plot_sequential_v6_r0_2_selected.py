"""Redraw p2 panels 1, 4 and 5 for v6/R0=2, preserving the selected sources."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analysis_pipeline.script_tmp import plot_joint_vaccination_transition as plot
from analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial import preference
from experiments.screening_transition_examples.run import owned, record, write_json


FIGURES = owned("figures/plots/sequential_vaccination_transition_v6_r0_2")
DATA = owned("analysis_pipeline/outputs/sequential_vaccination_transition/v6_r0_2_selected_p2")
LOG = owned("analysis_pipeline/logs/sequential_vaccination_transition/v6_r0_2_selected_p2")
P2 = owned("analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p2/plot_receipt.json")
ADDITION = owned("analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p2_add_chunk12/plot_receipt.json")
POINT = (15, 10)


def read_json(path):
    path = owned(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            return json.load(stream)
    return json.loads(path.read_text(encoding="utf-8"))


def checked_record(item, copies):
    local = copies.get(item["path"], item)
    actual = record(local["path"])
    if actual != {key: local[key] for key in ("path", "bytes", "sha256")} or any(actual[key] != item[key] for key in ("bytes", "sha256")):
        raise ValueError("selected p2 source changed: " + item["path"])
    return actual


def load_chunk(index, objective, item, copies, prepared_rows):
    records = [checked_record(item, copies)]
    chunk = read_json(records[0]["path"])
    if chunk.get("status") not in ("valid", "valid_with_warnings") or chunk.get("error_count") != 0 or chunk.get("errors") != [] or chunk.get("cell_count") != 10201 or chunk.get("row_count") != 101 or chunk["binding"]["chunk_index"] != index:
        raise ValueError("the selected compact chunk is not accepted")
    if len(chunk["final_rows"]) != 101:
        raise ValueError("the selected chunk lacks its 101 final rows")
    rows, point = [], None
    for total, entry in enumerate(chunk["final_rows"]):
        current = checked_record(entry, copies); records.append(current)
        row = read_json(current["path"]); source = row["source"]
        if row["binding"] != chunk["binding"] or source != prepared_rows[(index, total)] or (source["profile"], source["r0"], source["objective"]) != ("v6", 2.0, objective) or len(row["cells"]) != 101:
            raise ValueError("selected row identity or coordinate inventory differs")
        for budget, cell in enumerate(row["cells"]):
            b, c = cell["vaccine_only"], cell["sequential"]
            if cell["budget_index"] != budget or cell["vaccine_budget"] != budget / 100 or source["initial_intensity"] != total / 100 or b["coverage8"] != c["coverage8"] or b["protected8"] != c["protected8"]:
                raise ValueError("selected coordinates or frozen-B semantics differ")
            for audit in (cell["B_audit"], cell["C_audit"]):
                if audit["status"] not in ("valid", "valid_with_warnings") or audit["error_count"] != 0 or audit["numerical_evaluation_failure_count"] != 0 or audit["attempted_distinct_starts"] != audit["expected_distinct_starts"] or not np.isfinite(audit["scaled_gap"]) or not 0 <= audit["scaled_gap"] <= 1e-6:
                    raise ValueError("a recorded independent audit failed")
            rows.append({"total_index": total, "budget_index": budget, "initial_intensity": total / 100, "vaccine_budget": budget / 100, "vmin": source["vmin"], "sequential_final": c["objective_per_capita"], "sequential_vaccine_preference_pp": preference(c["coverage8"], source["contacts8"], source["population_weights8"]), "sequential_npi_preference_pp": preference(c["screening4"], source["contacts4"], source["screening_weights4"]), "B_audit_gap": cell["B_audit"]["scaled_gap"], "C_audit_gap": cell["C_audit"]["scaled_gap"], "warning_count": len(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"]))})
            if (total, budget) == POINT:
                point = {"objective": objective, "source_row": current, "source": source, "cell": cell}
    frame = pd.DataFrame(rows).sort_values(["budget_index", "total_index"])
    if not np.isfinite(frame.drop(columns="vmin").to_numpy(float)).all() or (frame.sequential_final < -1e-12).any() or point is None:
        raise ValueError("selected figure has invalid values")
    if not point["source"]["vmin"] > POINT[1] / 100 or point["cell"]["sequential"]["npi_total"] <= 0:
        raise ValueError("the example must have insufficient vaccine for direct withdrawal and nonzero transitional NPI")
    return frame, point, records


def verify_sources():
    p2, addition = read_json(P2), read_json(ADDITION)
    if p2["status"] != "complete_partial_preview" or addition["status"] != "complete_partial_preview_addition" or addition["source_chunk"] != 12:
        raise ValueError("the requested p2 and chunk12 addition receipts are required")
    records = [record(P2), record(ADDITION), checked_record(addition["preserved_p2_receipt"], {}), checked_record(p2["snapshot"], {}), checked_record(p2["source_prepared"], {})]
    if addition["source_prepared"] != p2["source_prepared"]:
        raise ValueError("the selected sources use different prepared grids")
    snapshot = read_json(p2["snapshot"]["path"])
    copies = {item["source_path"]: item for item in snapshot["copied_files"]}
    prepared = read_json(p2["source_prepared"]["path"])
    prepared_rows = {(row["chunk_index"], row["total_index"]): row for row in prepared["rows"]}
    death_source = "outputs/sequential_vaccination_transition/v2_restart/chunks/chunk_13/chunk.json"
    death_item = {**copies[death_source], "path": death_source}
    selections = ((12, "cumulative_infections", addition["source_chunk_record"], {}), (13, "deaths", death_item, copies))
    results = []
    for index, objective, chunk, mapping in selections:
        filename = f"v6_{objective}_r0_2.png"
        image = addition["artifact"] if index == 12 else next(item for item in p2["artifacts"] if Path(item["path"]).name == filename)
        records.append(checked_record(image, {}))
        frame, point, selected_records = load_chunk(index, objective, chunk, mapping, prepared_rows)
        records.extend(selected_records)
        results.append((objective, frame, point, p2["colour_scales"][objective]))
    return results, list({item["path"]: item for item in records}.values())


def render_selected(objective, frame, limits):
    factor, unit = plot.UNITS[objective]
    source_limits = dict(limits)
    if objective == "deaths":
        limits = {**limits, "burden": float(50 * np.ceil(factor * frame.sequential_final.max() / 50))}
    burden_title = "Eventual cumulative infections" if objective == "cumulative_infections" else "Eventual deaths"
    specs = ((factor * frame.sequential_final.to_numpy().reshape(101, 101), burden_title, unit, "magma", plot.Normalize(0, limits["burden"])), (frame.sequential_vaccine_preference_pp.to_numpy().reshape(101, 101), "Vaccine allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])), (frame.sequential_npi_preference_pp.to_numpy().reshape(101, 101), "NPI allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])))
    figure, axes = plot.plt.subplots(1, 3, figsize=(12.6, 3.8))
    figure.subplots_adjust(left=.065, right=.925, bottom=.20, top=.89, wspace=.45)
    path = owned(FIGURES / f"v6_{objective}_r0_2.png")
    try:
        for axis, spec in zip(axes, specs, strict=True):
            plot.draw_panel(figure, axis, *spec, frame)
        with path.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=240, facecolor="white", bbox_inches="tight", pad_inches=.01)
    finally:
        plot.plt.close(figure)
    csv_path = owned(DATA / f"v6_{objective}_r0_2.csv")
    frame.to_csv(csv_path, index=False, mode="x")
    return {"objective": objective, "figure": record(path), "pixels": list(plot.plt.imread(path).shape[1::-1]), "figure_data": record(csv_path), "colour_scale": limits, "source_colour_scale": source_limits, "source_subplots": [1, 4, 5]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    results, records = verify_sources()
    if args.check_only:
        print(json.dumps({"status": "valid", "combinations": 2, "cells": 20402, "source_subplots": [1, 4, 5]})); return
    if DATA.exists() or LOG.exists() or FIGURES.exists():
        raise FileExistsError("preserve existing selected figures, data and receipts")
    originals = [record(path) for path in owned("figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2").glob("*.png")]
    for path in (DATA, LOG, FIGURES):
        owned(path).mkdir(parents=True)
    started = datetime.now(timezone.utc).isoformat()
    plot.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
    artifacts = [render_selected(objective, frame, limits) for objective, frame, _, limits in results]
    points_path = owned(DATA / "selected_points.json")
    write_json(points_path, {"profile": "v6", "r0": 2, "initial_intensity": POINT[0] / 100, "vaccine_budget": POINT[1] / 100, "selection": "same interior grid coordinate for comparing objectives; below Vmin and nonzero transitional NPI in both cases", "points": [point for _, _, point, _ in results]})
    if any(record(item["path"]) != item for item in [*records, *originals]):
        raise ValueError("an existing source or preview changed during rendering")
    receipt = {"status": "complete", "error_count": 0, "started_at_utc": started, "finished_at_utc": datetime.now(timezone.utc).isoformat(), "plotter": record(__file__), "shared_plotters": [record(plot.__file__), record("analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart_partial.py")], "source_records": records, "selected_points": record(points_path), "artifacts": artifacts, "canvas_pixels": [3024, 912], "dpi": 240, "crop_to_content": True, "outer_padding_inches": .01, "source_subplots": [1, 4, 5], "cell_count": 20402, "source_partial_preview": True, "smoothing_applied": False, "optimizer_invoked": False, "original_preview_figures_unchanged": originals}
    write_json(owned(LOG / "plot_receipt.json"), receipt)
    print(json.dumps({"status": "complete", "artifacts": artifacts, "receipt": record(LOG / "plot_receipt.json")}), flush=True)


if __name__ == "__main__":
    main()
