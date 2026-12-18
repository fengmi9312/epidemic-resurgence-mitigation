"""Add the completed chunk-12 repair to the preserved Sequential p2 preview."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json

from . import plot_sequential_vaccination_transition_restart as complete
from . import plot_sequential_vaccination_transition_restart_partial as partial
from . import plot_sequential_vaccination_transition_restart_partial_p2 as p2


ROOT = complete.ROOT
CHUNK = 12
MANIFEST_SHA256 = "a0d3657a705423b3ce88a015789be36f4ca2310410350ec3694b6464e72b40c0"
SOURCE = ROOT / "outputs/sequential_vaccination_transition/v2_restart_repair0_12_r1/chunks/chunk_12"
DESTINATION = ROOT / "figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2"
PRIOR_RECEIPT = ROOT / "analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p2/plot_receipt.json"
LOG = ROOT / "analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p2_add_chunk12"
TARGET = DESTINATION / "v6_cumulative_infections_r0_2.png"
EXPECTED_CHUNK = {
    "path": "outputs/sequential_vaccination_transition/v2_restart_repair0_12_r1/chunks/chunk_12/chunk.json",
    "bytes": 22072,
    "sha256": "01c10fccc88ede7a96cd7b47cfa02202821a4b14b51b1c74e069977faf8b950e",
}


def _record_part(item):
    return {key: item[key] for key in ("path", "bytes", "sha256")}


def _verify_prior_receipt():
    receipt = p2.read_json(PRIOR_RECEIPT)
    if receipt.get("status") != "complete_partial_preview" or receipt.get("figure_count") != 34 or receipt.get("full_grid_validation") is not False:
        raise ValueError("preserved 34-figure p2 receipt required")
    if receipt.get("selected_chunks") != [i for i in range(36) if i not in (0, 12)]:
        raise ValueError("preserved p2 source mapping differs")
    if len(receipt.get("artifacts", [])) != 34 or TARGET.relative_to(ROOT).as_posix() in {item["path"] for item in receipt["artifacts"]}:
        raise ValueError("preserved p2 artifact inventory differs")
    for item in receipt["artifacts"]:
        if complete.record(ROOT / item["path"]) != _record_part(item):
            raise ValueError("a preserved p2 image changed: " + item["path"])
    scales = receipt.get("colour_scales", {}).get("cumulative_infections")
    if set(scales or {}) != {"burden", "improvement", "preference"}:
        raise ValueError("preserved cumulative-infections colour scale missing")
    return receipt, complete.record(PRIOR_RECEIPT)


def verify():
    import pandas as pd

    prior_receipt, prior_receipt_record = _verify_prior_receipt()
    chunk_path = SOURCE / "chunk.json"
    chunk_record = complete.record(chunk_path)
    if chunk_record != EXPECTED_CHUNK:
        raise ValueError("local chunk-12 record differs from the verified remote result")
    chunk = p2.read_json(chunk_path)
    if (chunk.get("schema_version"), chunk.get("status"), chunk.get("error_count"), chunk.get("errors"), chunk.get("row_count"), chunk.get("cell_count")) != ("2.0", "valid_with_warnings", 0, [], 101, 10201):
        raise ValueError("chunk-12 compact gate failed")
    binding = chunk.get("binding", {})
    if binding.get("chunk_index") != CHUNK or binding.get("manifest_sha256") != MANIFEST_SHA256:
        raise ValueError("chunk-12 manifest binding differs")
    expected_rows = [f"outputs/sequential_vaccination_transition/v2_restart_repair0_12_r1/chunks/chunk_12/rows/row_{i:03d}.json.gz" for i in range(101)]
    if [item.get("path") for item in chunk.get("final_rows", [])] != expected_rows:
        raise ValueError("chunk-12 final-row ledger differs")

    manifest = p2.read_json(complete.MANIFEST)
    baseline_path = complete.owned(ROOT / manifest["source_binding"]["root"] / "summary.csv.gz", ROOT)
    baseline_record = complete.record(baseline_path)
    if baseline_record["sha256"] != manifest["source_binding"]["pins"]["summary_sha256"]:
        raise ValueError("original Sequential summary differs from its pin")
    prepared_path = complete.owned(ROOT / manifest["source_binding"]["root"] / "prepared.json.gz", ROOT)
    prepared_record = complete.record(prepared_path)
    if prepared_record["sha256"] != manifest["source_binding"]["pins"]["prepared_sha256"]:
        raise ValueError("original Sequential prepared source differs from its pin")
    prepared = p2.read_json(prepared_path)
    source_rows = {(row["chunk_index"], row["total_index"]): row for row in prepared["rows"]}
    if len(source_rows) != 3636 or len(prepared["rows"]) != 3636:
        raise ValueError("prepared source coordinate inventory incomplete")

    records = []
    source_records = [chunk_record]
    for index, item in enumerate(chunk["final_rows"]):
        path = ROOT / item["path"]
        record = complete.record(path)
        if record != item:
            raise ValueError(f"chunk-12 row {index} differs from its hash ledger")
        source_records.append(record)
        row = p2.read_json(path)
        source = row.get("source", {})
        if source != source_rows.get((CHUNK, index)) or source.get("total_index") != index or len(row.get("cells", [])) != 101:
            raise ValueError(f"chunk-12 row {index} source or coverage differs")
        for budget, cell in enumerate(row["cells"]):
            if cell.get("budget_index") != budget or cell.get("vaccine_budget") != budget / 100:
                raise ValueError("chunk-12 budget coordinate differs")
            b, c = cell["vaccine_only"], cell["sequential"]
            records.append({
                **{key: source[key] for key in ("row_id", "profile", "r0", "objective", "total_index", "initial_intensity", "vmin")},
                "chunk_index": CHUNK,
                "budget_index": budget,
                "vaccine_budget": budget / 100,
                "B_final": b["objective_per_capita"],
                "sequential_final": c["objective_per_capita"],
                "sequential_npi_total": c["npi_total"],
                "sequential_vaccine_used": c["vaccine_used"],
                "sequential_vaccine_preference_pp": partial.preference(c["coverage8"], source["contacts8"], source["population_weights8"]),
                "sequential_npi_preference_pp": partial.preference(c["screening4"], source["contacts4"], source["screening_weights4"]),
                "B_audit_gap": cell["B_audit"]["scaled_gap"],
                "C_audit_gap": cell["C_audit"]["scaled_gap"],
                "warning_count": len(set(cell["B_audit"]["warnings"] + cell["C_audit"]["warnings"])),
            })
    baseline = pd.read_csv(baseline_path, usecols=["row_id", "profile", "r0", "objective", "total_index", "budget_index", "sequential_final"], float_precision="round_trip")
    frame = partial.verify_frame(partial.add_baseline(pd.DataFrame(records), baseline), 1)
    if set(zip(frame.profile, frame.r0, frame.objective, strict=True)) != {("v6", 2.0, "cumulative_infections")}:
        raise ValueError("chunk-12 preview identity differs")
    digest = hashlib.sha256(json.dumps(source_records, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return {
        "frame": frame,
        "chunk": chunk,
        "source_records": source_records,
        "source_records_sha256": digest,
        "prior_receipt": prior_receipt,
        "prior_receipt_record": prior_receipt_record,
        "baseline_record": baseline_record,
        "prepared_record": prepared_record,
    }


def render(dpi=240):
    if dpi != 240:
        raise ValueError("additive p2 preview uses dpi=240")
    checked = verify()
    if TARGET.exists() or (LOG / "plot_receipt.json").exists():
        raise FileExistsError("additive chunk-12 preview refuses to overwrite its image or receipt")
    limits = checked["prior_receipt"]["colour_scales"]["cumulative_infections"]
    rows = checked["frame"].sort_values(["budget_index", "total_index"])
    from . import plot_joint_vaccination_transition as plot

    factor, unit = plot.UNITS["cumulative_infections"]
    def values(name):
        return rows[name].to_numpy(float).reshape(101, 101)
    specs = [
        (factor * values("sequential_final"), "Sequential eventual burden", unit, "magma", plot.Normalize(0, limits["burden"])),
        (factor * (values("source_sequential_final") - values("sequential_final")), "Improvement over original sequential", "Burden reduction (percentage points)", "BrBG", plot.TwoSlopeNorm(0, vmin=-limits["improvement"], vmax=limits["improvement"])),
        (100 * values("sequential_npi_total"), "Sequential NPI intensity", "Population-weighted intensity (%)", "viridis", plot.Normalize(0, 100)),
        (values("sequential_vaccine_preference_pp"), "Sequential vaccine allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])),
        (values("sequential_npi_preference_pp"), "Sequential NPI allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-limits["preference"], vmax=limits["preference"])),
        (100 * values("sequential_vaccine_used"), "Actual vaccine use", "Population-weighted coverage (%)", "cividis", plot.Normalize(0, 100)),
    ]
    plot.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
    figure, axes = plot.plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.19, top=0.85, wspace=0.45, hspace=0.43)
    started = datetime.now(timezone.utc)
    try:
        for axis, spec in zip(axes.flat, specs, strict=True):
            plot.draw_panel(figure, axis, *spec, rows)
        figure.suptitle("PARTIAL PREVIEW: vaccination first, then transitional NPIs", fontsize=14, y=0.975)
        figure.text(0.5, 0.925, "v6  |  $R_0=2$  |  cumulative infections  |  101 x 101 conditions", ha="center", fontsize=10)
        figure.text(0.5, 0.885, "35/36 completed combinations shown; repaired chunk 12 added, chunk 0 still running", ha="center", fontsize=10, color="#a33900")
        figure.text(0.5, 0.10, r"Dashed $B=V_{\min}$: source feasibility reference. Positive improvement means lower new burden.", ha="center", fontsize=8)
        figure.text(0.5, 0.065, "Unsmoothed; uses the preserved p2 objective scale; negative improvements retained.", ha="center", fontsize=8)
        figure.text(0.5, 0.028, "Compact chunk gate passed; full 36-combination validation and detailed-history download remain pending.", ha="center", fontsize=8, color="#666666")
        with complete.owned(TARGET, DESTINATION).open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plot.plt.close(figure)
    with plot.Image.open(TARGET) as image:
        pixels = list(image.size)
    if pixels != [3024, 1920]:
        raise ValueError("unexpected additive preview dimensions")
    after = verify()
    if after["source_records_sha256"] != checked["source_records_sha256"] or after["prior_receipt_record"] != checked["prior_receipt_record"]:
        raise ValueError("additive preview source changed while rendering")
    artifact = {**complete.record(TARGET), "pixels": pixels}
    receipt = {
        "status": "complete_partial_preview_addition",
        "started_at_utc": started.isoformat(),
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_chunk": CHUNK,
        "source_job": {"id": "38551101", "state": "COMPLETED", "exit_code": "0:0"},
        "source_manifest_sha256": MANIFEST_SHA256,
        "source_file_count": len(checked["source_records"]),
        "source_records_sha256": checked["source_records_sha256"],
        "source_chunk_record": checked["source_records"][0],
        "baseline_summary": checked["baseline_record"],
        "source_prepared": checked["prepared_record"],
        "preserved_p2_receipt": checked["prior_receipt_record"],
        "selected_chunks_after_addition": sorted([*checked["prior_receipt"]["selected_chunks"], CHUNK]),
        "combination_count_after_addition": 35,
        "remaining_chunk": 0,
        "cell_count": len(checked["frame"]),
        "row_count": int(checked["frame"].row_id.nunique()),
        "maximum_scaled_gap": float(checked["frame"][["B_audit_gap", "C_audit_gap"]].to_numpy().max()),
        "warning_occurrences": int(checked["frame"].warning_count.sum()),
        "colour_scale": limits,
        "full_grid_validation": False,
        "compact_preview_only": True,
        "detailed_history_downloaded": False,
        "allocation_smoothing_applied": False,
        "secondary_selection_applied": False,
        "optimizer_invoked": False,
        "global_optimality_certified": False,
        "artifact": artifact,
    }
    complete.owned(LOG, ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    receipt_path = complete.owned(LOG / "plot_receipt.json", LOG)
    with receipt_path.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    if args.check_only:
        checked = verify()
        result = {
            "status": "verified_compact_partial_preview_source",
            "source_chunk": CHUNK,
            "source_file_count": len(checked["source_records"]),
            "source_records_sha256": checked["source_records_sha256"],
            "cell_count": len(checked["frame"]),
            "figure_created": False,
        }
    else:
        result = render(args.dpi)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
