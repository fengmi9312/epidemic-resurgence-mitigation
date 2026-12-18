"""Draw isolated successful-chunk previews without claiming full-grid acceptance."""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path, PurePosixPath
import re

from . import plot_joint_vaccination_transition as plot
from experiments.joint_vaccination_transition.grid_refinement import neighbor_coordinates
from experiments.joint_vaccination_transition.refinement_run import check_local_audit, check_strong_coverage, summary_record

ROOT = plot.ROOT
MANIFEST = "a030652cc616db8d27373fc4e761e7e25a2bd3411d694066f5b31df4762db0fd"
STATUS = "partial_compute_success_not_full_validation"
PLOT_FIELDS = ("row_id", "profile", "r0", "objective", "total_index", "budget_index", "initial_intensity", "vaccine_budget", "vmin", "joint_final", "sequential_final", "npi_total", "vaccine_used", "vaccine_preference_pp", "npi_preference_pp", "elapsed_seconds")


def owned(path, owner):
    path, owner = Path(path).absolute(), Path(owner).absolute()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner) or path.resolve() != path or owner.resolve() != owner:
        raise ValueError("preview path escapes its repository owner or follows a link")
    return path


def read(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def check_binding(record, expected):
    if any(record.get(key) != value for key, value in expected.items()):
        raise ValueError("partial-preview scientific provenance differs")


def check_recorded_neighbor_audit(audit, cells):
    expected = {(i, j) for i, row in enumerate(cells) for j, cell in enumerate(row) if cell["chosen_method"] != "analytic_sufficient"}
    lookup = {(item["row_index"], item["budget_column"]): item for item in audit["cells"]}
    if audit.get("local_optimization") is not False or set(lookup) != expected or len(lookup) != len(audit["cells"]) or audit.get("coverage_count") != len(expected) or audit.get("skipped_sufficient_count") != 10201 - len(expected):
        raise ValueError("recorded direct-neighbor audit has incomplete coordinate coverage")
    for (i, j), item in lookup.items():
        gap = item["scaled_gap"]
        if not plot.np.isfinite(gap) or not 0 <= gap <= 1e-6 or item.get("evaluation_failure_count", 0) != 0 or item["comparisons"] != len(neighbor_coordinates(i, j, 101, 101)):
            raise ValueError("recorded direct-neighbor audit failed its hard gate")
    if audit.get("max_scaled_gap") != max((item["scaled_gap"] for item in lookup.values()), default=0.0) or audit.get("evaluation_failure_count") != 0 or audit.get("comparison_count") != sum(item["comparisons"] for item in lookup.values()):
        raise ValueError("recorded direct-neighbor audit summary differs from cell records")
    return lookup


def verify_snapshot(snapshot_path):
    snapshot_path = owned(snapshot_path, ROOT / "logs")
    snapshot = read(snapshot_path)
    identifier = snapshot["snapshot_id"]
    if not re.fullmatch(r"v3_partial_preview_[a-zA-Z0-9_]+", identifier) or snapshot.get("status") != STATUS or snapshot.get("full_scientific_acceptance") is not False or snapshot.get("manifest_sha256") != MANIFEST:
        raise ValueError("expected an explicitly partial v3 snapshot")
    data = owned(ROOT / snapshot["data_root"], ROOT / "outputs/joint_vaccination_transition")
    destination = owned(ROOT / snapshot["figure_root"], ROOT / "figures/tmp")
    if data.name != identifier or destination.name != "joint_vaccination_transition_" + identifier.replace("_preview_", "_"):
        raise ValueError("snapshot and new preview owners must have matching names")
    inventory = {}
    for item in snapshot["files"]:
        relative = PurePosixPath(item["path"])
        if relative.is_absolute() or ".." in relative.parts or "\\" in item["path"] or item["path"] in inventory:
            raise ValueError("ambiguous or duplicate partial-snapshot file")
        path = owned(data / relative.as_posix(), data)
        if path.stat().st_size != item["bytes"] or plot.sha256(path) != item["sha256"]:
            raise ValueError("partial-snapshot file digest differs: " + item["path"])
        inventory[item["path"]] = item["sha256"]
    def required(relative):
        if relative not in inventory:
            raise ValueError("snapshot inventory omits required file: " + relative)
        return owned(data / relative, data)
    manifest_path = required("provenance/input_manifest.json")
    if plot.sha256(manifest_path) != MANIFEST:
        raise ValueError("partial snapshot contains a different scientific manifest")
    manifest = read(manifest_path)
    binding = {"manifest_sha256": MANIFEST, **manifest["seed_binding"]}
    if snapshot["binding"] not in (binding, manifest["seed_binding"]):
        raise ValueError("snapshot binding must equal the frozen manifest's complete seed and lineage pins")
    prepared_path = required("provenance/prepared.json.gz")
    adoption_path = required("provenance/adoption.json")
    prepared, preflight, adoption = (read(p) for p in (prepared_path, required("provenance/preflight.json"), adoption_path))
    for record in (prepared, preflight, adoption):
        check_binding(record, binding)
    for record in (preflight, adoption):
        if record.get("status") not in ("valid", "valid_with_warnings") or record.get("error_count") != 0:
            raise ValueError("partial preview still requires original preflight/adoption success")
    if preflight["prepared_sha256"] != plot.sha256(prepared_path) or preflight["adoption_sha256"] != plot.sha256(adoption_path) or adoption["seed_row_digests"] != manifest["seed_row_digests"]:
        raise ValueError("prepared sources or original seed-adoption binding differs")
    sources = prepared["rows"]
    if len(sources) != 3636 or [s["row_id"] for s in sources] != manifest["expected_row_ids"]:
        raise ValueError("prepared source identity differs from the frozen full grid")
    selected = snapshot["selected_chunks"]
    indices = [chunk["chunk_index"] for chunk in selected]
    if not indices or len(set(indices)) != len(indices) or any(isinstance(i, bool) or not isinstance(i, int) or not 0 <= i < 36 for i in indices):
        raise ValueError("partial snapshot requires distinct selected chunk indices")
    accounting = {}
    for line in snapshot["accounting"].splitlines():
        fields = line.strip().split("|")
        if len(fields) < 8 or fields[0] in accounting:
            raise ValueError("partial snapshot accounting is incomplete or duplicated")
        accounting[fields[0]] = fields
    if accounting.get("38483357", [None, None, None])[1:3] != ["COMPLETED", "0:0"]:
        raise ValueError("original preflight lacks successful scheduler accounting")
    for chunk in selected:
        if not re.fullmatch(r"[0-9]+_[0-9]+", chunk["job_id"]) or int(chunk["job_id"].split("_")[1]) != chunk["chunk_index"] or chunk.get("state") != "COMPLETED" or chunk.get("exit_code") != "0:0":
            raise ValueError("selected chunk must match a successful COMPLETED/0:0 array element")
        if accounting.get(chunk["job_id"], [None, None, None])[1:3] != ["COMPLETED", "0:0"]:
            raise ValueError("selected success differs from the saved scheduler accounting")
    return snapshot, data, destination, inventory, manifest, binding, sources


def chunk_frame(chunk, data, inventory, manifest, binding, sources):
    index = chunk["chunk_index"]
    selected = sorted((s for s in sources if s["chunk_index"] == index), key=lambda s: s["total_index"])
    if len(selected) != 101 or [s["total_index"] for s in selected] != list(range(101)) or any(tuple(s[k] for k in ("profile", "r0", "objective")) != tuple(chunk[k] for k in ("profile", "r0", "objective")) for s in selected):
        raise ValueError("selected combination does not match the prepared sources")
    relative = f"receipts/chunk_{index:02d}.json"
    if relative not in inventory:
        raise ValueError("selected chunk receipt missing from inventory")
    receipt = read(owned(data / relative, data))
    check_binding(receipt, binding)
    if receipt.get("status") != "complete_pending_validation" or receipt.get("chunk_index") != index or receipt.get("row_count") != 101 or receipt.get("cell_count") != 10201 or set(receipt["row_digests"]) != {s["row_id"] for s in selected}:
        raise ValueError("selected chunk receipt lacks an exact complete grid")
    rows, records = [], []
    warnings = Counter()
    for source in selected:
        relative = f"rows/chunk_{index:02d}/{source['row_id']}.json.gz"
        if inventory.get(relative) != receipt["row_digests"][source["row_id"]]:
            raise ValueError("selected final row is not bound to the successful chunk receipt")
        row = read(owned(data / relative, data))
        check_binding(row, binding)
        if row.get("source") != source or row.get("row_id") != source["row_id"] or row.get("stage") != "final" or row.get("seed_row_sha256") != manifest["seed_row_digests"][source["row_id"]] or [c["budget_index"] for c in row["cells"]] != list(range(101)):
            raise ValueError("partial final-row source, coordinates or seed digest differs")
        rows.append(row["cells"])
        for cell in row["cells"]:
            budget = cell["budget_index"] / 100
            expected_method = "analytic_sufficient" if source["vmin"] is not None and budget + 1e-12 >= source["vmin"] else ("zero_budget" if budget == 0 else "joint_search")
            if cell["chosen_method"] != expected_method:
                raise ValueError("recorded sufficient-vaccine classification differs from source V_min")
            summary = summary_record(source, cell)
            records.append({key: summary[key] for key in PLOT_FIELDS})
            warnings.update(cell.get("search_warnings", []))
            warnings.update(cell.get("grid_refinement", {}).get("warnings", []))
    check_strong_coverage(receipt["diagnostics"])
    local_lookup = check_local_audit(receipt["local_audit"], rows, 1e-6)
    neighbor = receipt["neighbor_audit"]
    neighbor_lookup = check_recorded_neighbor_audit(neighbor, rows)
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            detail, adjacent, local = cell["grid_refinement"], neighbor_lookup.get((i, j), {}), local_lookup.get((i, j), {})
            expected_detail = {"final_neighbor_scaled_gap": adjacent.get("scaled_gap", 0.0), "final_policy_jump": adjacent.get("policy_jump", 0.0),
                               "final_local_scaled_gap": local.get("scaled_gap", 0.0), "final_local_starts_attempted": local.get("local_starts_attempted", 0),
                               "final_local_expected_starts": local.get("local_expected_starts", 0), "final_local_unsuccessful_count": local.get("local_unsuccessful_count", 0)}
            if any(detail.get(key) != value for key, value in expected_detail.items()):
                raise ValueError("stored row diagnostics differ from recorded chunk audits")
    frame = plot.pd.DataFrame(records)
    plot.ordered_grid(frame)
    report = {**chunk, "row_count": 101, "cell_count": len(frame), "warning_counts": dict(sorted(warnings.items())),
              "chunk_warnings": receipt["diagnostics"].get("warnings", []), "shortage_cells": receipt["local_audit"]["coverage_count"],
              "local_unsuccessful_count": sum(c["local_unsuccessful_count"] for c in receipt["local_audit"]["cells"]),
              "max_local_scaled_gap": receipt["local_audit"]["max_scaled_gap"], "max_neighbor_scaled_gap": neighbor["max_scaled_gap"]}
    return frame, report


def render_combination(rows, chunk, limits, destination, dpi, selected_count):
    grid = plot.ordered_grid(rows)
    objective = chunk["objective"]
    factor, unit = plot.UNITS[objective]
    def values(name):
        return grid[name].to_numpy(float).reshape(101, 101)
    gain = factor * (values("sequential_final") - values("joint_final"))
    if gain.min() < -1e-6 * max(1.0, limits["burden"]):
        raise ValueError("joint policy is worse than its sequential incumbent")
    pref = limits["preference"]
    specs = [
        (factor * values("joint_final"), "Eventual epidemic burden", unit, "magma", plot.Normalize(0, limits["burden"])),
        (gain, "Gain over sequential search", "Burden reduction (" + ("percentage points" if objective == "cumulative_infections" else "per 100,000") + ")", "viridis", plot.Normalize(limits["gain_min"], limits["gain"])),
        (100 * values("npi_total"), "Transitional NPI intensity", "Population-weighted intensity (%)", "viridis", plot.Normalize(0, 100)),
        (values("vaccine_preference_pp"), "Vaccine allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-pref, vmax=pref)),
        (values("npi_preference_pp"), "Transitional NPI allocation", "Contact preference (pp)", "RdBu_r", plot.TwoSlopeNorm(0, vmin=-pref, vmax=pref)),
        (values("elapsed_seconds"), "Measured work per cell", "Wall time including refinements (s)", "cividis", plot.Normalize(0, limits["time"])),
    ]
    figure, axes = plot.plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.18, top=0.855, wspace=0.45, hspace=0.43)
    for axis, spec in zip(axes.flat, specs, strict=True):
        plot.draw_panel(figure, axis, *spec, rows)
    figure.suptitle(f"Joint vaccination and transitional NPIs · {chunk['profile']} · $R_0={chunk['r0']:g}$", fontsize=16, y=0.975)
    figure.text(0.5, 0.928, "PARTIAL PREVIEW - full validation pending", ha="center", fontsize=11, color="#9a3b19", weight="bold")
    figure.text(0.5, 0.89, f"Objective: {objective.replace('_', ' ')}; chunk {chunk['chunk_index']}; 101 × 101 conditions; {selected_count}/36 chunks shown", ha="center", fontsize=9, color="#555555")
    figure.text(0.5, 0.082, r"Dashed line: $B=V_{\min}$; sufficient protection permits direct withdrawal.", ha="center", fontsize=9)
    figure.text(0.5, 0.05, "Unsmoothed allocations. Colour scales are shared within each objective among the selected successful chunks.", ha="center", fontsize=8)
    figure.text(0.5, 0.02, "Finite-search preview; full-grid acceptance, global optimality and minimum NPI resource use are not certified.", ha="center", fontsize=8, color="#666666")
    output = owned(destination / f"{chunk['profile']}_{objective}_r0_{chunk['r0']:g}.png", destination)
    try:
        with output.open("xb") as stream:
            figure.savefig(stream, format="png", dpi=dpi, facecolor="white")
    finally:
        plot.plt.close(figure)
    return output


def render(snapshot_path, dpi=240):
    if dpi != 240:
        raise ValueError("this partial preview fixes dpi=240 for 3024-by-1920 figures")
    snapshot, data, destination, inventory, manifest, binding, sources = verify_snapshot(snapshot_path)
    log = owned(ROOT / "analysis_pipeline/logs/joint_vaccination_transition" / snapshot["snapshot_id"], ROOT / "analysis_pipeline/logs")
    receipt_path = owned(log / "preview_plot_receipt.json", log)
    targets = [owned(destination / f"{c['profile']}_{c['objective']}_r0_{c['r0']:g}.png", destination) for c in snapshot["selected_chunks"]]
    if len(set(targets)) != len(targets) or any(path.exists() for path in [*targets, receipt_path]):
        raise FileExistsError("partial preview refuses to overwrite any existing image or receipt")
    originals = {path: plot.sha256(path) for owner in (ROOT / "figures/plots", plot.DESTINATION) for path in owner.rglob("*.png")}
    frames, reports = [], []
    for chunk in snapshot["selected_chunks"]:
        frame, report = chunk_frame(chunk, data, inventory, manifest, binding, sources)
        frames.append(frame)
        reports.append(report)
        print(f"checked chunk {chunk['chunk_index']}: 101 rows, 10201 cells", flush=True)
    combined = plot.pd.concat(frames, ignore_index=True)
    limits = {}
    for objective, current in combined.groupby("objective"):
        factor = plot.UNITS[objective][0]
        limits[objective] = {"burden": 100 if objective == "cumulative_infections" else max(1.0, factor * current.joint_final.max()),
                             "gain": max(0.001, factor * (current.sequential_final - current.joint_final).max()),
                             "gain_min": min(0.0, factor * (current.sequential_final - current.joint_final).min()),
                             "preference": max(5.0, 5 * plot.np.ceil(plot.np.abs(current[["vaccine_preference_pp", "npi_preference_pp"]].to_numpy()).max() / 5)),
                             "time": max(1.0, current.elapsed_seconds.max())}
    owned(destination, ROOT / "figures/tmp").mkdir(parents=True, exist_ok=True)
    plot.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9})
    artifacts = []
    for chunk, frame in zip(snapshot["selected_chunks"], frames, strict=True):
        path = render_combination(frame, chunk, limits[chunk["objective"]], destination, dpi, len(frames))
        with plot.Image.open(path) as picture:
            pixels = list(picture.size)
        if pixels != [3024, 1920]:
            raise ValueError("partial preview has unexpected dimensions")
        artifacts.append({"path": path.relative_to(ROOT).as_posix(), "sha256": plot.sha256(path), "pixels": pixels, "chunk_index": chunk["chunk_index"]})
        print(f"rendered {path.name}", flush=True)
    if any(plot.sha256(path) != digest for path, digest in originals.items()):
        raise RuntimeError("an earlier temporary or curated figure changed")
    receipt = {"status": "partial_preview", "full_scientific_acceptance": False, "created_at_utc": datetime.now(timezone.utc).isoformat(),
               "snapshot": Path(snapshot_path).resolve().relative_to(ROOT).as_posix(), "snapshot_sha256": plot.sha256(snapshot_path),
               "snapshot_id": snapshot["snapshot_id"], "source_root": data.relative_to(ROOT).as_posix(), "manifest_sha256": MANIFEST,
               "figure_count": len(artifacts), "cell_count": len(combined), "allocation_smoothing_applied": False, "secondary_selection_applied": False,
               "scientific_note": "Successful compute chunks only. Original preflight, source/row hashes and recorded local audits checked. Full-grid independent validation and aggregation remain pending; no scientific acceptance is claimed.",
               "colour_scales": limits, "chunks": reports, "artifacts": artifacts, "unchanged_prior_images": len(originals),
               "prior_image_sha256": {p.relative_to(ROOT).as_posix(): digest for p, digest in originals.items()}}
    owned(log, ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    with receipt_path.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    print(json.dumps(render(args.snapshot, args.dpi), ensure_ascii=False, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
