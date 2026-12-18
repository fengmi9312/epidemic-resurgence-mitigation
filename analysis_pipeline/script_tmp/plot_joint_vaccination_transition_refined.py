"""Render hard-validated final-neighbor refinements without smoothing allocations."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from . import plot_joint_vaccination_transition as original

ROOT = original.ROOT
DEFAULT_CONFIG = ROOT / "config/experiments/joint_vaccination_transition_v3_refinement.json"
CURATED_BASELINE = ROOT / "logs/joint_vaccination_transition/v1/original_curated_figures.json"


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def _checked_gate(path, digest, binding):
    gate = _read(path)
    if gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0:
        raise ValueError(f"refined plot requires a passed hard gate: {path.name}")
    if gate.get("manifest_sha256") != digest or any(gate.get(key) != value for key, value in binding.items()):
        raise ValueError(f"refined plot source identity mismatch: {path.name}")
    return gate


def _figure_hashes(records, owner):
    """Read only explicitly recorded, owned files; reject ambiguous aliases."""
    hashes = {}
    for relative, expected in records.items():
        path = (ROOT / relative).absolute()
        if not path.is_relative_to(owner) or path.resolve() != path:
            raise ValueError(f"figure baseline path escapes its owner: {relative}")
        digest = original.sha256(path)
        if digest != expected:
            raise ValueError(f"figure differs from its accepted baseline: {relative}")
        hashes[path] = digest
    return hashes


def figure_baselines(settings):
    curated = _read(CURATED_BASELINE)["figures"]
    if len(curated) != 35:
        raise ValueError("expected 35 original curated images")
    originals = _figure_hashes(curated, ROOT / "figures/plots")
    baseline_path = settings.log_root / "original_tmp_figures.json"
    baseline = _read(baseline_path)["figures"]
    expected = {f"figures/tmp/joint_vaccination_transition_v1/{p}_{o}_r0_{r}.png" for p in original.PROFILES for o in original.OBJECTIVES for r in original.R0_VALUES}
    expected.update(f"figures/tmp/joint_vaccination_transition_v1/{p}_{o}_overview.png" for p in original.PROFILES for o in original.OBJECTIVES)
    if set(baseline) != expected:
        raise ValueError("temporary-image baseline must identify the 45 replaced figures")
    prior_path = ROOT / "analysis_pipeline/logs/joint_vaccination_transition" / settings.version / "validation.json"
    if prior_path.exists():
        prior = _read(prior_path)
        if prior.get("status") != "valid" or prior.get("error_count") != 0 or prior.get("original_tmp_baseline_sha256") != original.sha256(baseline_path):
            raise ValueError("prior refined rendering has no matching accepted baseline")
        current = {item["path"]: item["sha256"] for item in prior["artifacts"]}
        if set(current) != expected:
            raise ValueError("prior refined rendering does not cover the 45 figures")
    else:
        current = baseline
    _figure_hashes(current, original.DESTINATION)
    return originals, baseline_path


def render(dpi=240, config=DEFAULT_CONFIG):
    from experiments.joint_vaccination_transition.refinement_configuration import load_settings, load_manifest, verify_manifest, seed_binding

    if dpi < 72:
        raise ValueError("dpi must be at least 72")
    settings = load_settings(config)
    manifest = load_manifest(settings)
    verify_manifest(settings, manifest)
    source_root = settings.output_root
    digest = original.sha256(source_root / "input_manifest.json")
    binding = seed_binding(settings)
    _checked_gate(source_root / "preflight.json", digest, binding)
    cells_gate = _checked_gate(source_root / "cells_validation.json", digest, binding)
    gate = _checked_gate(source_root / "validation.json", digest, binding)
    if settings.version == "v3_refinement":
        from experiments.joint_vaccination_transition.refinement_run import check_local_gate
        for record in (cells_gate, gate):
            check_local_gate(record, 367236, settings.refinement["acceptance_scaled_tolerance"])
    for key, name in (("summary_sha256", "summary.csv.gz"), ("cells_validation_sha256", "cells_validation.json")):
        if gate.get(key) != original.sha256(source_root / name):
            raise ValueError(f"refined plot source changed: {name}")
    rows = original.pd.read_csv(source_root / "summary.csv.gz")
    if len(rows) != 367236 or rows.duplicated(["profile", "r0", "objective", "total_index", "budget_index"]).any():
        raise ValueError("expected exactly 367,236 distinct refined coordinates")
    expected_combinations = {(p, r, o) for p in original.PROFILES for r in original.R0_VALUES for o in original.OBJECTIVES}
    if set(rows[["profile", "r0", "objective"]].itertuples(index=False, name=None)) != expected_combinations:
        raise ValueError("refined grid has unexpected profile, R0 or objective")
    for _, combination in rows.groupby(["profile", "r0", "objective"]):
        original.ordered_grid(combination)
    originals, baseline = figure_baselines(settings)
    original.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9})
    outputs = []
    for objective in original.OBJECTIVES:
        current = rows[rows.objective == objective]
        factor, _ = original.UNITS[objective]
        preference = max(5.0, 5 * original.np.ceil(original.np.abs(current[["vaccine_preference_pp", "npi_preference_pp"]].to_numpy()).max() / 5))
        limits = {"burden": 100 if objective == "cumulative_infections" else max(1.0, factor * current.joint_final.max()),
                  "gain": max(0.001, factor * (current.sequential_final - current.joint_final).max()),
                  "preference": preference, "time": max(1.0, current.elapsed_seconds.max())}
        for profile in original.PROFILES:
            selected = current[current.profile == profile]
            for r0 in original.R0_VALUES:
                outputs.append(original.render_combination(selected[selected.r0 == r0], profile, r0, objective, limits, dpi))
            outputs.append(original.render_overview(selected, profile, objective, limits["burden"], dpi))
    if any(original.sha256(path) != value for path, value in originals.items()):
        raise RuntimeError("curated images changed during refined plotting")
    artifacts = []
    for path in outputs:
        with original.Image.open(path) as picture:
            pixels = list(picture.size)
        artifacts.append({"path": path.relative_to(ROOT).as_posix(), "sha256": original.sha256(path), "pixels": pixels})
    receipt = {"status": "valid", "error_count": 0, "figure_count": len(artifacts), "cell_count": len(rows),
               "config": settings.config_path.relative_to(ROOT).as_posix(), "source_root": source_root.relative_to(ROOT).as_posix(),
               "manifest_sha256": digest, **binding, "summary_sha256": gate["summary_sha256"],
               "validation_sha256": original.sha256(source_root / "validation.json"),
               "original_tmp_baseline": baseline.relative_to(ROOT).as_posix(), "original_tmp_baseline_sha256": original.sha256(baseline),
               "curated_baseline_sha256": original.sha256(CURATED_BASELINE), "unchanged_curated_figures": len(originals),
               "allocation_smoothing_applied": False, "artifacts": artifacts}
    from experiments.joint_vaccination_transition.io import write_json_atomic
    log_root = ROOT / "analysis_pipeline/logs/joint_vaccination_transition" / settings.version
    if settings.version == "v3_refinement":
        receipt.update(max_local_scaled_gap=gate["max_local_scaled_gap"], local_audit_coverage_count=gate["local_audit_coverage_count"])
    write_json_atomic(original.checked_destination(log_root / "validation.json", log_root), receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    print(json.dumps(render(args.dpi, args.config), indent=2))


if __name__ == "__main__":
    main()
