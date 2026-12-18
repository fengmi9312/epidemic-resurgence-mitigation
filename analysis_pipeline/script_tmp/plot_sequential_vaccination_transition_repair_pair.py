"""Render the fully accepted33-original/prior24/new0-and12 Sequential grid, unsmoothed."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json

from . import sequential_repair24_plot_support as original
from experiments.sequential_vaccination_transition import repair_pair_transport as transport
from experiments.sequential_vaccination_transition.repair_pair_sync import checked_record, VERSION, BASE_MANIFEST_SHA, BASE_RECEIPT, BASE_RECEIPT_SHA

ROOT = original.ROOT
DATA = ROOT / f'outputs/sequential_vaccination_transition/{VERSION}'
DESTINATION = ROOT / 'figures/tmp/sequential_vaccination_transition_v2_restart'
LOG = ROOT / f'analysis_pipeline/logs/sequential_vaccination_transition/{VERSION}'
CONFIG = ROOT / f'config/experiments/sequential_vaccination_transition_{VERSION}.json'
MANIFEST = CONFIG.with_suffix('.manifest.json')
MAPPING = transport.MAPPING


def verify_manifest():
    """Check only saved identities; plotting never imports a model or optimizer."""
    digest = original.record(MANIFEST)['sha256']
    manifest, config = original.read_json(MANIFEST), original.read_json(CONFIG)
    if (manifest.get('study'), manifest.get('version'), config.get('study'), config.get('version')) != ('sequential_vaccination_transition', VERSION, 'sequential_vaccination_transition', VERSION):
        raise ValueError('mixed plot scientific identity differs')
    original.check_record(manifest['config_record'], CONFIG)
    if config.get('chunk_indices') != [0,12] or config.get('repair_rounds') != 2 or config.get('search', {}).get('local_maxiter') != 800 or config.get('output_root') != DATA.relative_to(ROOT).as_posix():
        raise ValueError('mixed plot finite repair contract differs')
    parents = {
        'base_manifest_record': ('config/experiments/sequential_vaccination_transition_v2_restart.manifest.json', BASE_MANIFEST_SHA),
        'base_submission_record': (BASE_RECEIPT, BASE_RECEIPT_SHA),
        'joint_manifest_record': ('config/experiments/joint_vaccination_transition_v4_targeted.manifest.json', 'eeca3cf8e57aee13b231d92159d9c1406bcb5c1134d1b91bc0a50577876217bb'),
        'prior_repair_manifest_record': (transport.PRIOR_MANIFEST,transport.PRIOR_MANIFEST_SHA),
        'prior_repair_submission_record': (transport.PRIOR_RECEIPT,transport.PRIOR_RECEIPT_SHA),
        'joint_release_record': ('logs/joint_vaccination_transition/v4_targeted/submissions/release_existing_38517402.json', 'e967f046a5b7a3dd4b0bc5e5ae64626c3c47275f5339e1efc0cc3c5c7a5123d7'),
    }
    for key, (path, expected) in parents.items():
        item = manifest[key]
        if item['path'] != path or item['sha256'] != expected:
            raise ValueError('mixed plot predecessor differs')
        checked_record(item)
    for key in ('code_records', 'dependency_records'):
        records = manifest[key]
        if not records or len({r['path'] for r in records}) != len(records):
            raise ValueError('mixed plot code/dependency pins incomplete or duplicate')
        for item in records:
            checked_record(item)
    if manifest['scientific_contract'].get('mixed_sources') != MAPPING or manifest['scientific_contract'].get('failed_audit_candidate_adoption') is not False or manifest['scientific_contract'].get('independent_audit_scaled_gap') != 1e-6:
        raise ValueError('mixed plot source mapping/audit contract differs')
    return manifest, digest


def verify_receipts():
    manifest, digest = verify_manifest()
    gates = {name: original.read_json(DATA / (name + '.json')) for name in ('preflight', 'cells_validation', 'aggregate', 'validation')}
    for name, gate in gates.items():
        if gate.get('status') not in ('valid', 'valid_with_warnings') or gate.get('error_count') != 0 or gate.get('errors') != [] or gate.get('manifest_sha256') != digest:
            raise ValueError('missing or failed mixed plot gate: ' + name)
        if name != 'preflight' and (gate.get('row_count'), gate.get('cell_count')) != (3636, 367236):
            raise ValueError('mixed plot grid incomplete')
    validation, cells, aggregate = (gates[k] for k in ('validation', 'cells_validation', 'aggregate'))
    if validation.get('source_mapping') != MAPPING or validation.get('combination_count') != 36 or validation.get('numerical_evaluation_failure_count') != 0 or cells.get('numerical_evaluation_failure_count') != 0 or validation.get('visual_smoothing') is not False or validation.get('global_optimality_certified') is not False:
        raise ValueError('mixed plot acceptance or scientific interpretation differs')
    original.check_record(validation['aggregate'], DATA / 'aggregate.json')
    original.check_record(aggregate['cells_validation'], DATA / 'cells_validation.json')
    original.check_record(validation['summary'], DATA / 'summary.csv.gz')
    if aggregate['summary'] != validation['summary'] or original.read_json(DATA / 'input_manifest.json') != manifest:
        raise ValueError('mixed manifest/summary binding differs')
    if set(gates['preflight']['adoptions']) != {'0','12'}: raise ValueError('plot adoption coverage differs')
    for i in transport.REPAIRED:
        original.check_record(gates['preflight']['adoptions'][str(i)],DATA/f'chunks/chunk_{i:02d}/adoption.json')
    if len(cells['chunks']) != 36 or cells['base_manifest_sha256'] != BASE_MANIFEST_SHA:
        raise ValueError('mixed provenance inventory incomplete')
    for i, entry in enumerate(cells['chunks']):
        version, identity = transport.chunk_source(i,digest)
        if (entry['chunk_index'], entry['source_version'], entry['source_manifest_sha256']) != (i, version, identity):
            raise ValueError('mixed plot source mapping differs')
        prefix = ROOT / f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{i:02d}'
        original.check_record(entry['record'], prefix / 'chunk.json')
        chunk = checked_record(entry['record'])
        if chunk['binding']['chunk_index'] != i or chunk['binding']['manifest_sha256'] != identity or len(chunk['final_rows']) != 101:
            raise ValueError('plot chunk identity differs')
        for record in [chunk['B_freeze'], chunk['B_validation'], chunk['C_validation'], *chunk['final_rows']]:
            checked_record(record)
    return validation


def verify():
    import pandas as pd
    validation = verify_receipts()
    frame = original.verify_frame(pd.read_csv(original.owned(DATA / 'summary.csv.gz', DATA), float_precision='round_trip'))
    return frame, validation


def render_combination(rows, key, limits, dpi):
    from . import plot_joint_vaccination_transition as plot
    profile, r0, objective = key
    grid = rows.sort_values(['budget_index', 'total_index'])
    factor, unit = plot.UNITS[objective]
    def values(name):
        return grid[name].to_numpy(float).reshape(101, 101)
    improvement_unit = 'percentage points' if objective == 'cumulative_infections' else 'per 100,000'
    specs = [
        (factor * values('sequential_final'), 'Sequential eventual burden', unit, 'magma', plot.Normalize(0, limits['burden'])),
        (factor * (values('source_sequential_final') - values('sequential_final')), 'Improvement over original sequential', 'Burden reduction (' + improvement_unit + ')', 'BrBG', plot.TwoSlopeNorm(0, vmin=-limits['improvement'], vmax=limits['improvement'])),
        (100 * values('sequential_npi_total'), 'Sequential NPI intensity', 'Population-weighted intensity (%)', 'viridis', plot.Normalize(0, 100)),
        (values('sequential_vaccine_preference_pp'), 'Sequential vaccine allocation', 'Contact preference (pp)', 'RdBu_r', plot.TwoSlopeNorm(0, vmin=-limits['preference'], vmax=limits['preference'])),
        (values('sequential_npi_preference_pp'), 'Sequential NPI allocation', 'Contact preference (pp)', 'RdBu_r', plot.TwoSlopeNorm(0, vmin=-limits['preference'], vmax=limits['preference'])),
        (100 * values('sequential_vaccine_used'), 'Actual vaccine use', 'Population-weighted coverage (%)', 'cividis', plot.Normalize(0, 100)),
    ]
    figure, axes = plot.plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.18, top=0.86, wspace=0.45, hspace=0.43)
    for axis, spec in zip(axes.flat, specs, strict=True):
        plot.draw_panel(figure, axis, *spec, rows)
    figure.suptitle('Sequential: vaccination first, then transitional NPIs', fontsize=15, y=0.97)
    source = 'C repair r1; original B retained' if r0==2.0 and objective=='cumulative_infections' and profile in ('v5','v6','v7') else 'original v2_restart'
    figure.text(0.5, 0.912, f'{profile} · $R_0={r0:g}$ · {objective.replace("_", " ")} · {source} · 101 × 101', ha='center', fontsize=10)
    figure.text(0.5, 0.09, r'Dashed $B=V_{\min}$: source feasibility reference. Positive improvement means lower new burden.', ha='center', fontsize=8)
    figure.text(0.5, 0.055, 'Unsmoothed policies; identical scales within each objective; negative improvements remain visible.', ha='center', fontsize=8)
    figure.text(0.5, 0.02, 'Finite search with retained warnings; global optimality and minimum NPI use are not certified.', ha='center', fontsize=8, color='#666666')
    output = original.owned(DESTINATION / f'{profile}_{objective}_r0_{r0:g}.png', DESTINATION)
    try:
        with output.open('xb') as stream:
            figure.savefig(stream, format='png', dpi=dpi, facecolor='white')
    finally:
        plot.plt.close(figure)
    return output


def render(dpi=240):
    if dpi != 240:
        raise ValueError('figures use dpi240 for 3024-by-1920 pixels')
    frame, validation = verify()
    receipt_path = original.owned(LOG / 'plot_receipt.json', LOG)
    targets = [original.owned(DESTINATION / f'{p}_{o}_r0_{r:g}.png', DESTINATION) for p, r, o in original.COMBINATIONS]
    if any(path.exists() for path in [receipt_path, *targets]):
        raise FileExistsError('mixed plotter preserves all existing figures and receipt')
    scales = original.colour_scales(frame)
    original.owned(DESTINATION, ROOT / 'figures/tmp').mkdir(parents=True, exist_ok=True)
    from . import plot_joint_vaccination_transition as plot
    plot.plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9})
    start = datetime.now(timezone.utc)
    artifacts = []
    for key, rows in frame.groupby(['profile', 'r0', 'objective'], sort=True):
        path = render_combination(rows, key, scales[key[2]], dpi)
        with plot.Image.open(path) as picture:
            pixels = list(picture.size)
        if pixels != [3024, 1920]:
            raise ValueError('unexpected image dimensions')
        artifacts.append({**original.record(path), 'pixels': pixels})
    if verify_receipts() != validation:
        raise ValueError('mixed source changed during rendering')
    receipt = {'status': 'complete', 'started_at_utc': start.isoformat(), 'finished_at_utc': datetime.now(timezone.utc).isoformat(),
               'version': VERSION, 'validation': original.record(DATA / 'validation.json'), 'summary': validation['summary'],
               'manifest_sha256': validation['manifest_sha256'], 'source_mapping': validation['source_mapping'],
               'source_validation_status': validation['status'], 'cell_count': len(frame), 'figure_count': len(artifacts), 'colour_scales': scales,
               'allocation_smoothing_applied': False, 'secondary_selection_applied': False, 'optimizer_invoked': False,
               'global_optimality_certified': False, 'warning_occurrences': int(frame.warning_count.sum()), 'artifacts': artifacts}
    original.owned(LOG, ROOT / 'analysis_pipeline/logs').mkdir(parents=True, exist_ok=True)
    with original.owned(receipt_path, LOG).open('x', encoding='utf-8') as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False)
        stream.write('\n')
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    if args.check_only:
        frame, validation = verify()
        result = {'status': 'valid', 'cell_count': len(frame), 'combination_count': 36, 'summary': validation['summary'], 'figures_created': 0}
    else:
        result = render()
    print(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    main()
