"""Plot independently verified completed combinations as an isolated partial preview."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
import time

from . import plot_sequential_vaccination_transition_restart as complete

ROOT = complete.ROOT
SNAPSHOT = ROOT / 'logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json'
DESTINATION = ROOT / 'figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1'
LOG = ROOT / 'analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1'


def read_json(path):
    path = complete.owned(path, ROOT)
    if path.suffix == '.gz':
        with gzip.open(path, 'rt', encoding='utf-8') as stream:
            return json.load(stream)
    return json.loads(path.read_text(encoding='utf-8'))


def preference(allocation, contacts, weights):
    denominator = sum(w * c for w, c in zip(weights, contacts, strict=True))
    if denominator <= 0:
        raise ValueError('nonpositive population-weighted contact reference')
    value = 100 * (sum(a*w*c for a,w,c in zip(allocation, weights, contacts, strict=True)) / denominator - sum(a*w for a,w in zip(allocation, weights, strict=True)))
    return 0.0 if abs(value) < 1e-10 else value


def verify_frame(frame, combination_count):
    import numpy as np
    import pandas as pd

    if not 1 <= combination_count <= 36 or not set(complete.FIELDS).issubset(frame.columns) or len(frame) != combination_count * 10201:
        raise ValueError('partial summary schema or selected cell count differs')
    numeric = [key for key in complete.FIELDS if key not in ('row_id', 'profile', 'objective', 'vmin')]
    if not np.isfinite(frame[numeric].to_numpy(float)).all() or frame[['row_id', 'profile', 'objective']].isna().any().any():
        raise ValueError('partial summary has missing or nonfinite values')
    groups = frame.groupby(['profile', 'r0', 'objective'])
    if len(groups) != combination_count or not set(groups.groups).issubset(complete.COMBINATIONS) or frame.row_id.nunique() != combination_count * 101:
        raise ValueError('partial combination or source row identity differs')
    expected = pd.MultiIndex.from_product([range(101), range(101)], names=['budget_index', 'total_index'])
    for _, rows in groups:
        keys = rows.set_index(['budget_index', 'total_index']).index
        if len(rows) != 10201 or not keys.is_unique or not keys.sort_values().equals(expected):
            raise ValueError('each selected figure needs an exact 101-by-101 grid')
        by_initial = rows.groupby('total_index')
        if by_initial.row_id.nunique().ne(1).any() or by_initial.vmin.nunique(dropna=False).ne(1).any():
            raise ValueError('row identity or Vmin varies with vaccine budget')
    if frame.groupby('row_id')[['profile', 'r0', 'objective', 'total_index']].nunique().ne(1).any().any():
        raise ValueError('one source row identifies several coordinates')
    if not np.array_equal(frame.initial_intensity.to_numpy(), frame.total_index.to_numpy() / 100) or not np.array_equal(frame.vaccine_budget.to_numpy(), frame.budget_index.to_numpy() / 100):
        raise ValueError('fraction coordinates differ from integer grid')
    thresholds = frame.vmin.dropna().to_numpy(float)
    if not np.isfinite(thresholds).all() or np.any(thresholds < 0):
        raise ValueError('invalid Vmin reference')
    if (frame[['B_final', 'sequential_final', 'source_sequential_final']] < -1e-12).any().any():
        raise ValueError('negative epidemic burden')
    if (frame.sequential_vaccine_used < -1e-12).any() or (frame.sequential_vaccine_used > frame.vaccine_budget + 1e-10).any() or (frame.sequential_npi_total < -1e-12).any() or (frame.sequential_npi_total > 1 + 1e-10).any():
        raise ValueError('infeasible vaccine or NPI total')
    gaps = frame[['B_audit_gap', 'C_audit_gap']].to_numpy(float)
    if (gaps < 0).any() or (gaps > 1e-6).any() or (frame.warning_count < 0).any() or (frame.warning_count % 1 != 0).any():
        raise ValueError('partial summary audit or warning count failed')
    return frame


def add_baseline(frame, baseline):
    keys = ['row_id', 'profile', 'r0', 'objective', 'total_index', 'budget_index']
    reference = baseline[keys + ['sequential_final']].rename(columns={'sequential_final': 'source_sequential_final'})
    if reference.duplicated(keys).any():
        raise ValueError('duplicate original baseline coordinates')
    result = frame.merge(reference, how='left', on=keys, validate='one_to_one', sort=False)
    if len(result) != len(frame) or result.source_sequential_final.isna().any():
        raise ValueError('selected result is missing its original baseline coordinate')
    return result


def verify(snapshot_path=SNAPSHOT):
    import pandas as pd
    from experiments.sequential_vaccination_transition import partial_sync

    snapshot_path = complete.owned(snapshot_path, ROOT)
    snapshot = read_json(snapshot_path)
    if snapshot.get('status') != 'verified_partial_preview' or snapshot.get('full_grid_validation') is not False:
        raise ValueError('verified partial preview snapshot required')
    verification = partial_sync.verify_snapshot(snapshot)
    manifest = read_json(complete.MANIFEST)
    baseline_path = complete.owned(ROOT / manifest['source_binding']['root'] / 'summary.csv.gz', ROOT)
    baseline_record = complete.record(baseline_path)
    if baseline_record['sha256'] != manifest['source_binding']['pins']['summary_sha256']:
        raise ValueError('original sequential summary differs from its scientific pin')
    prepared_path = complete.owned(ROOT / manifest['source_binding']['root'] / 'prepared.json.gz', ROOT)
    prepared_record = complete.record(prepared_path)
    if prepared_record['sha256'] != manifest['source_binding']['pins']['prepared_sha256']:
        raise ValueError('original prepared source differs from its scientific pin')
    prepared = read_json(prepared_path)
    source_rows = {(row['chunk_index'],row['total_index']):row for row in prepared['rows']}
    if len(source_rows) != 3636 or len(prepared['rows']) != 3636:
        raise ValueError('source prepared coordinate inventory incomplete')
    baseline = pd.read_csv(baseline_path, usecols=['row_id','profile','r0','objective','total_index','budget_index','sequential_final'], float_precision='round_trip')
    records = []
    original_output = 'outputs/sequential_vaccination_transition/v2_restart'
    for chunk in snapshot['selected_chunks']:
        receipt = read_json(partial_sync.mapped_path(f'{original_output}/chunks/chunk_{chunk:02d}/chunk.json'))
        for item in receipt['final_rows']:
            row = read_json(partial_sync.mapped_path(item['path']))
            source = row['source']
            if source != source_rows.get((chunk,source['total_index'])):
                raise ValueError('partial row source differs from accepted prepared data')
            for cell in row['cells']:
                b, c = cell['vaccine_only'], cell['sequential']
                records.append({**{key:source[key] for key in ('row_id','profile','r0','objective','total_index','initial_intensity','vmin')},
                    'chunk_index':chunk,'budget_index':cell['budget_index'],'vaccine_budget':cell['vaccine_budget'],
                    'B_final':b['objective_per_capita'],'sequential_final':c['objective_per_capita'],
                    'sequential_npi_total':c['npi_total'],'sequential_vaccine_used':c['vaccine_used'],
                    'sequential_vaccine_preference_pp':preference(c['coverage8'],source['contacts8'],source['population_weights8']),
                    'sequential_npi_preference_pp':preference(c['screening4'],source['contacts4'],source['screening_weights4']),
                    'B_audit_gap':cell['B_audit']['scaled_gap'],'C_audit_gap':cell['C_audit']['scaled_gap'],
                    'warning_count':len(set(cell['B_audit']['warnings'] + cell['C_audit']['warnings']))})
    frame = verify_frame(add_baseline(pd.DataFrame(records), baseline), len(snapshot['selected_chunks']))
    if verification['cell_count'] != len(frame) or verification['row_count'] != frame.row_id.nunique():
        raise ValueError('snapshot coverage differs from preview data')
    return frame, snapshot, baseline_record, prepared_record


def render_combination(rows, key, limits, dpi, selected_count):
    from . import plot_joint_vaccination_transition as plot

    profile, r0, objective = key
    grid = rows.sort_values(['budget_index', 'total_index'])
    factor, unit = plot.UNITS[objective]
    def values(name):
        return grid[name].to_numpy(float).reshape(101, 101)
    specs = [
        (factor * values('sequential_final'), 'Sequential eventual burden', unit, 'magma', plot.Normalize(0, limits['burden'])),
        (factor * (values('source_sequential_final') - values('sequential_final')), 'Improvement over original sequential', 'Burden reduction (' + ('percentage points' if objective == 'cumulative_infections' else 'per 100,000') + ')', 'BrBG', plot.TwoSlopeNorm(0, vmin=-limits['improvement'], vmax=limits['improvement'])),
        (100 * values('sequential_npi_total'), 'Sequential NPI intensity', 'Population-weighted intensity (%)', 'viridis', plot.Normalize(0, 100)),
        (values('sequential_vaccine_preference_pp'), 'Sequential vaccine allocation', 'Contact preference (pp)', 'RdBu_r', plot.TwoSlopeNorm(0, vmin=-limits['preference'], vmax=limits['preference'])),
        (values('sequential_npi_preference_pp'), 'Sequential NPI allocation', 'Contact preference (pp)', 'RdBu_r', plot.TwoSlopeNorm(0, vmin=-limits['preference'], vmax=limits['preference'])),
        (100 * values('sequential_vaccine_used'), 'Actual vaccine use', 'Population-weighted coverage (%)', 'cividis', plot.Normalize(0, 100)),
    ]
    figure, axes = plot.plt.subplots(2, 3, figsize=(12.6, 8.0))
    figure.subplots_adjust(left=0.065, right=0.925, bottom=0.19, top=0.85, wspace=0.45, hspace=0.43)
    try:
        for axis, spec in zip(axes.flat, specs, strict=True):
            plot.draw_panel(figure, axis, *spec, rows)
        figure.suptitle('PARTIAL PREVIEW: vaccination first, then transitional NPIs', fontsize=14, y=0.975)
        figure.text(0.5, 0.925, f'{profile}  |  $R_0={r0:g}$  |  {objective.replace("_", " ")}  |  101 x 101 conditions', ha='center', fontsize=10)
        figure.text(0.5, 0.885, f'{selected_count}/36 completed combinations copied; full-grid validation pending', ha='center', fontsize=10, color='#a33900')
        figure.text(0.5, 0.10, r'Dashed $B=V_{\min}$: source feasibility reference. Positive improvement means lower new burden.', ha='center', fontsize=8)
        figure.text(0.5, 0.065, 'Unsmoothed; common scales within each objective in this subset; negative improvements retained.', ha='center', fontsize=8)
        figure.text(0.5, 0.028, 'Finite search with retained warnings; global optimality and minimum NPI use are not certified.', ha='center', fontsize=8, color='#666666')
        output = complete.owned(DESTINATION / f'{profile}_{objective}_r0_{r0:g}.png', DESTINATION)
        with output.open('xb') as stream:
            figure.savefig(stream, format='png', dpi=dpi, facecolor='white')
    finally:
        plot.plt.close(figure)
    return output


def render(snapshot_path=SNAPSHOT, dpi=240):
    if dpi != 240:
        raise ValueError('partial preview uses dpi=240 for 3024-by-1920 pixels')
    started, tick = datetime.now(timezone.utc).isoformat(), time.monotonic()
    frame, snapshot, baseline_record, prepared_record = verify(snapshot_path)
    snapshot_record = complete.record(snapshot_path)
    receipt_path = complete.owned(LOG / 'plot_receipt.json', LOG)
    keys = sorted(frame.groupby(['profile','r0','objective']).groups)
    targets = [complete.owned(DESTINATION / f'{p}_{o}_r0_{r:g}.png', DESTINATION) for p,r,o in keys]
    if any(path.exists() for path in [receipt_path,*targets]):
        raise FileExistsError('partial preview preserves existing images and receipt')
    scales = complete.colour_scales(frame)
    complete.owned(DESTINATION, ROOT / 'figures/tmp').mkdir(parents=True, exist_ok=True)
    from . import plot_joint_vaccination_transition as plot
    plot.plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9})
    artifacts = []
    for key, rows in frame.groupby(['profile','r0','objective'], sort=True):
        path = render_combination(rows,key,scales[key[2]],dpi,len(keys))
        with plot.Image.open(path) as image:
            pixels = list(image.size)
        if pixels != [3024,1920]:
            raise ValueError('unexpected preview dimensions')
        artifacts.append({**complete.record(path),'pixels':pixels})
        print('rendered '+path.name,flush=True)
    if complete.record(snapshot_path) != snapshot_record or complete.record(ROOT / baseline_record['path']) != baseline_record or complete.record(ROOT / prepared_record['path']) != prepared_record:
        raise ValueError('preview source identity changed during rendering')
    receipt = {'status':'complete_partial_preview','started_at_utc':started,'finished_at_utc':datetime.now(timezone.utc).isoformat(),
        'wall_seconds':time.monotonic()-tick,'snapshot':snapshot_record,'baseline_summary':baseline_record,'source_prepared':prepared_record,
        'manifest_sha256':snapshot['manifest_sha256'],'selected_chunks':snapshot['selected_chunks'],
        'cell_count':len(frame),'row_count':int(frame.row_id.nunique()),'figure_count':len(artifacts),'colour_scales':scales,
        'full_grid_validation':False,'allocation_smoothing_applied':False,'secondary_selection_applied':False,
        'optimizer_invoked':False,'global_optimality_certified':False,'detailed_history_downloaded':False,
        'warning_occurrences':int(frame.warning_count.sum()),'artifacts':artifacts}
    complete.owned(LOG,ROOT / 'analysis_pipeline/logs').mkdir(parents=True,exist_ok=True)
    with receipt_path.open('x',encoding='utf-8') as stream:
        json.dump(receipt,stream,indent=2,allow_nan=False)
        stream.write('\n')
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot',type=Path,default=SNAPSHOT)
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument('--dpi',type=int,default=240)
    args = parser.parse_args()
    if args.check_only:
        frame, snapshot, _, _ = verify(args.snapshot)
        result = {'status':'verified_partial_preview','cell_count':len(frame),'selected_chunks':snapshot['selected_chunks'],'full_grid_validation':False,'figures_created':0}
    else:
        result = render(args.snapshot,args.dpi)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
