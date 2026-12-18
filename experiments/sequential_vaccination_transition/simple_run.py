"""Simple restart: preflight -> 36 independent B/C grids -> validate -> summarize."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_name] = '1'

ROOT = Path(__file__).resolve().parents[2]
CONFIG = 'config/experiments/sequential_vaccination_transition_v2_restart.json'
MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart.manifest.json'
STAGES = ('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
CODE = tuple('experiments/sequential_vaccination_transition/' + name for name in (
    '__init__.py', 'configuration.py', 'sources.py', 'optimization.py', 'rounds.py', 'certificates.py',
    'simple_grid.py', 'simple_run.py', 'slurm/submit_simple.py', 'slurm/run_simple.sbatch'))


def read_json(path):
    return json.loads((ROOT / path).read_text(encoding='utf-8'))


def record(path):
    path = (ROOT / path).resolve()
    if not path.is_relative_to(ROOT.resolve()):
        raise ValueError('manifest path escapes repository')
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    return {'path': path.relative_to(ROOT).as_posix(), 'sha256': digest, 'bytes': path.stat().st_size}


def load_config(path=CONFIG):
    if (ROOT / path).resolve() != ROOT / CONFIG:
        raise ValueError('restart uses its explicit configuration')
    config = read_json(path)
    if (config.get('schema_version'), config.get('study'), config.get('version')) != ('2.0', 'sequential_vaccination_transition', 'v2_restart'):
        raise ValueError('wrong restart identity')
    for key, prefix in (('output_root', 'outputs'), ('log_root', 'logs')):
        if config[key] != f'{prefix}/sequential_vaccination_transition/v2_restart':
            raise ValueError('new restart artifacts must be isolated')
    if record(config['source_recipe'])['sha256'] != config['source_recipe_sha256']:
        raise ValueError('read-only accepted-source recipe changed')
    if set(config['resources']) != set(STAGES) or type(config['array_concurrency']) is not int or not 1 <= config['array_concurrency'] <= 36:
        raise ValueError('invalid fixed stage resources')
    for item in config['resources'].values():
        if set(item) != {'cpus', 'memory_gib', 'hours'} or any(type(v) is not int or v <= 0 for v in item.values()):
            raise ValueError('every resource request must be a finite positive integer')
    return {**config, 'config_sha256': record(path)['sha256']}


def prepare(config):
    """Freeze actual code and source pins locally; this performs no science."""
    recipe = read_json(config['source_recipe'])
    old = read_json(recipe['source']['frozen_dependencies']['path'])
    if record(recipe['source']['frozen_dependencies']['path'])['sha256'] != recipe['source']['frozen_dependencies']['sha256']:
        raise ValueError('frozen reused dependency inventory changed')
    dependencies = old['scientific_code_records']
    if len(dependencies) != 71 or any(record(r['path']) != r for r in dependencies):
        raise ValueError('a protected reused numerical dependency changed')
    manifest = {'schema_version': '2.0', 'study': config['study'], 'version': config['version'],
                'created_at_utc': datetime.now(timezone.utc).isoformat(), 'config_record': record(CONFIG),
                'source_recipe_record': record(config['source_recipe']), 'source_binding': recipe['source'],
                'code_records': [record(path) for path in CODE] + dependencies,
                'scientific_contract': {'combinations': 36, 'initial_indices': list(range(101)), 'budget_indices': list(range(101)),
                    'B': 'vaccination only, zero NPI', 'C': 'optimize NPI with exact target B vaccination frozen',
                    'propagation_rounds': 2, 'polish_rounds': 1, 'maximum_conditional_rescue_rounds': 1,
                    'independent_audit_scaled_gap': 1e-6, 'numerical_failures_allowed': 0,
                    'audit_candidate_adoption': False, 'visual_smoothing': False, 'global_optimality_certified': False}}
    path = ROOT / MANIFEST
    if not path.resolve().is_relative_to(ROOT.resolve()):
        raise ValueError('manifest destination escaped repository')
    with path.open('x', encoding='utf-8') as stream:
        json.dump(manifest, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write('\n')
    return record(path)


def verify_manifest(config, expected):
    current = record(MANIFEST)
    if not expected or current['sha256'] != expected:
        raise ValueError('explicit deployed manifest SHA-256 required')
    manifest = read_json(MANIFEST)
    entries = manifest['code_records']
    expected_new = set(CODE)
    if len(entries) != len({r['path'] for r in entries}) or not expected_new.issubset({r['path'] for r in entries}):
        raise ValueError('incomplete or duplicate code inventory')
    if manifest['config_record'] != record(CONFIG) or manifest['source_recipe_record'] != record(config['source_recipe']):
        raise ValueError('config identity changed')
    if any(record(item['path']) != item for item in entries):
        raise ValueError('deployed code differs from frozen run')
    if (manifest['study'], manifest['version']) != (config['study'], config['version']):
        raise ValueError('manifest run mismatch')
    return manifest, current


def load_sources(config):
    from .configuration import load_config as load_recipe
    from .sources import load_sources as verify_sources
    # v1 config is an immutable accepted-source recipe only. Its cancelled
    # scheduler/release contract is not used to run this new experiment.
    return verify_sources(load_recipe(config['source_recipe']))


def read_gate(config, name, expected=None):
    from .simple_grid import read_record
    item = record(Path(config['output_root']) / f'{name}.json')
    if expected is not None and item != expected:
        raise ValueError(f'prerequisite {name} bytes changed after acceptance')
    value = read_record(item)
    if value.get('manifest_sha256') != config['manifest_sha256'] or value.get('status') not in ('valid', 'valid_with_warnings') or value.get('error_count') != 0 or value.get('errors') != []:
        raise ValueError(f'prerequisite {name} is missing, foreign or failed')
    return item, value


def preflight(config, sources, manifest, manifest_record):
    from . import sources as src
    from .simple_grid import write_json
    import numpy
    import scipy
    root = ROOT / config['output_root']
    total = 0
    for key in sorted(sources.rows):
        row = src.load_row(sources, sources.rows[key])
        total += len(row['cells'])
    if len(sources.rows) != 3636 or total != 367236:
        raise ValueError('preflight source grid incomplete')
    write_json(root / 'input_manifest.json', manifest)
    return write_json(root / 'preflight.json', {'status': 'valid', 'error_count': 0, 'errors': [], 'manifest_sha256': manifest_record['sha256'],
        'row_count': 3636, 'cell_count': total, 'source_identity': sources.identity,
        'runtime': {'python': sys.version, 'numpy': numpy.__version__, 'scipy': scipy.__version__},
        'scientific_work_started': False})


def validate_cells(config, sources):
    from .simple_grid import verify_combination, write_json
    read_gate(config, 'preflight')
    results = [verify_combination(config, sources, chunk, ROOT / config['output_root']) for chunk in range(36)]
    return write_json(ROOT / config['output_root'] / 'cells_validation.json', {'status': 'valid_with_warnings', 'error_count': 0, 'errors': [],
        'manifest_sha256': config['manifest_sha256'], 'chunks': results, 'row_count': 3636, 'cell_count': 367236,
        'numerical_evaluation_failure_count': 0, 'global_optimality_certified': False})


def preference(allocation, contacts, weights):
    denominator = sum(w * c for w, c in zip(weights, contacts, strict=True))
    result = 100 * (sum(a*w*c for a,w,c in zip(allocation, weights, contacts, strict=True)) / denominator - sum(a*w for a,w in zip(allocation, weights, strict=True)))
    return 0.0 if abs(result) < 1e-10 else result


def iter_summary(config, sources):
    from .simple_grid import read_record
    from .sources import load_row
    _, accepted = read_gate(config, 'cells_validation')
    if len(accepted['chunks']) != 36:
        raise ValueError('accepted chunk inventory incomplete')
    for chunk in range(36):
        completed = read_record(accepted['chunks'][chunk]['record'])
        if completed['binding']['chunk_index'] != chunk or completed['binding']['manifest_sha256'] != config['manifest_sha256']:
            raise ValueError('accepted chunk identity mismatch')
        for i, item in enumerate(completed['final_rows']):
            row = read_record(item)
            source = sources.rows[(chunk, i)]
            if row['source'] != source:
                raise ValueError('summary source mismatch')
            original = load_row(sources, source)
            for budget, cell in enumerate(row['cells']):
                b, c = cell['vaccine_only'], cell['sequential']
                if cell['budget_index'] != budget or cell['vaccine_budget'] != budget / 100 or b['screening4'] != [0.0]*4 or b['coverage8'] != c['coverage8']:
                    raise ValueError('compact final cell violates coordinates or frozen B')
                for stage in ('B', 'C'):
                    audit = cell[stage + '_audit']
                    if audit['error_count'] != 0 or audit['numerical_evaluation_failure_count'] != 0 or audit['expected_distinct_starts'] != audit['attempted_distinct_starts'] or not all(math.isfinite(audit[k]) and 0 <= audit[k] <= 1e-6 for k in ('scaled_gap', 'direct_reuse_scaled_gap')):
                        raise ValueError('compact final cell failed its independent audit')
                yield {**{k: source[k] for k in ('row_id', 'profile', 'r0', 'objective', 'total_index', 'initial_intensity', 'vmin')},
                    'chunk_index': chunk, 'budget_index': budget, 'vaccine_budget': budget/100, 'B_final': b['objective_per_capita'],
                    'sequential_final': c['objective_per_capita'], 'source_sequential_final': original['cells'][budget]['sequential']['objective_per_capita'],
                    'sequential_npi_total': c['npi_total'], 'sequential_vaccine_used': c['vaccine_used'],
                    'sequential_vaccine_preference_pp': preference(c['coverage8'], source['contacts8'], source['population_weights8']),
                    'sequential_npi_preference_pp': preference(c['screening4'], source['contacts4'], source['screening_weights4']),
                    'B_audit_gap': cell['B_audit']['scaled_gap'], 'C_audit_gap': cell['C_audit']['scaled_gap'],
                    'warning_count': len(set(cell['B_audit']['warnings'] + cell['C_audit']['warnings']))}


def aggregate(config, sources):
    import csv
    import io
    from .simple_grid import owned, write_json
    gate, _ = read_gate(config, 'cells_validation')
    output = owned(ROOT / config['output_root'] / 'summary.csv.gz', write=True)
    temporary = owned(output.with_name(output.name + '.tmp'), write=True)
    count = 0
    with temporary.open('xb') as raw:
        with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding='utf-8', newline='') as stream:
                writer = None
                for row in iter_summary(config, sources):
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                    count += 1
    if count != 367236:
        raise ValueError('summary grid incomplete')
    owned(temporary, write=True)
    owned(output, write=True)
    if os.name == 'nt':
        os.rename(temporary, output)
    else:
        os.link(temporary, output)
        owned(temporary, write=True).unlink()
    return write_json(ROOT / config['output_root'] / 'aggregate.json', {'status': 'valid', 'error_count': 0, 'errors': [],
        'manifest_sha256': config['manifest_sha256'], 'cells_validation': gate, 'summary': record(output), 'row_count': 3636, 'cell_count': count})


def validate_aggregate(config, sources, check_only=False):
    import csv
    from .simple_grid import write_json
    aggregate_record, summary = read_gate(config, 'aggregate')
    read_gate(config, 'cells_validation', summary['cells_validation'])
    if record(summary['summary']['path']) != summary['summary']:
        raise ValueError('summary bytes changed')
    count = 0
    expected = iter(iter_summary(config, sources))
    with gzip.open(ROOT / summary['summary']['path'], 'rt', encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream)
        for actual in reader:
            value = next(expected)
            if reader.fieldnames != list(value):
                raise ValueError('summary columns differ from the exact schema')
            for key, original in value.items():
                if original is None:
                    valid = actual[key] == ''
                elif isinstance(original, str):
                    valid = actual[key] == original
                else:
                    parsed = float(actual[key])
                    valid = math.isfinite(parsed) and parsed == float(original)
                if not valid:
                    raise ValueError(f'summary value differs: {count}/{key}')
            count += 1
    if count != 367236 or next(expected, None) is not None:
        raise ValueError('summary coverage changed')
    validation = {'status': 'valid_with_warnings', 'error_count': 0, 'errors': [],
        'manifest_sha256': config['manifest_sha256'], 'aggregate': aggregate_record, 'summary': summary['summary'],
        'row_count': 3636, 'cell_count': count, 'combination_count': 36, 'numerical_evaluation_failure_count': 0,
        'visual_smoothing': False, 'global_optimality_certified': False}
    if check_only:
        accepted_record, accepted = read_gate(config, 'validation')
        if accepted != validation:
            raise ValueError('saved final validation differs from the local replay')
        return accepted_record
    return write_json(ROOT / config['output_root'] / 'validation.json', validation)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default=CONFIG)
    parser.add_argument('--stage', required=True, choices=('prepare', *STAGES))
    parser.add_argument('--chunk', type=int)
    parser.add_argument('--workers', type=int, default=int(os.environ.get('SEQUENTIAL_SIMPLE_WORKERS', '1')))
    parser.add_argument('--manifest-sha256', default=os.environ.get('SEQUENTIAL_SIMPLE_MANIFEST_SHA256'))
    parser.add_argument('--check-only', action='store_true', help='Verify the existing final receipt without rewriting it')
    args = parser.parse_args()
    if args.check_only and args.stage != 'validate-aggregate':
        parser.error('--check-only applies to validate-aggregate')
    config = load_config(args.config)
    if args.stage == 'prepare':
        print(json.dumps(prepare(config), sort_keys=True))
        return
    manifest, manifest_record = verify_manifest(config, args.manifest_sha256)
    config['manifest_sha256'] = manifest_record['sha256']
    sources = load_sources(config)
    started = time.perf_counter()
    if args.stage == 'preflight':
        result = preflight(config, sources, manifest, manifest_record)
    elif args.stage == 'compute':
        from .simple_grid import run_combination
        read_gate(config, 'preflight')
        result = run_combination(config, sources, args.chunk, ROOT / config['output_root'], args.workers)
    elif args.stage == 'validate-cells':
        result = validate_cells(config, sources)
    elif args.stage == 'aggregate':
        result = aggregate(config, sources)
    else:
        result = validate_aggregate(config, sources, args.check_only)
    print(json.dumps({'stage': args.stage, 'record': result, 'wall_seconds': time.perf_counter()-started}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
