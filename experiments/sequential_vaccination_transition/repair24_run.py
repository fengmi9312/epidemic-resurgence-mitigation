"""Isolated C repair for chunk24 and explicit 35-original/one-repair acceptance."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gzip
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_name] = '1'

from . import simple_run as base
from .simple_grid import owned, read_record, write_json

ROOT = Path(__file__).resolve().parents[2]
VERSION = 'v2_restart_repair24_r1'
CONFIG = f'config/experiments/sequential_vaccination_transition_{VERSION}.json'
MANIFEST = f'config/experiments/sequential_vaccination_transition_{VERSION}.manifest.json'
STAGES = base.STAGES
BASE_MANIFEST_SHA = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'
BASE_SUBMISSION = 'logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json'
BASE_SUBMISSION_SHA = '1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9'
JOINT_MANIFEST = 'config/experiments/joint_vaccination_transition_v4_targeted.manifest.json'
JOINT_MANIFEST_SHA = 'eeca3cf8e57aee13b231d92159d9c1406bcb5c1134d1b91bc0a50577876217bb'
JOINT_RELEASE = 'logs/joint_vaccination_transition/v4_targeted/submissions/release_existing_38517402.json'
JOINT_RELEASE_SHA = 'e967f046a5b7a3dd4b0bc5e5ae64626c3c47275f5339e1efc0cc3c5c7a5123d7'
NEW_CODE = tuple('experiments/sequential_vaccination_transition/' + name for name in (
    'repair24.py', 'repair24_run.py', 'repair24_sync.py', 'repair24_transport.py', 'slurm/submit_repair24.py', 'slurm/run_repair24.sbatch')) + (
    'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_repair24.py',
    'analysis_pipeline/script_tmp/sequential_repair24_plot_support.py')
POLICY_SUPPLEMENT = 'docs/SequentialRepair24.md'


def record(path):
    return base.record(path)


def load_config(path=CONFIG):
    if owned(ROOT / path) != ROOT / CONFIG:
        raise ValueError('repair uses its explicit new configuration')
    config = base.read_json(path)
    if (config.get('schema_version'), config.get('study'), config.get('version'), config.get('chunk_index'), config.get('repair_rounds')) != ('1.0', 'sequential_vaccination_transition', VERSION, 24, 2):
        raise ValueError('incorrect finite repair identity')
    for field, prefix in (('output_root', 'outputs'), ('log_root', 'logs')):
        if config[field] != f'{prefix}/sequential_vaccination_transition/{VERSION}':
            raise ValueError('repair requires exclusive new owners')
    if config['base_config'] != base.CONFIG or config['base_manifest_sha256'] != BASE_MANIFEST_SHA:
        raise ValueError('repair predecessor changed')
    original = base.load_config()
    if config['search'] != {**original['search'], 'local_maxiter': 800}:
        raise ValueError('only the explicitly bounded local repair budget may change')
    failure = config['base_failure_record']
    if failure != {'path': original['output_root'] + '/chunks/chunk_24/failed.json', 'bytes': 743,
                   'sha256': '2a87092e8f9b155876993d5b23489125a55a18b8b9db50c8af2bed301c2054de'}:
        raise ValueError('wrong failed predecessor')
    scheduler = config['scheduler']
    if set(scheduler) != {'partition', 'resources'} or scheduler['partition'] != 'v6_384' or set(scheduler['resources']) != set(STAGES):
        raise ValueError('wrong finite repair scheduler stages')
    for request in scheduler['resources'].values():
        if set(request) != {'cpus', 'memory_gib', 'hours'} or any(type(v) is not int or v <= 0 for v in request.values()):
            raise ValueError('finite positive CPU/memory/wall requests required')
    return {**config, 'config_sha256': record(CONFIG)['sha256']}


def _parent_records():
    pairs = (('base_manifest_record', base.MANIFEST, BASE_MANIFEST_SHA), ('base_submission_record', BASE_SUBMISSION, BASE_SUBMISSION_SHA),
             ('joint_manifest_record', JOINT_MANIFEST, JOINT_MANIFEST_SHA), ('joint_release_record', JOINT_RELEASE, JOINT_RELEASE_SHA))
    result = {}
    for key, path, digest in pairs:
        item = record(path)
        if item['sha256'] != digest:
            raise ValueError('immutable predecessor or concurrent job identity changed: ' + path)
        result[key] = item
    return result


def _inventory():
    parents = _parent_records()
    original = base.read_json(base.MANIFEST)
    joint = base.read_json(JOINT_MANIFEST)
    code, dependencies = {}, {}
    for item in original['code_records'] + joint['code_records'] + [record(path) for path in NEW_CODE]:
        if item['path'] in code and code[item['path']] != item:
            raise ValueError('conflicting concurrent code pins')
        if record(item['path']) != item:
            raise ValueError('protected code bytes changed: ' + item['path'])
        code[item['path']] = item
    for item in [original['config_record'], original['source_recipe_record'], joint['config_record'], joint['plan_record'], joint['seed_manifest_record'], record(POLICY_SUPPLEMENT)]:
        if item['path'] in dependencies and dependencies[item['path']] != item:
            raise ValueError('conflicting dependency pins')
        if record(item['path']) != item:
            raise ValueError('protected dependency changed')
        dependencies[item['path']] = item
    return parents, [code[path] for path in sorted(code)], [dependencies[path] for path in sorted(dependencies)]


def scientific_contract(config):
    return {'chunk_index': 24, 'B': 'reuse byte-identical accepted B validation and frozen target vaccination',
            'C': 'two synchronous endpoint-aware local repair epochs, then fresh independent full C audit',
            'repair_rounds': config['repair_rounds'], 'local_maxiter': config['search']['local_maxiter'],
            'old_search_limits_retained': True, 'failed_audit_candidate_adoption': False,
            'independent_audit_scaled_gap': 1e-6, 'numerical_failures_allowed': 0,
            'mixed_sources': {'original_chunks': [i for i in range(36) if i != 24], 'repair_chunks': [24]},
            'visual_smoothing': False, 'global_optimality_certified': False, 'automatic_retry': False}


def prepare(config):
    parents, code, dependencies = _inventory()
    value = {'schema_version': '1.0', 'study': config['study'], 'version': VERSION,
             'created_at_utc': datetime.now(timezone.utc).isoformat(), 'config_record': record(CONFIG),
             'code_records': code, 'dependency_records': dependencies, **parents,
             'failed_record': config['base_failure_record'], 'scientific_contract': scientific_contract(config)}
    return write_json(ROOT / MANIFEST, value)


def verify_manifest(config, expected, manifest_path=MANIFEST):
    if owned(ROOT / manifest_path) != ROOT / MANIFEST:
        raise ValueError('repair manifest must have its exclusive path')
    item = record(MANIFEST)
    if not re.fullmatch('[0-9a-f]{64}', expected or '') or item['sha256'] != expected:
        raise ValueError('explicit repair manifest SHA256 required')
    value = read_record(item)
    parents, code, dependencies = _inventory()
    required = {'schema_version': '1.0', 'study': config['study'], 'version': VERSION, 'config_record': record(CONFIG),
                'code_records': code, 'dependency_records': dependencies, **parents,
                'failed_record': config['base_failure_record'], 'scientific_contract': scientific_contract(config)}
    if any(value.get(key) != expected_value for key, expected_value in required.items()):
        raise ValueError('repair manifest identity or finite scientific contract changed')
    base.verify_manifest(base.load_config(), BASE_MANIFEST_SHA)
    return value, item


def base_config():
    return {**base.load_config(), 'manifest_sha256': BASE_MANIFEST_SHA}


def preflight(config, original, sources, manifest):
    from .repair24 import adopt
    start = time.perf_counter()
    base.read_gate(original, 'preflight')
    # Adoption verifies old B and all completed C search epochs, not failed-audit candidates.
    adoption = adopt(config, original, sources)
    write_json(ROOT / config['output_root'] / 'input_manifest.json', manifest)
    return write_json(ROOT / config['output_root'] / 'preflight.json', {
        'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'manifest_sha256': config['manifest_sha256'],
        'adoption': adoption, 'source_identity': sources.identity, 'chunk_index': 24,
        'row_count': 101, 'cell_count': 10201, 'wall_seconds': time.perf_counter() - start,
        'B_recomputed': False, 'failed_audit_candidates_used': False})


def validate_source_jobs(config):
    claim = base.read_json(Path(config['log_root']) / 'submission_claim.json')
    receipt_path = owned(ROOT / claim['receipt'])
    if not receipt_path.is_relative_to(ROOT / config['log_root'] / 'submissions'):
        raise ValueError('repair claim points outside its submission owner')
    submission = base.read_json(receipt_path)
    jobs = submission['jobs']
    if submission.get('status') != 'released' or submission.get('version') != VERSION or submission.get('manifest_sha256') != config['manifest_sha256'] or [j['stage'] for j in jobs] != list(STAGES):
        raise ValueError('complete released repair chain required')
    ids = [j['id'] for j in jobs]
    if len(set(ids)) != 5 or any(not re.fullmatch('[0-9]+', value) for value in ids):
        raise ValueError('invalid repair scheduler IDs')
    expected = {'38504770', ids[0], ids[1], *(f'38504771_{i}' for i in range(36) if i != 24)}
    started = datetime.now(timezone.utc).isoformat()
    completed = subprocess.run(['sacct', '-n', '-P', '-j', ','.join(sorted(expected)), '-o', 'JobID,State,ExitCode'],
                               cwd=ROOT, text=True, encoding='utf-8', errors='strict', capture_output=True, timeout=30, check=True)
    if len(completed.stdout.encode()) > 128 * 1024 or len(completed.stderr.encode()) > 65536:
        raise ValueError('source accounting output exceeded its finite inventory')
    rows = {}
    for line in completed.stdout.splitlines():
        fields = line.rstrip('|').split('|')
        if len(fields) != 3:
            raise ValueError('malformed source accounting')
        identifier, state, exitcode = fields
        if '.' in identifier:
            continue
        if identifier not in expected or identifier in rows:
            raise ValueError('unexpected or duplicate source job')
        rows[identifier] = {'state': state, 'exit_code': exitcode}
    if set(rows) != expected or any(r != {'state': 'COMPLETED', 'exit_code': '0:0'} for r in rows.values()):
        raise ValueError('35 original combinations and repair prerequisites must individually complete successfully')
    return {'observed_at_utc': started, 'allocations': rows, 'stderr': completed.stderr,
            'submission': record(receipt_path), 'old_failed_chunk24_claimed_success': False}


def validate_cells(config, original, sources):
    from .simple_grid import verify_combination
    from .repair24 import verify_repair
    base.read_gate(config, 'preflight')
    accounting = validate_source_jobs(config)
    results = []
    for chunk in range(36):
        item = verify_repair(config, original, sources) if chunk == 24 else verify_combination(original, sources, chunk, ROOT / original['output_root'])
        results.append({**item, 'chunk_index': chunk, 'source_version': VERSION if chunk == 24 else original['version'],
                        'source_manifest_sha256': config['manifest_sha256'] if chunk == 24 else original['manifest_sha256']})
    return write_json(ROOT / config['output_root'] / 'cells_validation.json', {
        'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'manifest_sha256': config['manifest_sha256'],
        'base_manifest_sha256': original['manifest_sha256'], 'chunks': results, 'source_accounting': accounting,
        'row_count': 3636, 'cell_count': 367236, 'numerical_evaluation_failure_count': 0,
        'global_optimality_certified': False, 'old_failed_chunk24_claimed_success': False})


def iter_summary(config, sources):
    from .sources import load_row
    _, accepted = base.read_gate(config, 'cells_validation')
    if len(accepted['chunks']) != 36 or accepted['base_manifest_sha256'] != BASE_MANIFEST_SHA:
        raise ValueError('accepted mixed chunk inventory incomplete')
    for chunk, entry in enumerate(accepted['chunks']):
        digest = config['manifest_sha256'] if chunk == 24 else BASE_MANIFEST_SHA
        version = VERSION if chunk == 24 else 'v2_restart'
        if (entry['chunk_index'], entry['source_version'], entry['source_manifest_sha256']) != (chunk, version, digest):
            raise ValueError('accepted mixed source mapping changed')
        completed = read_record(entry['record'])
        expected_path = f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{chunk:02d}/chunk.json'
        if entry['record']['path'] != expected_path or completed['binding']['chunk_index'] != chunk or completed['binding']['manifest_sha256'] != digest or len(completed['final_rows']) != 101:
            raise ValueError('accepted mixed chunk identity mismatch')
        for i, item in enumerate(completed['final_rows']):
            row = read_record(item)
            source = sources.rows[(chunk, i)]
            if row['source'] != source or len(row['cells']) != 101:
                raise ValueError('summary source or coverage mismatch')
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
                    'sequential_vaccine_preference_pp': base.preference(c['coverage8'], source['contacts8'], source['population_weights8']),
                    'sequential_npi_preference_pp': base.preference(c['screening4'], source['contacts4'], source['screening_weights4']),
                    'B_audit_gap': cell['B_audit']['scaled_gap'], 'C_audit_gap': cell['C_audit']['scaled_gap'],
                    'warning_count': len(set(cell['B_audit']['warnings'] + cell['C_audit']['warnings']))}


def aggregate(config, sources):
    gate, _ = base.read_gate(config, 'cells_validation')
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
        raise ValueError('mixed summary grid incomplete')
    owned(temporary, write=True)
    owned(output, write=True)
    if os.name == 'nt':
        os.rename(temporary, output)
    else:
        os.link(temporary, output)
        owned(temporary, write=True).unlink()
    return write_json(ROOT / config['output_root'] / 'aggregate.json', {
        'status': 'valid', 'error_count': 0, 'errors': [], 'manifest_sha256': config['manifest_sha256'],
        'cells_validation': gate, 'summary': record(output), 'row_count': 3636, 'cell_count': count})


def validate_aggregate(config, sources, check_only=False):
    aggregate_record, summary = base.read_gate(config, 'aggregate')
    base.read_gate(config, 'cells_validation', summary['cells_validation'])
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
                valid = actual[key] == '' if original is None else actual[key] == original if isinstance(original, str) else math.isfinite(float(actual[key])) and float(actual[key]) == float(original)
                if not valid:
                    raise ValueError(f'mixed summary value differs: {count}/{key}')
            count += 1
    if count != 367236 or next(expected, None) is not None:
        raise ValueError('mixed summary coverage changed')
    validation = {'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'manifest_sha256': config['manifest_sha256'],
                  'base_manifest_sha256': BASE_MANIFEST_SHA, 'aggregate': aggregate_record, 'summary': summary['summary'],
                  'row_count': 3636, 'cell_count': count, 'combination_count': 36, 'numerical_evaluation_failure_count': 0,
                  'source_mapping': scientific_contract(config)['mixed_sources'], 'visual_smoothing': False, 'global_optimality_certified': False}
    if check_only:
        accepted_record, accepted = base.read_gate(config, 'validation')
        if accepted != validation:
            raise ValueError('saved mixed final validation differs from local replay')
        return accepted_record
    return write_json(ROOT / config['output_root'] / 'validation.json', validation)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default=CONFIG)
    parser.add_argument('--manifest', default=MANIFEST)
    parser.add_argument('--manifest-sha256', default=os.environ.get('SEQUENTIAL_REPAIR_MANIFEST_SHA256'))
    parser.add_argument('--stage', required=True, choices=('prepare', *STAGES))
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--chunk', type=int, default=24)
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    if not 1 <= args.workers <= 32 or args.chunk != 24 or (args.check_only and args.stage != 'validate-aggregate'):
        parser.error('repair is limited to chunk24, finite workers and final check-only')
    config = load_config(args.config)
    if args.stage == 'prepare':
        print(json.dumps(prepare(config), sort_keys=True))
        return
    manifest, manifest_record = verify_manifest(config, args.manifest_sha256, args.manifest)
    config['manifest_sha256'] = manifest_record['sha256']
    original = base_config()
    sources = base.load_sources(original)
    start = time.perf_counter()
    if args.stage == 'preflight':
        result = preflight(config, original, sources, manifest)
    elif args.stage == 'compute':
        from .repair24 import compute
        base.read_gate(config, 'preflight')
        result = compute(config, original, sources, args.workers)
    elif args.stage == 'validate-cells':
        result = validate_cells(config, original, sources)
    elif args.stage == 'aggregate':
        result = aggregate(config, sources)
    else:
        result = validate_aggregate(config, sources, args.check_only)
    print(json.dumps({'stage': args.stage, 'record': result, 'wall_seconds': time.perf_counter()-start}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
