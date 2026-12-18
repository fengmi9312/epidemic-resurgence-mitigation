"""One independent combination: B search/audit, freeze B, then C search/audit.

The restart entry point owns its own artifacts and admission contract. It uses
the unchanged numerical modules, never the retired runtime or publication layer.
Only complete frozen 101-by-101 same-combination epochs supply neighbor seeds.
Detailed search histories remain in compressed rows; the parent holds policies.
"""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import asdict
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time
from types import SimpleNamespace

import numpy as np

from experiments.joint_vaccination_transition.engine import source_context
from . import certificates, optimization as opt, rounds, sources as src

ROOT = Path(__file__).resolve().parents[2]
REMOTE_ROOT = Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
SIDE = 101
RESCUE_SEED_OFFSET = 300000047
_WORKER = None


def json_sha256(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def owned(path, *, write=False):
    path = (ROOT / path).resolve()
    if not path.is_relative_to(ROOT.resolve()):
        raise ValueError('path escapes the repository')
    relative = path.relative_to(ROOT.resolve())
    if write and relative.parts and relative.parts[0] in {'AnalysisData', 'AnalysisDataTmp', 'ExperimentalData', 'ExperimentalDataTmp', '.git', '.codex', '.agents'}:
        raise ValueError('protected repository path')
    if write and os.name != 'nt':
        if ROOT.resolve() != REMOTE_ROOT:
            raise ValueError('remote writes require the authorized project root')
        resolved = Path(subprocess.run(['realpath', '-m', str(path)], check=True, capture_output=True, text=True).stdout.strip())
        if resolved != path or not (resolved == REMOTE_ROOT or resolved.is_relative_to(REMOTE_ROOT)):
            raise ValueError('remote realpath boundary check failed')
    return path


def write_json(path, value):
    """Publish once; preserve failed temporaries and never replace old results."""
    path = owned(path, write=True)
    missing = []
    parent = path.parent
    while not parent.exists():
        missing.append(parent)
        parent = parent.parent
    for directory in reversed(missing):
        owned(directory, write=True).mkdir(exist_ok=True)
    payload = json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    if path.suffix == '.gz':
        payload = gzip.compress(payload, compresslevel=6, mtime=0)
    temporary = owned(path.with_name(path.name + '.tmp'), write=True)
    with temporary.open('xb') as stream:
        if stream.write(payload) != len(payload):
            raise OSError('incomplete artifact write')
        stream.flush()
        os.fsync(stream.fileno())
    owned(temporary, write=True)
    owned(path, write=True)
    if os.name == 'nt':
        os.rename(temporary, path)
    else:
        os.link(temporary, path)
        owned(temporary, write=True).unlink()
    record = {'path': path.relative_to(ROOT).as_posix(), 'sha256': hashlib.sha256(payload).hexdigest(), 'bytes': len(payload)}
    read_record(record)
    return record


def read_record(record):
    payload = owned(record['path']).read_bytes()
    if len(payload) != record['bytes'] or hashlib.sha256(payload).hexdigest() != record['sha256']:
        raise ValueError('artifact hash or byte count mismatch')
    return json.loads(gzip.decompress(payload) if record['path'].endswith('.gz') else payload)


def passed(result, *, audit=False):
    if result.get('status') not in ('valid', 'valid_with_warnings') or type(result.get('error_count')) is not int or result['error_count'] != 0 or result.get('errors') != []:
        raise ValueError('scientific hard gate failed')
    if type(result.get('numerical_evaluation_failure_count')) is not int or result['numerical_evaluation_failure_count'] != 0 or result.get('numerical_failures') != []:
        raise ValueError('numerical failures cannot be accepted')
    for expected, attempted in (('search_starts_expected', 'search_starts_attempted'), ('expected_distinct_starts', 'attempted_distinct_starts'), ('history_candidates_expected', 'history_candidates_replayed')):
        if expected in result and (type(result[expected]) is not int or result[expected] < 0 or result.get(attempted) != result[expected]):
            raise ValueError('distinct-start or candidate replay coverage mismatch')
    if result.get('global_optimality_certified') is not False or result.get('secondary_selection_applied') is not False:
        raise ValueError('unsupported optimality or secondary-selection claim')
    if audit:
        if 'expected_distinct_starts' not in result:
            raise ValueError('independent audit start coverage is missing')
        for key in ('scaled_gap', 'direct_reuse_scaled_gap'):
            value = result.get(key)
            if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1e-6:
                raise ValueError('independent audit gap exceeds 1e-6')
        if result.get('candidate_adopted', False) is not False:
            raise ValueError('independent audit cannot adopt a candidate')


def _require(result, *, audit=False):
    try:
        passed(result, audit=audit)
    except Exception as exc:
        raise opt.StageExecutionError({'message': str(exc), 'offending_result': result}) from exc


def neighbors(initial, budget):
    return [(i, b) for i, b in ((initial - 1, budget), (initial + 1, budget), (initial, budget - 1), (initial, budget + 1)) if 0 <= i < SIDE and 0 <= b < SIDE]


def epoch_view(stage, chunk, initial, budget, policies, epoch_record):
    def item(i, b):
        policy = policies[i, b]
        return {'coordinate': [chunk, i, b], 'policy': policy.tolist(), 'policy_sha256': opt.array_sha256(policy)}
    return {'stage': stage, 'epoch_id': epoch_record['path'], 'grid_sha256': epoch_record['sha256'], 'neighbor_scope': 'full_grid',
            'target': item(initial, budget), 'neighbors': [item(i, b) for i, b in neighbors(initial, budget)]}


def _initialize(config, sources, chunk, root, stage, operation, previous, policies, fixed, freeze_record, selected, binding):
    global _WORKER
    source = sources.rows[(chunk, 0)]
    settings, context = source_context(source['profile'], source['r0'])
    if previous is not None:
        epoch = read_record(previous)
        if epoch['binding'] != binding or epoch['stage'] != stage or epoch['policy_sha256'] != opt.array_sha256(policies):
            raise ValueError('worker frozen epoch binding mismatch')
    else:
        epoch = None
    if fixed is not None:
        freeze = read_record(freeze_record)
        if freeze['binding'] != binding or freeze['coverage_sha256'] != opt.array_sha256(fixed):
            raise ValueError('worker frozen B binding mismatch')
    _WORKER = SimpleNamespace(config=config, sources=sources, chunk=chunk, root=Path(root), stage=stage, operation=operation, previous=previous,
                              epoch=epoch, policies=policies, fixed=fixed, freeze_record=freeze_record, selected=set(map(tuple, selected)), binding=binding,
                              settings=settings, context=context, limits=opt.SearchLimits(**config['search']))


def _row_path(state, initial, *, failure=False):
    leaf = f'row_{initial:03d}' + ('.failed' if failure else '') + '.json.gz'
    return state.root / state.stage / state.operation / leaf


def _source_neighbors(state, initial, row):
    loaded = {initial: row}
    for i in (initial - 1, initial + 1):
        if 0 <= i < SIDE:
            loaded[i] = src.load_row(state.sources, state.sources.rows[(state.chunk, i)])
    method = 'vaccine_only' if state.stage == 'B' else 'sequential'
    return [[opt.policy_vector(loaded[i]['cells'][b][method]) for i, b in neighbors(initial, budget)] for budget in range(SIDE)]


def _compute_cell(state, source, cell, previous, view, seed_neighbors, fixed):
    b, i = cell['budget_index'], source['total_index']
    seed = state.config['seed'] + state.chunk * 1000000 + i * 1000 + b
    if state.operation == 'epoch_0':
        certificate = certificates.try_certificate(state.context, state.settings, source, cell, state.stage, fixed)
        result = certificate if certificate is not None else opt.solve_stage(state.context, state.settings, source, cell, seed_neighbors, state.stage, seed, state.limits, fixed)
        _require(result)
        return {'budget_index': b, 'kind': 'analytical' if certificate is not None else 'numerical', 'initial': result, 'rounds': [], 'policy': result['policy']}
    value = deepcopy(previous)
    if value['kind'] == 'numerical':
        number = int(state.operation[-1])
        if number < 4:
            phase, index = ('propagation', number - 1) if number < 3 else ('polish', 0)
            result = rounds.local_round(state.context, state.settings, source, cell, value['initial'], value['rounds'], view, phase, index, state.limits, fixed)
        elif (i, b) in state.selected:
            result = rounds.rescue_round(state.context, state.settings, source, cell, value['initial'], value['rounds'], view, seed + RESCUE_SEED_OFFSET, state.limits, fixed)
        else:
            return value
        _require(result)
        value['rounds'].append(result)
        value['policy'] = result['policy']
    return value


def _row(initial):
    """One row owns its entire publication; only small descriptors cross IPC."""
    state, completed, coordinate = _WORKER, [], None
    started = time.perf_counter()
    try:
        source = state.sources.rows[(state.chunk, initial)]
        source_row = src.load_row(state.sources, source)
        previous = None if state.epoch is None else read_record(state.epoch['rows'][initial])
        seeds = _source_neighbors(state, initial, source_row) if previous is None else None
        for budget, cell in enumerate(source_row['cells']):
            coordinate = [state.chunk, initial, budget]
            fixed = None if state.fixed is None else state.fixed[initial, budget]
            view = None if state.epoch is None else epoch_view(state.stage, state.chunk, initial, budget, state.policies, state.previous)
            prior = None if previous is None else previous['cells'][budget]
            if state.operation == 'audit':
                if prior['kind'] == 'analytical':
                    result = certificates.validate_certificate(state.context, state.settings, source, cell, prior['initial'], fixed)
                else:
                    result = rounds.audit_final(state.context, state.settings, source, cell, prior['initial'], prior['rounds'], view, state.limits, fixed)
                _require(result, audit=True)
                completed.append({'budget_index': budget, 'kind': prior['kind'], 'result': result})
            else:
                value = _compute_cell(state, source, cell, prior, view, None if seeds is None else seeds[budget], fixed)
                policy = opt.policy_vector(value['policy'])
                if state.stage == 'B' and np.any(policy[8:] != 0):
                    raise ValueError('B used downstream screening')
                if state.stage == 'C' and opt.array_sha256(policy[:8]) != opt.array_sha256(fixed):
                    raise ValueError('C altered frozen target B')
                completed.append(value)
        if len(completed) != SIDE:
            raise ValueError('row budget coverage is incomplete')
        value = {'schema_version': '2.0', 'binding': state.binding, 'stage': state.stage, 'operation': state.operation, 'initial_index': initial,
                 'source_row_sha256': state.sources.row_digests[source['row_id']], 'previous_epoch': state.previous, 'B_freeze': state.freeze_record,
                 'cells': completed, 'wall_seconds': time.perf_counter() - started}
        record = write_json(_row_path(state, initial), value)
        result = {'initial_index': initial, 'record': record, 'status': 'complete'}
        if state.operation != 'audit':
            result['policies'] = [opt.policy_vector(cell['policy']).tolist() for cell in completed]
        return result
    except Exception as exc:
        diagnostic = getattr(exc, 'diagnostic', {'exception_type': type(exc).__name__, 'message': str(exc)})
        failure = write_json(_row_path(state, initial, failure=True), {'status': 'failed', 'binding': state.binding, 'stage': state.stage, 'operation': state.operation,
                           'coordinate': coordinate, 'completed_cells': completed, 'diagnostic': diagnostic, 'wall_seconds': time.perf_counter() - started})
        return {'initial_index': initial, 'status': 'failed', 'failure': failure}


def _run_rows(arguments, workers):
    """Bound both queued rows and returned results to the worker count."""
    if workers == 1:
        _initialize(*arguments)
        for initial in range(SIDE):
            yield _row(initial)
        return
    with ProcessPoolExecutor(max_workers=workers, initializer=_initialize, initargs=arguments) as pool:
        for first in range(0, SIDE, workers):
            futures = [pool.submit(_row, i) for i in range(first, min(SIDE, first + workers))]
            for future in futures:
                yield future.result()


def _direct_gap(context, settings, source, cell, policy, donor_policies, stage, fixed):
    ev = opt.StrictStageEvaluation(context, settings, source, cell['vaccine_budget'], stage, fixed)
    current = ev.evaluate(policy, strict=True)[0]
    scores = [ev.evaluate(ev.repair(p), strict=True)[0] for p in donor_policies]
    if ev.numerical_failures:
        raise ValueError('rescue-selection numerical failure')
    return max(0.0, current - min([current, *scores]))


def _rescue_selection(sources, chunk, stage, epoch_record, policies, fixed, root, binding):
    epoch, triggers, numerical, checks = read_record(epoch_record), set(), set(), []
    source = sources.rows[(chunk, 0)]
    settings, context = source_context(source['profile'], source['r0'])
    for initial, record in enumerate(epoch['rows']):
        row = read_record(record)
        source = sources.rows[(chunk, initial)]
        source_row = src.load_row(sources, source)
        for budget, value in enumerate(row['cells']):
            if value['kind'] == 'analytical':
                continue
            numerical.add((initial, budget))
            try:
                gap = _direct_gap(context, settings, source, source_row['cells'][budget], policies[initial, budget], [policies[i, b] for i, b in neighbors(initial, budget)], stage, None if fixed is None else fixed[initial, budget])
            except Exception as exc:
                raise opt.StageExecutionError({'message': 'rescue selection failed', 'stage': stage, 'coordinate': [chunk, initial, budget], 'completed_checks': checks,
                                               'cause': getattr(exc, 'diagnostic', {'exception_type': type(exc).__name__, 'message': str(exc)})}) from exc
            improvement = value['rounds'][-1]['scaled_improvement']
            triggered = improvement > 1e-8 or gap > 1e-6
            if triggered:
                triggers.add((initial, budget))
            checks.append({'initial_index': initial, 'budget_index': budget, 'own_polish_scaled_improvement': improvement, 'direct_neighbor_scaled_gap': gap, 'triggered': triggered})
    selected = set(triggers)
    for i, b in triggers:
        selected.update(neighbors(i, b))
    selected &= numerical
    record = write_json(root / stage / 'rescue_selection.json.gz', {'binding': binding, 'stage': stage, 'epoch': epoch_record, 'checks': checks,
                        'triggers': sorted(triggers), 'selected': sorted(selected), 'maximum_rescue_rounds': 1, 'audit_candidates_used': False})
    return sorted(selected), record


def _stage(config, sources, chunk, root, workers, stage, binding, fixed=None, freeze_record=None):
    previous, policies, epochs, selected, selection = None, None, [], [], None
    for number in range(5):
        if number == 4:
            selected, selection = _rescue_selection(sources, chunk, stage, previous, policies, fixed, root, binding)
        records, next_policies = [], np.empty((SIDE, SIDE, 12))
        arguments = (config, sources, chunk, root, stage, f'epoch_{number}', previous, policies, fixed, freeze_record, selected, binding)
        for result in _run_rows(arguments, workers):
            if result['status'] != 'complete':
                raise opt.StageExecutionError({'message': 'row failed; retained evidence is not accepted', **result})
            i = result['initial_index']
            if i != len(records):
                raise ValueError('unordered or duplicate completed row')
            records.append(result['record'])
            next_policies[i] = result['policies']
        if len(records) != SIDE or not np.isfinite(next_policies).all():
            raise ValueError('complete finite epoch required')
        previous = write_json(root / stage / f'epoch_{number}.json', {'schema_version': '2.0', 'binding': binding, 'stage': stage, 'epoch_index': number,
                              'previous_epoch': previous, 'rows': records, 'policy_sha256': opt.array_sha256(next_policies), 'B_freeze': freeze_record,
                              'rescue_selection': selection if number == 4 else None})
        policies = next_policies
        epochs.append(previous)
        print(json.dumps({'chunk': chunk, 'stage': stage, 'epoch': number, 'rows': len(records)}, sort_keys=True), flush=True)
    audits, warnings, maximum, direct_maximum, analytical = [], Counter(), 0.0, 0.0, 0
    arguments = (config, sources, chunk, root, stage, 'audit', previous, policies, fixed, freeze_record, [], binding)
    for item in _run_rows(arguments, workers):
        if item['status'] != 'complete':
            raise opt.StageExecutionError({'message': 'independent audit failed; no discoveries adopted', **item})
        if item['initial_index'] != len(audits):
            raise ValueError('incomplete audit row coverage')
        audits.append(item['record'])
        for value in read_record(item['record'])['cells']:
            result = value['result']
            passed(result, audit=True)
            warnings.update(set(result['warnings']))
            maximum = max(maximum, result['scaled_gap'])
            direct_maximum = max(direct_maximum, result['direct_reuse_scaled_gap'])
            analytical += value['kind'] == 'analytical'
    if len(audits) != SIDE:
        raise ValueError('incomplete stage audit')
    receipt = {'schema_version': '2.0', 'binding': binding, 'stage': stage, 'status': 'valid_with_warnings', 'error_count': 0, 'errors': [],
               'row_count': SIDE, 'cell_count': SIDE * SIDE, 'epochs': epochs, 'final_epoch': previous, 'audit_rows': audits, 'B_freeze': freeze_record,
               'max_scaled_gap': maximum, 'max_direct_reuse_scaled_gap': direct_maximum, 'warning_counts': dict(warnings),
               'analytical_cell_count': analytical, 'numerical_cell_count': SIDE * SIDE - analytical, 'candidate_adopted_by_audit': False,
               'global_optimality_certified': False, 'visual_smoothing': False}
    return write_json(root / stage / 'validation.json', receipt), policies


def _compact_audit(value):
    result = value['result']
    return {key: result[key] for key in ('status', 'error_count', 'warnings', 'scaled_gap', 'direct_reuse_scaled_gap', 'expected_distinct_starts', 'attempted_distinct_starts', 'numerical_evaluation_failure_count')}


def _binding(config, sources, chunk):
    for key in ('config_sha256', 'manifest_sha256'):
        value = config.get(key)
        if not isinstance(value, str) or len(value) != 64 or any(c not in '0123456789abcdef' for c in value):
            raise ValueError('restart requires exact configuration and scientific manifest hashes')
    return {'version': config['version'], 'config_sha256': config['config_sha256'], 'manifest_sha256': config['manifest_sha256'],
            'source_identity_sha256': json_sha256(sources.identity), 'chunk_index': chunk}


def _result_identity(result, source, budget, stage, fixed):
    expected = opt._identity(source, {'budget_index': budget, 'vaccine_budget': budget / 100}, stage, fixed)
    if any(result.get(key) != value for key, value in expected.items()):
        raise ValueError('saved numerical result source, stage or frozen B identity mismatch')


def run_combination(config, sources, chunk, output_root, workers=1):
    """Compute one full combination once; B is frozen before any C execution.

    Required config fields: version, seed, search, config_sha256, manifest_sha256.
The caller verifies the complete immutable source recipe and run manifest.
Returns a pinned chunk receipt with compact final rows and detailed stage pins.
Complete results are reused only after full saved-evidence verification.
Partial checkpoints are preserved and never automatically resumed or retried.
"""
    if type(chunk) is not int or not 0 <= chunk < 36 or type(workers) is not int or not 1 <= workers <= SIDE:
        raise ValueError('invalid combination or worker count')
    if type(config.get('seed')) is not int or config['seed'] < 0 or not isinstance(config.get('version'), str) or config['version'] == 'v1':
        raise ValueError('restart requires its own version and deterministic seed')
    opt.SearchLimits(**config['search'])
    root = owned(output_root, write=True)
    if root != (ROOT / 'outputs/sequential_vaccination_transition' / config['version']).resolve():
        raise ValueError('restart output root must exactly match its new version')
    root = root / 'chunks' / f'chunk_{chunk:02d}'
    selected_rows = {key: value for key, value in sources.rows.items() if key[0] == chunk}
    if set(selected_rows) != {(chunk, i) for i in range(SIDE)}:
        raise ValueError('combination source coverage is incomplete')
    slim_sources = SimpleNamespace(rows=selected_rows, row_digests={r['row_id']: sources.row_digests[r['row_id']] for r in selected_rows.values()},
                                   manifest={'seed_row_digests': sources.manifest['seed_row_digests']}, identity=sources.identity)
    binding = _binding(config, sources, chunk)
    if owned(root / 'chunk.json').exists():
        return verify_combination(config, sources, chunk, output_root)['record']
    if owned(root / 'started.json').exists():
        raise FileExistsError('partial combination retained; automatic retry is forbidden')
    started = time.perf_counter()
    write_json(root / 'started.json', {'binding': binding, 'workers': workers, 'search': asdict(opt.SearchLimits(**config['search'])), 'stage_order': ['B', 'audit_B', 'freeze_B', 'C', 'audit_C']})
    try:
        b_receipt, b_policies = _stage(config, slim_sources, chunk, root, workers, 'B', binding)
        b_final = read_record(b_receipt)
        fixed = b_policies[:, :, :8].copy()
        freeze_record = write_json(root / 'frozen_B.json.gz', {'binding': binding, 'B_validation': b_receipt, 'coverage8': fixed.tolist(), 'coverage_sha256': opt.array_sha256(fixed)})
        c_receipt, c_policies = _stage(config, slim_sources, chunk, root, workers, 'C', binding, fixed, freeze_record)
        if opt.array_sha256(c_policies[:, :, :8]) != opt.array_sha256(fixed):
            raise ValueError('final C grid altered frozen B')
        c_final = read_record(c_receipt)
        b_epoch, c_epoch = read_record(b_final['final_epoch']), read_record(c_final['final_epoch'])
        final_rows = []
        for i in range(SIDE):
            b_row, c_row = read_record(b_epoch['rows'][i]), read_record(c_epoch['rows'][i])
            b_audit, c_audit = read_record(b_final['audit_rows'][i]), read_record(c_final['audit_rows'][i])
            cells = [{'budget_index': budget, 'vaccine_budget': budget / 100, 'vaccine_only': b_row['cells'][budget]['policy'], 'sequential': c_row['cells'][budget]['policy'],
                      'B_kind': b_row['cells'][budget]['kind'], 'C_kind': c_row['cells'][budget]['kind'], 'B_audit': _compact_audit(b_audit['cells'][budget]), 'C_audit': _compact_audit(c_audit['cells'][budget])} for budget in range(SIDE)]
            final_rows.append(write_json(root / 'rows' / f'row_{i:03d}.json.gz', {'schema_version': '2.0', 'binding': binding, 'source': selected_rows[(chunk, i)], 'cells': cells,
                                         'B_row': b_epoch['rows'][i], 'C_row': c_epoch['rows'][i], 'B_audit_row': b_final['audit_rows'][i], 'C_audit_row': c_final['audit_rows'][i]}))
        receipt = {'schema_version': '2.0', 'binding': binding, 'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'row_count': SIDE, 'cell_count': SIDE * SIDE,
                   'B_validation': b_receipt, 'B_freeze': freeze_record, 'C_validation': c_receipt, 'final_rows': final_rows,
                   'wall_seconds': time.perf_counter() - started, 'global_optimality_certified': False, 'visual_smoothing': False}
        return write_json(root / 'chunk.json', receipt)
    except Exception as exc:
        write_json(root / 'failed.json', {'binding': binding, 'status': 'failed', 'diagnostic': getattr(exc, 'diagnostic', {'exception_type': type(exc).__name__, 'message': str(exc)}),
                   'wall_seconds': time.perf_counter() - started, 'completed_rows_retained': True, 'automatic_retry': False})
        raise


def _validate_rescue_selection(selection, numerical, polish, binding, stage, previous):
    if selection['binding'] != binding or selection['stage'] != stage or selection['epoch'] != previous or selection['maximum_rescue_rounds'] != 1 or selection['audit_candidates_used'] is not False:
        raise ValueError('rescue selection identity mismatch')
    checks, triggers = selection['checks'], set()
    if [(item['initial_index'], item['budget_index']) for item in checks] != sorted(numerical):
        raise ValueError('rescue selection numerical coverage mismatch')
    for item in checks:
        coordinate = (item['initial_index'], item['budget_index'])
        improvement, gap = item['own_polish_scaled_improvement'], item['direct_neighbor_scaled_gap']
        if any(type(value) not in (int, float) or not math.isfinite(value) or value < 0 for value in (improvement, gap)) or improvement != polish[coordinate]:
            raise ValueError('rescue selection scores differ from final polish')
        triggered = improvement > 1e-8 or gap > 1e-6
        if item['triggered'] is not triggered:
            raise ValueError('rescue trigger differs from its finite thresholds')
        if triggered:
            triggers.add(coordinate)
    selected = set(triggers)
    for i, b in triggers:
        selected.update(neighbors(i, b))
    selected &= numerical
    if selection['triggers'] != [list(pair) for pair in sorted(triggers)] or selection['selected'] != [list(pair) for pair in sorted(selected)]:
        raise ValueError('rescue selection omits or adds candidates')
    return selected


def _audit_history_binding(result, cell, view):
    if cell['kind'] == 'analytical':
        if result.get('certificate_sha256') != json_sha256(cell['initial']) or result.get('policy') != cell['policy'] or result.get('fresh_certificate_proof') is not True:
            raise ValueError('analytical audit does not bind its exact final certificate')
    elif (result.get('initial_search_sha256') != json_sha256(cell['initial'])
          or result.get('round_sha256') != [json_sha256(record) for record in cell['rounds']]
          or result.get('final_epoch') != view or result.get('final_epoch_sha256') != json_sha256(view)
          or result.get('search_epoch_sha256') != [record['epoch_sha256'] for record in cell['rounds']]
          or result.get('fresh_evaluator') is not True):
        raise ValueError('numerical audit does not bind its exact final history and epoch')
    final = cell['rounds'][-1] if cell['rounds'] else cell['initial']
    if result.get('final_strict_scaled_score') != final['final_strict_scaled_score']:
        raise ValueError('audit final score differs from its retained policy history')


def verify_combination(config, sources, chunk, output_root, numerical=False):
    """Check all pinned bytes, stage coverage, accepted audits and frozen B.

This checks saved independent numerical audits without executing another search
or epidemic replay. The compute task already performs that independent replay.
"""
    if numerical is not False:
        raise ValueError('saved-result verification does not rerun numerical work')
    root = owned(output_root) / 'chunks' / f'chunk_{chunk:02d}'
    binding = _binding(config, sources, chunk)
    path = owned(root / 'chunk.json')
    raw = path.read_bytes()
    chunk_record = {'path': path.relative_to(ROOT).as_posix(), 'sha256': hashlib.sha256(raw).hexdigest(), 'bytes': len(raw)}
    receipt = read_record(chunk_record)
    if receipt['binding'] != binding or receipt['status'] not in ('valid', 'valid_with_warnings') or receipt['error_count'] != 0 or receipt['errors'] != [] or receipt['row_count'] != SIDE or receipt['cell_count'] != SIDE * SIDE:
        raise ValueError('chunk acceptance or coverage mismatch')
    if receipt['global_optimality_certified'] is not False or receipt['visual_smoothing'] is not False:
        raise ValueError('chunk incorrectly claims global optimality or smoothing')
    freeze = read_record(receipt['B_freeze'])
    fixed = np.asarray(freeze['coverage8'], dtype=float)
    if freeze['binding'] != binding or freeze['B_validation'] != receipt['B_validation'] or fixed.shape != (SIDE, SIDE, 8) or not np.isfinite(fixed).all() or freeze['coverage_sha256'] != opt.array_sha256(fixed):
        raise ValueError('invalid B freeze')
    stage_data = {}
    for stage in ('B', 'C'):
        validation = read_record(receipt[stage + '_validation'])
        expected_freeze = None if stage == 'B' else receipt['B_freeze']
        if validation['binding'] != binding or validation['stage'] != stage or validation.get('status') not in ('valid', 'valid_with_warnings') or validation['error_count'] != 0 or validation['errors'] != [] or validation['row_count'] != SIDE or validation['cell_count'] != SIDE * SIDE or validation['B_freeze'] != expected_freeze:
            raise ValueError('stage acceptance binding mismatch')
        if len(validation['epochs']) != 5 or len(validation['audit_rows']) != SIDE or validation['final_epoch'] != validation['epochs'][-1] or validation['candidate_adopted_by_audit'] is not False:
            raise ValueError('stage lacks complete finite search and independent audit')
        previous, numerical_cells, polish, selected = None, set(), {}, set()
        for number, epoch_record in enumerate(validation['epochs']):
            epoch = read_record(epoch_record)
            if epoch['binding'] != binding or epoch['stage'] != stage or epoch['epoch_index'] != number or epoch['previous_epoch'] != previous or len(epoch['rows']) != SIDE or epoch['B_freeze'] != expected_freeze:
                raise ValueError('epoch history or coverage mismatch')
            if number == 4:
                selected = _validate_rescue_selection(read_record(epoch['rescue_selection']), numerical_cells, polish, binding, stage, previous)
            policies = np.empty((SIDE, SIDE, 12))
            for i, record in enumerate(epoch['rows']):
                row = read_record(record)
                source = sources.rows[(chunk, i)]
                if row['binding'] != binding or row['stage'] != stage or row['operation'] != f'epoch_{number}' or row['initial_index'] != i or row['previous_epoch'] != previous or row['B_freeze'] != expected_freeze or row['source_row_sha256'] != sources.row_digests[source['row_id']] or len(row['cells']) != SIDE:
                    raise ValueError('epoch row identity mismatch')
                for b, cell in enumerate(row['cells']):
                    if cell['budget_index'] != b or cell['kind'] not in ('numerical', 'analytical'):
                        raise ValueError('cell coordinates or kind mismatch')
                    expected_phases = [('propagation', 0), ('propagation', 1), ('polish', 0)][:min(number, 3)]
                    if number == 4 and (i, b) in selected:
                        expected_phases.append(('rescue', 0))
                    if cell['kind'] == 'analytical':
                        expected_phases = []
                    if [(item['phase'], item['round_index']) for item in cell['rounds']] != expected_phases:
                        raise ValueError('finite search round or rescue coverage mismatch')
                    if number == 3 and cell['kind'] == 'numerical':
                        numerical_cells.add((i, b))
                        polish[(i, b)] = cell['rounds'][-1]['scaled_improvement']
                    _require(cell['initial'])
                    target_fixed = None if stage == 'B' else fixed[i, b]
                    _result_identity(cell['initial'], source, b, stage, target_fixed)
                    for result in cell['rounds']:
                        _require(result)
                        _result_identity(result, source, b, stage, target_fixed)
                    last = cell['rounds'][-1] if cell['rounds'] else cell['initial']
                    if cell['policy'] != last['policy']:
                        raise ValueError('saved winner differs from numerical history')
                    policies[i, b] = opt.policy_vector(cell['policy'])
            if not np.isfinite(policies).all() or opt.array_sha256(policies) != epoch['policy_sha256']:
                raise ValueError('epoch policy hash mismatch')
            if (stage == 'B' and np.any(policies[:, :, 8:] != 0)) or (stage == 'C' and opt.array_sha256(policies[:, :, :8]) != opt.array_sha256(fixed)):
                raise ValueError('B/C stage vaccination-screening separation failed')
            if number == 4 and stage == 'B' and opt.array_sha256(policies[:, :, :8]) != opt.array_sha256(fixed):
                raise ValueError('B freeze differs from the final B grid')
            previous = epoch_record
        warning_counts, max_gap, max_direct, analytical = Counter(), 0.0, 0.0, 0
        for i, record in enumerate(validation['audit_rows']):
            row = read_record(record)
            detailed = read_record(epoch['rows'][i])
            if row['binding'] != binding or row['stage'] != stage or row['operation'] != 'audit' or row['initial_index'] != i or row['previous_epoch'] != validation['final_epoch'] or row['B_freeze'] != expected_freeze or row['source_row_sha256'] != sources.row_digests[sources.rows[(chunk, i)]['row_id']] or len(row['cells']) != SIDE:
                raise ValueError('audit row identity mismatch')
            for b, value in enumerate(row['cells']):
                if value['budget_index'] != b or value['kind'] != detailed['cells'][b]['kind']:
                    raise ValueError('audit cell coordinate mismatch')
                result = value['result']
                passed(result, audit=True)
                _result_identity(result, sources.rows[(chunk, i)], b, stage, None if stage == 'B' else fixed[i, b])
                _audit_history_binding(result, detailed['cells'][b], epoch_view(stage, chunk, i, b, policies, validation['final_epoch']))
                warning_counts.update(set(result['warnings']))
                max_gap, max_direct = max(max_gap, result['scaled_gap']), max(max_direct, result['direct_reuse_scaled_gap'])
                analytical += value['kind'] == 'analytical'
        if dict(warning_counts) != validation['warning_counts'] or max_gap != validation['max_scaled_gap'] or max_direct != validation['max_direct_reuse_scaled_gap'] or analytical != validation['analytical_cell_count'] or SIDE * SIDE - analytical != validation['numerical_cell_count']:
            raise ValueError('stage audit summary mismatch')
        stage_data[stage] = (validation, epoch)
    if len(receipt['final_rows']) != SIDE:
        raise ValueError('final row coverage mismatch')
    for i, record in enumerate(receipt['final_rows']):
        row = read_record(record)
        if row['binding'] != binding or row['source'] != sources.rows[(chunk, i)] or len(row['cells']) != SIDE:
            raise ValueError('final row source or coverage mismatch')
        for stage, method in (('B', 'vaccine_only'), ('C', 'sequential')):
            validation, epoch = stage_data[stage]
            if row[stage + '_row'] != epoch['rows'][i] or row[stage + '_audit_row'] != validation['audit_rows'][i]:
                raise ValueError('final row changed its detailed provenance')
            detailed, audits = read_record(epoch['rows'][i]), read_record(validation['audit_rows'][i])
            for b, cell in enumerate(row['cells']):
                if cell['budget_index'] != b or cell['vaccine_budget'] != b / 100 or cell[method] != detailed['cells'][b]['policy'] or cell[stage + '_kind'] != detailed['cells'][b]['kind'] or cell[stage + '_audit'] != _compact_audit(audits['cells'][b]):
                    raise ValueError('compact final row differs from audited numerical result')
    return {'record': chunk_record, 'receipt': receipt, 'status': 'valid_with_warnings', 'row_count': SIDE, 'cell_count': SIDE * SIDE, 'numerical_replay_performed': False}
