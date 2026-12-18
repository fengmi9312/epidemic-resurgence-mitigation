"""Isolated, finite C repair for the explicitly authorized restart chunk 24.

Original B and C histories stay byte-for-byte in their original owner. Two new
synchronous local-search epochs precede a fresh independent full-C audit. The
original failed audit supplies no search candidates. New receipts bind both
identities, rather than relabelling old evidence with a new manifest.
"""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import asdict
import hashlib
import math
from types import SimpleNamespace
import time

import numpy as np

from experiments.joint_vaccination_transition.engine import source_context
from . import certificates, optimization as opt, rounds, simple_grid as g, sources as src

CHUNK = 24
REPAIR_ROUNDS = 2
_WORKER = None


def pin(path):
    path = g.owned(path)
    payload = path.read_bytes()
    return {'path': path.relative_to(g.ROOT).as_posix(), 'bytes': len(payload), 'sha256': hashlib.sha256(payload).hexdigest()}


def _contract(config, base_config, sources):
    if type(config.get('chunk_index')) is not int or config['chunk_index'] != CHUNK or type(config.get('repair_rounds')) is not int or config['repair_rounds'] != REPAIR_ROUNDS:
        raise ValueError('repair is exactly chunk 24 and two finite synchronous rounds')
    if config['version'] == base_config['version'] or base_config['version'] != 'v2_restart':
        raise ValueError('repair requires a new owner and the original restart lineage')
    root = g.owned(config['output_root'])
    if root != g.owned('outputs/sequential_vaccination_transition/' + config['version']) or g.owned(config['log_root']) != g.owned('logs/sequential_vaccination_transition/' + config['version']):
        raise ValueError('repair output and log roots must match its new version')
    if g.owned(base_config['output_root']) != g.owned('outputs/sequential_vaccination_transition/v2_restart'):
        raise ValueError('original owner changed')
    old_limits, limits = opt.SearchLimits(**base_config['search']), opt.SearchLimits(**config['search'])
    if asdict(limits) != {**asdict(old_limits), 'local_maxiter': 800}:
        raise ValueError('repair changes only local_maxiter to 800; tolerances stay unchanged')
    selected = {k: v for k, v in sources.rows.items() if k[0] == CHUNK}
    if set(selected) != {(CHUNK, i) for i in range(g.SIDE)}:
        raise ValueError('repair source coverage is incomplete')
    return root / 'chunks' / 'chunk_24', g._binding(config, sources, CHUNK), g._binding(base_config, sources, CHUNK), old_limits, limits


def _policies(epoch):
    values = np.empty((g.SIDE, g.SIDE, 12))
    for i, record in enumerate(epoch['rows']):
        row = g.read_record(record)
        if row['initial_index'] != i or len(row['cells']) != g.SIDE:
            raise ValueError('epoch row coverage mismatch')
        for b, cell in enumerate(row['cells']):
            if cell['budget_index'] != b:
                raise ValueError('epoch budget coverage mismatch')
            values[i, b] = opt.policy_vector(cell['policy'])
    if not np.isfinite(values).all() or opt.array_sha256(values) != epoch['policy_sha256']:
        raise ValueError('complete finite epoch policy hash mismatch')
    return values


def _original_epochs(final_record):
    result, current = [], final_record
    for number in reversed(range(5)):
        value = g.read_record(current)
        if value['epoch_index'] != number:
            raise ValueError('original epoch sequence mismatch')
        result.append(current)
        current = value['previous_epoch']
    if current is not None:
        raise ValueError('unexpected original epoch predecessor')
    return result[::-1]


def _verify_original_stage(sources, binding, stage, epoch_records, fixed, freeze_record, limits, validation_record=None):
    """Verify saved complete epochs and their exact finite history; no searches."""
    previous, previous_policies, numerical, polish = None, None, set(), {}
    for number, record in enumerate(epoch_records):
        epoch = g.read_record(record)
        expected_freeze = None if stage == 'B' else freeze_record
        if epoch['binding'] != binding or epoch['stage'] != stage or epoch['epoch_index'] != number or epoch['previous_epoch'] != previous or epoch['B_freeze'] != expected_freeze or len(epoch['rows']) != g.SIDE:
            raise ValueError('original epoch binding or coverage mismatch')
        selected = g._validate_rescue_selection(g.read_record(epoch['rescue_selection']), numerical, polish, binding, stage, previous) if number == 4 else set()
        if number != 4 and epoch['rescue_selection'] is not None:
            raise ValueError('unexpected original rescue selection')
        for i, row_record in enumerate(epoch['rows']):
            row, source = g.read_record(row_record), sources.rows[(CHUNK, i)]
            old_row = None if previous is None else g.read_record(g.read_record(previous)['rows'][i])
            if row['binding'] != binding or row['stage'] != stage or row['operation'] != f'epoch_{number}' or row['initial_index'] != i or row['previous_epoch'] != previous or row['B_freeze'] != expected_freeze or row['source_row_sha256'] != sources.row_digests[source['row_id']] or len(row['cells']) != g.SIDE:
                raise ValueError('original row identity mismatch')
            for b, cell in enumerate(row['cells']):
                if cell['budget_index'] != b or cell['kind'] not in ('numerical', 'analytical'):
                    raise ValueError('original cell coordinates or kind mismatch')
                phases = [('propagation', 0), ('propagation', 1), ('polish', 0)][:min(number, 3)]
                if number == 4 and (i, b) in selected:
                    phases.append(('rescue', 0))
                if cell['kind'] == 'analytical':
                    phases = []
                if [(r['phase'], r['round_index']) for r in cell['rounds']] != phases:
                    raise ValueError('original finite search coverage mismatch')
                target_fixed = None if stage == 'B' else fixed[i, b]
                for result in [cell['initial'], *cell['rounds']]:
                    g.passed(result)
                    g._result_identity(result, source, b, stage, target_fixed)
                    if cell['kind'] == 'numerical' and result['search_limits'] != asdict(limits):
                        raise ValueError('original search limits changed')
                final = (cell['rounds'] or [cell['initial']])[-1]
                if cell['policy'] != final['policy']:
                    raise ValueError('original incumbent differs from history')
                if old_row is not None:
                    old = old_row['cells'][b]
                    if cell['kind'] != old['kind'] or cell['initial'] != old['initial'] or cell['rounds'][:len(old['rounds'])] != old['rounds']:
                        raise ValueError('original epoch rewrote earlier history')
                    added = cell['rounds'][len(old['rounds']):]
                    if added:
                        view = g.epoch_view(stage, CHUNK, i, b, previous_policies, previous)
                        r = added[0]
                        if len(added) != 1 or r['frozen_epoch'] != view or r['epoch_sha256'] != g.json_sha256(view) or r['initial_search_sha256'] != g.json_sha256(cell['initial']) or r['prior_round_sha256'] != [g.json_sha256(x) for x in old['rounds']] or r['sequence_index'] != len(old['rounds']) or r['round_upper_limits'] != rounds.ROUND_UPPER_LIMITS:
                            raise ValueError('original round does not bind its authenticated frozen grid')
                    elif cell != old:
                        raise ValueError('unmodified original cell changed')
                if number == 3 and cell['kind'] == 'numerical':
                    numerical.add((i, b))
                    polish[i, b] = final['scaled_improvement']
        policies = _policies(epoch)
        if (stage == 'B' and np.any(policies[:, :, 8:] != 0)) or (stage == 'C' and opt.array_sha256(policies[:, :, :8]) != opt.array_sha256(fixed)):
            raise ValueError('original B/C separation failed')
        previous, previous_policies = record, policies
    if len(epoch_records) != 5 or (stage == 'B' and opt.array_sha256(policies[:, :, :8]) != opt.array_sha256(fixed)):
        raise ValueError('incomplete original history or changed B freeze')
    if validation_record is not None:
        validation = g.read_record(validation_record)
        if validation['binding'] != binding or validation['stage'] != stage or validation['status'] not in ('valid', 'valid_with_warnings') or validation['error_count'] != 0 or validation['errors'] != [] or validation['row_count'] != g.SIDE or validation['cell_count'] != g.SIDE ** 2 or validation['epochs'] != epoch_records or validation['final_epoch'] != previous or validation['B_freeze'] != expected_freeze or validation['candidate_adopted_by_audit'] is not False or len(validation['audit_rows']) != g.SIDE:
            raise ValueError('original stage validation mismatch')
        warnings, maximum, direct, analytical = Counter(), 0., 0., 0
        for i, row_record in enumerate(validation['audit_rows']):
            row, history = g.read_record(row_record), g.read_record(epoch['rows'][i])
            if row['binding'] != binding or row['stage'] != stage or row['operation'] != 'audit' or row['initial_index'] != i or row['previous_epoch'] != previous or row['B_freeze'] != expected_freeze or row['source_row_sha256'] != sources.row_digests[sources.rows[(CHUNK, i)]['row_id']] or len(row['cells']) != g.SIDE:
                raise ValueError('original audit row mismatch')
            for b, value in enumerate(row['cells']):
                result = value['result']
                if value['budget_index'] != b or value['kind'] != history['cells'][b]['kind']:
                    raise ValueError('original audit coordinate mismatch')
                g.passed(result, audit=True)
                g._result_identity(result, sources.rows[(CHUNK, i)], b, stage, None if stage == 'B' else fixed[i, b])
                g._audit_history_binding(result, history['cells'][b], g.epoch_view(stage, CHUNK, i, b, policies, previous))
                warnings.update(set(result['warnings']))
                maximum, direct = max(maximum, result['scaled_gap']), max(direct, result['direct_reuse_scaled_gap'])
                analytical += value['kind'] == 'analytical'
        if dict(warnings) != validation['warning_counts'] or maximum != validation['max_scaled_gap'] or direct != validation['max_direct_reuse_scaled_gap'] or analytical != validation['analytical_cell_count'] or g.SIDE ** 2 - analytical != validation['numerical_cell_count']:
            raise ValueError('original audit summary mismatch')
    return policies


def _adoption(config, base_config, sources):
    root, binding, old_binding, old_limits, _ = _contract(config, base_config, sources)
    original = g.owned(base_config['output_root']) / 'chunks' / 'chunk_24'
    failure_record = config['base_failure_record']
    if g.owned(failure_record['path']) != original / 'failed.json':
        raise ValueError('failure pin does not belong to original chunk 24')
    failure = g.read_record(failure_record)
    if failure['binding'] != old_binding or failure['status'] != 'failed':
        raise ValueError('original failure lineage mismatch')
    freeze_record, b_validation = pin(original / 'frozen_B.json.gz'), pin(original / 'B/validation.json')
    freeze = g.read_record(freeze_record)
    fixed = np.asarray(freeze['coverage8'], dtype=float)
    if freeze['binding'] != old_binding or freeze['B_validation'] != b_validation or fixed.shape != (g.SIDE, g.SIDE, 8) or not np.isfinite(fixed).all() or freeze['coverage_sha256'] != opt.array_sha256(fixed):
        raise ValueError('original frozen B is not authenticated')
    b_epochs = g.read_record(b_validation)['epochs']
    c_epochs = _original_epochs(pin(original / 'C/epoch_4.json'))
    _verify_original_stage(sources, old_binding, 'B', b_epochs, fixed, freeze_record, old_limits, b_validation)
    _verify_original_stage(sources, old_binding, 'C', c_epochs, fixed, freeze_record, old_limits)
    return {'schema_version': '1.0', 'binding': binding, 'original_binding': old_binding, 'base_failure': failure_record,
            'B_validation': b_validation, 'B_freeze': freeze_record, 'B_epochs': b_epochs, 'C_epochs': c_epochs,
            'C_final_epoch': c_epochs[-1], 'frozen_coverage_sha256': opt.array_sha256(fixed),
            'B_recomputed': False, 'original_C_audit_accepted': False, 'failed_audit_candidates_used': False,
            'original_epoch_metadata_verified': True, 'new_C_strict_replay_pending': True}


def adopt(config, base_config, sources):
    """Verify and pin the original B acceptance and five complete C epochs."""
    root, *_ = _contract(config, base_config, sources)
    value = _adoption(config, base_config, sources)
    path = root / 'adoption.json'
    if path.exists():
        record = pin(path)
        if g.read_record(record) != value:
            raise ValueError('existing adoption differs from current exact parents')
        return record
    return g.write_json(path, value)


def _load_adoption(config, base_config, sources, verify_original=True):
    root, binding, old_binding, old_limits, limits = _contract(config, base_config, sources)
    record = pin(root / 'adoption.json')
    value = g.read_record(record)
    if value['binding'] != binding or value['original_binding'] != old_binding or value['base_failure'] != config['base_failure_record']:
        raise ValueError('repair adoption identity mismatch')
    if verify_original and value != _adoption(config, base_config, sources):
        raise ValueError('repair adoption parent bytes changed')
    fixed = np.asarray(g.read_record(value['B_freeze'])['coverage8'], dtype=float)
    if opt.array_sha256(fixed) != value['frozen_coverage_sha256']:
        raise ValueError('repair fixed B changed')
    return root, binding, old_limits, limits, record, value, fixed


def _endpoints(searches):
    return [entry[key] for search in searches for entry in search['DE_repeats'] for key in ('endpoint_policy', 'polished_policy') if entry[key] is not None]


def _start_set(ev, source, cell, incumbent, view, searches, limits, repair_candidates=()):
    neighbors = rounds._epoch(ev, source, cell, view, incumbent)
    return opt.distinct_policies(ev, [incumbent, *neighbors, opt._baseline(ev, cell), *_endpoints(searches), *(x['policy'] for x in repair_candidates)], limits.distinct_start_tolerance)


def _repair_history(ev, source, cell, original, repairs, old_limits, limits, replay=False):
    current, score, searches, old_candidates, checked = rounds._history(ev, source, cell, original['initial'], original['rounds'], old_limits, replay=replay)
    if not np.array_equal(current, opt.policy_vector(original['policy'])):
        raise ValueError('original C history does not retain its incumbent')
    candidates = []
    if len(repairs) > REPAIR_ROUNDS:
        raise ValueError('repair exceeded two rounds')
    for index, result in enumerate(repairs):
        g.passed(result)
        g._result_identity(result, source, cell['budget_index'], 'C', ev.fixed)
        if result['repair_index'] != index or result['repair_round_limit'] != REPAIR_ROUNDS or result['search_limits'] != asdict(limits) or result['original_cell_sha256'] != g.json_sha256(original) or result['prior_repair_sha256'] != [g.json_sha256(x) for x in repairs[:index]] or result['epoch_sha256'] != g.json_sha256(result['frozen_epoch']) or result['independent_audit_performed'] is not False or result['exact_tie_policy'] != 'retain_previous_incumbent':
            raise ValueError('repair finite contract or original history binding mismatch')
        starts = _start_set(ev, source, cell, current, result['frozen_epoch'], searches, limits)
        if not np.array_equal(starts, result['starts']) or result['expected_distinct_starts'] != len(starts) or result['attempted_distinct_starts'] != len(starts) or len(result['trace']) != len(starts):
            raise ValueError('repair omitted a distinct start')
        rounds._close_score(score, result['initial_strict_scaled_score'])
        best, best_score = current.copy(), result['initial_strict_scaled_score']
        expected = [('direct_start', p, None) for p in starts]
        for p, trace in zip(starts, result['trace']):
            endpoint = rounds._local_endpoint(ev, trace, p, 'repair')
            if endpoint is not None:
                expected.append(('local_endpoint', endpoint, trace['strict_scaled_score']))
        if len(result['candidates']) != len(expected) or result['warnings'] != opt._warnings(result['trace']):
            raise ValueError('repair candidate inventory or warnings mismatch')
        for candidate, (method, p, saved_score) in zip(result['candidates'], expected):
            value = candidate['strict_scaled_score']
            if candidate['method'] != method or not np.array_equal(candidate['policy'], p) or not math.isfinite(value):
                raise ValueError('repair candidate order or score mismatch')
            if saved_score is not None:
                rounds._close_score(value, saved_score)
            if value < best_score:
                best, best_score = p.copy(), value
            candidates.append({'origin': f'repair_{index}', **candidate})
            if replay:
                actual = ev.evaluate(ev.check_stage(p), strict=True)[0]
                rounds._close_score(actual, value)
                checked.append({'candidate_index': len(checked), 'origin': f'repair_{index}', 'strict_scaled_score': actual})
        if not np.array_equal(opt.policy_vector(result['policy']), best) or result['final_strict_scaled_score'] != best_score or result['scaled_improvement'] != result['initial_strict_scaled_score'] - best_score:
            raise ValueError('repair incumbent regressed or violated exact-tie retention')
        if replay:
            opt.validate_method(ev.context, ev.settings, source, ev.budget, result['policy'])
            rounds._close_score(ev.evaluate(best, strict=True)[0], best_score)
        current, score = best, best_score
    return current, score, searches, old_candidates, candidates, checked


def repair_cell(context, settings, source, cell, original, repairs, view, old_limits, limits, fixed):
    """One new local pass; every candidate is generated here, never by audit."""
    started, ev, result = opt._clock(), None, {}
    try:
        if len(repairs) >= REPAIR_ROUNDS:
            raise ValueError('two repair rounds exhausted')
        ev = opt.StrictStageEvaluation(context, settings, source, cell['vaccine_budget'], 'C', fixed)
        current, score, searches, _, _, _ = _repair_history(ev, source, cell, original, repairs, old_limits, limits)
        rounds._close_score(ev.evaluate(current, strict=True)[0], score)
        starts = _start_set(ev, source, cell, current, view, searches, limits)
        best, best_score, candidates, traces = current.copy(), score, [], []
        result = {**opt._identity(source, cell, 'C', fixed), 'repair_index': len(repairs), 'repair_round_limit': REPAIR_ROUNDS,
                  'original_cell_sha256': g.json_sha256(original), 'prior_repair_sha256': [g.json_sha256(x) for x in repairs],
                  'frozen_epoch': deepcopy(view), 'epoch_sha256': g.json_sha256(view), 'search_limits': asdict(limits),
                  'starts': [p.tolist() for p in starts], 'candidates': candidates, 'trace': traces,
                  'independent_audit_performed': False, 'exact_tie_policy': 'retain_previous_incumbent',
                  'global_optimality_certified': False, 'secondary_selection_applied': False}
        def consider(policy, method):
            nonlocal best, best_score
            value = ev.evaluate(policy, strict=True)[0]
            candidates.append({'method': method, 'policy': policy.tolist(), 'strict_scaled_score': value})
            if value < best_score:
                best, best_score = policy.copy(), value
        for p in starts:
            consider(p, 'direct_start')
        for p in starts:
            end, _, trace = opt._local_attempt(ev, p, limits, 'round_repair')
            traces.append(trace)
            if end is not None:
                consider(end, 'local_endpoint')
        previous_policy = repairs[-1]['policy'] if repairs else original['policy']
        policy = ev.record((best_score, best, 'sequential_C_repair')) if best_score < score else deepcopy(previous_policy)
        validation = opt.validate_method(context, settings, source, ev.budget, policy)
        errors = ['numerical_evaluation_failures'] if ev.numerical_failures else []
        result.update(status='failed' if errors else 'valid_with_warnings', error_count=len(errors), errors=errors, warnings=opt._warnings(traces), policy=policy,
                      expected_distinct_starts=len(starts), attempted_distinct_starts=len(traces), initial_strict_scaled_score=score, final_strict_scaled_score=best_score,
                      scaled_improvement=score-best_score, numerical_evaluation_failure_count=len(ev.numerical_failures), numerical_failures=ev.numerical_failures,
                      strict_policy_validation=validation, evaluations=ev.calls, **opt._elapsed(started))
        return result
    except Exception as exc:
        raise rounds._failure('repair_C', exc, ev, result, started) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def audit_cell(context, settings, source, cell, original, repairs, view, old_limits, limits, fixed):
    """Fresh strict replay of all histories and new audit searches; no adoption."""
    started, ev, result = opt._clock(), None, {}
    try:
        if len(repairs) != REPAIR_ROUNDS:
            raise ValueError('audit requires both complete repair rounds')
        ev = opt.StrictStageEvaluation(context, settings, source, cell['vaccine_budget'], 'C', fixed)
        final, score, searches, old_candidates, candidates, checked = _repair_history(ev, source, cell, original, repairs, old_limits, limits, replay=True)
        rounds._close_score(ev.evaluate(final, strict=True)[0], score)
        starts = _start_set(ev, source, cell, final, view, searches, limits, candidates)
        direct, traces = [], []
        result = {**opt._identity(source, cell, 'C', fixed), 'original_cell_sha256': g.json_sha256(original), 'repair_sha256': [g.json_sha256(x) for x in repairs],
                  'final_epoch': deepcopy(view), 'final_epoch_sha256': g.json_sha256(view), 'search_limits': asdict(limits),
                  'starts': [p.tolist() for p in starts], 'history_replay': checked, 'history_candidates_expected': len(old_candidates)+len(candidates),
                  'history_candidates_replayed': len(checked), 'direct_reuse': direct, 'trace': traces, 'candidate_adopted': False,
                  'fresh_evaluator': True, 'global_optimality_certified': False, 'secondary_selection_applied': False}
        for p in starts:
            direct.append({'policy': p.tolist(), 'strict_scaled_score': ev.evaluate(p, strict=True)[0]})
        for p in starts:
            _, _, trace = opt._local_attempt(ev, p, limits, 'independent_repair_audit')
            traces.append(trace)
        validation = opt.validate_method(context, settings, source, ev.budget, repairs[-1]['policy'])
        scores = [score, *(x['strict_scaled_score'] for x in checked), *(x['strict_scaled_score'] for x in direct)]
        scores.extend(t['strict_scaled_score'] for t in traces if t['candidate_feasible'] and t['strict_scaled_score'] is not None and t['strict_scaled_score'] < 1000)
        best = min(scores)
        gap, direct_gap = max(0., score-best), max(0., score-min(x['strict_scaled_score'] for x in direct))
        errors = []
        if max(gap, direct_gap) > limits.acceptance_scaled_tolerance:
            errors.append('independent_repair_audit_gap_exceeds_hard_gate')
        if ev.numerical_failures:
            errors.append('numerical_evaluation_failures')
        if len(checked) != len(old_candidates)+len(candidates) or len(traces) != len(starts):
            errors.append('independent_repair_audit_coverage_mismatch')
        warnings = list(dict.fromkeys([*original['initial']['warnings'], *(w for r in original['rounds'] for w in r['warnings']), *(w for r in repairs for w in r['warnings']), *opt._warnings(traces)]))
        if gap > 0:
            warnings.append('independent_repair_audit_found_remaining_improvement')
        result.update(status='failed' if errors else 'valid_with_warnings', error_count=len(errors), errors=errors, warnings=warnings,
                      expected_distinct_starts=len(starts), attempted_distinct_starts=len(traces), final_strict_scaled_score=score, best_strict_scaled_score=best,
                      scaled_gap=gap, direct_reuse_scaled_gap=direct_gap, numerical_evaluation_failure_count=len(ev.numerical_failures), numerical_failures=ev.numerical_failures,
                      strict_policy_validation=validation, evaluations=ev.calls, **opt._elapsed(started))
        return result
    except Exception as exc:
        raise rounds._failure('audit_repaired_C', exc, ev, result, started) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def _initialize(config, base_config, sources, adoption_record, previous_record, operation, policies, fixed):
    global _WORKER
    root, binding, old_limits, limits, record, adoption, authenticated_fixed = _load_adoption(config, base_config, sources, verify_original=False)
    if record != adoption_record or opt.array_sha256(fixed) != opt.array_sha256(authenticated_fixed):
        raise ValueError('worker adoption mismatch')
    epoch = g.read_record(previous_record)
    if epoch['policy_sha256'] != opt.array_sha256(policies):
        raise ValueError('worker frozen epoch mismatch')
    source = sources.rows[(CHUNK, 0)]
    settings, context = source_context(source['profile'], source['r0'])
    _WORKER = SimpleNamespace(root=root, binding=binding, old_limits=old_limits, limits=limits, sources=sources, adoption=adoption,
                              adoption_record=adoption_record, previous=previous_record, epoch=epoch, operation=operation,
                              policies=policies, fixed=fixed, settings=settings, context=context)


def _row(initial):
    state, completed, coordinate, started = _WORKER, [], None, time.perf_counter()
    try:
        source = state.sources.rows[(CHUNK, initial)]
        source_row = src.load_row(state.sources, source)
        original_epoch = g.read_record(state.adoption['C_final_epoch'])
        original_record = original_epoch['rows'][initial]
        original_row, previous_row = g.read_record(original_record), g.read_record(state.epoch['rows'][initial])
        for b, cell in enumerate(source_row['cells']):
            coordinate = [CHUNK, initial, b]
            original = original_row['cells'][b]
            repairs = [] if state.operation == 'epoch_0' else previous_row['cells'][b]['repairs']
            view = g.epoch_view('C', CHUNK, initial, b, state.policies, state.previous)
            fixed = state.fixed[initial, b]
            if state.operation == 'audit':
                result = certificates.validate_certificate(state.context, state.settings, source, cell, original['initial'], fixed) if original['kind'] == 'analytical' else audit_cell(state.context, state.settings, source, cell, original, repairs, view, state.old_limits, state.limits, fixed)
                g._require(result, audit=True)
                completed.append({'budget_index': b, 'kind': original['kind'], 'result': result})
            else:
                updated = list(repairs)
                if original['kind'] == 'numerical':
                    result = repair_cell(state.context, state.settings, source, cell, original, repairs, view, state.old_limits, state.limits, fixed)
                    g._require(result)
                    updated.append(result)
                policy = updated[-1]['policy'] if updated else original['policy']
                if opt.array_sha256(opt.policy_vector(policy)[:8]) != opt.array_sha256(fixed):
                    raise ValueError('repair changed frozen B')
                completed.append({'budget_index': b, 'kind': original['kind'], 'original_cell_sha256': g.json_sha256(original), 'repairs': updated, 'policy': policy})
        if len(completed) != g.SIDE:
            raise ValueError('repair row coverage mismatch')
        value = {'schema_version': '1.0', 'binding': state.binding, 'stage': 'C', 'operation': state.operation, 'initial_index': initial,
                 'adoption': state.adoption_record, 'original_row': original_record, 'source_row_sha256': state.sources.row_digests[source['row_id']],
                 'previous_epoch': state.previous, 'B_freeze': state.adoption['B_freeze'], 'cells': completed, 'wall_seconds': time.perf_counter()-started}
        record = g.write_json(state.root / 'C' / state.operation / f'row_{initial:03d}.json.gz', value)
        result = {'status': 'complete', 'initial_index': initial, 'record': record}
        if state.operation != 'audit':
            result['policies'] = [opt.policy_vector(x['policy']).tolist() for x in completed]
        return result
    except Exception as exc:
        failure = g.write_json(state.root / 'C' / state.operation / f'row_{initial:03d}.failed.json.gz',
                               {'binding': state.binding, 'status': 'failed', 'adoption': state.adoption_record, 'coordinate': coordinate, 'completed_cells': completed,
                                'diagnostic': getattr(exc, 'diagnostic', {'exception_type': type(exc).__name__, 'message': str(exc)}), 'wall_seconds': time.perf_counter()-started})
        return {'status': 'failed', 'initial_index': initial, 'failure': failure}


def _run_rows(arguments, workers):
    if workers == 1:
        _initialize(*arguments)
        for i in range(g.SIDE):
            yield _row(i)
        return
    with ProcessPoolExecutor(max_workers=workers, initializer=_initialize, initargs=arguments) as pool:
        for first in range(0, g.SIDE, workers):
            futures = [pool.submit(_row, i) for i in range(first, min(g.SIDE, first+workers))]
            for future in futures:
                yield future.result()


def compute(config, base_config, sources, workers=1):
    """Reuse original B, execute exactly two new C epochs, then a full audit."""
    if type(workers) is not int or not 1 <= workers <= g.SIDE:
        raise ValueError('invalid repair worker count')
    root, binding, _, limits, adoption_record, adoption, fixed = _load_adoption(config, base_config, sources)
    if (root / 'chunk.json').exists():
        return verify_repair(config, base_config, sources)['record']
    if (root / 'started.json').exists():
        raise FileExistsError('partial repair retained; automatic retry is forbidden')
    started = time.perf_counter()
    g.write_json(root / 'started.json', {'binding': binding, 'adoption': adoption_record, 'workers': workers, 'repair_rounds': REPAIR_ROUNDS, 'search_limits': asdict(limits)})
    try:
        previous, epochs = adoption['C_final_epoch'], []
        policies = _policies(g.read_record(previous))
        for number in range(REPAIR_ROUNDS):
            rows, next_policies = [], np.empty_like(policies)
            args = (config, base_config, sources, adoption_record, previous, f'epoch_{number}', policies, fixed)
            for item in _run_rows(args, workers):
                if item['status'] != 'complete':
                    raise opt.StageExecutionError({'message': 'repair row failed; no later batch dispatched', **item})
                i = item['initial_index']
                if i != len(rows):
                    raise ValueError('repair rows unordered or duplicated')
                rows.append(item['record'])
                next_policies[i] = item['policies']
            if len(rows) != g.SIDE or not np.isfinite(next_policies).all():
                raise ValueError('repair epoch incomplete')
            previous = g.write_json(root / 'C' / f'epoch_{number}.json', {'binding': binding, 'stage': 'C', 'epoch_index': number,
                                    'adoption': adoption_record, 'previous_epoch': previous, 'rows': rows,
                                    'policy_sha256': opt.array_sha256(next_policies), 'B_freeze': adoption['B_freeze']})
            epochs.append(previous)
            policies = next_policies
            print({'chunk': CHUNK, 'repair_epoch': number, 'rows': len(rows)}, flush=True)
        audits, warnings, maximum, direct, analytical = [], Counter(), 0., 0., 0
        for item in _run_rows((config, base_config, sources, adoption_record, previous, 'audit', policies, fixed), workers):
            if item['status'] != 'complete':
                raise opt.StageExecutionError({'message': 'fresh C audit failed; no audit candidate adopted', **item})
            if item['initial_index'] != len(audits):
                raise ValueError('repair audit coverage mismatch')
            audits.append(item['record'])
            for value in g.read_record(item['record'])['cells']:
                result = value['result']
                g.passed(result, audit=True)
                warnings.update(set(result['warnings']))
                maximum, direct = max(maximum, result['scaled_gap']), max(direct, result['direct_reuse_scaled_gap'])
                analytical += value['kind'] == 'analytical'
        if len(audits) != g.SIDE:
            raise ValueError('incomplete repair audit')
        validation = {'binding': binding, 'stage': 'C', 'adoption': adoption_record, 'status': 'valid_with_warnings', 'error_count': 0, 'errors': [],
                      'row_count': g.SIDE, 'cell_count': g.SIDE ** 2, 'epochs': epochs, 'final_epoch': previous, 'audit_rows': audits,
                      'B_freeze': adoption['B_freeze'], 'max_scaled_gap': maximum, 'max_direct_reuse_scaled_gap': direct, 'warning_counts': dict(warnings),
                      'analytical_cell_count': analytical, 'numerical_cell_count': g.SIDE ** 2-analytical, 'candidate_adopted_by_audit': False,
                      'global_optimality_certified': False, 'visual_smoothing': False}
        c_validation = g.write_json(root / 'C/validation.json', validation)
        b_final = g.read_record(adoption['B_validation'])
        b_epoch, c_epoch = g.read_record(b_final['final_epoch']), g.read_record(previous)
        final_rows = []
        for i in range(g.SIDE):
            b_row, c_row = g.read_record(b_epoch['rows'][i]), g.read_record(c_epoch['rows'][i])
            b_audit, c_audit = g.read_record(b_final['audit_rows'][i]), g.read_record(audits[i])
            cells = [{'budget_index': b, 'vaccine_budget': b/100, 'vaccine_only': b_row['cells'][b]['policy'], 'sequential': c_row['cells'][b]['policy'],
                      'B_kind': b_row['cells'][b]['kind'], 'C_kind': c_row['cells'][b]['kind'], 'B_audit': g._compact_audit(b_audit['cells'][b]), 'C_audit': g._compact_audit(c_audit['cells'][b])} for b in range(g.SIDE)]
            final_rows.append(g.write_json(root / 'rows' / f'row_{i:03d}.json.gz', {'schema_version': '2.0', 'binding': binding, 'adoption': adoption_record,
                              'source': sources.rows[(CHUNK, i)], 'cells': cells, 'B_row': b_epoch['rows'][i], 'C_row': c_epoch['rows'][i],
                              'B_audit_row': b_final['audit_rows'][i], 'C_audit_row': audits[i]}))
        return g.write_json(root / 'chunk.json', {'schema_version': '2.0', 'binding': binding, 'adoption': adoption_record,
                            'status': 'valid_with_warnings', 'error_count': 0, 'errors': [], 'row_count': g.SIDE, 'cell_count': g.SIDE ** 2,
                            'B_validation': adoption['B_validation'], 'B_freeze': adoption['B_freeze'], 'C_validation': c_validation, 'final_rows': final_rows,
                            'wall_seconds': time.perf_counter()-started, 'global_optimality_certified': False, 'visual_smoothing': False})
    except Exception as exc:
        g.write_json(root / 'failed.json', {'binding': binding, 'adoption': adoption_record, 'status': 'failed', 'automatic_retry': False,
                     'diagnostic': getattr(exc, 'diagnostic', {'exception_type': type(exc).__name__, 'message': str(exc)}),
                     'completed_rows_retained': True, 'wall_seconds': time.perf_counter()-started})
        raise


def _verify_saved_audit(ev, source, cell, original, repairs, view, old_limits, limits, result):
    """Rebuild finite audit inventories from saved evidence, without evaluation."""
    final, score, searches, old_candidates, candidates, _ = _repair_history(ev, source, cell, original, repairs, old_limits, limits)
    starts = _start_set(ev, source, cell, final, view, searches, limits, candidates)
    history = [*old_candidates, *candidates]
    if not np.array_equal(result['starts'], starts) or result['expected_distinct_starts'] != len(starts) or result['attempted_distinct_starts'] != len(starts) or len(result['trace']) != len(starts) or len(result['direct_reuse']) != len(starts):
        raise ValueError('saved repair audit distinct-start inventory is incomplete')
    checked = result['history_replay']
    if result['history_candidates_expected'] != len(history) or result['history_candidates_replayed'] != len(history) or len(checked) != len(history):
        raise ValueError('saved repair audit history replay is incomplete')
    for index, (actual, saved) in enumerate(zip(checked, history)):
        if actual['candidate_index'] != index or actual['origin'] != saved['origin']:
            raise ValueError('saved repair audit history replay order changed')
        rounds._close_score(actual['strict_scaled_score'], saved['strict_scaled_score'])
    for p, direct, trace in zip(starts, result['direct_reuse'], result['trace']):
        if direct['policy'] != p.tolist() or not math.isfinite(direct['strict_scaled_score']) or trace['phase'] != 'independent_repair_audit' or trace['start_policy'] != p.tolist():
            raise ValueError('saved repair audit start or direct score mismatch')
        # The same endpoint validator checks feasibility, repaired bytes and score.
        normalized = {**trace, 'phase': 'round_repair_audit'}
        rounds._local_endpoint(ev, normalized, p, 'repair_audit')
    scores = [score, *(x['strict_scaled_score'] for x in checked), *(x['strict_scaled_score'] for x in result['direct_reuse'])]
    scores.extend(t['strict_scaled_score'] for t in result['trace'] if t['candidate_feasible'] and t['strict_scaled_score'] is not None and t['strict_scaled_score'] < 1000)
    best = min(scores)
    gap = max(0., score-best)
    direct_gap = max(0., score-min(x['strict_scaled_score'] for x in result['direct_reuse']))
    warnings = list(dict.fromkeys([*original['initial']['warnings'], *(w for r in original['rounds'] for w in r['warnings']), *(w for r in repairs for w in r['warnings']), *opt._warnings(result['trace'])]))
    if gap > 0:
        warnings.append('independent_repair_audit_found_remaining_improvement')
    if result['best_strict_scaled_score'] != best or result['scaled_gap'] != gap or result['direct_reuse_scaled_gap'] != direct_gap or result['warnings'] != warnings:
        raise ValueError('saved repair audit gap or warning summary mismatch')


def verify_repair(config, base_config, sources):
    """Authenticate original and new saved evidence without rerunning science."""
    root, binding, old_limits, limits, adoption_record, adoption, fixed = _load_adoption(config, base_config, sources)
    chunk_record = pin(root / 'chunk.json')
    receipt = g.read_record(chunk_record)
    for value in (receipt, g.read_record(receipt['C_validation'])):
        if value['binding'] != binding or value['adoption'] != adoption_record or value['status'] not in ('valid', 'valid_with_warnings') or value['error_count'] != 0 or value['errors'] != [] or value['row_count'] != g.SIDE or value['cell_count'] != g.SIDE ** 2 or value['global_optimality_certified'] is not False or value['visual_smoothing'] is not False or value['B_freeze'] != adoption['B_freeze']:
            raise ValueError('repair acceptance identity or coverage mismatch')
    if receipt['B_validation'] != adoption['B_validation']:
        raise ValueError('repair changed B acceptance')
    validation = g.read_record(receipt['C_validation'])
    if validation['stage'] != 'C' or len(validation['epochs']) != REPAIR_ROUNDS or validation['final_epoch'] != validation['epochs'][-1] or len(validation['audit_rows']) != g.SIDE or validation['candidate_adopted_by_audit'] is not False:
        raise ValueError('repair lacks both rounds or full independent audit')
    previous = adoption['C_final_epoch']
    old_epoch = g.read_record(previous)
    previous_policies = _policies(old_epoch)
    source0 = sources.rows[(CHUNK, 0)]
    settings, context = source_context(source0['profile'], source0['r0'])
    for number, epoch_record in enumerate(validation['epochs']):
        epoch = g.read_record(epoch_record)
        if epoch['binding'] != binding or epoch['stage'] != 'C' or epoch['epoch_index'] != number or epoch['adoption'] != adoption_record or epoch['previous_epoch'] != previous or epoch['B_freeze'] != adoption['B_freeze'] or len(epoch['rows']) != g.SIDE:
            raise ValueError('repair epoch binding mismatch')
        for i, row_record in enumerate(epoch['rows']):
            row, original_row = g.read_record(row_record), g.read_record(old_epoch['rows'][i])
            prior_row = None if number == 0 else g.read_record(g.read_record(previous)['rows'][i])
            source = sources.rows[(CHUNK, i)]
            source_row = src.load_row(sources, source)
            _verify_row(row, binding, adoption_record, adoption, old_epoch['rows'][i], source, sources, i, previous, f'epoch_{number}')
            for b, value in enumerate(row['cells']):
                original = original_row['cells'][b]
                if value['kind'] != original['kind'] or value['original_cell_sha256'] != g.json_sha256(original):
                    raise ValueError('repair original cell changed')
                if original['kind'] == 'analytical':
                    if value['repairs'] != [] or value['policy'] != original['policy']:
                        raise ValueError('repair changed an analytical certificate')
                else:
                    if len(value['repairs']) != number+1 or (prior_row is not None and value['repairs'][:-1] != prior_row['cells'][b]['repairs']):
                        raise ValueError('repair epoch rewrote or omitted prior rounds')
                    view = g.epoch_view('C', CHUNK, i, b, previous_policies, previous)
                    if value['repairs'][-1]['frozen_epoch'] != view:
                        raise ValueError('repair round uses an unauthenticated neighbor grid')
                    ev = opt.StrictStageEvaluation(context, settings, source, b/100, 'C', fixed[i, b])
                    current, *_ = _repair_history(ev, source, source_row['cells'][b], original, value['repairs'], old_limits, limits)
                    if value['policy'] != value['repairs'][-1]['policy'] or not np.array_equal(opt.policy_vector(value['policy']), current):
                        raise ValueError('repair final policy differs from winner chain')
        policies = _policies(epoch)
        if opt.array_sha256(policies[:, :, :8]) != opt.array_sha256(fixed):
            raise ValueError('repair altered frozen B')
        previous, previous_policies = epoch_record, policies
    warnings, maximum, direct, analytical = Counter(), 0., 0., 0
    b_validation = g.read_record(adoption['B_validation'])
    b_epoch = g.read_record(b_validation['final_epoch'])
    if len(receipt['final_rows']) != g.SIDE:
        raise ValueError('repair compact coverage mismatch')
    for i, audit_record in enumerate(validation['audit_rows']):
        row, history, original_row = g.read_record(audit_record), g.read_record(epoch['rows'][i]), g.read_record(old_epoch['rows'][i])
        source = sources.rows[(CHUNK, i)]
        source_row = src.load_row(sources, source)
        _verify_row(row, binding, adoption_record, adoption, old_epoch['rows'][i], source, sources, i, previous, 'audit')
        for b, value in enumerate(row['cells']):
            result, original, repaired = value['result'], original_row['cells'][b], history['cells'][b]
            if value['kind'] != original['kind']:
                raise ValueError('repair audit kind mismatch')
            g.passed(result, audit=True)
            g._result_identity(result, source, b, 'C', fixed[i, b])
            view = g.epoch_view('C', CHUNK, i, b, policies, previous)
            if value['kind'] == 'analytical':
                g._audit_history_binding(result, original, view)
            elif result['original_cell_sha256'] != g.json_sha256(original) or result['repair_sha256'] != [g.json_sha256(x) for x in repaired['repairs']] or result['final_epoch'] != view or result['final_epoch_sha256'] != g.json_sha256(view) or result['search_limits'] != asdict(limits) or result['fresh_evaluator'] is not True or result['final_strict_scaled_score'] != repaired['repairs'][-1]['final_strict_scaled_score']:
                raise ValueError('fresh repair audit does not bind exact history and grid')
            else:
                ev = opt.StrictStageEvaluation(context, settings, source, b/100, 'C', fixed[i, b])
                _verify_saved_audit(ev, source, source_row['cells'][b], original, repaired['repairs'], view, old_limits, limits, result)
            warnings.update(set(result['warnings']))
            maximum, direct = max(maximum, result['scaled_gap']), max(direct, result['direct_reuse_scaled_gap'])
            analytical += value['kind'] == 'analytical'
        compact = g.read_record(receipt['final_rows'][i])
        b_row, b_audit = g.read_record(b_epoch['rows'][i]), g.read_record(b_validation['audit_rows'][i])
        if compact['binding'] != binding or compact['adoption'] != adoption_record or compact['source'] != source or len(compact['cells']) != g.SIDE or compact['B_row'] != b_epoch['rows'][i] or compact['C_row'] != epoch['rows'][i] or compact['B_audit_row'] != b_validation['audit_rows'][i] or compact['C_audit_row'] != audit_record:
            raise ValueError('repair compact row provenance mismatch')
        for b, value in enumerate(compact['cells']):
            if value['budget_index'] != b or value['vaccine_budget'] != b/100 or value['vaccine_only'] != b_row['cells'][b]['policy'] or value['sequential'] != history['cells'][b]['policy'] or value['B_kind'] != b_row['cells'][b]['kind'] or value['C_kind'] != history['cells'][b]['kind'] or value['B_audit'] != g._compact_audit(b_audit['cells'][b]) or value['C_audit'] != g._compact_audit(row['cells'][b]):
                raise ValueError('repair compact result differs from audited history')
    if dict(warnings) != validation['warning_counts'] or maximum != validation['max_scaled_gap'] or direct != validation['max_direct_reuse_scaled_gap'] or analytical != validation['analytical_cell_count'] or g.SIDE ** 2-analytical != validation['numerical_cell_count']:
        raise ValueError('repair audit summary mismatch')
    return {'record': chunk_record, 'receipt': receipt, 'status': 'valid_with_warnings', 'row_count': g.SIDE, 'cell_count': g.SIDE ** 2, 'numerical_replay_performed': False}


def _verify_row(row, binding, adoption_record, adoption, original_record, source, sources, initial, previous, operation):
    if row['binding'] != binding or row['stage'] != 'C' or row['operation'] != operation or row['adoption'] != adoption_record or row['original_row'] != original_record or row['initial_index'] != initial or row['previous_epoch'] != previous or row['B_freeze'] != adoption['B_freeze'] or row['source_row_sha256'] != sources.row_digests[source['row_id']] or len(row['cells']) != g.SIDE or [x['budget_index'] for x in row['cells']] != list(range(g.SIDE)):
        raise ValueError('repair row identity or coverage mismatch')
