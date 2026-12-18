"""One bounded wake for the mixed33-original/prior24/new0-and12 Sequential result."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import time

from . import repair_pair_transport as transport

VERSION = 'v2_restart_repair0_12_r1'
OUTPUT = f'outputs/sequential_vaccination_transition/{VERSION}'
LOG = f'logs/sequential_vaccination_transition/{VERSION}'
MANIFEST = f'config/experiments/sequential_vaccination_transition_{VERSION}.manifest.json'
BASE_RECEIPT = 'logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json'
BASE_RECEIPT_SHA = '1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9'
BASE_MANIFEST_SHA = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'
TOP = ('input_manifest.json', 'preflight.json', 'chunks/chunk_00/adoption.json', 'chunks/chunk_12/adoption.json', 'cells_validation.json', 'aggregate.json', 'validation.json', 'summary.csv.gz')
EXPECTED_FILES = 3889
PLOT_RECEIPT = f'analysis_pipeline/logs/sequential_vaccination_transition/{VERSION}/plot_receipt.json'


def checked_record(item):
    if transport.file_record(item['path']) != item:
        raise ValueError('selected artifact hash or length changed: ' + item['path'])
    if item['path'].endswith(('.json', '.json.gz')):
        payload = transport.local(item['path']).read_bytes()
        return json.loads(gzip.decompress(payload) if item['path'].endswith('.gz') else payload)
    return None


def validate_submission(submission):
    jobs = submission['jobs']
    if submission.get('status')!='released' or submission.get('version')!=VERSION or [j['stage'] for j in jobs]!=list(transport.JOB_STAGES):
        raise ValueError('complete released six-job pair chain required')
    ids=[j['id'] for j in jobs]
    old_ids={str(i) for i in (*range(38504770,38504775),*range(38517402,38517407),*range(38540141,38540146))}
    if len(set(ids))!=6 or any(not re.fullmatch(r'[0-9]+',v) or v in old_ids for v in ids):
        raise ValueError('six distinct new serial IDs required')
    if not re.fullmatch(r'[0-9a-f]{64}',submission.get('manifest_sha256','')):
        raise ValueError('pair manifest identity missing')
    for i,job in enumerate(jobs):
        chunk=(0 if i==1 else 12) if i in (1,2) else None
        if job.get('chunk')!=chunk or job['dependency_ids']!=transport.expected_dependencies(ids,i):
            raise ValueError('parallel pair chunk/dependency graph differs')
    return ids

def accounting_status(submission, raw):
    ids=validate_submission(submission)
    required=transport.required_job_ids(ids)
    historical={'38504771',*(f'38504771_{i}' for i in (0,12,24)),*(str(i) for i in range(38504772,38504775)),*(str(i) for i in range(38540143,38540146))}
    fields=transport.FIELDS.split(',')
    rows={}
    for line in raw.splitlines():
        values=line.split('|')
        if len(values)==len(fields)+1 and values[-1]=='': values.pop()
        if len(values)!=len(fields): raise ValueError('accounting schema differs')
        identifier=values[0]
        if '.' in identifier: continue
        if identifier not in required|historical or identifier in rows: raise ValueError('unexpected/duplicate allocation')
        rows[identifier]=dict(zip(fields,values))
    failed={k:r for k,r in rows.items() if k in required and r['State'] not in transport.ACTIVE and (r['State'],r['ExitCode'])!=('COMPLETED','0:0')}
    predecessors={f'38504771_{i}':rows.get(f'38504771_{i}') for i in (0,12,24)}
    if any(r is not None and (r['State'],r['ExitCode'])!=('FAILED','1:0') for r in predecessors.values()):
        raise ValueError('historical original failures changed')
    missing=sorted(required-rows.keys())
    status='terminal_failure' if failed else 'waiting' if any(rows[k]['State'] in transport.ACTIVE for k in required&rows.keys()) else 'accounting_incomplete' if missing or any(r is None for r in predecessors.values()) else 'completed'
    stages={'38504770':'original_preflight',**{f'38504771_{i}':'failed_original_compute' if i in (0,12,24) else 'original_compute' for i in range(36)},
            '38540141':'prior_repair24_preflight','38540142':'prior_repair24_compute',
            **{str(i):'unused_original_poststage' for i in range(38504772,38504775)},**{str(i):'unused_prior_repair24_poststage' for i in range(38540143,38540146)},
            **{j['id']:'pair_'+j['stage'] for j in submission['jobs']}}
    return {'status':status,'required_task_count':42,'missing':missing,'failed':failed,'allocations':rows,'task_stages':stages,
            'historical_failed_originals':predecessors,'old_post_stages_reused':False,
            'cost_note':'Count every physical allocation once, including failed originals0/12/24. Exclude array parents and steps.'}

def log_files(submission):
    validate_submission(submission)
    names=[transport.LOG+'/submission_claim.json',transport.PRIOR_LOG+'/submission_claim.json',LOG+'/submission_claim.json']
    for suffix in ('out','err'):
        names.append(transport.LOG+'/slurm/preflight_38504770.'+suffix)
        names.extend(transport.LOG+f'/slurm/compute_38504771_{i}.'+suffix for i in range(36))
        names.extend(transport.PRIOR_LOG+f'/slurm/{stage}_{job}.'+suffix for stage,job in (('preflight','38540141'),('compute','38540142')))
        names.extend(LOG+f"/slurm/{j['stage']}_{j['id']}."+suffix for j in submission['jobs'])
    return names

def top_files():
    return [OUTPUT+'/'+name for name in TOP]+[transport.OUTPUT+'/'+name for name in ('input_manifest.json','preflight.json','chunks/chunk_00/failed.json','chunks/chunk_12/failed.json','chunks/chunk_24/failed.json')]+[transport.PRIOR_OUTPUT+'/'+name for name in ('input_manifest.json','preflight.json','chunks/chunk_24/adoption.json')]

def expected_files(submission):
    validate_submission(submission)
    names=top_files()
    for i in range(36):
        version,_=transport.chunk_source(i,submission['manifest_sha256'])
        old=transport.OUTPUT+f'/chunks/chunk_{i:02d}/'
        current=f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{i:02d}/'
        names += [current+'chunk.json',old+'frozen_B.json.gz',old+'B/validation.json',current+'C/validation.json']
        names += [current+f'rows/row_{row:03d}.json.gz' for row in range(101)]
    names += log_files(submission)
    if len(names)!=EXPECTED_FILES or len(set(names))!=EXPECTED_FILES: raise ValueError('exact finite transfer inventory differs')
    return names

def selected_files(submission, cells, read=transport.read_json):
    """Exact finite ledger; stage histories are intentionally not traversed."""
    names = top_files()
    entries = cells['chunks']
    if len(entries) != 36 or cells.get('base_manifest_sha256') != BASE_MANIFEST_SHA:
        raise ValueError('full mixed ledger required')
    for i, entry in enumerate(entries):
        version, digest = transport.chunk_source(i,submission['manifest_sha256'])
        prefix = f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{i:02d}/'
        if (entry['chunk_index'], entry['source_version'], entry['source_manifest_sha256'], entry['record']['path']) != (i, version, digest, prefix + 'chunk.json'):
            raise ValueError('mixed ledger mapping differs')
        chunk = read(entry['record']['path'])
        if chunk['binding']['chunk_index'] != i or chunk['binding']['manifest_sha256'] != digest or len(chunk['final_rows']) != 101:
            raise ValueError('selected chunk identity or coverage differs')
        base_prefix = transport.OUTPUT + f'/chunks/chunk_{i:02d}/'
        expected = {'B_freeze': base_prefix + 'frozen_B.json.gz', 'B_validation': base_prefix + 'B/validation.json', 'C_validation': prefix + 'C/validation.json'}
        for key, path in expected.items():
            if chunk[key]['path'] != path:
                raise ValueError('mixed stage provenance path differs')
        if [r['path'] for r in chunk['final_rows']] != [prefix + f'rows/row_{r:03d}.json.gz' for r in range(101)]:
            raise ValueError('selected final-row paths differ')
        names += [entry['record']['path'], *(chunk[k]['path'] for k in expected), *(r['path'] for r in chunk['final_rows'])]
    names += log_files(submission)
    if len(names) != EXPECTED_FILES or len(names) != len(set(names)) or names != expected_files(submission):
        raise ValueError('mixed final subset cardinality differs')
    return names


def verify_subset(submission, remote_validation):
    from . import repair_pair_run as run
    config = run.load_config()
    manifest, _ = run.verify_manifest(config, submission['manifest_sha256'])
    validation = transport.read_json(OUTPUT + '/validation.json')
    if validation != remote_validation or validation.get('source_mapping') != run.scientific_contract(config)['mixed_sources']:
        raise ValueError('remote/local mixed acceptance differs')
    for name in ('preflight', 'cells_validation', 'aggregate', 'validation'):
        gate = transport.read_json(f'{OUTPUT}/{name}.json')
        if gate.get('status') not in ('valid', 'valid_with_warnings') or gate.get('error_count') != 0 or gate.get('errors') != [] or gate.get('manifest_sha256') != submission['manifest_sha256']:
            raise ValueError('copied mixed hard gate failed')
        if name != 'preflight' and (gate.get('row_count'), gate.get('cell_count')) != (3636, 367236):
            raise ValueError('mixed accepted grid incomplete')
    preflight = transport.read_json(OUTPUT + '/preflight.json')
    if set(preflight['adoptions']) != {'0','12'}: raise ValueError('pair adoption coverage differs')
    for i in transport.REPAIRED:
        item=preflight['adoptions'][str(i)]
        if item['path']!=OUTPUT+f'/chunks/chunk_{i:02d}/adoption.json': raise ValueError('foreign adoption owner')
        checked_record(item)
    prior_preflight=transport.read_json(transport.PRIOR_OUTPUT+'/preflight.json')
    if prior_preflight['manifest_sha256']!=transport.PRIOR_MANIFEST_SHA or prior_preflight['error_count']!=0 or prior_preflight['errors']!=[]: raise ValueError('prior preflight differs')
    if prior_preflight['adoption']['path']!=transport.PRIOR_OUTPUT+'/chunks/chunk_24/adoption.json': raise ValueError('foreign prior adoption')
    checked_record(prior_preflight['adoption'])
    if transport.read_json(transport.PRIOR_OUTPUT+'/input_manifest.json')!=transport.read_json(transport.PRIOR_MANIFEST): raise ValueError('prior input manifest differs')
    aggregate = checked_record(validation['aggregate'])
    cells = checked_record(aggregate['cells_validation'])
    checked_record(validation['summary'])
    if aggregate['summary'] != validation['summary'] or transport.read_json(OUTPUT + '/input_manifest.json') != manifest:
        raise ValueError('summary or manifest identity differs')
    selected_files(submission, cells)
    for i, entry in enumerate(cells['chunks']):
        chunk = checked_record(entry['record'])
        for item in [chunk['B_freeze'], chunk['B_validation'], chunk['C_validation'], *chunk['final_rows']]:
            checked_record(item)
    for item in [*config['base_failure_records'].values(),run.prior_config()['base_failure_record']]:
        if transport.file_record(item['path']) != item: raise ValueError('original failed record changed')
    return cells


def archive(submission, owner):
    """Remote-only, exact allowlist archive under the new synchronization owner."""
    import pwd
    import resource
    import signal
    import tarfile
    if str(transport.ROOT) != transport.REMOTE or pwd.getpwuid(os.getuid()).pw_name != 't6s009077' or not re.fullmatch(r'\d{8}T\d{6}_\d+', owner):
        raise ValueError('remote archive identity differs')
    def checked(path):
        path = Path(path)
        actual = Path(subprocess.run(['realpath', '-m', str(path)], check=True, capture_output=True, text=True, timeout=10).stdout.strip())
        if actual != path or not actual.is_relative_to(transport.ROOT):
            raise ValueError('remote archive path escapes root or follows link')
        return path
    def expired(*args):
        raise TimeoutError('finite mixed archive deadline exceeded')
    signal.signal(signal.SIGALRM, expired)
    signal.alarm(7200)
    for kind, value in ((resource.RLIMIT_CPU, 3600), (resource.RLIMIT_AS, 4*1024**3), (resource.RLIMIT_FSIZE, transport.MAX_ARCHIVE_BYTES)):
        soft, hard = resource.getrlimit(kind)
        limit = min([value] + [x for x in (soft, hard) if x != resource.RLIM_INFINITY])
        resource.setrlimit(kind, (limit, limit))
    checked(transport.ROOT)
    os.chdir(transport.ROOT)
    directory = checked(transport.ROOT / LOG / 'sync' / owner)
    if directory.exists():
        raise FileExistsError('do not retry an archive owner')
    missing, parent = [], directory
    while not parent.exists():
        missing.append(parent)
        parent = parent.parent
    for path in reversed(missing):
        checked(path).mkdir(exist_ok=False)
    runtime = checked(directory / 'runtime')
    runtime.mkdir()
    for name in ('TMP', 'TEMP', 'TMPDIR', 'XDG_CACHE_HOME', 'XDG_CONFIG_HOME', 'XDG_DATA_HOME', 'MPLCONFIGDIR', 'NUMBA_CACHE_DIR'):
        cache = checked(runtime / name.lower())
        cache.mkdir()
        os.environ[name] = str(cache)
    os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
    os.environ['PYTHONNOUSERSITE'] = '1'
    # Runtime directories are established before importing manifest/model helpers.
    remote_validation = transport.read_json(OUTPUT + '/validation.json')
    cells = verify_subset(submission, remote_validation)
    names = selected_files(submission, cells)
    records = []
    for name in names:
        path = checked(transport.ROOT / name)
        if not path.is_file() or path.is_symlink():
            raise ValueError('nonregular archive member')
        records.append(transport.file_record(path))
    size = sum(item['bytes'] for item in records)
    if size > transport.MAX_ARCHIVE_INPUT_BYTES:
        raise ValueError('mixed archive exceeds 32 GiB input allowance')
    destination, temporary = checked(directory / 'accepted_subset.tar'), checked(directory / 'accepted_subset.tar.part')
    if destination.exists():
        raise FileExistsError('do not retry an archive owner')
    with temporary.open('xb') as stream:
        with tarfile.open(fileobj=stream, mode='w|', format=tarfile.PAX_FORMAT) as bundle:
            for item in records:
                path = checked(transport.ROOT / item['path'])
                if transport.file_record(path) != item:
                    raise ValueError('archive source changed')
                info = bundle.gettarinfo(str(path), arcname=item['path'])
                if not info.isfile() or info.size != item['bytes']:
                    raise ValueError('archive source type/size changed')
                with path.open('rb') as source:
                    bundle.addfile(info, source)
        stream.flush()
        os.fsync(stream.fileno())
    if temporary.stat().st_size > transport.MAX_ARCHIVE_BYTES:
        raise ValueError('archive exceeds finite file limit')
    checked(temporary)
    checked(destination)
    os.link(temporary, destination)
    checked(temporary).unlink()
    return {'path': destination.relative_to(transport.ROOT).as_posix(), 'bytes': destination.stat().st_size,
            'member_count': len(names), 'uncompressed_bytes': size, 'files': records, 'validation': remote_validation}


def costs(accounting):
    def seconds(value):
        if not value:
            return None
        short = re.fullmatch(r'(\d+):(\d+(?:\.\d+)?)', value)
        if short:
            return int(short[1])*60 + float(short[2])
        match = re.fullmatch(r'(?:(\d+)-)?(\d+):(\d+):(\d+(?:\.\d+)?)', value)
        if not match:
            return None
        return int(match[1] or 0)*86400 + int(match[2])*3600 + int(match[3])*60 + float(match[4])
    results = []
    for identifier, row in accounting['allocations'].items():
        if identifier == '38504771' or row['State'] in transport.ACTIVE:
            continue
        elapsed = int(row['ElapsedRaw']) if row['ElapsedRaw'].isdigit() else None
        nodes = int(row['NNodes']) if row['NNodes'].isdigit() else None
        cpu = int(row['CPUTimeRAW']) if row['CPUTimeRAW'].isdigit() else None
        used = seconds(row['TotalCPU'])
        try:
            queued = (datetime.fromisoformat(row['Start'])-datetime.fromisoformat(row['Submit'])).total_seconds()
        except ValueError:
            queued = None
        results.append({'job_id': identifier, 'physical_job_id': row['JobIDRaw'], 'stage': accounting['task_stages'].get(identifier), 'state': row['State'], 'exit_code': row['ExitCode'],
                        'queue_seconds': queued, 'elapsed_seconds': elapsed, 'allocated_cpu_hours': None if cpu is None else cpu/3600,
                        'used_cpu_hours': None if used is None else used/3600,
                        'node_hours': None if elapsed is None or nodes is None else elapsed*nodes/3600})
    physical = [r['physical_job_id'] for r in results if r['physical_job_id']]
    if len(set(physical)) != len(physical):
        raise ValueError('duplicate physical allocation in cost accounting')
    totals = {key: sum(r[key] for r in results) if all(r[key] is not None for r in results) else None for key in ('allocated_cpu_hours', 'used_cpu_hours', 'node_hours')}
    return {'allocations': results, 'totals': totals, 'scope': 'Each completed/failed physical allocation once, including failed original0/12/24; array parent, steps and unstarted pending post-stages excluded. Unknown values remain null.'}


def finish_local(submission, evidence, run, stderr_explanation):
    archive_record = evidence['archive']
    cells = verify_subset(submission, archive_record['validation'])
    names = selected_files(submission, cells)
    if [item['path'] for item in archive_record['files']] != names:
        raise ValueError('copied inventory changed')
    for item in archive_record['files']:
        checked_record(item)
    nonempty = [item for item in archive_record['files'] if item['path'].endswith('.err') and item['bytes']]
    if nonempty and not stderr_explanation.strip():
        evidence.update(status='needs_stderr_review', nonempty_stderr=nonempty)
        return
    evidence['stderr_explanation'] = stderr_explanation
    python = str(transport.local('.conda-env/python.exe'))
    run([python, '-B', '-m', 'experiments.sequential_vaccination_transition.repair_pair_run', '--stage', 'validate-aggregate', '--check-only', '--manifest-sha256', submission['manifest_sha256']], 7200)
    plot = [python, '-B', '-m', 'analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_repair_pair']
    run([*plot, '--check-only'], 1800)
    if transport.local(PLOT_RECEIPT).exists():
        prior = transport.read_json(PLOT_RECEIPT)
        if prior.get('status') != 'complete' or prior['manifest_sha256'] != submission['manifest_sha256'] or prior['figure_count'] != 36 or len(prior['artifacts']) != 36 or len({x['path'] for x in prior['artifacts']}) != 36:
            raise ValueError('existing mixed figure receipt differs')
        for item in [prior['validation'], prior['summary'], *({k: r[k] for k in ('path', 'bytes', 'sha256')} for r in prior['artifacts'])]:
            checked_record(item)
    else:
        run(plot, 7200)
    evidence.update(status='complete', plot_receipt=transport.file_record(PLOT_RECEIPT), costs=costs(evidence['accounting']))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt')
    parser.add_argument('--resume-local', help='Closed needs_stderr_review receipt; no remote operation is repeated')
    parser.add_argument('--stderr-explanation', default='')
    parser.add_argument('--remote-archive')
    parser.add_argument('--jobs-json')
    args = parser.parse_args()
    if args.remote_archive:
        print(json.dumps(archive(json.loads(args.jobs_json), args.remote_archive), separators=(',', ':')))
        return
    if not args.receipt:
        parser.error('--receipt required')
    submission = transport.read_json(args.receipt)
    ids = validate_submission(submission)
    from . import repair_pair_run as run_identity
    run_identity.verify_manifest(run_identity.load_config(), submission['manifest_sha256'])
    if transport.file_record(BASE_RECEIPT)['sha256'] != BASE_RECEIPT_SHA or transport.file_record(MANIFEST)['sha256'] != submission['manifest_sha256']:
        raise ValueError('frozen original or repair identity differs')
    owner = transport.local(LOG + '/sync/' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S') + f'_{os.getpid()}')
    owner.mkdir(parents=True, exist_ok=False)
    env = {**os.environ, 'PYTHONDONTWRITEBYTECODE': '1', 'PYTHONNOUSERSITE': '1'}
    for name in ('TMP', 'TEMP', 'TMPDIR', 'MPLCONFIGDIR', 'XDG_CACHE_HOME', 'XDG_CONFIG_HOME', 'XDG_DATA_HOME'):
        path = transport.local(owner / name.lower())
        path.mkdir()
        env[name] = str(path)
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[name] = '1'
    evidence = {'started_at_utc': datetime.now(timezone.utc).isoformat(), 'submission': transport.file_record(args.receipt), 'commands': [], 'status': 'inspecting',
                'copy_scope': 'Accepted final-result subset with mixed provenance. Detailed search and independent audit histories remain on server.'}
    def run(arguments, timeout=90):
        entry = {'argv': arguments, 'returncode': None}
        evidence['commands'].append(entry)
        start = time.monotonic()
        try:
            value = subprocess.run(arguments, cwd=transport.ROOT, env=env, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=timeout)
            entry.update(returncode=value.returncode, stdout=value.stdout, stderr=value.stderr)
            if value.returncode:
                raise RuntimeError('command failed; no automatic retry; authentication changes require user action')
            return value.stdout
        except subprocess.TimeoutExpired as error:
            entry.update(outcome='timeout_no_automatic_retry', stdout=str(error.stdout or ''), stderr=str(error.stderr or ''))
            raise
        finally:
            entry['elapsed_seconds'] = time.monotonic()-start
    def papp(arguments, timeout=90):
        return run(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', *arguments], timeout)
    try:
        if args.resume_local:
            previous = transport.read_json(args.resume_local)
            if previous.get('status') != 'needs_stderr_review' or previous['submission'] != evidence['submission'] or previous['accounting']['status'] != 'completed':
                raise ValueError('only a completed downloaded subset can resume locally')
            evidence.update(resumed_from=transport.file_record(args.resume_local), archive=previous['archive'], accounting=previous['accounting'], extraction=previous['extraction'])
            finish_local(submission, evidence, run, args.stderr_explanation)
            return
        raw = papp(['ssh', transport.TARGET, '--', 'sacct', '-n', '-P', '-j', ','.join(['38504770', '38504771', '38504772', '38504773', '38504774', *(str(i) for i in range(38540141,38540146)), *ids]), '-o', transport.FIELDS])
        accounting = accounting_status(submission, raw)
        evidence.update(accounting_raw=raw, accounting=accounting, status=accounting['status'])
        if accounting['status'] != 'completed':
            return
        minimal = {key: submission[key] for key in ('version', 'status', 'manifest_sha256', 'jobs')}
        command = ['timeout', '--signal=TERM', '--kill-after=30s', '7200s', transport.REMOTE + '/.conda-env/bin/python', '-B', '-m', 'experiments.sequential_vaccination_transition.repair_pair_sync', '--remote-archive', owner.name, '--jobs-json', json.dumps(minimal, separators=(',', ':'))]
        remote_command = 'cd ' + shlex.quote(transport.REMOTE) + ' && ' + shlex.join(command)
        archive_record = json.loads(papp(['ssh', transport.TARGET, '--', remote_command], 7300))
        expected = LOG + '/sync/' + owner.name + '/accepted_subset.tar'
        names = [item['path'] for item in archive_record['files']]
        if archive_record['path'] != expected or archive_record['member_count'] != EXPECTED_FILES or names != expected_files(submission) or not 0 < archive_record['bytes'] <= transport.MAX_ARCHIVE_BYTES or sum(item['bytes'] for item in archive_record['files']) != archive_record['uncompressed_bytes'] or not 0 <= archive_record['uncompressed_bytes'] <= transport.MAX_ARCHIVE_INPUT_BYTES:
            raise ValueError('archive receipt exceeds or differs from finite transfer scope')
        # Validate every path before transport/extraction, then check exact ledger after extraction.
        for name in names:
            path = transport.local(name)
            if not any(path.is_relative_to(transport.ROOT / prefix) for prefix in (OUTPUT, LOG, transport.OUTPUT, transport.LOG, transport.PRIOR_OUTPUT, transport.PRIOR_LOG)):
                raise ValueError('archive path outside mixed result/log owners')
        evidence['archive'] = archive_record
        destination = transport.local(owner / 'accepted_subset.tar')
        transfer = ['rsync', '-z', transport.TARGET + ':' + transport.REMOTE + '/' + expected, transport.wsl_path(destination)]
        papp([transfer[0], '--dry-run', *transfer[1:]], 600)
        if destination.exists():
            raise FileExistsError('download target already exists')
        papp(transfer, 7200)
        evidence['downloaded_archive'] = transport.file_record(destination)
        if evidence['downloaded_archive']['bytes'] != archive_record['bytes']:
            raise ValueError('archive byte count differs')
        evidence['extraction'] = transport.extract_selected(destination, names)
        finish_local(submission, evidence, run, args.stderr_explanation)
    except Exception as error:
        evidence.update(status='stopped', error=str(error))
        raise
    finally:
        evidence['finished_at_utc'] = datetime.now(timezone.utc).isoformat()
        with transport.local(owner / 'receipt.json').open('x', encoding='utf-8') as stream:
            json.dump(evidence, stream, indent=2, allow_nan=False)
            stream.write('\n')
        print(json.dumps({'status': evidence['status'], 'receipt': str(owner / 'receipt.json')}))


if __name__ == '__main__':
    main()
