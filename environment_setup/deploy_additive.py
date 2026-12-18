"""Deploy explicitly scoped additions while preserving frozen running sources."""
from __future__ import annotations

import argparse
import base64
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import subprocess
import sys
import tarfile
import time
import zlib

ROOT = Path(__file__).resolve().parents[1]
REMOTE = '/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
TARGET = 't6s009077@bscc-t6'
MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart.manifest.json'
MANIFEST_SHA = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'
SUBMISSION = 'logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json'
SUBMISSION_SHA = '1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9'
OWNER = 'logs/joint_vaccination_transition/v4_targeted/deployment'
JOINT_MANIFEST = 'config/experiments/joint_vaccination_transition_v4_targeted.manifest.json'
JOINT_MANIFEST_SHA = 'eeca3cf8e57aee13b231d92159d9c1406bcb5c1134d1b91bc0a50577876217bb'
JOINT_RELEASE = 'logs/joint_vaccination_transition/v4_targeted/submissions/release_existing_38517402.json'
JOINT_RELEASE_SHA = 'e967f046a5b7a3dd4b0bc5e5ae64626c3c47275f5339e1efc0cc3c5c7a5123d7'
REPAIR_SCOPE = 'sequential_repair24_r1'
REPAIR_OWNER = 'logs/sequential_vaccination_transition/v2_restart_repair24_r1/deployment'
REPAIR_FILES = frozenset({
    'experiments/sequential_vaccination_transition/repair24.py',
    'experiments/sequential_vaccination_transition/repair24_run.py',
    'experiments/sequential_vaccination_transition/repair24_sync.py',
    'experiments/sequential_vaccination_transition/repair24_transport.py',
    'experiments/sequential_vaccination_transition/slurm/submit_repair24.py',
    'experiments/sequential_vaccination_transition/slurm/run_repair24.sbatch',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair24_r1.json',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair24_r1.manifest.json',
    'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_repair24.py',
    'analysis_pipeline/script_tmp/sequential_repair24_plot_support.py',
    'docs/SequentialRepair24.md',
    SUBMISSION,
    JOINT_RELEASE,
})
PAIR_SCOPE = 'sequential_repair0_12_r1'
PAIR_OWNER = 'logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/deployment'
REPAIR_MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart_repair24_r1.manifest.json'
REPAIR_MANIFEST_SHA = '58d3343934fb5f6dbda279bbae6979e0290f5c96f0588647935f752ea19a4c59'
REPAIR_SUBMISSION = 'logs/sequential_vaccination_transition/v2_restart_repair24_r1/submissions/submission_20261103T132257Z_118254.json'
REPAIR_SUBMISSION_SHA = 'b99e8dbfd7919349a4d8a6daef2b8188681a708b702daadb366fa4a15defa051'
PAIR_FILES = frozenset({
    'experiments/sequential_vaccination_transition/repair_pair.py',
    'experiments/sequential_vaccination_transition/repair_pair_run.py',
    'experiments/sequential_vaccination_transition/repair_pair_sync.py',
    'experiments/sequential_vaccination_transition/repair_pair_transport.py',
    'experiments/sequential_vaccination_transition/slurm/submit_repair_pair.py',
    'experiments/sequential_vaccination_transition/slurm/run_repair_pair.sbatch',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.json',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.manifest.json',
    'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_repair_pair.py',
    'docs/SequentialRepairPair.md',
})
SPOT_SCOPE = 'sequential_repair16_spots_r1'
SPOT_OWNER = 'logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/deployment'
PAIR_MANIFEST = 'config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.manifest.json'
PAIR_MANIFEST_SHA = 'a0d3657a705423b3ce88a015789be36f4ca2310410350ec3694b6464e72b40c0'
PAIR_SUBMISSION = 'logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json'
PAIR_SUBMISSION_SHA = '8a45222726da60a062e335921c44056d0935934736ee32b166b5d6cc895df6d6'
SPOT_FILES = frozenset({
    'experiments/sequential_vaccination_transition/repair16_spots.py',
    'experiments/sequential_vaccination_transition/repair16_spots_run.py',
    'experiments/sequential_vaccination_transition/slurm/submit_repair16_spots.py',
    'experiments/sequential_vaccination_transition/slurm/run_repair16_spots.sbatch',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.json',
    'config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.manifest.json',
    'docs/SequentialRepair16Spots.md',
})
PENALTY_SCOPE = 'screening_penalty_v6_tolerances_v1'
PENALTY_OWNER = 'logs/screening_boundary_grid/v6_penalty_tolerances_v1/deployment'
PENALTY_MANIFEST = 'config/experiments/screening_penalty_v6_tolerances_v1.manifest.json'
PENALTY_FILES = frozenset({
    PENALTY_MANIFEST,
    'experiments/screening_boundary_grid/penalty_tolerances.py',
    'experiments/screening_boundary_grid/penalty_tolerance_submit.py',
    'experiments/screening_boundary_grid/penalty_tolerance.sbatch',
})
CLOSURE_SCOPE = 'closure_buffer_c_refinement_v1'
CLOSURE_OWNER = 'logs/first_opt_dynamics/v2_buffer_c_refinement_v1/deployment'
CLOSURE_MANIFEST = 'config/experiments/closure_buffer_c_refinement_v1.manifest.json'
CLOSURE_FILES = frozenset({
    CLOSURE_MANIFEST,
    'experiments/closure_buffer_refinement/run.py',
    'experiments/closure_buffer_refinement/search.py',
    'experiments/closure_buffer_refinement/submit.py',
    'experiments/closure_buffer_refinement/run.sbatch',
})
EQUAL_CLOSURE_SCOPE = 'closure_equal_settings_v1'
EQUAL_CLOSURE_LOG = 'logs/first_opt_dynamics/v2_equal_settings'
EQUAL_CLOSURE_RUNTIME = EQUAL_CLOSURE_LOG + '/runtime/'
EQUAL_CLOSURE_CONFIG = 'config/experiments/first_opt_dynamics_v2_equal_settings.json'
EQUAL_CLOSURE_MANIFEST = EQUAL_CLOSURE_RUNTIME + 'execution_manifest.json'
PENALTY_CLOSURE_SCOPE = 'closure_penalty_contact_v1'
PENALTY_CLOSURE_LOG = 'logs/closure_penalty/contact_v1'
PENALTY_CLOSURE_RUNTIME = PENALTY_CLOSURE_LOG + '/runtime/'
PENALTY_CLOSURE_CONFIG = 'config/experiments/closure_penalty_contact_v1.json'
PENALTY_CLOSURE_MANIFEST = PENALTY_CLOSURE_RUNTIME + 'execution_manifest.json'
PENALTY_CLOSURE_BASE = 'config/experiments/second_wave_dynamics.json'
SEQUENTIAL_CLOSURE_SCOPE = 'sequential_closure_r0_2_v1'
SEQUENTIAL_CLOSURE_LOG = 'logs/sequential_closure_transition/r0_2_v1'
SEQUENTIAL_CLOSURE_RUNTIME = SEQUENTIAL_CLOSURE_LOG + '/runtime/'
SEQUENTIAL_CLOSURE_CONFIG = 'config/experiments/sequential_closure_transition_r0_2.json'
SEQUENTIAL_CLOSURE_MANIFEST = SEQUENTIAL_CLOSURE_RUNTIME + 'execution_manifest.json'
SEQUENTIAL_CLOSURE_INPUTS = ('summary.csv.gz', 'age_distributions.csv.gz', 'run_metadata.json',
                             'fixed_validation.json', 'continuation_validation.json', 'validation.json')
SEQUENTIAL_CLOSURE_SUPPORT = (
    'experiments/__init__.py', 'experiments/closure_equal_settings/workflow.py', 'experiments/screening_profiles.py',
    'experiments/screening_transition_examples/scheduled_dynamics.py', 'experiments/screening_transition_examples/run.py',
    'experiments/screening_penalty_case_study/trajectories.py', 'experiments/free_screening_dynamics/configuration.py',
    'experiments/free_screening_dynamics/model.py',
)
SUSCEPTIBLE_SCOPE = 'free_screening_susceptible_ensemble_v1'
SUSCEPTIBLE_LOG = 'logs/free_screening_susceptible_ensemble/v1'
SUSCEPTIBLE_MANIFEST = SUSCEPTIBLE_LOG + '/execution_manifest_runtime.json'
SUSCEPTIBLE_RUNTIME = SUSCEPTIBLE_LOG + '/runtime'
SUSCEPTIBLE_CONFIG = 'config/experiments/free_screening_dynamics_v6.json'
SUSCEPTIBLE_PACKAGE = 'experiments/free_screening_susceptible_ensemble'
SUSCEPTIBLE_ENTRIES = frozenset({
    f'{SUSCEPTIBLE_PACKAGE}/{name}' for name in (
        '__init__.py', 'free_screening_susceptible_ensemble.py',
        'free_screening_susceptible_ensemble.sbatch', 'free_screening_susceptible_submit.py',
    )
})
SUSCEPTIBLE_SUPPORT = frozenset({
    'experiments/__init__.py', 'experiments/screening_profiles.py',
    'experiments/closure_equal_settings/workflow.py',
    'experiments/second_wave_dynamics/__init__.py', 'experiments/second_wave_dynamics/configuration.py',
})
CRITICAL_SCOPE = 'free_screening_susceptible_critical_review_v1'
CRITICAL_OWNER = 'free_screening_susceptible_ensemble/critical_review_v1'
CRITICAL_LOG = 'logs/' + CRITICAL_OWNER
CRITICAL_MANIFEST = CRITICAL_LOG + '/execution_manifest.json'
CRITICAL_ENTRIES = (
    'free_screening_susceptible_critical_review.py', 'free_screening_susceptible_critical_review.sbatch',
    'free_screening_susceptible_critical_search.py', 'free_screening_susceptible_critical_submit.py',
)
CRITICAL_EXTENSION_SCOPE = 'free_screening_susceptible_critical_review_v2'
CRITICAL_EXTENSION_OWNER = 'free_screening_susceptible_ensemble/critical_review_v2'
CRITICAL_EXTENSION_LOG = 'logs/' + CRITICAL_EXTENSION_OWNER
CRITICAL_EXTENSION_MANIFEST = CRITICAL_EXTENSION_LOG + '/execution_manifest.json'
CRITICAL_EXTENSION_ENTRIES = (
    'free_screening_susceptible_critical_extension.py', 'free_screening_susceptible_critical_extension.sbatch',
    'free_screening_susceptible_critical_extension_submit.py',
)
LOWER_BOUND_SCOPE = 'free_screening_susceptible_lower_bound_v1'
LOWER_BOUND_OWNER = 'free_screening_susceptible_ensemble/lower_bound_v1'
LOWER_BOUND_LOG = 'logs/' + LOWER_BOUND_OWNER
LOWER_BOUND_MANIFEST = LOWER_BOUND_LOG + '/execution_manifest.json'
LOWER_BOUND_ENTRIES = (
    'free_screening_susceptible_lower_bound.py', 'free_screening_susceptible_lower_bound.sbatch',
    'free_screening_susceptible_lower_bound_submit.py',
)
LOWER_BOUND_REVIEW_SCOPE = 'free_screening_susceptible_lower_bound_review_v1'
LOWER_BOUND_REVIEW_OWNER = 'free_screening_susceptible_ensemble/lower_bound_review_v1'
LOWER_BOUND_REVIEW_LOG = 'logs/' + LOWER_BOUND_REVIEW_OWNER
LOWER_BOUND_REVIEW_MANIFEST = LOWER_BOUND_REVIEW_LOG + '/execution_manifest.json'
LOWER_BOUND_REVIEW_ENTRIES = (
    'free_screening_susceptible_lower_bound_review.py', 'free_screening_susceptible_lower_bound_review.sbatch',
    'free_screening_susceptible_lower_bound_review_submit.py',
)
# The accepted pre-migration manifests bind their frozen bytes independently
# of the live package. New snapshots still have to match the live source.
SUSCEPTIBLE_ARCHIVED_MANIFEST_SHA256 = {
    SUSCEPTIBLE_MANIFEST: 'b058cd3bd6a2538cbdc906ff5548ab756e55c3ef24c11550c74f6cd9d635ba25',
    CRITICAL_MANIFEST: 'e32b02ce73cc6fa8d21bd2cfcf208ef1ddd20039a28fc7164d853f25f6b3d222',
    CRITICAL_EXTENSION_MANIFEST: '8791910e2fe3f719a5e6099fac742b08b9b1386041f832e59b9e6e8e46c65462',
    LOWER_BOUND_MANIFEST: 'bf21a99dd847dc179e7d73dd0dd9dfbad2fc434b505fb100b9147a7a0f6a9175',
    LOWER_BOUND_REVIEW_MANIFEST: '1b2bc6d5a03975ba370e5b03882e8792a06d3ea9a0a8923693a3a32ddbafd65d',
}
MAX_BYTES = 16 * 1024**2
MAX_CAPTURE = 1024**2


def local(value):
    path = Path(os.path.abspath(ROOT / value))
    if not path.is_relative_to(ROOT) or path.resolve() != path:
        raise ValueError('local path escapes repository or follows link')
    for parent in (path, *path.parents):
        if parent.is_symlink() or (parent.exists() and getattr(parent.stat(), 'st_file_attributes', 0) & 1024):
            raise ValueError('local reparse point is forbidden')
        if parent == ROOT:
            break
    if path.relative_to(ROOT).parts[0] in ('AnalysisData', 'AnalysisDataTmp', 'ExperimentalData', 'ExperimentalDataTmp', '.git', '.codex', '.agents'):
        raise ValueError('protected local owner')
    return path


def file_record(value):
    path = local(value)
    data = path.read_bytes()
    return {'path': path.relative_to(ROOT).as_posix(), 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}


def allowed_addition(value, scope=None):
    name = PurePosixPath(value)
    if name.is_absolute() or '..' in name.parts or str(name) != value or '\\' in value:
        return False
    if scope is not None:
        return ((scope == REPAIR_SCOPE and value in REPAIR_FILES) or (scope == PAIR_SCOPE and value in PAIR_FILES)
                or (scope == SPOT_SCOPE and value in SPOT_FILES))
    return bool(re.fullmatch(r'experiments/joint_vaccination_transition/(?:targeted(?:_[A-Za-z0-9_]+)?\.py|slurm/targeted(?:_[A-Za-z0-9_]+)?\.(?:py|sbatch))|config/experiments/joint_vaccination_transition_v4_targeted(?:\.[A-Za-z0-9_-]+)?\.json|analysis_pipeline/script_tmp/plot_joint_vaccination_transition_targeted\.py', value))


def prepare_sequential_closure(request):
    if set(request) != {'schema_version', 'scope', 'files', 'inputs'} or request['schema_version'] != 2:
        raise ValueError('unexpected sequential closure deployment request')
    root = ROOT
    code = [*(root / 'src').rglob('*.py'), *(root / 'experiments/first_opt_dynamics').glob('*.py'),
            *(root / 'experiments/second_wave_dynamics').glob('*.py')]
    code.extend(root / name for name in SEQUENTIAL_CLOSURE_SUPPORT)
    code.extend(root / 'experiments/sequential_closure_transition' / name for name in ('workflow.py', 'job.sbatch', 'science.py', 'trajectory.py'))
    files = [file_record(SEQUENTIAL_CLOSURE_CONFIG)]
    for source in sorted(code):
        relative = source.relative_to(root).as_posix()
        snapshot = file_record(SEQUENTIAL_CLOSURE_RUNTIME + relative)
        if snapshot['sha256'] != file_record(relative)['sha256']:
            raise ValueError(f'sequential closure snapshot differs: {relative}')
        files.append(snapshot)
    additions = [*files, file_record(SEQUENTIAL_CLOSURE_MANIFEST)]
    if request['files'] != additions or len(additions) > 200 or sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('unexpected sequential closure runtime inventory')
    base = 'config/experiments/first_opt_dynamics_v2.json'
    config = json.loads(local(base).read_text(encoding='utf-8'))
    names = [base, *config['inputs'].values(), *(f'outputs/first_opt_dynamics/v2/{name}' for name in SEQUENTIAL_CLOSURE_INPUTS)]
    inputs = sorted((file_record(name) for name in names), key=lambda item: item['path'])
    manifest = json.loads(local(SEQUENTIAL_CLOSURE_MANIFEST).read_text(encoding='utf-8'))
    if len(inputs) != 13 or request['inputs'] != inputs or manifest != {'version': 'r0_2_v1', 'files': files, 'inputs': inputs}:
        raise ValueError('sequential closure source or manifest identity differs')
    return {**request, 'protected': inputs, 'allowed_jobs': [], 'deployment_owner': SEQUENTIAL_CLOSURE_LOG + '/deployment'}


def prepare_susceptible_ensemble(request):
    if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
        raise ValueError('unexpected susceptible ensemble deployment request')
    additions = request['files']
    manifest = json.loads(local(SUSCEPTIBLE_MANIFEST).read_text(encoding='utf-8'))
    manifest_record = file_record(SUSCEPTIBLE_MANIFEST)

    def frozen_records(names):
        records = []
        for name in sorted(names):
            source = file_record(name)
            source['path'] = SUSCEPTIBLE_RUNTIME + '/' + name
            if file_record(source['path']) != source:
                raise ValueError(f'frozen susceptible ensemble copy differs: {name}')
            records.append(source)
        return records

    if manifest_record['sha256'] == SUSCEPTIBLE_ARCHIVED_MANIFEST_SHA256[SUSCEPTIBLE_MANIFEST]:
        files, inputs = manifest['files'], manifest['inputs']
        if any(file_record(item['path']) != item for item in (*files, *inputs)):
            raise ValueError('archived susceptible ensemble runtime or data differs from its manifest')
    else:
        config = json.loads(local(SUSCEPTIBLE_CONFIG).read_text(encoding='utf-8'))
        code = [*(ROOT / 'src').rglob('*.py'), *(ROOT / 'experiments/free_screening_dynamics').glob('*.py')]
        expected_files = {path.relative_to(ROOT).as_posix() for path in code}
        expected_files.update(SUSCEPTIBLE_ENTRIES | SUSCEPTIBLE_SUPPORT | {SUSCEPTIBLE_CONFIG})
        files = frozen_records(expected_files)
        inputs = frozen_records(config['inputs'].values())
    if manifest != {'version': 'v1', 'cases': 20, 'samples': 1000, 'files': files, 'inputs': inputs}:
        raise ValueError('susceptible ensemble manifest differs from the current v6 runtime and data')
    wanted = [*files, *inputs, manifest_record]
    if sorted(additions, key=lambda item: item['path']) != sorted(wanted, key=lambda item: item['path']):
        raise ValueError('susceptible ensemble deployment requires the exact isolated runtime')
    if sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('susceptible ensemble deployment exceeds the archive budget')
    return {**request, 'protected': [], 'allowed_jobs': [], 'deployment_owner': SUSCEPTIBLE_LOG + '/deployment'}


def check_susceptible_runtime_sources(files, manifest_path):
    if file_record(manifest_path)['sha256'] == SUSCEPTIBLE_ARCHIVED_MANIFEST_SHA256[manifest_path]:
        # The caller also checks these runtime records against that manifest.
        return
    for item in files:
        source = file_record(SUSCEPTIBLE_PACKAGE + '/' + Path(item['path']).name)
        if {**source, 'path': item['path']} != item:
            raise ValueError(f"susceptible runtime copy differs from current source: {item['path']}")


def prepare_critical_review(request):
    if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
        raise ValueError('unexpected critical review deployment request')
    original = json.loads(local(SUSCEPTIBLE_MANIFEST).read_text(encoding='utf-8'))
    baseline_output = 'outputs/free_screening_susceptible_ensemble/v1/'
    sources = [file_record(baseline_output + name) for name in
               ('samples.csv', 'manifest.json', 'cells_validation.json', 'results.csv.gz', 'validation.json')]
    pinned = sorted([*original['files'], *original['inputs'], *sources, file_record(SUSCEPTIBLE_MANIFEST)], key=lambda item: item['path'])
    if any(file_record(item['path']) != item for item in pinned):
        raise ValueError('the original ensemble runtime or outputs changed')
    gate = json.loads(local(baseline_output + 'validation.json').read_text(encoding='utf-8'))
    if (gate['status'], gate['error_count'], gate['rows']) != ('valid', 0, 20_000) or gate['files'] != {
        Path(item['path']).name: item for item in sources[:-1]
    }:
        raise ValueError('the original ensemble is not bound to a passing scientific gate')
    files = [file_record(CRITICAL_LOG + '/runtime/' + name) for name in sorted(CRITICAL_ENTRIES)]
    check_susceptible_runtime_sources(files, CRITICAL_MANIFEST)
    manifest = json.loads(local(CRITICAL_MANIFEST).read_text(encoding='utf-8'))
    if manifest != {'schema_version': 1, 'owner': CRITICAL_OWNER, 'target_count': 127,
                    'runtime_files': files, 'baseline_files': pinned}:
        raise ValueError('the critical review manifest differs from the exact runtime and accepted original files')
    additions = [*files, file_record(CRITICAL_MANIFEST)]
    if sorted(request['files'], key=lambda item: item['path']) != sorted(additions, key=lambda item: item['path']):
        raise ValueError('the critical review may deploy only its four runtime files and manifest')
    if sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('the critical review deployment exceeds the archive budget')
    return {**request, 'protected': pinned, 'allowed_jobs': [], 'deployment_owner': CRITICAL_LOG + '/deployment'}


def prepare_critical_extension(request):
    if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
        raise ValueError('unexpected critical extension deployment request')
    prior = json.loads(local(CRITICAL_MANIFEST).read_text(encoding='utf-8'))
    prior_manifest = file_record(CRITICAL_MANIFEST)
    prior_output = 'outputs/' + CRITICAL_OWNER + '/'
    prior_names = ('targets.json', 'cells_validation.json', 'audit.csv.gz', 'results.csv.gz', 'validation.json')
    prior_files = {name: file_record(prior_output + name) for name in prior_names}
    gate = json.loads(local(prior_output + 'validation.json').read_text(encoding='utf-8'))
    if (gate['status'], gate['error_count'], gate['rows'], gate['target_count'], gate['changed_count'], gate['execution_manifest_sha256']) != (
        'valid', 0, 20_000, 127, 127, prior_manifest['sha256']
    ) or gate['files'] != {name: prior_files[name] for name in prior_names[:-1]}:
        raise ValueError('the accepted 127-case review no longer matches its gate and runtime')
    pinned = sorted([*prior['baseline_files'], *prior['runtime_files'], prior_manifest, *prior_files.values()], key=lambda item: item['path'])
    if len({item['path'] for item in pinned}) != len(pinned) or any(file_record(item['path']) != item for item in pinned):
        raise ValueError('an original or first-review file differs from the pinned evidence')
    files = [file_record(CRITICAL_EXTENSION_LOG + '/runtime/' + name) for name in sorted(CRITICAL_EXTENSION_ENTRIES)]
    check_susceptible_runtime_sources(files, CRITICAL_EXTENSION_MANIFEST)
    manifest = json.loads(local(CRITICAL_EXTENSION_MANIFEST).read_text(encoding='utf-8'))
    if manifest != {'schema_version': 1, 'owner': CRITICAL_EXTENSION_OWNER, 'target_count': 155, 'new_target_count': 28,
                    'runtime_files': files, 'baseline_files': pinned}:
        raise ValueError('the critical extension manifest differs from the exact two-run provenance')
    additions = [*files, file_record(CRITICAL_EXTENSION_MANIFEST)]
    if sorted(request['files'], key=lambda item: item['path']) != sorted(additions, key=lambda item: item['path']):
        raise ValueError('the extension may deploy only its three runtime files and execution manifest')
    if sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('the extension deployment exceeds the archive budget')
    return {**request, 'protected': pinned, 'allowed_jobs': [], 'deployment_owner': CRITICAL_EXTENSION_LOG + '/deployment'}


def prepare_susceptible_lower_bound(request):
    if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
        raise ValueError('unexpected susceptible lower-bound deployment request')
    original = json.loads(local(SUSCEPTIBLE_MANIFEST).read_text(encoding='utf-8'))
    protected = sorted([*original['files'], *original['inputs'], file_record(SUSCEPTIBLE_MANIFEST)], key=lambda item: item['path'])
    if len({item['path'] for item in protected}) != len(protected) or any(file_record(item['path']) != item for item in protected):
        raise ValueError('the original frozen v6 runtime or a scientific input changed')
    files = [file_record(LOWER_BOUND_LOG + '/runtime/' + name) for name in sorted(LOWER_BOUND_ENTRIES)]
    check_susceptible_runtime_sources(files, LOWER_BOUND_MANIFEST)
    reference = file_record(LOWER_BOUND_LOG + '/reference_bounds.json')
    manifest_path = LOWER_BOUND_MANIFEST
    manifest = json.loads(local(manifest_path).read_text(encoding='utf-8'))
    if manifest != {'schema_version': 1, 'owner': LOWER_BOUND_OWNER, 'cases': 20, 'samples': 1000,
                    'runtime_files': files, 'reference_bounds': reference, 'baseline_files': protected}:
        raise ValueError('the susceptible lower-bound manifest differs from its pinned inputs')
    additions = [*files, reference, file_record(manifest_path)]
    if sorted(request['files'], key=lambda item: item['path']) != sorted(additions, key=lambda item: item['path']):
        raise ValueError('the lower-bound deployment may add only the three runtime files, reference and manifest')
    if sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('the susceptible lower-bound deployment exceeds the archive budget')
    return {**request, 'protected': protected, 'allowed_jobs': [], 'deployment_owner': LOWER_BOUND_LOG + '/deployment'}


def prepare_susceptible_lower_bound_review(request):
    if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
        raise ValueError('unexpected susceptible lower-bound review deployment request')
    lower_manifest = LOWER_BOUND_MANIFEST
    original = json.loads(local(SUSCEPTIBLE_MANIFEST).read_text(encoding='utf-8'))
    baseline = sorted([*original['files'], *original['inputs'], file_record(SUSCEPTIBLE_MANIFEST)], key=lambda item: item['path'])
    if any(file_record(item['path']) != item for item in baseline):
        raise ValueError('the original frozen v6 inputs differ')
    lower = json.loads(local(lower_manifest).read_text(encoding='utf-8'))
    lower_runtime = [file_record(LOWER_BOUND_LOG + '/runtime/' + name) for name in sorted(LOWER_BOUND_ENTRIES)]
    reference = file_record(LOWER_BOUND_LOG + '/reference_bounds.json')
    if lower != {'schema_version': 1, 'owner': LOWER_BOUND_OWNER, 'cases': 20, 'samples': 1000,
                 'runtime_files': lower_runtime, 'reference_bounds': reference, 'baseline_files': baseline}:
        raise ValueError('the frozen lower-bound runtime or inputs differ')
    method = json.loads(local(CRITICAL_MANIFEST).read_text(encoding='utf-8'))
    method_files = [file_record(CRITICAL_LOG + '/runtime/' + name) for name in sorted(CRITICAL_ENTRIES)]
    if (method['schema_version'], method['owner'], method['target_count'], method['runtime_files']) != (
        1, CRITICAL_OWNER, 127, method_files
    ) or any(item not in method['baseline_files'] for item in baseline):
        raise ValueError('the frozen prior review method or shared model inputs differ')
    lower_output = 'outputs/' + LOWER_BOUND_OWNER + '/'
    names = ('samples.csv', 'manifest.json', 'cells_validation.json', 'results.csv.gz', 'validation.json')
    lower_files = {name: file_record(lower_output + name) for name in names}
    gate = json.loads(local(lower_output + 'validation.json').read_text(encoding='utf-8'))
    scientific = json.loads(local(lower_output + 'manifest.json').read_text(encoding='utf-8'))
    if ((gate['status'], gate['error_count'], gate['rows']) != ('valid', 0, 20_000)
            or gate['files'] != {name: lower_files[name] for name in names[:-1]}
            or gate['manifest_sha256'] != lower_files['manifest.json']['sha256']
            or scientific['execution'] != file_record(lower_manifest)
            or scientific['references'] != reference):
        raise ValueError('the accepted lower-bound outputs differ from the validation gate or inputs')
    protected = sorted([*baseline, file_record(CRITICAL_MANIFEST), *method_files, file_record(lower_manifest), *lower_runtime, reference,
                        *lower_files.values()], key=lambda item: item['path'])
    if len({item['path'] for item in protected}) != len(protected):
        raise ValueError('the pinned lower-bound review prerequisites contain duplicate paths')
    files = [file_record(LOWER_BOUND_REVIEW_LOG + '/runtime/' + name) for name in sorted(LOWER_BOUND_REVIEW_ENTRIES)]
    manifest_path = LOWER_BOUND_REVIEW_MANIFEST
    check_susceptible_runtime_sources(files, manifest_path)
    manifest = json.loads(local(manifest_path).read_text(encoding='utf-8'))
    if manifest != {'schema_version': 1, 'owner': LOWER_BOUND_REVIEW_OWNER, 'target_count': 317,
                    'runtime_files': files, 'baseline_files': protected}:
        raise ValueError('the lower-bound review execution manifest differs from the accepted prerequisite files')
    additions = [*files, file_record(manifest_path)]
    if sorted(request['files'], key=lambda item: item['path']) != sorted(additions, key=lambda item: item['path']):
        raise ValueError('the lower-bound review may deploy only its three runtime files and manifest')
    if sum(item['bytes'] for item in additions) > MAX_BYTES:
        raise ValueError('the lower-bound review deployment exceeds the archive budget')
    return {**request, 'protected': protected, 'allowed_jobs': [],
            'deployment_owner': LOWER_BOUND_REVIEW_LOG + '/deployment'}


def prepare_request(path):
    request = json.loads(local(path).read_text(encoding='utf-8'))
    scope = request.get('scope')
    if scope == SEQUENTIAL_CLOSURE_SCOPE:
        return prepare_sequential_closure(request)
    if scope == SUSCEPTIBLE_SCOPE:
        return prepare_susceptible_ensemble(request)
    if scope == CRITICAL_SCOPE:
        return prepare_critical_review(request)
    if scope == CRITICAL_EXTENSION_SCOPE:
        return prepare_critical_extension(request)
    if scope == LOWER_BOUND_SCOPE:
        return prepare_susceptible_lower_bound(request)
    if scope == LOWER_BOUND_REVIEW_SCOPE:
        return prepare_susceptible_lower_bound_review(request)
    if scope == PENALTY_CLOSURE_SCOPE:
        if set(request) != {'schema_version', 'scope', 'files', 'inputs'} or request['schema_version'] != 2:
            raise ValueError('unexpected closure penalty deployment request')
        additions = request['files']
        if not isinstance(additions, list) or not 1 <= len(additions) <= 200:
            raise ValueError('invalid closure penalty runtime inventory')
        names = {item['path'] for item in additions}
        required = {PENALTY_CLOSURE_CONFIG, PENALTY_CLOSURE_MANIFEST, *(PENALTY_CLOSURE_RUNTIME + 'experiments/closure_penalty/' + name
                    for name in ('workflow.py', 'job.sbatch', 'science.py', 'sweep.py', 'scan.py'))}
        if len(names) != len(additions) or not required <= names:
            raise ValueError('incomplete or duplicate closure penalty runtime')
        for item in additions:
            name = item['path']
            if name not in (PENALTY_CLOSURE_CONFIG, PENALTY_CLOSURE_MANIFEST):
                if not name.startswith(PENALTY_CLOSURE_RUNTIME):
                    raise ValueError('closure penalty runtime is outside its owner')
                source = name.removeprefix(PENALTY_CLOSURE_RUNTIME)
                reference = re.fullmatch(r'references/(contact|equal)/(summary\.csv|run_metadata\.json|validation\.json)', source)
                if reference:
                    basis, filename = reference.groups()
                    version = 'v1' if basis == 'contact' else 'v1_equal_settings'
                    source = f'outputs/second_wave_dynamics/{version}/{filename}'
                else:
                    allowed = r'src/(?:[A-Za-z0-9_]+/)*[A-Za-z0-9_]+\.py|experiments/(?:closure_penalty|closure_equal_settings|second_wave_dynamics)/[A-Za-z0-9_]+\.(?:py|sbatch)'
                    if not re.fullmatch(allowed, source):
                        raise ValueError('unexpected closure penalty snapshot source')
                if file_record(source)['sha256'] != item['sha256']:
                    raise ValueError('closure penalty snapshot differs from source')
            if item != file_record(name):
                raise ValueError('closure penalty addition identity differs')
        if sum(item['bytes'] for item in additions) > MAX_BYTES:
            raise ValueError('closure penalty runtime exceeds the finite publication budget')
        base_config = json.loads(local(PENALTY_CLOSURE_BASE).read_text(encoding='utf-8'))
        input_names = base_config['inputs'].values()
        inputs = sorted((file_record(name) for name in (PENALTY_CLOSURE_BASE, *input_names)), key=lambda item: item['path'])
        if len(inputs) != 7 or request['inputs'] != inputs:
            raise ValueError('closure penalty input identity differs')
        manifest = json.loads(local(PENALTY_CLOSURE_MANIFEST).read_text(encoding='utf-8'))
        if manifest != {'version': 'contact_v1', 'files': [item for item in additions if item['path'] != PENALTY_CLOSURE_MANIFEST], 'inputs': inputs}:
            raise ValueError('closure penalty execution manifest differs from the publication request')
        return {**request, 'protected': inputs, 'allowed_jobs': [], 'deployment_owner': PENALTY_CLOSURE_LOG + '/deployment'}
    if scope == EQUAL_CLOSURE_SCOPE:
        if set(request) != {'schema_version', 'scope', 'files', 'inputs'} or request['schema_version'] != 2:
            raise ValueError('unexpected equal-setting closure deployment request')
        additions = request['files']
        if not isinstance(additions, list) or not 1 <= len(additions) <= 200:
            raise ValueError('invalid equal-setting closure runtime inventory')
        names = {item['path'] for item in additions}
        required = {EQUAL_CLOSURE_CONFIG, EQUAL_CLOSURE_MANIFEST, EQUAL_CLOSURE_RUNTIME + 'experiments/closure_equal_settings/workflow.py',
                    EQUAL_CLOSURE_RUNTIME + 'experiments/closure_equal_settings/job.sbatch'}
        if len(names) != len(additions) or not required <= names:
            raise ValueError('incomplete or duplicate equal-setting closure runtime')
        for item in additions:
            name = item['path']
            if name not in (EQUAL_CLOSURE_CONFIG, EQUAL_CLOSURE_MANIFEST):
                if not name.startswith(EQUAL_CLOSURE_RUNTIME):
                    raise ValueError('equal-setting closure runtime is outside its new owner')
                source = name.removeprefix(EQUAL_CLOSURE_RUNTIME)
                allowed = r'src/(?:[A-Za-z0-9_]+/)*[A-Za-z0-9_]+\.py|experiments/(?:first_opt_dynamics/(?:slurm/)?|second_wave_dynamics/|closure_equal_settings/)[A-Za-z0-9_]+\.(?:py|sbatch)'
                if not re.fullmatch(allowed, source) or file_record(source)['sha256'] != item['sha256']:
                    raise ValueError('equal-setting closure snapshot differs from source')
            if item != file_record(name):
                raise ValueError('equal-setting closure addition identity differs')
        if sum(item['bytes'] for item in additions) > MAX_BYTES:
            raise ValueError('equal-setting closure runtime exceeds the finite publication budget')
        config = json.loads(local(EQUAL_CLOSURE_CONFIG).read_text(encoding='utf-8'))
        inputs = sorted((file_record(name) for name in config['inputs'].values()), key=lambda item: item['path'])
        if len(inputs) != 6 or request['inputs'] != inputs or any(not item['path'].startswith('data_assets/processed/') for item in inputs):
            raise ValueError('equal-setting closure input identity differs')
        manifest = json.loads(local(EQUAL_CLOSURE_MANIFEST).read_text(encoding='utf-8'))
        if manifest != {'version': 'v2_equal_settings', 'files': [item for item in additions if item['path'] != EQUAL_CLOSURE_MANIFEST], 'inputs': inputs}:
            raise ValueError('equal-setting closure execution manifest differs from the publication request')
        return {**request, 'protected': inputs, 'allowed_jobs': [], 'deployment_owner': EQUAL_CLOSURE_LOG + '/deployment'}
    if scope == CLOSURE_SCOPE:
        if set(request) != {'schema_version', 'scope', 'files'} or request['schema_version'] != 2:
            raise ValueError('unexpected closure refinement deployment request')
        additions = request['files']
        if not isinstance(additions, list) or len(additions) != len(CLOSURE_FILES) or {item['path'] for item in additions} != CLOSURE_FILES:
            raise ValueError('closure refinement must deploy its exact five additions')
        if any(item != file_record(item['path']) for item in additions) or sum(item['bytes'] for item in additions) > MAX_BYTES:
            raise ValueError('closure refinement addition bytes or hashes differ')
        manifest = json.loads(local(CLOSURE_MANIFEST).read_text(encoding='utf-8'))
        protected = manifest['baseline_sources'] + manifest['reused_runtime']
        if manifest['new_runtime'] != [item for item in additions if item['path'] != CLOSURE_MANIFEST]:
            raise ValueError('closure refinement additions differ from its manifest')
        if any(item != file_record(item['path']) for item in protected):
            raise ValueError('reused closure baseline or runtime bytes differ')
        return {**request, 'protected': protected, 'allowed_jobs': [], 'deployment_owner': CLOSURE_OWNER}
    if scope == PENALTY_SCOPE:
        if request != {"schema_version": 2, "scope": PENALTY_SCOPE, "files": request.get("files")}:
            raise ValueError("unexpected penalty deployment request")
        additions = request["files"]
        if not isinstance(additions, list) or len(additions) != len(PENALTY_FILES) or {item["path"] for item in additions} != PENALTY_FILES:
            raise ValueError("penalty deployment must contain its four declared additions")
        if any(item != file_record(item["path"]) for item in additions) or sum(item["bytes"] for item in additions) > MAX_BYTES:
            raise ValueError("penalty addition bytes or hashes differ")
        manifest = json.loads(local(PENALTY_MANIFEST).read_text(encoding='utf-8'))
        source = json.loads(local("config/experiments/screening_full_space_v6_r0_3.manifest.json").read_text(encoding='utf-8'))
        protected = source["source_records"]
        if manifest["source_records"] != protected + [item for item in additions if item["path"] != PENALTY_MANIFEST]:
            raise ValueError("penalty runtime differs from the validated prior scan plus declared additions")
        if any(item != file_record(item["path"]) for item in protected):
            raise ValueError("reused penalty runtime bytes differ")
        return {**request, "protected": protected, "allowed_jobs": [], "deployment_owner": PENALTY_OWNER}
    legacy = set(request) == {'schema_version', 'files'} and request['schema_version'] == 1
    repair = set(request) == {'schema_version', 'scope', 'files'} and request['schema_version'] == 2 and scope in (REPAIR_SCOPE, PAIR_SCOPE, SPOT_SCOPE)
    if not (legacy or repair) or not isinstance(request.get('files'), list) or not 1 <= len(request['files']) <= 32:
        raise ValueError('expected legacy joint or exact repair additive scope with 1..32 file records')
    if file_record(MANIFEST)['sha256'] != MANIFEST_SHA or file_record(SUBMISSION)['sha256'] != SUBMISSION_SHA:
        raise ValueError('running sequential manifest/submission identity changed')
    manifest = json.loads(local(MANIFEST).read_text(encoding='utf-8'))
    submission = json.loads(local(SUBMISSION).read_text(encoding='utf-8'))
    if submission['status'] != 'released' or submission['manifest_sha256'] != MANIFEST_SHA:
        raise ValueError('running submission is not released with expected manifest')
    protected = [manifest['config_record'], manifest['source_recipe_record'], *manifest['code_records'], file_record(MANIFEST)]
    allowed_jobs = [j['id'] for j in submission['jobs']]
    extra = {}
    if repair:
        if file_record(JOINT_MANIFEST)['sha256'] != JOINT_MANIFEST_SHA or file_record(JOINT_RELEASE)['sha256'] != JOINT_RELEASE_SHA:
            raise ValueError('running joint manifest/release identity changed')
        joint = json.loads(local(JOINT_MANIFEST).read_text(encoding='utf-8'))
        released = json.loads(local(JOINT_RELEASE).read_text(encoding='utf-8'))
        if released['status'] != 'released' or released['manifest_sha256'] != JOINT_MANIFEST_SHA:
            raise ValueError('joint release does not bind frozen running manifest')
        if allowed_jobs != ['38504770', '38504771', '38504772', '38504773', '38504774'] or [j['id'] for j in released['jobs']] != ['38517402', '38517403', '38517404', '38517405', '38517406']:
            raise ValueError('repair scope requires the two exact existing chains')
        protected += [joint['config_record'], *joint['code_records'], joint['plan_record'], joint['seed_manifest_record'], file_record(JOINT_MANIFEST)]
        allowed_jobs += [j['id'] for j in released['jobs']]
        extra = {'deployment_owner': REPAIR_OWNER, 'allowed_task_ids': [*allowed_jobs, *[f'38504771_{i}' for i in range(36)], *[f'38517403_{i}' for i in range(13)]]}
    if scope in (PAIR_SCOPE, SPOT_SCOPE):
        if file_record(REPAIR_MANIFEST)['sha256'] != REPAIR_MANIFEST_SHA or file_record(REPAIR_SUBMISSION)['sha256'] != REPAIR_SUBMISSION_SHA:
            raise ValueError('accepted repair24 manifest/submission identity changed')
        prior = json.loads(local(REPAIR_MANIFEST).read_text(encoding='utf-8'))
        prior_submission = json.loads(local(REPAIR_SUBMISSION).read_text(encoding='utf-8'))
        prior_jobs = [j['id'] for j in prior_submission['jobs']]
        if prior_submission.get('status') != 'released' or prior_submission.get('manifest_sha256') != REPAIR_MANIFEST_SHA or prior_jobs != [str(i) for i in range(38540141, 38540146)]:
            raise ValueError('pair repair requires the exact released repair24 predecessor')
        protected += [prior['config_record'], *prior['code_records'], *prior['dependency_records'],
                      file_record(REPAIR_MANIFEST), file_record(REPAIR_SUBMISSION), file_record(SUBMISSION), file_record(JOINT_RELEASE)]
        allowed_jobs += prior_jobs
        extra['deployment_owner'] = PAIR_OWNER
        extra['allowed_task_ids'] += prior_jobs
    if scope == SPOT_SCOPE:
        if file_record(PAIR_MANIFEST)['sha256'] != PAIR_MANIFEST_SHA or file_record(PAIR_SUBMISSION)['sha256'] != PAIR_SUBMISSION_SHA:
            raise ValueError('targeted spot repair requires the exact active pair manifest/submission')
        pair = json.loads(local(PAIR_MANIFEST).read_text(encoding='utf-8'))
        pair_submission = json.loads(local(PAIR_SUBMISSION).read_text(encoding='utf-8'))
        pair_jobs = [j['id'] for j in pair_submission['jobs']]
        if pair_submission.get('status') != 'released' or pair_submission.get('manifest_sha256') != PAIR_MANIFEST_SHA or pair_jobs != [str(i) for i in range(38551099, 38551105)]:
            raise ValueError('targeted spot repair requires the exact released pair predecessor')
        protected += [pair['config_record'], *pair['code_records'], *pair['dependency_records'],
                      file_record(PAIR_MANIFEST), file_record(PAIR_SUBMISSION)]
        allowed_jobs += pair_jobs
        extra['deployment_owner'] = SPOT_OWNER
        extra['allowed_task_ids'] += pair_jobs
    seen = {}
    for record in protected:
        if record['path'] in seen and (not repair or seen[record['path']] != record):
            raise ValueError('running source identity has duplicate or conflicting records')
        if file_record(record['path']) != record:
            raise ValueError('running source local file identity differs')
        seen[record['path']] = record
    protected = list(seen.values())
    names = set()
    for record in request['files']:
        if set(record) != {'path', 'bytes', 'sha256'} or not allowed_addition(record['path'], scope) or record['path'] in seen or record['path'] in names:
            raise ValueError('addition is duplicate, protected or outside the explicit scope')
        if type(record['bytes']) is not int or not 0 <= record['bytes'] <= 2 * 1024**2 or file_record(record['path']) != record:
            raise ValueError('addition size/hash mismatch')
        names.add(record['path'])
    if sum(record['bytes'] for record in request['files']) > MAX_BYTES:
        raise ValueError('additions exceed finite 16 MiB budget')
    return {**request, 'protected': protected, 'allowed_jobs': allowed_jobs, **extra}


REMOTE_PROGRAM = r'''
import base64, hashlib, json, os, pathlib, pwd, re, resource, signal, subprocess, sys, tarfile, zlib
root=pathlib.Path('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
request=json.loads(zlib.decompress(base64.b64decode(sys.argv[2])))
phase,owner=sys.argv[1],sys.argv[3]
if pwd.getpwuid(os.getuid()).pw_name!='t6s009077' or not re.fullmatch(r'[0-9]{8}T[0-9]{6}_[0-9]+',owner):
    raise ValueError('wrong user or deployment owner')
deployment_owner=request.get('deployment_owner','logs/joint_vaccination_transition/v4_targeted/deployment')
if deployment_owner not in ('logs/joint_vaccination_transition/v4_targeted/deployment','logs/sequential_vaccination_transition/v2_restart_repair24_r1/deployment','logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/deployment','logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/deployment','logs/screening_boundary_grid/v6_penalty_tolerances_v1/deployment','logs/first_opt_dynamics/v2_buffer_c_refinement_v1/deployment','logs/first_opt_dynamics/v2_equal_settings/deployment','logs/closure_penalty/contact_v1/deployment','logs/sequential_closure_transition/r0_2_v1/deployment','logs/free_screening_susceptible_ensemble/v1/deployment','logs/free_screening_susceptible_ensemble/critical_review_v1/deployment','logs/free_screening_susceptible_ensemble/critical_review_v2/deployment','logs/free_screening_susceptible_ensemble/lower_bound_v1/deployment','logs/free_screening_susceptible_ensemble/lower_bound_review_v1/deployment'):
    raise ValueError('unknown deployment owner')
signal.signal(signal.SIGALRM,lambda *args: (_ for _ in ()).throw(TimeoutError('remote additive phase deadline')))
signal.alarm(90)
for kind,limit in ((resource.RLIMIT_AS,512*1024**2),(resource.RLIMIT_FSIZE,32*1024**2),(resource.RLIMIT_CPU,60)):
    old=resource.getrlimit(kind); limit=min([limit]+[v for v in old if v!=resource.RLIM_INFINITY]); resource.setrlimit(kind,(limit,limit))
def checked(path):
    path=pathlib.Path(path)
    resolved=pathlib.Path(subprocess.run(['realpath','-m',str(path)],check=True,capture_output=True,text=True,timeout=5).stdout.strip())
    if resolved!=path or not (resolved==root or root in resolved.parents): raise ValueError('remote path escapes root or follows link')
    return resolved
def digest(path):
    path=checked(path)
    if path.is_symlink() or not path.is_file(): raise ValueError('expected regular file')
    with path.open('rb') as stream: value=hashlib.file_digest(stream,'sha256').hexdigest()
    return {'bytes':path.stat().st_size,'sha256':value}
def match(record):
    if digest(root/record['path'])!={k:record[k] for k in ('bytes','sha256')}: raise ValueError('file hash mismatch: '+record['path'])
def mkdir(path,exclusive=False):
    path=checked(path)
    missing=[]; parent=path
    while not parent.exists(): missing.append(parent); parent=parent.parent
    for entry in reversed(missing): checked(entry).mkdir()
    if exclusive and not missing: raise FileExistsError('deployment owner already exists')
checked(root); os.chdir(root)
for record in request['protected']: match(record)
queue_timeout=45 if request.get('scope') in ('closure_equal_settings_v1','closure_penalty_contact_v1','sequential_closure_r0_2_v1','free_screening_susceptible_ensemble_v1','free_screening_susceptible_critical_review_v1','free_screening_susceptible_critical_review_v2','free_screening_susceptible_lower_bound_v1','free_screening_susceptible_lower_bound_review_v1') else 15
queue=subprocess.run(['squeue','-h','-r','-u','t6s009077','-o','%i'],check=True,text=True,capture_output=True,timeout=queue_timeout)
if len(queue.stdout)>65536: raise ValueError('queue capture limit')
for identifier in queue.stdout.splitlines():
    if not re.fullmatch(r'[0-9]+(?:_[0-9]+)?',identifier) or (identifier not in request['allowed_task_ids'] if 'allowed_task_ids' in request else identifier.split('_')[0] not in request['allowed_jobs']):
        raise ValueError('unrecognized active job blocks additive deployment')
same=[]; missing=[]
for record in request['files']:
    destination=checked(root/record['path'])
    if destination.exists(): match(record); same.append(record['path'])
    else: missing.append(record['path'])
directory=checked(root/deployment_owner/owner)
archive=checked(directory/'additions.tar')
if phase=='prepare':
    mkdir(directory,exclusive=True)
    if archive.exists(): raise FileExistsError('archive destination already exists')
elif phase=='install':
    if digest(archive)!={'bytes':request['archive']['bytes'],'sha256':request['archive']['sha256']}: raise ValueError('archive changed')
    records={r['path']:r for r in request['files']}
    with tarfile.open(archive,'r:') as handle:
        members=handle.getmembers()
        if len(members)!=len(records) or {m.name for m in members}!=set(records): raise ValueError('archive member inventory mismatch')
        for member in members:
            record=records[member.name]
            if not member.isfile() or member.size!=record['bytes']: raise ValueError('archive type/size mismatch')
            data=handle.extractfile(member).read(member.size+1)
            if len(data)!=record['bytes'] or hashlib.sha256(data).hexdigest()!=record['sha256']: raise ValueError('member payload mismatch')
            destination=checked(root/member.name)
            if destination.exists(): match(record); continue
            mkdir(destination.parent)
            temporary=checked(directory/('publish_'+str(len(same))+'.tmp'))
            with temporary.open('xb') as stream: stream.write(data); stream.flush(); os.fsync(stream.fileno())
            checked(temporary); checked(destination); os.link(temporary,destination)
            checked(temporary).unlink()
            match(record); same.append(member.name)
    for record in request['protected']: match(record)
elif phase=='upload-check':
    if not directory.is_dir() or archive.exists(): raise ValueError('upload owner missing or archive already exists')
elif phase not in ('inspect','verify'): raise ValueError('unknown additive phase')
if phase in ('install','verify'):
    for record in request['files']: match(record)
print(json.dumps({'phase':phase,'queue':queue.stdout,'protected_count':len(request['protected']),'same':same,'missing':missing,'archive':str(archive)}))
'''


def remote_arguments(phase, request, owner):
    program = base64.b64encode(zlib.compress(REMOTE_PROGRAM.encode())).decode()
    payload = base64.b64encode(zlib.compress(json.dumps(request, separators=(',', ':')).encode())).decode()
    code = "import base64,zlib;exec(zlib.decompress(base64.b64decode(" + repr(program) + ")))"
    line = shlex.join([REMOTE + '/.conda-env/bin/python', '-B', '-c', code, phase, payload, owner])
    return ['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', 'ssh', TARGET, '--', line]


def wsl_path(path):
    value = str(path)
    if not re.match(r'^[A-Za-z]:\\', value):
        raise ValueError('expected Windows drive path')
    return '/mnt/' + value[0].lower() + '/' + value[3:].replace('\\', '/')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--resume-equal-closure')
    args = parser.parse_args()
    request = prepare_request(args.manifest)
    owner = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S') + '_' + str(os.getpid())
    deployment_owner = request.get('deployment_owner', OWNER)
    log = local(deployment_owner + '/' + owner); log.mkdir(parents=True, exist_ok=False)
    receipt = {'started_at_utc': datetime.now(timezone.utc).isoformat(), 'request': file_record(args.manifest), 'status': 'checking', 'dry_run': args.dry_run, 'commands': []}
    def save():
        local(log / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
    def command(argv):
        start = time.monotonic(); item = {'argv': argv}; receipt['commands'].append(item)
        try:
            result = subprocess.run(argv, capture_output=True, timeout=120)
            if len(result.stdout) + len(result.stderr) > MAX_CAPTURE:
                raise RuntimeError('client captured output exceeds finite publication budget')
            item.update(returncode=result.returncode, stdout=result.stdout.decode('utf-8', errors='replace'), stderr=result.stderr.decode('utf-8', errors='replace'))
            if result.returncode: raise RuntimeError('additive command failed; inspect receipt; no automatic retry')
            return item['stdout']
        except subprocess.TimeoutExpired as error:
            item.update(returncode=None, status='unknown_timeout_no_retry', remote_termination_verified=False,
                        stdout=(error.stdout or b'')[:MAX_CAPTURE].decode(errors='replace') if isinstance(error.stdout, bytes) else (error.stdout or '')[:MAX_CAPTURE],
                        stderr=(error.stderr or b'')[:MAX_CAPTURE].decode(errors='replace') if isinstance(error.stderr, bytes) else (error.stderr or '')[:MAX_CAPTURE],
                        diagnostic_completeness=False)
            raise RuntimeError('additive command timed out; no automatic retry') from error
        finally:
            item['elapsed_seconds'] = time.monotonic() - start; save()
    save()
    try:
        if args.resume_equal_closure:
            if args.dry_run or request.get('scope') != EQUAL_CLOSURE_SCOPE:
                raise ValueError('recovery applies only to the uploaded equal-setting closure snapshot')
            previous = local(args.resume_equal_closure)
            prior = json.loads(previous.read_text(encoding='utf-8'))
            steps = prior['commands']
            if (previous.parent.parent != local(EQUAL_CLOSURE_LOG + '/deployment') or previous.name != 'receipt.json'
                or prior['request'] != receipt['request'] or prior['status'] != 'failed' or len(steps) != 7
                or any(step['returncode'] != 0 for step in steps[:6]) or steps[6]['returncode'] != 1
                or "Command '['squeue', '-h', '-r', '-u', 't6s009077', '-o', '%i']' timed out" not in steps[6]['stderr']):
                raise ValueError('prior upload and pre-publication queue-timeout evidence differ')
            archive = local(str(previous.parent.relative_to(ROOT) / 'additions.tar'))
            request['archive'] = file_record(str(archive.relative_to(ROOT)))
            receipt['recovered_upload'] = file_record(str(previous.relative_to(ROOT)))
            receipt['installed'] = json.loads(command(remote_arguments('install', request, previous.parent.name)))
            prepare_request(args.manifest)
            receipt['after'] = json.loads(command(remote_arguments('verify', request, previous.parent.name)))
            receipt['status'] = 'deployed'
            print(json.dumps({'status': receipt['status'], 'receipt': str(log / 'receipt.json')}))
            return 0
        inspected = json.loads(command(remote_arguments('inspect', request, owner)))
        receipt['before'] = inspected
        if args.dry_run:
            receipt['status'] = 'preview_only'; save(); print(json.dumps({'status': receipt['status'], 'receipt': str(log / 'receipt.json')})); return 0
        archive = local(log / 'additions.tar')
        with archive.open('xb') as stream, tarfile.open(fileobj=stream, mode='w', format=tarfile.USTAR_FORMAT) as handle:
            for record in request['files']:
                data = local(record['path']).read_bytes()
                if len(data) != record['bytes'] or hashlib.sha256(data).hexdigest() != record['sha256']: raise ValueError('local source changed after plan')
                info = tarfile.TarInfo(record['path']); info.size = len(data); info.mode = 0o644
                handle.addfile(info, io.BytesIO(data))
        request['archive'] = file_record(archive)
        command(remote_arguments('prepare', request, owner))
        destination = TARGET + ':' + REMOTE + '/' + deployment_owner + '/' + owner + '/additions.tar'
        arguments = [wsl_path(archive), destination]
        receipt['rsync_preview'] = command(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', 'rsync', '--dry-run', '-z', *arguments])
        command(remote_arguments('upload-check', request, owner))
        command(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', 'rsync', '-z', *arguments])
        after = command(['wsl.exe', '--exec', '/usr/local/bin/papp_cloud', 'rsync', '--dry-run', '-z', *arguments])
        if any(line.strip() not in ('', 'sending incremental file list', './') for line in after.splitlines()):
            raise RuntimeError('post-transfer dry-run reports remaining differences')
        receipt['installed'] = json.loads(command(remote_arguments('install', request, owner)))
        prepare_request(args.manifest)  # Local protected bytes and additions must also remain frozen.
        receipt['after'] = json.loads(command(remote_arguments('verify', request, owner)))
        receipt['status'] = 'deployed'
    except Exception as error:
        receipt.update(status='failed', error=str(error)); raise
    finally:
        receipt['finished_at_utc'] = datetime.now(timezone.utc).isoformat(); save()
    print(json.dumps({'status': receipt['status'], 'receipt': str(log / 'receipt.json')}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
