"""Shared fixed source mapping and path helpers for the two-chunk repair."""
from .repair24_transport import (ROOT, REMOTE, TARGET, OUTPUT, LOG, STAGES, FIELDS, ACTIVE, MAX_ARCHIVE_INPUT_BYTES, MAX_ARCHIVE_BYTES, local, file_record, read_json, wsl_path, extract_selected)

VERSION = 'v2_restart_repair0_12_r1'
REPAIRED = (0, 12)
BASE_MANIFEST_SHA = 'f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848'
PRIOR_VERSION = 'v2_restart_repair24_r1'
PRIOR_OUTPUT = 'outputs/sequential_vaccination_transition/' + PRIOR_VERSION
PRIOR_LOG = 'logs/sequential_vaccination_transition/' + PRIOR_VERSION
PRIOR_MANIFEST = 'config/experiments/sequential_vaccination_transition_' + PRIOR_VERSION + '.manifest.json'
PRIOR_MANIFEST_SHA = '58d3343934fb5f6dbda279bbae6979e0290f5c96f0588647935f752ea19a4c59'
PRIOR_RECEIPT = PRIOR_LOG + '/submissions/submission_20261103T132257Z_118254.json'
PRIOR_RECEIPT_SHA = 'b99e8dbfd7919349a4d8a6daef2b8188681a708b702daadb366fa4a15defa051'
JOB_STAGES = ('preflight', 'compute', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
MAPPING = {'original_chunks': [i for i in range(36) if i not in (0,12,24)], 'prior_repair_chunks': [24], 'repair_chunks': [0,12]}

def chunk_source(chunk, new_digest):
    if type(chunk) is not int or not 0 <= chunk < 36:
        raise ValueError('invalid full-grid chunk')
    if chunk in REPAIRED:
        return VERSION, new_digest
    if chunk == 24:
        return PRIOR_VERSION, PRIOR_MANIFEST_SHA
    return 'v2_restart', BASE_MANIFEST_SHA

def successful_source_ids():
    return {'38504770', '38540141', '38540142', *(f'38504771_{i}' for i in MAPPING['original_chunks'])}

def required_job_ids(new_ids):
    if len(new_ids) != 6 or len(set(new_ids)) != 6 or set(new_ids) & successful_source_ids():
        raise ValueError('six distinct new jobs required')
    return successful_source_ids() | set(new_ids)

def expected_dependencies(ids, index):
    if index == 0: return []
    if index in (1,2): return [ids[0]]
    if index == 3: return ids[1:3]
    return [ids[index-1]]
