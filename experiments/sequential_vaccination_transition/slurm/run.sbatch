#!/bin/bash
# Runtime revalidates exact release, allocation and prerequisites before science.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
readonly project_root='/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
cd -- "$project_root"
test "$(pwd -P)" = "$project_root"
test -n "${SEQ_ATTEMPT_ID:?missing accepted-attempt identity}"
test -n "${SEQ_CLAIM_SHA256:?missing immutable submission claim}"
test -n "${SEQ_MANIFEST_PATH:?missing manifest path}"
test -n "${SEQ_MANIFEST_SHA256:?missing frozen release manifest}"
test -n "${SEQ_METADATA_PATH:?missing metadata receipt path}"
test -n "${SEQ_METADATA_SHA256:?missing metadata receipt SHA}"
test -n "${SEQ_STAGE:?missing accepted stage}"
test -n "${SEQ_ENFORCEMENT_PATH:?missing immutable enforcement record}"
test -n "${SEQ_ENFORCEMENT_SHA256:?missing immutable enforcement SHA}"
test -n "${SEQ_BOOTSTRAP_AS_BYTES:?missing finite bootstrap address space}"
[[ "$SEQ_BOOTSTRAP_AS_BYTES" =~ ^[1-9][0-9]*$ ]]
(( ${#SEQ_BOOTSTRAP_AS_BYTES} <= 16 ))
(( SEQ_BOOTSTRAP_AS_BYTES % 1024 == 0 ))
bootstrap_kib=$(( SEQ_BOOTSTRAP_AS_BYTES / 1024 ))
(( bootstrap_kib > 0 ))
# Soft first permits lowering an inherited unlimited pair. Both operations
# must succeed; runtime authenticates the value before loading scientific data.
ulimit -S -v "$bootstrap_kib"
ulimit -H -v "$bootstrap_kib"
ulimit -S -c 0
ulimit -H -c 0
args=(--manifest "$SEQ_MANIFEST_PATH" --manifest-sha256 "$SEQ_MANIFEST_SHA256" --metadata "$SEQ_METADATA_PATH" --metadata-sha256 "$SEQ_METADATA_SHA256" --stage "$SEQ_STAGE")
case "$SEQ_STAGE" in
 B_compute|C_compute) task_count=12 ;;
 B_audit|C_audit) task_count=10 ;;
 preflight|freeze_all_B|aggregate|validate_aggregate)
  test -z "${SLURM_ARRAY_TASK_ID:-}"
  exec "$project_root/.conda-env/bin/python" -B -m experiments.sequential_vaccination_transition.runtime --allocation-supervisor "${args[@]}" ;;
 *) printf '%s\n' 'Unknown stage' >&2; exit 78 ;;
esac
test -n "${SLURM_ARRAY_TASK_ID:?missing array index}"
[[ "$SLURM_ARRAY_TASK_ID" =~ ^(0|[1-9][0-9]*)$ ]]
(( ${#SLURM_ARRAY_TASK_ID} <= 2 ))
(( SLURM_ARRAY_TASK_ID < task_count ))
# One stdlib supervisor owns the complete strided allocation, shared stream
# counters and final receipt; each scientific chunk remains a fresh process.
exec "$project_root/.conda-env/bin/python" -B -m experiments.sequential_vaccination_transition.runtime --allocation-supervisor "${args[@]}"
