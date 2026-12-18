#!/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ]] || exit 2
}
STAGE=${JOINT_TRANSITION_STAGE:?Missing stage}
case "$STAGE" in validate-cells|aggregate|validate-aggregate) ;; *) exit 2 ;; esac
REVISION=${JOINT_TRANSITION_VALIDATION_REVISION:?Missing revision}
[[ "$REVISION" == r1 && "${JOINT_TRANSITION_MANIFEST_SHA256:-}" =~ ^[0-9a-f]{64}$ && "${JOINT_TRANSITION_VALIDATION_REVISION_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || exit 2
[[ "${SLURM_JOB_NUM_NODES:-0}" == 1 && "${SLURM_NTASKS:-0}" == 1 && -z "${SLURM_ARRAY_TASK_ID:-}" ]] || exit 2
WORKERS=${JOINT_TRANSITION_WORKERS:?Missing workers}
ALLOCATED_CPUS=${SLURM_CPUS_PER_TASK:?Missing allocation}
[[ "$WORKERS" =~ ^[1-9][0-9]*$ && "$ALLOCATED_CPUS" =~ ^[1-9][0-9]*$ ]] && (( WORKERS <= 24 && ALLOCATED_CPUS >= WORKERS )) || exit 2
TOKEN=${SLURM_JOB_ID:?Missing job ID}
[[ "$TOKEN" =~ ^[0-9]+$ ]] || exit 2
CONFIG=${JOINT_TRANSITION_CONFIG:?Missing configuration}
[[ "$CONFIG" =~ ^config/experiments/[A-Za-z0-9_.-]+\.json$ ]] || exit 2
check_path "$PROJECT_ROOT/$CONFIG"
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
check_path "$PYTHON"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG_ROOT=$("$PYTHON" -B -c 'import sys; from experiments.joint_vaccination_transition.configuration import load_settings; print(load_settings(sys.argv[1]).log_root)' "$PROJECT_ROOT/$CONFIG")
[[ "$LOG_ROOT" =~ ^$PROJECT_ROOT/logs/joint_vaccination_transition/v1(_recovery[1-9][0-9]*)?$ ]] || exit 2
RUNTIME_ROOT="$LOG_ROOT/validation_revisions/$REVISION/runtime/$TOKEN"
for suffix in tmp cache config data; do
    check_path "$RUNTIME_ROOT/$suffix"
    mkdir -p -- "$RUNTIME_ROOT/$suffix"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
exec "$PYTHON" -B -m experiments.joint_vaccination_transition.run --config "$PROJECT_ROOT/$CONFIG" --validation-revision "$REVISION" --stage "$STAGE" --workers "$WORKERS"
