#!/usr/bin/env bash
# Explicit resources, active partition, workdir and logs are set by submit_refinement.py.
set -euo pipefail

PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ]] || exit 2
}

STAGE=${JOINT_REFINEMENT_STAGE:?Missing stage}
case "$STAGE" in
    preflight|compute|validate-cells|aggregate|validate-aggregate) ;;
    *) echo "Unknown stage: $STAGE" >&2; exit 2 ;;
esac
[[ "${JOINT_REFINEMENT_MANIFEST_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || exit 2
[[ "${SLURM_JOB_NUM_NODES:-0}" == 1 && "${SLURM_NTASKS:-0}" == 1 ]] || exit 2
ALLOCATED_CPUS=${SLURM_CPUS_PER_TASK:?Missing CPU allocation}
WORKERS=${JOINT_REFINEMENT_WORKERS:?Missing requested workers}
[[ "$ALLOCATED_CPUS" =~ ^[1-9][0-9]*$ && "$WORKERS" =~ ^[1-9][0-9]*$ ]] && (( WORKERS <= 96 && ALLOCATED_CPUS >= WORKERS )) || exit 2
TOKEN=${SLURM_JOB_ID:?Missing job ID}_${SLURM_ARRAY_TASK_ID:-serial}
[[ "$TOKEN" =~ ^[0-9]+_([0-9]+|serial)$ ]] || exit 2
CONFIG=${JOINT_REFINEMENT_CONFIG:?Missing configuration}
[[ "$CONFIG" =~ ^config/experiments/[A-Za-z0-9_.-]+\.json$ ]] || exit 2
check_path "$PROJECT_ROOT/$CONFIG"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
check_path "$PYTHON"
[[ -x "$PYTHON" ]] || exit 2
ROOTS_TEXT=$("$PYTHON" -B -c 'import sys; from experiments.joint_vaccination_transition.refinement_configuration import load_settings; s=load_settings(sys.argv[1]); print(s.output_root); print(s.log_root)' "$PROJECT_ROOT/$CONFIG")
mapfile -t ARTIFACT_ROOTS <<< "$ROOTS_TEXT"
[[ "${#ARTIFACT_ROOTS[@]}" == 2 ]] || exit 2
OUTPUT_ROOT=${ARTIFACT_ROOTS[0]}
LOG_ROOT=${ARTIFACT_ROOTS[1]}
[[ "$OUTPUT_ROOT" == "$PROJECT_ROOT/outputs/joint_vaccination_transition/"* ]] || exit 2
[[ "${OUTPUT_ROOT##*/}" =~ ^v[23]_refinement$ ]] || exit 2
[[ "$OUTPUT_ROOT" == "$PROJECT_ROOT/outputs/joint_vaccination_transition/${OUTPUT_ROOT##*/}" ]] || exit 2
[[ "$LOG_ROOT" == "$PROJECT_ROOT/logs/joint_vaccination_transition/${OUTPUT_ROOT##*/}" ]] || exit 2
check_path "$OUTPUT_ROOT"
check_path "$LOG_ROOT"
RUNTIME_ROOT="$LOG_ROOT/runtime/$TOKEN"
for suffix in tmp cache config data; do
    directory="$RUNTIME_ROOT/$suffix"
    check_path "$directory"
    mkdir -p -- "$directory"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
arguments=(--config "$PROJECT_ROOT/$CONFIG" --stage "$STAGE" --workers "$WORKERS")
if [[ "$STAGE" == compute ]]; then
    [[ "${JOINT_REFINEMENT_CHUNKS:-}" == 36 && "${SLURM_ARRAY_TASK_ID:-}" =~ ^[0-9]+$ ]] || exit 2
    (( SLURM_ARRAY_TASK_ID < 36 )) || exit 2
    arguments+=(--chunk-index "$SLURM_ARRAY_TASK_ID" --chunk-count 36)
fi
exec "$PYTHON" -B -m experiments.joint_vaccination_transition.refinement_run "${arguments[@]}"
