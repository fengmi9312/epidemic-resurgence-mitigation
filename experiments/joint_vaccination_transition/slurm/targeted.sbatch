#!/usr/bin/env bash
set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
test "$(realpath -m "$ROOT")" = "$ROOT"
cd "$ROOT"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
test "${JT_CONFIG:?}" = config/experiments/joint_vaccination_transition_v4_targeted.json
test "${JT_MANIFEST:?}" = config/experiments/joint_vaccination_transition_v4_targeted.manifest.json
test "${JT_WORKERS:?}" = "${SLURM_CPUS_PER_TASK:?}"
case "${JT_STAGE:?}" in preflight|compute|validate-cells|aggregate|validate-aggregate) ;; *) exit 64;; esac
runtime="$ROOT/logs/joint_vaccination_transition/v4_targeted/runtime/${SLURM_JOB_ID:?}"
if [[ "$JT_STAGE" = compute ]]; then
  [[ "${SLURM_ARRAY_TASK_ID:?}" =~ ^[0-9]+$ ]] && (( SLURM_ARRAY_TASK_ID < 13 ))
  runtime="${runtime}_${SLURM_ARRAY_TASK_ID}"
fi
for destination in "$ROOT/logs/joint_vaccination_transition/v4_targeted/runtime" "$runtime"; do
  resolved=$(realpath -m "$destination")
  [[ "$resolved" = "$destination" && "$resolved" = "$ROOT/"* ]]
  mkdir -p -- "$resolved"
done
export TMPDIR="$runtime" TMP="$runtime" TEMP="$runtime" XDG_CACHE_HOME="$runtime"
python="$ROOT/.conda-env/bin/python"
arguments=(-B -m experiments.joint_vaccination_transition.targeted_run --config "$JT_CONFIG" --manifest "$JT_MANIFEST" --stage "$JT_STAGE" --workers "$JT_WORKERS")
if [[ "$JT_STAGE" = compute ]]; then
  for (( chunk=SLURM_ARRAY_TASK_ID; chunk<36; chunk+=13 )); do
    printf 'joint v4 chunk_start=%s allocation=%s\n' "$chunk" "$SLURM_JOB_ID"
    "$python" "${arguments[@]}" --chunk-index "$chunk"
    printf 'joint v4 chunk_complete=%s allocation=%s\n' "$chunk" "$SLURM_JOB_ID"
  done
else
  exec "$python" "${arguments[@]}"
fi
