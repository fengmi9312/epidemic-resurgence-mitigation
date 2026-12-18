#!/usr/bin/env bash
set -euo pipefail

root=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
log="$root/logs/closure_penalty/contact_v1"
runtime="$log/runtime"
stage="$1"
token="${SLURM_JOB_ID:?}"
[[ "$token" =~ ^[0-9]+$ && "$stage" =~ ^(preflight|scan|scan-aggregate|sweep|sweep-aggregate|validate)$ ]]
scratch="$log/scratch/${stage}_${token}"
for path in "$root" "$runtime" "$scratch"; do
    [[ "$(realpath -m -- "$path")" == "$path" ]]
done
mkdir -p -- "$scratch"
cd "$root"
export CLOSURE_PENALTY_PROJECT_ROOT="$root" FIRST_OPT_PROJECT_ROOT="$root" PYTHONPATH="$runtime"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$scratch" TMP="$scratch" TEMP="$scratch" XDG_CACHE_HOME="$scratch"
exec "$root/.conda-env/bin/python" -P -B -m experiments.closure_penalty.workflow worker "$@"
