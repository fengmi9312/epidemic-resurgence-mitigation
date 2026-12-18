#!/usr/bin/env bash
set -euo pipefail

root=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
runtime="$root/logs/first_opt_dynamics/v2_equal_settings/runtime"
stage="$1"
token="${SLURM_JOB_ID:?}"
[[ "$token" =~ ^[0-9]+$ && "$stage" =~ ^(preflight|fixed|fixed-validation|continuation|continuation-validation|aggregate|aggregate-validation)$ ]]
scratch="$root/logs/first_opt_dynamics/v2_equal_settings/scratch/${stage}_${token}"
for path in "$root" "$runtime" "$scratch"; do
    [[ "$(realpath -m -- "$path")" == "$path" ]]
done
mkdir -p -- "$scratch"
cd "$root"
export FIRST_OPT_PROJECT_ROOT="$root" PYTHONPATH="$runtime" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$scratch" TEMP="$scratch" TMP="$scratch" XDG_CACHE_HOME="$scratch"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$root/.conda-env/bin/python" -P -B -m experiments.closure_equal_settings.workflow worker "$@"
