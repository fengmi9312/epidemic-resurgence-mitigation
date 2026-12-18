#!/usr/bin/env bash
set -euo pipefail

root=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
log="$root/logs/free_screening_susceptible_ensemble/v1"
output="$root/outputs/free_screening_susceptible_ensemble/v1"
runtime="$log/runtime"
manifest="$log/execution_manifest_runtime.json"
python="$root/.conda-env/bin/python"
stage="$1"
digest="$2"
token="${SLURM_JOB_ID:?}"
workers="${SLURM_CPUS_PER_TASK:?}"
[[ "$stage" =~ ^(preflight|compute|validate-cells|aggregate|validate)$ ]]
[[ "$token" =~ ^[0-9]+$ && "$workers" =~ ^[1-9][0-9]*$ && "$digest" =~ ^[a-f0-9]{64}$ ]]
scratch="$log/scratch/${stage}_${token}"
for path in "$root" "$output" "$runtime" "$manifest" "$scratch"; do
    resolved="$(realpath -m -- "$path")"
    case "$resolved" in "$root"|"$root/"*) ;; *) exit 2 ;; esac
    [[ "$resolved" == "$path" ]]
done
case "$(realpath -m -- "$python")" in "$root/"*) ;; *) exit 2 ;; esac
[[ -x "$python" ]]
read -r actual rest < <(sha256sum -- "$manifest")
[[ "$actual" == "$digest" ]]
mkdir -p -- "$scratch"
cd "$root"
export FIRST_OPT_PROJECT_ROOT="$root" PYTHONPATH="$runtime"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$scratch" TMP="$scratch" TEMP="$scratch" XDG_CACHE_HOME="$scratch" MPLCONFIGDIR="$scratch"

if [[ "$stage" == preflight ]]; then
    "$python" -P -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_submit "$digest" --verify-only
fi
args=(--stage "$stage" --workers "$workers")
if [[ "$stage" == compute ]]; then
    index="${SLURM_ARRAY_TASK_ID:?}"
    [[ "$index" =~ ^([0-9]|1[0-9])$ ]]
    args+=(--task-index "$index")
fi
exec "$python" -P -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_ensemble "${args[@]}"
