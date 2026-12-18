#!/usr/bin/env bash
set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$ROOT")" == "$ROOT" ]] || exit 2
cd "$ROOT"
VERSION="${FNOC_VERSION:?Set FNOC_VERSION to v5, v6, or v7}"
case "$VERSION" in v5|v6|v7) ;; *) echo "Invalid version" >&2; exit 2 ;; esac
CHUNK_COUNT="${FNOC_CHUNK_COUNT:-4}"
[[ "$CHUNK_COUNT" =~ ^[1-9][0-9]*$ ]] || exit 2
(( CHUNK_COUNT <= 20 )) || exit 2
for command in sbatch squeue sinfo sacctmgr; do
    command -v "$command" >/dev/null || { echo "Missing scheduler command: $command" >&2; exit 2; }
done
PARTITION="${FNOC_PARTITION:-$(sinfo -h -o '%P|%a|%c|%m|%D' | awk -F'|' '$2 == "up" && ($3+0) >= 96 && ($4+0) >= 384000 && ($5+0) >= 1 {gsub(/\*/, "", $1); print $1; exit}')}"
[[ "$PARTITION" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "No active partition can admit a 96-CPU, 375G node" >&2; exit 2; }
PARTITION_SNAPSHOT="$(sinfo -h -p "$PARTITION" -o '%a|%c|%m|%D')"
printf '%s\n' "$PARTITION_SNAPSHOT" | awk -F'|' '$1 == "up" && ($2+0) >= 96 && ($3+0) >= 384000 && ($4+0) >= 1 {ok=1} END {exit !ok}' || { echo "Selected partition has no active compatible node" >&2; exit 2; }
REMOTE_USER="$(id -un)"
[[ "$REMOTE_USER" =~ ^[A-Za-z0-9_.-]+$ ]] || exit 2
ASSOC_SNAPSHOT="$(sacctmgr -nP show assoc where user="$REMOTE_USER" format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs)"
ASSOC_ACCOUNT="$(printf '%s\n' "$ASSOC_SNAPSHOT" | awk -F'|' -v part="$PARTITION" '$4 == part && $2 != "" {print $2; found=1; exit} $4 == "" && $2 != "" && fallback == "" {fallback=$2} END {if (!found && fallback != "") print fallback}')"
GRP_CPU_LIMIT="$(printf '%s\n' "$ASSOC_SNAPSHOT" | awk -F'|' -v part="$PARTITION" '$4 == part && $5 ~ /^[0-9]+$/ {print $5; found=1; exit} $4 == "" && $5 ~ /^[0-9]+$/ && fallback == "" {fallback=$5} END {if (!found && fallback != "") print fallback}')"
MAX_SUBMIT_LIMIT="$(printf '%s\n' "$ASSOC_SNAPSHOT" | awk -F'|' -v part="$PARTITION" '$4 == part && $6 ~ /^[0-9]+$/ {print $6; found=1; exit} $4 == "" && $6 ~ /^[0-9]+$/ && fallback == "" {fallback=$6} END {if (!found && fallback != "") print fallback}')"
[[ "$ASSOC_ACCOUNT" =~ ^[A-Za-z0-9_.-]+$ && "$GRP_CPU_LIMIT" =~ ^[1-9][0-9]*$ && "$MAX_SUBMIT_LIMIT" =~ ^[1-9][0-9]*$ ]] || { echo "Cannot determine account GrpCPU/MaxSubmit" >&2; exit 2; }
(( GRP_CPU_LIMIT >= 96 )) || { echo "Account cannot admit a compute node" >&2; exit 2; }
CURRENT_SUBMITTED="$(squeue -h -r -u "$REMOTE_USER" -o '%i' | awk 'END {print NR+0}')"
CURRENT_ACCOUNT_CPUS="$(squeue -h -r -A "$ASSOC_ACCOUNT" -t RUNNING -o '%C' | awk '{sum += $1} END {print sum+0}')"
REQUIRED_SLOTS=$((CHUNK_COUNT + 4))
(( CURRENT_SUBMITTED + REQUIRED_SLOTS <= MAX_SUBMIT_LIMIT )) || { echo "Submission exceeds MaxSubmit" >&2; exit 2; }
AVAILABLE_CPUS=$((GRP_CPU_LIMIT - CURRENT_ACCOUNT_CPUS))
(( AVAILABLE_CPUS >= 96 )) || { echo "Current account CPU use leaves no full-node compute capacity" >&2; exit 2; }
MAX_ACTIVE=$((AVAILABLE_CPUS / 96))
(( MAX_ACTIVE > CHUNK_COUNT )) && MAX_ACTIVE="$CHUNK_COUNT"
if [[ -n "${FNOC_MAX_ACTIVE:-}" ]]; then
    [[ "$FNOC_MAX_ACTIVE" =~ ^[1-9][0-9]*$ ]] || exit 2
    (( FNOC_MAX_ACTIVE <= MAX_ACTIVE )) || { echo "FNOC_MAX_ACTIVE exceeds account headroom" >&2; exit 2; }
    MAX_ACTIVE="$FNOC_MAX_ACTIVE"
fi
PYTHON="$ROOT/.conda-env/bin/python"
[[ -x "$PYTHON" ]] || exit 2
[[ "$(realpath -m "$PYTHON")" == "$ROOT/"* ]] || { echo "Python environment escapes authorized root" >&2; exit 2; }
SCRIPT="$ROOT/experiments/free_npi_on_screening_continuations/slurm"
POST="$SCRIPT/postprocess.sbatch"
COMPUTE="$SCRIPT/compute.sbatch"
LOG="$ROOT/logs/free_npi_on_screening_continuations/$VERSION/slurm"
RECEIPT="$ROOT/logs/free_npi_on_screening_continuations/$VERSION/submission_$(date -u +%Y%m%dT%H%M%SZ).txt"
for target in "$LOG" "$RECEIPT" "$ROOT/outputs/free_npi_on_screening_continuations/$VERSION/cells"; do
    resolved="$(realpath -m "$target")"
    [[ "$resolved" == "$ROOT/"* ]] || { echo "Write path escapes authorized root: $resolved" >&2; exit 2; }
done
mkdir -p "$LOG"
PYTHONDONTWRITEBYTECODE=1 "$PYTHON" -B -c 'import sys; from experiments.free_npi_on_screening_continuations.configuration import load_settings; from experiments.free_npi_on_screening_continuations.run import verify_source_inventory; s=load_settings(sys.argv[1]); verify_source_inventory(s); print("config_sha256=" + s.config_sha256); print("code_sha256=" + s.code_sha256); print("source_summary_sha256=" + s.source_summary_sha256); print("source_cell_count=303")' "$VERSION" > "$RECEIPT"
{
    printf 'submitted_at_utc=%s\nversion=%s\nroot=%s\nchunk_count=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$VERSION" "$ROOT" "$CHUNK_COUNT"
    printf 'partition=%s\naccount=%s\ngrp_cpu=%s\nmax_submit=%s\ncurrent_account_cpu=%s\ncurrent_submitted=%s\nmax_active=%s\n' "$PARTITION" "$ASSOC_ACCOUNT" "$GRP_CPU_LIMIT" "$MAX_SUBMIT_LIMIT" "$CURRENT_ACCOUNT_CPUS" "$CURRENT_SUBMITTED" "$MAX_ACTIVE"
    printf 'estimated_max_nodes=%s\nestimated_max_cpu=%s\n' "$MAX_ACTIVE" "$((96 * MAX_ACTIVE))"
    printf 'requested_critical_path_hours_upper_bound=28\nrequested_node_hours_upper_bound=%s\nrequested_cpu_hours_upper_bound=%s\n' "$((12 * CHUNK_COUNT + 16))" "$((96 * 12 * CHUNK_COUNT + 128))"
    printf 'output=%s\nlogs=%s\n' "$ROOT/outputs/free_npi_on_screening_continuations/$VERSION" "$LOG"
} >> "$RECEIPT"
reuse_id="$(sbatch --parsable --partition="$PARTITION" --account="$ASSOC_ACCOUNT" --job-name="fnoc-$VERSION-reuse" --output="$LOG/reuse_%j.out" --error="$LOG/reuse_%j.err" --export="ALL,FNOC_VERSION=$VERSION,FNOC_STAGE=reuse" "$POST")"
printf 'reuse_job_id=%s\n' "$reuse_id" >> "$RECEIPT"
compute_id="$(sbatch --parsable --partition="$PARTITION" --account="$ASSOC_ACCOUNT" --array="0-$((CHUNK_COUNT - 1))%$MAX_ACTIVE" --dependency="afterok:$reuse_id" --kill-on-invalid-dep=yes --job-name="fnoc-$VERSION-compute" --output="$LOG/compute_%A_%a.out" --error="$LOG/compute_%A_%a.err" --export="ALL,FNOC_VERSION=$VERSION,FNOC_CHUNK_COUNT=$CHUNK_COUNT" "$COMPUTE")"
printf 'compute_job_id=%s\ncompute_dependency=afterok:%s\n' "$compute_id" "$reuse_id" >> "$RECEIPT"
cells_id="$(sbatch --parsable --partition="$PARTITION" --account="$ASSOC_ACCOUNT" --dependency="afterok:$compute_id" --kill-on-invalid-dep=yes --job-name="fnoc-$VERSION-cells" --output="$LOG/cells_%j.out" --error="$LOG/cells_%j.err" --export="ALL,FNOC_VERSION=$VERSION,FNOC_STAGE=validate-cells" "$POST")"
printf 'cells_validation_job_id=%s\ncells_dependency=afterok:%s\n' "$cells_id" "$compute_id" >> "$RECEIPT"
aggregate_id="$(sbatch --parsable --partition="$PARTITION" --account="$ASSOC_ACCOUNT" --dependency="afterok:$cells_id" --kill-on-invalid-dep=yes --job-name="fnoc-$VERSION-aggregate" --output="$LOG/aggregate_%j.out" --error="$LOG/aggregate_%j.err" --export="ALL,FNOC_VERSION=$VERSION,FNOC_STAGE=aggregate" "$POST")"
printf 'aggregate_job_id=%s\naggregate_dependency=afterok:%s\n' "$aggregate_id" "$cells_id" >> "$RECEIPT"
final_id="$(sbatch --parsable --partition="$PARTITION" --account="$ASSOC_ACCOUNT" --dependency="afterok:$aggregate_id" --kill-on-invalid-dep=yes --job-name="fnoc-$VERSION-final" --output="$LOG/final_%j.out" --error="$LOG/final_%j.err" --export="ALL,FNOC_VERSION=$VERSION,FNOC_STAGE=validate-aggregate" "$POST")"
printf 'aggregate_validation_job_id=%s\nfinal_dependency=afterok:%s\n' "$final_id" "$aggregate_id" >> "$RECEIPT"
snapshot="$(squeue -h -j "$reuse_id,$compute_id,$cells_id,$aggregate_id,$final_id" -o '%i|%T|%R')"
printf 'scheduler_acceptance_snapshot:\n%s\n' "$snapshot" >> "$RECEIPT"
printf '%s\n' "version=$VERSION reuse=$reuse_id compute=$compute_id cells=$cells_id aggregate=$aggregate_id final=$final_id receipt=$RECEIPT"
