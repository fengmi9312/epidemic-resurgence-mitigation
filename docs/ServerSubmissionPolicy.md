# Server Submission and Monitoring Policy

This file is the mandatory operating policy for submitting, monitoring, and
completing project workloads on the authorized BSCC target. It supplements the
filesystem and SLURM safety rules in `AGENTS.md`; where both apply, the stricter
rule wins.

## Scope and default behavior

This policy applies to every remote `sbatch` submission, including scientific
cells, QC, validation, aggregation, and other scheduled project work.

The default lifecycle is:

1. validate the deployment and all remote write paths;
2. construct the complete scheduler-resident dependency chain;
3. submit every currently knowable job with explicit dependencies;
4. verify once that the scheduler accepted the jobs and dependencies;
5. report the job IDs, dependency graph, estimates, and log paths;
6. end the active Codex turn instead of continuously polling.

An interactive Codex turn must not remain open solely to call `squeue`, `sacct`,
or inspect unchanged logs. If the user explicitly requires automatic completion
and local synchronization, use a supported background wake/monitor mechanism.
If no such mechanism is available, return the job IDs and ask the user to resume
the task later. Do not substitute foreground busy-waiting.

## 1. Define the terminal outcome before submission

Before calling `sbatch`, state which outcome has been requested:

- **submit only**: accepted scheduler jobs and a handoff record;
- **remote completion**: terminal scheduler states plus remote validation;
- **end-to-end completion**: remote validation, aggregation, synchronization to
  the matching local paths, and local verification.

Submitting a job is not the same as completing an experiment. Conversely,
end-to-end completion does not justify continuous foreground monitoring.

## 2. Mandatory pre-submission gate

Complete all applicable checks before submission:

- Confirm the sole authorized target and resolve every remote write destination
  with `realpath -m` as required by `AGENTS.md`.
- Confirm the working directory, stdout, stderr, cache, temporary, checkpoint,
  and output paths are beneath the authorized remote project root.
- Inspect the active partition, account limits, current queue, node shape, and
  requested resources. Do not assume a previously active partition remains
  active.
- Verify the project-local environment and the deployed runtime manifest or
  equivalent immutable code/configuration digest.
- Immediately before preflight, deploy the current local working tree with
  `sync_to_server.ps1`. Its queue guard, per-target path validation, dry-run,
  and post-transfer dry-run must all succeed. Periodic background code
  synchronization is currently paused and must not be reactivated unless the
  user requests it; even when enabled in the future, it would not replace this
  one-time submission check.
- Run only bounded checks appropriate to the scale: shell syntax, imports,
  focused pytest, a single explicit cell, manifest validation, or a purpose-built
  coordinate validator.
- Estimate wall time, maximum simultaneous nodes, node-hours, output count and
  size, and shared-filesystem pressure. State whether the estimate is measured,
  extrapolated, or an upper bound.
- Make each job restartable or idempotent. Completed atomic outputs must be
  reusable without recomputing an entire stage.
- Draw the stage dependency graph and identify which stages can run concurrently.
- Set explicit CPU, memory, wall-time, partition, job-name, working-directory,
  stdout, and stderr directives. Numerical libraries must not create nested
  threads beyond the allocation.

Do not submit a production job while a required path, dependency, resource
request, or completion gate is unresolved.

### Add only new joint files while sequential runs

For the explicitly authorized `v4_targeted` follow-up, the ordinary
`sync_to_server.ps1 -AdditiveManifest <request.json>` entry point permits a
narrow addition while the known sequential chain is active. The request contains
only exact path/byte/SHA256 records for new allowlisted v4 modules, configuration,
manifest, plan and targeted plotter. It cannot include old experiment code,
shared modules, documentation or existing result data. Every already present
destination must match exactly and is left untouched; conflicting bytes stop
before any overwrite. No deletion is supported.

The helper verifies the running sequential manifest, config, source recipe and
all pinned code locally and remotely, requires every visible queued job to
belong to that frozen released chain, checks every remote destination with
`realpath -m`, previews the transfer and verifies it afterward. Its upload archive
and publication temporaries have a new deployment owner inside the project.
Publication uses exclusive creation/hard linking, with exact hashes checked
again; a failed or unknown operation is recorded and not automatically retried.
A matching existing file is not rewritten. This is limited authorization for
additions, not permission to update running scientific code or bypass a manifest
mismatch. The usual whole-tree synchronization and its active-queue rejection
remain unchanged for all other invocations.

New joint submission uses an exclusive claim and a complete held chain:
preflight -> 13 grouped compute allocations -> validate-cells -> aggregate ->
validate-aggregate (17 scheduler tasks for 36 scientific combinations). Actual
resource/headroom snapshots and all 17 task IDs, CPU/memory/time requests,
dependencies, identities and log paths must pass before releasing preflight.
A partial/ambiguous submission or release stops without retry, requeue or cancel;
inspect its receipt instead of invoking the submitter again.

## 3. Large-DAG and dry-run rule

Do not use a full Snakemake dry-run that expands or stats tens of thousands of
cell files on shared storage. Any future large formal result tree must be
checked with a dedicated bounded validator rather than by constructing the
complete cell DAG.

Do not perform production-scale file-tree scans in a foreground SSH command or
on a login node. Large QC, validation, hashing, aggregation, and integrity scans
must use their bounded SLURM launcher with explicit CPU, memory, time, log, and
temporary-path ownership.

A dry-run is allowed only when its target set is intentionally bounded and its
expected cost has been established. A dry-run must have a finite time limit and
must be reported as workflow inspection time, never as scientific computation.
An unexpectedly slow dry-run is a workflow-design signal; do not launch a
duplicate dry-run or silently extend it.

## 4. Submit a scheduler-resident dependency chain

Use scheduler dependencies such as `--dependency=afterok:<job_ids>` so that
known stage transitions do not depend on a live ParaCloud session or an active
Codex turn. Capture IDs with `sbatch --parsable` and record the exact dependency
edges.

The active remote `first_opt_dynamics/v2` workflow has this fixed dependency
chain:

```text
fixed compute array[0-19]
    -> hard fixed validation
    -> continuation compute array[0-19]
    -> hard continuation validation
    -> aggregate
    -> aggregate validation
```

The two compute arrays use
`experiments/first_opt_dynamics/slurm/compute.sbatch`; each array element owns
one full `v6_384` node, one task, 96 CPU cores, and `--mem=375G`. The four
serial gates use `experiments/first_opt_dynamics/slurm/postprocess.sbatch`.
Set `FIRST_OPT_STAGE` explicitly for every submission and set the compute chunk
count to 20. Set `FIRST_OPT_RUN_VERSION=v2` and
`FIRST_OPT_CONFIG=config/experiments/first_opt_dynamics_v2.json` on every node,
and explicitly override scheduler stdout/stderr into
`logs/first_opt_dynamics/v2/slurm/`. Submit all six graph nodes (two arrays and
four serial jobs) in the same handoff with captured `afterok` edges. Every
dependent submission must also set `--kill-on-invalid-dep=yes`, so a failed hard
gate cannot strand an impossible descendant in the account submission quota.
The stage validators and aggregate validator are hard gates: each must exit
nonzero on any incomplete coordinate, schema/provenance mismatch,
numerical/scientific failure, or invalid aggregate. Do not insert a warning-only
diagnostic in place of these gates.

The failed `first_opt_dynamics/v1` attempt is retained as immutable diagnostic
evidence and is not resumed or overwritten by the v2 workflow.

The independent `second_wave_dynamics/v1` study remains a local 303-cell
contract and is not substituted for, consumed by, or deleted by this remote
workflow.

The independent `second_opt_dynamics/v1` remote workflow has this fixed
dependency chain:

```text
second-opt compute array[0-19]
    -> hard cell validation
    -> aggregate
    -> aggregate validation
```

The compute array uses
`experiments/second_opt_dynamics/slurm/compute.sbatch` with at most all 20
elements active at once. Each element owns one exclusive `v6_384` node, one
task, 96 CPU cores, and `--mem=375G`, so the full array uses the current
1,920-CPU account allowance without oversubscription. The hard cell validator
uses the same one-node, 96-CPU, 375-GiB allocation. Aggregation and aggregate
validation each use one node, one task, 8 CPU cores, and 64 GiB. Every
submission must still re-confirm that `v6_384` is active and these requests fit
the current account limits.

All three serial stages use
`experiments/second_opt_dynamics/slurm/postprocess.sbatch`. Set
`SECOND_OPT_RUN_VERSION=v1` and
`SECOND_OPT_CONFIG=config/experiments/second_opt_dynamics_v1.json` on every
node. Set `SECOND_OPT_STAGE=second_opt`, `cells-validation`, `aggregate`, or
`aggregate-validation` for the corresponding stage; the compute array must
also set `SECOND_OPT_CHUNK_COUNT=20` and `SECOND_OPT_BLOCK_SIZE=1`. Pin
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, and
`NUMEXPR_NUM_THREADS` to one. Explicitly route scheduler output and error files
to `logs/second_opt_dynamics/v1/slurm/`, and keep all scientific artifacts
beneath `outputs/second_opt_dynamics/v1/`.

Submit all four graph nodes in one handoff. Each descendant must use the
captured upstream job ID with `afterok` and set
`--kill-on-invalid-dep=yes`. Cell validation and aggregate validation are hard
gates: search-agreement diagnostics may remain declared warnings, but any hard
schema, provenance, coordinate, feasibility, replay, row-count, digest, or
content error must produce a nonzero exit and prevent downstream acceptance.

The active fixed-total screening production set contains `v5`, `v6`, and `v7`.
All use shape 3 in `q(tau) = exp[-(tau / scale)^3]`; their calibrated scales are
`2.6153859309891234`, `3.477820939284191`, and `4.198179362913628` days for
90%, 80%, and 70% unit-rate effective-infectiousness reductions. Every version
has isolated configuration, output, log, and temporary paths. Each scheduled
stage also receives job-specific XDG cache, configuration, and data directories
beneath the authorized project root, preventing concurrent profiles or array
elements from writing the same runtime cache. These disposable directories are
not scientific result trees. Earlier screening versions are archived and must
not be selected or reused.

Each active `first_opt_screening_dynamics/{v5,v6,v7}` workflow mirrors the
fixed-first continuation topology with this dependency chain:

```text
fixed screening compute array[0-(N-1)]
    -> hard fixed validation
    -> continuation screening compute array[0-(N-1)]
    -> hard continuation validation
    -> aggregate
    -> aggregate validation
```

Each compute array element owns one exclusive `v6_384` node, one task, 96 CPU
cores, and `--mem=375G`. Both arrays use the same positive configured chunk
count `N`, capped at 20 by this launcher; the submission receipt must record the
actual count. In the coordinated three-profile production handoff, `N` must be
4 for each first-opt version.
The four serial gates use the experiment's postprocessing launcher. All six
nodes must be submitted together with captured `afterok` edges and
`--kill-on-invalid-dep=yes` on every descendant. Every node must pin one version
to `config/experiments/first_opt_screening_dynamics_${RUN_VERSION}.json` and its
explicit stage. Scheduler logs belong below
`logs/first_opt_screening_dynamics/${RUN_VERSION}/slurm/`, and every scientific
artifact belongs below `outputs/first_opt_screening_dynamics/${RUN_VERSION}/`.
The fixed-stage,
continuation-stage, and aggregate validators are hard gates; a failed
coordinate, minimum-vaccination, screening-total, buffer, replay, provenance,
schema, row-count, digest, or content check must exit nonzero. A correctly
recorded restart disagreement is diagnostic rather than structural: the fixed
receipt may be `valid_with_warnings`, continuation may consume it, and the
warning must remain visible in cell QC, aggregate metadata, and final
validation.
A vaccination continuation may also pass with warning only when strict replay
proves that the recorded allocation equals every age group's susceptible-targeted
coverage bound and its `Rt` still exceeds `0.999999` at the configured 90%
efficacy. The receipt must retain `vaccination_infeasible`; a missing, feasible,
or internally inconsistent bound certificate remains a hard failure.
Launch this complete graph through
`experiments/first_opt_screening_dynamics/slurm/submit.sh`; set
`FIRST_OPT_SCREENING_RUN_VERSION` to `v5`, `v6`, or `v7` and set
`FIRST_OPT_SCREENING_CHUNK_COUNT=4` for this coordinated run. The launcher
defaults to `v5` and rejects every archived version.

Each active `second_opt_screening_dynamics/{v5,v6,v7}` workflow mirrors the
fixed-total second-opt topology with this dependency chain:

```text
second-opt screening compute array[0-(N-1)]
    -> hard cell validation
    -> aggregate
    -> aggregate validation
```

Its compute array uses a configured chunk count `N` from 1 through 20. The
receipt must record `N`; the coordinated three-profile handoff uses `N=1` for
each second-opt version.
Each array element and the hard cell validator owns one exclusive `v6_384`
node, one task, 96 CPU cores, and `--mem=375G`; aggregation and aggregate
validation each use one node, one task, 8 CPU cores, and 64 GiB. All four nodes
must be submitted in one handoff with captured `afterok` edges and
`--kill-on-invalid-dep=yes` on every descendant. Every node must pin one version
to `config/experiments/second_opt_screening_dynamics_${RUN_VERSION}.json` and
its explicit stage. Scheduler logs belong below
`logs/second_opt_screening_dynamics/${RUN_VERSION}/slurm/`, and every scientific
artifact belongs below `outputs/second_opt_screening_dynamics/${RUN_VERSION}/`.
Cell and aggregate
validation are hard gates; warning-only search-agreement diagnostics do not
waive any hard coordinate, feasibility, replay, provenance, schema, row-count,
digest, or content error.
Launch this complete graph through
`experiments/second_opt_screening_dynamics/slurm/submit.sh`; its optional
positional argument selects the receipt-recorded 1–20 chunk count. Set
`SECOND_OPT_SCREENING_RUN_VERSION` to `v5`, `v6`, or `v7` and pass `1` for this
coordinated run. This launcher also defaults to `v5` and rejects every archived
version.

The independent terminal-only `screening_penalty_r0_sweep/v6` production run
has this fixed dependency chain:

```text
terminal screening-penalty compute array[0-33]
    -> hard cell validation
    -> aggregate
    -> hard aggregate validation
```

Launch the complete graph from the authorized remote project root with:

```bash
bash experiments/screening_penalty_r0_sweep/slurm/submit.sh 34
```

Production uses exactly 34 strided chunks for the 101 ordered R0 cells. The
launcher accepts 1 through 47 only for a deliberate bounded restart or revised
execution plan; the recorded chunk count and later scheduler accounting must
match. Every compute array element runs one node, one task, three CPUs, 16 GiB,
and a three-hour wall limit, using all three CPUs as worker processes and
pinning numerical-library threads to one. Each element owns indices satisfying
`r0_index modulo 34 == array_index` and writes atomic cells under
`outputs/screening_penalty_r0_sweep/v6/cells/`, with receipts under the matching
formal log tree.

Each cell may serialize only one deduplicated endpoint candidate pool, capped
at 10,000 rates. DE/SLSQP finite-difference evaluations are counted instead of
being stored as candidates; raw objective records contain their endpoint count
and SHA-256 rather than another pool copy. Best-second and best-feasible target
endpoints remain in the pool, and the final shared refinement runs after the
first-final searches. The referenced base-v6 configuration must be included in
both input and code provenance. Exceeding the candidate ceiling is a hard
compute failure.

The cell validator runs on one exclusive node, one task, 96 CPUs, 375 GiB, and
a two-hour wall limit. Aggregation uses one node, one task, one CPU, 64 GiB, and
30 minutes. Aggregate validation uses one node, one task, one CPU, 64 GiB, and
one hour. Scheduler stdout/stderr and the preflight/submission receipt belong
under `logs/screening_penalty_r0_sweep/v6/`; results belong only under
`outputs/screening_penalty_r0_sweep/v6/`. Every stage receives job-specific
temporary and XDG paths below the authorized project root.

Before the first `sbatch`, the launcher must resolve an active partition whose
node shape can admit the 96-CPU, 375-GiB hard validator. It must query the
current account, `GrpCPU`, `MaxSubmit`, current user submission count, and
current running account CPUs. For the 34-chunk production graph, the
`MaxSubmit` gate requires room for 37 new records: 34 array elements and three
serial jobs. The maximum active compute count is
`min(34, floor((GrpCPU - currently_running_account_cpus) / 3))`; an explicit
`SCREENING_PENALTY_SWEEP_MAX_ACTIVE` may only reduce that value. Submission is
refused when fewer than three account CPUs remain, `GrpCPU` cannot later admit
the 96-CPU validator, any path escapes the authorized root, any source/config
digest cannot be recorded, or the complete 37-record graph would exceed
`MaxSubmit`.

Submit all four graph nodes in one handoff. Capture IDs with `sbatch --parsable`,
connect every edge with `afterok`, and set `--kill-on-invalid-dep=yes` on all
three descendants. The launcher must perform exactly one bounded `squeue`
acceptance check and preserve the snapshot and dependency edges in its
submission receipt. Cell validation must report all 101 cells and zero hard
errors before aggregation. Aggregate validation must require exactly 6,363
policy/summary rows, 25,452 policy-by-penalty rows, and 101,808
policy-by-phase-by-age rows, with compatible provenance, schemas, hashes,
feasibility, loss caps, terminal replay, and scientific calculations. A
`valid_with_warnings` receipt may pass only with zero errors; warnings never
waive these hard conditions.

The submission receipt reports a 6.5-hour requested critical-path upper bound
and a 66-minute typical compute-array estimate. Requested upper bounds for 34
chunks are 105.5 node-hours and 499.5 CPU-hours. These are planning bounds from
SLURM limits, not measured accounting; the final report must replace them with
`sacct` values and separate queue, compute, validation/aggregation, sync, and
calendar time as required below.

Submit the six fixed-total screening DAGs in one handoff with these commands:

```bash
FIRST_OPT_SCREENING_RUN_VERSION=v5 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v5 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
FIRST_OPT_SCREENING_RUN_VERSION=v6 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v6 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
FIRST_OPT_SCREENING_RUN_VERSION=v7 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v7 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
```

The three first-opt DAGs use 36 submission slots and the three second-opt DAGs
use 12, for 48 total. Their arrays can activate at most 15 exclusive nodes and
1,440 CPU cores concurrently. This fits the checked `MaxSubmit=50` and
`GrpCPU=1920` limits while leaving two submission slots and 480 CPU cores of
headroom. Recheck both limits and the active partition immediately before
submission; if either changed, revise the chunk plan before calling `sbatch`.

Independent jobs should be submitted concurrently within the account limit.
Dependent jobs should normally be submitted immediately in a pending
dependency state, rather than submitted manually hours later. A dependency may
be left for later only when its command or scientific parameters genuinely
depend on reviewing an upstream result; record that decision in the handoff.

The submission record under the owning experiment log tree must include:

- submission timestamp and remote project root;
- job and array IDs, job names, dependency edges, and requested resources;
- command or launcher path and relevant configuration/version;
- code/configuration manifest digest;
- expected outputs and acceptance gate;
- estimated wall time and node-hours;
- whether automatic follow-up and local synchronization were requested.

Do not submit a duplicate merely because a job has not produced recent stdout.
Inspect its scheduler state, resource use, and logs first.

### Independent age-contact time-evolution grid

The `age_contact_scale_rebound/dynamics_v1` extension independently evolves
both phases at all 10,201 coordinates. Its scheduler-resident chain is:

```text
bounded convergence/seed preflight
    -> dynamics compute array
    -> hard cell validation
    -> aggregate
    -> hard aggregate validation
```

After the mandatory current-worktree deployment, launch the chain with
`.conda-env/bin/python -B experiments/age_contact_scale_rebound/slurm/submit_dynamics.py
--seconds-per-cell VALUE` from the authorized root. `VALUE` is the measured
local representative-pair timing used only for a labeled planning estimate.
The default array has eight chunks, 24 worker CPUs and 64 GiB per element,
with a four-hour limit. The preflight uses one CPU and 8 GiB with a one-hour
limit; the other serial gates use two CPUs and 8 GiB, each with a 30-minute limit. The launcher resolves
an active suitable partition, rechecks account limits, captures all five IDs,
pins scientific provenance, and records exactly one acceptance snapshot.
Every descendant uses `afterok` and `--kill-on-invalid-dep=yes`.

Results and logs are isolated under `outputs/age_contact_scale_rebound/dynamics_v1/`
and `logs/age_contact_scale_rebound/dynamics_v1/`. Runtime caches and temporary
directories are job-specific beneath that log tree. Each coordinate is an
atomic resumable file; a nonconverged coordinate fails the hard gate. Final-size
prediction differences are recorded separately and never determine the
time-evolution stopping criterion. Neither original prediction results nor
their figures are overwritten.

Use `experiments/age_contact_scale_rebound/sync_dynamics_from_server.ps1` with
the five job IDs and actual chunk count only after all serial jobs and array
elements are `COMPLETED` with exit `0:0` and final validation reports zero errors.
It checks provenance, previews the transfer, pulls only the matching output/log
subtrees (excluding runtime caches), and runs local `validate-aggregate
--check-only`. Then run `analysis_pipeline.scripts.plot_age_contact_scale_dynamics`;
its two `_dynamics.png` figures retain the prediction figures' canvas sizes.
Use a local background wake for the requested automatic synchronization and
plotting; do not wait in a foreground polling loop.

### Full-space screening susceptibility scan

The user-authorized v6/R0=3 full-space scan uses the existing forward model on
all104,060,401 one-percent-grid configurations. Its independent output/log owner
is `screening_boundary_grid/v6_r0_3_full_space_v1/`. Submit the entire held graph
through `experiments.screening_boundary_grid.full_space_submit`:
`preflight -> compute array -> hard validation -> aggregate -> hard aggregate validation`.
The launcher reads active partition/node shape and direct user-association
headroom, caps concurrency at20 allocations with up to96 workers each, and
checks every accepted task, dependency, CPU, memory, time and owned log path
before releasing preflight. Ordinary guarded worktree deployment remains mandatory.
The101 atomic prefixes prevent per-point filesystem pressure. Gates require
complete coordinates, finite physical states, strict replay and matching hashes.
After all physical tasks pass accounting and both scientific gates have zero
errors, the serial existing-client helper may synchronize this run's output/log
trees, verify all local digests and render the requested tmp figures. Its bounded
local background watch is task-specific; no recurring app automation is created.
Preserve earlier results and failures, and do not retry, requeue or cancel on a
connection or scientific failure without diagnosis. Record actual physical-task
CPU/node hours and separate scientific, validation, synchronization and plotting time.

The v6 penalty tolerance extension uses the owner
`screening_boundary_grid/v6_penalty_tolerances_v1/` and the same five-stage held
dependency graph. It evaluates the complete 1%-step grid at $R_0=3$ and $R_0=9$.
The $R_0=9$ solve supplies both objective-specific tolerance sets. Submit only
from the exact accepted reference manifest and new run owner.

Before submission, use `sync_to_server.ps1 -AdditiveManifest` with that run's
deployment request. Its scope lists the three new remote entry files and
scientific manifest. The existing additive helper requires an empty user
queue and byte equality of all reused runtime and input files from the
previous full-space scan. The transfer preview, exact resolved destinations,
exclusive publication and post-transfer verification apply to every addition.
Scientific preflight replays the accepted reference policies on the server.

Completion requires every physical allocation to finish with `0:0` and a
zero-error validation and aggregate gate. Retain full prefix scores and
eligible profiles on the server. Synchronize the three accepted eligible
aggregates, their scientific gates, and the exact job logs for the curated
tolerance plots. Record scan, validation, synchronization, plotting and
physical-allocation costs.

### Cumulative-infection closure transition refinement

The `first_opt_dynamics/v2_buffer_c_refinement_v1` owner uses the accepted
`first_opt_dynamics/v2` first states and cumulative-infection grid. Deploy
through `sync_to_server.ps1 -AdditiveManifest` using the run's deployment
request. The helper checks an empty user queue, exact resolved destinations,
byte equality of the frozen baseline and reused runtime, and exclusive
publication of the four new runtime files and the scientific manifest.

Submit the complete held graph `preflight -> priority -> scan -> audit ->
validate-cells -> aggregate -> validate`. The three arrays use currently idle
cores within the direct association limits. The priority array processes the
266 confirmed missed solutions before the rest of the grid. The receipt binds
the physical array sizes, logs, resource requests, and dependencies before
releasing preflight.

After every physical allocation completes with exit code `0:0`, check both
zero-error scientific gates, synchronize the accepted aggregate, its receipts,
and the exact scheduler streams. Keep the search and independent-audit shards
on the server. Review any nonempty job stderr before rendering the three
unsmoothed tmp heatmaps. Save actual time and allocation accounting. A bounded
task-specific local watch can complete synchronization and plotting.

### Equal-setting closure sensitivity study

The `first_opt_dynamics/v2_equal_settings` owner runs the cumulative-infections
and deaths grids with 20,402 coordinates and equal weights for school, work,
and other settings. Freeze the scientific runtime with
`experiments.closure_equal_settings.client --stage`. Preview and deploy its
`logs/first_opt_dynamics/v2_equal_settings/deployment_request.json` through
`sync_to_server.ps1 -DryRun -AdditiveManifest` and then
`sync_to_server.ps1 -AdditiveManifest`. The empty-queue guard, exact input
and runtime hashes, resolved path checks, and additive publication apply to
this owner. The runtime snapshot lives under the owner's `runtime/` directory.
If the exact receipt proves upload and post-upload byte verification succeeded
and the publication phase stopped at its pre-publication queue query, use
`-ResumeEqualClosure` with that failed receipt and the same additive manifest.
The recovery reuses the uploaded archive, checks queue and hashes again, and
records publication separately from the failed attempt.

If the local client fails at its initial remote directory change, the exact
failed command record can authorize `--recover-client-cd` after correction.
This route requires evidence that the remote submission module did not run.

Submit once with `experiments.closure_equal_settings.client --submit
PILOT_SECONDS`, using the measured continuation seconds per coordinate from
the bounded pilot. The launcher rechecks that `v6_384` is active and computes
nonexclusive array resources from available cores, node shape and direct user
association limits. The pilot extrapolation informs the wall-time request and
excludes queue time. Verify the complete held chain before releasing preflight:

```text
preflight -> fixed array -> fixed validation -> continuation array
          -> continuation validation -> aggregate -> aggregate validation
```

Use the exact released receipt for accounting and synchronization. Every
physical allocation must have `COMPLETED` and `0:0`, and fixed, continuation
and aggregate scientific validation must have zero errors. Retain the
six accepted aggregate, metadata and validation files, exact scheduler
streams and array worker receipts locally after digest and row-count checks.
Keep scientific cell shards on the server. A transfer interruption after the
scientific and scheduler checks can resume with `--resume-sync` and the exact
stored `sync_plan.json` verified against the released receipt. Review nonempty stderr before
rendering the twelve fixed-grid preview figures. Record queue and stage times,
synchronization and plotting time, and allocation CPU-hours and node-hours.
Use a bounded task-specific background watch for automatic completion. The
independent 202-coordinate `second_wave_dynamics/v1_equal_settings` companion
uses the local free closure workflow.

### Contact-weighted closure penalty study

Use `experiments.closure_penalty.client --stage` to freeze the scientific
code, configuration, contact and risk inputs, and the two existing closure
reference tables with their validation receipts. Preview and publish
`logs/closure_penalty/contact_v1/deployment_request.json` through
`sync_to_server.ps1 -DryRun -AdditiveManifest` and
`sync_to_server.ps1 -AdditiveManifest`. The immutable runtime belongs under
`logs/closure_penalty/contact_v1/runtime/`. The deployment checks the empty
queue, exact hashes, and resolved paths, and publishes only the declared new
files.

Use `experiments.closure_penalty.client --submit` once. Recheck the active
partition, available nodes and cores, and association task and CPU limits.
Inspect the allocation shapes, output streams, and complete held chain before
releasing preflight:

```text
preflight -> scan array -> scan-aggregate -> sweep array -> sweep-aggregate -> validate
```

Preflight repeats the formal plotting total checks and runs bounded scientific
checks on the server. The initial planning estimate informs the finite resource
request. Preflight timings are measured separately. `scan-aggregate` verifies
all 2,060,602 one-percentage-point policies across $R_0=3,9$ and publishes the
four strict grid minimum candidates before the sweep freezes its references.
The sweep validates 2,020 policy records over the 101 $R_0$ values and checks
the 1%, 2%, and 5% relative post-withdrawal caps against the final references.
The last stage validates cap membership in the grids, verifies both scientific
gates, and binds the accepted artifact hashes.

Use the exact released receipt with `--receipt` for checks and `--watch` for a
bounded background handoff. Every physical allocation must report `COMPLETED`
and `0:0`, and all scientific gates must report zero errors. Transfer only
`summary.csv.gz`, `grid.npz`, `grid_candidates.json`, `scan_validation.json`,
`sweep_validation.json`, and `validation.json` to
`outputs/closure_penalty/contact_v1/`, together with the exact scheduler
stdout/stderr streams and stage receipts in `logs/closure_penalty/contact_v1/`.
If transfer stops after remote verification, resume with `--resume-sync` and
the exact `sync_plan.json` bound to that same released receipt. Verify transfer
hashes and review any nonempty scheduler stderr before rendering 12 previews
each under `figures/tmp/penalty_closure_c/` and
`figures/tmp/penalty_closure_d/`. The client selects
`--separate-boundary-slices` for that local preview stage. Raw scan and sweep shards and scratch stay on
the server. Record queue, preflight, compute, validation, aggregation, transfer,
and plotting times, plus allocated CPU-hours and node-hours.

### Sequential vaccination and contact-weighted closure

The independent `sequential_closure_transition/r0_2_v1` run uses six accepted
weighted closure v2 source files and the underlying contact and risk inputs as
read-only pins. Stage with `experiments.sequential_closure_transition.client
--stage`, then use `sync_to_server.ps1 -DryRun -AdditiveManifest` and the
matching publish command. The new deployment scope accepts the exact runtime
inventory, verifies preexisting pins and an empty account queue, and never
overwrites existing assets. All stages use the frozen snapshot.

Submit once with `experiments.sequential_closure_transition.client --submit`.
Inspect partition, current CPUs and task headroom, and accept the full held graph
before release.

```text
preflight -> compute array -> validate-cells -> aggregate -> validate-aggregate
```

Preflight replays the 202 inherited initial policies and samples the new solver.
Compute owns 20,402 cells and keeps search and audit traces in isolated shards.
Validation requires strict replay, feasible policies, fixed accepted vaccination
during stage C, distinct-start coverage, zero numerical failures, and a scaled
audit gap at most `1e-6`. Aggregation also computes the prescribed trajectories.
Only after all allocations are `COMPLETED/0:0` and both scientific checks pass
may the client synchronize the five aggregate artifacts and exact stage streams
and receipts. Recheck hashes, coordinates, and trajectory bindings locally,
review any nonempty stderr, and render ten previews under
`figures/tmp/sequential_closure_transition_r0_2/` using the client's
`--include-budget-slices` mode. Preserve all existing
screening and closure results. Record actual timing and physical allocation cost
in the release and completion records. Use the exact released receipt for
bounded checks, background follow-up and transfer recovery.

### Screening v6 initial-susceptibility ensemble

Live launchers are under `experiments/free_screening_susceptible_ensemble/`.
Completed submissions retain their original runtime paths. Verify them
against the frozen files and accepted execution manifests in their existing
log owners.

Freeze the execution inventory with `experiments.free_screening_susceptible_ensemble.free_screening_susceptible_submit
--stage-manifest`. The `free_screening_susceptible_ensemble_v1` additive scope
permits the exact isolated runtime, six input copies and execution manifest
under `logs/free_screening_susceptible_ensemble/v1/`. Use
`sync_to_server.ps1 -DryRun -AdditiveManifest` before publication with the same
request and without `-DryRun`. The helper checks an empty user queue and the
hashes of the frozen copy. Conflicts stop deployment before publication.

Verify the deployed script with `bash -n`, then submit the frozen digest once
with `experiments.free_screening_susceptible_ensemble.free_screening_susceptible_submit`. Capacity comes from the
active partition, CPU and job caps and current node headroom. The held graph is
preflight → 20 compute tasks → validate-cells → aggregate → validate-aggregate.
The compute array can use up to 96 cores per task, with one worker per core.
Preflight freezes 1,000 common susceptible vectors. Workers checkpoint private
shards and validation checks all 20,000 results before aggregation.

Require all 24 physical tasks to complete with `0:0` and both scientific gates
to pass. Use the exact released receipt for bounded checks and synchronize the
five validated aggregates and exact scheduler streams under the matching
`outputs/` and `logs/free_screening_susceptible_ensemble/v1/` owners. Verify
hashes and record elapsed time, allocated CPU-hours and node-hours. Render the
two-panel exploratory violin figure only after local verification.

The independent `free_screening_susceptible_ensemble/critical_review_v1` run
pins the accepted v1 aggregates and frozen v6 runtime. Its additive scope
`free_screening_susceptible_critical_review_v1` permits four new runtime files
and its execution manifest under the separate log owner. Use the additive
dry-run and verified publication before submitting the held five-stage chain.
Select the compute array shape from idle-node and account headroom for the 127
independent searches, normally 16 chunks with 8 workers per chunk.

Require both withdrawal-threshold branches to have search evidence and all
decisions to pass strict replay before producing the separate reviewed
aggregate. Archive rows and runtime files remain byte-identical. The local
client transfers only the five approved artifacts and exact scheduler streams
after all physical jobs and both scientific gates pass. It records local hashes,
accounting, and the before/after figure receipt using the released submission.

The `critical_review_v2` extension uses the additive scope
`free_screening_susceptible_critical_review_v2`. Verify its three runtime files
and execution manifest, the full frozen prior runtime, and both accepted input
runs. Submit the same held five-stage chain for 28 new independent searches.
Keep the prior decisions in the separate 155-case aggregate after the new
scientific gates pass. Transfer five artifacts and the exact scheduler streams,
then render the merged before/after figure from the verified local aggregates.

The v6 susceptible lower-bound ensemble uses the additive scope
`free_screening_susceptible_lower_bound_v1`. Prepare its manifest with
`experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_submit --stage-manifest`
and deploy the resulting `deployment_request.json` from the
`logs/free_screening_susceptible_ensemble/lower_bound_v1/` owner after a
successful `sync_to_server.ps1 -DryRun -AdditiveManifest` check. Check
the three runtime files, the exact reference bounds, the original frozen
v6 runtime and its scientific inputs. Use the measured pilot time and the
active partition to plan the held chain. Release the held preflight after
verifying acceptance of preflight, 20 compute tasks, cell validation,
aggregation and aggregate validation in dependency order.
The local client checks the released receipt, all 24 task exit codes and
both scientific gates. Synchronization accepts five result files and the
48 matching scheduler streams after hash verification.

The isolated lower-bound review uses the additive scope
`free_screening_susceptible_lower_bound_review_v1` under the
`free_screening_susceptible_ensemble/lower_bound_review_v1/` owner.
Verify the accepted lower-bound result and sample hashes, the 317-target
roster, and the frozen `critical_review_v1` search before release.
The held chain runs preflight, the review array, cell validation,
aggregation and aggregate validation. After the last gate, collect the
five validated result files and the exact stdout and stderr streams
recorded for the physical task roster.

## 5. Post-submission handoff and monitoring

### Independent joint vaccination and transitional-screening grid

`joint_vaccination_transition/v1` has 36 profile/R0/objective combinations,
3,636 initial-state rows and 367,236 budget coordinates. Its complete graph is
`preflight -> compute array[0-35] -> validate-cells -> aggregate -> validate-aggregate`.
Launch `experiments/joint_vaccination_transition/slurm/submit.py` with the
existing project Python after the mandatory current-worktree deployment.
The default compute element requests one node, one task, 48 CPUs, 64 GiB and
eight hours. Preflight requests 1 CPU/8 GiB/1 hour; cell validation requests
24 CPUs/64 GiB/2 hours; aggregation 4 CPUs/64 GiB/1 hour; aggregate validation
8 CPUs/64 GiB/1 hour. Recheck the active partition and account limits for all
40 submission records; array concurrency may only be reduced from the current
quota-compatible maximum. At 36 simultaneous elements the compute allocation
requests at most 1,728 CPUs. These are resource requests, not measured costs.

Each array element owns one whole combination, parallelizes its 101 initial
rows, and then refines against immutable raw neighbors. Raw/final compressed
row bundles and restart checkpoints stay under
`outputs/joint_vaccination_transition/v1/`; job-specific TMP/XDG directories,
scheduler logs and submission records stay under the corresponding root log
tree. The submission claim prevents duplicate launches and preserves partial
failure evidence. Every descendant uses `afterok` and `--kill-on-invalid-dep=yes`.

Source fingerprints pin the validated v5/v6/v7 initial states and all scientific
code/configuration/inputs. Zero-error preflight and cell replay gates precede
aggregation. The final gate must contain exactly 3,636 rows and 367,236 summary
coordinates, with checked policies, state bounds, objective-specific burdens,
budgets and digests. Search-limit/agreement diagnostics may remain warnings;
they never waive structural, physical, or numerical errors.

After all four serial jobs and all 36 array elements are `COMPLETED` with exit
`0:0`, inspect stderr and use
`experiments/joint_vaccination_transition/sync_from_server.ps1` with the five
recorded IDs and `-ChunkCount 36`. The array parent must also be successful
when it is separately present in allocation-level accounting. The synchronizer
checks source provenance and zero-error gates, previews transfers, and pulls
only the matching output/log trees, excluding runtime caches and prior local
sync receipts. It then runs local aggregate `--check-only` verification.
After this gate, run
`analysis_pipeline.script_tmp.plot_joint_vaccination_transition --dpi 240`.
All 45 images remain under `figures/tmp/joint_vaccination_transition_v1/`.
Use the requested background wake for end-to-end completion; unchanged states
remain quiet. Preserve the original experiment outputs and curated figures.

For an explicitly diagnosed recovery, select
`config/experiments/joint_vaccination_transition_v1_recovery1.json` throughout
submission, synchronization, local checking and plotting. Its independent
`v1_recovery1` output/log roots and submission claim must not overwrite the
original attempt. Complete the original jobs before changing their deployed
scientific code; preserve the original manifest and verified code snapshot.
Deploy the current worktree through the guarded synchronizer, then transfer the
pinned original-manifest wrapper and code snapshot to their identical owned log
paths with resolved-path checks and previews.

Recovery preflight audits and strictly replays old rows/checkpoint prefixes
before adoption. Original row bytes and manifest identities are retained;
newly computed rows record inherited lineage explicitly. The adoption receipt
and original manifest digest must be bound into preflight, cell validation,
aggregate metadata and final validation. Neither original success status alone
nor an unvalidated copied checkpoint authorizes reuse. Missing or invalid
scientific records are excluded from reuse and reported before recomputation.

The new complete five-stage chain still has 36 compute elements. Elements with
complete adopted work perform reuse checks; remaining elements resume only the
missing work. Recovery defaults request 24 CPUs/96 GiB/eight hours per element
and 24 CPUs/64 GiB/two hours for adoption preflight. Actual resources and timings
must be recorded; these defaults are planning allocations. Scheduler acceptance
may record a larger allocated CPU count than requested, but must still verify
the workdir, dependency, memory and complete set of records. Require every new
element and serial gate to be `COMPLETED/0:0`, with zero-error adoption and
scientific gates, before synchronizing only the recovery trees. Preserve the
failed original scheduler records and include their costs in final accounting.
Plan concurrency conservatively using the selected node's CPU count against
account headroom, rather than assuming requested worker counts equal scheduler
allocations. Distinguish requested CPU-hour limits from accepted allocation
limits and final measured accounting.

After submission:

1. perform one scheduler check to confirm acceptance, state, dependency reason,
   working directory, log paths, and resource request;
2. report all job IDs and the dependency graph to the user;
3. report the expected next transition and the command needed to inspect it;
4. end the active turn unless immediate diagnosis is required.

When automatic monitoring was explicitly requested:

- use a background wake mechanism, not an open foreground turn;
- default to intervals of at least ten minutes for multi-hour jobs, shortening
  the interval only near an evidenced completion window or during active fault
  diagnosis;
- unchanged state is normal and must not generate repetitive user messages;
- one terminal-state wake should trigger accounting, log, and output checks;
- authentication failure must not cause credential modification or job
  duplication. Existing scheduler-resident dependencies continue without the
  client connection; local follow-up waits for the user to restore login.

Read-only monitoring does not consume allocated compute-node time, but needless
polling still wastes operator and Codex time and can load login services.

## 6. Completion, failure, and synchronization

Never infer success from disappearance from `squeue`. Completion requires:

- `sacct` terminal state `COMPLETED` and exit code `0:0` for every required job;
- expected scheduler array-element counts;
- clean stderr or an explained non-fatal warning;
- the stage-specific output count, schema, provenance, and scientific gate;
- successful hard validation before production aggregation;
- aggregate checks before synchronization;
- verification of the synchronized local artifacts.

On failure, diagnose the exact failed job or array elements before resubmission.
Reuse valid atomic results and resubmit only the necessary scope. Record the new
job IDs and their relationship to the failed attempt. `scancel` still requires
an explicit user request.

If the user explicitly abandons a workflow, record `user_abandoned` separately
from scientific success or failure. Cancel only the exact authorized jobs after
checking their current identities, verify terminal scheduler evidence, and
preserve successful results, checkpoints, receipts and costs. Do not resume,
repair or resubmit that workflow, and do not invoke completion-triggered full
synchronization or plotting without a later explicit user request. A later
request for new work uses a distinct attempt, source bindings and submission
record; it never rewrites the abandoned attempt as successful. Cancellation
alone does not authorize deleting data or submitting a replacement study.
Preserve unrelated jobs and automations.

Synchronization is a separate I/O phase, not compute. Transfer only validated
subtrees to identical local paths, preserve provenance, and run the smallest
adequate local integrity check. A remote job chain cannot by itself perform a
local pull; automatic pulling therefore requires a background local wake or a
later resumed Codex turn. The explicitly authorized isolated joint v3 and
sequential restart partial previews described below are diagnostic snapshots,
not completion or changes to the full-result synchronization gate.

Code deployment and result synchronization are distinct directions.
`sync_to_server.ps1` publishes the local code tree and required inputs without
touching remote-generated artifacts. Post-completion result synchronization
pulls only validated remote output/log subtrees and must not modify local code.

For `first_opt_dynamics/v2`, the automatic result pull begins only after every
required array element and serial job is `COMPLETED` with exit code `0:0` and
the final aggregate `validation.json` is valid. Pull only the validated
`outputs/first_opt_dynamics/v2/` subtree to the identical local path, then
verify the aggregate receipt and file digests locally. Fixed and continuation
shards are resumable remote runtime artifacts, not a reason to pull a partial
study before the hard gates pass.

For `second_opt_dynamics/v1`, the automatic result pull begins only after all
20 compute-array elements and all three serial jobs are `COMPLETED` with exit
code `0:0`, cell validation reports zero hard errors, and the final
`validation.json` reports zero hard errors with status `valid` or
`valid_with_warnings`. Pull only the validated
`outputs/second_opt_dynamics/v1/` subtree to the identical local path. Locally
verify the configuration/code provenance, aggregate file digests, 30,603
summary rows, and 489,648 phase-by-age rows before reporting end-to-end
completion. Partial shards, scheduler disappearance, or warning-free search
agreement alone do not open this synchronization gate.

For each `first_opt_screening_dynamics/{v5,v6,v7}` version, automatic result
synchronization begins only after every element in both configured compute
arrays and all four serial jobs are
`COMPLETED` with exit code `0:0`, both stage-validation receipts report zero
hard errors, and the final aggregate `validation.json` is `valid` or
`valid_with_warnings`. Pull only the selected validated
`outputs/first_opt_screening_dynamics/${RUN_VERSION}/` subtree to the identical
local path. Locally verify provenance and aggregate digests, exactly 30,603
summary rows, and exactly 1,224,120 pathway-by-phase-by-age rows before
reporting end-to-end completion. Fixed or continuation shards do not open the
synchronization gate early.

For each `second_opt_screening_dynamics/{v5,v6,v7}` version, automatic result
synchronization begins only after every element in the configured compute array
and all three serial jobs are
`COMPLETED` with exit code `0:0`, cell validation reports zero hard errors, and
the final `validation.json` reports zero hard errors with status `valid` or
`valid_with_warnings`. Pull only the selected validated
`outputs/second_opt_screening_dynamics/${RUN_VERSION}/` subtree to the identical local path.
Locally verify provenance and aggregate digests, exactly 30,603 summary rows,
and exactly 489,648 pathway-by-phase-by-age rows before reporting end-to-end
completion. Partial shards or scheduler disappearance do not open this gate.

For `screening_penalty_r0_sweep/v6`, synchronization begins only after the
compute parent, every one of the production array's 34 elements, the cell
validator, aggregate job, and aggregate validator are all present in `sacct`
as `COMPLETED` with exit code `0:0`. Both `cells_validation.json` and the final
`validation.json` must report zero errors; the final status must be `valid` or
`valid_with_warnings`. It must confirm exactly 101 cells, 6,363 policies and
summary rows, 25,452 penalty-comparison rows, and 101,808 age-distribution rows.
No partial cell tree, aggregate without its gate, scheduler disappearance, or
warning alone opens this synchronization gate.

Use `experiments/screening_penalty_r0_sweep/sync_from_server.ps1` with the four
captured job IDs and `-ChunkCount 34`. The script rechecks numeric job IDs and
the exact array-element count, resolves every remote path beneath the authorized
root, validates the remote final receipt, and performs an rsync dry run before
pulling only `outputs/screening_penalty_r0_sweep/v6/` and
`logs/screening_penalty_r0_sweep/v6/` to identical local paths. After transfer,
it requires the local project environment and runs
`experiments.screening_penalty_r0_sweep.validation --stage aggregate
--check-only`; only then may it write the local synchronization receipt. Use
`-DryRun` to stop after the transfer preview. The remote scheduler chain cannot
perform this local pull by itself.
Before the dry run, the script must compare remote and local configuration,
code, and scientific-input digests and reject every reparse point along the
local output/log paths. The log mirror excludes the local `sync/` subtree so a
later synchronization cannot delete earlier local handoff receipts. Dry-run
mode must not create local result directories.

The downstream handoff is the result-only command
`.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240`.
It may run only after the synchronized local aggregate gate passes. It writes ten PNGs
under `figures/tmp/` and a source/output manifest under
`analysis_pipeline/logs/screening_penalty_r0_sweep/`; plotting is not a SLURM
stage and must not be used as evidence that remote validation succeeded.

End-to-end screening completion requires all six fixed-total DAGs to pass their
per-version gates, all six validated fixed-total trees plus the three validated
local free-screening trees to exist at identical local paths, and every local
receipt/digest/count check to pass. Only then render the three
`free_closure_screening_v{5,6,7}_final_states_vs_r0.png` composites and the nine
`first_opt_screening_dynamics_v{5,6,7}_{objective}_heatmaps.png` figures. The
archived formal figures do not satisfy this completion condition.

## 7. Mandatory time and cost report

The final report must separate the following quantities instead of presenting a
single ambiguous duration:

- scheduler queue time;
- active scientific-computation critical-path wall time;
- first-submit-to-last-compute calendar elapsed time;
- QC, hard-validation, and aggregation time;
- dry-run or workflow-inspection time;
- synchronization time;
- total node-hours and CPU-hours, with the calculation method stated.

Concurrent job durations are not added when reporting critical-path wall time.
They are added when reporting node-hours. Estimates and lower or upper bounds
must be labeled; use `sacct` for the final exact accounting whenever available.

## 8. Submission checklist

Before declaring a submission complete, answer all of these with **yes**:

- Are all remote write paths resolved and inside the authorized root?
- Are code, configuration, inputs, environment, and manifest verified?
- Is the active partition confirmed and is the resource request within quota?
- Is the complete dependency graph submitted with captured job IDs?
- Are large result trees protected from a full-DAG dry-run?
- Are logs, outputs, caches, and temporary files in their owning directories?
- Is the submission record written under repository-root `logs/`?
- Was scheduler acceptance checked exactly once before handoff?
- Were the job IDs, estimates, acceptance gates, and follow-up mode reported?
- Has the active turn ended rather than entering continuous polling?

Any deliberate exception must be explained to the user before submission and
recorded with the submission metadata.

## Validation-only revision after successful joint-grid computation

A diagnosed validator-only defect may use a separate explicit validation
revision. This is a postprocessing retry, not a new scientific run. Preserve
the original generation manifest, prepared states, adopted-record ledger,
raw/final row bytes, failed gates and submission receipts. Snapshot every
modified original code file against its generation hash before editing.
The revision ledger must pin each approved old/new validation or postprocessing
file, new execution files, original generation digest, failed-gate digest and
preflight/prepared/adoption digests. Unlisted changes and all changes to model,
optimizer, inputs or scientific configuration remain hard failures.

Only postprocessing and local checking may explicitly select this ledger;
compute, preflight and benchmark must reject it. Write revised gates and
aggregates under `outputs/joint_vaccination_transition/v1_recovery1/validation_revisions/r1/`
and retry receipts/logs under the matching log subtree. The old failed gate
must not be overwritten or reclassified as successful.

Use the mandatory guarded current-worktree deployment and validate every remote
write path before preparing the ledger or submitting the independent
`validate-cells -> aggregate -> validate-aggregate` chain. Verify active
partition, account capacity, explicit resources, all dependency edges and one
acceptance snapshot. Keep an independent duplicate-submission claim and receipt.
Verify the original preflight and all 36 compute elements are `COMPLETED/0:0`;
do not repeat their computation. All three new serial jobs must be
`COMPLETED/0:0`, all revised hard gates must report zero errors, and original
adoption/preflight gates must remain valid before result synchronization.

Revision-aware synchronization and temporary plotting must check both the
unchanged generation identity and the exact validation-revision identity.
Local check-only validation is mandatory. Preserve finite-search warnings and
include both failed validation and replacement stages in final accounting.
No failed gate may be waived based on the diagnosed cause or on sample replay.

## Joint follow-up with preserved v3 history

The active joint follow-up is the separately authorized `v4_targeted` attempt.
It restarts missing chunks 0/3/6 from accepted v2 seeds and refines selected
allocation-jump regions in the 33 successful v3 chunks (31 original chunks plus
c1 replacements 9/15). The original `v3_refinement` attempt remains
`user_abandoned`: preserve all successful and partial rows, checkpoints,
claims, receipts, cancellation evidence, logs and existing figures unchanged.
Its old jobs are not resumed or relabelled, and it has no accepted full36 result.

The frozen metadata plan is
`config/experiments/joint_vaccination_transition_v4_targeted.plan_v2.json`.
It selects 20,506 numerical cells from saved policy jumps of at least 0.2,
a one-step orthogonal halo, and the explicitly reviewed bands in chunks 12/16.
Missing chunks have 12,964 numerical cells by the saved vaccine threshold;
preflight verifies their restart mask against accepted v2. These are scope
counts, not runtime estimates or proof that every selected cell is erroneous.
New outputs and logs belong only to `joint_vaccination_transition/v4_targeted`
under the existing roots. Optimization keeps the scientific objective and
original incumbents; no smoothing or visual policy selection is permitted.
Full cell and aggregate acceptance is required before full synchronization and
new temporary figures. The new chain is accepted and released:
`38517402 -> 38517403[0-12]%13 -> 38517404 -> 38517405 -> 38517406`,
17 scheduler tasks covering 36 scientific combinations. Release was recorded at
2026-11-02 20:15:31 UTC (November 3, 04:15:31 Asia/Shanghai), after all 17 tasks
passed acceptance checks. Computation and scientific acceptance are not yet
complete; there is no measured completion ETA. Never submit or release it again.
The running sequential `v2_restart` chain and its frozen inputs remain unchanged.

## Sequential vaccination-first restart (`v2_restart`)

The user's 2026-11-04 request to repair failed chunks0/12 authorizes the narrow
[SequentialRepairPair.md](SequentialRepairPair.md) supplement. Its six-task
chain and explicit33-original/repaired24/two-new-repairs mapping are the final
completion route for this continuation. All42 required physical tasks and
mixed scientific gates must succeed. Existing failed0/12/24 and old cancelled
post-stages keep their real states. Ordinary additive deployment accepts only
the exact named new files and provenance records, protects all predecessor pins,
and permits no conflicting overwrite. Read and hash this policy and the new
manifest-pinned supplement before submission. The pinned
[SequentialRepair24.md](SequentialRepair24.md), prior manifests, code and outputs
stay unchanged; the old40-task and repair24 41-task acceptance routes are not
substitutes for the current mapping. Automatic monitoring remains paused at the
user's request; new repair authorization does not resume it.

The separately authorized chunk16 visual-patch follow-up is governed by
[SequentialRepair16Spots.md](SequentialRepair16Spots.md). It is additive to, not
a replacement for, the active chunk0/12 chain. It authenticates successful
original chunk16 (`v6`, R0=5, deaths), preserves accepted B byte-for-byte and
owns exactly the 552-cell rectangle initial44–66 by budget13–36. Neighbor
policies may only supply search starts. Death burden is the only selection
objective; smoothing, visual ranking and secondary selection are forbidden. A
changed cell must beat the original fresh strict scaled death score by more than
`1e-10`, and an independent non-adopting audit must retain the `1e-6` gap gate
and zero numerical failures.

Submit its complete held graph in one handoff:

```text
preflight[1] -> strong-search[12] -> freeze-search[1]
             -> synchronous-propagation[12] -> freeze-propagation[1]
             -> independent-audit[12] -> hard-validation[1]
```

This is40 physical tasks. Each array element owns exactly46 cells and requests
48 CPUs/180 GiB; each array is throttled at12, for552 concurrent cell workers
inside a576-CPU allocation. The submitter must count all existing tasks plus40 against the
observed direct `MaxSubmit`, add576 to current running CPUs for the direct CPU
headroom check, verify all array indices/resources/paths/dependencies while the
preflight is held, and release preflight only after complete acceptance. The
48/24/36-hour search/propagation/audit limits are finite ceilings, not ETAs.
Never repeat an ambiguous or claimed deployment, submission or release, and do
not cancel/requeue automatically. The isolated accepted chunk can replace
original chunk16 only through a later explicit mixed-source validation contract.

The user has authorized a fresh sequential computation, remote completion, local
synchronization and temporary figures. This supersedes the unsubmitted sequential
v1 release/preparation workflow. Its packed48_r2 release records, 148 separate
scientific stage claims, 197 bootstrap guards, cgroup-v2 controller requirement,
and global platform-visibility proof are retired prerequisites for this restart.
Preserve those records and all old scientific results; do not modify them to
represent approval or execution of the new run. General filesystem, deployment,
SLURM, accounting and scientific validation rules in this policy still apply.

The active configuration is
`config/experiments/sequential_vaccination_transition_v2_restart.json`.
The entry point is `experiments.sequential_vaccination_transition.simple_run`,
with stages `preflight`, `compute`, `validate-cells`, `aggregate`, and
`validate-aggregate`. It uses new isolated output/log owners under
`{outputs,logs}/sequential_vaccination_transition/v2_restart/`.

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

Submit all five dependency stages (40 scheduler tasks including the array) in
one handoff. Use captured `afterok` dependencies and `--kill-on-invalid-dep=yes`
on every descendant. Compute array indices 0 through 35 each own a complete
101 by 101 profile/R0/objective grid. Within a compute task, B searches and
independently audits vaccination against the no-NPI objective, freezes its
accepted vaccination allocation, then C searches and independently audits only
transitional NPI. C must not select or change B using its downstream score.

Inspect the active partition and current queue, select finite explicit CPU,
memory and wall-time requests, and verify actual scheduler acceptance of those
requests and dependencies. State estimated resource costs and their uncertainty;
full-grid runtime remains unmeasured until execution. Scheduler acceptance does
not certify scientific validity. The restart does not require proving every
inherited cluster policy or installing a custom memory controller before using
ordinary finite SLURM allocations. A rejected request must be diagnosed without
inventing acceptance, silently cancelling jobs or modifying cluster settings.

Preflight verifies source pins and code/configuration identity. Cell validation
requires all 367,236 unique coordinates across all 36 combinations, fixed-B
consistency, feasible policies, strict replay, complete expected/attempted audit
starts, zero numerical failures, and unchanged scaled-gap tolerance `1e-6`.
Warnings remain disclosed; finite search does not prove global optimality.
Aggregation and aggregate validation bind summary content and SHA256 to those
validated cells. Every scientific hard gate exits nonzero on an error.

After successful remote gates, copy only this run's outputs and logs into the
matching local paths, verify transferred hashes and rerun local validation.
Only then render the 36 unsmoothed six-panel figures under
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Plotting requires
local `validation.json` status `valid` or `valid_with_warnings`, zero errors, the exact summary hash and
complete 101 by 101 grids. Keep old results and figures unchanged. Use a supported
background monitor for completion/synchronization; do not leave a foreground
turn polling unchanged scheduler state. Record real job IDs only after submission.

### Explicitly requested sequential partial preview

The user's request to synchronize already completed combinations and view them
permits an isolated partial preview while the existing chain continues. Require
preflight and each selected array element to be individually present as
`COMPLETED/0:0` in captured accounting. Exclude every running, pending, failed or
missing element. Preserve the frozen submission and scientific manifest.

Use `experiments.sequential_vaccination_transition.partial_sync` to copy only an
explicit finite list of selected final rows, chunk records, B/C validation,
frozen B, provenance and selected logs. Retain remote/local hashes and transfer
evidence under the separate `v2_restart_partial_p1` output/log owners. Existing
path checks, finite I/O limits and stderr inspection still apply; do not modify
jobs, scientific outputs or deployed code. Detailed search and audit histories
remain remote. Local checks require complete 101-by-101 selected combinations,
fixed-B consistency, recorded complete audit starts, zero numerical failures
and unchanged `1e-6` gap thresholds.

The separate partial plotter writes unsmoothed figures only under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`, explicitly
marked partial with full validation pending. It does not fabricate global gates,
fill missing combinations or replace final figures. This exception does not
change the full 40-task completion, validation, synchronization or cost-reporting
requirements and does not authorize automatic expansion of the snapshot.

A later user-requested mixed partial preview may combine only independently
successful source owners. Pin every contributing manifest and complete release,
capture exact successful scheduler records, state the chunk-to-source mapping,
and retain failed predecessors as failures. The current p2 mapping is fixed to
33 successful original chunks plus accepted repair24; chunks 0 and 12 are
excluded. `partial_mixed_sync` may create only its isolated remote tar owner and
local `v2_restart_partial_p2` snapshot, and its plotter may write only the
matching tmp/analysis-log owners. It must not poll or mutate the active repair,
claim detailed-history transfer, or weaken the final mixed acceptance contract.

## Retained joint provenance

The retired joint scientific fingerprint is
`a030652cc616db8d27373fc4e761e7e25a2bd3411d694066f5b31df4762db0fd`.
Original, c1 and c2 claims, acceptance markers, archive evidence, stage receipts
and accounting retain their actual failed/cancelled/successful states. The
ordinary single-array synchronizer cannot accept a mixed mapping. No dedicated
mixed-job full-result gate was completed, and none is now authorized for this
abandoned run. All numerical, provenance and `1e-6` audit gates retain their
meaning; absence of full acceptance must remain explicit in future comparisons.

Preserve accepted v1/v2 data and source snapshots, the original recovery/`r1`
lineage, all successful joint output, and both completed p1 views. Existing
previews retain their original labels and receipts; do not redraw them merely
to change the abandoned run's status. A later specifically requested subset
copy would need its own explicit success mapping and isolated provenance,
without becoming full-grid synchronization or reviving computation.

### Explicitly authorized isolated partial preview

The user's request to copy already successful chunks and preview them separately
authorized the completed `v3_partial_preview_p1` before joint was abandoned.
This narrow exception permits only the 31 original elements individually
confirmed by `sacct` as `COMPLETED/0:0`, excluding 0/3/6/9/15. Do not treat the
failed original parent, a running replacement, a cancelled dependent job or
missing global validation as successful.

Use a bounded explicit allowlist of final rows, successful chunk receipts,
required source/provenance records and selected-job stdout/stderr. Preserve source identities,
remote/local SHA256 values, transfer previews, selected-job accounting and
warning explanations. Copy only into new
`outputs/joint_vaccination_transition/v3_partial_preview_p1/` and matching
`logs/` roots without overwriting earlier data. Do not copy runtime caches,
checkpoints, failed/running chunk outputs or code, and do not alter remote
scientific results or jobs. Existing path validation and connection rules apply.

Before rendering, verify every selected chunk's row hashes and provenance,
full chunk audit coverage, attempted versus expected distinct starts, zero
numerical evaluation failures and both unchanged `1e-6` gap gates. Record this
as subset verification; never manufacture or relabel a full `cells_validation`
or aggregate-validation receipt. Search warnings remain visible, and finite
search still does not prove global optimality.

The separate `plot_joint_vaccination_transition_partial_preview` entry point
reads the verified snapshot and writes only the selected six-panel figures to
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`, prominently marked
partial with full validation pending. It may not smooth allocations, fill
missing combinations, replace old figures or report a completed study. The
historical full-grid acceptance requirements were never met; this preview does
not supply them or authorize restarting the abandoned joint workflow.

The p1 copy, subset verification and rendering are complete: 3,230 files,
3,131 rows, 316,231 cells and 31 six-panel images at 3024 x 1920 pixels.
Its snapshot is `logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json`;
its explicitly partial rendering receipt is
`analysis_pipeline/logs/joint_vaccination_transition/v3_partial_preview_p1/preview_plot_receipt.json`.
All 92 baseline files (80 old images and twelve result/provenance records)
remain unchanged. The fixed p1 snapshot does not add newly completed c1
element 15. These checks do not complete the v3 scientific workflow.
