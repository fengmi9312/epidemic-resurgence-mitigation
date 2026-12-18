# Joint vaccination and transitional screening

Current authorization: `v4_targeted` restarts the three missing combinations and
refines the selected regions of the latest successful joint results. It uses a
new output/log owner and preserves the old `v3_refinement` attempt, accepted v2
sources, all partial evidence and existing figures. The independently running
sequential `v2_restart` chain is unchanged.

## Active targeted follow-up (`v4_targeted`)

`targeted_plan.py` freezes selection from saved audit metadata without running
science. The pinned plan v2 contains 20,506 targeted cells across 30 completed
chunks; the all-analytical chunks 33/34/35 are reused. Missing chunks 0/3/6 restart
all numerical cells from accepted v2 (12,964 by the saved threshold), with their
actual masks checked during preflight. The prior plan remains a historical
metadata draft: v2 corrects only the donor description to distances 1/2/4/8,
without changing any selected coordinate.

Selection uses saved policy jump >=0.2, a one-cell orthogonal halo, and the
requested regions: chunk12 `x=10..100,B=12..25`, chunk16
`x=45..80,B=15..50`. Both axes are integer percentage indices, and only
non-analytical cells are selected. These masks identify where to spend search
effort; they do not establish that all jumps are numerical errors.

`targeted.py` performs three fixed passes. The first gives every selected cell
its incumbent, orthogonal donors at distances 1/2/4/8 and distinct vaccine/NPI
crossover starts, local optimization of every distinct start, and two independent
finite differential-evolution searches followed by local polishing. The next
two passes locally refine the incumbent and four immediate neighbors. A change
must strictly lower both the recomputed objective and stored burden; ties retain
the exact incumbent. Unselected scientific cells are copied unchanged, and no
failed v3 partial becomes a seed for a missing chunk. There is no automatic
mask expansion, smoothing or appearance-based policy choice.

`targeted_run.py` owns preflight, compute, validate-cells, aggregate and
validate-aggregate. Full-grid neighbor checks, complete distinct-start local
audits, zero numerical failures, independent strict replay of all three saved
methods and scaled gap <=1e-6 remain necessary.

Cell validation uses at most eight concurrent chunk validators. With the
configured 32-CPU allocation, each chunk receives four audit workers (at most
32 audit workers in total); its parent performs strict replay before dispatching
that chunk's audit. It does not run 32 concurrent complete-grid validators.
The receipt records both concurrency values; one allocation wall limit covers
the whole validation stage. A finite failed check retains its
evidence instead of adding retries or silently expanding computation. New rows,
checkpoints, diagnostics and gates use the v4 owner; old v2/v3 sources remain
read-only. Module invocation has the form:

```text
python -m experiments.joint_vaccination_transition.targeted_run --config config/experiments/joint_vaccination_transition_v4_targeted.json --manifest <new-v4-manifest> --stage <stage> --workers <allocated-workers> [--chunk-index <index>]
```

The complete accepted release is
`logs/joint_vaccination_transition/v4_targeted/submissions/release_existing_38517402.json`,
SHA256 `e967f046a5b7a3dd4b0bc5e5ae64626c3c47275f5339e1efc0cc3c5c7a5123d7`.
Its chain is preflight 38517402 -> compute 38517403[0-12]%13 ->
validate-cells 38517404 -> aggregate 38517405 -> validate-aggregate 38517406.
Each compute allocation requests 96 CPUs, 360 GiB and 120 hours. Preflight,
aggregate and final validation each request 4 CPUs/16 GiB/2 hours; cell validation
requests 32 CPUs/120 GiB/24 hours. These are finite limits, not measured duration.
The release-time snapshot had 512 running user CPUs, leaving 1,408 of the direct
1,920-CPU cap; the new compute maximum is 1,248 CPUs. The current submitted count
was 36 including this complete 17-task chain, within the observed limit 50.
Snapshot headroom is not a reservation. No extra submission or release is needed.

The original submission receipt remains `stopped_no_retry`: Slurm printed the
preflight `%R` as `(JobHeldUser)` while the original checker expected
`JobHeldUser`. The separately reviewed administrative adapter retained the raw
snapshot, normalized only that exact field, rechecked the fresh complete chain,
manifest, direct user quota and CPU headroom, and released only 38517402 once.
No scientific code/configuration/manifest was changed, no jobs were resubmitted
or cancelled, and the old receipt stays unchanged. The complete release receipt
above is the current scheduling authority. Numerical results remain pending. Account limits and active sequential allocations constrain spare
capacity; new joint work does not cancel or change sequential jobs. Full accepted
results have a separate temporary-figure destination
`figures/tmp/joint_vaccination_transition_v4_targeted/`; keep old images intact.
Cell counts and saved cumulative chunk times do not provide a trustworthy new
completion estimate. Record new search/audit/validation, CPU and I/O costs under
the new attempt, preserving unknown values.

Deployment uses the reviewed additive manifest through `sync_to_server.ps1`:
only new allowlisted v4 files may be published while sequential runs, and its
frozen scientific inputs must match before and after. The ordinary full-tree
queue guard remains intact. The new scheduler script groups chunks as
`i,i+13,i+26 <36`, each in a fresh Python process sharing one finite allocation
wall limit. The first failed chunk stops later chunks in that group. The full
17-task dependency chain remains held until actual acceptance is checked; an
unknown submit/release outcome cannot be retried automatically.

This separate terminal-state experiment continues saved initial suppression
policies; it does not overwrite any first-opt results or curated figures.
The fixed production grid contains screening profiles `v5`, `v6`, and `v7`,
`R0=2,5,8,11`, and the three objectives `cumulative_infections`, `deaths`, and
`yll`. Initial population-weighted screening intensity and available vaccine
budget each take 101 values from zero to one in steps of 0.01: 36 combinations,
3,636 initial-state rows, and 367,236 budget coordinates.

Each initial policy is the saved on-intervention policy for its own objective,
profile, R0 and screening total. Vaccination has eight age-group allocations;
transitional screening has four age-band rates. The vaccine budget is an upper
bound on population-weighted susceptible-targeted coverage equivalents, not a
requirement to consume all supply. Vaccine efficacy and epidemiological inputs
are inherited from the matching source profile. Vaccine-protected mass remains
excluded from infections through both subsequent phases.

Joint optimization minimizes the selected eventual cumulative burden. Deaths
and YLL use their own risk weights; population shares, rather than objective
weights, determine vaccine use. The optimizer internally rescales the objective
for conditioning, but summary fields retain physical per-capita and absolute
burdens. A verified allocation at or below the available budget that prevents
renewed transmission attains the initial accumulated burden with zero
transitional NPI. An infeasible vaccination threshold never enables this shortcut.

The search combines independent differential-evolution runs, multistart local
refinement, low-intensity/threshold candidates, saved no-vaccine policies, and
budget continuation. Immutable neighboring initial-state rows supply additional
refinement candidates. Vaccination-only and sequential vaccination-then-NPI
searches provide finite-search comparators. Search disagreement and iteration
limits remain explicit diagnostics, not proof of global optimality. No secondary
minimum-screening-resource guarantee is made.

## Execution and ownership

Configuration: `config/experiments/joint_vaccination_transition_v1.json`.
Scientific outputs: `outputs/joint_vaccination_transition/v1/`.
Logs, submissions, job-local temporary/cache directories and sync receipts:
`logs/joint_vaccination_transition/v1/`.

One compute array element owns one complete profile/R0/objective combination.
It computes 101 independent initial-state rows in parallel, processes 101 budgets
within each row, then refines against immutable raw neighboring rows. Atomic
`rows_raw/` and `rows/` bundles preserve valid completed work on restart. There
are at most 7,272 row bundles, rather than one file per budget or optimizer call.

Follow [the mandatory submission policy](../../docs/ServerSubmissionPolicy.md)
and deploy the current worktree with `sync_to_server.ps1` before launching from
the authorized remote project root:

```bash
.conda-env/bin/python -B experiments/joint_vaccination_transition/slurm/submit.py --chunks 36 --workers 48 --compute-hours 8
```

The complete scheduler-resident graph is:

```text
preflight -> compute array[0-35] -> validate-cells -> aggregate -> validate-aggregate
```

The launcher checks current partition and account limits, pins source/configuration
content, reserves a submission claim, and captures all five job IDs. It refuses
duplicate launches. Do not cancel jobs or remove a claim to bypass diagnosis.
Preflight and subsequent validation are hard gates; optimizer warnings never
waive physical, provenance, completeness, or replay errors.

After all required scheduler records complete successfully and all gates report
zero errors, use the captured IDs with:

```powershell
.\experiments\joint_vaccination_transition\sync_from_server.ps1 -PreflightJobId ID -ComputeJobId ID -CellsValidationJobId ID -AggregateJobId ID -AggregateValidationJobId ID -ChunkCount 36
.\.conda-env\python.exe -B -m experiments.joint_vaccination_transition.run --stage validate-aggregate --check-only --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition --dpi 240
```

Synchronization previews the transfer, excludes runtime caches and earlier local
sync receipts, checks current local provenance, and runs local validation. It
does not pull code. The plotter produces 36 six-panel diagnostics and nine
four-R0 burden overviews under `figures/tmp/joint_vaccination_transition_v1/`.
Rendering receipts belong under `analysis_pipeline/logs/joint_vaccination_transition/`.
Infection burden uses population percentages; deaths and YLL use amounts per
100,000 population. All plots use the original signed linear contact preference.

The experiment is a final-state optimization study, not a time-evolution
simulation. Its initial policies and terminal-state assumptions remain fixed.
Report queue, computation, validation/aggregation, synchronization and allocated
CPU/node time separately; planning estimates are not measured server timings.

## Isolated recovery

Use `config/experiments/joint_vaccination_transition_v1_recovery1.json` for the
recovery. It keeps the scientific grid, seeds and search settings, and selects
separate `outputs/joint_vaccination_transition/v1_recovery1/` and
`logs/joint_vaccination_transition/v1_recovery1/` roots. Original `v1` manifests,
rows, checkpoints and submission receipts remain unchanged.

The recovery preflight checks the pinned original manifest and scientific code
snapshot, verifies unchanged epidemiological inputs and search settings, and
replays reusable policies. Adopted raw/final rows are copied byte for byte and
retain their original manifest. Adopted checkpoint prefixes are preserved under
`provenance/checkpoints/`; new computation records the inherited source and
prefix explicitly. Final rows are reused only when their raw and neighbor hashes
remain valid. `recovery_adoption.json` and the preserved original manifest are
bound into all later gates and aggregate metadata. Local verification requires
only the synchronized recovery tree, not access to the original server files.

Before deployment, preserve and verify the original scientific sources under
`logs/joint_vaccination_transition/v1/recovery_sources/original_tree/`. After
the mandatory guarded `sync_to_server.ps1` deployment, transfer this snapshot
and `logs/joint_vaccination_transition/v1/local_manifest_before_submission.json`
to their identical remote paths using the existing client, resolved authorized
destinations and transfer previews. The snapshot is evidence, not executable
replacement code. Do not replace the original submission claim.

```bash
.conda-env/bin/python -B experiments/joint_vaccination_transition/slurm/submit.py --config config/experiments/joint_vaccination_transition_v1_recovery1.json --chunks 36 --workers 24 --compute-hours 8
```

Recovery defaults request 24 CPUs and 96 GiB per compute element, and 24 CPUs,
64 GiB and two hours for the adoption preflight. These are conservative resource
requests, not measured requirements or completion estimates. The remaining hard
gates retain their explicit allocations. All 36 elements run under the new
claim: completed rows are verified and reused, and only missing work is computed.
Every new element and serial gate must finish successfully. Upward scheduler CPU
rounding is recorded separately from the worker count and does not invalidate
otherwise correct acceptance.
Concurrency planning conservatively reserves the selected node's CPU count per
element against the account limit: 96 CPUs on a 1,920-CPU idle account permits
20 active elements. Requested CPU-hour limits and accepted allocation limits
are reported separately; completed-run costs come from scheduler accounting.

```powershell
.\experiments\joint_vaccination_transition\sync_from_server.ps1 -Config config/experiments/joint_vaccination_transition_v1_recovery1.json -PreflightJobId ID -ComputeJobId ID -CellsValidationJobId ID -AggregateJobId ID -AggregateValidationJobId ID -ChunkCount 36
.\.conda-env\python.exe -B -m experiments.joint_vaccination_transition.run --config config/experiments/joint_vaccination_transition_v1_recovery1.json --stage validate-aggregate --check-only --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition --config config/experiments/joint_vaccination_transition_v1_recovery1.json --dpi 240
```

Only the validated recovery output/log trees are pulled. Plotting retains the
45 temporary image destinations and writes its recovery receipt under
`analysis_pipeline/logs/joint_vaccination_transition/v1_recovery1/`. Final
accounting includes both the original attempt and recovery allocations.

## Validation-only revision

After a diagnosed validator defect with all generation jobs successful, an
explicit validation revision preserves the generation identity and records a
separate audited validation-code identity. The complete grid, prepared sources,
raw/final rows, adopted-result ledger, preflight and old failed gate stay in
place with their original hashes. Do not rebuild the input manifest.

Before editing, save each original file against its generation-manifest hash.
Review the exact code differences, run focused regression tests, and deploy
through the guarded repository synchronizer. Prepare the revision ledger using:

```bash
.conda-env/bin/python -B -m experiments.joint_vaccination_transition.validation_revision prepare --config config/experiments/joint_vaccination_transition_v1_recovery1.json --revision r1
```

The ledger must bind original generation and evidence hashes, each approved
old/new file pair and its old snapshot, and new validation-execution files.
Unlisted changes or changes to epidemiological inputs, model, optimizer or
scientific configuration are rejected. The ordinary verifier remains strict;
compute, preflight and benchmark cannot use this exception.

Submit the independent retry only after verifying both frozen digests:

```bash
.conda-env/bin/python -B experiments/joint_vaccination_transition/slurm/submit_validation_retry.py --config config/experiments/joint_vaccination_transition_v1_recovery1.json --validation-revision r1 --expected-generation-manifest GENERATION_SHA256 --expected-validation-revision REVISION_SHA256
```

Submit only the independent three-stage validation retry. It verifies the old
preflight and all 36 compute elements, preserves the old failed chain, and uses
its own claim/receipt under the run log's `validation_revisions/r1/` directory.
Every new stage and dependency must be scheduler-accepted once. Cell validation
still replays all 3,636 rows and 367,236 coordinates; sampling cannot replace it.
New gates, metadata and summary go to the matching output subdirectory.

Use the original preflight/compute IDs and the new three postprocessing IDs:

```powershell
.\experiments\joint_vaccination_transition\sync_from_server.ps1 -Config config/experiments/joint_vaccination_transition_v1_recovery1.json -ValidationRevision r1 -PreflightJobId ORIGINAL_PREFLIGHT -ComputeJobId ORIGINAL_COMPUTE -CellsValidationJobId NEW_CELLS -AggregateJobId NEW_AGGREGATE -AggregateValidationJobId NEW_FINAL -ChunkCount 36
.\.conda-env\python.exe -B -m experiments.joint_vaccination_transition.run --config config/experiments/joint_vaccination_transition_v1_recovery1.json --validation-revision r1 --stage validate-aggregate --check-only --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition --config config/experiments/joint_vaccination_transition_v1_recovery1.json --validation-revision r1 --dpi 240
```

Synchronization and local checking require both generation and validation
fingerprints, original preflight/adoption integrity, successful original
compute records and all new zero-error gates. The failed validation attempt
remains visible and its cost is included in final accounting.

## Retired joint v3 refinement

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

The frozen configuration is
`config/experiments/joint_vaccination_transition_v3_refinement.json`, with
unchanged `outputs/joint_vaccination_transition/v3_refinement/` and matching
`logs/` owners. Its manifest pins v2 generation/validation/summary, seed rows,
source snapshots and original recovery/`r1` lineage. All remain immutable.
The source-snapshot ledger and actual v2 code bytes must stay available.

Historical submission records retain the original five-stage chain and c1/c2
continuations. c1's accepted repair IDs are
`38489089 -> 38489090[9,15] -> 38489091 -> 38489092 -> 38489093`;
c2's accepted IDs are
`38490983 -> 38490984[0,6] -> 38490985 -> 38490986 -> 38490987`.
The original failures and dependency-cancelled descendants are never relabelled
successful. Preserve each immutable receipt, accepted marker, operation hash,
206-file archive inventory, prior diagnostics and measured attempt costs.
The requested c2 75 node-hours/2,128 CPU-hours are limits, not measured usage.

The retained scientific implementation uses four propagation and four polish
rounds plus at most eight bounded rescue rounds, without smoothing. Its complete
coverage, distinct-start, zero-evaluation-failure and `1e-6` gap requirements were
not collectively satisfied across all36 chunks. No complete v3 summary,
full-grid validation or replacement rendering is accepted. The ordinary full
synchronizer and refined plot/analyze entry points are not to be run for this
abandoned workflow. Successful data and partial previews remain available for
explicitly scoped later comparisons.

### Isolated partial preview of successful original chunks

The user explicitly requested a local copy and preview of already successful
chunks without replacing earlier data or images. `v3_partial_preview_p1` has
been copied, checked and rendered from the 31 original array elements
independently confirmed `COMPLETED/0:0`; it excludes 0/3/6/9/15 and all
replacement outputs. Its 3,131 rows contain 316,231 cells, including 59,217
shortage cells, across seven infection, twelve death and twelve YLL combinations.
Only allowlisted final rows, successful chunk receipts, provenance and SLURM logs
are transferred to new
`outputs/joint_vaccination_transition/v3_partial_preview_p1/` and
`logs/joint_vaccination_transition/v3_partial_preview_p1/` roots. Checkpoints,
runtime caches and scientific code remain outside the transfer. Record
previews, exact selected-job accounting and remote/local per-file hashes in
the snapshot evidence.

Local subset verification binds the frozen v3 source and accepted seed
lineage, verifies receipt and row hashes, and requires complete selected-chunk
audit coverage, expected/attempted distinct starts, zero numerical evaluation
failures and unchanged direct/local `1e-6` gap gates. It cannot substitute for
the all-36 independent cell/aggregate gates that were never completed. Retain search warnings and
do not label this snapshot as a complete accepted result.

The subset checks passed and the following command rendered the explicit snapshot:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_partial_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

The output is 31 six-panel figures at 3024 x 1920 pixels under
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`, prominently labelled
`PARTIAL PREVIEW - full validation pending`. The command refuses to overwrite
existing preview images or its receipt; preserve this completed snapshot. It
does not generate missing
combinations or complete four-R0 overviews, smooth allocation values, overwrite
old data, or replace the 45 v2 temporary and 35 curated images. The frozen
normal synchronizer and full plotting wrapper are unchanged; the partial
preview is not a mixed-job full-result synchronization entry point and does
not revive the abandoned task. The verified inventory contains 3,230 files (192,681,558 bytes).
`snapshot.json` in the preview log root has SHA256
`0e7562af1ec7ad44ccf446f3294e2d5770553db72e52c33b67a0a712f48903f1`;
the rendering receipt is
`analysis_pipeline/logs/joint_vaccination_transition/v3_partial_preview_p1/preview_plot_receipt.json`.
It retains warning counts and the saved audit evidence. All 92 baseline files
(80 images and twelve result/provenance records) are unchanged. Completed
c1 replacements 9/15 remain outside this fixed 31-image snapshot.

### Sequential-policy view of the fixed p1 snapshot

The requested vaccination-first/transitional-NPI-second preview is complete
for the same 31 combinations and 316,231 cells. Each cell retains
its v2 sequential comparator; this view does not repeat either stage's search,
access the server or modify science, p1 data or previous figures.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_sequential_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

The output is 31 six-panel 3024 x 1920 images under
`figures/tmp/joint_vaccination_transition_sequential_p1/`. Panels show saved
sequential burden, its extra burden relative to joint, sequential NPI intensity,
sequential vaccine/NPI contact preferences and actual vaccine use. Joint-search
wall time is not shown as sequential timing. Figures explicitly identify
partial coverage and the inherited v2 comparator, with the saved minimum-
vaccine boundary used only as a shared reference. Raw allocations are not smoothed.
The new receipt is
`analysis_pipeline/logs/joint_vaccination_transition/v3_sequential_preview_p1/preview_plot_receipt.json`.
All 316,231 fixed-vaccination checks passed, with no stderr output. Objective
color scales match the joint p1 preview without extension. The receipt has
SHA256 `13ae96313476354b912446e49a07620317fa5b699c773068515c2e04b7666027`
and retains complete warning provenance; saved joint audits are not attributed
to sequential policies. Hash checks confirm all 111 prior images, 3,230 input
files and three source records unchanged. The plotter refuses overwriting
existing images or receipts. Full v3 independent validation and formal
acceptance were not completed for the original `user_abandoned` v3 attempt.
