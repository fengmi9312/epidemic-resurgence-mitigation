# Sequential vaccination and transitional NPI

## Independent chunk16 primary-death spot repair

This optional repair is deferred at the user's request. Final synchronization
and figures retain the original accepted `v2_restart` chunk16 (`v6`, R0=5,
deaths). Its source mapping, existing results and images remain unchanged.
Resume the repair only after a later explicit user request; preserve the failed
chain and all historical records.

`v2_restart_repair16_spots_r1` targets the visible chunk16 (`v6`, R0=5,
deaths) NPI patch and its one-cell halo, exactly initial indices44–66 by budget
indices13–36. `repair16_spots.py` authenticates the successful original chunk,
reuses B byte-for-byte and distributes552 cells evenly across twelve shards.
The first pass uses wide deterministic starts and stronger local/global search;
the second pass consumes only a complete frozen first-pass grid; the audit uses
a fresh evaluator and independent seeds and never adopts its candidates. A
changed cell must improve the strict scaled death score by more than `1e-10`,
with zero numerical failures and audit gap at most `1e-6`. Spatial appearance is
not an objective and no result is smoothed.

`slurm/submit_repair16_spots.py` owns the complete held graph:

```text
preflight[1] -> search[12] -> freeze-search[1] -> propagate[12]
             -> freeze-propagate[1] -> audit[12] -> validate[1]
```

Each array element owns46 cells and48 allocated CPUs, for552 simultaneous cell
workers plus24 parent/orchestration CPUs across the twelve allocations
per parallel wave. The isolated output/log owner does not change the
chunk0/12 chain or final mixed mapping. See
[the exact contract](../../docs/SequentialRepair16Spots.md).

The accepted and released graph was `38552244 -> 38552245[0-11] -> 38552246
-> 38552247[0-11] -> 38552248 -> 38552249[0-11] -> 38552250`. Its independent
release receipt records all40 physical allocations and Slurm's unexpanded array
parent `%a=4294967294` sentinel. The released preflight then failed before
scientific work: the launcher supplied absolute config/manifest paths while the
runner required relative string literals. Its39 descendants never started and
were cancelled by failed dependencies. Preserve this evidence; never invoke the
submitter or release again for this failed chain.

## Explicit chunk0 and chunk12 continuation

The user-authorized `v2_restart_repair0_12_r1` repairs v5/R0=2 and v6/R0=2,
both for cumulative infections. Each adopts its original accepted B validation,
frozen vaccination and complete C epoch4 by exact hashes. Two finite synchronous
local passes include the old search DE endpoints as starts, with
`local_maxiter=800`; a fresh full-C audit replays retained candidates and checks
the final neighbor grid. The numerical method is shared with the completed
chunk24 repair. No failed-audit candidate is adopted or B reoptimized. Full
distinct-start coverage, zero numerical failures and the unchanged `1e-6` gap
gates remain mandatory. Resource wall limits are ceilings, not runtime estimates.

`repair_pair_run` owns prepare/preflight/compute/validate-cells/aggregate/
validate-aggregate. `slurm/submit_repair_pair.py` submits six physical tasks:
held preflight, two parallel compute jobs, then cell validation, aggregation
and aggregate validation. Verify all accepted resources, paths and dependencies
before releasing preflight once. The final source mapping is33 original chunks
(excluding0/12/24), accepted repair24 and new repairs0/12, each checked against
its own manifest. Final success requires42 tasks: original preflight1 plus33
original computes, prior repair24 preflight and compute2, and all six new tasks.
Original failed0/12/24, six old cancelled post-stages and all predecessor code,
outputs and histories remain unchanged. See
[the pair contract](../../docs/SequentialRepairPair.md).

Outputs/logs use the new version owner. On a direct user request,
`repair_pair_sync --receipt <complete-new-released-record>` performs one bounded
check, then proceeds only after all42 tasks and full mixed scientific gates pass.
It copies the exact accepted subset, verifies hashes and local aggregate, and
writes36 unsmoothed images to
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Detailed histories
remain remote; failed predecessor costs are retained separately and unknown
costs stay unknown. Automatic monitoring remains paused. Do not rerun a closed
operation, submitter or release; follow any local-continuation receipt instead.
The original40-task helper below and preserved repair24 41-task helper cannot
accept the new mapping.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.repair_pair_sync --receipt logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json
```

The complete chain is already accepted and released:38551099 ->
(C0/38551100, C12/38551101) ->38551102 ->38551103 ->38551104. The command above
uses its complete saved receipt. Do not repeat manifest preparation, submission
or release for this run. All42 required physical tasks have passed the current
completion check. Delivery is complete:3,889 accepted files are local, aggregate
replay and plot checks passed, and all36 unsmoothed images have verified hashes
and3024-by-1920 dimensions. The transfer receipt is under
`logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/sync/20261105T052411_34204/`;
the successful local-only continuation is under `sync/20261105T054153_29532/`.
The three preserved failed-predecessor stderr files were read before continuation.
Use `v2_restart_repair0_12_r1/delivery_summary.json` under the experiment log tree
for bound receipts and actual costs. The formal36-combination summary is under
the matching `outputs/` repair-pair owner; final temporary images are under
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Do not repeat the
synchronization command, archive/download, local continuation or plotting.
Automatic monitoring remains paused.

The active study is `v2_restart`, a fresh user-authorized computation over the
complete accepted v2 source grid. It uses new output/log owners and preserves
all historical results, source recipes, diagnostics and figures. The unsubmitted
v1 packed48 scheduler/release implementation is retired; its admission layer is
not part of this restart. Historical evidence stays recorded in
[ProjectHistory.md](../../docs/ProjectHistory.md).

## Selected v6/R0=2 time examples

The independent local `time_examples_converged.py` entry point consumes the verified
`analysis_pipeline/outputs/sequential_vaccination_transition/v6_r0_2_selected_p2/selected_points.json`
and checks both cells against their accepted p2 source rows. Initial screening
is15% and vaccine budget10%, with the cumulative-infection and death objectives
retaining their own initial screening, B vaccination and C screening policies.
Both coordinates are below their saved Vmin reference and require nonzero NPI.
The active time entry point is `time_examples_immediate_c.py`. Its four
prescribed phases are initial NPI0–300, vaccination300–400 under initial NPI,
immediate transitional NPI400–800, and withdrawal800–1000. Neither C nor the
post-withdrawal observation requires a final state. There is no post-vaccination
wait. The0.01-day solver retains0.5-day samples,2,004 phase-tagged rows per case.

Once, at vaccination completion400, transfer total-population fraction1e-4
from susceptible mass to infection-age-zero cohorts. Within-age increments are
`0.0001*S[a]/sum(w*S)` for remaining susceptibility `S` and population weights `w`.
Age counts therefore follow remaining susceptible population. Existing history,
coverage, protection and total population are preserved. C rates apply
immediately to subsequent evolution. No seed is added at withdrawal; vaccine
efficacy is immediately90%, and the saved source policies are not reoptimized.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.time_examples_immediate_c
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_time_examples
```

The data command supports `--check-only`; existing owners are preserved.
Formal and matching analysis data/logs use `v6_r0_2_time_examples_immediate_c`.
The same two time-image names in
`figures/plots/sequential_vaccination_transition_v6_r0_2/` are replaced.
Both curves end1000 as observations, not final-state claims.

The previous60-day immediate-transition data, completion, code, derived CSVs,
receipt and PNGs are retained in the formal log's `before_fixed100/` archive.
Earlier delayed-transition/full-tail owners, the old observation log's
`before_immediate_c/`, failures, checkpoints and previews remain preserved.

### Additional rebound controls

`time_comparisons.py` consumes the completed immediate-transition run and reuses
its exact initial0–300 and vaccination300–400 age arrays and incoming histories.
It integrates direct withdrawal from300 without vaccination and vaccine-only
withdrawal from400. Both receive one susceptible-weighted10-per100,000 exposure
at400, matching the original sequential path's total introduction, and both end
observation1000. There is no cohort reset, extra dose, reoptimization or terminal
state claim. Four new trajectories have2,003 phase-tagged samples each.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.time_comparisons
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.time_comparisons --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_comparisons
```

Formal NPZ/CSV data, metadata, validation and completion belong to
`{outputs,logs}/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/`.
Validation checks exact shared prefixes, prescribed rates/timing, mass and
seed conservation, all inherited cohorts and CSV/age-array agreement. The
result-only plotter adds four images at the original widths, retaining the
original four figures. Its heatmap controls come from already accepted B results;
it does not simulate or optimize the grid. Derived figure data and receipts use
matching analysis owners. Existing comparison outputs are never overwritten.

## Scientific contract

B selects vaccination solely against the no-NPI objective. C receives its own
target's frozen B vaccination and optimizes transitional NPI only. No downstream
C score chooses B. The existing `optimization.py`, `rounds.py`, `certificates.py`
and `sources.py` provide finite search, independent audit, target-specific
analytical proofs and pinned accepted-v2 inputs. The original recovery/r1 source
lineage and frozen numerical dependencies remain verified.

Each complete combination uses two same-stage neighbor propagation rounds, one
polish round and at most one conditional rescue. All neighbor seeds come from
complete immutable epochs. Final audit independently replays retained history
and checks distinct required incumbent, neighbor, original-baseline and DE-endpoint
starts; audit improvements are not adopted. Expected and attempted starts must
match, numerical failures must be zero and scaled gaps must not exceed `1e-6`.
A target-specific analytical certificate must pass independent strict checks.
Finite-search warnings remain explicit and do not establish global optimality.

## Original entry points and artifact ownership

`simple_grid.py` runs per-combination B search/audit, freezes B, then C
search/audit, publishing compressed rows and restart checkpoints.
`simple_run.py` owns these five explicit stages:

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

Compute `--chunk` is 0 through 35, covering profiles v5/v6/v7, R0 2/5/8/11 and
cumulative infections/deaths/YLL. Every combination has 101 initial-intensity by
101 vaccine-budget coordinates: 3,636 rows and 367,236 cells in all.
Configuration is `config/experiments/sequential_vaccination_transition_v2_restart.json`.
The v1 configuration is retained only as an immutable accepted-source recipe.

Formal results belong to `outputs/sequential_vaccination_transition/v2_restart/`
and runtime/SLURM logs to `logs/sequential_vaccination_transition/v2_restart/`.
The five-stage graph has 40 scheduler tasks including its 36-element array.
The launcher is `slurm/submit_simple.py` with `slurm/run_simple.sbatch`; the
retired `slurm/submit.py`/`run.sbatch` are not restart entry points.
Before submission read [ServerSubmissionPolicy.md](../../docs/ServerSubmissionPolicy.md).
Inspect current resources, deploy through the ordinary protected synchronizer,
use finite explicit requests and verify actual scheduler acceptance once.
All known dependencies are submitted together, with hard scientific gates.

Local metadata preparation performs no scientific execution:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.simple_run --stage prepare
```

This creates the new manifest once. Every subsequent stage requires its exact
`--manifest-sha256` (or the corresponding launcher environment value). A stage
name, complete code tree or passing software test is not execution evidence.
Use the submission receipt and scheduler accounting for real job IDs and costs.

The original array `38504771` has a user-authorized concurrency amendment from
12 to 36. Each task still requests 32 CPUs, 120 GiB and 120 hours; the maximum
compute concurrency is therefore 1,152 CPUs, subject to scheduler availability.
The frozen configuration and released receipt retain their original submission
values. Current scheduler settings and before/after evidence are recorded in
`logs/sequential_vaccination_transition/v2_restart/handoff.json` and its
`concurrency_20261102/` record. No tasks were cancelled or resubmitted.

## Original validation, synchronization and figures

These entry points describe the original40-task contract. The current repaired
result requires the pair-repair route above and must not invoke these helpers
as a substitute for its mixed-source acceptance.

Preflight verifies source/code/configuration identity. `validate-cells` verifies
all combinations and scientific gates; `aggregate` builds `summary.csv.gz`;
`validate-aggregate` checks its complete contents against accepted rows. A failed
gate exits nonzero and blocks descendants. The client helper checks all 40 task
accounting records once, then copies the accepted final-result subset and its
selected logs to matching local v2_restart paths. Detailed search epochs and
independent audit histories remain on the server; this is not a full raw-result
download. Supply the complete saved submission receipt, not its stdout summary:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.simple_sync --receipt logs/sequential_vaccination_transition/v2_restart/submissions/submission_TIMESTAMP_PID.json
```

The helper returns while jobs are active. On success it previews the exact
transfer list, preserves existing files, verifies accepted hashes, runs local
aggregate `--check-only`, and verifies and renders the 36 figures. Nonempty
scheduler stderr requires inspection; an explained nonfatal warning can be
recorded using `--stderr-explanation "..."`. Failed jobs are retained without
automatic retry or cancellation. Synchronization/accounting receipts belong to
the matching `logs/.../v2_restart/sync/` subtree and retain unavailable accounting
fields rather than replacing them with zero.

The installed ParaCloud client transfers one archive using supported `rsync -z`
and `--dry-run` options. Only after completion, the helper packages exactly 3,786
accepted result files and 81 selected logs into a new remote
`logs/.../v2_restart/sync/<owner>/accepted_subset.tar`. This plain tar performs
only selected file copying on the login node, without compression or a whole-tar
hash pass. Packaging reports the
selected input size before writing and has explicit 32 GiB input, 64 GiB archive,
two-hour wall, one-hour CPU and 4 GiB address-space allowances. A limit failure
retains its partial archive and does not retry automatically. The local extractor
checks the exact regular-file inventory, rejects links and path traversal, and
reuses an existing destination only when its bytes match. Accepted per-file hashes
establish integrity; the archive byte count and member inventory check transport
scope. A locally recorded tar hash is a receipt, not remote hash verification.
Transfer/extraction receipts remain in the matching local synchronization owner.

After synchronization, the result-only plotter checks the local receipt chain,
summary digest, counts and full coordinate grids before it can create figures:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart
```

The 36 six-panel PNGs go to
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Panels show burden,
signed improvement over the original sequential comparator, NPI intensity,
vaccine/NPI contact preferences and actual vaccine use. A negative improvement
remains visible; no smoothing, interpolation or equivalent-policy selection is
applied. Objective scales are shared across all 12 combinations. Plot receipts
belong under `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart/`.
The full-run plotter produces no figures until real complete results pass verification.

## Requested preview of completed combinations

The separate `partial_sync.py` client supports the user's explicit request to
view completed combinations before the entire chain finishes. It selects only
individual compute elements and preflight confirmed `COMPLETED/0:0`, preserving
their accounting and the exact released submission/manifest identities. It
copies selected final rows, chunk records, frozen B, B/C validation, input
provenance and selected logs into isolated `v2_restart_partial_p1` output/log
owners. Running, pending, failed and missing combinations are excluded.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_sync --receipt logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_sync --verify-only
```

The first command freezes the current selection once; `--verify-only` checks the
existing local snapshot without connecting. Final files retain their relative
chunk layout below `outputs/sequential_vaccination_transition/v2_restart_partial_p1/`.
Copied scheduler logs and the submission claim are isolated under
`logs/sequential_vaccination_transition/v2_restart_partial_p1/source_logs/`.
The partial log root's `snapshot.json` binds source/local paths, hashes,
accounting, selection and verification; it never marks global validation complete.
Nonempty selected scheduler stderr records `needs_stderr_review` and blocks the
plotter. Read those exact retained logs and resolve their meaning before a
reviewed snapshot can be accepted; do not repeat the transfer to bypass the stop.

After transfer, the client verifies hashes, all 101 rows and 10,201 coordinates
per selected combination, fixed B, recorded audit starts, zero numerical
failures and both unchanged `1e-6` gap thresholds. Detailed search and audit
histories remain on the server; these compact checks do not replace the pending
full validation. A snapshot is never represented as a full-grid gate.

`analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial`
renders only the verified selection under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`, with a
receipt under `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/`.
Figures prominently identify partial coverage and pending full validation.
Values remain unsmoothed, signed changes and warnings are retained, and color
scales are shared within the selected combinations of each objective. The
existing 40-task chain, final synchronization and old results stay unchanged.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --dpi 240
```

The rendering receipt is `plot_receipt.json` in the partial analysis log root.

The later mixed-source partial snapshot is intentionally separate:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_mixed_sync
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_mixed_sync --verify-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2 --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p2/snapshot.json --dpi 240
```

It fixes the source mapping to original chunks 1-11, 13-23 and 25-35 plus
repaired chunk 24. The 34/36 snapshot and selected logs live under isolated
`v2_restart_partial_p2` owners; the 34 unsmoothed PNGs live under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/`.
Captured accounting, both manifests/releases, compact audits, fixed B and every
101-by-101 grid are checked. Detailed histories remain remote, original failures
remain failures, and this preserved snapshot excludes chunks0/12; the accepted
full mixed result is tracked by the repair-pair route above.

After chunk12 job38551101 completed `0:0`, its compact `chunk.json` and101 final
rows were copied to the matching local repair path and checked independently.
The additive temporary plotter preserves the original34 images and receipt,
reuses their cumulative-infections colour scale, and creates only the missing
chunk12 image in the same p2 directory:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2_add_chunk12 --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2_add_chunk12 --dpi 240
```

Its separate receipts are under
`{logs,analysis_pipeline/logs}/sequential_vaccination_transition/v2_restart_partial_p2_add_chunk12/`.
This is a preserved compact35/36 preview excluding chunk0. The accepted full36
result and figures are tracked separately above; detailed chunk12 histories
were not downloaded.
