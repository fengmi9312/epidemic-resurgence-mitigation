# Exploration pipeline

The old server joint task is `user_abandoned`. Its 33 successful computations,
failed/cancelled evidence and both p1 previews remain preserved without deleting
data. The two remaining c2 jobs were verified cancelled at 05:17:37
Asia/Shanghai on 2026-11-02. Do not resume, repair, resubmit or recompute joint work.
The independently authorized sequential restart now uses the formal v2_restart
workflow; historical local diagnostics remain preserved and are not rerun.

This domain owns the active screening explorations and shared diagnostic tools.

- `prototypes/`: percent-format Python notebooks and small supporting modules;
- `outputs/`: prototype-owned tables, arrays, diagnostics, and preview figures;
- `logs/`: captured execution logs and prototype-local caches.

Exploration results are not formal workflow contracts. Reusable scientific
calculations belong in `src/`; a study receives configuration, formal
orchestration, validation, and provenance contracts only when it is explicitly
promoted into the reserved formal-experiment structure.

The numerical adapter `prototypes/lightweight_policy_search.py` passes
prototype objectives and constraints to the shared search implementation
under `src/optimizers/`. It also supports restoring historical closure
prototypes at their original paths.

## Active prototypes

| Prototype | Purpose |
|---|---|
| `20260909_us_free_screening_effectiveness_sweep.py` | Calibrated United States free-screening comparison across five unit-rate effectiveness levels and 20 R0 values. |
| `screening_transition_threshold_refinement.py` | Local low-intensity and threshold-guided refinement of saved v6 transition strategies, keeping initial policies fixed. |
| `screening_transition_objective_refinement.py` | Local objective-specific refinement of v5_c/v7_c/v6_d/v6_y over the threshold band and one grid ring, with matching checkpoints and fixed initial/vaccine policies. |
| `sequential_vaccination_transition_pilot.py` | Completed nine-point vaccination-first/NPI-second diagnostic with finite-search evidence and warnings. |
| `sequential_vaccination_transition_regression.py` | Completed, independently reviewed nine-point formal-C implementation regression with pilot B fixed; not full36 acceptance. |
| `sequential_vaccination_transition_calibration.py` | Completed and independently reviewed 29-coordinate/119-phase B/C calibration with warnings; sample-only B freeze, zero propagation, no server submission. |
| `sequential_vaccination_transition_patch_rounds.py` | Completed once after the calibration gate; all 45 phases passed independent strict review with warnings, saved initial C/pilot B reused, no rescue selected or full-grid acceptance. |
| `sequential_vaccination_transition_B_rounds.py` | Completed and independently accepted: 85 phases, 29 unchanged B coverage arrays, no initial search repeats or rescue; sample only. |
| `sequential_vaccination_transition_C_rounds.py` | Completed and independently accepted with warnings: 97 phases/29 cases, fixed B and reused C policies unchanged, no initial search repeats or rescue; sample only. |
| `sequential_vaccination_transition_capacity.py` | Completed and independently reviewed 10 synthetic loads; stopped before the first unsupported allocation, with five entries unmeasured and no full-stage resource approval. |
| `sequential_vaccination_transition_streaming_capacity.py` | Reviewed I/O-only streaming lifecycle tool; 78 author tests plus 24 independent counterexamples passed. The sole measurement attempt closed exit 1 after startup timeout, with no completed phase; independent timeout diagnosis is complete, capacity remains unaccepted, and no retry or production resources are approved. |

Run each prototype explicitly with the project analysis environment and
inspect its parameters first. The exploration owners for new runs are
`exploration_pipeline/outputs/` and `exploration_pipeline/logs/`.

### Calibrated free-screening effectiveness sweep

Run the five-profile screening exploration with:

```powershell
.\.conda-env\python.exe -B exploration_pipeline\prototypes\20260909_us_free_screening_effectiveness_sweep.py --workers 8
```

The runner calibrates `q(tau) = exp[-(tau / scale)^3]` against the model's
discrete infectiousness kernel so that unit screening reduces effective
infectiousness by `90%`, `80%`, `70%`, `60%`, or `50%`. The corresponding
shape-3 scales are approximately `2.615386`, `3.477821`, `4.198179`,
`4.894063`, and `5.628904` days. It uses 20 equally spaced R0 values including
`1` and `11`. Each of the 100 effectiveness/R0 tasks builds one context and
evaluates cumulative infections, deaths, and YLL, producing 300 summary rows.

For every objective, the exploration compares free second-opt screening with
first-opt screening constrained to the same population-weighted screening
total, recording both policies' first- and second-final states. Resumable cell
JSON files, `summary.csv`, `profile_calibration.csv`, `validation.json`,
`run_metadata.json`, and five three-panel PNG previews belong under
`exploration_pipeline/outputs/free_screening_effectiveness_sweep/`; the run log
belongs under `exploration_pipeline/logs/free_screening_effectiveness_sweep/`.
After all 100 compatible checkpoints exist, pass `--plot-only` to revalidate
them and redraw the five figures without optimizing again. This study contains
no closure control and does not write to formal `outputs/`, `logs/`, or
`figures/`.

### Initial-policy and dependent-path refinement

`prototypes/screening_policy_dependency_refinement.py` owns the local12-point
pilot and832-cell search for18 isolated v5_c transition cells and814 v6_d
initial-policy cells. The v6_d core is `R0=1..3,total=.65..1`, expanded by one
eight-neighbor ring. The v5_c centers are `(5.7,.21)` and `(9.5,.32)`.
Death objectives are divided by a fixed positive risk-weight sum; the exact
population-weighted screening budget is enforced by a feasible unit-cube map
and equality-constrained SLSQP. Finite DE and multistart searches preserve the
incumbent and adopt only genuine improvements. Each initial change triggers
fresh withdrawal,24-start vaccination and transition optimization, including
post-transition Rt=1 constrained candidates and unrestricted candidates.

Commands and promotion order are in the root README. Search/review owners are
`exploration_pipeline/{outputs,logs}/screening_policy_dependency_refinement/v3/`.
v1/v2 pilot failures and source snapshots remain immutable. Matching pilot
checkpoints are reused by the full run; the source fingerprint prevents mixing
algorithm versions. The independent verifier uses new seeds without adopting
audit candidates. There is no image smoothing or global optimality guarantee.

The completed v3 run contains832 cells and reuses its12 pilot cells. Full search
takes2,369.00 seconds with16 processes; the independent full audit takes1,496.65
seconds with12 processes, reusing12 pilot reviews. Accepted search/review worker
CPU totals are34,910.19/17,066.17 seconds, with each pilot counted once. There
are18 accepted v5_c transition updates and648 v6_d initial-policy changes with
fresh withdrawal, vaccination and transition descendants. Every selected point
passes its independent audit; raw solver termination warnings remain in cells.
Rejected pilot costs are separate and unmeasured overhead remains unknown.

### Four-case objective-specific threshold refinement

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --pilot-check --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --promote --workers 8
```

The fixed four cases use their own v5/v6/v7 profiles and cumulative-infection,
death or YLL objectives. The scope is6,543 threshold-band cells plus1,967
eight-neighbor boundary cells. Subcritical boundary cells retain their original
policies;7,467 supercritical cells search low intensities, threshold roots and
both sides of each bracketed root before four bounded SLSQP starts. Objective
values are positively rescaled by the sum of their risk weights for local
optimization without changing their ordering. Strictly improving candidates
must beat the saved incumbent; unchanged ties retain the incumbent rather than
selecting a visually convenient allocation. Pilot cells receive32 additional
independently seeded random directions. Finite search does not certify global
optimality, search consensus or the minimum screening total among ties.

`--run-name v1` is the default. Atomic immutable cells belong under
`exploration_pipeline/outputs/screening_transition_objective_refinement/v1/<case>/cells/`.
The matching exploration log directory owns `request.json`, `pilot.json`,
`pilot_independent_review.json`, `completion.json`, `independent_review.json`
and the resumable task `handoff.json`. Model/config/source and algorithm
fingerprints prevent incompatible checkpoint reuse. The full run reuses its32
pilot cells, submits only a bounded local process queue, drains running work
after a failure, and records failures without silently skipping cells.
Worker CPU time is recorded separately from wall time; cached pilot work is
not counted again as newly executed full-run CPU time.

The independent analysis verifier reconstructs initial/transition/withdrawal
states through the core final-state API, computes infection/death/YLL weights
from population and risk inputs, and checks every selected candidate against
both the replayed incumbent and source objective before promotion. Formal
companions are separate from the original aggregates and from the old v6_c
refinement. The result-only selective plotting command is documented in
[`analysis_pipeline/README.md`](../analysis_pipeline/README.md).

### Transitional-screening threshold diagnostic

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --pilot --workers 4
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --workers 8
```

The pilot benchmarks eight representative cells. The full command refines
1,766 cumulative-infection cells from `first_opt_screening_dynamics/v6` where
the initial withdrawal reproduction number satisfies `1 < R_eff^post <= 1.6`.
This band contains all 837 saved supercritical cells with zero transitional
screening. Initial strategies are replayed but not optimized again.

Fifteen nonempty group-subset directions, initial/incumbent directions, and
four deterministic random directions define rays through the screening box.
Each ray is sampled in the interval before the transition-onset reproduction
number falls to one; a bracketed post-transition reopening threshold supplies
an additional candidate. Four distinct promising starts undergo bounded
SLSQP refinement. The objective is always the full third-stage cumulative
burden, and all feasible saved incumbents remain candidates. Threshold roots
are starting candidates, not an imposed optimality constraint. Results do not
certify global optimality.

Resumable `cells/*.json`, `pilot.csv`, and `summary.csv` belong under
`outputs/screening_transition_threshold_refinement/v1/`. Model/configuration,
source-data, and script fingerprints prevent incompatible checkpoint reuse.
Strict replay, cumulative-state ordering, and non-worsening checks are recorded
in `logs/screening_transition_threshold_refinement/v1/{pilot,validation}.json`.
The exploratory commands do not replace formal results or curated figures.
After completion, use
`analysis_pipeline.script_tmp.plot_screening_transition_refinement` to draw
temporary old/refined/difference heatmaps and fixed-R0 slices.

The completed 1,766-cell diagnostic improves 839 saved burdens by more than
0.01 percentage points, with a maximum reduction of 15.21 percentage points.
The prominent threshold-adjacent valley and spikes largely disappear in the
comparison, but shallow variation remains. These are feasible improvements
over preserved search results, not a proof that every selected cell is now
globally optimal; cells outside the band are not reoptimized.

The approved promotion is a separate result-only command:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement --check-only
```

It validates and copies the completed diagnostic into the repository-root
`outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/` companion,
retaining `source_curves.csv`, all atomic cells, a canonical `summary.csv`
patch, metadata, and validation. Source receipts are copied to the matching
root `logs/` directory. The exploratory source remains available for provenance
and comparisons; the original formal v6 aggregate, shards, and receipts are
not overwritten. Curated cumulative-transition plotters consume the companion
by default; selective redraw commands are documented in
[`analysis_pipeline/README.md`](../analysis_pipeline/README.md). This promotion
does not repeat the search or certify a minimum-resource tie-break, and it does
not refine deaths/YLL objectives or cells outside the selected band.

### Recovery of stand-alone explorations

The local `archive/2026-12-18-unplotted-experiments/` inventory records the
archived closure explorations, legacy result folders, and local 35-cell
vaccination-and-transitional-screening pilot. Its manifest gives the original
paths and hashes for restoring an experiment. The joint pilot preview and its
plotter are in the separate temporary-figure archive.

The formal [server joint-grid study](../experiments/joint_vaccination_transition/README.md)
has its own experiment owners and configurations.

### Preserved sequential diagnostics and active formal restart

The completed sequential pilot, nine-point regression/patch rounds, 29-coordinate
B/C calibration, capacity probes and their independent reviews remain preserved
under `exploration_pipeline/{outputs,logs}/sequential_vaccination_transition_*`.
Their prototypes remain available as historical code. Sample acceptance does not
establish a complete grid, full-stage runtime or global optimality. Do not rerun
completed diagnostics merely to start the newly authorized formal workflow.

Active full-grid work belongs to
`experiments/sequential_vaccination_transition/simple_run.py` with the isolated
`v2_restart` configuration and formal output/log owners. It uses 36 complete
101-by-101 B/C combinations and the five-stage 40-task dependency chain described
in the [experiment guide](../experiments/sequential_vaccination_transition/README.md).
The old unsubmitted v1 packed48 release/preparation process is retired; retained
sample records keep their original scope and identity. New completed results
are synchronized and verified locally before the result-only plotter writes
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Historical decisions
are retained in [ProjectHistory.md](../docs/ProjectHistory.md).
