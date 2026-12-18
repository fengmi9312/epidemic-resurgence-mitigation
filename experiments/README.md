# Experiments

This directory owns formal scientific experiment orchestration and
serialization. Eight United States age-structured optimization families, one
screening boundary grid, a two-age-group screening coupling grid,
two focused screening case studies, one independent
single-group mechanism experiment, and one eight-age uniform-contact-scale
rebound experiment are active:
`experiments.second_wave_dynamics.run` is the 303-cell local free-second study,
`experiments.free_screening_dynamics.run` is its independent 303-cell local
free-screening counterpart,
`experiments.free_npi_on_screening_continuations` independently continues the
validated matched-total free-screening NPI-on policies into minimum vaccination
and transitional screening across the same 303 coordinates per version,
`experiments.first_opt_dynamics` and `experiments.second_opt_dynamics` are the
two 30,603-coordinate fixed-total closure studies, and
`experiments.first_opt_screening_dynamics` and
`experiments.second_opt_screening_dynamics` are their screening counterparts.
`experiments.single_group_rebound_dynamics` is the self-contained 10,201-point
SIR control-withdrawal benchmark; it does not consume age-structured inputs or
run an optimizer.
`experiments.age_contact_scale_rebound` is a separate, optimizer-free
10,201-point United States eight-age benchmark; one scale multiplies the entire
contact matrix, not one control per age group.
`experiments.screening_case_study` is a separate, local `R0=3` age-screening
illustration at 25% population-weighted total; it does not add another grid or
scheduler workflow.
`experiments.two_group_screening_coupling.run` is a local v6 final-state grid for
ages 0–39 and 40+ by default. Pass `--age-cutoff 30` for ages 0–29 and 30+.
It varies cross-group contact terms before recalibrating each scenario to a
common open reproduction number. The default is `R0=3`. Pass `--r0 4` to
compare landscapes at `R0=4` using the same inputs and screening-rate grid.
Each run saves both health objectives, metadata and validation under
`outputs/two_group_screening_coupling/` in `v1/` for the default grouping or
`v1_age30/` for the 30-year boundary. The `R0=4` runs use `v1_r0_4/` and
`v1_age30_r0_4/`, respectively. Pass `--couplings` with five or six distinct values in
`[0,1]` to evaluate a different set in the supplied order. Nondefault sets
append a suffix containing the selected coefficients to the run directory.
The best policies are minima of the evaluated grid, which uses 1 percentage
point steps.
`experiments.screening_boundary_grid` directly evaluates 24 two-dimensional
screening boundary planes using the existing `v6` inputs at `R0=3`.
Its independent `full_space.py` entry evaluates the complete1%-step four-band
grid under the same model. The immutable manifest pins inputs, code and the
saved best-found reference; no optimizer is run. All104,060,401 coordinates
retain float64 population susceptibility and post-withdrawal burden; all
5%-eligible points also retain their exact indices and eight-age susceptibility.
The101 atomic prefixes are resumable and have hard complete-coordinate,
physical-state, replay, hash and aggregate gates. `full_space_submit.py` submits
the complete held five-stage graph; `full_space_client.py` serially submits,
checks accounting, synchronizes, verifies and triggers temporary plotting.
Outputs/logs use the separate `screening_boundary_grid/v6_r0_3_full_space_v1`
owners. Ordinary guarded deployment and the server submission policy apply.
`experiments.screening_boundary_grid.matched_on_reference` is a separate local
single-point reference computation. It fixes the saved post-withdrawal policy's
exact population-weighted intensity, minimizes on-intervention cumulative
infections using32 feasible starts, and cross-checks16 independently generated
starts with a fresh evaluator. Audit candidates are not adopted. Its policy,
strict validation and search evidence use the separate
`screening_boundary_grid/v6_r0_3_matched_on_reference_v1` output/log owners.
`experiments.screening_boundary_grid.on_strength_grid` reads the accepted
post-loss sets and separately reports their total-intensity ranges. Across
their union it computes ten equally spaced exact-strength on-intervention
cumulative-infection optima, including endpoints, with32 production starts
and16 independent audit starts per point. Eight local worker processes use
one numerical thread each. All48 starts must succeed and agree within1e-8,
and strength residuals must not exceed1e-10. No audit candidate is adopted.
Ten point records, the design, susceptibility/allocation CSV and validation
belong to `screening_boundary_grid/v6_r0_3_on_strength_grid_v1` output/log
owners. Completed records are preserved; these continuous reference policies
are separate from the unchanged discrete post-loss sets.
`experiments.screening_boundary_grid.fixed_strength_tradeoff` runs a local
v6 experiment at $R_0=2,5,8$ for cumulative infections or deaths. It fixes the
population-weighted total to the exact value of the validated penalty-sweep
baseline for the selected reproduction number and objective. It replays that
baseline, optimizes the on-intervention burden at the same total, and evaluates
deterministic Sobol samples that cover the feasible interior and boundary faces.
`points.npz` and `validation.json` are stored in
`outputs/screening_boundary_grid/v6_r0_<R0>_fixed_strength_tradeoff_v1/` for
infections and `v6_r0_<R0>_fixed_strength_tradeoff_deaths_v1/` for deaths.
`experiments.screening_penalty_case_study` compares four penalty-minimizing
policies under five NPI-off loss caps with unpenalized `v6`, `R0=3` baselines,
and saves separate natural-removal time courses.
`experiments.screening_penalty_r0_sweep` repeats the analytical terminal
comparison over 101 R0 values with a guarded four-stage scheduler workflow and
no time courses. The fixed/free screening grid families have three active
calibrated versions, and the terminal penalty sweep fixes `v6`. Every
optimization version has its own JSON configuration, output, and log tree.
The free NPI-on continuation reads
validated free-screening and exactly matching fixed-total results where
available, but never overwrites them.

`experiments.closure_equal_settings` owns the held BSCC graph and the
synchronization client for `first_opt_dynamics/v2_equal_settings`. It uses the
fixed-stage and continuation scientific modules with an arithmetic mean
constraint across school, work, and other. The 20,402 fixed-grid coordinates
cover cumulative infections and deaths. Continuation operates on the new
first states. `second_wave_dynamics/v1_equal_settings` uses the existing free
runner and independent validator locally for 202 coordinates. Its matched
first optimum uses the arithmetic mean of the free second optimum. Both
versions write separate outputs with contact-weighted totals retained for
comparison. See the [workflow commands](../docs/ReproducibleWorkflow.md#equal-setting-closure-sensitivity-study).

`experiments.closure_penalty` runs the contact-weighted, terminal-only closure
penalty study on BSCC. Its total is `U = sum(q_s * c_s)`, with `q_s` computed
from population-weighted baseline non-home contacts in the same order as the
formal closure plotter. It separately minimizes total closure, setting
inequality, and intervention-period burden under 1%, 2%, and 5% caps on
relative post-withdrawal burden. For positive total, inequality uses
`sum((a_s - q_s)^2 / q_s)` with `a_s = q_s * c_s / U`. It is undefined at
zero closure. The full three-setting grids at $R_0=3,9$ contribute strict
reference candidates before the 101-value sweep freezes its baselines.
One strict grid evaluation supplies both objectives. The six synchronized
result files belong under `outputs/closure_penalty/contact_v1/`. Scheduler
streams, timing receipts and the runtime manifest belong under
`logs/closure_penalty/contact_v1/`. The curated figures use
`figures/plots/penalty_closure_c/` and `figures/plots/penalty_closure_d/`.
Each directory includes separate boundary-slice figures for $R_0=3$ and $R_0=9$.
See the [closure penalty workflow](../docs/ReproducibleWorkflow.md#contact-weighted-closure-penalty-study).

`experiments.sequential_closure_transition` runs the BSCC vaccination-first
closure study for cumulative infections and deaths at $R_0=2$. It uses the
accepted contact-weighted initial closure and optimizes vaccination then closure
with independent strict audits. It also computes three matched time paths.
Validated aggregates go into `outputs/sequential_closure_transition/r0_2_v1/`.
The matching `logs/` owner stores staging, accounting, and transfer records.
The curated figures use `figures/plots/sequential_closure_transition_r0_2/`.
See [the submission and follow-up commands](../docs/ReproducibleWorkflow.md#sequential-vaccination-and-contact-weighted-closure).

Run the focused case study from the repository root with:

```powershell
.\.conda-env\python.exe -m experiments.screening_case_study.run
```

It uses the United States contact inputs and `v6` screening profile (80%
unit-rate effective-infectiousness reduction). At the same exact weighted
screening total, it selects a 1.5--2-fold second/first-final rebound example,
searches for first-final and second-final policies separately, and saves independent
trajectory comparisons for these and alternative feasible policies. The current
first-opt passed search agreement, but second-opt did not and must be treated
as best-found rather than a certified global optimum. The current representative
ratio is 1.5508; the largest aggregate prediction-versus-simulation difference
is 0.000954 of the population. The final-state predictions assume an
asymptotic screened first endpoint, while the time-course experiment lifts
screening at fixed day 150, even if transmission has not strictly ceased.
The trajectory retains its susceptible and infection-age histories without
adding an infection seed. Pre-lift infection cohorts keep the screening
survival already accrued when NPI is lifted; no further screening is applied.
In `policies.csv`, `simulated_first_at_lift` is the cumulative value at day 150,
not a strict first final, and `simulated_second_final` is the post-lift limit.
`trajectories.csv` uses `point_kind` to distinguish simulated samples from
terminal plateau extensions used for display. Its unversioned outputs are
`outputs/screening_case_study/{policies.csv,age_final_states.csv,trajectories.csv,metadata.json}`;
the log is `logs/screening_case_study/run.log`. Rendering is a separate
result-only step: `.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_case_study`.

The single-group experiment uses `R_controlled = R0 * (1 - u)` over 101 values
of `R0=1..11` and 101 values of `u=0..1`. It records normalized and per-100,000
first-final, cumulative reopened second-final, and second-wave increment values.
The requested `R0=2`, `u=0.4` withdrawal example is a separate time-series
artifact in days. Its fixed contract is intentionally
visible in `model.py`; no registry, JSON loader, shards, workers, or scheduler
layer is needed. Run the two artifacts independently, then validate both:

```powershell
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_grid
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_withdrawal_example
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation
```

Current artifacts live directly under `outputs/single_group_rebound_dynamics/`.
The grid runner writes `final_state_grid.csv`,
`final_state_grid_metadata.json`, and, after validation,
`final_state_grid_validation.json`; its log is
`logs/single_group_rebound_dynamics/grid.log`. The example runner writes
`withdrawal_example.csv`, `withdrawal_example_metadata.json`, and
`withdrawal_example_validation.json`; its log is
`logs/single_group_rebound_dynamics/withdrawal_example.log`. Re-running a
runner replaces that current artifact rather than creating a version subtree.
The example CSV is a long table keyed by `scenario`, with
`controlled_then_reopened` and `no_control` trajectories generated from the
same `R0=2` and initial infected fraction `0.002`. Its schema 4.0 uses
`time_days` and `phase_time_days`; the grid retains schema 3.0 and 10,201 rows.
The validator accepts `--artifact example` for an independent example rerun,
`--artifact grid` for the grid, and `--artifact all` (the default) for both.

The example remains a single-group exponential SIR model with mean infectious
period `5.665 * Gamma(1 + 1/2.826) = 5.046195405173067` days, matching only the
mean of the age-structured model's Weibull removal distribution. The daily
removal rate is `gamma=1/mean` and the baseline transmission rate is
`beta=R0/mean`. At `R0=2` and `u=0.4`, the controlled reproduction number is
1.2. Control is withdrawn exactly on day 300 while infection remains finite;
the reopened trajectory starts from that actual state. Its cumulative total
at withdrawal is a first-stage endpoint, and the continued-control asymptotic
final is recorded only as a reference. The `no_control` comparison keeps `u=0`
throughout. Both trajectories use 0.5-day samples and exact event rows and
continue until infectious prevalence reaches `1e-10`. Metadata records event
times in days, mean infectious period, removal rate, and calibration provenance.

The independent eight-age experiment applies one contact scale `s` to the
whole reciprocal United States contact matrix: `C_on=s C_base`, followed by
`C_off=C_base`. It evaluates `R0=1.0, 1.1, ..., 11.0` against
`s=0.00, 0.01, ..., 1.00`, records age-resolved and population-weighted
cumulative NPI-on/NPI-off final sizes, and uses no optimizer. The terminal
NPI-off grid branch is conditional on an infinitesimal reintroduction after
the NPI-on endpoint; the example instead lifts NPI exactly on day 210 with
residual infection, retains its infection-age history without reseeding, and
compares `controlled_then_reopened` with `no_npi` from
the same initial state. Run its independent artifacts and validation with:

```powershell
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage grid
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.validation
```

The grid and example CSVs, metadata, and independent validation receipts stay
under `outputs/age_contact_scale_rebound/`; their logs stay under
`logs/age_contact_scale_rebound/`. The example fixes `R0=2, s=0.6` and samples
time in days. It does not replace or reinterpret the single-group SIR results.
To rerun and validate only this example, use `run --stage example` followed by
`validation --stage example` with the same module prefix. The validation default
is `--stage all`; `--stage grid` selects only the prediction grid.

The independent `dynamics_v1` variant advances both phases of all 10,201
coordinates using the same `0.01`-day discrete renewal equation. It requires
two consecutive, non-overlapping 50-day windows with per-age infectious
fractions at most `1e-8`, per-age cumulative increments at most `1e-7`, and
discrete effective reproduction number at most one; the hard limit is 1,000,000
days per phase. Both accepted window endpoints must also bound all future
infections by `1e-7` per age group, using remaining infection-age force and a
subcritical frozen-susceptibility process. This prevents premature termination
of slow near-critical tails. The post-withdrawal phase starts from the simulated first
endpoint, with prior infections removed and a new seed equal to `1e-8` of each
group's remaining susceptible population. Predicted final states are never
used for initialization or termination. Finite-step differences against the
prediction are retained as diagnostics, with separate discrete/reference
reproduction numbers and representative tolerance/seed sensitivity checks.

`dynamics_run.py` exposes `manifest`, `preflight`, `compute`, `validate-cells`,
`aggregate`, and `validate-aggregate` stages (`--check-only` for read-only
validation). Compute accepts `--chunk-index`, `--chunk-count`, and `--workers`.
Cells use `cells/rXXX_sXXX.json`; `preflight.json` and `cells_validation.json`
record the gates, and the aggregate consists of `final_state_grid.csv`,
`metadata.json`, and `validation.json`. Atomic
results and receipts belong under
`outputs/age_contact_scale_rebound/dynamics_v1/`; formal execution logs belong
under `logs/age_contact_scale_rebound/dynamics_v1/`. After the required
`sync_to_server.ps1` deployment gate, `slurm/submit_dynamics.py` submits the
complete preflight -> compute-array -> hard cell validation -> aggregation -> hard
aggregate validation chain through `slurm/dynamics.sbatch`.
`sync_dynamics_from_server.ps1` synchronizes validated results to the identical
local paths; the original grid and example remain intact. Follow
[ServerSubmissionPolicy.md](../docs/ServerSubmissionPolicy.md) for path,
quota, dependency, monitoring and completion checks.

Result-only dynamics plotting uses the frozen scientific manifest in the
accepted aggregate metadata, checks its own checksum and the CSV/metadata
hashes bound by `validation.json`, and rechecks the aggregate read-only. Later
source changes do not relabel an old result with a new code identity. This
plotting contract does not rerun the grid, alter original gates, or certify a
new execution. The prediction and dynamics `R0=2` slices each derive their
uncontrolled reference from their own zero-reduction row.

The closure `second_wave_dynamics/v1` study uses United States M49 code 840, reciprocal Prem setting-contact
matrices under WPP 2019 reference-year-2015 populations, Levin IFR, and WHO
2019 life expectancy/YLL weights. It evaluates 101 values
`R0 = 1.0, 1.1, ..., 11.0` for cumulative infections, deaths, and YLL. Each of
the 303 cells first minimizes the reopened-second terminal burden over free
school/work/other closure in `[0, 1]^3`, then minimizes the first terminal
burden at exactly the weighted closure total selected by second-opt.

United States specificity comes from the selected contacts, 2015 age
population, and WHO United States life table. The Levin age-IFR metaregression
is a declared cross-population curve rather than a United States-specific IFR
fit.

Free second-opt uses three deterministically seeded differential-evolution
restarts, each followed by SLSQP polishing and strict rescoring. Matched-total
first-opt uses up to eight feasible starts with equality-constrained SLSQP.
Search agreement is objective-specific: the configured absolute tolerance is
one United States total unit (one infection, one expected death, or one YLL),
converted to the normalized per-capita scale used internally. Search
disagreement and a stage for which every numerical run reports an error are
retained as cell QC warnings rather than silently treated as agreement.

After matched-total first-opt is available, it also serves as a cross-check of
the initial free second search. If its second-terminal objective is lower by
more than the objective-specific tolerance, the weighted total chosen by the
initial free search is not changed. Instead, that matched policy becomes the
first feasible start for an up-to-eight-start SLSQP refinement of second-final
on the same exact-total plane. The initial free and conditional-refinement run
scores, errors, and elapsed times are combined; the cell JSON records the
trigger and original free result, and final QC is evaluated only afterward.

Run the complete local experiment from the repository root with:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.run
```

The default is eight worker processes with numerical-library threads pinned to
one. `--workers`, repeated `--objective`, and repeated zero-based `--r0-index`
can select a smaller explicitly named subset. Compatible completed cell JSON
files are reused, so an interrupted run resumes without recomputing them;
incompatible code/configuration provenance stops the run.

Formal artifacts belong under `outputs/second_wave_dynamics/v1/` and the run
log under `logs/second_wave_dynamics/v1/run.log`. The output contract is:

- 303 resumable cell JSON files below `cells/`;
- `summary.csv`, one row per objective/R0 cell;
- `age_distributions.csv`, one row per objective/R0/policy/phase/age group
  (9,696 rows when complete);
- `run_metadata.json`, including configuration, code, input, environment, Git,
  timing, completion, agreement, and QC provenance; and
- `validation.json`, written by the independent validator.

Both aggregate tables record the second-opt and matched-total first-opt closure
policies and the corresponding first and reopened-second terminal results.
The long table records eight-age distributions for cumulative infections,
expected deaths, and expected YLL. Later terminal states are absolute
cumulative states and include first-stage infections.

When all 303 cells exist, run metadata is `complete` only if every cell passes
QC; otherwise it is `complete_with_warnings`. After a full run, independently
reload the declared United States inputs, strictly recompute both saved closure
policies, regenerate and compare the aggregate-table content, and validate cell
identity, solver diagnostics, shared closure total, age distributions,
cross-policy dominance, checksums, and provenance with:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.validation
```

The validation status is `valid` only when there are no errors or warnings;
scientifically complete output with unresolved search/QC diagnostics produces
`valid_with_warnings` rather than hiding them. A full run returns zero only for
`complete`, and validation returns zero only for `valid`; warning states remain
on disk but return nonzero so they cannot be mistaken for formal acceptance.

The local entry point `experiments.second_wave_dynamics.fixed_strength_tradeoff`
uses the accepted free-closure summary and matched reciprocal contacts to
sample the feasible allocation section at the post-withdrawal policy's
contact-weighted closure intensity. It strictly replays both saved policies
at $R_0=2,5,8$ for cumulative infections and deaths. The `points.npz` artifact
stores the three setting rates, eight pre-withdrawal age-specific susceptible
fractions, per-capita on-intervention and cumulative post-withdrawal burden,
and the reproduction number at withdrawal. Each case's `validation.json`
records source and result hashes and the validation checks. Results go into
`outputs/closure_fixed_strength_tradeoff/v1/` and execution logs into its
matching `logs/` owner. See the
[fixed-intensity closure trade-off workflow](../docs/ReproducibleWorkflow.md#fixed-intensity-closure-trade-off).

## Free-screening second-opt study

`config/experiments/free_screening_dynamics_v5.json`, `v6.json`, and `v7.json`
declare three independent profiles of the local free-screening experiment. They
use United States M49 code
840, reciprocal Prem contacts with WPP 2019 reference-year-2015 populations,
Levin IFR, and WHO 2019 life expectancy/YLL weights. The 101 values
`R0 = 1.0, 1.1, ..., 11.0` crossed with cumulative infections, deaths, and YLL
produce 303 cells.

Each cell free-optimizes the four screening policy rates for `0-19`, `20-39`,
`40-59`, and `60+` in `[0, 1]^4` to minimize absolute cumulative second-final.
Screening changes effective infectious duration only during the first phase.
All profiles use `q(tau) = exp[-(tau / scale)^3]` with shape 3. Exact scales
`2.6153859309891234`, `3.477820939284191`, and `4.198179362913628` days make
unit-rate screening reduce the model's discrete effective infectiousness by
90%, 80%, and 70% in `v5`, `v6`, and `v7`, respectively. The second
phase starts from the first terminal state with screening fully
withdrawn and zero infection-age memory. At the population-weighted screening
total selected by second-opt, a second search minimizes first-final. Both
policies are evaluated at both terminal states, and later totals include all
earlier infections.

The matched-total searches use deterministic feasible starts from
`src/optimizers/screening.py`; the general repeated DE/SLSQP implementations
remain in `src/optimizers/search.py`. The matched first-opt policy also checks
the free second-opt result on the selected resource plane, with the same
conditional fixed-total refinement and explicit QC-warning semantics as the
closure study.

Run each complete local profile from the repository root with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v7.json
```

The runner defaults to eight workers and supports repeated `--objective` and
zero-based `--r0-index` selectors for a deliberate subset. Compatible cells
resume only within the same version and compatible provenance. Formal artifacts
belong under `outputs/free_screening_dynamics/{v5,v6,v7}/`, and logs belong
under `logs/free_screening_dynamics/{v5,v6,v7}/`. Each complete profile contains:

- 303 resumable cell JSON files;
- a 303-row `summary.csv` containing both four-rate policies, their shared
  population-weighted total, and normalized plus absolute first/second totals;
- a 9,696-row `age_distributions.csv` containing both policies, both phases,
  eight model ages, and infections/deaths/YLL;
- `run_metadata.json`; and
- `validation.json` from the independent validator.

Validate with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v7.json
```

This experiment creates no plot, has no Snakemake target or SLURM launcher,
and is currently local-only. Each profile uses an isolated result tree. All
superseded free-screening configurations, outputs, logs, and formal figures are
stored only in the Git-ignored archive and are not active inputs or selectors.

## Free-screening v6 susceptible ensemble

`experiments.free_screening_susceptible_ensemble.free_screening_susceptible_ensemble` reuses the v6 model for a
fixed-seed ensemble of 1,000 eight-age fractional susceptible profiles. The
initial unscreened $R_{\mathrm{eff}}$ threshold is evaluated at $R_0=2$, and the
same profiles are carried through the 20 cases at integer $R_0=2,\ldots,11$
with cumulative infections and deaths as the respective free second-opt
objectives. Initial infections equal removed mass and initial deaths equal
the age-specific IFR applied to that mass. Both enter their corresponding
final burden. The result owner is `outputs/free_screening_susceptible_ensemble/v1/`.

`experiments/free_screening_susceptible_ensemble/free_screening_susceptible_critical_review.py` audits the 127
cases with the largest objective differences under the predeclared infection
and death thresholds. Its separate `critical_review_v1` result and log owners
preserve the original run. The derived aggregate changes only rows with a
strictly improved objective under the frozen model and archived initial state.

`experiments/free_screening_susceptible_ensemble/free_screening_susceptible_critical_extension.py` adds 28 new
lower-threshold targets with the same frozen runtime and merges the two
reviews in `critical_review_v2`. The initial states and earlier 127 decisions
are preserved in the merged result.
See [the BSCC workflow](../docs/ReproducibleWorkflow.md#v6-susceptible-ensemble).

`experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound` runs the separate
`lower_bound_v1` design. It samples each objective and integer
$R_0=2,\ldots,11$ above its own eight-age post-withdrawal susceptible
reference and requires an initial unscreened $R_{\mathrm{eff}}>1$.
Each case contains 1,000 distinct profiles. The frozen original v6
evaluator and free second-opt produce the burden distributions, and
validation strictly replays every selected policy. The preflight, array
and validation stages follow the
[lower-bound BSCC workflow](../docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-ensemble).

`experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_review` audits 200
cumulative-infection and 117 death targets from the lower-bound run using
the archived initial conditions and the frozen critical review search.
Candidates must improve the original objective on both strict replays.
See the [lower-bound review workflow](../docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-review).

## Free NPI-on screening continuations

`config/experiments/free_npi_on_screening_continuations_v{5,6,7}.json` declare
an independent 303-cell continuation for each calibrated free-screening
profile. Each cell reads the corresponding validated free-screening
`matched_total_first_opt` policy and eight-age first-final state. It does not
rerun that NPI-on optimization. The existing minimum-vaccination optimizer
finds a 90%-efficacy, eight-age coverage allocation meeting the declared
reopened reproduction-number target when feasible, then records its second
final. If full feasible coverage cannot reach the target, the saved bound and
outcome are an infeasibility certificate, not a minimum. The separate
transitional-screening optimizer selects a four-age-group policy and weighted
total by minimizing the cumulative third final after that temporary NPI is
lifted, with the existing near-optimal minimum-total tie-break. It records
the second and third finals separately; unresolved search agreement remains
a warning on a strictly evaluated best-found policy, not a global-optimality
claim.

The `reuse` stage reads the validated fixed-total first-opt continuation only
for exact matching source screening total, four policy rates, eight-age
first-final state, and compatible provenance. A nearest 0.01-grid cell is not
reused. Remaining cells are recomputed in the new artifact tree. A bounded
local check at `v6`, `R0=3` uses:

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage reuse
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage compute --r0-index 20 --workers 3
```

For production, compute workers receive disjoint `--chunk-index` values at a
common `--chunk-count`, and the following hard gates run in order for each
version (shown for `v6`):

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage validate-cells
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage aggregate
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage validate-aggregate
```

`outputs/free_npi_on_screening_continuations/{v5,v6,v7}/` contains
`reuse_manifest.json`, resumable `cells/*.json`, `cells_validation.json`,
the 303-row `summary.csv`, 12,120-row `age_distributions.csv`, `run_metadata.json`, and
`validation.json`. Summary records the source policy and both original finals,
vaccination coverage/allocation/status and second final, and transitional
rates/total and second/third finals for all three objectives. Logs use the
matching `logs/free_npi_on_screening_continuations/{v5,v6,v7}/` tree. The
versioned BSCC launchers order reuse, computation, hard cell validation,
aggregation, and aggregate validation. `sync_to_server.ps1` does not transfer
the local free-screening `outputs/` source trees: verify their validation
receipts and stage any missing tree at the identical remote path before
submission, without replacing a differing existing tree. The launchers check
all 303 source cells before submitting. From the authorized remote project root,
submit each complete graph after the mandatory deployment and preflight with:

```bash
FNOC_VERSION=v5 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
FNOC_VERSION=v6 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
FNOC_VERSION=v7 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
```

The launchers write their receipts under the matching `logs/` subtree and
submit every transition with `afterok`; synchronize only after final
validation. Source free-screening and
fixed-total artifacts remain unchanged.

## Screening boundary final-state grid

This local experiment reads the scientific inputs from
`config/experiments/free_screening_dynamics_v6.json` and fixes `R0=3`. It uses
the United States eight-age model, its initial state and final-state solver
settings, and the `v6` shape-3 Weibull screening survival with scale
`3.477820939284191` days (80% reduction in effective infectiousness at unit
screening intensity). It performs no policy optimization or fixed-total search.

The screening-band order is `0-19`, `20-39`, `40-59`, `60+`. Choose two bands
in each of the six unordered pairs and fix their rates at each of `(0,0)`,
`(0,1)`, `(1,0)`, and `(1,1)`. For every resulting case, independently sweep
the two remaining bands over 101 equally spaced rates `0.00` through `1.00`.
All 24 cases retain their own 10,201 points, including shared edges and corners:
the saved dataset contains 244,824 policy points. The first and second grid
axes follow the remaining bands in the declared band order.

NPI-on is the asymptotic screened first final. NPI-off is the cumulative
second final after complete screening withdrawal, including infections from
both phases. Its terminal-separated prediction uses zero infection-age
memory and the major-outbreak branch in the infinitesimal-reintroduction
limit. These are predictions of terminal states rather than fixed-day
trajectory snapshots.

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --workers 8
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation
```

Pass `--r0 9` to both commands to select the independent 24-plane v6 grid
under `outputs/screening_boundary_grid/v6_r0_9/`. The separate exhaustive
penalty extension uses `screening_boundary_grid.penalty_tolerances` and the
manifest-bound `v6_penalty_tolerances_v1` result and log owners. It evaluates
all 104,060,401 four-band allocations at each of $R_0=3$ and $R_0=9$, using
the saved unpenalized death or cumulative-infection score for the requested
tolerance sets. The accepted aggregates supply the three new overview
figures. See the [submission policy](../docs/ServerSubmissionPolicy.md#full-space-screening-susceptibility-scan).

The output root is `outputs/screening_boundary_grid/v6_r0_3/`; execution logs
belong under `logs/screening_boundary_grid/v6_r0_3/`. The runner writes one
compressed NPZ per case, a 24-row `cases.csv` mapping cases to fixed/free bands
and rates, and `run_metadata.json` with configuration, input, code, axis, and
execution provenance. `validation.json` records validation of the saved data.
For grid size `n=101`, the core NPZ arrays are:

| Array | Shape | Meaning |
|---|---|---|
| `screening_rates` | `(n,n,4)` | Policy rates in the four screening bands |
| `cumulative_fraction` | `(n,n,2,8)` | Cumulative infected fraction within each model age group, for NPI-on then NPI-off |
| `normalized_totals` | `(n,n,2,3)` | Per-capita infections, deaths, and YLL for both phases |
| `absolute_totals` | `(n,n,2,3)` | United States absolute infections, expected deaths, and YLL for both phases |
| `infections_by_age`, `deaths_by_age`, `yll_by_age` | Each `(n,n,2,8)` | Absolute infections, expected deaths, and YLL in each age group for both phases |

The files are named `case_00.npz` through `case_23.npz`. `axis` stores the
shared rate coordinates, while `fixed_groups`, `fixed_rates`, and
`varying_groups` identify each plane. `phase_labels`, `objective_labels`,
`screening_group_labels`, and `age_labels` identify the other array axes.
The stored `population_counts`, `population_weights`, `ifr`, and
`yll_per_infection` support independent aggregation of the age distributions.
Validation checks all case shapes and finite values, mass bounds, cumulative
phase ordering, risk-weighted totals, final-state equation residuals at every
point, consistency at duplicate boundary policies, and deterministic samples
replayed from the scientific model. The runner validates before marking the
run complete; the separate validation command repeats those checks.

For a small scientific run, use the explicit normal grid parameter:

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --grid-count 3 --workers 2
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation --grid-count 3
```

This computes all 24 cases with nine points each and writes only to separate
`outputs/screening_boundary_grid/v6_r0_3_grid_3/` and matching log directories.
The entry point adds no Snakemake target or SLURM launcher.

## Screening penalty case study

`config/experiments/screening_penalty_case_study_v6_r0_3.json` references
`free_screening_dynamics_v6.json` for the United States inputs, eight model
ages, initial state, natural survival, and calibrated screening profile, and
fixes `R0=3`. This is a four-rate `[0,1]^4` policy comparison with three NPI-off
primary objectives: cumulative infections, deaths, and YLL. Each objective has
one unpenalized best-found baseline and four penalty-minimizing strategies
at each relative loss cap `0.001, 0.005, 0.01, 0.02, 0.05`. The original
48 records remain unchanged; the independent `first_final/` addition supplies
15 more strategies, giving 63 records in the combined comparison.
The saved loss is the actual loss, which need not exhaust its permitted cap.

For population fractions `p`, screening rates `s`, total `T=sum(p*s)`, and
resource shares `q=p*s/T`, the minimized penalties are:

| Penalty | Definition | Interpretation |
|---|---|---|
| Screening total | `T` | Lower population-weighted screening intensity |
| Allocation unfairness | `sum((q-p)**2/p)` | More equal per-capita screening intensity |
| Departure from older-age preference | `1-dot((0,1/3,2/3,1),q)` | More resources allocated to older screening bands |
| First-final objective | `J_first(s)/J_first(s_baseline)` | Lower first-final burden of the same infections/deaths/YLL metric constrained at the second final |

Resource shares, unfairness, and age preference are undefined at zero total.
The constrained searches minimize one penalty while requiring the selected
primary cumulative NPI-off outcome to be at most `(1+loss_cap)` times its
unpenalized baseline. This cap constrains only that primary NPI-off outcome:
it does not simultaneously bound the other two outcomes or the NPI-on burden.
Those cross-outcome changes remain visible in the saved comparisons.
Search results remain best-found numerical candidates,
not certified global optima. All three outcomes and the three resource penalties
are recorded for every policy; the fourth penalty is also recorded for the new
policies and derived from saved NPI-on final-state values for the original
policies when rendering the combined comparison. Penalty improvement includes both absolute
`baseline-candidate` change and relative reduction; negative values indicate
deterioration, and a zero baseline has no relative reduction. The four rates
and resource shares distinguish increased older-age intensity from increased
older-age share caused by reduced screening elsewhere.

The original three-penalty stage keeps its raw objective-specific searches in
`optimization/{objective}.json`.
Before finalizing the comparison, `selection.py` pools candidates from all
objectives and penalties, strictly evaluates them, and selects the lowest
penalty satisfying each objective-specific loss cap. Short local refinements
add proposals to this shared pool, followed by a final pooled selection.
Baselines are also reselected from the final pool; any improved baseline
automatically tightens its associated loss bounds before policies are chosen. This
cross-check prevents selecting a policy dominated by a better known feasible
candidate from another search. It does not certify global optimality.
`selected_policies.json` retains the 48 final policies, source optimization
hashes, selection-code hash, and `candidate_screening_rates`. Every comparison
table, final-state array, and trajectory uses these selected policies rather
than the unpooled raw search outputs.

NPI-on is the screened first final; NPI-off is the absolute cumulative second
final after complete withdrawal on the infinitesimal-reintroduction branch.
Final-state deaths equal cumulative infections by age times IFR, and YLL use
`yll_per_infection`, which already contains IFR. These final-state definitions
are unchanged.

Time courses use independent phase clocks. NPI-on begins from the common `v6`
initial state. NPI-off begins from the strict first final with screening zero
and an identical small total reintroduction and age distribution across
policies; a smaller seed checks sensitivity to the reintroduction size. This
is a terminal-separated experiment, not a fixed-calendar-day withdrawal.
For time-dependent death/YLL burdens, convolve each age group's new infections
with the natural removal CDF without the screening survival factor. Multiply
these naturally removed counts by IFR or `yll_per_infection`, respectively.
Early screening isolation is never counted as natural removal, and initial
infection cohorts are included. The second-phase cumulative arrays include
the completed first-phase burden.

```powershell
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --workers 8
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.validation
```

The runner defaults to both optimization and trajectories (`--stage all`).
Use `--stage optimize` for raw optimization and pooled selection.
`--stage trajectories` checks the compatible saved optimization, completes
selection if missing, and generates or resumes the selected time courses.
Artifacts live
under `outputs/screening_penalty_case_study/v6_r0_3/`, with execution logs
under `logs/screening_penalty_case_study/v6_r0_3/`:

| Artifact | Contents |
|---|---|
| `optimization/{objective}.json` | One preserved raw resumable search record for each of the three primary objectives |
| `selected_policies.json` | 48 final policies after cross-objective/penalty candidate pooling and short refinement, with candidate rates and source/code hashes |
| `policies.csv` | 48 strategy records with rates, outcomes, loss caps, and actual losses |
| `penalty_comparison.csv` | 144 policy-by-penalty records, including baselines and improvement measures |
| `final_states.npz` | Labeled policy, phase, and eight-age final-state arrays, population/risk weights, and outcome totals |
| `trajectories/{rates_sha256_20}.npz` | Deduplicated policy time courses for both phases, natural removal burdens, and seed checks |
| `trajectories_index.csv` | 48 policy-to-trajectory mappings |
| `trajectory_comparison.csv` | 96 policy-by-phase records with incidence peaks and peak times, natural-removal terminal deaths/YLL, changes from the matching unpenalized trajectory, and deviations from final-state predictions |
| `run_metadata.json`, `validation.json` | Configuration/input/code provenance, execution status, and saved-data validation |

Final-state arrays use policy, phase (`npi_on`, `npi_off`), and model-age axes:
`cumulative_fraction_by_age`, `cumulative_infections_by_age`, `deaths_by_age`,
and `yll_by_age` each have shape `(48,2,8)`. Normalized/absolute outcome totals
have shape `(48,2,3)` in infections/deaths/YLL order, and rates have shape
`(48,4)`. The trajectory NPZ uses `npi_on_`, `npi_off_`, and `seed_check_`
prefixes for its arrays:

| Array suffix | Meaning |
|---|---|
| `time_days` | Independent phase time, including time zero |
| `incidence_fraction_by_age_per_day` | Interval-average new infections per age-group person per day |
| `cumulative_fraction_by_age`, `cumulative_infections_by_age` | Cumulative infections as age fractions and absolute counts |
| `natural_removed_fraction_by_age` | Naturally removed age fractions, excluding screening-only isolation |
| `natural_infectious_fraction_by_age` | Infected age fractions whose natural disease duration has not ended |
| `screening_adjusted_infectious_fraction_by_age` | Infectious age fractions after natural removal and screening isolation |
| `deaths_by_age`, `yll_by_age` | Absolute expected burdens from naturally removed cohorts |
| `initial_infection_fraction_by_age` | Time-zero infection cohort, kept separate from daily incidence |

The model advances on its original 0.01-day grid and saves daily samples.
The main NPI-off reintroduction is `1e-8` per person in each age group, with
`1e-10` for the seed check. The `1e-4` relative reference-discrepancy tolerance
is one tenth of the smallest policy loss cap. The configured `max_phase_days`
of 5,000 days is the initial horizon: an unconverged phase doubles its horizon
as needed, up to 64 times that initial duration. Rolling infection-age windows
bound the working history memory while daily samples are retained.
`diagnostics_json` records convergence, actual terminal days,
`horizon_extensions`, strict-final discrepancies, and seed differences. The
same files retain rates, population/risk weights, and scientific provenance.

The existing discrete-time infection recurrence and analytical final-state
formula need not have identical endpoints. These discretization differences
are saved without adjusting trajectories or appending artificial matching
plateaus. Policy loss constraints use strict analytical final-state values;
`trajectory_comparison.csv` separately compares simulated trajectories against
their matching objective-specific baseline and against the final-state
reference. A terminal discrepancy above `1e-4` relative is an explicit warning,
not evidence that the final-state policy loss cap was violated.

The independent validator checks selected-policy feasibility and losses, reconstructs
penalties and outcome weights, replays terminal states, and checks trajectory
accounting, terminal discrepancies, and seed agreement. This local data-only entry point
creates no figures and adds no Snakemake target or SLURM launcher.

The complete generated dataset retains an `invalid` main validation receipt:
the original record for the cumulative-infections minimum-total strategy at
the 0.5% loss cap truncates its unconverged `1e-10` seed check at 320,000 days,
with death/YLL seed differences above `1e-4`. All primary `1e-8` trajectories
are present and converged. The strict
final-state and policy comparisons remain available, but the main receipt is
not a passed full-dataset validation. Supplementary seed diagnostics are
separate artifacts and do not replace the common primary-seed curves or
rewrite the original failed receipt.

Run the independent diagnostic extension for that policy with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.seed_extension
```

`seed_extension.py` accepts optional `--config` and otherwise uses the original
study configuration unchanged. It replays only the NPI-off phase for policy
key `183ee9b6eb9ea52cc3ce` with `1e-10` and `1e-12` per-capita seeds. The
initial diagnostic horizon is 10,000 days, extendable to 640,000 days. Both
replays start from time zero because the original daily samples do not contain
resumable infection-age history.

The diagnostic writes
`extensions/183ee9b6eb9ea52cc3ce_seed_1e-10.npz`,
`extensions/183ee9b6eb9ea52cc3ce_seed_1e-12.npz`,
`extensions/metadata.json`, and `extensions/validation.json` beneath the same
output root; its log is `logs/screening_penalty_case_study/v6_r0_3/seed_extension.log`.
Each NPZ retains the `npi_off_` arrays and records the actual seed/horizon
override along with original scientific provenance and artifact hashes.
The separate receipt has scope `supplemental_small_seed_extension_only`. It
checks natural-removal accounting, convergence, the `1e-10`/`1e-12` difference,
and agreement with the overlapping original `1e-10` samples. It also reports
the original failed check, the original `1e-8` main trajectory versus completed
`1e-10` replay, and verifies preservation of the original files. Its validity
is limited to these supplementary diagnostics and never covers the main validation.

The supplemental receipt is `valid` with zero errors: the `1e-10` and `1e-12`
replays converge at days 347,221 and 490,903, and their maximum relative
outcome difference is `1.954605e-6`, below `1e-4`. All 320,001 overlapping
original samples agree within `1.11e-16` in cumulative and naturally removed
age fractions; all 57 original artifact hashes remain unchanged. The original
`1e-8` versus completed `1e-10` comparison still fails the unchanged tolerance
for deaths (`0.000142536`) and YLL (`0.000127773`). The valid supplemental
receipt therefore does not clear the original main receipt's three errors.

### Additional first-final objective penalty

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final --workers 3
```

`first_final.py` adds only the 15 combinations of the three primary objectives
and five caps. For objective `J`, it minimizes
`J_first(s)/J_first(s_baseline)` subject to
`J_second(s) <= (1+loss_cap)*J_second(s_baseline)`. Both references use the
original objective-specific unpenalized second-final baseline policy; the
penalty denominator is that policy's **first** final, whereas the constraint
denominator is its **second** final. Infections must pair with infections,
deaths with deaths, and YLL with YLL. The penalty is a secondary constrained
objective, not a different health metric or an extra screening-cost penalty.
As with the resource penalties, these are best-found numerical policies.

The independent entry point supports `--stage all` (default), `--stage optimize`,
and `--stage trajectories`. It reads the original selected candidates and
baselines, preserves their 48 records, and writes only to
`outputs/screening_penalty_case_study/v6_r0_3/first_final/` and the matching
`logs/screening_penalty_case_study/v6_r0_3/first_final/` tree. The added artifacts
are `optimization/{objective}.json`, `selected_policies.json`, 15-row
`policies.csv`, `penalty_comparison.csv`, `final_states.npz`, deduplicated
`trajectories/*.npz`, a 15-row `trajectories_index.csv`, a 30-row
`trajectory_comparison.csv`, `metadata.json`, and a separately scoped
`validation.json`. Final-state and natural-removal trajectory definitions,
phase clocks, primary seed, and seed check follow the original study.

Metadata and validation bind the added results to the original 57 artifact
hashes and retain the original main receipt's status and errors. The addition
does not rerun or replace the original strategies, scientific source, input
configuration, primary trajectories, or failed main receipt. Its validation
must be read separately from the original and supplemental seed receipts.

The added full-data receipt remains `invalid` with five seed-sensitivity
errors: the death-optimized 0.1%-cap policy fails death/YLL agreement between
`1e-8` and `1e-10`, and the YLL-optimized 0.1%-cap policy fails all three
metrics. All 15 strict final-state constraints and all 45 on/off/check phases
pass feasibility and convergence checks, with no simulated second-final cap
exceedance. The maximum seed discrepancy is `0.000261936` relative. The
90 warnings retain analytical/discrete endpoint differences, whose maximum
relative magnitude is `0.001793262`. Neither discrepancy is hidden by changing
the saved curves or constraint definitions.

Run the independent two-policy smaller-seed diagnostic with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final_seed_check
```

`first_final_seed_check.py` replays only those two NPI-off policies at `1e-12`,
using two workers and the unchanged trajectory equations. It writes two
`{trajectory_key}_seed_1e-12.npz` files, `metadata.json`, and `validation.json`
under `first_final/seed_checks/`; its log is
`logs/screening_penalty_case_study/v6_r0_3/first_final/seed_checks.log`.
The receipt scope is `supplemental_1e10_vs_1e12_only`, comparing the new curves
with the already converged original `1e-10` checks. The supplement is `valid`
with zero errors and maximum relative difference `8.50205e-6`; all 26 added
and 57 original artifact hashes remain preserved. The tiny `1e-12` seeds meet
the unchanged numerical stopping rule at day 20; this is a small-seed diagnostic,
not an independent long-time or higher-precision limiting-seed validation and
not proof that the original `1e-8` sensitivity disappeared. The added full
receipt retains its five errors and the plotted curves remain the common `1e-8`
trajectories.

The saved comparisons can be rendered without rerunning the experiment:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

The 14 temporary figures compare allocations, resource shares, penalty changes,
analytical final states, and phase-specific time courses across all five loss
caps. They combine all 63 records, showing the original baseline and four
strategies; the penalty figure uses three objective rows by four penalty
columns. Its fourth column reports `100*(1-J_first(s)/J_first(s_baseline))`,
using saved analytical first finals for both original and added policies.
They retain the common `1e-8` primary-seed curves and explicitly annotate
both the original validation exception and the two added sensitivity outliers.
The plotter permits only these exact documented errors after checking the
recorded additional seed diagnostics, retaining every receipt's original
status and the diagnostics' stopping-threshold limitation. Figure inventory and plotting ownership are
documented in [`analysis_pipeline/README.md`](../analysis_pipeline/README.md).

## Terminal screening-penalty R0 sweep

`config/experiments/screening_penalty_r0_sweep_v6.json` declares the formal
terminal-only extension of the `v6` penalty comparison. It uses the same
United States inputs, eight model ages, four screening bands, natural survival,
and calibrated unit-rate screening profile as `free_screening_dynamics/v6`.
The grid is 101 values `R0=1.0, 1.1, ..., 11.0`. For each R0, cumulative
infections, deaths, and YLL each define an independent unpenalized NPI-off
baseline and four constrained penalty strategies at relative second-final loss
caps `0.001, 0.005, 0.01, 0.02, 0.05`.

The penalties retain the case-study definitions: population-weighted screening
total, per-capita allocation unfairness, departure from older-age resource
preference, and the first-final value of the same health objective. This gives
`3 * (1 + 4 * 5) = 63` policies per R0 and 6,363 policies over the full sweep.
Every candidate shared across objectives or supplied explicitly from another
R0 is treated only as a rate proposal and is strictly reevaluated in the
current-R0 context. The production runner does not import neighboring cells.
The shared in-memory implementation is
`screening_penalty_case_study/terminal_sweep.py`; it performs no file I/O.
The sweep package owns configuration, atomic execution, serialization,
aggregation, validation, SLURM orchestration, and guarded synchronization.

The shared pool is intentionally endpoint-only. Independent searches retain
imported proposals, selected/repair endpoints, and the best second-final point;
shared refinements additionally retain the best feasible target even when an
SLSQP return is unsuccessful or infeasible. Internal finite-difference points
are counted but never copied into raw results. Each objective's raw record keeps
its contributed count and SHA-256, while the cell saves one deduplicated pool
with a hard 10,000-rate ceiling. The formal no-import execution has a
conservative endpoint bound below 2,000 rates per cell. The final shared local
refinement always runs after first-final candidates enter the pool.

Both phases are analytical terminal states. NPI-on is the screened first final;
NPI-off is the cumulative unscreened second final after complete withdrawal.
Age-specific deaths equal cumulative infections times IFR, and YLL equals
cumulative infections times `yll_per_infection`, which already contains IFR.
The experiment calculates no time evolution, incidence, natural-removal time
series, peaks, or seed-sensitivity trajectories.

Run one bounded cell locally with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.run --stage optimize --workers 3 --r0-index 0
```

Zero-based `--r0-index` may be repeated. For parallel execution, exactly one
of `--r0-index` or `--chunk-index` is required; `--chunk-count` defaults to 34,
and each chunk receives the strided indices congruent to its chunk index.
Compatible complete cells resume without recomputation. A stale or conflicting
cell fails rather than being overwritten. Cells are atomic JSON files under
`outputs/screening_penalty_r0_sweep/v6/cells/r0_010/` through `r0_110/`.

After all 101 cells exist, run the hard gates in order:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.validation --stage cells --workers 1
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.aggregate
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.validation --stage aggregate
```

Cell validation checks identities, configuration/code/input provenance,
complete 63-policy coverage, finite bounded rates, feasibility, strict terminal
replay, objective totals, penalty accounting, and loss constraints. Aggregation
refuses a missing, stale, or invalid `cells_validation.json`. Aggregate
validation rechecks the complete tables, arrays, row identities, hashes,
provenance, and scientific calculations before writing the final receipt.
Accepted receipts have status `valid` or `valid_with_warnings` and zero errors;
warnings do not waive any missing cell, infeasible policy, cap violation,
schema mismatch, digest failure, or replay discrepancy.
The scientific input manifest includes the referenced
`free_screening_dynamics_v6.json` configuration as well as every source table;
the code manifest also hashes both configuration files.

The complete output contract is:

| Artifact | Contents |
|---|---|
| `cells/r0_010/cell.json` ... `cells/r0_110/cell.json` | 101 atomic R0 results, each with 63 selected policies and both eight-age terminal evaluations |
| `cells_validation.json` | Hard pre-aggregation receipt and ordered cell manifest |
| `summary.csv.gz` | 6,363 policy rows with objective, strategy, cap, rates, all penalties, feasibility/loss diagnostics, and both phases of all three outcomes |
| `penalty_comparison.csv.gz` | 25,452 policy-by-penalty rows with baseline value, strategy value, and absolute/relative reduction |
| `age_distributions.csv.gz` | 101,808 policy-by-phase-by-eight-age rows for infections, deaths, and YLL |
| `final_states.npz` | Labeled policy, phase, age-distribution, outcome-total, screening, and epidemiological arrays |
| `run_metadata.json`, `validation.json` | Aggregate provenance, artifact digests/counts, execution status, and final validation |

All results belong under `outputs/screening_penalty_r0_sweep/v6/`; execution,
scheduler, submission, and synchronization receipts belong under
`logs/screening_penalty_r0_sweep/v6/`. The production command is:

```bash
bash experiments/screening_penalty_r0_sweep/slurm/submit.sh 34
```

It submits the fixed production graph `compute array[0-33] -> cell validation
-> aggregate -> aggregate validation` in one handoff with `afterok` dependencies
and invalid-dependency cancellation. The launcher dynamically limits active
three-CPU compute elements from the current `GrpCPU` headroom and rejects the
submission unless the current `MaxSubmit` headroom can hold all 34 elements
plus three serial jobs. Resources, accounting, and terminal gates are specified
in [`docs/ServerSubmissionPolicy.md`](../docs/ServerSubmissionPolicy.md).

After all four job IDs pass scheduler accounting and the remote aggregate
receipt opens the synchronization gate, pull only this validated output/log
tree with:

```powershell
.\experiments\screening_penalty_r0_sweep\sync_from_server.ps1 `
  -ComputeJobId <compute_job_id> `
  -CellsValidationJobId <cells_validation_job_id> `
  -AggregateJobId <aggregate_job_id> `
  -AggregateValidationJobId <aggregate_validation_job_id> `
  -ChunkCount 34
```

The synchronization command verifies all 34 array elements and three serial
jobs as `COMPLETED` with exit code `0:0`, requires the remote receipt's exact
101/6,363/25,452/101,808 counts, performs a remote-to-local rsync dry run before
transfer, and runs local aggregate validation with `--check-only` afterward.
Before the delete-enabled transfer, it rejects local reparse-point ancestors
and requires the remote configuration, code, and input-manifest digests to
match the current local checkout. Local synchronization receipts are excluded
from later log mirroring so repeat checks preserve their history.
Use `-DryRun` to inspect transfers without modifying local result trees. This
experiment has no Snakemake target. Its temporary plotting entry point is
documented in [`analysis_pipeline/README.md`](../analysis_pipeline/README.md).

## Fixed-total second-opt study

`config/experiments/second_opt_dynamics_v1.json` declares
`second_opt_dynamics/v1`: the three objectives, 101 values
`R0 = 1.0, 1.1, ..., 11.0`, and 101 exact normalized population-weighted
non-home closure totals `0.00, 0.01, ..., 1.00`, yielding 30,603 coordinates.
For every coordinate it minimizes cumulative second-final burden after complete
reopening while enforcing the selected total exactly. It records the
school/work/other allocation, all-objective first-final and second-final totals,
and both eight-age distributions. The saved second-final includes first-stage
infections.

The two endpoint totals are singleton direct evaluations. Interior totals use
up to 32 deterministic feasible starts—uniform, all plane-cube vertices,
adjacent edge midpoints, and distinct nearby points—followed by equality-
constrained SLSQP and strict rescoring. Agreement means that at least two valid
restarts lie within one natural absolute objective unit of the best-found
result. Disagreement is retained as an explicit warning; it is not a global-
optimality certificate. If every local run reports non-convergence while its
strictly feasible start is retained, that condition is also an explicit QC
warning rather than a clean consensus.

A bounded local coordinate is:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

Resumable shards contain at most 64 cells under
`outputs/second_opt_dynamics/v1/second_opt/shards/`. The ordered acceptance
commands are:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.validation --stage second_opt --workers 1
.\.conda-env\python.exe -m experiments.second_opt_dynamics.aggregate
.\.conda-env\python.exe -m experiments.second_opt_dynamics.validation --stage aggregate
```

The complete output has 30,603 summary rows and 489,648 age-distribution rows,
plus metadata and validation receipts. Results and logs belong under
`outputs/second_opt_dynamics/v1/` and `logs/second_opt_dynamics/v1/`; no plot is
generated. On BSCC, a 20-element full-node array uses up to 1,920 CPU cores,
then scheduler-resident dependencies run cell validation, aggregation, and
aggregate validation. Pull results only after the complete chain exits zero and
the final validator reports no errors.

## Fixed-total first-opt continuation study

`config/experiments/first_opt_dynamics_v2.json` declares
`first_opt_dynamics/v2`. It crosses 101 values
`R0 = 1.0, 1.1, ..., 11.0`, 101 normalized population-weighted non-home closure
totals `0.00, 0.01, ..., 1.00`, and cumulative infections, deaths, and YLL,
yielding 30,603 coordinates.

The ordered, restartable stages are:

1. `fixed` minimizes first-final at the exact closure total using up to 32
   feasible SLSQP starts, then records the closure allocation, first-final age
   distribution, and open second-final counterfactual. Its deterministic pool
   contains the uniform point, every plane-cube vertex, every adjacent polygon-
   edge midpoint, and distinct nearby feasible starts around those bases.
   Restart disagreement remains a hard validation error.
2. `continuation` reads that fixed terminal and independently searches for the
   minimum population-weighted susceptible-targeted coverage equivalent with
   efficacy `0.9` and `Rt <= 0.999999`, plus a best-found temporary buffer
   closure for absolute cumulative third-final burden after withdrawal.
   Vaccination records its equivalent age allocation and open second-final.
   Buffer records its allocation, controlled second-final, and reopened
   third-final. Its minimum-total secondary SLSQP search has a separate
   16-start cap; vaccination retains its independent 12-start setting.

For vaccination age group `a`, the inherited model convention is
`S_after[a] = S_before[a] - efficacy * coverage_equivalent[a]`, with
`0 <= coverage_equivalent[a] <= min(1, S_before[a] / efficacy)`. Aggregate
quantities are named `total_coverage_equivalent` and `equivalent_dose_count`.
The latter is the dose-equivalent count implied by this susceptible-targeted
model and must not be interpreted as a number of real vaccinated people.

The buffer branch uses deterministic repeated differential evolution, SLSQP
polishing, strict replay, and a stronger retry when primary repeat agreement is
absent. Within one natural absolute objective unit of the best-found third-final
value, a separate secondary search seeks minimum weighted buffer total. Final
`selection_agreement` requires both primary agreement and within-valley
secondary agreement. When either is unresolved, the cell keeps a warning and
the best-found feasible policy; it does not certify a global optimum. If the
secondary search also improves the strictly replayed primary objective, its
candidate replaces the earlier best-found baseline before the valley gap and
primary agreement are recorded. When the
reopened post-first state already has `Rt <= 1`, zero buffer is evaluated
directly. All later terminal values include earlier infections.

For a bounded local coordinate, use matching selectors in stage order:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_dynamics.run --stage fixed --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_dynamics.run --stage continuation --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

Both stages write deterministic gzip-compressed JSON shards under
`outputs/first_opt_dynamics/v2/{fixed,continuation}/shards/`, with at most 64
cells per shard. This avoids a one-file-per-coordinate layout. Hard stage
validation writes `fixed_validation.json` and `continuation_validation.json`.
Aggregation then writes a 30,603-row `summary.csv.gz`, a 1,224,120-row
`age_distributions.csv.gz`, `run_metadata.json`, and `validation.json` under
`outputs/first_opt_dynamics/v2/`; execution receipts and scheduler logs belong under
`logs/first_opt_dynamics/v2/`. The study produces no plots.

The code digest includes the Python, NumPy, and SciPy versions and every actual
shared model dependency used by this experiment. Runtime metadata records the
same versions. A shard whose configuration or code/runtime digest differs is
rejected instead of silently resumed.

The validation and aggregation commands are:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage fixed
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage continuation
.\.conda-env\python.exe -m experiments.first_opt_dynamics.aggregate
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage aggregate
```

The BSCC production DAG is a 20-element fixed compute array, hard fixed
validation, a 20-element continuation compute array, hard continuation
validation, aggregation, and aggregate validation. Each compute element uses
one full `v6_384` node with 96 CPU cores and `--mem=375G`. The compute and
post-processing launchers are under `experiments/first_opt_dynamics/slurm/`.
Deploy code/configuration only through `sync_to_server.ps1`; pull only the
validated result subtree to its identical local path after all required jobs
succeed and aggregate validation passes.

### Cumulative-infection closure transition refinement

Curated closure figures use the validated `first_opt_dynamics/v2` result.
The separate closure transition refinement and its
`v2_buffer_c_refinement_v1` companion are catalogued in the local
`archive/2026-12-18-unplotted-experiments/` inventory. The manifest gives the
original paths for recovery of the runner, configuration, results and receipts.

## Fixed-total screening studies

The latest v5_c/v6_d layer uses separate
`policy_dependency_refinement_<objective>_v1/` companions. v5_c changes only
accepted transition coordinates; v6_d can change the fixed-total first-stage
death optimum and therefore replaces every dependent withdrawal, minimum
vaccination and transition state/optimization at that coordinate. It retains
the same epidemiological model, risk target, vaccine efficacy and Rt target.
Original aggregates, prior companions and their validation stay immutable.
The independent verifier/promoter is
`analysis_pipeline.scripts.screening_policy_dependency_refinement`; raw
states, candidates, source fingerprints and eight-age vaccination coverage
use `exploration_pipeline/outputs/screening_policy_dependency_refinement/v3/`.
Consumers must layer the matching earlier transition patch first, then the
validated new summary and dependent vaccine allocations. New finite-search
reviews do not inherit the earlier optimization consensus or resource tie-break.

The v5_c/v7_c/v6_d/v6_y transition-threshold repair uses separate
`transition_refinement_<objective>_v1/` companions under the corresponding
`outputs/first_opt_screening_dynamics/<version>/` directory. These contain a
canonical buffer-only patch, cell manifest, independent review, metadata and
validation. Their full search histories remain under
`exploration_pipeline/outputs/screening_transition_objective_refinement/v1/`.
The local search fixes the original initial/vaccine strategies and reoptimizes
the matching infection/death/YLL target over the threshold band plus one grid
ring. `analysis_pipeline.scripts.screening_transition_objective_refinement`
independently replays every selected terminal state and incumbent before
promotion; it never replaces original aggregate files or original validation.
The four-case result-only plotter consumes the validated companions and can
redraw only its eight transition images. There is no new SLURM stage; the old
v6 cumulative-only companion below remains separate and unchanged. Search
warnings and finite-search limitations remain explicit.

The original `first_opt_screening_dynamics/v6` summary, shards, metadata, and
validation receipts remain immutable. A validated result-only companion under
`outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/` stores
1,766 refined cumulative-objective transition cells with initial
`1 < R_eff^post <= 1.6`, along with the source diagnostic table, atomic cells,
canonical patch, metadata, and validation. Matching source review receipts
belong under root `logs/first_opt_screening_dynamics/v6/transition_refinement_v1/`.
`analysis_pipeline.scripts.screening_transition_refinement [--check-only]`
promotes or verifies these completed results without a new model run, search,
or SLURM stage. The three curated cumulative-transition PNGs use this companion;
raw aggregate consumers continue to read the original data. Initial and vaccine
policies, other objectives, and outside-band cells are unchanged. See the
[analysis operating guide](../analysis_pipeline/README.md) for selective redraw
commands and the refinement's optimality and resource-tie limitations.

Both fixed-total screening families use four bounded rates for `0-19`,
`20-39`, `40-59`, and `60+`, the common 101-point R0 grid, 101 exact
population-weighted screening totals, and three objectives, yielding 30,603
coordinates per version. Each family has the same three calibrated versions as
the free study: `v5` reduces unit-rate effective infectiousness by 90% with
shape 3 and scale `2.6153859309891234` days; `v6` reduces it by 80% with scale
`3.477820939284191`; and `v7` reduces it by 70% with scale
`4.198179362913628`.

`second_opt_screening_dynamics/{v5,v6,v7}` minimizes cumulative second-final
burden at each exact total. Its local acceptance sequence, with the matching
configuration supplied to every command, is:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.validation --stage second_opt --workers 1 --config config/experiments/second_opt_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.aggregate --config config/experiments/second_opt_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.validation --stage aggregate --config config/experiments/second_opt_screening_dynamics_v5.json
```

It writes compressed second-opt shards, 30,603 summary rows, 489,648
pathway/phase/age rows, metadata, and validation receipts under the selected
`outputs/second_opt_screening_dynamics/{v5,v6,v7}/` tree. Its BSCC chain is a configurable
full-node compute array by default, followed by cell validation, aggregation,
and aggregate validation. Its submitter accepts a chunk count from 1 through
20 and records the actual count.

`first_opt_screening_dynamics/{v5,v6,v7}` mirrors the fixed-first continuation design:
the `fixed` stage minimizes first-final at the exact screening total, and the
dependent `continuation` stage computes minimum susceptible-targeted vaccination
and temporary buffer screening with its cumulative third final after withdrawal.
Its local acceptance sequence is:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage fixed --config config/experiments/first_opt_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage continuation --config config/experiments/first_opt_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.aggregate --config config/experiments/first_opt_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage aggregate --config config/experiments/first_opt_screening_dynamics_v5.json
```

It writes fixed and continuation shards, 30,603 summary rows, 1,224,120
pathway/phase/age rows, metadata, and validation receipts under the selected
`outputs/first_opt_screening_dynamics/{v5,v6,v7}/` tree. Its scheduler-resident chain has
six nodes: fixed array, fixed validation, continuation array, continuation
validation, aggregation, and aggregate validation. Both screening chains use
the experiment launchers under their `slurm/` directories, retain scheduler
logs under matching `logs/` trees, and permit local synchronization only after
every required job and aggregate gate succeeds. Restart disagreement is a
warning attached to the strictly replayed best-found fixed policy, not a hard
failure or a global-optimality certificate. A vaccination continuation that
strictly proves `Rt` remains above target at every age group's feasible coverage
bound is retained as `vaccination_infeasible`; its bound allocation and
second-final are evidence, not a minimum. Missing coordinates, other infeasible
policies, a malformed infeasibility certificate, stale provenance, an
incorrectly selected recorded result, and replay or aggregate-content mismatches
remain hard failures. Superseded screening artifacts are archived and their
shards are never reused by any active calibrated version.

From the authorized remote project root, the checked-in graph submitters are:

```bash
FIRST_OPT_SCREENING_RUN_VERSION=v5 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v5 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1

FIRST_OPT_SCREENING_RUN_VERSION=v6 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v6 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1

FIRST_OPT_SCREENING_RUN_VERSION=v7 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v7 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
```

These version-aware launchers default to `v5` and accept only `v5`, `v6`, or
`v7`; each resolves its matching configuration and output/log tree. Submitting
all six DAGs as shown consumes 48 submission slots. With four first-opt chunks
and one second-opt chunk per version, at most 15 exclusive nodes (1,440 CPU
cores) can run simultaneously, within the checked `MaxSubmit=50` and
`GrpCPU=1920` limits. Every transition remains scheduler-resident. Automatic
completion means per-version validation, synchronization to identical local
paths, local receipt verification, and then rendering all twelve formal
screening figures.

No formal study is a Snakemake target. Analysis must retain existing
`outputs/` artifacts unchanged and must not rerun optimizers; the explicit
transition-refinement promotion writes only its separate validated companion.

Before every remote submission, publish the current local working tree with
`.\sync_to_server.ps1` from PowerShell and follow
`docs/ServerSubmissionPolicy.md`. This deployment never uploads local formal
outputs or logs; validated remote results return through the separate result
synchronization phase.

The broader previous second-wave `fixed`, `free`, and `buffer` workflow and its
runtime artifacts were retired on 2026-09-07. The current 303-cell free-closure
study is a deliberately smaller, newly declared experiment and no active study depends
on that Git-ignored archive.

Fast software checks belong in pytest. A small scientific run uses the active
configuration with explicit objective/R0/total selectors as applicable rather
than introducing a separate smoke-test tier.

## Joint vaccination and transitional screening

The separate [joint experiment](joint_vaccination_transition/README.md) continues
validated objective-specific initial policies across v5/v6/v7 and four fixed R0
values. Its 367,236 terminal coordinates jointly allocate available vaccination
and transitional screening; protected vaccine mass persists after withdrawal.
The five-stage server graph uses 36 combination chunks and atomic row bundles.
Scientific outputs and logs have their own `joint_vaccination_transition/v1`
roots; figures remain temporary. It leaves the source experiments unchanged.

An explicitly selected `v1_recovery1` configuration provides isolated recovery
roots, preserving original `v1` artifacts. Its preflight audits old rows and
checkpoint prefixes before reuse; adopted rows retain their original manifest
and file hashes. Missing work and every hard gate run through a new complete
dependency chain. See the experiment guide for deployment and command options.

The joint study also supports a separately fingerprinted validation-only
revision after successful computation. It preserves original manifests and row
bytes, reruns the three postprocessing stages, and stores revised gates and
aggregates under the run's `validation_revisions/r1/` subtree. Its explicit
ledger is never a compute/preflight provenance exception; follow the joint
experiment guide for guarded preparation, submission and synchronization.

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

The retired refinement's sources, numerical contract and attempt identities
remain documented in the joint experiment guide and immutable logs. No failed
hard gate is weakened, and no successful subset proves global optimality.

The explicitly requested partial preview is copied, checked and rendered
independently from the 31 original elements confirmed `COMPLETED/0:0`, excluding
0/3/6/9/15. It covers 316,231 cells in seven infection, twelve death and twelve
YLL combinations. Allowlisted rows, receipts, provenance and SLURM logs are copied only into new
`outputs/joint_vaccination_transition/v3_partial_preview_p1/` and matching
`logs/` roots, with per-file hashes and selected-chunk source/audit checks.
The dedicated snapshot plotter has generated 31 six-panel figures at
3024 x 1920 pixels in
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`, labelled partial
with full validation pending. Existing data, v2 temporary images and curated
images stay unchanged; all 92 baseline files (80 images and twelve records)
passed preservation checks. See the joint experiment guide for the snapshot command
and scope; this preview does not satisfy full v3 acceptance or implement the
unimplemented mixed-job full-result synchronizer; that abandoned task is no
longer pending. Completed c1 replacements 9/15 are
not added to the fixed 31-image p1 snapshot.

A separate sequential-policy preview is complete from each p1 cell's
retained v2 vaccination-first/transitional-NPI-second comparator. Its result-only
entry point and six-panel definitions are documented in the joint experiment
guide. The 31 new 3024 x 1920 images belong only to
`figures/tmp/joint_vaccination_transition_sequential_p1/`; p1 data and all 111
prior images passed unchanged hash checks. All 316,231 fixed-vaccination checks
passed, with objective color scales matching the joint p1 preview and complete
warning provenance retained in the rendering receipt. It neither reoptimizes the sequential policies
nor constitutes full v3 acceptance.

## Sequential vaccination-first restart

The current authorized chunk0/12 continuation lives in `v2_restart_repair0_12_r1`.
`repair_pair.py` retains accepted B and applies the completed chunk24 repair's
two finite endpoint-aware C local passes and fresh whole-C audit.
`repair_pair_run.py` validates33 original results, repaired24 and new repairs0/12
under their respective manifests. Its six-task chain has two parallel compute
jobs; final acceptance requires42 successful physical tasks including the
accepted predecessors. Original failures, cancelled post-stages, code pins and
all histories remain intact. Monitoring stays paused; the dedicated sync/plot
route runs only on a requested check and after full acceptance.
See [the pair-repair contract](../docs/SequentialRepairPair.md).

The independent `v2_restart_repair16_spots_r1` follow-up targets chunk16
(`v6`, R0=5, deaths) on a552-cell rectangle including a one-cell halo.
`repair16_spots.py` freezes original B, runs a stronger primary-only global
search, one synchronous neighbor-start pass and a fresh non-adopting global
audit. Three12-element arrays use48 CPUs per element; four serial gates make40
physical tasks. Only strict death-score improvements can replace original
cells, and no smoothing or visual ranking is used. This isolated owner is not
automatically part of the active mixed36 result. See
[the spot-repair contract](../docs/SequentialRepair16Spots.md).
Its complete graph was accepted and released once as jobs38552244–38552250;
the three array parents each own indices0–11. The saved release receipt, rather
than a second submitter call, records the reviewed Slurm array-parent log
sentinel. Scientific completion remains pending.

The active independent study is `sequential_vaccination_transition/v2_restart`.
Its `simple_run.py` entry point uses the isolated v2_restart configuration and
outputs/logs. Each of 36 complete 101-by-101 combinations first optimizes and
audits vaccination without NPI, freezes B, then optimizes and audits only NPI.
All 367,236 cells must pass strict scientific and provenance gates before
aggregation, full-result synchronization and final temporary plotting.

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

This original40-task chain uses ordinary finite SLURM requests and verified scheduler
acceptance under the [submission policy](../docs/ServerSubmissionPolicy.md).
The former sequential v1 scheduler/release workflow is retired; historical
results, source recipe, numerical kernels and sample evidence are preserved.
See the [sequential experiment guide](sequential_vaccination_transition/README.md)
for execution and scientific contracts. No implementation or software test is
reported as a completed server computation.

The explicitly requested `partial_sync.py` path copies individually completed
combinations into the separate `v2_restart_partial_p1` output/log owners. After
hash, coordinate, fixed-B and recorded-audit checks, its dedicated plotter writes
clearly labelled unsmoothed partial figures under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`.
The remaining tasks continue unchanged, detailed histories stay remote and the
partial snapshot does not satisfy full-run acceptance. Commands and scope are in
the [sequential experiment guide](sequential_vaccination_transition/README.md).

The fixed mixed-source follow-up is `partial_mixed_sync.py`. It copies the 33
successful original chunks and accepted repaired chunk 24 into isolated
`v2_restart_partial_p2` owners, verifies both lineages and 34 complete grids,
and drives a separate 34-image tmp plotter. It excludes pending repairs 0/12 and
does not alter, poll or satisfy their final mixed acceptance chain.

## Vaccination and transitional-NPI time examples

The active result-selected Sequential time entry point is
`sequential_vaccination_transition/time_examples_immediate_c.py`, using saved
v6/R0=2 policies at initial screening15% and vaccine budget10%. Its four
prescribed phases are initial NPI0–300, vaccination300–400 under initial NPI,
immediate transitional NPI400–800 and withdrawal800–1000. At400 a single
10-per100,000 introduction transfers susceptible mass to infection-age-zero
cohorts in proportion to remaining susceptible population by age. Existing
cohorts, population and vaccine protection remain intact. There is no extra
wait, withdrawal seed, reoptimization or vaccine-effect delay.

Neither C nor withdrawal requires a final state. Each case has2,004 samples
through1000. Formal data/logs and matching analysis derived CSVs/receipts use
`v6_r0_2_time_examples_immediate_c`, with the same curated PNG names. The data
command supports `--check-only`. Previous60-day immediate-transition data and
figures are retained under the formal log's `before_fixed100/`; older delayed-
transition/full-tail results remain preserved. See the
[Sequential guide](sequential_vaccination_transition/README.md#selected-v6r02-time-examples).

`screening_transition_examples/run.py` supplies the two local `v6`, R0=3/initial
screening 25% time cases. It reuses the verified first-opt source and the existing
bounded phase simulator without editing frozen scientific source files. At the
simulated first endpoint it recalculates minimum vaccination (reopened Rt target
0.999999), delivers fixed age proportions linearly over 30 days with original NPI
retained and immediate 90% efficacy, then withdraws NPI. The no-vaccine case uses
the saved transitional allocation until its terminal state, then withdraws it.

Both cases use terminal-separated phases: residual infectious tails are moved
to natural removals, and subsequent epidemics receive a recorded 1e-10 seed
deducted from remaining susceptibility, with an independent 1e-12-seed comparison.
Every epidemic must pass two terminal windows and a future-infection bound within
the finite 10,000-day horizon. Formal CSV/NPZ curves, metadata and validation use
`outputs/screening_transition_examples/v6_r0_3_initial25/`; execution completion
uses the matching root `logs/` owner. Existing owners are never overwritten.
The source policy warnings, analytical/discrete differences and finite-search
limitations are retained. Commands are in the
[reproduction guide](../docs/ReproducibleWorkflow.md#vaccination-and-transitional-npi-time-examples).

The scheduled baseline uses `screening_transition_examples/run_day200.py`
and `scheduled_dynamics.py`. It retains the exact original figure's initial NPI,
transitional NPI and19.41469743% vaccine plan. Both paths switch on day200;
vaccination is uniform over60 days while initial NPI remains, followed by
withdrawal on day260. The no-vaccine path withdraws after the transitional
terminal state. Existing infection-age cohorts persist across switches, with the
effective infectious-duration distribution replaced for all cohorts; no permanent
isolation state, new seeds or cleared tails are introduced. The source numerical
step is unchanged, with a finite110,000-day terminal horizon for near-critical
tails and unchanged1e-7 future-incidence precision. Its isolated output/log
owner is `v6_r0_3_initial25_day200_60d_r3`; the previous30-day variant is preserved.

`screening_transition_examples/check_withdraw500.py` runs an isolated day500
withdrawal comparison using the same source policy and continuous-cohort solver.
It checks accepted source identities, switch-state continuity, mass conservation
and the unchanged terminal bound. The separate
`v6_r0_3_initial25_withdraw500_check` output owner stores CSV/NPZ curves and
`comparison.json`; its root log owner binds the completion. It refuses an
existing owner and preserves the day700 baseline. The preserved two-panel NPI
time figure consumes this day500 result. The paired vaccine figure keeps the
accepted day200–260 vaccination trajectory; both are result-only two-panel plots
from `analysis_pipeline.scripts.plot_screening_transition_time_curves`, with no
new numerical execution.

The current selected NPI window is generated by
`screening_transition_examples/run_withdraw550_day700.py`: initial NPI through
day200, transitional NPI through550, and unscreened continuation through700.
It reuses source policies and the existing continuous-cohort solver; no new
seed, infection-age reset or optimization occurs. Complete phase-state
continuity and mass balance are checked. Its separate output/log owner is
`v6_r0_3_initial25_withdraw550_day700`, with explicit fixed-window validation,
not an asymptotic-final-state claim. The vaccine curve reuses the accepted
day200–260 rollout and is displayed only through400. Vaccine protection is
still immediate at the configured90% efficacy, without an effect-delay model.

The direct-withdrawal reference uses
`screening_transition_examples/run_direct_withdraw200_day700.py`. It first
computes the same initial screening through200 and then continues unscreened
through700, with neither vaccination nor transitional NPI. The full infection-
age state is retained and compared with the accepted common initial trajectory;
source hashes, switch continuity, physical bounds and monotone cumulative
infections are checked. CSV/NPZ results, metadata and validation use the isolated
`v6_r0_3_initial25_direct_withdraw200_day700` formal output/log owner. Only after
that completed data stage may the separate direct-withdrawal plotter render
the new reference image. No other figure or source strategy is changed.
