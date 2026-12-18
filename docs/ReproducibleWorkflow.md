# Reproducible Workflow

This guide describes only the active repository. The root `Snakefile` is a
data-only workflow; pytest checks reusable software; retained scientific runs
include independent closure and screening prototypes, seven independent formal
age-structured United States optimization experiments, focused screening case
studies, and one single-group SIR mechanism benchmark.
The independent eight-age uniform-contact-scale rebound benchmark is
optimizer-free; its prediction grid and finite-day example are local, while
its independent time-evolution grid has a guarded BSCC workflow.
All four complete fixed-total experiments have declared BSCC SLURM chains.
Read-only formal-result entry points consume saved experiment artifacts.

## Temporary figure archive

The existing `figures/tmp/` files and their plotting sources are preserved
under their original relative paths in the local
`archive/2026-12-18-temporary-figures/` snapshot. `figures/tmp/` remains the
destination for newly rendered previews. Plotters used by formal clients,
tests, or frozen source manifests remain available at their original paths.

Commands marked as archived preview commands document local recovery. Restore
the named plotter and any archived imports to their original paths before
running them. To replay a saved Joint or sequential preview check that pins
earlier PNG hashes, restore those input PNGs to their original paths as well.
The local archive serves as a recovery snapshot.

The local `archive/2026-12-18-unplotted-experiments/` snapshot holds retired
experiment code and results that supported temporary previews. Its manifest
records the original paths and hashes. The dedicated plotters and historical
validation recipes in this guide refer to those paths for local recovery.

## Environment

The project keeps the analysis and Snakemake environments separate. From the
repository root, recreate them with:

```powershell
conda env create --prefix ./.conda-env --file environment_setup/environment.yml
conda create --prefix ./.snakemake-env -c conda-forge -c bioconda snakemake=9.22.0
```

For the server-compatible analysis environment, use
`environment_setup/environment.server.yml` with a project-local prefix.
Conda prefix environments are path-dependent: after moving or cloning the
repository, recreate them rather than trusting copied prefixes.

Raw and processed scientific data under `data_assets/` are generated, ignored
artifacts. Do not edit them manually or regenerate them merely because the
repository path changed. First verify whether they were copied as described in
the migration documentation.

## Data workflow

Live acquisition is explicit and is not part of the default Snakemake DAG:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
.\.conda-env\python.exe data_pipeline\acquisition\download_references.py
```

Validate the literature library separately:

```powershell
.\.conda-env\python.exe data_pipeline\validation\validate_references.py
```

Inspect and run the configured data DAG:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local
```

Build only the three preprocessing chains with:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

The default target builds and validates:

- the complete age-region mixing catalogue;
- the infection-fatality-rate curves; and
- the life-expectancy/YLL products.

The active mixing contract is v3/schema 3.0: 150 aligned regions, eight age
groups, four contact settings, and published-derived plus
population-reciprocal variants. There is no smoke product or legacy schema-v2
loader path. Data-rule logs belong under `data_pipeline/logs/`.

## Software verification

Run the full current test suite with:

```powershell
.\.conda-env\python.exe -m pytest -q
```

Pytest logs, cache, and temporary files belong under `tests/`. For concurrent
runs, give each process a distinct `--basetemp=tests/.pytest-tmp/<run-id>` and
`-o log_file=tests/logs/<run-id>.log`. The project has no independent
smoke-test workflow tier.

The test surface covers the parallel reusable closure and screening models,
their mutually exclusive control interfaces, pre-vaccination,
final state, epidemiology, optimizer, data-loader, data-pipeline, retained
exploration, and all seven formal-experiment contracts. It does not cover archived
formal payloads; focused tests do cover the active fixed-total scheduler and
artifact contracts.

## Retained closure and screening explorations

Active prototypes are listed in `exploration_pipeline/README.md`. They are:

- `20260722_china_age_region_closure_slices.py`;
- `20260729_us_age_region_closure_direct.py`;
- `20260729_us_age_region_fixed_contact_budget_deaths.py`;
- `20260729_us_age_region_fixed_contact_budget_grid.py`;
- `20260803_us_age_region_closure_fixed_total_landscape.py`; and
- `20260909_us_free_screening_effectiveness_sweep.py`.

Run a prototype explicitly after reading its parameters, for example:

```powershell
.\.conda-env\python.exe -B exploration_pipeline\prototypes\20260729_us_age_region_closure_direct.py
```

Prototype results and logs must remain under
`exploration_pipeline/outputs/` and `exploration_pipeline/logs/`. These
programs are exploratory entry points, not a shared production interface or a
formal result contract. Reusable calculations belong in `src/`.

The free-screening effectiveness sweep is run with:

```powershell
.\.conda-env\python.exe -B exploration_pipeline\prototypes\20260909_us_free_screening_effectiveness_sweep.py --workers 8
```

It calibrates the scale of the shape-3 Weibull survival curve against the
discrete infectiousness kernel for five unit-rate reductions: `90%`, `80%`,
`70%`, `60%`, and `50%`. Their approximate scales are `2.615386`, `3.477821`,
`4.198179`, `4.894063`, and `5.628904` days. Each profile uses 20 equally
spaced R0 values including `1` and `11`; one checkpoint owns all three
objectives at one profile/R0 coordinate, so the full contract comprises 100
checkpoint JSON files and 300 summary rows. For each objective, free
second-opt screening is compared with first-opt constrained to its
population-weighted screening total, and both first- and second-final states
are retained.

The runner writes `summary.csv`, `profile_calibration.csv`, `validation.json`,
`run_metadata.json`, and five three-panel PNGs beside its resumable cells under
`exploration_pipeline/outputs/free_screening_effectiveness_sweep/`. Its log is
`exploration_pipeline/logs/free_screening_effectiveness_sweep/run.log`. Once
all checkpoints are compatible, append `--plot-only` to revalidate and redraw
without repeating optimization. This is a screening-only exploratory run: it
does not consume closure controls or modify formal `outputs/`, formal `logs/`,
or root-level `figures/`.

The three 20260903 studies that imported the former formal second-wave package
were retired together with their helper code, tests, results, and logs. The
Git-ignored archive is not a runnable dependency.

## Formal experiment and analysis status

Run the self-contained single-group control-withdrawal benchmark locally with:

```powershell
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_grid
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_withdrawal_example
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation
```

This fixed, optimizer-free contract crosses 101 values `R0=1..11` and 101
direct reductions `u=0..1`, with `R_controlled = R0 * (1-u)` and initial
infected fraction `0.002`. The first command writes 10,201 rows to
`outputs/single_group_rebound_dynamics/final_state_grid.csv`; its metadata and
validation files are `final_state_grid_metadata.json` and
`final_state_grid_validation.json`. Its schema remains 3.0; fractions and
per-100,000 values are both retained. The second command independently writes the `R0=2`, `u=0.4` time
series to `withdrawal_example.csv`, with `withdrawal_example_metadata.json` and
`withdrawal_example_validation.json` beside it. This schema 4.0 CSV is a long
table keyed by `scenario`, containing `controlled_then_reopened` and
`no_control` rows with `time_days` and `phase_time_days`. To validate just the
example after an independent rerun, use
`.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation --artifact example`;
the default `--artifact all` checks both artifacts. The two run logs are
`logs/single_group_rebound_dynamics/grid.log` and
`logs/single_group_rebound_dynamics/withdrawal_example.log`. This small study
uses one active unversioned result/log root; reruns replace that current result
contract rather than creating another version directory.

The example remains a single-group exponential SIR model, with a mean
infectious period of `5.665 * Gamma(1 + 1/2.826) = 5.046195405173067` days.
This matches only the mean of the age-structured model's Weibull removal
distribution. The daily removal and baseline transmission rates are
`gamma=1/mean` and `beta=R0/mean`; control multiplies transmission by `1-u`.
Control is withdrawn exactly on day 300 from the actual epidemic state.
The cumulative total at withdrawal is a first-stage endpoint, and the
continued-control asymptotic final remains a separate reference.

The matching `no_control` comparison uses the same `R0=2` and initial infected
fraction `0.002` with `u=0` throughout. Both trajectories use 0.5-day samples
and exact event rows, and continue until infectious prevalence reaches
`1e-10`. Metadata records the event times in days, mean infectious period,
removal rate, and calibration provenance alongside both scenarios' endpoint
values. The figure's 600-day display limit does not truncate the saved
trajectories.

Run the independent United States eight-age uniform-contact-scale benchmark
locally in two separate stages and validate both artifacts:

```powershell
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage grid
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.validation
```

This 101 by 101 grid uses baseline `R0=1.0, 1.1, ..., 11.0` and a single
`s=0.00, 0.01, ..., 1.00` multiplying every entry of the reciprocal United
States eight-age contact matrix: `C_on=s C_base`; lifting returns to
`C_off=C_base`. It records cumulative NPI-on and NPI-off final sizes by age
and as population-weighted totals under
`outputs/age_contact_scale_rebound/final_state_grid.csv`. Its terminal
NPI-off branch presumes infinitesimal reintroduction after the NPI-on endpoint.
The independent `R0=2, s=0.6` time course instead lifts exactly on day 210
with residual infection, preserving its infection-age history without reseeding,
and compares `controlled_then_reopened` with
`no_npi`; the time axis is days. Its realized endpoint may differ slightly
from the grid's terminal-to-terminal prediction. `withdrawal_example.csv` and separate
`grid_metadata.json`, `grid_validation.json`, `example_metadata.json`, and
`example_validation.json` reside in the same output directory. Execution logs
reside under `logs/age_contact_scale_rebound/`. These two local artifacts have
no optimizer, Snakemake target, SLURM chain, or dependency on single-group
outputs.

To replace only this example and its existing 800-by-600-pixel figure at 300 DPI:

```powershell
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.validation --stage example
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_rebound --figure example --dpi 300
```

The separate `dynamics_v1` workflow recomputes all 10,201 coordinates by time
evolution. It preserves the same contacts, initial infection fraction, Weibull
profiles and `0.01`-day time step, but obtains both endpoints independently of
the final-state predictor. At two successive 50-day window endpoints, each
age group must have infectious fraction at most `1e-8`, cumulative increment
within that window at most `1e-7`, and discrete effective reproduction number
at most one. Each phase has a 1,000,000-day hard limit. Unconverged cells fail the
hard gate rather than becoming silently accepted endpoints.
At both accepted window endpoints, the conservative remaining-infections
bound must also be at most `1e-7` per age group. It uses the live infection-age
history and a frozen-susceptibility upper bound, independently of final-state
prediction, to detect long near-critical tails.

After the first phase, its simulated cumulative infections become removed
mass; baseline contacts are restored and `1e-8` of each age group's remaining
susceptible mass is reintroduced as infection. The second cumulative endpoint
includes both stages. Representative stricter-tolerance and smaller-seed
comparisons precede production; simulated/predicted differences are recorded
because the discrete dynamics and prediction have a finite-step discrepancy.

After reading [ServerSubmissionPolicy.md](ServerSubmissionPolicy.md), run
`sync_to_server.ps1` and its deployment checks immediately before bounded
remote preflight. The remote launcher is
`experiments/age_contact_scale_rebound/slurm/submit_dynamics.py`, with stage
execution through `slurm/dynamics.sbatch`. It submits the complete graph:

```text
bounded preflight sensitivity gate
    -> time-evolution compute array
    -> hard cell validation
    -> aggregation
    -> hard aggregate validation
```

`experiments.age_contact_scale_rebound.dynamics_run` exposes `manifest`,
`preflight`, `compute`, `validate-cells`, `aggregate`, and `validate-aggregate`
stages; validation also supports `--check-only`. Compute coordinates are
assigned through `--chunk-index`, `--chunk-count`, and `--workers`. Outputs and
logs are isolated under
`outputs/age_contact_scale_rebound/dynamics_v1/` and
`logs/age_contact_scale_rebound/dynamics_v1/`. After all recorded scheduler jobs
complete successfully and hard gates pass, use
`experiments/age_contact_scale_rebound/sync_dynamics_from_server.ps1` to pull
only the validated result/log subtrees and verify the local aggregate.
Original prediction files and figures remain unchanged. Job IDs and measured
timings belong in the submission/accounting receipts, not in reproduction
instructions.

The independent 303-cell local study is declared by
`config/experiments/second_wave_dynamics.json` and run with:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.run
```

It fixes the region to United States M49 code 840 and uses reciprocal Prem
contacts with WPP 2019 reference-year-2015 populations, Levin IFR, and WHO 2019
life expectancy/YLL weights. The grid contains 101 values
`R0 = 1.0, 1.1, ..., 11.0`; the objectives are cumulative infections, deaths,
and YLL. Each objective/R0 cell first minimizes the reopened-second absolute
cumulative burden over free school/work/other closure in `[0, 1]^3`, then
minimizes the first terminal burden at the selected weighted closure total.
Both policies are evaluated at both terminal states.

That cross-evaluation is also an optimizer safeguard. If matched-total first-opt
has a second-terminal objective below the initial free result by more than the
objective-specific tolerance, the selected total remains unchanged. The runner
uses the matched policy as the first feasible start for an up-to-eight-start
SLSQP refinement of second-final on that exact-total plane. It combines the
initial and refinement diagnostics and performs final QC on the refined second
policy. The fallback neither reruns DE nor reselects the closure total.

The contacts, demography, and WHO life table are United States-specific. Levin
IFR is the declared cross-population age metaregression rather than a United
States-only estimate.

The configuration sets `agreement_absolute_tolerances` to one natural absolute
unit for each objective. The runner divides this by the United States total
population before comparing normalized optimizer scores, so agreement means
within one infection, one expected death, or one YLL—not a shared per-capita
`1e-6` threshold. The initial path records `repeated_de_then_slsqp`; a triggered
fallback records `repeated_de_then_slsqp_with_fixed_total_crosscheck`. The DE
repeat count remains separate. Search disagreement and a stage for which all
numerical runs report an error enter the cell's QC warnings.

The default run uses eight spawned worker processes and pins each numerical
library to one thread. Use `--workers N` to change local process count. Repeated
`--objective` and repeated zero-based `--r0-index` options select an explicit
subset, for example:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.run --workers 1 --objective cumulative_infections --r0-index 0
```

Completed cells are written atomically and are reused only when their identity,
configuration hash, and code hash match. A conflicting or incomplete existing
cell causes a failure instead of silent overwrite. A complete run owns:

```text
experiments/second_wave_dynamics/     orchestration, model adapter, optimization, validation
outputs/second_wave_dynamics/v1/
  cells/                              303 resumable objective/R0 JSON files
  summary.csv                         303 objective/R0 rows
  age_distributions.csv               9,696 policy/phase/age rows
  run_metadata.json                   input/code/environment, timing, status, and QC provenance
  validation.json                     independent validation receipt
logs/second_wave_dynamics/v1/run.log  local execution log
```

`summary.csv` records both closure policies, their common weighted total, and
all three metrics at the first and reopened-second terminal states in normalized
and absolute units. `age_distributions.csv` records cumulative infection
fractions, infections, expected deaths, and expected YLL for every age group.
Second-terminal values include first-stage burden; they are not phase
increments. This run intentionally creates no figures.

After all 303 cells finish, validate the output independently with:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.validation
```

When all cells exist, the runner writes `complete` only if all 303 pass cell QC;
otherwise it writes `complete_with_warnings`. The validation command rebuilds
the declared United States contexts, strictly recomputes both saved policies,
regenerates the expected aggregate rows, and compares their complete content.
It also checks cell identity and provenance, solver diagnostics, bounds and
closure totals, both age distributions, cross-policy objective relations,
hashes, and run metadata. It writes `valid` only without errors or warnings;
otherwise a complete result with unresolved diagnostics is
`valid_with_warnings`. A full run exits successfully only for `complete`, and
the validator exits successfully only for `valid`; their warning states are
preserved but return a nonzero status.

### Fixed-intensity closure trade-off

From the repository root, run the local experiment and renderer.

```powershell
.\.conda-env\python.exe -B -m experiments.second_wave_dynamics.fixed_strength_tradeoff --workers 6
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_fixed_strength_tradeoff
```

At each $R_0=2,5,8$ and for each objective, the experiment sets the closure
intensity $U=\sum_s q_s c_s$ to that of the accepted free-closure
post-withdrawal policy. The setting shares $q_s$ are computed from the
reciprocal, population-weighted baseline contacts for school, work, and
other. The experiment places 8192 scrambled Sobol points in the feasible
two-dimensional section, evaluates its vertices and 256 points per edge,
and strictly replays both saved policies. Each case checks its policy bounds,
fixed intensity, and source replay. The case also checks that neither
sampled minimum improves on its saved optimum by more than $10^{-8}$ per
resident. Its `validation.json` records source hashes and source
warnings beside `points.npz` under
`outputs/closure_fixed_strength_tradeoff/v1/r0_<R0>_<objective>/`.
Execution logs belong under `logs/closure_fixed_strength_tradeoff/v1/`.

The renderer writes six 2851 × 1805 PNGs at 720 DPI under
`figures/plots/npi_off_closure_{c,d}/`, named
`npi_off_closure_{c,d}_r0_{2,5,8}_fixed_strength_tradeoff.png`.
The regular layout follows the v6 deaths screening trade-off figures.
The horizontal axis is on-intervention burden $J_{\mathrm{on}}$, and the
vertical axis is the additional burden $J_{\mathrm{post}}-J_{\mathrm{on}}$.
Infections use percent of population and percentage points, and deaths use
counts per 100,000 population. Points and policy markers share the continuous
`managua` gradient for the withdrawal reproduction number. The color bar uses
linear tick positions and highlights $1.0$ at the dark-purple midpoint.
Diagonal guides mark equal post-withdrawal burden. Both
commands accept `--r0` and `--objective` to select cases. The experiment
preserves existing case outputs. Use the renderer to reproduce figures from
completed cases and pass `--overwrite` to replace the selected PNGs in place.

### Free-screening second-opt experiment

The independent local screening family is declared by the `v5`, `v6`, and `v7`
configurations and run with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v7.json
```

It uses the same declared United States reciprocal contacts, 2015 population,
Levin IFR, WHO 2019 life-expectancy/YLL weights, 101-point R0 grid, and three
objectives as the local free-closure study. Each of 303 objective/R0 cells
free-optimizes four bounded screening rates (`0-19`, `20-39`, `40-59`, `60+`)
for absolute cumulative second-final. All use shape 3 in
`q(tau) = exp[-(tau / scale)^3]`: `v5`, `v6`, and `v7` use scales
`2.6153859309891234`, `3.477820939284191`, and `4.198179362913628` days for
90%, 80%, and 70% unit-rate effective-infectiousness reductions. Screening is applied in the first phase
and completely withdrawn in the second; terminal-separated phase parameters
use zero infection-age memory.

The runner then minimizes first-final at the same population-weighted screening
total chosen by second-opt and strictly evaluates both policies at both
terminal states. The general DE/SLSQP backend remains
`src/optimizers/search.py`; `src/optimizers/screening.py` supplies deterministic
feasible starts for the four-control fixed-total plane. Repeated `--objective`
and zero-based `--r0-index` arguments select a deliberate subset; the default
uses eight local workers.

The complete declared artifact layout is:

```text
experiments/free_screening_dynamics/     configuration, model, optimization, run, validation
outputs/free_screening_dynamics/{v5,v6,v7}/
  cells/                                 303 resumable objective/R0 JSON files
  summary.csv                            303 objective/R0 rows
  age_distributions.csv                  9,696 policy/phase/age rows
  run_metadata.json                      code/config/input/runtime provenance
  validation.json                        independent validation receipt
logs/free_screening_dynamics/{v5,v6,v7}/run.log  local execution log
```

The aggregates retain second-opt and matched-total first-opt screening rates,
their shared weighted total, and first/second cumulative infections, deaths,
and YLL in normalized and United States absolute units. The long table records
both policies, both phases, and all eight model age groups. Validate with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v7.json
```

The validator reloads the declared inputs and strictly replays the saved
policies before checking cells, aggregate content, resource equality, age
distributions, hashes, QC, and provenance. This experiment creates no figure
and is currently local-only: it has no Snakemake target, SLURM launcher, or
remote production chain. Each profile uses a new isolated output tree.
Superseded configurations and artifacts are archived and cannot be selected by
the active configuration or analysis interfaces.

### V6 susceptible ensemble

`experiments.free_screening_susceptible_ensemble.free_screening_susceptible_ensemble` draws candidate eight-age
susceptible fractions independently from Uniform(0,1), with NumPy's seeded
generator initialized at `20261206`. It accepts the first 1,000 distinct
profiles with unscreened $R_{\mathrm{eff}}>1$ at $R_0=2$. Each integer $R_0$
from 2 to 11 and each of the two objectives receives this same ensemble.
The v6 unscreened transmission matrix scales with $R_0$, so all shared
profiles also meet the initial threshold at the higher values.

The state fixes $S_i+R_i=1$ and $I_i=0$ in each age group and uses the v6
largest-terminal-solution convention. Both objectives use free second-opt.
Final infections include the starting removed fractions. Final deaths apply
the age-specific IFR to the same cumulative removed fractions, so initial
deaths enter the total once. The aggregate stores per-population values.

The BSCC entry point is `experiments.free_screening_susceptible_ensemble.free_screening_susceptible_submit`.
The active ensemble drivers, clients and launchers are in
`experiments/free_screening_susceptible_ensemble/`. When an accepted
execution manifest already exists, staging verifies and reuses its frozen
runtime and deployment request at their recorded paths.
After the deployment and resource checks in the server submission policy,
the job graph runs preflight, 20 array elements, cell validation, aggregation,
and aggregate validation. Each array element owns one objective and one $R_0$.
The submitter's `--stage-manifest` command freezes a copy of the code,
configuration, and six inputs under `logs/free_screening_susceptible_ensemble/v1/runtime/`.
The execution manifest and submission receipts belong to the same log owner.
The sample table, immutable
manifest, result shards, aggregate, and validation use
`outputs/free_screening_susceptible_ensemble/v1/`.

The local client verifies all 24 Slurm tasks, the two scientific gates, and
transfer hashes before generating the preview. Run one bounded check with the
exact released submission receipt:

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_client --receipt 'path/to/released-receipt.json' --check
```

To rerender from accepted local files:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_ensemble
```

The plot combines per-$R_0$ empirical violins for the two optimized objectives.
It writes `figures/tmp/screening_v6_susceptible_ensemble_final_burden.png` and
binds the preview to the accepted tables in the corresponding analysis log.

The `critical_review_v1` sibling uses the accepted `v1` runtime and results.
It selects 73 infection cases with restart gaps above one percentage point and
54 death cases with gaps above 10 per 100,000. The review searches both sides
of the post-withdrawal reproduction threshold and samples the threshold
contour. Replacement requires a lower objective than the archived value and
the incumbent under two stricter replay tolerances, with a numerical margin.
The reviewed aggregate uses a separate output owner and retains original search
diagnostic columns as provenance. The audit table holds the follow-up search
records and adoption decisions.

The local review client checks the released receipt, accounting, and both gates
before synchronizing the new data and rendering the comparison. Run one check
with the precise released receipt, or use `--watch` in the local background
process for end-to-end delivery:

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_critical_client --receipt 'path/to/released-review-receipt.json' --check
```

The comparison is `figures/tmp/screening_v6_susceptible_critical_review_comparison.png`.

The `critical_review_v2` extension lowers the archived restart-gap criteria to
0.1 infection percentage points and 1 death per 100,000. It evaluates the 28
additional coordinates with the same frozen two-branch search and two strict
replays. The 127 earlier decisions and original 20,000-row table are hash-pinned.
The extension transfers a separate 155-case audit and derived full ensemble.

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_critical_extension_client --receipt 'path/to/released-extension-receipt.json' --check
```

The new comparison is `figures/tmp/screening_v6_susceptible_critical_review_155_comparison.png`.

Render the supplementary figure from the accepted merged results:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_susceptible_final_burden
```

The output is `figures/plots/screening_v6_susceptible_ensemble/screening_v6_susceptible_ensemble_final_burden.png`.
It shows the reviewed empirical distribution for each objective and $R_0$.
The validation and source hashes accompany the figure in
`analysis_pipeline/logs/free_screening_susceptible_ensemble/critical_review_v2/supplementary_plot_receipt.json`.

### V6 susceptible lower-bound ensemble

Build the reference bounds, then stage the additive launch manifest locally.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.build_screening_v6_susceptible_lower_bounds
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_submit --stage-manifest
```

Each reference uses the post-withdrawal age distribution of the second-opt
policy in the validated cumulative-infections or deaths figure at integer
$R_0=2,\ldots,11$. The builder saves `reference_bounds.json` in
`logs/free_screening_susceptible_ensemble/lower_bound_v1/`. Use the matching
deployment request under the server submission policy.

```powershell
$lowerBoundDeployment = 'logs/free_screening_susceptible_ensemble/lower_bound_v1/deployment_request.json'
.\sync_to_server.ps1 -DryRun -AdditiveManifest $lowerBoundDeployment
.\sync_to_server.ps1 -AdditiveManifest $lowerBoundDeployment
```

The held chain
pins the original v6 runtime and runs preflight, 20 compute elements,
cell validation, aggregation and aggregate validation.

Each case uses a separate deterministic stream to draw 1,000 distinct
states uniformly above the eight age-specific lower bounds, keeping only
states with unscreened initial $R_{\mathrm{eff}}>1$. The experiment optimizes
the final burden and strictly replays the selected policies.
Run one bounded local check with the exact released receipt.

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_client --receipt 'path/to/released-lower-bound-receipt.json' --check
```

After verifying the 24 Slurm tasks and scientific gates, the client transfers
`samples.csv`, `manifest.json`, `cells_validation.json`, `results.csv.gz`
and `validation.json` under
`outputs/free_screening_susceptible_ensemble/lower_bound_v1/` and the 48
scheduler streams under the matching log owner, then renders the preview.
Rerender from accepted local data with the preview entry point.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_lower_bound
```

The preview is `figures/tmp/screening_v6_susceptible_lower_bound_final_burden.png`.
Its render receipt is
`analysis_pipeline/logs/free_screening_susceptible_ensemble/lower_bound_v1/plot_receipt.json`.

#### V6 susceptible lower-bound review

The review reads the accepted lower-bound run's 20,000 results and
case-specific initial states. Its 317 targets are the archived restart
gaps strictly above 0.1 percentage points for cumulative infections or
1 death per 100,000 population for deaths. The frozen `critical_review_v1`
search checks both withdrawal branches and the threshold contour.
It evaluates the original and candidate policies with two strict replays
and adopts a candidate with a lower final burden under both.

Stage the review launch manifest and deploy its additive request under the
server submission policy.

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_review_submit --stage-manifest
$lowerBoundReviewDeployment = 'logs/free_screening_susceptible_ensemble/lower_bound_review_v1/deployment_request.json'
.\sync_to_server.ps1 -DryRun -AdditiveManifest $lowerBoundReviewDeployment
.\sync_to_server.ps1 -AdditiveManifest $lowerBoundReviewDeployment
```

The held chain runs preflight, a compute array, cell validation,
aggregation and aggregate validation. The accepted audit and derived
ensemble use `outputs/free_screening_susceptible_ensemble/lower_bound_review_v1/`
with the corresponding `logs/` owner. Run one bounded local check with
the exact released receipt.

```powershell
.\.conda-env\python.exe -B -m experiments.free_screening_susceptible_ensemble.free_screening_susceptible_lower_bound_review_client --receipt 'path/to/released-lower-bound-review-receipt.json' --check
```

The client checks both scientific gates and transfers `targets.json`,
`cells_validation.json`, `audit.csv.gz`, `results.csv.gz` and
`validation.json` along with the stdout and stderr for each physical task.
The comparison goes to
`figures/tmp/screening_v6_susceptible_lower_bound_review_comparison.png`.
Render it from the accepted local files with
`python -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_lower_bound_review`.

Render the supplementary lower-bound figure from the accepted final
20,000-row aggregate with 317 verified improvements.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_susceptible_lower_bound_final_burden
```

The two panels show final empirical distributions for cumulative infections
and deaths on a 2760 × 1095 canvas. The output is
`figures/plots/screening_v6_susceptible_ensemble/screening_v6_susceptible_lower_bound_final_burden.png`.
Its source and render receipt is
`analysis_pipeline/logs/free_screening_susceptible_ensemble/lower_bound_review_v1/supplementary_plot_receipt.json`.

### Free NPI-on screening continuation experiment

The independent `free_npi_on_screening_continuations/{v5,v6,v7}` experiment
starts from the corresponding validated free-screening `matched_total_first_opt`
policy and eight-age first-final state for each of 303 objective/R0 cells. It
does not rerun the free policy optimization. Its new versioned configurations
select the same United States contacts, age/risk weights, and calibrated
screening profiles. The existing minimum-vaccination optimizer yields coverage,
eight-age allocation, and a post-vaccination second final (or an explicit
infeasibility certificate); the transitional-screening optimizer yields four
rates, weighted total, second final under the transition, and cumulative third
final after lifting it.

Before computation, the reuse stage compares validated fixed-total
first-opt continuation cells to the free-source cell. Reuse requires matching
screening total, all four rates, and the eight-age first-final state, with
source/shard provenance checks. A neighboring 0.01-grid total is never a
substitute. The remaining cells are computed into a new, resumable tree:

```text
outputs/free_npi_on_screening_continuations/{v5,v6,v7}/
  reuse_manifest.json
  cells/                         one JSON per objective/R0 cell
  cells_validation.json
  summary.csv                    303 objective/R0 rows
  age_distributions.csv          12,120 phase/age rows
  run_metadata.json              aggregated-status artifact/source provenance
  validation.json                valid/valid_with_warnings, zero errors
logs/free_npi_on_screening_continuations/{v5,v6,v7}/
```

The stages are separate. A bounded `v6`, `R0=3` local calculation is:

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage reuse
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage compute --r0-index 20 --workers 3
```

For a complete version, distribute `--stage compute` over disjoint
`--chunk-index` values `0` through `--chunk-count - 1`, then run the hard
gates in order (shown for `v6`):

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage validate-cells
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage aggregate
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.postprocess --version v6 --stage validate-aggregate
```

The full BSCC run uses scheduler-resident dependencies between these stages.
The validated `free_screening_dynamics/{v5,v6,v7}` source results were produced
locally and are not transferred by `sync_to_server.ps1`. Before submission,
verify each source receipt and transfer a missing source tree to the identical
remote `outputs/` path; do not overwrite an existing, differing result tree.
The launcher checks all 303 source cells before its first `sbatch` call.
Only a successful aggregate receipt permits local synchronization and
result-only rendering. Neither the free-screening source nor the fixed-total
continuation output is modified.

### Two-age-group screening coupling

Run the local experiment and render its validated landscape:

```powershell
.\.conda-env\python.exe -B -m experiments.two_group_screening_coupling.run
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling
```

The v6 experiment aggregates the validated reciprocal eight-age US inputs
into groups 0–39 and 40+ by default. To aggregate the same source age bands
into groups 0–29 and 30+, run:

```powershell
.\.conda-env\python.exe -B -m experiments.two_group_screening_coupling.run --age-cutoff 30
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling --age-cutoff 30
```

To evaluate the 30-year split at open $R_0=4$, pass `--r0 4` to both commands.

```powershell
.\.conda-env\python.exe -B -m experiments.two_group_screening_coupling.run --age-cutoff 30 --r0 4
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling --age-cutoff 30 --r0 4
```

The default coefficients are $1,0.8,0.6,0.4,0.2,0$. Pass `--couplings`
to both commands to select five or six distinct coefficients in `[0,1]` in the
supplied order. For the 30-year split at $R_0=4$ with $0.1$ included, run

```powershell
.\.conda-env\python.exe -B -m experiments.two_group_screening_coupling.run --age-cutoff 30 --r0 4 --couplings 1 0.8 0.4 0.2 0.1 0
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling --age-cutoff 30 --r0 4 --couplings 1 0.8 0.4 0.2 0.1 0 --tight-vertical
```

The optional `--tight-vertical` flag trims 60 pixels from both the top and
bottom at 300 dpi and preserves the figure width and panel sizes.

To render a combined preview from the accepted data for this case, run

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling --age-cutoff 30 --r0 4 --couplings 1 0.8 0.4 0.2 0.1 0 --combined
```

For the curated five-column figure at the same age split and $R_0$, run

```powershell
.\.conda-env\python.exe -B -m experiments.two_group_screening_coupling.run --age-cutoff 30 --r0 4 --couplings 1 0.5 0.2 0.1 0
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_two_group_screening_coupling --age-cutoff 30 --r0 4 --couplings 1 0.5 0.2 0.1 0 --combined
```

The combined layout places cumulative infections above deaths and aligns
the selected couplings by column. Each row shares a color scale, and the figure
shares a legend for the threshold and grid-minimum markers. This layout
sets its own margins.

For each selected coupling $k_p$, the experiment multiplies the
cross-group contacts by $k_p$ and recalibrates open
transmission to the selected $R_0$, which defaults to 3. The figure titles
denote the coupling by $\kappa$.
Both group-specific screening rates range from 0% to 100% in 1 percentage point
steps. Each coupling has 10,201 policies. A five-coupling run contains 51,005
policies and a six-coupling run contains 61,206. Each policy is evaluated
through the screened terminal state and the terminal state after complete withdrawal.
Grid minima use the cumulative infections or deaths after withdrawal.

The experiment writes `landscape.csv.gz`, `metadata.json`, and
`validation.json` under `outputs/two_group_screening_coupling/v1/`. The
preview command reads those files and writes `cumulative_infections.png`
and `deaths.png` under `figures/tmp/two_group_screening_coupling/`. Each
figure uses a common scale across couplings, marks an objective's grid
minimum and shows its $R_\mathrm{eff}=1$ boundary at withdrawal where it occurs.
The figure scales are percent of population for cumulative infections and
deaths per 100,000 population. Source and figure hashes are recorded in
`analysis_pipeline/logs/two_group_screening_coupling/v1/plot_receipt.json`.
With `--age-cutoff 30`, the run uses `outputs/two_group_screening_coupling/v1_age30/`,
the preview uses `figures/tmp/two_group_screening_coupling/age30/`, and the
receipt is `analysis_pipeline/logs/two_group_screening_coupling/v1_age30/plot_receipt.json`.
With `--age-cutoff 30 --r0 4`, the run uses
`outputs/two_group_screening_coupling/v1_age30_r0_4/`, the preview uses
`figures/tmp/two_group_screening_coupling/age30/r0_4/`, and the receipt is
`analysis_pipeline/logs/two_group_screening_coupling/v1_age30_r0_4/plot_receipt.json`.
At the default 40-year boundary, `--r0 4` uses `v1_r0_4/` under the same
results and logs roots and `figures/tmp/two_group_screening_coupling/r0_4/`
for the preview.
The 30-year split at $R_0=4$ with `--couplings 1 0.8 0.4 0.2 0.1 0` uses
`outputs/two_group_screening_coupling/v1_age30_r0_4_k_1_0.8_0.4_0.2_0.1_0/`.
Its previews are in
`figures/tmp/two_group_screening_coupling/age30/r0_4/k_1_0.8_0.4_0.2_0.1_0/`,
and the plot receipt is in
`analysis_pipeline/logs/two_group_screening_coupling/v1_age30_r0_4_k_1_0.8_0.4_0.2_0.1_0/plot_receipt.json`.
The combined preview writes `cumulative_infections_and_deaths.png` beside the
separate images and `combined_plot_receipt.json` beside the separate plot
receipt.
The five-coupling command reads the accepted landscape in
`outputs/two_group_screening_coupling/v1_age30_r0_4_k_1_0.5_0.2_0.1_0/` and
writes the 3500 × 1510
[combined figure](../figures/plots/two_group_screening_coupling_age30_r0_4/cumulative_infections_and_deaths.png).
Its formal receipt is
`analysis_pipeline/logs/two_group_screening_coupling/v1_age30_r0_4_k_1_0.5_0.2_0.1_0/curated_combined_plot_receipt.json`.
For a verification copy, pass `--output-directory` with a fresh path under
`figures/tmp/`. The renderer uses a separate receipt for that destination.
Use `--receipt-path` to choose a path under `analysis_pipeline/logs/`.

### Screening boundary final-state grid

Run the local, optimizer-free boundary grid with the existing `v6` scientific
configuration and fixed `R0=3`, then independently validate its saved arrays:

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --workers 8
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation
```

The experiment reads `config/experiments/free_screening_dynamics_v6.json`.
For each of six pairs of the screening bands `0-19`, `20-39`, `40-59`, `60+`,
fix the pair at `(0,0)`, `(0,1)`, `(1,0)`, or `(1,1)` and sweep the remaining
two rates independently over `0.00, 0.01, ..., 1.00`. The 24 cases each retain
10,201 points, giving 244,824 stored points including shared boundaries.
NPI-on is the screened first final; NPI-off is the cumulative second final
after complete withdrawal, using the major-outbreak branch in the
infinitesimal-reintroduction limit rather than a fixed-day trajectory.

The runner writes 24 compressed case NPZ files, `cases.csv`, and
`run_metadata.json` under `outputs/screening_boundary_grid/v6_r0_3/`, with
logs under `logs/screening_boundary_grid/v6_r0_3/`. The NPZ axes identify both
free-band rates, the NPI-on/NPI-off phase order, infections/deaths/YLL outcome
order, and eight model ages. `screening_rates` has shape `(101,101,4)`,
`cumulative_fraction` has shape `(101,101,2,8)`, and normalized/absolute totals
have shape `(101,101,2,3)`; the artifacts also retain absolute age-specific
burden distributions. The validator writes `validation.json` after checking
shapes, finiteness, mass bounds, phase ordering, risk-weighted totals,
final-state equation residuals at every point, duplicate boundary consistency,
and deterministic model replay samples. The runner performs this validation
before marking completion; the separate command repeats it independently.

A small scientific verification keeps all 24 cases but changes both free
rate axes to three points, writing to the isolated `v6_r0_3_grid_3/` output
and log subtrees:

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --grid-count 3 --workers 2
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation --grid-count 3
```

There is no experiment-specific Snakemake rule or SLURM launcher.

### Fixed-intensity screening tradeoff

Run the local v6 experiment for $R_0=5$, then render the figure from its
validated data. If the validated data already exist, run the second command.

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.fixed_strength_tradeoff --workers 4
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_fixed_strength_tradeoff
```

The experiment takes the exact population-weighted screening intensity from
the validated post-withdrawal reference for cumulative infections, about
59.4953%. It evaluates deterministic Sobol samples of the feasible allocations
at that total, including boundary faces. It also replays the post-withdrawal
reference and searches for the best on-intervention result at the same total.
The resulting `points.npz` and `validation.json` are under
`outputs/screening_boundary_grid/v6_r0_5_fixed_strength_tradeoff_v1/`.
The second command writes
`figures/plots/npi_off_screening_v6_c/npi_off_screening_v6_c_r0_5_fixed_strength_tradeoff.png`.
The default canvas is 3.96 × 2.508 inches, matching the screening-total figure
at 2851 × 1805 pixels and 720 DPI.

Select $R_0$ and the objective explicitly to render the other cases.
The following commands run and render the $R_0=2$ deaths case.

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.fixed_strength_tradeoff --r0 2 --objective deaths
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_fixed_strength_tradeoff --r0 2 --objective deaths
```

The figure set covers both cumulative infections and deaths at $R_0=2,5,8$.
Each run uses the validated penalty-sweep
post-withdrawal baseline for its own reproduction number and objective, so the
two strategies within a case have the same exact screening intensity. Run only
the renderer when that case already has validated results.

Data are stored under
`outputs/screening_boundary_grid/v6_r0_<R0>_fixed_strength_tradeoff<suffix>_v1/`.
Use an empty suffix for infections and `_deaths` for deaths. The renderer writes
`npi_off_screening_v6_<c_or_d>_r0_<R0>_fixed_strength_tradeoff.png` under
`figures/plots/npi_off_screening_v6_c/` for infections or
`figures/plots/npi_off_screening_v6_d/` for deaths. Add `--preview` to
write the same filename under `figures/tmp/`. All six default curated figures
and the standard previews use the 3.96 × 2.508 inch screening-total canvas,
giving 2851 × 1805 pixels at 720 DPI. Deaths are expressed per 100,000 people.
Points and policy markers share the continuous `managua` gradient for the
withdrawal reproduction number. In both layouts, the color bar places its
ticks on a linear scale and emphasizes $1.0$ at the dark-purple midpoint.

Add `--compact` to render the separate compact versions at the default
300 DPI. The deaths figures use the 2.16 × 1.60 inch framework final-state
canvas, or 648 × 480 pixels. The three cumulative-infections figures use
1166 × 864 pixels, matching the combined height of the framework
contact-preference and final-state figures. The renderer writes
`npi_off_screening_v6_<c_or_d>_r0_<R0>_fixed_strength_tradeoff_compact.png`
under `figures/plots/framework_illustration/` for infections or
`figures/plots/npi_off_screening_v6_d/` for deaths. Combine `--compact`
and `--preview` to write the compact file under `figures/tmp/`.

### Screening penalty case study

Run the local `v6`, `R0=3` comparison and independently validate its saved data:

```powershell
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --workers 8
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.validation
```

`config/experiments/screening_penalty_case_study_v6_r0_3.json` references the
existing `free_screening_dynamics_v6.json` scientific inputs. For each NPI-off
primary objective (infections, deaths, YLL), one unpenalized best-found
baseline is compared with four penalty-minimizing strategies at relative
loss caps 0.1%, 0.5%, 1%, 2%, 5%. The original 48 records save the four screening
rates and all three outcomes/penalties, allowing direct comparison of resource
use, fairness, and older-age preference. Actual losses may be below their cap.
The independent `first_final/` addition supplies 15 policies minimizing the
same health objective at the first final, for 63 combined records.
Each cap bounds only the selected primary NPI-off outcome; increases in other
outcomes or NPI-on burdens can exceed it and must be read from the comparisons.
The explicit penalty definitions are in [`experiments/README.md`](../experiments/README.md).

The default `--stage all` computes policies and deduplicated trajectories.
After raw objective-specific optimization, candidate policies are shared across
all objectives and penalties, briefly refined, and reselected for each loss
cap. Final tables and trajectories read `selected_policies.json`, which binds
the selected policies and shared candidates to raw-result and selection-code
hashes. `--stage optimize` includes this selection; `--stage trajectories`
creates a missing compatible selection and resumes the selected trajectories.
For separate compatible stages, use:

```powershell
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --stage optimize --workers 8
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --stage trajectories --workers 8
```

Outputs under `outputs/screening_penalty_case_study/v6_r0_3/` are the three
`optimization/{objective}.json` raw search records, `selected_policies.json`,
48-row `policies.csv`, 144-row
`penalty_comparison.csv`, `final_states.npz`, deduplicated
`trajectories/{rates_sha256_20}.npz`, 48-row `trajectories_index.csv`, 96-row
`trajectory_comparison.csv` (incidence peaks/times, terminal burdens, matching
baseline changes, and final-state reference differences),
`run_metadata.json`, and `validation.json`. Execution logs remain under
`logs/screening_penalty_case_study/v6_r0_3/`.

Final-state deaths and YLL directly weight final cumulative infections.
Trajectory deaths/YLL instead weight naturally removed counts, obtained by
convolving infection cohorts with the removal CDF without screening. The YLL
weight already includes IFR. NPI-on uses the common initial state; NPI-off
starts from the strict first final with common small infection reintroduction
and includes completed first-phase burdens. Phase times are independent, and
a smaller seed checks reintroduction-size sensitivity. The 5,000-day
`max_phase_days` setting is an initial horizon that doubles for unconverged
phases up to 64 times its initial duration, using rolling infection-age
windows; diagnostics retain actual end times and `horizon_extensions`.
The saved validation checks final-state replay, feasibility and loss bounds, weighted
outcomes and penalty changes, trajectory accounting, and seed agreement.
Differences between the existing discrete-time trajectories and analytical
final-state predictions are retained; a discrepancy above `1e-4` relative is
reported as a warning. Loss caps constrain strict final-state predictions,
while the trajectory comparison reports the separately simulated changes.
No trajectory endpoint is forced to match a prediction.
The numerical strategies are best-found, not certified global optima. The
entry point creates data only; there is no plot, Snakemake target, or SLURM stage.

Inspect `validation.json` before using the data: the generated main dataset
retains `invalid` status for its original truncated smaller-seed record and two
seed-sensitivity errors. Supplementary diagnostics must remain separate from
the main receipt and must not replace the shared `1e-8` primary trajectories.

Run the targeted supplemental seed diagnostic with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.seed_extension
```

The command accepts optional `--config`, keeping the original configuration
unchanged by default. It replays only policy `183ee9b6eb9ea52cc3ce` at seeds
`1e-10` and `1e-12`, with an initial 10,000-day horizon and maximum 640,000 days.
Outputs are `extensions/183ee9b6eb9ea52cc3ce_seed_{1e-10,1e-12}.npz`,
`extensions/metadata.json`, and `extensions/validation.json` under the main
output root; logs use `logs/screening_penalty_case_study/v6_r0_3/seed_extension.log`.
The original trajectory files, metadata, and failed receipt remain unchanged.
Read the supplemental receipt's scope and separate original/completed seed-pair
results: its validity covers only these diagnostics and never supersedes the
main validation status or replaces the common-seed comparisons. The completed
extension receipt is `valid`, with both smaller seeds converged, but the
original `1e-8` versus completed `1e-10` death/YLL differences still exceed
the unchanged tolerance. Preserve both receipts when interpreting the data.

Add the fourth penalty using the original saved baselines and candidates:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final --workers 3
```

The separate entry point supports `--stage all` (default), `--stage optimize`,
and `--stage trajectories`. For each of the three health objectives and five
caps, it minimizes `J_first(s)/J_first(s_baseline)` subject to
`J_second(s) <= (1+loss_cap)*J_second(s_baseline)`. Metric kinds match between
first and second finals; the first-final penalty reduction and second-final
loss use their respective baseline phases as denominators. The original
objective-specific second-final baseline policy supplies both references and
is never reoptimized by this addition.

New results live only under
`outputs/screening_penalty_case_study/v6_r0_3/first_final/`: per-objective
optimization JSON, `selected_policies.json`, 15-row `policies.csv`,
`penalty_comparison.csv`, `final_states.npz`, deduplicated `trajectories/*.npz`,
15-row `trajectories_index.csv`, 30-row `trajectory_comparison.csv`,
`metadata.json`, and its own `validation.json`. Logs use the matching
`logs/screening_penalty_case_study/v6_r0_3/first_final/` directory. The stage
retains original-artifact hashes and original validation errors in its
provenance; it does not replace the source's 48 policies or main receipt.
The additional curves use the same independent phase clocks, natural-removal
death/YLL calculation, and common primary importation as the original study.

The saved addition has 15 feasible strict final-state policies and 15 distinct
trajectory files with all on/off/check phases converged. Its full receipt is
nevertheless `invalid`: five seed-sensitivity errors concern the death- and
YLL-optimized 0.1%-cap policies, with maximum relative discrepancy
`0.000261936`. The separately recorded 90 analytical/discrete discrepancy
warnings reach `0.001793262` relative, with no simulated second-final cap
exceedance. Keep this receipt alongside the original study's failed receipt.

Reproduce the narrowly scoped smaller-seed diagnostic with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final_seed_check
```

This two-worker command replays only the two affected policies at `1e-12` and
compares them with the saved `1e-10` checks. Outputs are two NPZ files,
`metadata.json`, and `validation.json` under `first_final/seed_checks/`, with
the log at `logs/screening_penalty_case_study/v6_r0_3/first_final/seed_checks.log`.
The completed supplemental receipt is `valid` with zero errors and maximum
relative difference `8.50205e-6`, preserving all 26 added and 57 original
artifacts. Its scope is only `supplemental_1e10_vs_1e12_only`; it does not
reclassify the failed addition receipt or replace its `1e-8` primary curves.
Both new `1e-12` curves meet the original absolute stopping rule at day 20.
These are recorded additional seed diagnostics, not independent long-time
or higher-precision limiting-seed validation.

After the addition is complete, render the combined 63-record comparison:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

The same 14 temporary PNG paths now compare the baseline with four strategies.
The penalty figure has three objective rows by four penalty columns; its new
first-final reductions derive from saved NPI-on analytical outcomes, including
the original policies. The plotter checks both result trees and the supplemental
seed receipt, while preserving the known original validation exception.
The documented five-error addition exception is also retained and marked;
its separately scoped smaller-seed receipt is checked before rendering, with
the stopping-threshold limitation retained. Unrelated invalid receipts are rejected.

### Terminal screening-penalty R0 sweep

The formal `screening_penalty_r0_sweep/v6` experiment extends the analytical
penalty comparison to 101 values `R0=1.0, 1.1, ..., 11.0`. It retains
cumulative infections, deaths, and YLL; the unpenalized baseline plus total,
fairness, older-age-preference, and first-final strategies; and loss caps 0.1%,
0.5%, 1%, 2%, and 5%. Each cap constrains the matching NPI-off second-final
objective. Both saved phases are strict analytical final states: deaths and YLL
weight age-specific cumulative infections directly, and no time-course or
natural-removal trajectory is generated.

Run one normal bounded coordinate locally from the repository root:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.run --stage optimize --workers 3 --r0-index 0
```

This writes `outputs/screening_penalty_r0_sweep/v6/cells/r0_010/cell.json`
and a command receipt under `logs/screening_penalty_r0_sweep/v6/receipts/`.
Repeated zero-based `--r0-index` values select more cells. Chunk mode instead
uses `--chunk-index i --chunk-count n` and assigns strided R0 indices. Existing
cells resume only when identity, configuration, code, and input provenance
match exactly.

Cells retain one deduplicated endpoint-only candidate pool with a hard limit of
10,000 rate vectors. Raw objective records keep candidate counts and SHA-256
digests rather than duplicate pools. Internal DE/SLSQP points are counted but
not serialized; best-second and best-feasible endpoints are retained, and the
shared refinement always reruns after first-final endpoints are added. The
scientific input digest includes the referenced base-v6 configuration.

Once all 101 cells are available, run the validation and aggregation chain:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.validation --stage cells --workers 1
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.aggregate
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.validation --stage aggregate
```

The first command writes the hard `cells_validation.json` gate. Aggregation
requires that exact receipt and produces `summary.csv.gz`,
`penalty_comparison.csv.gz`, `age_distributions.csv.gz`, `final_states.npz`,
and `run_metadata.json`. The last command writes `validation.json`. A complete
grid has exactly 101 cells, 6,363 policy rows, 25,452 policy-by-penalty rows,
and 101,808 policy-by-phase-by-age rows. Only a final status `valid` or
`valid_with_warnings` with zero errors is accepted; a warning cannot excuse an
incomplete identity, infeasible rate, cap breach, replay mismatch, stale
provenance, row-count mismatch, or digest failure.

Production execution uses the scheduler-resident command:

```bash
bash experiments/screening_penalty_r0_sweep/slurm/submit.sh 34
```

Before `sbatch`, deploy code with the guarded repository sync and follow
`docs/ServerSubmissionPolicy.md`. The production DAG is fixed at 34 strided
compute chunks, hard cell validation, aggregation, and hard aggregate
validation. The launcher submits all stages together with `afterok` and
`--kill-on-invalid-dep=yes`, writes a preflight and submission receipt, checks
the active partition, and derives maximum concurrent compute elements from
current `GrpCPU` headroom. It also requires `MaxSubmit` headroom for 37 new
job records. Do not substitute a login-node scan or manual late submission for
either hard gate.

After the compute parent, its 34 elements, and all three serial jobs are each
`COMPLETED` with exit code `0:0`, synchronize with the four recorded job IDs:

```powershell
.\experiments\screening_penalty_r0_sweep\sync_from_server.ps1 `
  -ComputeJobId <compute_job_id> `
  -CellsValidationJobId <cells_validation_job_id> `
  -AggregateJobId <aggregate_job_id> `
  -AggregateValidationJobId <aggregate_validation_job_id> `
  -ChunkCount 34
```

The script validates remote paths, scheduler accounting, final receipt status,
and the exact 101/6,363/25,452/101,808 counts before an rsync dry run and pull
of only `outputs/screening_penalty_r0_sweep/v6/` and
`logs/screening_penalty_r0_sweep/v6/`. It then runs local aggregate validation
with `--check-only` and records the sync receipt. `-DryRun` performs the remote
checks and transfer preview without modifying local data. Plotting remains a
separate result-only analysis step documented below.
The pull is refused before rsync when local configuration, code, or input
digests differ from the remote receipt, or when an output/log ancestor is a
reparse point. Remote log mirroring excludes the local `sync/` receipt subtree.

### Focused screening final-state case study

From the project root, run the local, unversioned `R0=3` United States case
study and then plot the saved results:

```powershell
.\.conda-env\python.exe -m experiments.screening_case_study.run
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_case_study
```

The runner fixes the population-weighted four-band screening total at 25% and
uses the calibrated `v6` unit-rate survival profile (80% reduction in effective
infectiousness at unit screening). It selects a rebound illustration with
second-final approximately 1.5--2 times first-final, then independently
compares predicted terminal states with time evolution. It also searches for
first-final and second-final policies on the same exact-total feasible plane
and evaluates alternative feasible policies. The current first-opt passed
search agreement, while second-opt is best-found because restart agreement
failed; the latter is not a global-optimality certificate. The representative
ratio is 1.5508 and the maximum aggregate prediction-versus-simulation
difference is 0.000954 of the population. Predicted first-final is the
asymptotic screened endpoint, whereas `simulated_first_at_lift` records the
cumulative state at fixed day 150. The simulated trajectory then lifts
screening continuously, preserving susceptible and infection-age histories
without a new infection seed. Pre-lift cohorts retain screening survival
accrued by day 150; later screening hazard stops. `simulated_second_final`
is the long-run result of this continuous post-lift trajectory.
`trajectories.csv` labels actual simulated samples and display-only terminal
plateaus with `point_kind`.

The experiment writes `policies.csv`, `age_final_states.csv`,
`trajectories.csv`, and `metadata.json` under
`outputs/screening_case_study/`, with `logs/screening_case_study/run.log`.
The separate plotting command only reads these files and renders
`figures/plots/framework_illustration/screening_case_study_prediction.png`,
`figures/plots/framework_illustration/screening_case_study_first_opt.png`, and
`figures/plots/framework_illustration/screening_case_study_second_opt.png`. It does not repeat model
solves or optimization. This case has no Snakemake target or SLURM launcher.

To render the saved NPI-on and NPI-off case-study allocations as two side-by-side
horizontal-bar panels in a separate 2.16 × 1.28 inch figure without touching those
three PNGs, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_case_study_allocations
```

This writes `figures/plots/framework_illustration/screening_case_study_allocations.png`.
Each bar is the saved age-specific screening rate multiplied by that age
group's population share, in percent of the total population; both strategies
sum to the same 25% weighted total.

### Fixed-total screening experiments

Both fixed-total screening studies use the active Weibull unit-rate survival,
four `[0, 1]` policy rates, 101 R0 values, 101 exact population-weighted
screening totals, and three objectives. Run a bounded second-opt coordinate or
the two ordered first-opt stages locally with:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.run --stage fixed --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.run --stage continuation --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

For each `second_opt_screening_dynamics/{v5,v6,v7}` version, run the hard gates
in this order with its matching `--config` argument:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.validation --stage second_opt --workers 1
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.aggregate
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.validation --stage aggregate
```

Its compressed shards and validation receipts feed a 30,603-row
`summary.csv.gz`, 489,648-row `age_distributions.csv.gz`,
`run_metadata.json`, and final `validation.json` beneath
the selected `outputs/second_opt_screening_dynamics/{v5,v6,v7}/`; execution
receipts and scheduler logs belong beneath the matching `logs/` tree.

For each `first_opt_screening_dynamics/{v5,v6,v7}`, run fixed validation before
continuation, then continuation validation before aggregation:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage fixed
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage continuation
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.aggregate
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.validation --stage aggregate
```

The fixed stage records exact-total first-final and open second-final. The
continuation stage computes minimum vaccination plus temporary buffer screening
and cumulative third-final after withdrawal. The aggregate has 30,603 summary
rows and 1,224,120 pathway/phase/age rows under the selected
`outputs/first_opt_screening_dynamics/{v5,v6,v7}/`; matching receipts and
scheduler logs stay under the matching `logs/` tree. Both experiments are
remote production contracts with scheduler-resident hard gates, not Snakemake
targets. A fixed-stage receipt may be `valid_with_warnings` when the selected
feasible policy strictly replays and is the best recorded start but fewer than
two starts agree within the declared one-unit objective tolerance. Continuation
accepts that receipt and preserves the warning; any hard coordinate,
feasibility, replay, provenance, or content error still blocks the chain.
For vaccination, “feasibility” is evaluated against the declared 90% efficacy
and susceptible-targeted coverage box. A cell whose strict full-bound replay
still has `Rt > 0.999999` is a valid `vaccination_infeasible` warning and retains
the full-bound allocation and second-final as evidence. It must not be reported
or plotted as a minimum allocation. Any incomplete or inconsistent certificate
remains a hard validation failure. Superseded outputs, logs, and heatmaps are
archived; their shards must not be reused for any active version.

### Fixed-total second-opt experiment

`config/experiments/second_opt_dynamics_v1.json` declares a separate grid of
101 R0 values, 101 exact normalized weighted closure totals, and three
objectives. It uses the same declared United States inputs as the other formal
studies. Each of the 30,603 coordinates minimizes cumulative second-final burden
after complete reopening while satisfying the exact total. It records the
second-opt closure allocation plus first-final and cumulative second-final
totals and eight-age distributions.

Run one bounded coordinate with:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

The endpoint totals are direct singleton evaluations. Interior totals use up to
32 deterministic feasible SLSQP starts and strict rescoring. Compatible shards
are resumed only when cell identity and code/configuration provenance agree.
The complete output tree is:

```text
outputs/second_opt_dynamics/v1/
  second_opt/shards/                 compressed second-opt cells
  second_opt_validation.json         strict cell-validation receipt
  summary.csv.gz                     30,603 coordinate rows
  age_distributions.csv.gz           489,648 pathway/phase/age rows
  run_metadata.json                  configuration, code, input, timing, and completion provenance
  validation.json                    final aggregate validation receipt
logs/second_opt_dynamics/v1/          receipts plus scheduler stdout/stderr
```

The acceptance commands, in order, are:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.validation --stage second_opt --workers 1
.\.conda-env\python.exe -m experiments.second_opt_dynamics.aggregate
.\.conda-env\python.exe -m experiments.second_opt_dynamics.validation --stage aggregate
```

Cell validation reloads the declared data, strictly replays each policy, and
checks identities, resource equality, both phase distributions, objective
values, optimizer diagnostics, and provenance. Aggregate validation checks the
validated shard manifest, table contents, row order/counts, hashes, metadata,
and the upstream gate. Warning-only restart disagreement is retained explicitly;
hard scientific or provenance errors stop the chain. The experiment creates no
figures.

### Fixed-total first-opt continuation experiment

The independent production study is declared by
`config/experiments/first_opt_dynamics_v2.json`. It uses United States M49 code
840 and the same reciprocal contacts, 2015 population, IFR, and YLL inputs as
the 303-cell study, but crosses three objectives with 101 R0 values and 101
weighted closure totals `0.00, 0.01, ..., 1.00`. The resulting 30,603
coordinates run in a strict two-stage order.

For a bounded local coordinate subset, run the fixed stage first and then the
continuation stage with matching repeated selectors:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_dynamics.run --stage fixed --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_dynamics.run --stage continuation --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

The `fixed` stage performs first-opt at the exact population-weighted closure
total and records first-final and the open second-final counterfactual. It uses
up to 32 deterministic feasible starts covering the uniform point, every
plane-cube vertex, every adjacent polygon-edge midpoint, and distinct nearby
feasible starts around those bases. Endpoint totals are evaluated directly,
and failure to reproduce the selected score within the configured one-unit
objective tolerance remains a hard error. The
`continuation` stage reads that fixed result and independently computes:

- the best-found minimum population-weighted susceptible-targeted coverage
  equivalent, with efficacy `0.9`, subject to `Rt <= 0.999999`, including its
  age allocation and open second-final state. Per age group,
  `S_after = S_before - efficacy * coverage_equivalent`, and the feasible upper
  bound is `min(1, S_before / efficacy)`;
- temporary buffer closure searching for the lowest best-found objective at the
  third terminal after withdrawal, including controlled second-final and
  reopened third-final distributions. Within one natural absolute unit of that
  primary value, a secondary search seeks minimum weighted buffer total with a
  separate cap of 16 starts. Vaccination uses its independent 12-start setting.

Buffer `selection_agreement` is true only when the primary repeated search and
the within-valley minimum-total secondary search both agree. If either does not,
the shard keeps an explicit warning and the best-found feasible policy; it does
not label that policy a proven global optimum.

All later terminal states are absolute cumulative outcomes. Both stages write
deterministic gzip-compressed JSON shards with no more than 64 cells per shard;
compatible completed coordinates are reused. The complete output tree is:

```text
outputs/first_opt_dynamics/v2/
  fixed/shards/                    compressed fixed-stage cells
  continuation/shards/             compressed vaccination and buffer cells
  fixed_validation.json             fixed hard-gate receipt
  continuation_validation.json      continuation hard-gate receipt
  summary.csv.gz                    30,603 coordinate rows
  age_distributions.csv.gz          1,224,120 pathway/phase/age rows
  run_metadata.json                 configuration, code, input, timing, and completion provenance
  validation.json                   final aggregate validation receipt
logs/first_opt_dynamics/v2/          receipts plus scheduler stdout/stderr
```

The vaccination aggregate concepts are named `total_coverage_equivalent` and
`equivalent_dose_count`. `equivalent_dose_count` is only the dose-equivalent
quantity implied by this susceptible-targeted model, not a real vaccinated-
person count. The code digest covers the actual shared model dependencies and
the Python, NumPy, and SciPy versions; metadata records the same runtime
versions, and incompatible shards are rejected rather than resumed.

Hard validation must pass after each compute stage. Aggregation and final
aggregate validation are separate commands used by the scheduler launchers:

```powershell
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage fixed
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage continuation
.\.conda-env\python.exe -m experiments.first_opt_dynamics.aggregate
.\.conda-env\python.exe -m experiments.first_opt_dynamics.validation --stage aggregate
```

No plotting or formal analysis is part of the experiment run itself. The root
`Snakefile` still includes only `workflow/rules/data.smk`; no formal study
is a Snakemake target. After both `first_opt_dynamics/v2` and
`second_opt_dynamics/v1` pass aggregate validation, render the three
objective-specific eight-panel heatmap composites with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v7
```

For each input, the plotting command verifies `validation.json`,
`run_metadata.json`, the summary hash and 30,603-row count, and required
columns. It also requires the two summaries to share the identical 101 by 101
`(R0, target closure total)` grid. It reads formal results without modifying
them or rerunning optimizers and overwrites:

```text
figures/first_opt_dynamics_v2_cumulative_infections_heatmaps.png
figures/first_opt_dynamics_v2_deaths_heatmaps.png
figures/first_opt_dynamics_v2_yll_heatmaps.png
```

The two aggregates are already plot-ready, so this command writes no duplicate
data table. Matplotlib cache files remain under
`analysis_pipeline/logs/matplotlib/`. Each composite contains first-final and
uncontrolled cumulative second-final for both first-opt and second-opt without
vaccination or buffer, minimum-vaccination second-final,
post-buffer-withdrawal third-final, minimum vaccination, and buffer closure
total. Gray stippling marks unresolved second-opt or buffer repeat-search
agreement; those cells remain validator-accepted best-found results rather than
claims of certified global optimality.
After both aggregates for the selected version pass validation and local
verification, each screening command applies the identical eight-panel layout
and writes `figures/first_opt_screening_dynamics_v{5,6,7}_{objective}_heatmaps.png`. Certified
vaccination-infeasible cells are masked and crossed in panels (e) and (g), so a
full-bound infeasibility certificate is never presented as a minimum. Three
versions by three objectives produce nine fixed-total screening figures.

For the focused fixed-total closure sets, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_vaccination_transition_panels
```

This reads the validated `outputs/first_opt_dynamics/v2/` summary and age
distributions and writes six 720-dpi PNGs for each 101 by 101 objective grid
under `figures/plots/vaccination_and_transitional_npi_closure_{c,d}/`. The
four burden panels in each set share the same color scale, in population
percent for infections and per 100,000 population for deaths. The source
tables supply the plotted outcomes and policies. Pass
`--setting-preference-only` to redraw just `_npi_on_contact_targeting.png`
and `_buffer_and_targeting.png` for each objective. The initial allocation
figure shows signed setting preference, and the transitional figure pairs
it with the total. The signed measure is
`100 * (sum(q_s * c_s) - mean(c_s))` in percentage points, with the mean
taken over school, work, and other. Each `q_s` is the setting's share
of baseline non-home contacts and each `c_s` is its closure rate. The
vaccine allocation view shows age-based contact preference. The command records checksums and
retained buffer search warnings in
`analysis_pipeline/logs/vaccination_transition_panels/closure_render_*.json`.

### Archived cumulative-infection closure transition refinement

The archived scientific companion used the frozen `first_opt_dynamics/v2`
first states for all 10,201 cumulative-infection coordinates. Its code,
`config/experiments/closure_buffer_c_refinement_v1.manifest.json`, validated
aggregate, released receipt, and local Slurm streams are preserved in the
unplotted-experiment archive. The manifest records the original
`outputs/first_opt_dynamics/v2_buffer_c_refinement_v1/` and matching log paths.
The three unsmoothed 720-dpi previews are in the temporary figure archive.
The curated closure plots use the active base `first_opt_dynamics/v2` result.

### Equal-setting closure sensitivity study

`config/experiments/first_opt_dynamics_v2_equal_settings.json` and
`config/experiments/second_wave_dynamics_v1_equal_settings.json` declare
separate versions for cumulative infections and deaths. Both define closure
intensity as `(c_school + c_work + c_other) / 3` and save the reduction in
baseline non-home contacts separately. Home stays open. The existing
contact-weighted studies remain available for comparison.

The fixed study covers 20,402 coordinates across $R_0=1.0,1.1,\dots,11.0$ and
equal-setting intensities from 0% to 100% in 1-point steps. Its continuation
uses the newly optimized first states to compute the minimum-vaccination and
transitional-closure alternatives. The latter minimizes equal-setting
intensity among searched policies within the existing one-unit band around
the best-found post-withdrawal burden. The fixed and continuation cells
undergo strict replay before aggregation. See the
[server policy](ServerSubmissionPolicy.md#equal-setting-closure-sensitivity-study).

Stage the snapshot, verify the deployment preview, then publish it:

```powershell
.\.conda-env\python.exe -B -m experiments.closure_equal_settings.client --stage
$deployment = 'logs/first_opt_dynamics/v2_equal_settings/deployment_request.json'
.\sync_to_server.ps1 -DryRun -AdditiveManifest $deployment
.\sync_to_server.ps1 -AdditiveManifest $deployment
```

Set `$pilotSeconds` to the measured mean continuation seconds per coordinate
from the bounded local pilot. Submit once and retain the returned released
receipt as `$releasedReceipt`:

```powershell
.\.conda-env\python.exe -B -m experiments.closure_equal_settings.client --submit $pilotSeconds
.\.conda-env\python.exe -B -m experiments.closure_equal_settings.client --receipt $releasedReceipt
```

The client checks accounting, validates and synchronizes the six accepted
result, metadata and validation files from `outputs/first_opt_dynamics/v2_equal_settings/`,
and collects the exact scheduler streams and worker receipts. Scientific cell
shards stay on the server. When automatic completion is requested, use
`--watch` in a bounded background process with the same receipt. If the
client stops at nonempty stderr, read `stderr_review.json` in the log owner
and resume on the same receipt with `--stderr-explanation` for verified
nonfatal messages. Successful local acceptance renders the fixed preview set.

The free study uses all 202 objective and $R_0$ combinations. First optimize
post-withdrawal burden over the full policy box, including a pinned, strictly
replayed candidate from the contact-weighted study. Then optimize
on-intervention burden at the selected equal-setting intensity and cross-check
both policies. Run and independently validate the local study with:

```powershell
$freeConfig = 'config/experiments/second_wave_dynamics_v1_equal_settings.json'
.\.conda-env\python.exe -B -m experiments.second_wave_dynamics.run --config $freeConfig
.\.conda-env\python.exe -B -m experiments.second_wave_dynamics.validation --config $freeConfig
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_equal_settings --family free
```

The free aggregate and log owners are `outputs/second_wave_dynamics/v1_equal_settings/`
and `logs/second_wave_dynamics/v1_equal_settings/`. The plotter accepts `--family
fixed`, `--family free`, or `--family both` for validated inputs. It renders
twelve fixed and eight free PNGs in four subdirectories under
`figures/tmp/closure_equal_settings/`. Add `--setting-preference-only` to
redraw the strategy plots at their existing paths. Setting preference is
`100 * (sum(q_s * c_s) - mean(c_s))` pp, where each `q_s` is the setting's
share of baseline non-home contact volume and each `c_s` is the corresponding
closure rate. Initial and transitional strategy heatmaps use a common
−15 to +15 pp color scale centered at zero. The transitional figure also
shows mean closure intensity. Each free strategy figure shows the two
policies against a zero reference line. The allocation examples show the
individual setting rates on a 0–100% scale. The renderer checks curated
closure PNG hashes and writes a receipt under `analysis_pipeline/logs/closure_equal_settings/`.

### Contact-weighted closure penalty study

`config/experiments/closure_penalty_contact_v1.json` declares the BSCC study
for cumulative infections and deaths. The resource weights use the same
US reciprocal contact matrices and population shares as the formal closure
plotter. For each baseline reproduction number in $R_0=1.0,1.1,\ldots,11.0$,
the sweep freezes a strictly replayed reference with the lowest burden found
after complete withdrawal. It then independently minimizes contact-weighted
closure total, setting inequality, and intervention-period burden subject
to the 1%, 2%, and 5% relative post-withdrawal caps. The complete $101^3$
grids at $R_0=3,9$ supply minimum candidates before those references freeze.
The validated aggregate contains 2,020 sweep records and 2,060,602 grid
policies. Baseline differences and grid eligibility use strict terminal-state
evaluations and full-precision scores.

Prepare and preview the exact additive deployment from the project root,
then apply it and submit the complete held dependency chain:

```powershell
.\.conda-env\python.exe -B -m experiments.closure_penalty.client --stage
$deployment = 'logs/closure_penalty/contact_v1/deployment_request.json'
.\sync_to_server.ps1 -DryRun -AdditiveManifest $deployment
.\sync_to_server.ps1 -AdditiveManifest $deployment
.\.conda-env\python.exe -B -m experiments.closure_penalty.client --submit
```

Use the client with the actual released receipt for acceptance and local
synchronization. Append `--watch` for the bounded background handoff described
in the [server policy](ServerSubmissionPolicy.md#contact-weighted-closure-penalty-study).

```powershell
.\.conda-env\python.exe -B -m experiments.closure_penalty.client --receipt $releasedReceipt
```

After the scientific and scheduler gates pass, the client verifies and copies
`summary.csv.gz`, `grid.npz`, `grid_candidates.json`, `scan_validation.json`,
`sweep_validation.json`, and `validation.json` into the matching local
`outputs/closure_penalty/contact_v1/` owner. Scheduler streams and stage
timing receipts go under `logs/closure_penalty/contact_v1/`. Resume an
interrupted transfer using `--receipt` with the original release and
`--resume-sync` with its stored `sync_plan.json`. The grid stores
the strict on and post burdens for both objectives and the eight age-specific
susceptible proportions before withdrawal.

Render the curated closure penalty figures from the accepted files:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_penalty
```

The default writes four sweep figures, two grouped boundary-slice figures at
$R_0=3,9$, and two full-grid tolerance overviews per objective under
`figures/plots/penalty_closure_c/` and `figures/plots/penalty_closure_d/`.
The synchronization client uses `--separate-boundary-slices` to retain
twelve preview PNGs per objective under `figures/tmp/`, including six
separate boundary-slice figures. The plot receipt verifies accepted source
and figure hashes under `analysis_pipeline/logs/closure_penalty/contact_v1/`.
To verify a fresh render, use `--output-directory` with a fresh parent under
`figures/tmp/` and `--log-directory` with a separate analysis log directory.

Reproduce the combined boundary-slice PNGs from the same accepted grid:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_penalty --combined-boundary-slices
```

This mode renders just the four grouped files named
`closure_penalty_{c,d}_r0_{3,9}_boundary_slices.png` to the respective
curated directories by default. Each figure has 0% and 100% rows
for the fixed setting and columns for school, work, and other. The heatmaps
omit tolerance contours. The fixed-setting names sit on a second line of
each lower x-axis label. The filename identifies $R_0$. The 5184-pixel-wide
layout at 720 DPI uses reduced vertical margins. The curated directories
under `figures/plots/` each hold four sweep figures, two tolerance overviews,
and two boundary-slice figures. The analysis
`boundary_slices_compact_layout_publication.json` under
`analysis_pipeline/logs/closure_penalty/contact_v1/` binds the four curated
slice PNGs to their rendering and records which formal files they supersede.
The same log directory contains `tolerance_overview_publication.json` for
the four curated tolerance overviews with the qualifying-strategy header
removed. The render still checks the full-grid policy counts against the cap
validation. `tolerance_overview_r0_3_layout_publication.json` records the updated
curated $R_0=3$ overviews. The $R_0=3$ and $R_0=9$ overviews share a six-panel
layout with widened panels for the added and post-withdrawal outcomes in
the lower-left row. The canvases are 5184 by 1908 pixels at 720 DPI.
`tolerance_overview_r0_3_label_spacing_publication.json` records the
increased spacing between the closure intensity panel and the on-intervention
y-axis label in both $R_0=3$ overviews.
`tolerance_overview_r0_9_layout_publication.json` records the matching
layout and label spacing for the two curated $R_0=9$ overviews.
`allocations_layout_publication.json` records the legend spacing revision
for the two curated allocation figures.
`final_states_and_preference_layout_publication.json` records the spacing
between the legend and panel titles in the four curated final-state and
setting-preference figures.

### Focused screening vaccination and transition panels

For six focused heatmaps each for v5_c, v7_c, v6_d and v6_y, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --dpi 720
```

The24 PNGs go to the four corresponding
`figures/plots/vaccination_and_transitional_npi_screening_<case>/` directories;
time evolution and slice figures are excluded. Each case requires its matching
validated `outputs/first_opt_screening_dynamics/v{5,6,7}/` summary, age
distributions, metadata and three zero-error validation gates, plus the matching
configuration and contact input. `c`, `d` and `y` select cumulative infections,
deaths and YLL respectively, including objective-specific policies. Each version
uses its own screening profile for the onset-R0 contours.
The four sets use the v6_c label style with plain black or white text and
5.1 pt onset/post-lift threshold equations. III, II and I prefer the upper-left,
upper-right and lower-right, respectively, where the complete text and its
margin fit inside the region and clear the threshold equations. Infections use
population percent, deaths/YLL per100,000 population; each set shares outcome
color limits rounded above its actual maximum. Resources remain0–100% and
contact preference±15pp. No smoothing, optimization or epidemic integration is
performed. Source search warnings are retained. Each case requires its own
validated transition companion; the v6_c-only companion is not reused.
Timestamped source/figure receipts are written under
`analysis_pipeline/logs/vaccination_transition_panels/`; existing v6_c images
and preceding receipts are preserved. Rerunning updates only the six named
heatmaps in each of the four additional directories. Add `--transition-only`
to update only the two transition images per case.

For the separate, focused `v6` cumulative-infections figure sequence, run:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --dpi 720
```

This result-only command verifies the `first_opt_screening_dynamics/v6`
aggregate receipt, 101 by 101 cumulative-infections grid, age-distribution
receipt, configuration, and United States reciprocal contact input. It writes
six `figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_*.png` images containing nine
heatmaps titled, in figure order, `On-intervention final size` /
`Post-withdrawal final size`, `On-intervention allocation`, `Post-vaccination final size`,
`Minimum vaccine requirement` / `Vaccine allocation`,
`Post-transition final size`, and
`Transitional NPI intensity` / `Transitional-NPI allocation`. The last two
figures use the internally named buffer-screening policy. The horizontal axis is the
unscreened baseline $R_0$ at NPI onset (labeled only by this
symbol on the figure). The vertical axis is labeled `Screening intensity (%)`;
its numeric 0–100 ticks represent the population-weighted mean of the four
initial age-band screening intensities in the saved `target_screening_total`
field. Paired figures are 4 by 1⅔ inches and single-panel figures are
2.1 by 1⅔ inches; 720 DPI retains the earlier pixel dimensions.
Each panel marks the thin dash-dot
$R_0^{\mathrm{on}}=1$ onset threshold, colored to contrast with that panel's
background and drawn without an outline,
recomputed from its saved first-opt policy. The thin, widely spaced dashed $R_{\mathrm{eff}}^{\mathrm{post}}=1$
threshold at the first NPI-on terminal state immediately after full lifting,
before vaccination or buffer, appears in every panel, including both
final-state heatmaps. Its color also contrasts with each panel's background,
and it has no outline. No figure-level explanatory heading is drawn; inline
contour labels show the full threshold equations rather than a bare `1`, at
5.1 pt. Every heatmap labels I (onset $R_0>1$, post-lift $R_{\mathrm{eff}}\leq1$),
II (both greater than one), and III (onset $R_0<1$, post-lift $R_{\mathrm{eff}}>1$).
The renderer checks the full label and margin against the plotted fields.
III, II and I prefer the upper-left, upper-right and lower-right, respectively,
using plain black or white text against the local background. The two resource/preference
slices use 5.5 pt threshold text. The allocation
colorbars read `Contact preference (pp)`:
`100 * (sum(population share * contact rate * allocation) / sum(population share * contact rate) - sum(population share * allocation))`.
All groups contribute: screening uses four policy bands and population-weighted
band contacts, while vaccination uses eight model ages. Expanding screening
rates to model ages gives the same signed metric. Positive values indicate
higher-contact targeting, negative values lower-contact targeting; uniform
allocation gives zero. Proportional intensity scaling scales the value, whereas
a common additive increment cancels within the allowed intensity range.
Allocation heatmaps use a zero-centred diverging `RdBu_r` scale spanning -15 to
15 pp. Preference curves use the same signed range and mark zero.
Both threshold strokes remain light, and axis and colorbar labels sit closer
to the ticks. Infeasible vaccination cells are masked;
buffer strategies without repeat-search selection agreement remain best-found
results; this numerical-agreement caveat stays in accompanying text rather
than in the short panel titles. No optimizer, simulation, or data regeneration runs.
Add `--preference-only` to the cumulative-panel command to redraw only its
three allocation-preference images. The allocation-slice command below uses
the same flag to redraw only its two resource/preference images; default
invocations retain their complete output sets. These commands preserve the
existing image dimensions. Temporary diagnostics in `figures/tmp/` retain
their separately documented signed difference metric and are not regenerated.

To render the v6 post-transition final-size slices and $R_0=4$ age susceptibility:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_final_state_r0_slices
```

The `screening_v6_cumulative_final_state_r0_slices.png` in the same curated
folder has a left panel of post-transition final-size curves at $R_0=2,4,6,8,10$,
with both the interpolated onset $R_0^{\mathrm{on}}=1$ and initial-withdrawal
$R_{\mathrm{eff}}^{\mathrm{post}}=1$ crossings. Two further panels show
eight-age susceptibility at $R_0=4$, after initial suppression and after
transitional screening. The two thresholds occur at 21.88% and 60.78% initial
screening intensity, so each panel shows the same 39 saved intensities from
22% to 60%. The curve legend sits alongside the first panel, and the two
age panels share a vertical screening-intensity colorbar at the right.
Age susceptibility is $1-c_i$ within
each age group, not a population-weighted contribution. The initial endpoints
come from the validated age table; affected transition endpoints come from the
official `transition_refinement_v1` checkpoints. No new optimization or epidemic
integration is performed. The three panels fill a 5736 × 1512 pixel canvas at 720 DPI.
Source hashes, endpoint checks, thresholds and selected intensities are in
`analysis_pipeline/logs/vaccination_transition_panels/screening_v6_cumulative_final_state_r0_slices_susceptible_r0_4.json`.

Render the matching final-state slices for the six other curated vaccination
and transition sets:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_final_state_r0_slices
```

The six figures use the same three-panel layout as the v6 cumulative-infection
reference. Post-transition burden appears on the left at $R_0=2,4,6,8,10$.
The center and right panels show eight-age susceptibility after initial and
transitional intervention at $R_0=4$, using the saved intensity grid for that
case. The legend sits next to the first panel and the shared vertical intensity
colorbar sits to the right of the age panels. All six figures retain their
4392 × 1158 pixel canvases and 720 DPI metadata.

The curves, threshold locations and age endpoints use the validated sources
and refinements for the corresponding heatmaps. Threshold markers appear
where the sampled intensity range contains a crossing. At $R_0=4$, the
v7 cumulative-infection onset reproduction number stays above one across
the full grid, so its age panels show the saved intensities from 39% to 100%.
The render receipt
records the six figures' dimensions, data hashes, crossings and displayed
intensities in
`analysis_pipeline/logs/vaccination_transition_panels/final_state_r0_slice_sets_susceptible_r0_4.json`.

For the $R_0^{\mathrm{base}}=3$ v6 cumulative-infections allocation views,
run the separate read-only plotting entry point:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --dpi 720
```

It checks the same first-opt summary and age-distribution receipts and United
States reciprocal contact input, then writes
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_vaccination_slice.png` and
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_transitional_npi_slice.png`.
Each is a 3.5:3 landscape (approximately 1.87 × 1.6 inch) three-panel figure.
The upper panel uses two y-axes
for resource total and `Contact preference (pp)` as initial
population-weighted screening intensity varies over 0–100%; the two shorter,
separated lower panels show the saved 25% and 50% age allocations as
population-weighted contributions. Their shared x-axis reads
`Vaccine allocation (%)` or `Screening allocation (%)`, with the label close to
the ticks; blue/ochre and green/magenta palettes distinguish the vaccine and
transitional-NPI figures. Two thin vertical lines mark
$R_0^{\mathrm{on}}=1$ at NPI onset and $R_{\mathrm{eff}}^{\mathrm{post}}=1$
immediately after the first-stage NPI is lifted, before vaccination or
transitional NPI. The crossings use the same definitions as the v6 heatmaps
and are linearly interpolated from the saved 101-point grid. Each vaccine bar
is an eight-age coverage equivalent multiplied by that age group's population
share; each transitional-NPI bar is a four-band screening intensity multiplied
by its age population share. Bars are percentages of the total population and
sum to the upper resource total at the selected initial intensity. Vaccination
is feasible over this entire 101-point slice. Transitional-NPI search
agreement failed at 80 coordinates, including
the two illustrated allocations; describe these saved best-found candidates
with that qualification in accompanying text, never as certified global
optima. The caveat is not a figure footer. This command does not optimize,
simulate, or modify formal outputs.
The command also writes
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_npi_on_allocations.png`, a
1.6 × 1.6 inch square with only the first-opt NPI-on allocations at 25% and 50%
initial screening. The four age-band horizontal bars multiply each saved
screening intensity by the band's population share and sum to the selected
25% or 50% total, in percentage points of total population. Both panels use
the same x-axis limits labeled `Screening allocation (%)` and vermilion bars;
no resource curve or $R=1$
threshold is plotted.

After the independent free-intervention aggregates pass validation, compare
their four terminal outcomes across R0 with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v7
```

Each command requires its free-screening receipt to be valid or
`valid_with_warnings`. It verifies the
metadata and validation receipts, hashes, 303-row counts, required columns, and complete
common R0 grid for `outputs/second_wave_dynamics/v1/summary.csv` and the
selected `outputs/free_screening_dynamics/{v5,v6,v7}/summary.csv`. It writes
`figures/free_closure_screening_v{5,6,7}_final_states_vs_r0.png` without creating a
duplicate derived table. Rows represent free closure and free screening;
columns represent the infections, deaths, and YLL objectives. Each panel plots
first-final and cumulative second-final under second-opt and under first-opt at
the same intervention total, connects the unsmoothed samples, and reports the
two repeat-search agreement counts. The three free composites and nine
fixed-total heatmaps produce twelve broad screening composites, in addition
to the six focused v6 images above.

For four smaller v6 cumulative-infections views of free screening alone,
run the read-only plotter:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c --dpi 720
```

It verifies the 303-row free-screening v6 aggregate and its validation and
metadata receipts, selects the 101 cumulative-infections rows on
$R_0^{\mathrm{base}}=1$–$11$, and checks the reciprocal United States contact
input against the recorded hash. It also checks that the matched-total
NPI-on first-opt and free NPI-off second-opt screening totals agree with each
other and with their four-band population-weighted allocations. The command
writes `npi_off_screening_v6_c_final_states.png`,
`npi_off_screening_v6_c_screening_total.png`,
`npi_off_screening_v6_c_contact_preference.png`, and
`npi_off_screening_v6_c_r0_4_8_allocations.png` to
`figures/plots/npi_off_screening_v6_c/`. The first compares first-final with
two unconnected hollow-marker series at 29 representative R0 positions and
second-final with blue dashed and orange solid lines through all 101 positions;
the second marks their common screening total with green hollow triangles and
labels the vertical axis `Screening intensity (%)`; the third compares
`Contact preference (pp)` for the two saved
strategies with blue hollow circles and orange hollow diamonds. The fourth
uses a 2 × 2 layout: NPI-on optimized in the upper row, NPI-off optimized in
the lower row, and $R_0^{\mathrm{base}}=4$ and $8$ in the left and right columns.
Each panel contains four separate horizontal age-group bars, not stacked
segments, with lengths of $100$ times screening intensity times age-group
population share. The
total and preference views omit the degenerate $R_0^{\mathrm{base}}=1$
boundary and draw unsmoothed lines through all 100 saved values from $1.1$ to
$11$, with hollow markers at 29 positions ($1.1$, $1.2$–$1.8$ by $0.2$,
$2.0$–$10.8$ by $0.4$, and $11.0$). All 101 source results remain available.
Each is 3.96 × 2.508 inches, or
2851 × 1805 pixels at 720 DPI. It does not rerun the model
or optimizer or write a derived result table.
Repeat-search agreement on this 101-point cumulative-infections slice is
100/101 for matched-total NPI-on first-opt and 1/101 for free NPI-off
second-opt. The validator accepts the plotted best-found policies, but does
not certify the free NPI-off policy as globally optimal.

Render the cumulative-infection and deaths closure views with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective cumulative_infections
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective deaths
```

The output folders are `figures/plots/npi_off_closure_c/` and
`figures/plots/npi_off_closure_d/`.
At the default 300 DPI, each contains a 648 × 480 final-state figure and
648 × 384 figures for the matched intervention total, setting preference,
and allocation examples at $R_0=4$ and $8$. The final-state plot has one
legend per strategy, and the preference plot shows the zero line.
The closure command consumes saved `second_wave_dynamics/v1` results. The
preference curves compare the on-intervention and post-withdrawal optimized
policies with the same equal-setting reference as the fixed-total closure
maps. The setting bars give the contributions to the percentage of baseline
non-home contacts removed. Pass `--setting-preference-only` to redraw just
the preference plot at the existing
`_contact_preference.png` path for the selected objective. Deaths panels
report cumulative deaths per 100,000 population.

Use these commands to render the stacked allocation comparisons for cumulative infections and deaths.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --stacked-allocations
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective deaths --stacked-allocations
```

The cumulative-infection comparison is saved to
`figures/plots/npi_off_closure_c/npi_off_closure_c_stacked_allocations.png` and
the deaths comparison to
`figures/plots/npi_off_closure_d/npi_off_closure_d_stacked_allocations.png`.
At 300 DPI, both comparisons are 1205 × 480 pixels. The canvas keeps the
original aspect ratio to the nearest pixel and matches the height of the
cumulative-infection final-state figure.
At each saved $R_0$ from $1.1$ to $11$ in steps of $0.1$, the two panels
compare the post-withdrawal policy with the matched-total on-intervention
policy. For each setting $s$, the segment height $100q_sc_s$ is its
contribution to the percentage of baseline non-home contacts removed.

For four framework-sized redraws of the validated v6 cumulative-infection views, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact --dpi 300
```

The default compact run writes four
`figures/plots/framework_illustration/npi_off_screening_v6_c_*_compact.png`
files. Three are 2.16 × 1.28 inches (648 × 384 pixels at 300 dpi); the
final-state figure is 2.16 × 1.60 inches (648 × 480 pixels) with strategy
legends above the axes. Use `--allocation-only` to render just the
$R_0=4,8$ allocation comparison with the tighter left margin.

Render the five compact contact-preference and final-state pairs from their
validated v5, v6 and v7 result summaries with the following commands.

```powershell
foreach ($case in "v5_c", "v5_d", "v6_d", "v7_c", "v7_d") {
    .\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact --case $case --dpi 300
}
```

Each case writes `npi_off_screening_<case>_contact_preference.png` (648 × 384)
and `npi_off_screening_<case>_final_states.png` (648 × 480) under
`figures/plots/npi_off_screening_<case>/`. The contact-preference lines omit
`R0=1` as in the reference. The three deaths cases share a 0–1,000
cumulative-deaths-per-100,000 scale. The original v6 plotter's
`--objective deaths` option also writes the compact `v6_d` pair at 300 DPI
by default.

To compare the free NPI-off final size with ranges across fixed-total NPI-on
first-opt screening, render three temporary v6 cumulative-infections plots:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_diagnostics --dpi 360
```

The script checks validation receipts, summary hashes, the matching v6
screening profile and the 101-point baseline-R0 grids. It writes
`figures/tmp/screening_v6_npi_off_optimized_final_size_vs_r0.png` from the
free NPI-off second-final series and
`figures/tmp/screening_v6_first_opt_final_size_ranges_vs_r0.png` from the
minimum, mean, and maximum across the 101 saved initial screening totals at
each R0 for the fixed-total first-opt cumulative second-final after full NPI
lifting and third-final after transitional-NPI lifting. Infection values are
percentages of population. The third image,
`figures/tmp/screening_v6_combined_final_sizes_vs_r0.png`, overlays the free
NPI-off-optimized curve and both fixed-total mean curves; shaded bands show
their min–max ranges across screening totals. The code lives with the formal
heatmap plotter in
`analysis_pipeline/scripts/`; only these images are temporary. It neither
reruns optimization nor modifies formal results, and the input policies are
validator-accepted best-found rather than globally certified optima.

For the full per-R0 final-size distribution without overwriting those three
diagnostics, run:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_diagnostics --density-only --dpi 360
```

This writes `figures/tmp/screening_v6_final_size_density_vs_r0.png` from the
same validated inputs. Each panel counts the 101 equally spaced screening
totals in 2-percentage-point final-size bins, divides by 101, and overlays
the free NPI-off-optimized full-lift curve. Both panels share a 0–100%
square-root color scale. Color is the occupancy of sampled screening totals,
not a probability distribution over epidemic outcomes.

After the v6 free NPI-on continuation aggregate has been validated and
copied to its matching local path, render the requested separate v6
cumulative-infections extension figure:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_free_npi_on_screening_continuations --version v6 --objective cumulative_infections
```

This plotter verifies both source and continuation receipts, the 303-row
objective/R0 grids, and the carried first/second NPI-on final states. It writes
the selected new figure under
`figures/plots/free_npi_on_screening_continuations/`, adding validated
post-vaccination and post-transitional-NPI final-size series to the four saved
free-screening policy/final-state curves. Vaccine-infeasible cells are not
plotted as attained minimum-vaccination outcomes. The original four v6
`npi_off_screening_v6_c/` figures are not modified. Other validated versions
and objectives can be selected explicitly through the same plotting entry point.
The spines are 0.65 pt and the tick labels are 5.8 pt. To render a copy, pass
`--output-directory` with a fresh directory under `figures/tmp/`.

For temporary screening diagnostics from those validated results, run from
the repository root:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_contact_correlations
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_final_state_differences
```

Both commands read saved formal result tables only; they do not rerun
optimization or replace curated figures. The first writes fixed-total
contact-targeting-excess heatmaps and free-screening versus-R0 curves to
`figures/tmp/`, using the matching four screening/buffer or eight vaccination
ages. The plotted percentage-point index is contact-weighted allocation minus
population-weighted allocation; zero, full, or uniform allocation yields zero.
Its historical PNG filenames are retained to overwrite the Pearson images.
Any infeasible-vaccination certificate remains masked. The second writes five panels
per profile and objective, each equal to original panel (b)--(f) minus panel
(a) at the same `(R0, screening total)` cell. Its infection differences are
population percentage points; deaths and YLL are per-100,000 differences.
These two archived plotters use `analysis_pipeline/script_tmp/` as their
original location. The separate v6 R0 diagnostic above is beside the heatmap
script in `analysis_pipeline/scripts/`.

The archived screening diagnostics test exponential weighting, linear
contact-weighted intensity, and the first term of contact preference.
Restore their plotters from the temporary figure archive and any required
derived tables and receipts from the unplotted-experiment archive. The
historical preview command for exponential weighting is:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_preference_exponential --dpi 300
```

The command reads validated v6 free-screening and penalty-sweep policies and
compares the original contact preference with the same weighted-mean difference
after replacing each raw `[0,1]` intensity `x` with `exp(x)`. It uses `expm1`
for the equivalent calculation and reports a scaled contrast, not actual
intensity percentage points. The comparison includes matched-total
on-intervention, post-withdrawal, and minimum-total 1%/2%/5%-loss-cap strategies.
It writes `figures/tmp/contact_preference_exponential_comparison.png`,
`analysis_pipeline/outputs/contact_preference_exponential/curves.csv`, and
`analysis_pipeline/logs/contact_preference_exponential/validation.json`.
This trial does not rerun optimization or overwrite source results or curated
figures.

To trial the linear contact-weighted term alone, without the exponential
transform or subtraction of population-average intensity:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_weighted_intensity --dpi 300
```

The command reads the same five saved policies across 101 R0 values, computes
`A = 100 * sum(rho*c*p)/sum(rho*c)` across all four groups, and compares it with
the original contact preference. At 300 DPI the figure is 2400 by 1080 pixels:
`figures/tmp/contact_weighted_intensity_comparison.png`. Derived data are in
`analysis_pipeline/outputs/contact_weighted_intensity/curves.csv`; the receipt
is `analysis_pipeline/logs/contact_weighted_intensity/validation.json`.
`A` equals population-average intensity (%) plus contact preference (pp),
and measures absolute contact-weighted intensity. The formal signed metric,
curated figures, and source results remain unchanged.

To preview the first term specifically for the NPI-on allocation heatmap and
matched-total NPI-on/off curves, use a fresh diagnostic owner:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_npi_contact_weighted_comparisons
```

The command writes two original-versus-first-term comparisons under
`figures/tmp/npi_contact_weighted_comparisons/`, complete derived grid/curve CSVs
under `analysis_pipeline/outputs/npi_contact_weighted_comparisons/`, and
`analysis_pipeline/logs/npi_contact_weighted_comparisons/receipt.json`. It verifies
the accepted source identities, all10,201 grid policies and202 curve policies,
and `first term = original preference + population-average intensity`.
The right panels use0–100%; no exponential transformation, optimization or
epidemic integration is performed. R0=1 remains in the free-policy CSV but is
omitted from its displayed curves, matching the curated source. The command
preserves formal images and refuses an existing diagnostic owner.

For the latest isolated-point/initial-policy dependency repair, run in order:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --workers 16
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v5_c --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v6_d --dpi 720
```

The12-point pilot must pass its independent replay/search audit before the
full832-cell local run. v5_c covers two isolated points and their one-cell rings;
v6_d covers the closed `R0=1..3,total=.65..1` rectangle plus one grid ring.
Current checkpoints/reviews belong under
`exploration_pipeline/{outputs,logs}/screening_policy_dependency_refinement/v3/`;
failed v1/v2 pilots remain historical. Source pins prevent incompatible reuse.
Any adopted v6_d first-stage policy requires fresh withdrawal, minimum-vaccine
and transition calculations. The verifier publishes separate per-goal
`policy_dependency_refinement_<objective>_v1/` companions only after all selected
cells pass; audit candidates are never adopted. The plotter layers preceding
and latest companions and uses the updated eight-age vaccine allocation.
Only the two v5_c and six v6_d images are replaced; originals remain in the
baseline log snapshot. Whole-cell search/review CPU and wall times are distinct;
cached cells are not charged twice and unmeasured per-stage costs stay unknown.

To refine the preceding four additional objective/profile sets locally:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --pilot-check --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --promote --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --transition-only --dpi 720
```

The scope is8,510 cells:6,543 threshold-band cells plus1,967 in one eight-neighbor
ring;7,467 supercritical points are searched and1,043 subcritical controls retain
the original policy. The32-point pilot covers the band and both boundary sides,
adds32 independently seeded directions, and is independently replayed before
the full run. Matching checkpoint fingerprints permit reuse of those pilot
cells. Search files and receipts belong under
`exploration_pipeline/{outputs,logs}/screening_transition_objective_refinement/v1/`.
Do not change the frozen search algorithm/configuration and reuse a different
computation under that owner. `--run-name` names a new explicit owner when a
different algorithm is intended. Terminal failures stop dispatch and preserve
completed evidence. Worker CPU time is distinct from wall time, and cached pilot
CPU time is not counted again as newly computed full-run work.

Promotion independently replays all selected initial/second/third states and
incumbents using the core final-state API. Death/YLL weights are constructed
from population and the corresponding risk inputs rather than using the
infection objective. Only strict improvements are published; initial/vaccine
fields and outside-scope cells remain original. Each companion owns
`summary.csv`, `cell_manifest.json`, `independent_review.json`, `run_metadata.json`
and `validation.json` under
`outputs/first_opt_screening_dynamics/<version>/transition_refinement_<objective>_v1/`.
The cell manifest references the preserved full exploration search histories.
Existing complete matching companions can be checked without another search.
Original aggregates and the v6_c companion remain unchanged. Numerical search
warnings and finite-search limitations are retained; no smoothing or global/
minimum-resource certificate is introduced. Selective rendering updates eight
PNG files and preserves the other sixteen same-set images, existing v6_c
images and preceding render receipts.

To diagnose transitional-screening search failures around the initial
withdrawal threshold, first benchmark eight cells, then run the complete local
band and plot the comparison:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --pilot --workers 4
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_transition_refinement --dpi 300
```

Only the 1,766 cumulative-infection cells with `1 < R_eff^post <= 1.6` are
refined; initial policies, vaccination, and all other cells are not optimized
again. Low-intensity ray searches and threshold candidates precede four-start
local refinement, with strict full-final-state evaluation and the saved
strategy retained as an incumbent. The prototype checks model/configuration
and contact provenance and resumes only matching atomic checkpoints under
`exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/cells/`.
The same output root holds `pilot.csv` and `summary.csv`; `pilot.json` and
`validation.json` belong under
`exploration_pipeline/logs/screening_transition_threshold_refinement/v1/`.
The plotter requires complete selected-band coverage, writes
`figures/tmp/screening_transition_refinement_comparison.png` and
`figures/tmp/screening_transition_refinement_slices.png`, and records rendering
checks under `analysis_pipeline/logs/screening_transition_refinement/validation.json`.
Outside-band values are unchanged source values. The search does not certify
global optimality or minimum resource use among equally effective strategies.
The comparison explicitly reads the original grid even after the following
approved promotion, so its saved-versus-refined meaning is preserved.

Promote the completed refinement and selectively replace its formal figures:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --transition-only --dpi 720
```

The promotion is idempotent for matching artifacts and rejects a conflicting
revision. It checks the full selected band and source hashes, copies
`source_curves.csv` and all 1,766 `cells/*.json`, and derives a canonical
buffer-only `summary.csv` patch beside `run_metadata.json` and `validation.json`
under `outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/`.
The matching root `logs/` directory retains `source_validation.json`,
`source_review.json`, and `extra_direction_review.json`. `--check-only`
verifies the installed revision without replacing it. This stage does not
rerun model dynamics or optimization; original v6 aggregates, shards, and
provenance remain unchanged.

The focused cumulative plot loader requires this companion and applies it by
default. Only transition fields of the selected cumulative-objective cells
are replaced. Death and YLL endpoint values are derived from the selected age
states, not newly optimized objectives. Initial policies, vaccination, other
objectives, and outside-band cells keep their original values. Historical
comparisons opt out explicitly with `apply_refinement=False`; other readers
of the original aggregate do not automatically acquire the refinement.

`--transition-only` replaces these files in
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/`:

- `screening_v6_cumulative_buffer_third_final.png`: 1512 by 1200 pixels;
- `screening_v6_cumulative_buffer_and_targeting.png`: 2880 by 1200 pixels;
- `screening_v6_cumulative_r0_3_transitional_npi_slice.png`: 1344 by 1152 pixels.

The commands retain the original canvases at 720 DPI and do not update manual
composites or manuscript image copies. Plotting only the selected transition
panels leaves the unrelated curated images unchanged.
The completed promotion/redraw receipt is
`analysis_pipeline/logs/screening_transition_refinement_promotion/validation.json`;
it records the companion scope, unchanged source fields and hashes, and which
images changed without changing dimensions.

The local joint vaccination/transitional-screening pilot is archived. Its
producer, test, outputs, and receipts are in the unplotted-experiment archive,
and the plotter and PNG are in the temporary figure archive. Restore the
required files at their recorded project-relative paths for local recovery.
The historical workflow was:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --workers 4
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_pilot --dpi 300
```

The fixed `R0=3` grid has initial screening totals `0.1, ..., 0.5` and available
vaccine coverage-equivalent budgets `B=0, 0.1, ..., 0.6`. Existing initial
on-intervention policies and their terminal states are read and replayed,
not reoptimized. Subsequent eight-age vaccine allocation and four-band
transitional screening jointly target final cumulative infections, subject
to a vaccine budget upper bound. Vaccine protection persists across both
later final-state predictions. Verified sufficient-vaccine cells attain the
initial cumulative burden with zero transitional screening and do not require
a 12-variable search; insufficient-supply cells are compared with separately
designed policies. The search is an exploratory numerical benchmark, not a
global-optimality or minimum-resource certificate.
The gain over sequential design compares best-found candidates under finite
search budgets; the joint branch has additional DE search effort, and the
sequential comparator is not certified globally optimal.

The run writes scientific data/checkpoints under
`exploration_pipeline/outputs/joint_vaccination_transition_pilot/v1/` and
timing/validation records under the matching exploration log path. The
`--check-only` command validates saved results without repeating the search.
The output root holds `summary.csv`, `run_metadata.json`, and 35 atomic
`cells/i{total_index:03d}_b{budget_index:03d}.json` files; the log root holds
`inputs.json` and `validation.json`. Metadata separates preparation, parallel
search, neighbor repair, and summed cell work. The validation receipt records
validation and total wall time; summed cell elapsed/CPU work is not parallel
wall time and must not be added to overlapping parent CPU measurements.
The plot command writes `figures/tmp/joint_vaccination_transition_pilot.png`
and its receipt under `analysis_pipeline/logs/joint_vaccination_transition_pilot/`.
It displays final burden, gain over sequential design, transitional intensity,
both contact preferences, and measured cell time. This local test submits no
SLURM jobs and leaves formal outputs and curated images unchanged.

The joint evaluator's focused software checks can be run independently:

```powershell
.\.conda-env\python.exe -B -m pytest tests/exploration_pipeline/test_joint_vaccination_transition_pilot.py -q -o cache_dir=tests/.pytest_cache --basetemp=tests/.pytest-tmp/joint_vaccination_transition_pilot --junitxml=tests/logs/joint_vaccination_transition_pilot.xml
```

These tests check persistent vaccine protection against independent scalar
terminal solutions and the existing zero-vaccine/zero-transition paths; they
do not establish the search's global optimality.

To render vaccination following a deaths-optimized initial NPI from the saved
v6 first-opt summary and age distributions:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_deaths_vaccination --dpi 720
```

The command validates input receipts and selects `objective=deaths`; vaccination
still minimizes coverage equivalent subject to preventing resurgence. It
reuses the cumulative-infections reference's threshold definitions and masks
infeasible cells, writing the 2880×1200-pixel diagnostic to
`figures/tmp/screening_v6_deaths_vaccination_and_targeting.png`. The receipt at
`analysis_pipeline/logs/screening_v6_deaths_vaccination/render_metadata.json`
records source hashes, allocation-total checks, reproduction-number checks,
and image metadata. This is a result-only render: it does not rerun simulation
or optimization, modify formal data, or overwrite curated figures.

To render both endpoints and screening allocation of the strategy optimized
for post-withdrawal cumulative infections from saved v6 second-opt results:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_post_withdrawal_panels --dpi 720
```

The command reads validated `outputs/second_opt_screening_dynamics/v6/`
results with `objective=cumulative_infections`, retaining the source's
`valid_with_warnings` status. It writes
`figures/tmp/screening_v6_cumulative_second_opt_final_states.png`
(2880×1200 pixels) and
`figures/tmp/screening_v6_cumulative_post_withdrawal_contact_targeting.png`
(1512×1200 pixels), using the curated cumulative panels' layout and fonts.
The paired endpoint panels use the same post-withdrawal-optimized strategy;
the allocation panel shows contact-weighted minus population-weighted
screening allocation in percentage points. The render receipt is
`analysis_pipeline/logs/screening_v6_post_withdrawal_panels/render_metadata.json`.
The post-withdrawal threshold uses a hatched critical band
`abs(R_eff_post - 1) <= 1e-6` with an explicit footnote, avoiding contours of
numerical noise near one. The tolerance is recorded in the render receipt.
No optimization or dynamics is rerun, and formal results and curated figures
are preserved.

For the separately validated `v6`, `R0=3` screening boundary grid, render six
temporary figures from its saved data:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_boundary_grid_heatmaps --dpi 240
```

The plotter verifies the receipt, hashes, labeled axes, and complete 24-case
101 by 101 grid under `outputs/screening_boundary_grid/v6_r0_3/`. It reads
`normalized_totals` without importing or rerunning the experiment and writes
`figures/tmp/screening_boundary_grid_v6_r0_3_{cumulative_infections,deaths,yll}_{npi_on,npi_off}.png`.
Each metric has separate NPI-on and cumulative NPI-off figures, each arranged
as six fixed-age-pair rows by four endpoint columns in the order `(0%,0%)`,
`(0%,100%)`, `(100%,0%)`, `(100%,100%)`. The remaining two groups span 0%--100%
screening, with `varying_groups[0]` horizontal and `varying_groups[1]` vertical.
Each metric uses one shared color range across both phases and all 24 cases;
cumulative infections are population percentages, while deaths/YLL are per
100,000 population. Rendering logs and plotting caches stay under
`analysis_pipeline/logs/screening_boundary_grid_heatmaps/`.

Render the saved `v6`, `R0=3` penalty comparison without rerunning optimization
or trajectories:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

The plotter reads `outputs/screening_penalty_case_study/v6_r0_3/` and its
`first_final/` addition, verifies source hashes and the supplemental/addition
receipts, and writes 14 images under
`figures/tmp/screening_penalty_v6_r0_3_*.png`. They show age screening rates and
resource shares, changes in all four penalties and both analytical final
states, six cumulative time-course comparisons, and three NPI-off increment
comparisons. Every comparison includes the matching original unpenalized
baseline and four strategies at all five second-final loss caps, combining
63 records. Time courses retain independent phase clocks; NPI-off uses
the primary `1e-8` seed and a symmetric-log axis, linear through day 100.
Deaths/YLL on time curves are weighted natural removals; the final-state panels
use weighted cumulative infections. The existing three-error main-validation
exception is explicitly annotated and preserved; supplemental validity does
not supersede it, and unrelated errors stop rendering. The source/output
manifest, rendering log, and Matplotlib cache belong under
`analysis_pipeline/logs/screening_penalty_case_study/`. See the figure inventory
in [`analysis_pipeline/README.md`](../analysis_pipeline/README.md).

The terminal R0 sweep has passed its aggregate gate with zero errors and its
production results are synchronized locally. Render the temporary R0
comparisons with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240
```

The command verifies `run_metadata.json`, zero-error `validation.json`, the
complete 101-by-63 identity grid, and source-table hashes before creating
thirteen PNGs under `figures/tmp/`. Cumulative infections, deaths, and YLL each
receive one trade-off, one analytical first/second-final-level, one four-age
allocation, and one 2-by-4 penalty-versus-unpenalized figure. In the latter,
the upper row shows raw penalty values and the lower row shows
`100 * (no-penalty value - penalty-strategy value) / no-penalty value`. One
additional 3-by-4 figure collects reductions in all four penalties for all
three health objectives. The plots include the unpenalized baseline and total,
fairness, older-age-preference, and first-final strategies. They show 1%, 2%,
and 5% caps, while the validated tables keep all five caps. No model, optimizer,
or trajectory is run. Source and all thirteen output hashes are recorded in
`analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json`.
`--input-root` and `--output-root` accept only a schema-compatible input and a
writable repository-owned output path. The current render uses the synchronized
validated production aggregate.

Render the five curated `v6` cumulative-infections figures with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --dpi 720
```

This result-only command reads the existing
`outputs/screening_boundary_grid/v6_r0_3/` tree plus
`outputs/screening_penalty_r0_sweep/v6/summary.csv.gz` and
`penalty_comparison.csv.gz`. It requires the complete 24-case, 101-by-101
boundary grid and its valid zero-error receipt. For the sweep it requires the
complete 101-R0, 6,363-policy and 25,452 penalty-comparison identities with a
zero-error aggregate receipt, then checks both recorded table hashes and every
selected curve.

The death figure suite and the $R_0=9$ slices use these commands:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.run --r0 9 --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --objective deaths
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --boundary-slices --r0 9
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --objective deaths --boundary-slices --r0 9
```

The $R_0=9$ run validates 24 inclusive 101-by-101 planes before plotting.
Files for this reproduction number include `_r0_9_` in their names. The
death curves, reductions and age-allocation examples use the
accepted death-objective policies from the terminal sweep.

Use `--all-boundary-slices` in place of `--boundary-slices` at `--r0 3` or
`--r0 9` to render all six fixed age-band pairs for the selected objective.
Each figure shows the `(0%, 0%)`, `(0%, 100%)`, `(100%, 0%)`, and
`(100%, 100%)` endpoints from left to right. The remaining bands vary along
the horizontal and vertical axes in age order. The original 40–59 and 60+
pair keeps its filename. The other filenames end in
`_boundary_slices_fixed_<first_band>_and_<second_band>.png`.
The renderer trims the vertical margins and identifies $R_0=9$ in the filename.

Prepare and submit the additional tolerance scans once:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.penalty_tolerances --stage prepare
.\sync_to_server.ps1 -AdditiveManifest logs/screening_boundary_grid/v6_penalty_tolerances_v1/deployment_request.json
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.penalty_tolerance_client --submit
```

Follow the released receipt with the same client using
`--receipt EXACT_RELEASED_RECEIPT`. Add `--watch` to run the task-specific
bounded follow-up in the background. On completion the client checks the
individual jobs and scientific gates, transfers the eligible aggregates and
scheduler logs and renders the three overviews. Once the accepted files are
local, use the result-only commands in the tolerance overview section below.
Additional physical prefixes stay in the matching server run owner.

The default cumulative-infections command writes five 720-DPI PNGs under `figures/plots/penalty_v6_c/`:

- `screening_penalty_v6_c_boundary_slices.png` contains boundary panels 21--24
  (internal case IDs 20--23). The four panels fix 40--59 and 60+ screening at
  `(0%,0%)`, `(0%,100%)`, `(100%,0%)`, and `(100%,100%)`; age 0--19 varies on
  the horizontal axis and age 20--39 on the vertical axis. Values are NPI-off
  cumulative infections as population percentages, with one shared vertical
  colorbar on the right labeled `Post-withdrawal cumulative infections (%)`.
- `screening_penalty_v6_c_final_states.png` groups three panels by penalty
  objective: screening allocation inequality, overall screening intensity,
  and on-intervention cumulative infections. Each panel compares the 1%, 2%,
  and 5% post-withdrawal loss caps with the unpenalized baseline across all
  101 calibrated unscreened $R_0$ values from 1 through 11. Main axes show
  analytical post-withdrawal cumulative infections in 0%--100%, with 25-point
  ticks. Each `Post-withdrawal infections (pp)` inset shows
  `100 * (post-withdrawal final size - on-intervention final size)` for the same
  saved strategies; the shared legend identifies loss caps and baseline.
- `screening_penalty_v6_c_reductions.png` contains the cumulative-infections
  row of the sweep penalty-reduction overview with older-age preference
  omitted. Its panels are titled `Screening allocation inequality`,
  `Overall screening intensity`, and `On-intervention cumulative infections` and use
  $R_0^{\mathrm{base}}$ on the horizontal axis. The middle quantity is the
  population-weighted mean of the four age-specific intensities. The colored
  curves mark 34 saved points from $R_0^{\mathrm{base}}=1.1$ through $11$ at
  intervals of 0.3. The source sweep retains all 101 points. Each panel contains the 1%,
  2%, and 5% loss-cap curves plus a 0% optimal-allocation reference. Its y-axis
  is `Reduction relative to reference (%)`. The shared
  loss-cap legend is placed inside the lower-right open region of the first panel.
  The corresponding `screening_penalty_v6_d_reductions.png` uses the same grid
  and places the shared legend in the upper-right open region of the third panel.
- `screening_penalty_v6_c_allocation_examples.png` fixes
  $R_0^{\mathrm{base}}=3$ and contains four equal-width outer panels ordered as
  `Optimal allocation (reference)`, `Screening allocation inequality`,
  `Overall screening intensity`, and `On-intervention cumulative infections`.
  The reference panel is one full-height age-group bar
  chart. Each penalty panel stacks three mini bar charts for the 1%, 2%, and 5%
  loss caps; each complete stack extends slightly higher than the reference
  chart to reduce the upper and lower margins.
  Every chart shows the four age-specific screening intensities under the shared
  y-axis label `Age-specific screening (%)`. The complete
  paper figure uses a 4:1 width-to-height ratio, omits bar-value annotations, and uses
  one consistent color for every bar in an outer panel, with distinct colors
  across the four panels. The scoped render records the ten selected sweep
  policies in `analysis_pipeline/logs/penalty_v6_c/allocation_examples_render_metadata.json`.
- The final-state, reduction and allocation-example panels use identical
  objective titles, and their reference legends/titles use
  `Optimal allocation (reference)`. The scoped label-only refresh of these
  three figures is recorded under
  `analysis_pipeline/logs/penalty_v6_c/label_update_20261108/v1/`;
  preceding full-render receipts are retained.
- `screening_penalty_v6_c_high_contact_preference.png` groups the same three
  penalty objectives into panels and plots their `Contact preference (pp)`
  versus $R_0=1.1$--$11$, comparing each loss cap with the unpenalized baseline;
  the $R_0=1$ source allocation is retained but not plotted. The
  values are the signed difference between contact-weighted and
  population-weighted screening intensities across all four policy bands,
  using the matching reciprocal contact input.

All five figures use a 7.2-inch physical width. In the order listed above,
their heights are 2.1, 2.5, 2.5, 1.8, and 2.5 inches, producing 5184-by-1512,
5184-by-1800, 5184-by-1800, 5184-by-1296, and 5184-by-1800 PNGs at 720 DPI. They omit figure-level titles,
subtitles, bottom explanatory text, and panel-letter labels. Necessary panel
content titles, axes, legends, and loss-cap labels remain.
The older-age penalty is omitted from all four sweep-derived figures. All loss
caps refer to analytical NPI-off cumulative infections; the inset uses
analytical NPI-on first finals rather than time-course endpoints. Penalty reduction is
`100 * (no-penalty value - penalty-strategy value) / no-penalty value`; a gap
denotes a no-penalty magnitude no larger than `1e-12`. The plotter reruns
neither optimization nor dynamics. Output hashes, pixel dimensions, source
hashes, selection, and status are recorded in
`analysis_pipeline/logs/penalty_v6_c/render_metadata.json`; the Matplotlib
cache remains under the same log subtree. The manifest records the sweep as a
separate `r0_sweep_source` and structures the boundary, final-state,
penalty-reduction, allocation-example, and contact-preference choices independently under
`selection`.

Render the separate temporary susceptibility diagnostic with:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_penalty_v6_c_susceptible_tolerances --dpi 480
```

It uses all40,804 points from the same $R_0=3$ cases20–23. The common saved
best-found penalty reference has post-withdrawal cumulative infection fraction
`0.534377941093592`; eligible points satisfy
`F_post <= (1 + tolerance) * F_reference`. The1%,2%,5% sets contain14,46,772
points. Their pre-withdrawal susceptible fractions are exactly one minus the
saved on-intervention cumulative fractions, with population weighting only for
the total. It writes masked slices and all eight-age profiles as
`figures/tmp/screening_penalty_v6_c_tolerance_susceptible_{slices,by_age}.png`.
Outside-cap cells are gray, and empty panels explicitly report no qualifying
points. All-point and eligible-point CSVs, counts and source/render receipts use
analysis `penalty_v6_c/slice_susceptible_tolerances_20261110/v1` owners.
Outputs are exclusive: preserve existing diagnostics. No four-dimensional scan,
simulation, optimization, smoothing or subsampling is performed; the saved
reference remains best-found rather than a certified global optimum.

The independently authorized full-space susceptibility scan uses:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.full_space --stage prepare
.\sync_to_server.ps1
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.full_space_client --submit
```

Prepare the immutable manifest only once. Guarded deployment must pass its
queue/path/preview/post-transfer checks before submission. The submitter reads
the active partition and direct user CPU/submission limits and accepts the
complete held graph before releasing preflight:
`preflight -> compute array -> validate -> aggregate -> validate-aggregate`.
At20 compute tasks this is24 physical allocations, with at most1920 worker CPUs.
Each compute allocation requests64 GiB and a finite four-hour ceiling; serial
gates request finite CPU/memory/time budgets. Ceilings are not runtime estimates.
The old slice timing extrapolates to73.4 single-core-equivalent hours, without
claiming full-run measurement or ideal parallel scaling.

The101 atomic prefix files cover all104,060,401 points. Full population
susceptibility and post-final scores are retained, plus every5%-eligible
eight-age profile and exact indices. Uncompressed scientific payload is bounded
by about17.4 GB before publication temporaries; expected compression and eligible
counts are unmeasured. There are101 prefix files, a compact eligible aggregate
and a finite set of receipts/logs, rather than one file per configuration.

Follow only the returned complete released receipt with
`full_space_client --receipt EXACT_RELEASED_RECEIPT --watch` in a hidden local
background process. Calls are serial, the watch is finite, and failures stop
without modifying authentication, resubmitting or cancelling. Synchronization
requires every physical task `COMPLETED/0:0` and both scientific gates valid
with zero errors; nonempty scheduler stderr pauses for review. The local helper
pulls only `{outputs,logs}/screening_boundary_grid/v6_r0_3_full_space_v1/`, verifies
all prefix/aggregate digests and tolerance counts, then renders age-density and
exact empirical-CDF figures under `figures/tmp/`. All eligible configurations
contribute; density uses1-pp bins, with no smoothing or sampling.
The local presentation alternative uses the already accepted aggregate:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_full_space_susceptible --distribution-view
```

It writes
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{age_distributions,total_distribution}.png`
and `distribution_plot_receipt.json` in the same analysis log owner. The grouped
empirical violins use0.1-pp bins, exact medians/quartiles and full observed
ranges; the filled total-density curves use0.025-pp bins and unit area. Every
eligible configuration contributes. Earlier views and receipts remain available.

For a standalone population-wide violin comparison, use:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_full_space_susceptible --overall-view
```

This adds `figures/tmp/screening_full_space_v6_r0_3_susceptible_overall.png`
and `overall_plot_receipt.json`, with population-weighted totals checked against
the saved eight-age fractions and all accepted configurations included.

Compute and render the requested exact-strength on-intervention reference with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.matched_on_reference
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_full_space_susceptible --matched-on-reference
```

The first command creates one separate policy and hard validation under
`outputs/screening_boundary_grid/v6_r0_3_matched_on_reference_v1/`, with search
evidence under the matching log owner. It fixes the exact population-weighted
total of the saved post-withdrawal optimum, uses32 feasible production starts
and16 independent audit starts, and strictly replays the selected production
candidate. Existing completed reference records are preserved. The second
command reads the valid policy and adds
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{age,overall}_with_on_reference.png`.
The overall graph marks separate y-axis segments to display both the reference
near99% and the candidate distributions near44–49%. The comparator is outside
the post-loss caps and remains a separate reference; no audit candidate or
additional point is inserted into the accepted sets.

For a reference family spanning the current post-loss policies' intensities:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m experiments.screening_boundary_grid.on_strength_grid
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_on_strength_grid
```

The first command extracts each tolerance set's population-weighted intensity
range and uses their union (the nested5% set) for ten equally spaced totals,
including endpoints. It minimizes on-intervention cumulative infections at
each exact total with32 production and16 independent audit starts, using eight
local single-threaded worker processes. Every start must succeed; objective
disagreement must be at most1e-8 and resource residual at most1e-10. Audit
candidates are not adopted. The separate output/log owner is
`screening_boundary_grid/v6_r0_3_on_strength_grid_v1/`; outputs include
`design.json`, ten `points/point_XX.json`, `susceptible.csv` and `validation.json`.
Completed computations are protected from overwrite. These continuous reference
policies do not inherit the post-loss cap. The result-only second command checks
hashes and population-weighted susceptibility and creates
`figures/tmp/screening_on_strength_grid_v6_r0_3_susceptible.png`, with a receipt
under `analysis_pipeline/logs/screening_boundary_grid/on_strength_grid_v1/`.
The ten markers are computed results; line segments are visual guides.

To show those same ten policies as references on the accepted distributions:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_on_strength_grid --as-reference
```

This creates additional age/overall figures named
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{age,overall}_with_strength_references.png`.
Purple colors encode the ten exact total intensities, and the original
post-withdrawal reference remains dashed gray. All three complete tolerance
distributions are retained. The reference family uses the union-wide strength
range, rather than ten new samples for each cap. The separate receipt owner is
`analysis_pipeline/logs/screening_boundary_grid/on_strength_grid_reference_v1/`.
This command only plots validated saved data.

Render the curated age susceptibility figure with the three tolerance
distributions alone.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --susceptible-by-age
```

The command uses the accepted $R_0=3$ full-space aggregate and writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_susceptible_by_age.png`
at 720 DPI. White markers indicate medians, thick bars show the interquartile
ranges, and thin bars show the full observed ranges. The metadata is
`analysis_pipeline/logs/penalty_v6_c/susceptible_by_age_render_metadata.json`.

Render the contact preference distributions for the same three tolerance sets.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --contact-preference-by-tolerance
```

The command computes the contact-weighted minus population-weighted mean
screening intensity in percentage points from the saved four-band allocations.
Each empirical violin includes all accepted policies in its tolerance set.
The 720-DPI figure is
`figures/plots/penalty_v6_c/screening_penalty_v6_c_contact_preference_by_tolerance.png`.
The metadata is
`analysis_pipeline/logs/penalty_v6_c/contact_preference_by_tolerance_render_metadata.json`.

Render the population-weighted overall screening intensity for the three
accepted tolerance sets.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --screening-intensity-by-tolerance
```

The command uses every saved eligible allocation and plots
`100 * sum(screening group population share * screening rate)`.
The 720-DPI figure is
`figures/plots/penalty_v6_c/screening_penalty_v6_c_screening_intensity_by_tolerance.png`.
The metadata is
`analysis_pipeline/logs/penalty_v6_c/screening_intensity_by_tolerance_render_metadata.json`.

Combine the three tolerance distributions on a canvas that matches the
final-state figure.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-distributions
```

The left panel shows pre-withdrawal susceptibility by age. The two narrower
panels show contact preference and overall screening intensity. The dashed
marks in all three panels use the unpenalized reference that defines the
loss tolerances. At 720 DPI the output is 5184 by 1800 pixels in
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_distributions.png`.
The source records, quantiles and reference values are recorded in
`analysis_pipeline/logs/penalty_v6_c/tolerance_distributions_render_metadata.json`.

Render both final-size distributions for the three accepted tolerance sets.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --final-size-by-tolerance
```

The left panel shows the on-intervention cumulative infections calculated
from saved susceptibility. The right panel shows the saved cumulative
infections after withdrawal. Both panels share a population-percentage
scale and mark the same allocation used to define the loss tolerances.
The output is 5184 by 1800 pixels at 720 DPI in
`figures/plots/penalty_v6_c/screening_penalty_v6_c_final_size_by_tolerance.png`.
The counts, quantiles and reference values are recorded in
`analysis_pipeline/logs/penalty_v6_c/final_size_by_tolerance_render_metadata.json`.

Render the four seven-panel tolerance overviews from the accepted local
results.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-overview --objective cumulative_infections --r0 3
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-overview --objective cumulative_infections --r0 9
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-overview --objective deaths --r0 3
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-overview --objective deaths --r0 9
```

The $R_0=3$ cumulative-infections figure reads the accepted full-space
aggregate. The other three figures use the accepted penalty tolerance
aggregates. Both loaders use the original manifest verifiers with the
historical configuration snapshot at
`config/experiments/screening_tolerances_v1.second_wave_configuration.py.txt`.
The snapshot must match the size and SHA-256 recorded for the original
configuration path. Its Git attributes preserve the checked-in line endings.
The loaders verify the accepted artifacts and
recalculate eligible policy counts from the saved outcomes.

For an isolated copy, set `--output-directory` to a fresh directory under
`figures/tmp/`. By default, isolated render metadata uses a matching
`renders/` subdirectory under the objective's analysis log directory.
Use `--log-directory` to choose a path under `analysis_pipeline/logs/`.
Existing figures or metadata at the selected output paths cause the command
to stop. The following command writes the $R_0=9$ deaths overview to separate
figure and metadata directories.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --tolerance-overview --objective deaths --r0 9 --output-directory figures/tmp/screening_penalty_overviews --log-directory analysis_pipeline/logs/screening_penalty_overviews
```

The age panel spans the right side. The left side places screening
inequality, overall screening intensity and on-intervention final size in
the top row, then contact preference, added infections after withdrawal
and post-withdrawal final size in the bottom row. The added-infections
violins show the difference between the two final sizes in percentage
points. Each panel shows the saved optimal allocation with a dashed
mark, which is horizontal at zero for added infections. The
5184-by-1800-pixel, 720-DPI cumulative-infections figure at $R_0=3$ is
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_overview.png`.
Its metadata is `analysis_pipeline/logs/penalty_v6_c/tolerance_overview_render_metadata.json`.
Death plots use the `penalty_v6_d/` directories. Filenames for $R_0=9$
include `_r0_9_`.

Queue, scientific-compute window, preflight, validation/aggregation, synchronization,
plotting and physical-allocation CPU/node hours are recorded separately.

Render the two validated single-group results independently with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_final_state_grid
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_withdrawal_example
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_r0_2_final_size_slice
```

Each plotting entry point reads only its corresponding CSV, metadata, and
validation result files, verifies their data SHA-256 and row receipts, and does
not import or rerun experiment code. They write
`figures/plots/resurgence_illustration/single_group_final_state_grid.png` and
`figures/plots/resurgence_illustration/single_group_withdrawal_example.png`. The latter reads the
`scenario` long table once and overlays the controlled-then-reopened and
no-control cumulative-infection curves in a clean 0--600 day window. The
horizontal axis is `Time (days)` and the intervention interval is labeled
`NPI implementation`; the plot retains the legend and omits the title, point
annotations, and explanatory footnotes.
The third command writes the validated R0=2 final-size slice to
`figures/plots/resurgence_illustration/single_group_r0_2_final_size_slice.png`.
At 300 DPI, the grid, withdrawal, and slice canvases are 6.72 by 2.8 inches
(2016 by 840 pixels), 8/3 by 2.0 inches (800 by 600 pixels), and 3.0 by 2.3
inches (900 by 690 pixels), respectively. The withdrawal and slice renderers
use single-line cumulative-infection y-axis labels.

Render the validated eight-age contact-scale figures without rerunning the
experiment:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_age_contact_scale_rebound
```

It reads the two experiment CSVs with their separate metadata and zero-error
validation receipts, then writes an NPI-on/NPI-off final-state grid, an
`R0=2` contact-scale slice, and a finite-day lift/no-NPI comparison to separate
`figures/plots/resurgence_illustration/age_contact_scale_*.png` paths. The
existing single-group figures remain unchanged.

After synchronized `dynamics_v1` results pass local validation, render the
independent time-evolution grid and `R0=2` slice with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_dynamics
```

The two `_dynamics.png` outputs share the existing
`figures/plots/resurgence_illustration/` directory and preserve the prediction
grid's 2016-by-840 and slice's 900-by-690 pixel dimensions at 300 DPI.
The grid labels its vertical axis `Intervention intensity (%)`. The slice
uses that label on the horizontal axis and `Cumulative infections (%)` on the
vertical axis.

The three age-contact lifting/slice figures use red for withdrawal and blue
for active NPI. The lifting example uses small single-line labels for the saved
on/post final predictions; both `R0=2` slices identify their own uncontrolled
baseline through a gray reference and an `Uncontrolled` legend entry. These
annotations omit numerical values. The dynamics plotter
checks the saved scientific manifest's self-checksum, dataset identity and
CSV/metadata hashes bound by the original zero-error validation, then rechecks
all aggregate coordinates and age totals read-only. It renders the historical
result under its recorded source identity; it does not rerun simulations or
rewrite the experiment receipts after a source-code edit.

Render the bilingual introductory schematic from the same validated example:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_control_withdrawal_schematic
```

It reads the existing CSV and its receipts without rerunning the SIR experiment,
and writes `figures/control_withdrawal_schematic.{png,svg,pdf}` in English plus
`figures/control_withdrawal_schematic_zh.{png,svg,pdf}` in Chinese. SVG text is
editable and PDF output is vector-based. The mechanism and three conditional
exit paths accompany the saved controlled and no-control curves. It divides
day values by the recorded mean infectious period for its normalized time
axis. The first-stage endpoint is day 300, approximately 59.45 mean infectious
periods; the conditional paths do not model vaccine arrival time or probability.

Historical progress reports and their retained figures or derived analysis
products are frozen records, not active inputs or commands.

## Artifact ownership

Render the shared model-input figures and parameter table from the repository root.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_shared_model_parameters
```

The renderer writes `population_and_contacts.png`,
`infection_timing_and_screening.png`, and the Markdown table to
`figures/plots/shared_model_parameters/`.
The render receipt is in `analysis_pipeline/logs/shared_model_parameters/`.

| Owner | Logs | Outputs |
|---|---|---|
| Data pipeline | `data_pipeline/logs/` | scientific datasets under `data_assets/` |
| Tests | `tests/logs/` | pytest cache and temporary files under `tests/` |
| Exploration pipeline | `exploration_pipeline/logs/` | `exploration_pipeline/outputs/` |
| Formal experiments | experiment-owned subtrees under `logs/`; optimization families use version children, the original rebound artifacts use unversioned experiment roots, and the independent age-contact-scale time evolution uses `dynamics_v1/` | matching experiment-owned subtrees under `outputs/`, with the same distinction |
| Formal analysis | `analysis_pipeline/logs/` | optional derived data in `analysis_pipeline/outputs/` and final images in `figures/` |

The active plotting commands write directly to `figures/`; other analyses use
`analysis_pipeline/outputs/` only when a derived plot-ready table is actually
needed. Retained unrelated or historical files inside an artifact root do not
transfer ownership to the active workflows.

## Remote execution

The four fixed-total experiments, free NPI-on continuation, terminal penalty
R0 sweep and eight-age contact-scale `dynamics_v1` grid have declared remote
production chains. Free-closure, free-screening, single-group and the original
eight-age prediction/example artifacts retain their local entry points.

Each `free_npi_on_screening_continuations/{v5,v6,v7}` profile uses a separate
scheduler-resident chain:

```text
reuse validated fixed-total cells
    -> compute array[0-(N-1)]
    -> hard cell validation (303 cells)
    -> aggregate
    -> aggregate validation
```

The checked-in launcher selects an active compatible partition and checks
association headroom before submission. A compute element requests a full
96-CPU, 375-GiB node with one task, while reuse and post-processing are serial.
Every edge is submitted at once using `afterok` and invalid-dependency
cancellation. The default chunk count is four (bounded to 1–20); each version
uses `N+4` scheduler slots. Following the mandatory deployment and preflight
policy, submit each version from the authorized remote project root with:

```bash
FNOC_VERSION=v5 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
FNOC_VERSION=v6 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
FNOC_VERSION=v7 FNOC_CHUNK_COUNT=4 bash experiments/free_npi_on_screening_continuations/slurm/submit.sh
```

The launchers write submission receipts and scheduler logs under
`logs/free_npi_on_screening_continuations/{v5,v6,v7}/`; the corresponding
`validation.json` is the completion gate. Synchronize only the separately
validated new result subtrees to identical local paths, then run the local
receipt check and selected result-only plot. Do not sync or overwrite the
pre-existing free/fixed-total results.

`first_opt_dynamics/v2` has a declared scheduler-resident production DAG:

```text
fixed array[0-19]
    -> fixed hard validation
    -> continuation array[0-19]
    -> continuation hard validation
    -> aggregate
    -> aggregate validation
```

Each array element invokes
`experiments/first_opt_dynamics/slurm/compute.sbatch`, requests one complete
`v6_384` node with one task, 96 CPU cores, `--mem=375G`, and pins numerical
libraries to one thread per worker. The four post-compute gates invoke
`experiments/first_opt_dynamics/slurm/postprocess.sbatch`. Submit every known
edge with `afterok` dependencies in one handoff; a hard validator must exit
nonzero on scientific or provenance failure so downstream work cannot run.

`second_opt_dynamics/v1` uses a separate scheduler-resident DAG:

```text
second-opt array[0-19]
    -> strict cell validation
    -> aggregate
    -> aggregate validation
```

Each array element invokes
`experiments/second_opt_dynamics/slurm/compute.sbatch` on one full `v6_384`
node with 96 CPU cores and `--mem=375G`; the gates invoke its
`postprocess.sbatch`. The 20 simultaneous elements use up to the declared
1,920-core account quota. Every known dependency is submitted at the same
handoff with `afterok` and invalid-dependency cancellation.

Each `first_opt_screening_dynamics/{v5,v6,v7}` profile uses the corresponding
six-node screening DAG:

```text
fixed array[0-(N-1)]
    -> fixed hard validation
    -> continuation array[0-(N-1)]
    -> continuation hard validation
    -> aggregate
    -> aggregate validation
```

Its two arrays use
`experiments/first_opt_screening_dynamics/slurm/compute.sbatch`; the serial
gates use its `postprocess.sbatch`. Each compute element requests one full
`v6_384` node, 96 CPU cores, and `--mem=375G`. The continuation stage starts
only from a valid fixed gate. Both arrays use the same receipt-recorded positive
chunk count `N`; the launcher defaults to 20 and accepts at most 20.

Each `second_opt_screening_dynamics/{v5,v6,v7}` profile uses the corresponding
four-node DAG:

```text
second-opt array[0-(N-1)]
    -> strict cell validation
    -> aggregate
    -> aggregate validation
```

Its launchers live under
`experiments/second_opt_screening_dynamics/slurm/` and use the same full-node
compute allocation. Submit every known edge for both screening DAGs with
`afterok` and invalid-dependency cancellation. Its receipt-recorded chunk count
`N` is restricted to 1–20 and defaults to 20.

Code deployment remains explicit and reproducible:

```powershell
.\sync_to_server.ps1 -DryRun
.\sync_to_server.ps1
```

After deployment and remote preflight, launch the complete screening graphs
from the authorized remote project root with their checked-in submitters. The
version-aware launchers default to `v5` and accept only `v5`, `v6`, or `v7`,
always pairing a version with its own configuration, output, log, and temporary
paths. Each stage also uses job-specific XDG cache, configuration, and data
directories beneath the authorized remote root so concurrent array elements do
not share writable runtime state; these paths are not scientific result trees.
Superseded versions are archived and rejected. Submit all six
DAGs in one bounded handoff:

```bash
FIRST_OPT_SCREENING_RUN_VERSION=v5 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v5 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
FIRST_OPT_SCREENING_RUN_VERSION=v6 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v6 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
FIRST_OPT_SCREENING_RUN_VERSION=v7 FIRST_OPT_SCREENING_CHUNK_COUNT=4 bash experiments/first_opt_screening_dynamics/slurm/submit.sh
SECOND_OPT_SCREENING_RUN_VERSION=v7 bash experiments/second_opt_screening_dynamics/slurm/submit.sh 1
```

The three first-opt graphs contribute 36 jobs and the three second-opt graphs
12 jobs, for 48 submission slots. Their arrays can activate at most 15 full
nodes (1,440 CPU cores) at once, leaving headroom below the checked
`MaxSubmit=50` and `GrpCPU=1920` limits. Select other receipt-recorded chunk
counts only after rechecking both limits.

The local working tree is the one-way source. The script uses the existing WSL
`papp_cloud` client, validates the authorized remote root and every destination,
refuses deployment while this account has active SLURM jobs, previews each
transfer, and then verifies it with another dry-run. It synchronizes only
explicit source, configuration, input, test, documentation, and curated-asset
subtrees. It creates artifact ownership directories when absent but never
uploads local logs or generated outputs and never replaces remote environments,
caches, or temporary state. No periodic code synchronization is active; every
future `sbatch` submission must still run this entry point immediately before
the submission preflight.

Before every `sbatch` submission, also read and follow
`docs/ServerSubmissionPolicy.md` and the remote path restrictions in
`AGENTS.md`. That policy defines bounded preflight checks,
scheduler-resident dependencies, handoff, monitoring, result synchronization,
and accounting. After every required job is `COMPLETED` with exit code `0:0`
and aggregate validation is valid, pull each validated `v5`, `v6`, or `v7`
experiment/version result subtree to the identical local path and verify it
locally. After all nine screening result trees are accepted locally, render the
three free composites and nine fixed-total heatmaps. Do not mirror
the remote code tree back to Windows or pull
unvalidated intermediate shards merely because the compute arrays ended.

## Joint limited-vaccine and transitional-screening grid

Use the [joint experiment guide](../experiments/joint_vaccination_transition/README.md)
and mandatory [server policy](ServerSubmissionPolicy.md). After deployment,
submit `experiments/joint_vaccination_transition/slurm/submit.py` with the project
Python; its 36-combination array and four serial gates are submitted together.
Monitor with a background wake, never a foreground unchanged-state polling loop.
After successful accounting and zero-error gates, use the experiment's
`sync_from_server.ps1` with all five recorded IDs and `-ChunkCount 36`. Run the
local aggregate check and `analysis_pipeline.script_tmp.plot_joint_vaccination_transition`
only against the validated synchronized results. Temporary images use a separate
subdirectory under `figures/tmp/`; formal source results are never overwritten.

For the isolated recovery, pass
`--config config/experiments/joint_vaccination_transition_v1_recovery1.json` to
the Python submission, validation and plotting commands, and the corresponding
`-Config` argument to `sync_from_server.ps1`. Follow the experiment guide's
recovery deployment instructions for the pinned original manifest and code
snapshot. The recovery has its own submission claim and five job IDs. All 36
compute elements must succeed, including those that only verify and reuse
adopted rows; the failed original chain never satisfies the completion gate.

For a diagnosed validator-only defect after successful computation, use the
explicit validation-revision workflow in the experiment guide. Preserve old
code snapshots and the failed gate before preparing the exact revision ledger.
Deploy through the guarded synchronizer, verify the ledger, and submit only
`validate-cells -> aggregate -> validate-aggregate`; do not resubmit the completed
compute array. Pass `--validation-revision r1` to Python postprocessing and
plotting, and `-ValidationRevision r1` to result synchronization. Acceptance uses
the original successful preflight and all 36 compute elements plus the three
successful revision jobs. Original failed jobs remain in accounting and evidence.
Every revised gate must pass with zero errors before synchronization.

### Retired joint v3 refinement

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

For new joint work, use only the `v4_targeted` configuration, pinned plan v2 and
new manifest/submission handoff documented in the joint experiment guide.
`python -m experiments.joint_vaccination_transition.targeted_plan` is a
metadata-only builder that exclusively creates its destination; the already
frozen file must not be overwritten or rebuilt to hide a different scope.
The original plan is retained, and v2 changes donor metadata only. The new
runner's five stages are preflight, compute, validate-cells, aggregate and
validate-aggregate. Deploy through the ordinary guarded synchronization path,
verify the complete held dependency chain before release, and bind actual
jobs to the new handoff. The accepted released chain 38517402..38517406 already
exists; these preparation instructions do not authorize repeating deployment,
submission or release. A current capacity check must leave existing sequential
allocations unchanged. Once full new scientific validation succeeds, synchronize
the new owner, verify local hashes and render unsmoothed figures in its separate
temporary directory. Do not run the retired v3 full-sync commands for v4.

For deployment alongside active sequential jobs, use the reviewed narrow entry:

```powershell
.\sync_to_server.ps1 -AdditiveManifest <pinned-addition-request.json> -DryRun
.\sync_to_server.ps1 -AdditiveManifest <pinned-addition-request.json>
```

Both invocations use the exact allowlisted file records and verify sequential
manifest inputs; the first is read-only remotely. The second creates a new
archive owner, performs transfer preview/post-verification and exclusively
publishes missing files. Existing identical files are reused unchanged;
conflicts or unrecognized active jobs stop the operation. This does not change
the normal whole-tree queue guard. Preserve every deployment receipt and inspect
any unknown outcome before another action. Do not interpret these example
commands as authorization to repeat an already completed deployment.

The original/c1/c2 handoffs and `docs/ProjectHistory.md` preserve the exact
submission identities, scientific contracts, failed prerequisites and attempt
costs. Their former submit/repair/full-sync/full-plot commands are retired for
this run. Preserve v1/v2 source bindings, all immutable continuation receipts
and successful atomic outputs; never mark cancellation as scientific success.
The completed isolated snapshot below remains usable as partial evidence only.

#### Isolated preview of completed v3 chunks

The requested `v3_partial_preview_p1` snapshot is copied, locally checked and
rendered from the 31 original elements verified `COMPLETED/0:0`, excluding
chunks 0/3/6/9/15. Its 3,131 rows cover 316,231 cells, including 59,217 shortage
cells: seven infection, twelve death and twelve YLL combinations.
Only allowlisted final rows, chunk receipts, provenance and SLURM logs are copied
into new `outputs/joint_vaccination_transition/v3_partial_preview_p1/` and
`logs/joint_vaccination_transition/v3_partial_preview_p1/` roots. Preserve
remote/local file hashes, source and seed bindings, transfer previews and
accounting. Do not overwrite existing result trees or pull checkpoints/runtime
caches. Each selected chunk must pass local receipt/row integrity checks and
its audit coverage, distinct-start accounting, zero evaluation-failure and
`1e-6` gap checks before rendering.

The separate result-only entry point generated that snapshot's preview:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_partial_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

It has generated 31 six-panel figures, each 3024 x 1920 pixels, only in
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`, with the prominent
label `PARTIAL PREVIEW - full validation pending`. Missing combinations remain
missing; this is not a complete overview, whole-grid validation or formal
release. The command refuses to overwrite existing preview images or its
receipt. Preserve all old data, the 45 existing v2 temporary images and 35
curated images. The saved preservation check confirms all 92 baseline files
(80 images and twelve result/provenance records) unchanged. Rendering and
subset checks are recorded in
`analysis_pipeline/logs/joint_vaccination_transition/v3_partial_preview_p1/preview_plot_receipt.json`.
The normal refinement plotter and full mixed-job acceptance, transfer and
local check-only requirements remain unchanged. This fixed snapshot does not
add completed c1 replacements 9/15 or change any existing preview file.

#### Sequential-policy preview from the same fixed snapshot

The requested vaccination-first/transitional-NPI-second preview is complete
for the same 31-combination p1 snapshot. It uses each cell's retained
v2 sequential comparator, without remote access, new optimization or changes
to scientific source, the snapshot or old images:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_sequential_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

The command generated 31 six-panel images at 3024 x 1920 pixels under
`figures/tmp/joint_vaccination_transition_sequential_p1/`, with receipt
`analysis_pipeline/logs/joint_vaccination_transition/v3_sequential_preview_p1/preview_plot_receipt.json`.
Panels show sequential burden, extra burden relative to joint, sequential NPI
intensity, vaccine/NPI contact preferences and actual vaccine use. Do not label
joint-search elapsed time as sequential computation time. Partial labels state
that these are inherited v2 comparators; the minimum-vaccine boundary is only
a shared reference. All 316,231 fixed-vaccination checks passed; the objective
color scales match the joint p1 preview without extension. The 111 prior
images, 3,230 snapshot input files and three source records passed unchanged
hash checks. Preserve the rendered images and receipt; the command refuses
overwrites. Full warnings remain in the receipt, and full v3 validation remains
pending. Saved joint audits are not a new sequential-policy audit.

### Sequential vaccination-first restart

For the authorized chunk0/12 repair, use the isolated
`v2_restart_repair0_12_r1` configuration and `repair_pair_run` entry point.
Prepare its manifest once after code review, then deploy the exact additive
inventory through the ordinary synchronizer, preserving original and repair24
pins. `slurm/submit_repair_pair.py --manifest-sha256 HASH` submits and verifies
the complete six-task chain once: preflight, two parallel computes, cell
validation, aggregation and aggregate validation. The validator combines33
original results, repaired24 and the two new repairs, requiring42 successful
physical tasks including accepted predecessors. Read
[SequentialRepairPair.md](SequentialRepairPair.md); do not reuse the old40-task
or repair24 41-task completion helpers for this mapping.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.repair_pair_sync --receipt logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json
```

For this existing run, preparation, deployment and the complete six-task
submission are already finished. The accepted released chain is38551099 ->
(C0/38551100, C12/38551101) ->38551102 ->38551103 ->38551104. Use the exact
released receipt above; do not regenerate its manifest or repeat submit/release.
The latest user-requested check has passed all42 required physical-task
completion conditions, including both repairs and the three serial gates. This
delivery is complete. The3,889-file transfer closed under
`logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/sync/20261105T052411_34204/`
with3,787 files copied and102 identical files reused. Its only nonempty application
stderr is the preserved original0/12/24 C-audit failure evidence; each was read
in full. The local-only continuation under `sync/20261105T054153_29532/` passed
aggregate replay, plot-source checks and36-image rendering. All image hashes and
3024-by-1920 dimensions passed verification; two layouts were visually reviewed.
Use `logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/delivery_summary.json`
for the bound receipts and separate measured time/cost report. Formal data are
under `outputs/`, including the full36 `summary.csv.gz` under the repair-pair
owner. The36 delivered figures are in the temporary figure archive under
their original `figures/tmp/sequential_vaccination_transition_v2_restart/` path.
Do not repeat the displayed synchronization command, archive/download, local
continuation or plotting for this completed attempt. Automatic monitoring stays paused.

The user-requested compact chunk12 preview was synchronized without detailed
histories. Its `chunk.json` plus101 final rows are stored under the matching local
repair output owner and are bound by the receipt at
`logs/sequential_vaccination_transition/v2_restart_partial_p2_add_chunk12/sync_receipt.json`.
To verify or reproduce only the additive figure:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2_add_chunk12 --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2_add_chunk12 --dpi 240
```

The plotter refuses overwrites, verifies the original34 p2 images, reuses their
objective scale and adds one clearly labelled35/36 figure to the same temporary
directory. This compact preview does not replace the full mixed hard gates.
Restore the historical preview set from the temporary figure archive when
rechecking all 34 original images. The two receipt-bound $R_0=2$ images used
by the curated presentation remain at their original paths.

Repair output/log owners are separate from `v2_restart`; original failure and
history remain intact. The dedicated sync client requires the mixed scheduler
mapping and all scientific gates, verifies copied hashes and the aggregate,
then renders36 unsmoothed figures to the original user-designated final figure
directory. Detailed search/audit histories remain on the server. Its explicit
mixed transfer inventory supersedes the original helper's fixed file count;
the original40 tasks and prior41-task repair route are never relabelled successful.
Keep automatic monitoring paused. Run the sync command once on a direct user
request, follow any existing in-progress or local-continuation receipt, and do
not resubmit, release or cancel a task implicitly. Original failed0/12/24 costs
are retained separately from successful repaired tasks; cancelled unstarted
post-stages are not successful validation or aggregation.

The user has deferred the optional chunk16 spot repair. Final result
synchronization and plotting retain the original accepted `v2_restart` chunk16
(`v6`, R0=5, deaths), as already selected by the mixed-source mapping. Existing
results, images and failure evidence remain unchanged. Do not resume repair
work without a later explicit user request.

The retained chunk16 visual-patch implementation is a separate primary-death-only workflow.
Its exact region, scientific gates and finite resources are defined in
[SequentialRepair16Spots.md](SequentialRepair16Spots.md). Its one-time prepare,
additive deployment and submit/release are complete; the following commands are
the recorded entry points and must not be rerun for this deferred chain:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.repair16_spots_run --stage prepare
.\sync_to_server.ps1 -AdditiveManifest logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/deployment_request.json
```

```bash
.conda-env/bin/python -B -m experiments.sequential_vaccination_transition.slurm.submit_repair16_spots --manifest-sha256 HASH
```

The accepted chain was
`38552244 -> 38552245[0-11] -> 38552246 -> 38552247[0-11] -> 38552248 -> 38552249[0-11] -> 38552250`.
The submitter verifies the original successful chunk16 allocation, current
queue, account CPU/submit limits, node shape, all 40 held tasks and every
dependency before releasing preflight. The released preflight later failed
before science because absolute launcher paths did not satisfy the runner's
relative config/manifest string check; all39 descendants were cancelled without
starting. Do not call the submitter or release again for this failed graph.
Search, propagation and audit were designed with twelve48-CPU shards;
the apparent 48/24/36-hour limits are ceilings, not ETAs. A later integration
must explicitly choose the isolated repaired chunk; neither this workflow nor
its visual motivation changes the active chunk0/12 result mapping.

The original computation uses the independent configuration
`config/experiments/sequential_vaccination_transition_v2_restart.json` and
`experiments.sequential_vaccination_transition.simple_run`. Its explicit stages
are `preflight`, `compute --chunk 0..35`, `validate-cells`, `aggregate`, and
`validate-aggregate`; `--manifest-sha256` must identify the deployed immutable
manifest. `--stage prepare` freezes local code/configuration/source records without
scientific execution. Production computation runs on the authorized server.

Follow [ServerSubmissionPolicy.md](ServerSubmissionPolicy.md) and the
[experiment guide](../experiments/sequential_vaccination_transition/README.md)
for deployment and the complete scheduler-resident chain:

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

The compute tasks execute improved B search/audit, freeze vaccination, and then
improved C search/audit for their full combination. Validators require all
367,236 cells, source hashes, feasible policies, exact fixed B, strict replay,
complete audit starts, zero numerical failures and `1e-6` scaled-gap gates.
Retain warnings and signed regressions against the original comparator.

For the existing `38504771` array, consult the run handoff's concurrency
amendment: its current throttle is 36, while the immutable submission config
and receipt record the original 12. Per-task resources remain 32 CPUs, 120 GiB
and 120 hours. Do not edit the frozen configuration or rerun the submit/release
commands to reproduce this scheduler-only amendment. Maximum allowed concurrency
does not mean all tasks have already started; use current accounting evidence.

Copy accepted artifacts only into the matching local
`outputs/sequential_vaccination_transition/v2_restart/` and
`logs/sequential_vaccination_transition/v2_restart/` roots. Verify transfer hashes
and the local summary/receipt chain before plotting:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart
```

The plotter checks all 36 complete 101-by-101 grids and binds the exact summary
hash, validation, aggregate, cell-validation and manifest/configuration records.
It then writes 36 six-panel PNGs to
`figures/tmp/sequential_vaccination_transition_v2_restart/`, with unsmoothed
values and objective-shared scales. Plot logs/receipts stay under
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart/`.
Existing results and figures are preserved. The former unsubmitted v1 packed48
release procedure and sample-workload instructions are retired, with evidence
retained in [ProjectHistory.md](ProjectHistory.md). Actual job IDs, terminal
states and costs come from run receipts; implementation alone proves none of them.

#### User-requested partial preview while computation continues

Use the separate `experiments.sequential_vaccination_transition.partial_sync`
client only for an explicitly requested snapshot of individually confirmed
`COMPLETED/0:0` combinations. Its copied subset belongs under
`{outputs,logs}/sequential_vaccination_transition/v2_restart_partial_p1/`, preserving
the source manifest and submission identities. Verify selected hashes, complete
101-by-101 coordinates, fixed B and recorded zero-error B/C audit conditions.
Detailed search/audit histories remain on the server; do not claim full-grid
validation or a complete raw-history transfer.

The separate result-only entry point
`analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial`
consumes that verified snapshot and writes only the selected unsmoothed figures
to `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`, labelled
partial with full validation pending. Its receipt belongs under
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/`.
Do not change, resubmit or release existing jobs to make this preview. The full
40-task completion path and original figure destination remain unchanged.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_sync --receipt logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_sync --verify-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --dpi 240
```

`--verify-only` is local-only and does not recapture or expand the selection.
The partial `snapshot.json` preserves copied source/local paths and their hashes;
`plot_receipt.json` in the partial analysis log root records the rendered outputs.
If the copy reports `needs_stderr_review`, inspect the exact retained stderr
before accepting a reviewed snapshot; rendering rejects that unresolved status.

For the later fixed mixed-source 34/36 preview, use the p2 entry points below.
They reuse captured accounting evidence, copy 33 successful original chunks and
accepted repaired chunk 24, and never query, cancel, release or resubmit the
active chunk-0/chunk-12 repair jobs:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_mixed_sync
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.partial_mixed_sync --verify-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2 --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p2/snapshot.json --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2 --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p2/snapshot.json --dpi 240
```

The first command is one-shot and preserves an existing owner. The snapshot is
34/36 diagnostic evidence only: detailed histories remain remote, chunks 0 and
12 are not filled from failed predecessors, and final mixed validation remains
mandatory.

### Selected v6/R0=2 Sequential presentation

For fresh current time-data and analysis owners, compute data before plotting:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.time_examples_immediate_c
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_time_examples
```

The data command supports `--check-only`; existing owners are preserved.
The independent heatmap command remains
`analysis_pipeline.scripts.plot_sequential_v6_r0_2_selected`, retaining p2
panels1/4/5, Vmin lines and preference scales, with death burden0–350 per100,000.
All four PNGs use `figures/plots/sequential_vaccination_transition_v6_r0_2/`.
They crop to content with0.01-inch padding, retaining complete labels and
legends. The heatmaps are2845 by774 pixels at240dpi; time figures are3907-by-1956
for infections and3964-by-1956 for deaths at720dpi. Receipts distinguish nominal
canvases from saved image sizes.

Both time cases use v6/R0=2, initial screening15% and vaccine budget10%, with
unchanged source initial/B/C policies. The prescribed phases are initial
NPI0–300, uniform100-day vaccination300–400 under initial NPI, immediate
transitional NPI400–800, and withdrawal800–1000. C and the observation do not
require final states. Integration is0.01 days, sampled every0.5 days. Each case
has2,004 phase-tagged rows, including401 post-withdrawal samples.

At400, introduce10 infections per100,000 once. For within-age susceptibility
`S[a]` and population weights `w[a]`, `added[a]=0.0001*S[a]/sum(w*S)`, so the
population-weighted added fraction is0.0001. Decrease susceptibility and increase
cumulative infection and infection-age-zero history by `added`. Removed mass,
older infection cohorts, protection and coverage are preserved. Age counts
follow `w[a]*S[a]`. There is no daily repeated introduction or seed at withdrawal.
The source vaccine/NPI allocations are unchanged and efficacy is immediately90%.

Formal data/logs and matching analysis derived CSVs/receipts use
`v6_r0_2_time_examples_immediate_c`. Source hashes, age-array/CSV agreement,
phase timing, dose delivery, single-introduction mass and infection-history
continuity are checked. The same two time-image names are replaced; canvases
are4032 by1920 at720dpi, with a left time panel and wider allocation panels:
vaccination at upper right, transitional NPI at lower right. The canvas is
5.6-by2.667 inches,1/1.5 of the preceding width and height; main labels remain11
points and allocation labels9 points, with linear0–1000 time axes. Death ylim
is0–100 with ticks0/25/50/75/100. Colors are initial NPI blue,
vaccination green, transitional NPI orange and withdrawal red. Endpoint1000
is an observation, not a final-state claim. There is no smoothing or reoptimization.

The preceding60-day variant is preserved under the formal log's
`before_fixed100/`, including its data, receipt, code and both PNGs. Earlier
observation/full-tail owners and their failure/checkpoint evidence remain intact.

To add the four rebound-comparison figures from the completed original sources:

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_vaccination_transition.time_comparisons
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_comparisons
```

The data command also supports `--check-only`. Both commands preserve existing
comparison owners. Formal and analysis data/logs use
`sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/`. The four
new images in the selected figure directory end in `_rebound_comparison.png`
or `_time_evolution_comparison.png`; the original four PNGs are preserved.
Heatmaps add direct-withdrawal and vaccine-only outcomes from accepted B results,
including the zero-budget B control repeated across unused vaccine budgets.
The two1.35-inch controls are stacked at left, followed by three2.10-inch main
panels in one row at right. The2845-by-888 canvas retains the original width
and common burden scales. Each panel has its own colorbar with a clear gap
before the next panel; control colorbar labels wrap, and main-panel text is
larger. The first main panel labels the shared vaccine-budget y-axis, with
wider horizontal gaps and unchanged font sizes. Outer top and bottom margins
are10–12 pixels.
The dashed Vmin line is retained as a budget reference, including on the control.

The additional time paths withdraw at300 without vaccination, or at400 after
vaccination300–400. Both have one10-per100,000 introduction at400, matching the
original sequential path's total exposure and susceptible-weighted age rule.
Shared initial/vaccine age arrays and histories remain exact; only the new
branches are integrated. Every path is observed through1000 without a final-state
claim. Infection and death comparisons are3907-by-2436 and3964-by-2436 pixels,
respectively, at720dpi. Widths equal the original saved PNG widths; height grows
to accommodate the comparison legend. Y limits cover all three trajectories,
rounded to multiples of10. Time plots retain natural-removal deaths, while
heatmaps retain their accepted asymptotic objective values. No policy is reoptimized.
The time legend has three columns and two rows and extends above the allocation
bars. Direct withdrawal is a gray standard `:` dotted line at2 pt with flat
caps; vaccination-only is gray dashed.
Flat-ended equal dashes and a three-font-unit legend handle keep both sample
dashes complete. The scoped style receipt and unchanged derived CSV copies are
under matching analysis
`v6_r0_2_rebound_comparisons/legend_three_columns_20261108/v1` owners for the
preceding legend revision. The preceding single-row heatmap and current standard-dot
time revision uses analysis
`v6_r0_2_rebound_comparisons/single_row_standard_dots_20261108/v1` owners.
The current heatmap layout and byte-identical grid CSV copies use analysis
`v6_r0_2_rebound_comparisons/stacked_ylabel_spacing_20261108/v1` owners.
Both time-image dimensions, all heatmap widths and all numerical trajectories
retain their original comparison values.
No full-tail continuation is used by this prescribed-schedule run.

Render the additional six-panel infection and death figures from the existing
comparison grid CSVs with this command.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_comparisons --budget-slices-only
```

The plotter verifies the CSVs against the existing heatmap render receipt. It adds
`v6_<objective>_r0_2_rebound_comparison_budget_slices.png` under
`figures/plots/sequential_vaccination_transition_v6_r0_2/`. At 240 DPI, the
2845 × 953 pixel canvas matches the original comparison's width. The two
330 × 330 pixel controls stack at left, and the 650 × 650 pixel combined
outcome spans both rows in the middle. The 550 × 330 pixel panel for
$B=0,10,20$ sits centered above the two 330 × 330 pixel allocation heatmaps at
right.
Each slice uses the 101 saved initial-screening points. The open-circle legend
entry $U_{\mathrm{crit}}(B)$ marks the initial
screening intensity at which fixed budget $B$ meets the plotted piecewise-linear
vaccine-only withdrawal threshold $B=V_{\min}$. The $B=0$ circle marks the
right endpoint of the initial segment where
$V_{\min}=0$. The mode uses saved results and preserves the original comparison
figures. Its receipt is
`analysis_pipeline/logs/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/budget_slices_plot_receipt.json`.

### Sequential vaccination and contact-weighted closure

`config/experiments/sequential_closure_transition_r0_2.json` declares the two
101 by 101 grids and the paired time example. The preflight uses the
validated contact-weighted closure `first_opt_dynamics/v2` aggregate at $R_0=2$.
Stage B minimizes the reopened burden within each vaccine budget. Stage C holds
the accepted B allocation fixed and optimizes school, work and other closure
before reopening. Exact endpoints and lower-bound cases have analytical
checks. All numerical cells have a separate independent finite search audit.

```powershell
.\.conda-env\python.exe -B -m experiments.sequential_closure_transition.client --stage
$closureManifest = 'logs/sequential_closure_transition/r0_2_v1/deployment_request.json'
.\sync_to_server.ps1 -DryRun -AdditiveManifest $closureManifest
.\sync_to_server.ps1 -AdditiveManifest $closureManifest
.\.conda-env\python.exe -B -m experiments.sequential_closure_transition.client --submit
```

Check with `--receipt` and the exact released JSON emitted by the client. Add
`--watch` only for a bounded background follow-up. After remote acceptance the
client verifies and synchronizes `grid.csv.gz`, `grid_validation.json`,
`trajectories.csv.gz`, `trajectory_metadata.json`, and `validation.json` to
`outputs/sequential_closure_transition/r0_2_v1/`. Stage streams, receipts,
runtime, and accounting remain under the matching `logs/` owner. Search shards
stay on BSCC. If a transfer is interrupted after planning, use `--resume-sync`
with the exact `sync_plan.json` from that attempt. Review recorded stderr before
using `--stderr-explanation` to resume plotting.

The three trajectories use 60% weighted initial closure, a 10% vaccine cap,
vaccination on days 300–400 and, for the sequential path, closure on days
400–800. Every path has one introduction of 10 infections per 100,000 at day
400 and observation through day 1000. The time endpoint is a scheduled
observation. The heatmaps report asymptotic outcomes. The synchronization
client uses `--include-budget-slices` for ten previews under
`figures/tmp/sequential_closure_transition_r0_2/` and its existing receipt
under `analysis_pipeline/logs/sequential_closure_transition/r0_2_v1/`.
Render the eight regular curated figures and the two four-panel rebound
comparisons from the accepted aggregate:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_closure_transition --input-directory outputs/sequential_closure_transition/r0_2_v1
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_closure_transition --input-directory outputs/sequential_closure_transition/r0_2_v1 --rebound-four-panel-row
```

Both commands default to `figures/plots/sequential_closure_transition_r0_2/`
and record separate receipts under
`analysis_pipeline/logs/sequential_closure_transition/r0_2_v1/curated/`.
For verification, pass `--output-directory` with a fresh directory under
`figures/tmp/` and `--receipt-path` with a fresh sequential closure analysis
receipt path for each mode. The curated set contains ten PNGs, five
per objective, including the five-panel `_rebound_comparison.png` and the
four-panel version. The two `_rebound_comparison_budget_slices.png` layouts
remain part of the explicit preview mode. The analysis log directory
preserves `publication.json` for the
original ten default publications and `rebound_four_panel_row_receipt.json`
and `rebound_four_panel_row_publication.json` for the additional comparisons.
`rebound_comparison_selection_publication.json` records the curated
selection and the preserved temporary copies of the withdrawn budget slices.
Both five-panel `_rebound_comparison.png` figures use a 2845 × 828 canvas
with three 520 × 550 right-hand axes, wider horizontal gaps, and the original
sizes for the stacked left-hand pair. `rebound_comparison_layout_publication.json`
preserves the preceding cumulative-infections layout record.
`rebound_comparison_spacing_publication.json` records the shared layout and
references that preceding layout receipt.

## Vaccination and transitional-NPI time examples

The current day200/60-day schedule uses
`config/experiments/screening_transition_examples_v6_r0_3_day200_60d.json`:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.run_day200
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.run_withdraw550_day700
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_transition_cumulative_windows
```

For existing data, use the final plotting command with `--check-only`; the
baseline runner also supports `--check-only`. The day550 finite-window runner is
one-shot and refuses an existing owner. Formal baseline `vaccination_60d.{csv,npz}`, `transitional_npi.{csv,npz}`,
metadata and validation belong under
`outputs/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/`, with
the matching root execution-log owner and
`analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/plot_receipt.json`
for the preserved four-panel baseline. Current time-curve/allocation selection is
recorded under
`analysis_pipeline/logs/screening_transition_examples/day400_withdraw550_day700_cumulative/plot_receipt.json`.
The current images are
`screening_v6_cumulative_r0_3_vaccination_60day_cumulative_day400.png` and
`screening_v6_cumulative_r0_3_transitional_npi_withdraw550_cumulative_day700.png`
in the same curated folder. They show cumulative infections above separate
age-allocation bar panels, with linear time axes0–400 and0–700. Current NPI CSV/NPZ data, metadata and window validation
are under `outputs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700/`.
The NPI runner applies transitional screening on days200–550 and then continues
with NPI withdrawn through700. It does not run a terminal stopping rule. Derived
three-column figure CSVs are under
`analysis_pipeline/outputs/screening_transition_examples/day400_withdraw550_day700_cumulative/`.
Vaccine protection remains immediate at90% efficacy; an effect delay has not
been introduced. Display endpoints are not claimed as final states. The current
minimal style removes titles and in-plot annotations while using1.1-point curves
and a lower-right phase legend. Axis labels and phase guides remain.
The three time figures use6-point main labels,5-point main ticks,4.5-point
legends and4.8/4-point allocation labels/ticks. Full text bounds are checked
inside the1344-by-1152 canvas; the prior style is in each log owner's
`before_larger_fonts/`. Curve and allocation CSVs remain byte-identical.
Vaccine/NPI y limits are0–40/0–60, respectively,
with10/20-point ticks; the render receipt records actual limits and text counts.
The lower vaccine panel uses eight age groups with dose coverage per original age
population; the lower NPI panel uses the four screening bands. Their CSVs are
`vaccination_allocation.csv` and `transitional_npi_allocation.csv` beside the
curve CSVs. Bar heights equal the saved fractions times100, with no normalization
to sum100% or efficacy scaling. The shared allocation-panel renderer is
`analysis_pipeline/scripts/screening_allocation_panels.py`. All three current
time figures use1344-by-1152 pixels at720dpi, matching the folder's single-figure
canvas, with aligned time curves above the allocation panels.
The curated directory retains nine original strategy figures and three current
time curves. Only six superseded time-evolution versions are preserved under
`analysis_pipeline/logs/screening_transition_examples/day400_withdraw550_day700_cumulative/retired_figures/`;
its `manifest.json` resolves their historical paths and unchanged hashes.
`restoration_manifest.json` records the original nine strategy figures. Eight
remain byte-identical. The NPI-on allocation image has a presentation-only
1406-by-1200 export, reducing its right margin from114 to8 pixels while preserving
all retained pixels; its receipt is
`analysis_pipeline/logs/screening_transition_examples/npi_on_right_margin_20261107/receipt.json`.
Cleanup is limited to old time-evolution versions, not other figures.
The previous no-legend style is preserved separately under `before_thicker_legend/`.

The direct-withdrawal reference is a separate data-first path:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.run_direct_withdraw200_day700
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_direct_withdrawal
```

It uses the same `v6`, R0=3/initial25% trajectory until200, then withdraws all NPI
with no vaccination or transitional NPI and continues through700. Accepted
`direct_withdrawal.{csv,npz}`, metadata and fixed-window validation are under
`outputs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700/`;
completion provenance is under the matching root log owner. The runner refuses
an existing owner. For saved data, use the plotting command with `--check-only`.
The plotter requires completed zero-error data, verifies hashes and CSV/eight-age
agreement, and adds
`screening_v6_cumulative_r0_3_direct_withdraw200_cumulative_day500.png` without
changing the other images. The display and derived curve CSV stop at500 after
validation of the full source through700. Its lower panel shows the recorded initial
screening fractions in four age bands; `initial_npi_allocation.csv` is saved
beside the derived curve. Its figure data and plot receipt use
`analysis_pipeline/{outputs,logs}/screening_transition_examples/direct_withdraw200_day700_cumulative/`.
Day700 cumulative infections are71.12258316%; the requested finite window is
not represented as a separately certified asymptotic final state.
The preceding images, figure CSVs, receipts and plotters are retained under each
analysis log owner's `before_allocation_insets/` directory. The day500 display
requires no new epidemic run.
The prior embedded-bar layout is separately retained under each log owner's
`before_separate_allocation_panels/` directory.

All allocations come directly from the original `v6`, R0=3/initial25% source
coordinate, including the19.41469743% vaccine plan. Initial screening continues
through day200. The vaccine case retains it through the60-day rollout and
withdraws on day260. The selected no-vaccine case switches to saved transitional
screening on day200 and withdraws on day550; the day700 terminal baseline is
preserved for comparison. Both preserve full
infection-age histories, replace the effective-duration distribution on policy
switches, and neither reseed nor clear infectious mass. The near-critical tail
has a finite110,000-day ceiling with the same1e-7 future-incidence bound; plots
label their compressed later-time axis when needed. Data/time and source-policy
differences from the earlier example remain explicit.

The accepted scheduled data contain206,523 vaccination-path samples and1,603
transitional-path samples. Transitional NPI is withdrawn on day700 and its
post-withdrawal check ends on day800. The near-critical vaccination tail ends
numerically on day103,260, with future infection mass bounded below1e-7 by age;
this long idealized tail is displayed on the labelled logarithmic time segment.
Final cumulative infections are33.08745750% and54.25282481%. Metadata records
214.751232 seconds for successful simulation/serialization and207.421875 local
CPU-seconds; validation and rendering have separate scope, and failed-attempt
costs are not silently included or assigned zero.

For the separate finite day500-withdrawal comparison on a fresh owner:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.check_withdraw500
```

An existing owner is preserved and causes this one-shot command to refuse a
repeat. Read `comparison.json` and `transitional_npi.{csv,npz}` under
`outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/`;
the matching root log owner stores the completion hash. Day500 withdrawal gives
54.40816126% final cumulative infections versus54.25282481% with day700
withdrawal, an additional0.15533645 percentage points. The user selects the day500
trajectory for the preserved two-panel NPI time figure. This comparison retains
the exact source allocation, continuous histories and unchanged terminal bounds;
the original day700 baseline remains preserved.

The preserved earlier30-day configuration is
`config/experiments/screening_transition_examples_v6_r0_3.json`. It fixes R0=3,
initial population-weighted screening 25%, a 30-day vaccination rollout, and the
existing cumulative-infections source policy. A fresh run uses:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.run
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_transition_examples
```

Both commands preserve existing run/figure owners and refuse overwrite. For
the already delivered run, check saved data without repeating simulations:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_transition_examples.run --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_transition_examples --check-only
```

The output owner `outputs/screening_transition_examples/v6_r0_3_initial25/`
contains `vaccination_30d.{csv,npz}`, `transitional_npi.{csv,npz}`, `metadata.json`
and `validation.json`; execution completion is under the matching root `logs/`
owner. CSV samples include phases, time, incidence, infectious mass, cumulative
infections, susceptible/removed/protected mass, dose coverage, screening, both
reference/discrete Rt and natural-removal death/YLL totals. NPZ retains all eight
age groups and the smaller-seed check. The plot receipt is
`analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25/plot_receipt.json`.

The shared first phase ends numerically at day 400; vaccination runs through
day 430 before withdrawal, while transitional NPI runs from day 400 to 1100 before
withdrawal. Post-withdrawal stopping days 1080 and 3300 are tolerance/seed-dependent
terminal checks, not calendar forecasts. Later phases use the declared 1e-10
susceptible-derived seed, checked against 1e-12; residual infectious tails are
transferred to natural removals. See the architecture contract for terminal
bounds and the immediate 90%-efficacy, quiescent-rollout assumption. Saved source
warnings remain in validation; the original source grid and numerical values in
the nine strategy plots remain unchanged. No remote submission is needed for these two examples.
