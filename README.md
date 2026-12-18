# Containment of Second-Wave Dynamics

[中文说明](README.zh-CN.md)

This repository is a reproducible research project for studying how
setting-specific closure and age-group screening alter epidemic dynamics,
including cumulative burden after complete reopening and optional later
closure buffers. The active implementation combines age-structured contact
data, non-Markovian SIR dynamics, multistage final-state prediction, and
constrained closure and screening optimization, with a separate one-group SIR
benchmark that isolates the control-withdrawal rebound mechanism.

## Current status

The project currently provides:

- reproducible acquisition, preprocessing, and validation for age contacts,
  age populations, infection fatality rates (IFR), and 2019 life expectancy/YLL
  weights;
- reusable epidemic, final-state, closure, screening, pre-vaccination, and
  optimization code under `src/`;
- two parallel public models: `AgeRegionClosureModel` for setting closure and
  `AgeRegionScreeningModel` for age-group screening. Each explicitly composes
  contacts, its own control mixin, pre-vaccination, and epidemic dynamics;
- pytest coverage for reusable software and focused scientific contracts;
- independent closure and screening explorations under
  `exploration_pipeline/prototypes/`;
- seven United States grid experiment families under `experiments/`: the
  303-cell free-second/matched-first study in `second_wave_dynamics/` and the
  parallel 303-cell free-screening study in `free_screening_dynamics/`, the
  30,603-coordinate fixed-first continuation and exact-total second-final
  closure studies in `first_opt_dynamics/` and `second_opt_dynamics/`, plus
  their fixed-total screening counterparts in
  `first_opt_screening_dynamics/` and `second_opt_screening_dynamics/`, and a
  separate 303-cell-per-version vaccination/transitional-screening continuation
  of the free study's matched-total NPI-on policies in
  `free_npi_on_screening_continuations/`;
- one independent single-group mechanism experiment in
  `single_group_rebound_dynamics/`, spanning 101 R0 values and 101 direct R0
  reductions, with the grid and selected withdrawal example run as separate
  artifacts;
- one optimizer-free United States eight-age rebound experiment in
  `age_contact_scale_rebound/`: a 101 by 101 grid uniformly scales the entire
  contact matrix, a separate `R0=2` example compares finite-day NPI lifting
  with no NPI, and a BSCC time-evolution grid independently checks both terminal
  states under `dynamics_v1/`;
- one focused United States age-screening case study at `R0=3` and 25%
  population-weighted screening total, comparing predicted and simulated
  first/second finals, fixed-total first-opt and best-found second-opt, and alternative
  policies through saved trajectories;
- one local `screening_boundary_grid/` experiment using the `v6` parameters at
  `R0=3`, saving NPI-on and NPI-off final states on 24 screening boundary
  planes of 101 by 101 points each, without optimization;
- a local [two-age-group v6 screening coupling experiment](docs/ReproducibleWorkflow.md#two-age-group-screening-coupling) at
  `R0=3` or `R0=4`. For both 0–39 versus 40+ and 0–29 versus 30+, it
  evaluates a complete two-rate screening grid at five or six selectable
  levels of between-group contact and previews cumulative infections and deaths.
  The optional `--tight-vertical` flag reduces the preview's top and bottom margins.
  Use `--combined` to align both outcomes by coupling in one figure. The
  [curated five-coupling comparison](figures/plots/two_group_screening_coupling_age30_r0_4/cumulative_infections_and_deaths.png)
  uses the 30-year split at `R0=4` with couplings `1 0.5 0.2 0.1 0`.
  The combined plotting command for that case defaults to the curated directory.
- one local `screening_penalty_case_study/` experiment using `v6` and `R0=3`,
  comparing screening total, fairness, older-age preference, and the matching
  first-final objective under five
  NPI-off loss caps with unpenalized baselines, including natural-removal
  death/YLL trajectories;
- one terminal-only `screening_penalty_r0_sweep/` experiment using `v6`, which
  repeats the same three health objectives, four penalties, and five loss caps
  at 101 values `R0=1.0, 1.1, ..., 11.0`, with a guarded BSCC SLURM DAG and no
  trajectory calculation;
- read-only formal-analysis entry points for the fixed-total continuation
  heatmaps, free closure/free screening terminal outcomes, the focused v6
  cumulative-infections penalty comparison, the terminal penalty R0-sweep
  diagnostics, and the single-group and eight-age contact-scale rebound
  figures; and
- a provenance-checked primary-literature library under `references/`, with
  one detailed project-facing summary per paper.

The eight age-structured United States optimization families use declared JSON configurations.
The deliberately self-contained single-group benchmark fixes its small contract
in `model.py`; the separate eight-age contact-scale benchmark uses validated
United States contacts without optimization. The two screening case studies
and the `v6` boundary grid are separate focused entry points. The boundary grid, penalty case, and terminal R0
sweep reuse the existing `v6` scientific configuration. All
formal experiments write results and provenance to
repository-root `outputs/` and `logs/`.
The four fixed-total studies, the free NPI-on continuation, the terminal penalty R0 sweep, and the eight-age time-evolution grid have explicit
BSCC SLURM dependency chains, while `second_wave_dynamics/v1` and the three calibrated
`free_screening_dynamics/{v5,v6,v7}` profiles remain separate local entry
points. Each fixed/free screening grid family has `v5`, `v6`, and `v7`
profiles for 90%, 80%, and 70% unit-rate effective-infectiousness reductions;
the terminal penalty sweep fixes `v6`. Formal analysis is a
one-way stage reading saved results; the large-grid figures require their
validation receipts, while the focused case plotter validates its input tables.
None of the formal experiments has an
experiment-specific Snakemake rule; the root `Snakefile` remains data-only.
Retired material may be kept in the local
Git-ignored `archive/`, but active code, documentation, and fresh clones do not
depend on it. Historical progress reports and their retained figures or
analysis products are frozen records. There is no independent smoke-test
workflow tier.

## Scientific scope

The two public non-Markovian models share the same regional four-setting
contact, population, transmission-scale `k`, survival, and pre-vaccination
contracts. `AgeRegionClosureModel` combines the home, school, work, and other
age-contact matrices as

\[
M(c)=\sum_s(1-c_s)M^{(s)}.
\]

Each concrete model composes four narrow mixins. The closure model uses
age-region contacts, closure control, pre-vaccination, and epidemic dynamics;
`AgeRegionScreeningModel` replaces only the closure mixin with screening.
Their control interfaces are intentionally mutually exclusive: a closure model
does not expose screening setters, and a screening model does not expose
closure setters. Pre-vaccination uses a
susceptible-targeted coverage equivalent: for each age group,
`S_after = S_before - efficacy * coverage_equivalent`, with
`0 <= coverage_equivalent <= min(1, S_before / efficacy)`. It records protected
mass separately and exposes the remaining epidemic population to final-state
prediction; the state-changing operation is deliberately one-time. Each
concrete class owns initialization order and its cross-capability
coordination; there is no generic configuration bus or string-keyed model
accessor.

Screening is the control capability of `AgeRegionScreeningModel`. Its epidemic
state, contacts, and pre-vaccination allocation use exactly eight model age
groups in the ordered labels `0-9`, `10-19`, ..., `60-69`, `70+`, while
screening is a four-variable policy for `0-19`, `20-39`, `40-59`, and `60+`.
The fixed policy-to-model mapping is
`[0, 0, 1, 1, 2, 2, 3, 3]`; each screening intensity must lie in `[0, 1]`, while
pre-vaccination remains an eight-value age allocation. If `q_i(tau)` is the
expanded unit-screening probability that an infected person in model age group
`i` remains undetected or not effectively isolated through infection age
`tau`, policy rate `nu_b` contributes the survival factor
`q_i(tau) ** nu_{b(i)}`. The required `srv_screening_unit` may be one shared curve
or four policy-band curves, which the model expands to the eight age groups.
This factor multiplies the baseline removal survival and infectiousness kernel,
so screening changes effective infectiousness without changing contacts or the
transmission matrix. `screening_rates` is optional and defaults to four zeros.
`screening_total` is the population-weighted mean of the four rates after their
expansion to eight groups, not the unweighted mean of four policy variables.
Live screening can be set or cleared only before the first simulation step. A
phase beginning after a terminal state instead uses the stateless
`effective_infectiousness_for_screening` result with zero infection-age memory.

The open baseline is not a third model: zero closure is the closure model's
open state, while zero screening is the screening model's open state. Given the
same shared inputs, both represent the same uncontrolled dynamics.
`src.prevaccination` additionally exposes six direct calculation and
problem-construction functions for reusable pre-vaccination studies.
Age-targeted distancing and retired generic models are not part of the public
import surface. The three focused screening experiments reuse the general
numerical solvers and a four-control fixed-total start generator without
reviving the retired generic strategy framework.

The closure studies keep home open and optimize school, work, and other closure,
each in `[0, 1]`. Closure total is the normalized population-weighted non-home
contact reduction, not an unweighted sum of the three controls. Fixed-total
cells enforce that resource exactly; free searches use the complete physical
box. The first closure phase preserves valid live infection-age
history, while every phase beginning after a terminal state uses zero memory.

The independent `second_wave_dynamics/v1` study selects United States M49 code
840 and reciprocal Prem
contacts under WPP 2019 reference-year-2015 populations, Levin IFR, and WHO
2019 life expectancy/YLL weights. For each of 101 values
`R0 = 1.0, 1.1, ..., 11.0` and each of cumulative infections, deaths, and YLL,
it first minimizes the reopened-second absolute cumulative burden over free
closure. It then minimizes the first terminal burden at exactly the weighted
closure total selected by second-opt and cross-evaluates both policies at both
terminal states. If that matched-total first-opt policy improves the second
objective beyond its objective-specific tolerance, the selected closure total
is kept fixed and second-opt is refined by multistart SLSQP on that same
resource plane before final QC.

The parallel local free-screening family uses the same United States inputs,
R0 grid, and objectives. Its active `v5`, `v6`, and `v7` profiles each contain
303 cells and apply a
four-rate screening policy during the first phase, withdraws screening before
the second phase, and minimizes the absolute cumulative second-final burden.
The declared unit-rate undetected survival is
`q(tau) = exp[-(tau / scale)^3]` for `tau` measured in days. With shape 3,
scales `2.6153859309891234`, `3.477820939284191`, and `4.198179362913628`
days reduce the model's discrete effective infectiousness by 90%, 80%, and 70%
in `v5`, `v6`, and `v7`, respectively.
It then minimizes first-final at the same population-weighted screening total
and records both policies at both terminal states. The summary stores
normalized and United States absolute totals for all three outcomes; the long
table stores their eight-age distributions. Superseded free-screening
configurations, results, logs, and formal figures are archived and are not
active inputs or reproducible selectors. No active version resumes an archived
cell tree.

The BSCC v6 susceptible-ensemble study reuses 1,000 fixed-seed, initially
supercritical age profiles at integer $R_0=2,\ldots,11$. It runs free second-opt
for cumulative infections and deaths, counting the initial removed population
in infections and weighting it by age-specific IFR in deaths. Its validated
20,000 policies supply the temporary final-burden violin preview.
See [V6 susceptible ensemble](docs/ReproducibleWorkflow.md#v6-susceptible-ensemble).
Its separate threshold review checks the 127 largest archived restart
differences and compares the original and reviewed final-burden distributions.
The extension applies the same review to 28 additional cases at lower
restart-gap thresholds and merges the accepted updates.
The supplementary violin figure shows the final reviewed distributions under
`figures/plots/screening_v6_susceptible_ensemble/`.

The separate [v6 lower-bound ensemble](docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-ensemble)
uses the age-specific post-withdrawal susceptibility of the plotted v6
second-opt policy as the lower bound for each objective and integer $R_0$.
It draws 1,000 initially supercritical profiles per case and delivers a
two-panel final-burden preview under `figures/tmp/`.
The [lower-bound review](docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-review)
targets 317 archived restart gaps and uses strict replays to verify reductions
in the final burden. Its accepted final distributions incorporate all
317 improvements and appear in a separate supplementary figure in
`figures/plots/screening_v6_susceptible_ensemble/`.

The independent `second_opt_dynamics/v1` study crosses the same 101 R0 values
and three objectives with all 101 exact weighted closure totals
`0.00, 0.01, ..., 1.00`, for 30,603 coordinates. At each coordinate it minimizes
the cumulative second-final burden after complete reopening, subject to the
exact total, using up to 32 deterministic feasible SLSQP starts. It records the
school/work/other second-opt allocation, first-final and cumulative
second-final totals for every objective, and both eight-age distributions. The
second-final is absolute cumulative burden through both phases, not the
increment during reopening. Restart disagreement is retained explicitly with
the validated best-found feasible result and is not called a certified global
optimum; the same warning treatment applies if every local run reports
non-convergence while retaining a strictly feasible start.

The separate `first_opt_dynamics/v2` study crosses the same 101 R0 values and
three objectives with 101 weighted closure totals
`0.00, 0.01, ..., 1.00`, for 30,603 coordinates. At each coordinate it first
minimizes first-final burden at the exact total and records both first-final and
the open, uncontrolled second-final state. Starting from that saved fixed-stage
terminal state, it independently searches for (1) the minimum
population-weighted susceptible-targeted coverage equivalent with efficacy
`0.9` that reaches `Rt <= 0.999999`, recording its age allocation and open
second-final state, and (2) a temporary buffer closure with the lowest
best-found absolute cumulative third-final burden after withdrawal. Among
buffer candidates within one natural absolute objective unit of that best-found
value, a secondary search selects the smallest weighted buffer total. Final
selection agreement requires agreement in both searches; unresolved primary or
secondary agreement is retained as a warning with the best-found policy, not
reported as a certified global optimum. All later terminal values include
earlier infections.

Fixed first-opt uses up to 32 deterministic feasible starts: the uniform point,
all plane-cube vertices, adjacent polygon-edge midpoints, and distinct nearby
starts for those bases. Its restart-agreement gate remains a hard error. The
buffer minimum-total secondary search has a separate 16-start cap, while
vaccination retains its independent 12-start setting.

The active fixed-total screening families apply the same four bounded policy
rates and the three calibrated Weibull profiles on the full 101-R0 by
101-screening-total by three-objective grid. Each version contains 30,603
coordinates. `second_opt_screening_dynamics/{v5,v6,v7}` minimizes cumulative
second-final burden at each exact population-weighted screening total.
`first_opt_screening_dynamics/{v5,v6,v7}` minimizes first-final at each exact total,
then derives minimum vaccination and temporary buffer-screening continuations,
including the cumulative third terminal after buffer withdrawal. Their
four-node and six-node BSCC DAGs mirror the corresponding closure studies and
return only aggregate-validated result subtrees to the matching local paths.
If 90% vaccine efficacy cannot attain the declared `Rt <= 0.999999` target even
at every age group's susceptible-targeted coverage bound, the continuation
retains that bound and its second-final as a strictly replayed infeasibility
certificate. Such a cell is an explicit QC warning, not a minimum-vaccination
estimate or a missing result.
All previous fixed-total screening versions are archived. Active `v5`–`v7`
contracts use independent result trees and never reuse archived shards.

The separate `free_npi_on_screening_continuations/{v5,v6,v7}` study starts from
the validated matched-total NPI-on first-opt policy and its first-final state
at each objective/R0 cell of `free_screening_dynamics`. It computes the minimum
feasible vaccination coverage and age allocation needed to suppress rebound,
and an alternative transitional screening allocation and total with its
post-lifting third final. Existing fixed-total continuation results may be
reused only when the screening total, four rates, and eight-age first-final
state match exactly within declared tolerances; other cells are recomputed.
All new results, receipts, and figures have separate paths, leaving the source
free/fixed-total outputs and the existing v6 NPI-off figures untouched.

The contacts, demography, and WHO life table are United States-specific. The
Levin et al. age-IFR metaregression is the declared cross-population risk curve,
not a United States-specific IFR fit; deaths and YLL are nevertheless aggregated
with the selected United States age distribution and life expectancy.

Both the infection-time and removal-time clocks use a Weibull survival curve
with shape `2.826` and scale `5.665` days on a 0.01-day grid through day 30.
Under the model's append-zero convention, the two identical curves generate
the same discrete Weibull generation-time distribution. The generation-time
fit is from [Ferretti et al., *Science* 368, eabb6936
(2020)](https://doi.org/10.1126/science.abb6936); assigning it to both internal
clocks is the configured model construction.

The stateless final-state layer supports terminal-separated closure and
reopening phases. Its public API is limited to explicit state/phase objects,
single- and multi-phase prediction, model conversion, terminal transitions,
and diagnostics. The normal scientific path is NumPy; a lazy Torch-compatible
differentiable branch remains for compatibility.

## Active data products

| Product | Sources | Active output |
|---|---|---|
| Age contacts and populations | Prem et al. (2017) setting matrices and WPP 2019 population-by-age data for reference year 2015 | `data_assets/processed/age_region_mixing_inputs/` |
| Infection fatality rate | Levin et al. (2020) full-text XML and published age metaregression | `data_assets/processed/infection_fatality_rate/` |
| Life expectancy and YLL | WHO 2019 life tables, Taiwan MOI, Hong Kong C&SD, WPP populations, and processed IFR | `data_assets/processed/life_expectancy/` |

The active age-region catalogue contains 150 aligned regions. Its only active
contract is v3/schema 3.0: eight age groups, four contact settings, and both
published-derived and population-reciprocal contact variants. The loader no
longer accepts the legacy schema-v2 catalogue, and the data workflow no longer
creates a separate smoke product. Raw and processed data are generated assets,
are ignored by Git, and must not be edited manually.

Live acquisition is deliberately outside the default Snakemake DAG. Acquisition
publishes pinned source snapshots with hashes and provenance; preprocessing
consumes those snapshots without silently replacing them.

## Literature foundation

[`references/README.md`](references/README.md) indexes 14 primary papers on
layered influenza mitigation, 1918 intervention timing and renewed waves,
age/setting contact structure, intervention targeting, seasonality, and policy
optimization. This evidence library is broader than the active closure and
screening explorations and reusable pre-vaccination capability. Each paper has its own
`YEAR - Author(s) - Title` directory containing a same-named main PDF,
publisher-named supplements when officially available, `source_metadata.json`,
and a detailed Chinese `summary.md`.

The active research direction uses that evidence to interpret setting-specific
closure, contact re-routing, intervention release, second-wave burden, and
objective/model-uncertainty sensitivity. The collection is curated for this
project rather than presented as a systematic review.

## Repository structure

The tree below shows the Git-visible project skeleton. Directories ignored in
their entirety by `.gitignore`—including local environments and caches,
`archive/`, `data_assets/`, `manuscript/`, and generated `figures/tmp/`—are
intentionally omitted.
Runtime output directories remain visible because their `.gitkeep` files define
the ownership contract. Curated figures under `figures/plots/` are included in
Git. Figure production files at the top of `figures/`, new progress reports,
and downloaded literature stay local. The literature index, summaries, and
provenance records are included in Git. Four sets of figure data for the
screening transition and sequential vaccination studies are also tracked under
`analysis_pipeline/outputs/`. Other generated data remain ignored and can be
packaged separately for release.

The complete directory inventory and responsibility of
every folder are maintained in
[`docs/RepositoryStructure.md`](docs/RepositoryStructure.md).

```text
Containment-of-Second-Wave-Dynamics/
├── analysis_pipeline/
│   ├── scripts/               formal result analysis and deterministic plotting
│   ├── script_tmp/            temporary screening diagnostic plotters
│   ├── outputs/               derived plot-ready data when needed
│   └── logs/                  analysis logs and plotting caches
├── config/                    project, experiment, and preprocessing configuration
│   ├── experiments/           formal experiment JSON configuration
│   └── preprocessing/         age contacts/population, IFR, and life/YLL YAML
├── data_pipeline/
│   ├── acquisition/           explicit external-source download commands
│   ├── preprocessing/         deterministic scientific data builders
│   ├── validation/            independent data-product validators
│   └── logs/                  acquisition/preprocessing/validation logs
├── docs/                      architecture, workflow, history, and doc policy
├── environment_setup/         pinned local and server analysis environments
├── experiments/
│   ├── age_contact_scale_rebound/ eight-age uniform-contact-scale rebound benchmark
│   ├── closure_equal_settings/  Equal-setting closure Slurm graph and retrieval client
│   ├── closure_penalty/     Contact-weighted closure penalty sweep and complete setting grids
│   ├── sequential_closure_transition/   Sequential vaccination and contact-weighted closure
│   ├── first_opt_dynamics/    30,603-coordinate staged runner and SLURM launchers
│   ├── first_opt_screening_dynamics/ fixed-total screening continuation runner and SLURM launchers
│   ├── free_npi_on_screening_continuations/ free NPI-on vaccination/transitional continuation
│   ├── free_screening_dynamics/ independent 303-cell local screening runner
│   ├── free_screening_susceptible_ensemble/ v6 susceptible ensembles, reviews, and Slurm launchers
│   ├── two_group_screening_coupling/ two-age contact-coupling grid and model
│   ├── screening_profiles.py shared screening profile definitions
│   ├── second_opt_dynamics/   30,603-coordinate second-final runner and SLURM launchers
│   ├── second_opt_screening_dynamics/ fixed-total second-final screening runner and SLURM launchers
│   ├── second_wave_dynamics/  independent 303-cell local runner and validator
│   ├── screening_boundary_grid/ v6 R0=3 final-state data on 24 boundary planes
│   ├── screening_case_study/  R0=3 fixed-total screening prediction and trajectories
│   ├── screening_penalty_case_study/ v6 R0=3 loss-constrained policy comparisons
│   ├── screening_penalty_r0_sweep/ v6 terminal-only penalty comparison over 101 R0 values
│   └── single_group_rebound_dynamics/ 10,201-point SIR withdrawal benchmark
├── exploration_pipeline/
│   ├── prototypes/            exploratory and diagnostic study programs
│   ├── logs/                  exploratory execution logs
│   └── outputs/               exploratory results
├── figures/                   curated images and frozen report figures
│   └── plots/                 clean presentation figures by study
│       ├── framework_illustration/ case-study and compact v6 screening figures
│       ├── npi_off_closure_c/  free-closure cumulative-infection figures
│       ├── npi_off_closure_d/  free-closure deaths figures
│       ├── npi_off_screening_v5_c/ compact v5 cumulative-infection pair
│       ├── npi_off_screening_v5_d/ compact v5 deaths pair
│       ├── npi_off_screening_v6_c/ v6 free-screening figures and fixed-intensity trade-off
│       ├── npi_off_screening_v6_d/ v6 deaths comparisons and trade-offs
│       ├── npi_off_screening_v7_c/ compact v7 cumulative-infection pair
│       ├── npi_off_screening_v7_d/ compact v7 deaths pair
│       ├── penalty_v6_c/      v6 cumulative-infections penalty figures, including R0=3 and R0=9 slices and tolerance overviews
│       ├── penalty_v6_d/      corresponding v6 deaths penalty figures
│       ├── resurgence_illustration/ single-group and eight-age rebound figures
│       ├── vaccination_and_transitional_npi_closure_c/ fixed-total closure cumulative-infection heatmaps
│       ├── vaccination_and_transitional_npi_closure_d/ fixed-total closure deaths heatmaps
│       ├── vaccination_and_transitional_npi_screening_v5_c/ v5 cumulative-infections heatmaps
│       ├── vaccination_and_transitional_npi_screening_v6_c/ v6 cumulative-infections figures
│       ├── vaccination_and_transitional_npi_screening_v6_d/ v6 deaths heatmaps
│       ├── vaccination_and_transitional_npi_screening_v6_y/ v6 YLL heatmaps
│       └── vaccination_and_transitional_npi_screening_v7_c/ v7 cumulative-infections heatmaps
├── logs/                      formal command and scheduler logs
├── outputs/                   formal results and provenance
├── references/                literature index, provenance, and summaries
├── reports/                   progress report location
├── src/                       reusable scientific implementation
│   ├── age_region_closure/    closure mapping and phase-sequence prediction
│   ├── data_loaders/          validated scientific data loaders
│   ├── epidemiology/          stateless epidemiological calculations
│   ├── final_state/           multistage terminal-state prediction
│   ├── models/                parallel closure and screening age-region models
│   ├── optimizers/            repeated search plus closure/screening feasible starts
│   ├── prevaccination/         state transforms and allocation problems
│   └── support/               lazy tensor compatibility helpers
├── tests/                     pytest checks, logs, cache, and temporary files
├── workflow/                  Snakemake rules and execution profiles
├── .gitignore                 ignored local/generated artifact contract
├── AGENTS.md                  mandatory Codex operating rules
├── README.md                  English project entry point
├── README.zh-CN.md            Chinese project entry point
├── Snakefile                  active data-only workflow entry point
├── sync_to_server.ps1         guarded one-way BSCC code deployment
└── pytest.ini                 test and test-artifact configuration
```

`archive/` is a local, Git-ignored recovery area, not an import source or active
workflow layer.

Plotters create `figures/tmp/` on demand. Archived preview recipes describe
their original output paths and require restoring the matching source to its
original location before replay. Formal plotting and automated validation
continue to use their active entry points.

The local `archive/2026-12-18-unplotted-experiments/` contains standalone
studies outside the dependency chains for `figures/plots/`, with their
original paths and checksums. When a curated plot uses part of a study, the
complete study, its upstream producers, and their result trees remain active.

The formal studies own matching log and output trees for
`second_wave_dynamics/v1`, `free_screening_dynamics/{v5,v6,v7}`,
`free_npi_on_screening_continuations/{v5,v6,v7}`,
`first_opt_dynamics/v2`, `second_opt_dynamics/v1`,
`first_opt_screening_dynamics/{v5,v6,v7}`, and
`second_opt_screening_dynamics/{v5,v6,v7}`, `screening_boundary_grid/v6_r0_3`,
`screening_penalty_case_study/v6_r0_3`, and
`screening_penalty_r0_sweep/v6`.
Superseded screening trees are in
the local Git-ignored archive, not beside active versions. The
repository root must not contain a
generic `scripts/` or `smoke_tests/` directory. Exploratory artifacts remain in
their pipeline-owned directories.

## Environment

The analysis environment is pinned by:

- `environment_setup/environment.yml` for the local workspace;
- `environment_setup/environment.server.yml` for the compatible server
  environment.

Both currently specify Python 3.13.14 and the same analysis dependency set,
including PyTorch 2.6.0 CPU wheels. The CPU build is intentional for the
currently shared compatibility environment. Snakemake is isolated from the
analysis environment; the currently installed workflow environment uses
Snakemake 9.22.0.

To recreate the local analysis environment from the repository root:

```powershell
conda env create --prefix ./.conda-env --file environment_setup/environment.yml
```

To recreate the server-compatible analysis environment, use the same
repository-local prefix with `environment.server.yml`. To recreate the separate
workflow environment:

```powershell
conda create --prefix ./.snakemake-env -c conda-forge -c bioconda snakemake=9.22.0
```

Project-local Conda prefixes are path-dependent. After moving or cloning the
repository, recreate the environments instead of assuming copied prefix
directories remain valid.

## Server code synchronization

The local working tree is the source of truth for code deployed to the
authorized BSCC project root. Preview or apply the guarded one-way deployment
with:

```powershell
.\sync_to_server.ps1 -DryRun
.\sync_to_server.ps1
```

The command uses the existing WSL `papp_cloud` login, refuses to modify code
while this account has active SLURM jobs, validates every remote destination,
and applies deletion only inside explicit code, input, test, documentation,
and curated-asset subtrees. Server Conda/Snakemake environments, caches,
temporary files, logs, and generated outputs are never mirrored from Windows.
The same command is the required immediate deployment check before every
project `sbatch` submission. Periodic code synchronization is currently paused;
the one-time submission gate remains mandatory.

## Reproducing the data workflow

Run acquisition explicitly when raw data are absent:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
.\.conda-env\python.exe data_pipeline\acquisition\download_references.py
```

Validate the literature library, including file names, PDF headers, byte counts,
and SHA-256 records:

```powershell
.\.conda-env\python.exe data_pipeline\validation\validate_references.py
```

Preview the configured DAG:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

Build and validate every configured data product:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local
```

Build only the three preprocessing chains:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

The default DAG covers the age-region catalogue, IFR curves, and life
expectancy/YLL weights. Data-rule logs are written under `data_pipeline/logs/`.

## Tests

```powershell
.\.conda-env\python.exe -m pytest -q
```

Pytest writes its log, temporary files, and cache below `tests/`. Fast software
checks belong in pytest. A small scientific run should use a clearly named
prototype parameter set or explicit formal objective/R0 selectors rather than
a separate smoke-test framework.

## Formal experiment and exploration

`exploration_pipeline/prototypes/` contains the active exploratory and diagnostic studies.
Their results and execution logs must stay under `exploration_pipeline/outputs/` and
`exploration_pipeline/logs/`. Reusable logic should be promoted into `src/`.
Formal orchestration remains separate from exploration and reusable logic
stays under `src/`.

The retained active prototypes are listed in
[`exploration_pipeline/README.md`](exploration_pipeline/README.md). They cover
China closure slices, direct United States closure optimization, fixed-budget
infection and death comparisons, a fixed-total landscape, and a calibrated
free-screening effectiveness sweep. Each program is run explicitly and owns
its outputs and logs; none is a formal experiment.

The screening sweep uses 20 equally spaced R0 values including `1` and `11`
for each of five unit-rate effective-infectiousness reductions (`90%`, `80%`,
`70%`, `60%`, and `50%`). With Weibull shape `3`, their calibrated scales are
approximately `2.615386`, `3.477821`, `4.198179`, `4.894063`, and `5.628904`
days. Run its 100 effectiveness/R0 tasks with:

```powershell
.\.conda-env\python.exe -B exploration_pipeline\prototypes\20260909_us_free_screening_effectiveness_sweep.py --workers 8
```

Each task builds one context and evaluates cumulative infections, deaths, and
YLL. The resulting 300-row summary compares free second-opt with first-opt at
the same population-weighted screening total, including both policies' first-
and second-final states. Checkpoints, `summary.csv`, calibration, validation,
metadata, and five three-panel preview PNGs stay under
`exploration_pipeline/outputs/free_screening_effectiveness_sweep/`; execution
logs stay under the corresponding `exploration_pipeline/logs/` subtree. Once
all 100 compatible checkpoints exist, add `--plot-only` to revalidate and
redraw without optimization. This exploratory, screening-only run does not
change formal outputs or root-level `figures/`.

Run the lightweight single-group grid and withdrawal example separately, then
validate both artifacts:

```powershell
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_grid
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_withdrawal_example
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation
```

It evaluates the full 101 by 101 grid `R0 = 1.0, 1.1, ..., 11.0` and direct
R0-reduction strengths `0.00, 0.01, ..., 1.00`. It writes first-final,
cumulative reopened second-final, second-wave increment, and per-100,000
versions to `outputs/single_group_rebound_dynamics/final_state_grid.csv`,
with its own schema 3.0 metadata and validation receipt. The independent `R0=2`, 40%
reduction example is sampled every 0.5 days and written to
`withdrawal_example.csv` in the same output directory, again with separate
metadata and validation. Its schema 4.0 CSV uses `time_days` and
`phase_time_days` and is a long table containing
`scenario=controlled_then_reopened` and `scenario=no_control`; both use the
same `R0=2` and initial infected fraction `0.002`. This remains an exponential,
single-group SIR model: its mean infectious period is
`5.665 * Gamma(1 + 1/2.826) = 5.046195405173067` days, matching only the mean
of the age-structured model's Weibull removal distribution. Its removal rate is
`gamma=1/mean` per day and its uncontrolled transmission rate is `beta=R0/mean`
per day. Control is withdrawn exactly on day 300 from the actual epidemic
state, then the trajectory continues until infectious prevalence reaches
`1e-10`; the matching no-control trajectory uses the same terminal threshold.
The day-300 cumulative total is a first-stage endpoint, while the
continued-control asymptotic final is retained only as a reference. Metadata
records event times in days, the infectious-period mean, removal rate, and
calibration provenance. To validate only a rerun example, use
`.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation --artifact example`.
Logs are independent: `logs/single_group_rebound_dynamics/grid.log` and
`logs/single_group_rebound_dynamics/withdrawal_example.log`. Re-running either
artifact replaces its current result rather than creating a version subtree.

Run the separate eight-age contact-scale rebound experiment locally with:

```powershell
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage grid
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.validation
```

It uses validated reciprocal United States age-contact matrices and a single
scale for every contact entry, `C_on = s C_base` with `s=0.00, 0.01, ..., 1.00`;
lifting restores `C_off = C_base`. The grid crosses those 101 scales with
`R0=1.0, 1.1, ..., 11.0` and saves age-specific and population-weighted
cumulative NPI-on and NPI-off final sizes in
`outputs/age_contact_scale_rebound/final_state_grid.csv`. Its NPI-off terminal
branch is conditional on an infinitesimal reintroduction after the NPI-on
terminal state; it is not a spontaneous rebound from zero infection. The
separate `R0=2, s=0.6` example lifts NPI exactly on day 210 while
infection remains present and compares the resulting time course with a
matched no-NPI trajectory, in days. It retains its age structure and Weibull
removal distribution. Separate metadata and validation receipts reside
beside each CSV; run logs belong to `logs/age_contact_scale_rebound/`. This
local experiment neither optimizes age allocations nor changes the earlier
single-group results. The trajectory preserves its actual infection-age
history without reseeding at withdrawal, so its realized endpoint need not equal the grid's
terminal-to-terminal conditional prediction exactly.

To replace only the example results and its 800-by-600-pixel figure at 300 DPI:

```powershell
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.validation --stage example
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_rebound --figure example --dpi 300
```

The separate `dynamics_v1` grid computes the same 10,201 coordinates by time
evolution, without using predicted final states for initialization or stopping.
Both phases require two consecutive, non-overlapping 50-day windows with
per-age infectious fractions at most `1e-8`, cumulative increments at most
`1e-7`, and the discrete effective reproduction number at most one. A
conservative bound of `1e-7` also applies to remaining
infections in each age group, so a long near-critical tail cannot pass solely
because recent growth is small. The second
phase starts from the simulated first endpoint with a seed equal to `1e-8`
times each group's remaining susceptible fraction. Results and logs belong to
`outputs/age_contact_scale_rebound/dynamics_v1/` and the matching `logs/` path;
the original prediction artifacts remain unchanged. See the
[reproduction guide](docs/ReproducibleWorkflow.md) for the guarded remote
compute/validation/aggregation chain and local result synchronization.
The result-only plotting command is
`.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_dynamics`;
its two `_dynamics.png` figures preserve the original grid and slice dimensions.

Run the independent 303-cell second-opt study with eight local worker processes
by default:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.run
```

Each objective/R0 cell writes one resumable JSON result. A complete run writes
`summary.csv` with 303 rows, `age_distributions.csv` with 9,696 rows,
`run_metadata.json`, and per-cell JSON files under
`outputs/second_wave_dynamics/v1/`; `logs/second_wave_dynamics/v1/run.log`
captures execution. The summary records both policies, their school/work/other
closures and common weighted total, and both first and reopened-second totals.
The long table records all eight age groups for both policies and both phases.
No figures are generated.

Validate the complete output independently with:

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.validation
```

The validator writes `validation.json` after checking cells, tables, age
distributions, resource equality, cross-policy comparisons, hashes, and
provenance, including strict replay of both saved policies against the declared
United States inputs and full aggregate-content comparison. Search agreement is
measured within one absolute infection, expected death, or YLL after conversion
to the internal per-capita scale. A full run or validation with unresolved QC
warnings is reported explicitly as `complete_with_warnings` or
`valid_with_warnings`. This study remains an independent local result contract;
it is not replaced by either fixed-total study below.

Run the three parallel 303-cell free-screening profiles locally with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v7.json
```

Each cell free-optimizes four `[0, 1]` screening rates for second-final,
withdraws screening before the second phase, and computes a first-opt policy
at the same population-weighted screening total. The unit-rate undetected
survival is `q(tau) = exp[-(tau / scale)^3]`; `v5`, `v6`, and `v7` use the
calibrated shape-3 scales listed above for 90%, 80%, and 70% reductions. Each
complete run writes 303
`summary.csv` rows, 9,696 `age_distributions.csv` rows, resumable cell JSON,
and `run_metadata.json` below its `outputs/free_screening_dynamics/{v5,v6,v7}/`
tree; its log belongs below the matching `logs/` tree. Both policies include
first- and second-final infections, deaths, and YLL in normalized and absolute
units plus eight-age distributions. It creates no figures.

Validate those artifacts independently with:

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v7.json
```

This screening family is local-only: it has no experiment-specific Snakemake
rule or SLURM launcher. Every profile uses a new output tree; archived versions
are not accepted by the active configuration or plotting interfaces.

Continue the saved matched-total NPI-on policies without rerunning their free
optimization using the separate `free_npi_on_screening_continuations` experiment.
For each of `v5`, `v6`, and `v7`, its 303 objective/R0 cells retain the source
screening allocation and first-final age state, then record minimum vaccination
coverage and eight-age vaccine allocation, or an explicit infeasibility
certificate, plus four-age transitional screening allocation, total, and
second/third finals. The continuation first checks whether an existing,
validated fixed-total cell matches the source total, rates, and first-final
state; it computes all other cells independently. Results and logs belong
only to `outputs/free_npi_on_screening_continuations/{v5,v6,v7}/` and matching
`logs/` paths. For an intentional local `v6`, `R0=3` check, use:

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage reuse
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage compute --r0-index 20 --workers 3
```

The local validated free-screening source results must be available at their
matching server `outputs/` paths before submission; code deployment alone does
not transfer experiment outputs. The full run uses its checked-in BSCC
scheduler chain, followed by cell validation, aggregation, and aggregate
validation; see
[`experiments/README.md`](experiments/README.md) and
[`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md). The validated
303-row `summary.csv`, age-distribution table, cell JSON, metadata, and
`validation.json` remain independent of all earlier experiment artifacts.

Run the separate `v6`, `R0=3` screening boundary grid and validate its saved data:

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --workers 8
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation
```

From the four screening bands `0-19`, `20-39`, `40-59`, and `60+`, each of the
six pairs is fixed at `(0,0)`, `(0,1)`, `(1,0)`, or `(1,1)`. The other two
rates independently span `0.00, 0.01, ..., 1.00`: 24 planes, 10,201 points per
plane, and 244,824 stored policy points including shared boundaries. It reads
`config/experiments/free_screening_dynamics_v6.json` and evaluates both terminal
states directly without optimization. NPI-on is the screened first final;
NPI-off is the cumulative second final after complete withdrawal, using the
major-outbreak branch in the infinitesimal-reintroduction limit.

`outputs/screening_boundary_grid/v6_r0_3/` contains 24 case NPZ files,
`cases.csv`, `run_metadata.json`, and `validation.json`; logs belong under
`logs/screening_boundary_grid/v6_r0_3/`. Each NPZ stores `screening_rates` with
shape `(101,101,4)`, eight-age `cumulative_fraction` with shape `(101,101,2,8)`,
and `normalized_totals`/`absolute_totals` with shape `(101,101,2,3)` for the two
phases and infections/deaths/YLL. Axis labels and age distributions accompany
these arrays. Use `--grid-count 3` for a small scientific run in the separate
`v6_r0_3_grid_3/` output/log trees. This local entry point adds no Snakemake or
SLURM stage; the full data contract is in [`experiments/README.md`](experiments/README.md).

Run the local `v6`, `R0=3` screening penalty comparison and validate its data:

```powershell
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --workers 8
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.validation
```

`config/experiments/screening_penalty_case_study_v6_r0_3.json` references the
existing `v6` scientific configuration. For each infections/deaths/YLL NPI-off
objective, the experiment compares one unpenalized best-found baseline with
four penalty-minimizing policies at relative loss caps of 0.1%, 0.5%, 1%, 2%,
and 5%: 63 policy records across the original experiment and its `first_final/`
addition. The penalties measure population-weighted screening total, unequal
per-capita allocation, departure from older-age preference, and the first-final
value of the same health objective used for the second-final loss constraint.
Each loss cap applies only to the selected primary NPI-off objective; the
other outcomes can increase by more than that cap. Every policy retains all
three outcomes and penalty changes. Separate NPI-on
and NPI-off time courses use the natural removal distribution without screening
to time expected deaths and YLL; terminal values still weight final cumulative
infections directly. NPI-off starts from the strict first final with a shared
small reintroduction, checked by reducing the seed. Trajectory endpoints retain
the existing discrete-time model's differences from analytical final-state
predictions; the loss caps apply to strict final-state predictions, while
actual trajectory comparisons and discrepancies are reported separately.
Final selection shares candidates across all objectives and penalties, then
rechecks each objective's loss cap and penalty ranking so that an available
better candidate is not discarded merely because another search found it.

Results belong under `outputs/screening_penalty_case_study/v6_r0_3/`, with logs
under `logs/screening_penalty_case_study/v6_r0_3/`. The runner saves policy and
penalty tables from `selected_policies.json`, a 96-row
`trajectory_comparison.csv` with phase-specific peaks
and terminal outcomes, final-state arrays, deduplicated trajectory NPZ files, search
records, provenance, and validation. `--stage optimize` and
`--stage trajectories` support staged execution; the default is `--stage all`.
This data-only local experiment adds no plot, Snakemake target, or SLURM stage.

Add the 15 first-final-minimizing policies and their trajectories with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final --workers 3
```

This separate entry point preserves the original 48 policies and their three
unpenalized baselines, and writes its own results and validation under
`outputs/screening_penalty_case_study/v6_r0_3/first_final/`, with matching logs.
Its cap is `second_final <= (1+loss_cap) * original_baseline_second_final`.
The fourth penalty is normalized by the matching baseline's **first** final;
its reduction reports improvement in that same first-final health metric.
The first- and second-final metric kinds always match. No original baseline,
scientific configuration, or main validation receipt is replaced.

The addition retains its own `invalid` full-validation receipt: all 15 strict
final-state constraints and primary/check trajectories pass their respective
feasibility/convergence checks, but five seed-sensitivity errors affect the
death- and YLL-optimized policies at the 0.1% cap. Their largest relative
seed difference is 0.0262%. The targeted command
`.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final_seed_check`
compares their saved `1e-10` curves with new `1e-12` curves in
`first_final/seed_checks/`. Its separately scoped receipt does not replace the
addition's failed receipt or the common `1e-8` curves. Plotting allows only
the explicitly documented errors and verifies the recorded additional seed
diagnostics. Their receipt is `valid`, with maximum relative `1e-10`/`1e-12`
difference `8.50205e-6`, but the new tiny-seed curves stop at day 20 under the
original absolute stopping threshold. This is not an independent long-time
or higher-precision limiting-seed validation; both full-data receipts remain `invalid`.
See [`experiments/README.md`](experiments/README.md) for the detailed contract.

All primary trajectories are generated and converged. The main validation
receipt remains `invalid` for the original truncated smaller-seed record and
excessive death/YLL seed sensitivity in one 0.5%-loss minimum-total policy.
The supplemental `1e-10` and `1e-12` replays both converged and passed their
separately scoped validation. The original `1e-8` versus completed `1e-10`
comparison still exceeds the death/YLL tolerance, so this does not establish
passed main validation or replace the common `1e-8` primary trajectories.
The targeted diagnostic command is
`.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.seed_extension`.
It replays only the outlier at `1e-10` and `1e-12`, with results and a separately
scoped receipt under `outputs/screening_penalty_case_study/v6_r0_3/extensions/`.

Run one bounded cell of the terminal-only `v6` penalty sweep with:

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.run --stage optimize --workers 3 --r0-index 0
```

`config/experiments/screening_penalty_r0_sweep_v6.json` extends the same
strict analytical comparison from `R0=1.0` through `11.0` in steps of `0.1`.
Each of the 101 resumable R0 cells contains 63 policies: three objective-specific
unpenalized NPI-off baselines and, for every objective, four penalty strategies
at 0.1%, 0.5%, 1%, 2%, and 5% second-final loss caps. Deaths and YLL at both
final states are calculated directly from the eight-age cumulative-infection
distribution and its population, IFR, and YLL-per-infection weights. The sweep
does not compute time evolution.

Each cell saves one deduplicated endpoint candidate pool capped at 10,000
rates. Internal DE/SLSQP evaluations are counted rather than serialized, while
best-second and best-feasible endpoints remain available for strict replay.
Provenance covers both the sweep and referenced base-v6 configurations.

The production launcher submits the complete 34-chunk dependency graph:

```bash
bash experiments/screening_penalty_r0_sweep/slurm/submit.sh 34
```

The graph is compute array, hard cell validation, aggregation, then hard
aggregate validation. A complete valid result under
`outputs/screening_penalty_r0_sweep/v6/` has 101 atomic cells, 6,363 rows in
`summary.csv.gz`, 25,452 rows in `penalty_comparison.csv.gz`, and 101,808 rows
in `age_distributions.csv.gz`, plus `final_states.npz`, provenance, and both
validation receipts. Scheduler logs and submission receipts belong under
`logs/screening_penalty_r0_sweep/v6/`. The final data may be synchronized only
after every array element and serial job is `COMPLETED` with exit code `0:0`
and both validation gates report zero errors. See
[`experiments/README.md`](experiments/README.md) and
[`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md) for the
complete execution and synchronization contract.

The two fixed-total screening studies use the same 101 R0 values, 101 exact
population-weighted screening totals, three objectives, four `[0, 1]` controls,
and Weibull detection curve. A bounded coordinate is selected with the same
`--objective`, `--r0-index`, and `--total-index` pattern as the closure studies:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.run --stage fixed --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

Each `second_opt_screening_dynamics/{v5,v6,v7}` run uses a four-node compute,
cell-validation, aggregation, and aggregate-validation DAG and produces 30,603
summary rows and 489,648 pathway/phase/age rows. Each
`first_opt_screening_dynamics/{v5,v6,v7}` run uses a six-node fixed,
fixed-validation, continuation, continuation-validation, aggregation, and
aggregate-validation DAG and produces 30,603 summary rows and 1,224,120
pathway/phase/age rows. Both write compressed shards, metadata, validation
receipts, and scheduler logs beneath their own `outputs/` and `logs/` trees;
only validated complete result subtrees are synchronized to identical local
paths. In both screening studies, restart disagreement remains an explicit
best-found search warning. The first-opt continuation also accepts a strictly
verified vaccination-infeasibility certificate as a warning; all other
infeasible policies, missing coordinates, failed strict replay, or incompatible
provenance/content remain hard failures.
The previous result and log trees are archived and are never used as resumable
shards for `v5`, `v6`, or `v7`.

After the mandatory one-time deployment preflight, submit all three calibrated
fixed-total pairs from the authorized BSCC project root with version-specific
environment variables. Use four chunks for each first-opt DAG and one for each
second-opt DAG. The six DAGs occupy 48 submission slots and can use at most 15
exclusive nodes (1,440 CPU cores), within the checked `MaxSubmit=50` and
`GrpCPU=1920` limits. The launchers default to `v5` but accept only `v5`, `v6`,
or `v7`; the exact commands and dependency/acceptance rules are in
[`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md). End-to-end
completion requires per-version remote hard validation, synchronization to the
identical local output paths, local receipt verification, and all twelve broad
screening composites. The focused v6 images below are a separate local
analysis step.

For a focused, local screening illustration at `R0=3`, run the independent
case study and then render its three result-only figures:

```powershell
.\.conda-env\python.exe -m experiments.screening_case_study.run
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_case_study
```

The first command uses the United States age contacts and calibrated `v6`
screening profile (80% unit-rate effective-infectiousness reduction). At an
exact 25% population-weighted screening total, it selects a rebound example,
compares predicted first/second finals with complete time evolution, and
records first-opt, best-found second-opt, and other feasible screening trajectories.
The current representative ratio is 1.5508 and the largest aggregate
prediction-versus-simulation difference is 0.000954 of the population.
First-opt passed search agreement; second-opt did not, so the latter is not a
certified global optimum. Time evolution lifts screening at fixed day 150
without resetting susceptible or infection-age histories or adding a seed;
already isolated cohorts retain their screening survival accrued by lifting.
The predicted first final is asymptotic, while `simulated_first_at_lift` is
the day-150 cumulative value. Trajectory rows mark
simulated samples versus terminal plateau extensions in `point_kind`.
`outputs/screening_case_study/` contains `policies.csv`,
`age_final_states.csv`, `trajectories.csv`, and `metadata.json`; the run log is
`logs/screening_case_study/run.log`. The plotting command only reads those
results and writes `figures/plots/framework_illustration/screening_case_study_{prediction,first_opt,second_opt}.png`.
To compare the two case-study strategies themselves without changing those three
figures, run `.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_case_study_allocations`.
It writes `figures/plots/framework_illustration/screening_case_study_allocations.png`
as two side-by-side horizontal-bar panels on a 2.16 × 1.28 inch canvas, with
each age-group bar equal to its screening rate times its population share. The NPI-on and NPI-off
allocations each total 25%.

`second_opt_dynamics/v1` runs the exact-total counterpart of that second-final
search over the full 101 by 101 grid. A bounded local coordinate is:

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

Cells are stored in resumable gzip-compressed shards of at most 64 cells under
`outputs/second_opt_dynamics/v1/second_opt/shards/`. Independent strict cell
validation precedes aggregation. The completed contract contains a 30,603-row
`summary.csv.gz`, a 489,648-row `age_distributions.csv.gz` (two phases by eight
ages), `run_metadata.json`, `second_opt_validation.json`, and final
`validation.json`. Receipts and scheduler logs belong under
`logs/second_opt_dynamics/v1/`; the experiment generates no figures.

On BSCC its scheduler-resident DAG is a 20-element compute array, strict cell
validation, aggregation, and aggregate validation. Each compute element uses
one full `v6_384` node with 96 CPU cores and `--mem=375G`, so 20 simultaneous
elements consume the account's declared 1,920-core allowance. Validated results
are pulled to the identical local output path only after every job succeeds and
the aggregate validation reports no hard errors.

`first_opt_dynamics/v2` uses the same United States inputs, R0 grid, and three
objectives, crossed with 101 exact weighted closure totals from zero through
one. Its 30,603 coordinates run in two restartable stages:

1. `fixed` performs exact-total first-opt and records first-final plus the open
   second-final counterfactual.
2. `continuation` reads the validated fixed results, searches the
   susceptible-targeted coverage-equivalent vaccination problem, and
   independently searches the temporary-buffer problem with the minimum-total
   secondary rule described above.

Both stages write deterministic compressed shards containing at most 64 cells,
rather than one file per coordinate. After hard stage validation, aggregation
writes `summary.csv.gz`, `age_distributions.csv.gz`, `run_metadata.json`, and
`validation.json` under `outputs/first_opt_dynamics/v2/`; scheduler and receipt
logs belong under `logs/first_opt_dynamics/v2/`. Vaccination aggregates name
the modeled quantities `total_coverage_equivalent` and
`equivalent_dose_count`; the latter is an equivalent dose count in this model,
not a count of real vaccinated people. The code digest covers the actual shared
model dependencies and the Python, NumPy, and SciPy versions. The experiment
itself creates no plots.

On BSCC, the declared first-opt scheduler-resident DAG is a 20-element `fixed` compute
array, hard fixed validation, a 20-element `continuation` compute array, hard
continuation validation, aggregation, and aggregate validation. Each compute
array element requests one full `v6_384` node with 96 CPU cores and
`--mem=375G`. Code and configuration are deployed only through
`sync_to_server.ps1`; validated results are pulled to the identical local
output path only after every required scheduler job succeeds and aggregate
validation passes. The mandatory operational details are in
[`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md). No
optimizer or scheduler stage is run by the downstream plotting command.

After both fixed-total aggregates pass validation, render the eight requested
101 by 101 heatmaps for each objective with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py
```

The command validates both `outputs/first_opt_dynamics/v2/summary.csv.gz` and
`outputs/second_opt_dynamics/v1/summary.csv.gz` against their receipts and
requires an identical `(R0, target closure total)` grid before overwriting the
three objective-specific 300-dpi PNGs in `figures/`. It plots first-final and
the uncontrolled cumulative second-final for first-opt and second-opt (with no
vaccination or buffer), followed by minimum-vaccination second-final,
post-buffer-withdrawal third-final, minimum vaccination, and buffer closure
total. Gray stippling retains validator-accepted best-found values while
marking unresolved second-opt or buffer repeat-search agreement.

Render the focused vaccination and transitional NPI figures for fixed-total
closure with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_vaccination_transition_panels
```

The command reads the validated `outputs/first_opt_dynamics/v2/` aggregate and
writes six 720-dpi PNGs each under
`figures/plots/vaccination_and_transitional_npi_closure_c/` and
`figures/plots/vaccination_and_transitional_npi_closure_d/`. The sets show
cumulative infections as a population percentage and deaths per 100,000,
respectively. Initial and transitional closure preference maps show
`100 * (sum(q_s * c_s) - mean(c_s))` in percentage points across school, work,
and other. Here `q_s` is the setting's share of baseline non-home contacts
and `c_s` is its closure rate. Positive values indicate a bias toward
closing settings with larger baseline contact volumes. The transitional figure also
shows total closure intensity. The vaccine allocation uses age-based contact
preference. Add `--setting-preference-only` to redraw just the
initial and transitional closure allocation figures for both objectives.
The render receipt records the source and figure hashes and saved buffer
search warnings under
`analysis_pipeline/logs/vaccination_transition_panels/`.

The archived cumulative-infection closure transition refinement replayed the complete
101 by 101 fixed-total first-state grid and prioritized 266 confirmed missed
transition policies. Its separately validated result supplied three unsmoothed
intensity, allocation, and final-size preview heatmaps in
`figures/tmp/vaccination_and_transitional_npi_closure_c_buffer_refinement/`.
See [Closure transition refinement](docs/ReproducibleWorkflow.md#cumulative-infection-closure-transition-refinement).

The equal-setting closure sensitivity study gives school, work, and other
the same weight. It runs 20,402 fixed-grid cumulative-infections and deaths
coordinates with vaccination and transitional closure on BSCC, and 202
free-closure coordinates locally. Its four preview sets show signed setting
preference under `figures/tmp/closure_equal_settings/`.
See [Equal-setting closure sensitivity study](docs/ReproducibleWorkflow.md#equal-setting-closure-sensitivity-study).

The contact-weighted closure penalty study compares three objectives under
1%, 2%, and 5% increases in post-withdrawal cumulative infections or deaths.
It uses the contact-volume weights of the formal closure figures. BSCC runs
the complete school, work, and other grids at $R_0=3,9$ and the penalty sweep
over 101 $R_0$ values. The curated sets in `figures/plots/penalty_closure_c/`
and `figures/plots/penalty_closure_d/` are the plotter's default destinations.
Each contains eight figures, including one boundary-slice figure for each
of $R_0=3$ and $R_0=9$.
See [Contact-weighted closure penalty study](docs/ReproducibleWorkflow.md#contact-weighted-closure-penalty-study).

The sequential closure experiment uses the accepted weighted first-opt
closure grid at $R_0=2$. BSCC compares direct withdrawal, vaccination only,
and vaccination followed by transitional closure for cumulative infections
and deaths. The curated set contains five figures per objective in
`figures/plots/sequential_closure_transition_r0_2/`, the default destination
for both the regular and four-panel rebound render modes. Budget-slice
layouts use the explicit `--include-budget-slices` preview mode.
See [Sequential vaccination and contact-weighted closure](docs/ReproducibleWorkflow.md#sequential-vaccination-and-contact-weighted-closure).

Render the same eight-panel structure for fixed-total screening with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v7
```

After the matching first-opt and second-opt aggregates pass their hard gates
and are synchronized locally, each command reads the selected version pair and
writes three parallel
`first_opt_screening_dynamics_v{5,6,7}_*_heatmaps.png` files. Certified vaccination-
infeasible cells are crossed and masked in the two minimum-vaccination panels;
their full-bound evidence remains available in the aggregate. The three
profiles produce nine fixed-total figures.

For four additional profile/objective sets in the same layout, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --dpi 720
```

This writes six heatmap PNGs each to
`figures/plots/vaccination_and_transitional_npi_screening_{v5_c,v7_c,v6_d,v6_y}/`
(24 images total), without time-evolution or slice figures. Each set uses its
matching validated profile and optimization objective: cumulative infections
for `c`, deaths for `d`, and YLL for `y`. Infection burdens are population
percentages; deaths and YLL are per100,000 population, with shared outcome
color limits within each set. Each set also requires its own validated
objective-specific transition-refinement companion. Saved base results and
numerical-search warnings are retained; the v6 cumulative-only companion is
not reused for these sets. Existing v6_c images are preserved. Render/source hashes are recorded
under `analysis_pipeline/logs/vaccination_transition_panels/`.
All four sets use the same plain black or white region labels as v6_c, with III,
II and I placed near the upper-left, upper-right and lower-right, respectively.
The whole label and its margin fit inside the corresponding region and clear
the 5.1 pt onset and post-lift threshold equations.

For the focused `v6` cumulative-infections story, render six separate PNGs
(nine heatmap panels) from the validated first-opt aggregate and matching
United States contact input:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --dpi 720
```

The files are `figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_*.png`. Their panel
titles, in figure order, are `On-intervention final size` /
`Post-withdrawal final size`, `On-intervention allocation`, `Post-vaccination final size`,
`Minimum vaccine requirement` / `Vaccine allocation`,
`Post-transition final size`, and
`Transitional NPI intensity` / `Transitional-NPI allocation`. The last two
figures use the internally named buffer-screening policy. The horizontal axis
is labeled $R_0$ alone;
it is the unscreened baseline at NPI onset, not the reproduction number under screening;
the vertical axis is labeled `Screening intensity (%)`, with numeric 0–100 ticks
for the population-weighted mean of the four age-band screening intensities.
The physical width and height are each one-third of the previous figure sizes;
720 DPI preserves the earlier pixel dimensions. Every panel marks the
thin dash-dot $R_0^{\mathrm{on}}=1$ threshold under the saved first-opt screening
policy at onset; its color contrasts with each panel's background and has no
outline. The thin, widely spaced dashed
$R_{\mathrm{eff}}^{\mathrm{post}}=1$ threshold immediately after the first NPI
is lifted at its terminal state, before vaccination or buffer screening,
appears on every panel, including both heatmaps in the paired final-state image;
its color likewise contrasts with each background and has no outline.
No figure-level explanatory heading is drawn; inline contour labels show the
full threshold equations rather than bare numbers, at 5.1 pt. Each heatmap
labels weak suppression I ($R_0^{\mathrm{on}}>1$, $R_{\mathrm{eff}}^{\mathrm{post}}\leq1$),
intermediate suppression II (both greater than one), and strong suppression III
($R_0^{\mathrm{on}}<1$, $R_{\mathrm{eff}}^{\mathrm{post}}>1$). The plotted
reproduction-number fields determine where the full label fits with clearance.
III, II and I are placed near the upper-left, upper-right and lower-right,
respectively, in plain black or white chosen for the local background.
The allocation colorbars are labeled `Contact preference (pp)` and show
`100 * (sum(population share * contact rate * allocation) / sum(population share * contact rate) - sum(population share * allocation))`.
All groups contribute: screening uses the four policy bands with population-weighted
band contacts, and vaccination uses the eight model ages. Expanding screening
rates to model ages gives the same value. Positive values indicate stronger
allocation towards higher-contact groups, negative values towards lower-contact
groups, and uniform allocation gives zero. Proportional intensity scaling scales
the metric by the same factor, while a common additive increase leaves it unchanged
within the allowed intensity range. Allocation heatmaps use a zero-centred diverging
`RdBu_r` scale spanning -15 to 15 pp; preference curves use the same signed range
and mark zero. Both threshold strokes remain light, and axis and colorbar labels
sit closer to their ticks.
Buffer policies with unresolved repeat-search agreement remain best-found
results; this numerical-agreement caveat belongs in the accompanying text,
not in the short panel titles. This focused set does not rerun optimization
or change the v5/v7 or deaths/YLL figures.

The curated v6 folder also contains `screening_v6_cumulative_final_state_r0_slices.png`,
with post-transition final-size slices at $R_0=2,4,6,8,10$ and two $R_0=4$
eight-age susceptibility panels, after initial suppression and after transitional
screening. Both onset and initial-withdrawal thresholds are marked. The age
panels use saved percent-grid intensities between these thresholds, including
the validated transition refinement. The three panels span a 5736 × 1512
pixel canvas at 720 DPI, with the curve legend alongside the first panel and
a shared vertical screening-intensity colorbar at the right. The six companion
screening and closure figures use the same three-panel layout with their own
validated outcomes and age endpoints. They retain their 4392 × 1158 pixel
canvases at 720 DPI.

For an $R_0^{\mathrm{base}}=3$ cross-section of the same validated v6
cumulative-infections results, render the two three-panel resource-allocation
figures and the NPI-on allocation figure:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --dpi 720
```

The resource figures are
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_vaccination_slice.png` and
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_transitional_npi_slice.png`.
Both have a 3.5:3 landscape canvas (approximately 1.87 × 1.6 inches). The upper
dual-axis panel plots
the resource total and `Contact preference (pp)` against initial
population-weighted screening intensity; two shorter lower age-allocation panels
show the saved strategies at 25% and 50% initial screening as population-weighted
age contributions. Their shared x-axis reads `Vaccine allocation (%)` or
`Screening allocation (%)`, with the label kept close to the ticks. The vaccination
figure uses blue and ochre; the transitional-NPI figure uses green and magenta.
The upper panel marks $R_0^{\mathrm{on}}=1$ at NPI onset
and $R_{\mathrm{eff}}^{\mathrm{post}}=1$, with 5.5 pt threshold labels,
immediately after lifting the first NPI at its terminal state, using the same
definitions as the heatmaps. Each lower bar multiplies its age group's vaccine
coverage equivalent or transitional-NPI screening intensity by that group's
population share, in percent of the total population. Thus the eight vaccine
bars sum to the upper minimum-vaccine requirement at that screening intensity,
and the four transitional-NPI bars sum to the upper transitional-NPI total.
The transitional-NPI values are saved best-found candidates:
repeat-search agreement failed at 80 of the 101 slice coordinates, including
25% and 50%, so they are not certified global optima. The command reads
validated results without rerunning the experiment or optimization.

The same command also writes
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_npi_on_allocations.png`, a
1.6 × 1.6 inch, two-panel view of the first-opt NPI-on screening allocations at
25% and 50% initial screening. Each of its four age-band bars is the saved
screening intensity multiplied by that band's population share, expressed as
a percentage of the total population; the bars sum to 25% or 50%, respectively.
Its shared x-axis is labeled `Screening allocation (%)`. It contains no
resource curves or reproduction-number threshold marks.

Compare free closure and free screening across all 101 R0 values with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v7
```

Each command requires a validated 303-row free-screening summary, validates it
and `second_wave_dynamics/v1` against their receipts, and writes the selected
2 by 3 composite
`figures/free_closure_screening_v{5,6,7}_final_states_vs_r0.png`. Rows distinguish free
closure from free screening; columns distinguish the cumulative-infections,
deaths, and YLL objectives. Each panel shows first-final and cumulative
second-final for free second-opt and for first-opt at the same intervention
total, without smoothing the R0 samples. Panel annotations report how many of
the 101 policies passed repeat-search agreement; every plotted value remains a
validator-accepted best-found result. The three profiles produce three free
composites and twelve broad formal screening composites in total, alongside
the six focused v6 cumulative-infections PNGs above.

After the separate free NPI-on continuation results have passed aggregate
validation and been synchronized locally, render the new v6
cumulative-infections figure with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_free_npi_on_screening_continuations --version v6 --objective cumulative_infections
```

When rendered, the new figure under
`figures/plots/free_npi_on_screening_continuations/` extends
the four curves in the existing v6 free-screening final-state view with
post-vaccination and post-transitional-NPI finals for the NPI-on policy. It
does not overwrite `npi_off_screening_v6_c_final_states.png` or rerun a model.
The axes use 0.65 pt spines and 5.8 pt tick labels. To render a verification
copy, pass `--output-directory` with a fresh directory under `figures/tmp/`.
The plotting entry point can also select other validated profiles and objectives.

For a compact, screening-only view of the v6 cumulative-infections free
optimization, render four separate figures from its saved 101-point
$R_0^{\mathrm{base}}=1$–$11$ slice:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c --dpi 720
```

The result-only plotter reads the validated
`outputs/free_screening_dynamics/v6/` aggregate and matching United States
contact input. It writes `npi_off_screening_v6_c_final_states.png`,
`npi_off_screening_v6_c_screening_total.png`,
`npi_off_screening_v6_c_contact_preference.png`, and
`npi_off_screening_v6_c_r0_4_8_allocations.png` under
`figures/plots/npi_off_screening_v6_c/`. Each canvas is 3.96 × 2.508 inches
(2851 × 1805 pixels at 720 DPI). The first compares first- and
second-final cumulative infections for free NPI-off second-opt and NPI-on
first-opt matched to the same screening total; the second shows that shared
total with the vertical axis labeled `Screening intensity (%)`, and the third
compares their `Contact preference (pp)`, using the signed difference between
contact-weighted and population-weighted screening intensity across all four
policy bands. The fourth uses four panels in a 2 × 2 grid: NPI-on optimized in
the upper row, NPI-off optimized in the lower row, and
$R_0^{\mathrm{base}}=4$ and $8$ in the left and right columns. Each panel shows
four separate horizontal age-group bars, whose lengths are screening intensity
times age-group population share (percent of population), not stacked segments.
In the first figure, the two first-final series use distinct,
unconnected hollow markers at 29 representative R0 positions, while the
second-final series retain blue dashed and orange solid lines through all 101
values. The total uses green hollow triangles, and the preference figure uses
blue hollow circles and orange hollow diamonds. These two strategy plots omit
the degenerate $R_0^{\mathrm{base}}=1$ boundary and draw unsmoothed lines through
all 100 saved values from $1.1$ to $11$; their 29 hollow-marker positions are
$1.1$, $1.2$–$1.8$ by $0.2$, $2.0$–$10.8$ by $0.4$, and $11.0$.
The omitted boundary remains in the 101-row source data. No optimization or
simulation is rerun.
For this 101-point cumulative-infections slice, repeat-search agreement is
100/101 for matched-total NPI-on first-opt but only 1/101 for free NPI-off
second-opt. The validator accepts these best-found strategies; the NPI-off
curve is not evidence of certified global optimality.

Render the corresponding free-closure views from `second_wave_dynamics/v1`
with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective cumulative_infections
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective deaths
```

The four compact views for each objective are under
`figures/plots/npi_off_closure_c/` and `figures/plots/npi_off_closure_d/`.
At the default 300 DPI, the final-state figure is 648 × 480 pixels, and the
other three are 648 × 384 pixels. The signed preference plot compares
the on-intervention and post-withdrawal optimized policies using the same
equal-setting reference as the fixed-total closure maps. The allocation
examples show the contributions of school, work, and other to the percentage
of baseline non-home contacts removed. Add `--setting-preference-only` to
redraw just the preference plot.
Pass `--stacked-allocations` to the same module to render the
allocation comparison separately. The default objective is cumulative
infections. Add `--objective deaths` for the deaths comparison. The
neighboring panels show the post-withdrawal policy and the on-intervention
policy at the same total closure intensity for each $R_0$ from $1.1$ to $11$.
Each stack shows the contact-weighted contributions from school, work, and other.
Each directory also contains three fixed-intensity closure trade-off figures
at $R_0=2,5,8$ in the regular v6 deaths screening format. They compare sampled
setting allocations at the weighted closure intensity of the saved
post-withdrawal optimum.
See [Fixed-intensity closure trade-off](docs/ReproducibleWorkflow.md#fixed-intensity-closure-trade-off).

To place the four cumulative-infection screening views beside the case-study figures at compact
scale, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact --dpi 300
```

The default renders four
`figures/plots/framework_illustration/npi_off_screening_v6_c_*_compact.png`
images from the validated v6 results. Use `--allocation-only` to redraw just
the compact allocation example at $R_0=4,8$.

Pass `--case v5_c`, `v5_d`, `v6_d`, `v7_c` or `v7_d` to the compact plotter to
draw the matching validated contact-preference and final-state pair under
`figures/plots/npi_off_screening_<case>/`. The original plotter's
`--objective deaths` option also renders the `v6_d` pair. At 300 DPI the
contact-preference canvas is 648 × 384 pixels and the final-state canvas
is 648 × 480 pixels, with the strategy legends above the axes. Deaths use
cumulative deaths per 100,000 population.

For a temporary v6 cumulative-infections comparison against
$R_0^{\mathrm{base}}$, use the validated free-screening and fixed-total
first-opt summaries without rerunning either experiment:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_diagnostics --dpi 360
```

This writes `figures/tmp/screening_v6_npi_off_optimized_final_size_vs_r0.png`
for the free NPI-off-optimized NPI-off final size, and
`figures/tmp/screening_v6_first_opt_final_size_ranges_vs_r0.png` for the
minimum, mean, and maximum cumulative second-final after full NPI lifting
and third-final after transitional-NPI lifting across all 101 saved initial
screening intensities at each baseline R0. All three use percent of population;
`figures/tmp/screening_v6_combined_final_sizes_vs_r0.png` places the three
outcomes on one axis, with min–max bands around the two fixed-total means.
For the full distribution rather than only its range, add `--density-only`
to the command above. This writes
`figures/tmp/screening_v6_final_size_density_vs_r0.png`: at each baseline R0,
each 2-percentage-point final-size bin is colored by the share of the 101
equally spaced screening totals in that bin. Both panels use the same
square-root color scale and overlay the free NPI-off-optimized full-lift curve.
The color describes occupancy of the sampled screening totals, not an
epidemic-outcome probability distribution.
The saved policies remain validator-accepted best-found results. The plotting
code is beside the existing heatmap plotter in `analysis_pipeline/scripts/`,
while these diagnostic images stay in `figures/tmp/`.

The archived screening diagnostics include contact-targeting excess and
original-panel final-state differences. Their result-only plotters used
`analysis_pipeline/script_tmp/` and wrote to `figures/tmp/`.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_contact_correlations
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_final_state_differences
```

The archived exponential-intensity comparison uses saved v6 screening policies.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_preference_exponential --dpi 300
```

This temporary diagnostic used `exp(x)` with raw age-specific intensity
`x` in `[0,1]`, comparing matched-total on-intervention, post-withdrawal, and
minimum-total penalty strategies at 1%, 2%, and 5% loss caps. It wrote
`figures/tmp/contact_preference_exponential_comparison.png`, derived curves to
`analysis_pipeline/outputs/contact_preference_exponential/curves.csv`, and
`analysis_pipeline/logs/contact_preference_exponential/validation.json`.
The exponential index is a scaled contrast, not the original intensity
percentage-point measure. No optimization is rerun or curated figure replaced.

The archived linear-intensity comparison measures the first term before
subtracting population-average intensity.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_weighted_intensity --dpi 300
```

This compares the same saved policies using contact-weighted intensity
`A = 100 * sum(rho*c*p)/sum(rho*c)` across all four screening groups. It equals
population-average intensity (%) plus original contact preference (pp), so it
measures absolute intensity. The preview originally used
`figures/tmp/contact_weighted_intensity_comparison.png`. Derived curves and
validation in the archive retain `analysis_pipeline/outputs/contact_weighted_intensity/`
and `analysis_pipeline/logs/contact_weighted_intensity/`. Formal metrics,
curated figures, and source results remain unchanged.

The archived side-by-side previews show this first term on the saved NPI-on
allocation heatmap and the matched-total NPI-on/off curves.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_npi_contact_weighted_comparisons
```

The two archived comparisons retain `figures/tmp/npi_contact_weighted_comparisons/`,
with original preference on the left and contact-weighted intensity on the right.
Derived CSVs and receipts use the matching analysis output/log owners. Existing
preview owners are preserved; no optimization or formal-figure replacement occurs.

For the additional isolated v5_c points and the v6_d initial-policy/dependent-path repair:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --workers 16
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v5_c --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v6_d --dpi 720
```

The scope is18 v5_c transition cells around `(R0=5.7,total=.21)` and
`(9.5,.32)`, plus814 v6_d initial-policy cells: `R0=1..3,total=.65..1`
and one grid ring. Death-risk scaling improves numerical precision without
changing the objective or exact screening budget. Every adopted initial change
receives fresh withdrawal, minimum-vaccination and transition calculations.
The12-point pilot precedes the full local search and independent replay/search
audit. Immutable search/review records use the
`screening_policy_dependency_refinement/v3/` exploration owners; rejected pilots
remain in v1/v2. The validated latest layer uses
`policy_dependency_refinement_<objective>_v1/` formal companions, over the
preceding transition companions. Plotting also replaces the dependent eight-age
vaccine allocations, rather than combining a new outcome with an old allocation.
Only two v5_c and six v6_d figures are replaced. Original aggregates and all
other case figures remain intact. No smoothing or global optimum certificate
is introduced; whole-cell times are recorded separately from unknown per-stage
times.

To refine the preceding transition threshold for v5_c, v7_c, v6_d and v6_y locally:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --pilot-check --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --promote --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --transition-only --dpi 720
```

The32-point pilot precedes8,510 exact scoped cells:6,543 in the original
`1 < R_eff^post <= 1.6` band plus a one-cell eight-neighbor ring. Of these,
7,467 are supercritical searches;1,043 are boundary controls. Low-intensity
and threshold-neighborhood candidates precede four-start local refinement,
using each case's own infection/death/YLL objective and keeping saved initial
and vaccine policies fixed. Matching pilot checkpoints are reused. Independent
direct terminal-state replays check every selected cell and accept only genuine
objective reductions before promotion. Search cells/receipts use the
`screening_transition_objective_refinement/v1/` exploration output/log owners.
Each formal companion is under
`outputs/first_opt_screening_dynamics/<version>/transition_refinement_<objective>_v1/`.
The selective plot command updates eight transition images, retaining the other
sixteen same-set images and v6_c. Original aggregates remain unchanged. Search
warnings and finite-search limitations remain explicit; no smoothing, global
optimality certificate or minimum-resource tie-break is introduced.

For a local diagnostic of missed transitional-screening solutions near the
initial withdrawal threshold, run:

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --pilot --workers 4
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --workers 8
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_transition_refinement --dpi 300
```

The refinement keeps the saved v6 initial policies fixed and supplements the
cumulative-infection search only where `1 < R_eff^post <= 1.6` (1,766 cells).
It searches low-intensity allocation rays and threshold candidates before
multi-start local refinement, retaining the saved solution as an incumbent.
Resumable cells and tables belong under
`exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/`;
execution receipts belong under the matching `exploration_pipeline/logs/` path.
The comparison and slice figures are
`figures/tmp/screening_transition_refinement_comparison.png` and
`figures/tmp/screening_transition_refinement_slices.png`. Values outside the
selected band remain unchanged, and the search does not certify global
optimality or a minimum-resource tie-break among equally good strategies.

The saved formal transition surface includes missed solutions in this band:
the separate refinement gives lower feasible final burdens and largely removes
the prominent threshold-adjacent valley and spikes. Shallow variation remains;
the original aggregate is retained as the comparison baseline. The validated
refinement is also available as a companion formal result used by the curated
cumulative-infection transition figures:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --transition-only --dpi 720
```

Promotion validates and copies the completed results without rerunning the
model or search. The companion lives in
`outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/`, with
receipts under the matching root `logs/` path. The original v6 aggregate,
shards, and provenance stay unchanged. Only cumulative-objective transition
cells in the selected band are overlaid; initial policies, vaccination,
other objectives, and outside-band cells retain their source values. Deaths
and YLL are evaluated for the refined cumulative-infection policies, not
reoptimized. The two drawing commands replace only the post-transition final
size heatmap, the transition-intensity/contact-preference pair, and the
`R0=3` transitional allocation slice, retaining their 1512-by-1200,
2880-by-1200, and 1344-by-1152-pixel canvases. Manual composite figures and
manuscript copies are separate assets.

A separate local pilot explored joint vaccination and transitional screening
under limited vaccine supply. Its source, data, and receipts are archived.

```powershell
# Archived replay. Restore the source and data to their original paths before checking.
# .\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --workers 4
# .\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --check-only
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_pilot --dpi 300
```

The 35-cell grid fixes `R0=3`, varies initial screening intensity from 10% to
50% in 10-point steps, and varies available vaccine coverage equivalent `B`
from 0% to 60% in 10-point steps. Initial v6 strategies stay fixed. The joint
objective is eventual cumulative infections after transitional screening is
withdrawn, with vaccine protection retained throughout; vaccine use is at
most `B`. Sufficient-supply cells use a verified minimum vaccination policy
and zero transition, attaining the initial cumulative burden. Insufficient
supply uses joint search and separately designed comparator policies.
These are finite-search comparisons; gains over the sequential comparator do
not establish a gap to a globally optimal sequential design.

Archived scientific outputs and timing/validation records retain
`exploration_pipeline/{outputs,logs}/joint_vaccination_transition_pilot/v1/`.
The six-panel temporary figure is
`figures/tmp/joint_vaccination_transition_pilot.png`, with a receipt under
`analysis_pipeline/logs/joint_vaccination_transition_pilot/`. This is a local
exploratory test, not a formal experiment or a global/minimum-resource
optimality certificate. It submits no server jobs and does not replace formal
results or curated images. The exploration and analysis READMEs describe the
search, comparison, and plotting contracts.

The archived deaths-optimized initial NPI diagnostic shows vaccine requirements
and allocation from the saved v6 results.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_deaths_vaccination --dpi 720
```

This writes `figures/tmp/screening_v6_deaths_vaccination_and_targeting.png`
(2880×1200 pixels) and a render receipt under
`analysis_pipeline/logs/screening_v6_deaths_vaccination/`. Vaccination still
minimizes coverage equivalent subject to preventing resurgence; the deaths
objective selects the preceding NPI. The cumulative-infections reference and
formal source results are unchanged.

The archived v6 cumulative-infections second-opt diagnostic shows final states
and screening allocation for the post-withdrawal optimized strategy.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_post_withdrawal_panels --dpi 720
```

This writes `figures/tmp/screening_v6_cumulative_second_opt_final_states.png`
(2880×1200 pixels) and
`figures/tmp/screening_v6_cumulative_post_withdrawal_contact_targeting.png`
(1512×1200 pixels), using the curated cumulative panels' layout and fonts.
The paired endpoints show the same post-withdrawal-optimized strategy during
intervention and after withdrawal. Contact preference is contact-weighted
minus population-weighted screening allocation, in percentage points. The
render receipt is
`analysis_pipeline/logs/screening_v6_post_withdrawal_panels/render_metadata.json`.
Hatching and a footnote identify the post-withdrawal critical band
`abs(R_eff_post - 1) <= 1e-6`, avoiding contours of numerical noise near one.
The source's `valid_with_warnings` status is retained; rendering does not rerun
optimization or dynamics or overwrite formal results or curated figures.

The archive includes six temporary figures from the validated `v6`, `R0=3`
boundary grid.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_boundary_grid_heatmaps --dpi 240
```

The command reads the 24 saved NPZ files and checks their validation receipt
and hashes, then writes
`figures/tmp/screening_boundary_grid_v6_r0_3_{cumulative_infections,deaths,yll}_{npi_on,npi_off}.png`.
Each figure has 24 heatmaps: six rows identify the fixed age-group pairs and
four columns their `(0%,0%)`, `(0%,100%)`, `(100%,0%)`, `(100%,100%)` settings.
The remaining two groups vary from 0% to 100% on the horizontal and vertical
axes. Each metric shares one color scale across all panels and both phases;
infections are population percentages, while deaths and YLL are per 100,000
population. NPI-off remains the cumulative second final. No model is rerun;
logs and plotting caches belong under
`analysis_pipeline/logs/screening_boundary_grid_heatmaps/`.

The archived `v6`, `R0=3` penalty comparison uses the saved experiment results.

```powershell
# Archived replay. Restore the matching source to its original path first. .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

The 14 PNGs use `figures/tmp/screening_penalty_v6_r0_3_*.png`: screening rates,
resource shares, all four penalty reductions, NPI-on/off final-state changes,
six cumulative trajectory comparisons, and three NPI-off increment comparisons.
Each comparison combines the original 48 records with the 15 `first_final/`
records, showing the objective-specific unpenalized baseline and four strategies
at all five loss caps. NPI-off retains the common `1e-8` primary seed; time courses use
separate phase clocks and natural-removal deaths/YLL. The plotter checks source hashes and
displays the existing main-validation exception and the addition's two-policy
seed-sensitivity exception; supplemental seed validation does not replace
either status. Rendering logs, cache, and manifest belong under
`analysis_pipeline/logs/screening_penalty_case_study/`.

The terminal R0 sweep has passed aggregate validation with zero errors and its
production result tree is synchronized locally. Render its thirteen temporary
comparison figures with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240
```

The result-only plotter reads `summary.csv.gz`, `penalty_comparison.csv.gz`,
`run_metadata.json`, and `validation.json`; it verifies the complete 101-R0
identity grid and the recorded hashes before writing to `figures/tmp/`. For
each of cumulative infections, deaths, and YLL it creates an R0 trade-off
figure, an analytical first/second-final level figure, a four-age allocation
figure, and a 2-by-4 penalty comparison. In each penalty comparison, the upper
row shows the no-penalty and penalty-optimized values and the lower row shows
`100 * (no-penalty value - penalty-strategy value) / no-penalty value`. One
additional 3-by-4 figure collects those reductions for all three objectives.
The figures compare the unpenalized baseline with all four strategies and
display the 1%, 2%, and 5% caps; the saved tables retain all five caps. The
production render manifest is
`analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json`.
This plotter does not run optimization or trajectories.

Render the five curated `v6` cumulative-infections figures with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --dpi 720
```

Use `--objective deaths` for the matching death-objective penalty curves,
allocation examples and $R_0=3$ slices in `figures/plots/penalty_v6_d/`.
For either objective, `--boundary-slices --r0 9` selects the four $R_0=9$
slices for the fixed 40–59 and 60+ pair. Use `--all-boundary-slices` with
`--r0 3` or `--r0 9` to render one four-panel figure for each of the six fixed
age-band pairs. The panels show `(0%, 0%)`, `(0%, 100%)`, `(100%, 0%)`, and
`(100%, 100%)` for that pair while the other two bands vary along the axes.
Filenames identify the added pairs and carry `_r0_9_` for $R_0=9$.
Use `--tolerance-overview --r0 3` or `--tolerance-overview --r0 9` with
`--objective cumulative_infections` or `--objective deaths` to redraw the
four overviews from the accepted local scan results. The renderer verifies
the versioned configuration snapshot against the original manifest and checks
the accepted artifacts and policy counts. For an isolated copy, set
`--output-directory` to a fresh directory under `figures/tmp/`. Set
`--log-directory` under `analysis_pipeline/logs/` to choose a separate
metadata destination. [Reproduction workflow](docs/ReproducibleWorkflow.md)

The archived temporary susceptibility diagnostic used
`analysis_pipeline.script_tmp.plot_penalty_v6_c_susceptible_tolerances --dpi 480`.
It reads all40,804 points in the same four $R_0=3$ boundary slices and selects
post-withdrawal cumulative infections within1%,2% and5% of the saved penalty
reference. It writes masked population-susceptibility slices and all eligible
eight-age susceptibility profiles to
`figures/tmp/screening_penalty_v6_c_tolerance_susceptible_{slices,by_age}.png`.
Susceptibility is the on-intervention terminal value before withdrawal;
all eligible points are retained. Tables and receipts use the analysis
`penalty_v6_c/slice_susceptible_tolerances_20261110/v1` owners. This covers the
four saved slices, without a four-dimensional scan or new model simulation.

The separately authorized full-space scan is
`experiments.screening_boundary_grid.full_space`. It evaluates all
`101**4 = 104,060,401` four-band configurations with the same v6/R0=3 model,
and applies all three relative caps in one pass. Its isolated results/logs use
`screening_boundary_grid/v6_r0_3_full_space_v1/`. The complete held scheduler
graph is preflight, parallel scan, hard validation, aggregation, and aggregate
validation; up to20 tasks of96 workers fit the observed1920-core user limit.
The serial existing-client helper `full_space_client` can follow the accepted
graph in a bounded local background process, verify and pull the complete
run, and render temporary age-density and susceptibility-CDF PNGs under
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{by_age,cdf}.png`.
The density uses every eligible configuration, with1-percentage-point bins,
without smoothing or sampling. See the reproduction guide for the full chain.
The local plotting option `--distribution-view` adds grouped age violins with
exact medians/quartiles and filled population-susceptibility densities. These
use every eligible configuration, with0.1-pp and0.025-pp empirical bins and no
kernel smoothing. The two additional temporary figures use suffixes
`susceptible_age_distributions.png` and `susceptible_total_distribution.png`.
`--overall-view` adds `susceptible_overall.png`, a three-tolerance violin
comparison of population-weighted overall susceptibility with exact median,
quartile and full-range markers.
`experiments.screening_boundary_grid.matched_on_reference` computes one
on-intervention cumulative-infection optimum at the exact weighted intensity
of the saved post-withdrawal reference. The plotting option
`--matched-on-reference` adds both references to new age and overall figures;
the overall view explicitly marks its broken y-axis. Independent starts and
strict replay are required; finite-search agreement is not a global certificate.
`experiments.screening_boundary_grid.on_strength_grid` additionally takes the
union of the accepted1%/2%/5% post-loss sets, samples ten equally spaced total
intensities including both endpoints, and computes an on-intervention optimum
at each exact total. Separate output/log owners are
`screening_boundary_grid/v6_r0_3_on_strength_grid_v1/`; the archived
`analysis_pipeline.script_tmp.plot_on_strength_grid` plotted eight-age and
population-wide susceptibility before withdrawal in
`figures/tmp/screening_on_strength_grid_v6_r0_3_susceptible.png`.
The same plotter's `--as-reference` option overlays all ten policies on the
accepted age and overall distributions, with purple intensity colors and the
original post-withdrawal reference retained. It creates separate
`screening_full_space_v6_r0_3_susceptible_{age,overall}_with_strength_references.png`
images under `figures/tmp/`.

The [fixed-intensity screening experiment](docs/ReproducibleWorkflow.md#fixed-intensity-screening-tradeoff)
evaluates v6 age allocations for cumulative infections or deaths at $R_0=2,5,8$.
Each case uses the population-weighted intensity of its validated
post-withdrawal reference. The three cumulative-infections figures are in
`figures/plots/npi_off_screening_v6_c/`, and the three deaths figures are in
`figures/plots/npi_off_screening_v6_d/`. The figures compare burden during
screening and added after withdrawal. Colors show the effective reproduction
number at withdrawal. All six default figures use the 3.96 × 2.508 inch
screening-total canvas, giving 2851 × 1805 pixels at 720 DPI. Add `--compact`
for a separate version at 300 DPI. The three deaths figures use 648 × 480
pixels. The cumulative-infections figures at $R_0=2,5,8$ use 1166 × 864 pixels,
matching the combined height of the framework contact-preference and
final-state figures.
The `_compact.png`
files go to `figures/plots/framework_illustration/` for infections and
`figures/plots/npi_off_screening_v6_d/` for deaths.

Use `--susceptible-by-age` with the curated penalty plotter to draw the age
distributions for the three full-space loss tolerances at baseline $R_0=3$,
with the reference overlays omitted. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_susceptible_by_age.png`.
The `--contact-preference-by-tolerance` option plots the same three sets'
contact preference distributions using the saved screening allocations and
the study's contact matrix. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_contact_preference_by_tolerance.png`.
The `--screening-intensity-by-tolerance` option plots the population-weighted
overall screening intensity for the same three sets in
`figures/plots/penalty_v6_c/screening_penalty_v6_c_screening_intensity_by_tolerance.png`.
The `--tolerance-distributions` option combines the three distributions and
marks the saved post-withdrawal optimal allocation in every panel. The canvas
matches the final-state figure at 7.2 by 2.5 inches. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_distributions.png`.
The `--final-size-by-tolerance` option compares on-intervention and
post-withdrawal cumulative infections for the same policies on a shared
scale. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_final_size_by_tolerance.png`.
The `--tolerance-overview` option places age susceptibility on the right.
The left side shows screening inequality, overall screening intensity and
on-intervention final size above contact preference, added infections after
withdrawal and post-withdrawal final size. The violins show the distributions
of these measures by tolerance. The figure marks the
saved optimal allocation in every panel and is written to
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_overview.png`
on the final-state figure's 7.2-by-2.5-inch canvas.

The default curated command is a read-only consumer of the saved boundary-grid and terminal
R0-sweep outputs. It writes `screening_penalty_v6_c_boundary_slices.png`,
`screening_penalty_v6_c_final_states.png`,
`screening_penalty_v6_c_reductions.png`,
`screening_penalty_v6_c_allocation_examples.png`, and
`screening_penalty_v6_c_high_contact_preference.png` under
`figures/plots/penalty_v6_c/`. The first retains boundary-grid panels 21--24
(internal case IDs 20--23), with the 40--59 and 60+ screening rates fixed at
the four binary endpoint combinations. Its shared scale is shown by a vertical
colorbar on the right labeled `Post-withdrawal cumulative infections (%)`. All five paper figures use a
7.2-inch physical width. In filename order, their heights are 2.1, 2.5, 2.5,
1.8, and 2.5 inches, producing 5184-by-1512, 5184-by-1800, 5184-by-1800,
5184-by-1296, and 5184-by-1800 PNGs at 720 DPI. They omit figure-level titles, subtitles, bottom
explanatory text, and `(a)`--`(d)` panel letters; panel content titles, axes,
legends, and loss-cap labels remain where needed. The second reads the validated
`outputs/screening_penalty_r0_sweep/v6/summary.csv.gz` and groups its three
panels by penalty objective: screening allocation inequality, overall screening
intensity, and on-intervention cumulative infections. Within each panel,
curves compare the 1%, 2%, and 5% post-withdrawal loss caps with the unpenalized
baseline across all 101 calibrated unscreened $R_0$ values from 1 through 11.
The main axes show post-withdrawal cumulative infections on a 0%--100% scale,
with ticks every 25 percentage points. The shared legend identifies the loss
caps and baseline. Each inset shows `Post-withdrawal infections (pp)`, equal
to `100 * (post-withdrawal final size - on-intervention final size)` for the
same saved strategies. The third uses the sweep's
`penalty_comparison.csv.gz` and retains the cumulative-infections row of the
penalty-reduction overview after omitting older-age preference. Its three
panels are titled `Screening allocation inequality`,
`Overall screening intensity`, and `On-intervention cumulative infections`;
the middle quantity is the population-weighted mean
of the four age-specific screening intensities. Both this figure and its deaths
counterpart, `screening_penalty_v6_d_reductions.png`, mark 34 saved points from
$R_0^{\mathrm{base}}=1.1$ through $11$ at intervals of 0.3. The source sweep retains
all 101 points.
Colored curves show the 1%, 2%, and 5% NPI-off loss caps, and the dashed line is
the optimal-reference 0% line. The shared legend sits in the lower right of the
first panel for infections and the upper right of the third panel for deaths. Reduction
is `100 * (reference value - penalty-strategy value) / reference value`, with
the y-axis labeled `Reduction relative to reference (%)`. The final-state,
reduction, and allocation-example figures share these three objective titles;
their reference is labeled `Optimal allocation (reference)`.
The fourth uses the saved sweep allocations at $R_0^{\mathrm{base}}=3$ in four equal-width outer panels
ordered as `Optimal allocation (reference)`, `Screening allocation inequality`,
`Overall screening intensity`, and `On-intervention cumulative infections`. The reference
panel contains one full-height age-group bar chart. Each
penalty panel contains three vertically stacked mini bar charts for the 1%, 2%,
and 5% loss caps. Those three-chart stacks extend slightly higher than the
reference chart to reduce the upper and lower margins. Every chart shows the
four age-specific screening intensities, with the shared y-axis labeled
`Age-specific screening (%)`. The paper figure has a 4:1
width-to-height ratio and no values printed above the bars. Each outer panel
uses one distinct color consistently for all of its bars.
The fifth groups the same three penalty objectives into separate panels and
plots `Contact preference (pp)` against $R_0=1.1$--$11$ for each loss cap
and the unpenalized baseline; the degenerate $R_0=1$ allocation remains in
the source but is omitted from this view. It uses the saved four-band screening
allocations and matching reciprocal contact input to compute the signed contact
preference defined above; it does not optimize a new penalty.
The plotter requires the complete zero-error sweep receipt and a valid complete
boundary receipt, then verifies each source's identity and hashes. Its manifest
records the sweep as `r0_sweep_source` and stores the boundary, final-state,
penalty-reduction, allocation-example, and contact-preference selections under `selection`; it is written to
`analysis_pipeline/logs/penalty_v6_c/render_metadata.json`.

Render the validated single-group grid and withdrawal example independently:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_final_state_grid
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_withdrawal_example
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_r0_2_final_size_slice
```

The plotting programs read only the corresponding result CSV, metadata, and
validation receipt; neither imports experiment source code. They write
`figures/plots/resurgence_illustration/single_group_final_state_grid.png` and
`figures/plots/resurgence_illustration/single_group_withdrawal_example.png`; the latter is a clean
0--600 day overlay of the controlled-then-reopened and no-control trajectories.
It labels the horizontal axis `Time (days)` and the intervention interval
`NPI implementation`, retains the legend, and omits the title, point
annotations, and explanatory footnotes.
The R0=2 slice is written to
`figures/plots/resurgence_illustration/single_group_r0_2_final_size_slice.png`.
The three canvases are respectively 6.72 by 2.8 inches (2016 by 840 pixels),
8/3 by 2.0 inches (800 by 600 pixels), and 3.0 by 2.3 inches (900 by 690 pixels)
at 300 DPI; the two latter filenames appear in withdrawal-then-slice order
above. The slice and withdrawal figures use a single-line cumulative-infection
y-axis label.

Render the validated eight-age contact-scale results without rerunning the
experiment:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_age_contact_scale_rebound
```

This result-only entry point writes the NPI-on/NPI-off final-state grid,
`R0=2` contact-scale slice, and finite-day lift/no-NPI comparison as separate
`age_contact_scale_*.png` figures under
`figures/plots/resurgence_illustration/`; the existing single-group images
are left unchanged.

The age-contact withdrawal curves use red; active-NPI curves use blue. The
lifting example marks the saved continuation-predicted on-intervention and
post-withdrawal final sizes with compact single-line labels. Both `R0=2` slices
mark their own uncontrolled endpoint with a gray horizontal reference named
`Uncontrolled` in the legend. These annotations omit numerical values. The dynamics
plotter verifies the saved scientific manifest checksum, hash-bound CSV and
metadata, and zero-error aggregate gate, then rechecks the full aggregate.
Historical results retain their recorded source identity when later code changes.

Render the bilingual introductory schematic from the same validated trajectory:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_control_withdrawal_schematic
```

It combines the control-withdrawal mechanism, saved cumulative-infection curves,
and three conditional exit strategies. It writes
`figures/control_withdrawal_schematic.{png,svg,pdf}` in English and
`figures/control_withdrawal_schematic_zh.{png,svg,pdf}` in Chinese, with editable
SVG text and vector PDF graphics. The schematic divides saved day values by
the recorded mean infectious period for its normalized time axis; the
first-stage endpoint is day 300, approximately 59.45 mean infectious periods.
The strategy branches are scenarios, not a vaccine-arrival model.

## Runtime artifact ownership

| Owner | Logs | Outputs |
|---|---|---|
| Data pipeline | `data_pipeline/logs/` | scientific datasets under `data_assets/` |
| Tests | `tests/logs/` | pytest cache and temporary files under `tests/` |
| Exploration pipeline | `exploration_pipeline/logs/` | `exploration_pipeline/outputs/` |
| Formal analysis | `analysis_pipeline/logs/` | optional derived data in `analysis_pipeline/outputs/`; final curated images in `figures/` |
| Formal experiments | versioned subtrees under `logs/` for all seven active experiment families | matching versioned subtrees under `outputs/` |

The active plotting commands read already plot-ready formal aggregates directly
and therefore write no duplicate table. Retained progress-report figures and
derived artifacts remain frozen historical records.

The shared model-input figures and editable parameter table are in
[`figures/plots/shared_model_parameters/`](figures/plots/shared_model_parameters/).

## Documentation map

- [`docs/RepositoryStructure.md`](docs/RepositoryStructure.md): canonical
  Git-visible directory tree, folder responsibilities, root entry points, and
  artifact flow.
- [`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md): detailed current
  architecture, scientific contracts, data flow, and pipeline responsibilities.
- [`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md): executable
  commands and artifact conventions.
- [`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md): mandatory
  BSCC preflight, dependency, submission handoff, monitoring, synchronization,
  and time/accounting rules.
- [`docs/ProjectHistory.md`](docs/ProjectHistory.md): chronological record of
  material project decisions and completed refactors.
- [`docs/DocumentationMaintenance.md`](docs/DocumentationMaintenance.md): rules
  mapping repository changes to documents that must be updated in the same task.
- [`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md): mapping from the
  former mixed utility API to the current modules.

`README.md` and `README.zh-CN.md` describe the current project, not its history.
The detailed architecture is also a current-state document. Historical decisions
belong in `docs/ProjectHistory.md`; superseded implementations belong in the
ignored local `archive/` tree.

## Joint vaccination and transitional-screening grid

The independent `joint_vaccination_transition/v1` study scans 101 initial screening
intensities and 101 vaccine budgets for v5/v6/v7, R0=2,5,8,11, and infections,
deaths and YLL (367,236 coordinates). It continues each objective's saved initial
policy, preserves vaccine protection through withdrawal, and compares joint and
sequential designs. See [the experiment guide](experiments/joint_vaccination_transition/README.md)
for the guarded five-stage server workflow, result-only synchronization and
temporary figures under `figures/tmp/joint_vaccination_transition_v1/`.

The isolated recovery configuration is
`config/experiments/joint_vaccination_transition_v1_recovery1.json`, with matching
`outputs/` and `logs/` roots ending in `v1_recovery1/`. Original `v1` artifacts
remain immutable. Recovery audits and reuses valid rows and checkpoint prefixes
with their original hashes and provenance, computes missing work, and repeats
the full validation chain before synchronization or plotting.

A diagnosed validation-only correction uses an explicit `r1` validation revision.
It preserves the generation manifest, prepared states, row bytes and failed gates,
records a separate validation-code fingerprint, and reruns only cell validation,
aggregation and aggregate validation. Revised outputs live below
`outputs/joint_vaccination_transition/v1_recovery1/validation_revisions/r1/`.
Use the experiment guide's revision commands; ordinary compute and preflight
never accept a validation-code exception.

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

The authorized additive deployment uses
`sync_to_server.ps1 -AdditiveManifest <request.json>` to add only hash-pinned new
v4 files while verifying the running sequential inputs before and after. Existing
files are never overwritten. Ordinary whole-tree synchronization keeps its
active-queue guard; see the server policy for the narrow addition contract.

The separately requested partial preview has been copied, checked
and rendered from the 31 original elements confirmed `COMPLETED/0:0`, excluding
0/3/6/9/15. It contains 316,231 coordinates across seven infection, twelve death
and twelve YLL combinations. Only allowlisted rows, receipts, provenance and
SLURM logs were copied into the new
`outputs/joint_vaccination_transition/v3_partial_preview_p1/` and matching
`logs/` subtree. Its 31 six-panel previews are 3024 x 1920 pixels in
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`. Receipt hashes,
source bindings and each selected chunk's recorded audit coverage and gaps
passed verification. The 92 preserved baseline files (80 old images and twelve
result/provenance records) are unchanged. These figures are explicitly partial,
with their original full-validation-pending label retained; the abandoned study
never obtained whole-grid acceptance.
This fixed 31-image snapshot does not add completed c1 replacements 9/15.
A separately requested vaccination-first, transitional-NPI-second preview is
complete for the same 31 combinations: 31 six-panel 3024 x 1920 images in
`figures/tmp/joint_vaccination_transition_sequential_p1/`. It reads each cell's
retained v2 sequential comparator without reoptimization. Its six panels show
sequential burden, additional burden relative to joint, sequential NPI intensity,
vaccine/NPI contact preferences and actual vaccine use. Figures identify the
partial coverage and inherited v2 comparator; the minimum-vaccine line is a
shared reference. All 316,231 fixed-vaccination checks passed; objective color
scales match the p1 joint plots without extension. The 3,230 p1 input files,
three source records and 111 prior images are hash-verified unchanged. Full v3
acceptance was not obtained; its joint-policy audits do not certify these
sequential policies.

## Sequential vaccination-first restart

The current authorized continuation repairs chunks0/12 in the isolated
`v2_restart_repair0_12_r1` owner. Each retains accepted B vaccination and adds
two finite endpoint-aware C local passes (`local_maxiter=800`) plus a fresh
whole-C independent audit. Final acceptance combines33 original results, the
completed chunk24 repair, and these two repairs under their own manifests.
Its six-task chain has two parallel compute jobs and requires42 individual
physical task successes including the accepted predecessors. See the
[pair-repair contract](docs/SequentialRepairPair.md). All original failures,
cancelled post-stages, prior results, code pins and figures remain preserved.
Full figures require actual mixed scientific and scheduler acceptance; code or
software tests alone do not establish submission or completion. The current
user-requested check has passed all42 physical-task completion conditions,
including chunk0/12 and the three serial gates. Delivery is complete: the3,889-file
accepted subset is local, aggregate replay and plot-source checks passed, and
all36 unsmoothed3024-by-1920 figures have checked hashes and dimensions.
The accepted status is `valid_with_warnings` with zero errors. Automatic
monitoring remains paused.

The full six-task chain is accepted and released:
`38551099 -> (38551100 [C0], 38551101 [C12]) -> 38551102 -> 38551103 -> 38551104`.
The [complete released receipt](logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json)
records the verified submission. The
[completed delivery and cost record](logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/delivery_summary.json)
binds the closed transfer/local-continuation receipts, final aggregate and36
images. The formal36-combination summary is
`outputs/sequential_vaccination_transition/v2_restart_repair0_12_r1/summary.csv.gz`;
the figures are in `figures/tmp/sequential_vaccination_transition_v2_restart/`.
The only nonempty application stderr belongs to the three preserved failed
original computes, read and explained before local continuation. Old partial
previews remain separate. Do not repeat preparation, submission/release,
archive/download, local continuation or plotting for this completed run.
Automatic monitoring remains paused.

The optional chunk16 spot repair is deferred at the user's request. Final
synchronization and figures use the original accepted `v2_restart` chunk16
(`v6`, R0=5, deaths); existing results and images are retained. Resuming this
repair requires a later explicit user request.

The retained `v2_restart_repair16_spots_r1` implementation targets the visible
chunk-16 (`v6`, R0=5, deaths) NPI patch without changing the chunk0/12
chain. It recomputes the detected core plus one grid-cell halo: initial indices
44–66 and vaccine-budget indices13–36 (552 cells). Accepted B is byte-identical.
Wide neighbor policies are starts only; two stronger global searches, one
synchronous propagation pass and a fresh global audit rank candidates solely by
the death objective. A replacement must improve the fresh strict scaled death
score by more than `1e-10`; otherwise the original is retained. No smoothing or
visual selection is allowed. See the
[spot-repair contract](docs/SequentialRepair16Spots.md). Its isolated result can
enter final aggregation only through a later explicit mixed-result gate.
The complete released chain is
`38552244 -> 38552245[0-11] -> 38552246 -> 38552247[0-11] -> 38552248 -> 38552249[0-11] -> 38552250`.
All40 physical tasks, resources and dependencies passed acceptance; the separate
[release record](logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/submissions/release_existing_38552244.json)
documents Slurm's unexpanded array-parent `%a` sentinel and the one-time release.
The released preflight later failed before scientific work because the runner
compared absolute config/manifest arguments with relative path literals; all39
dependent tasks were cancelled without starting. No spot-repair result exists.
The failed chain remains preserved under the deferred repair's handoff.

The active `sequential_vaccination_transition/v2_restart` run uses the complete
accepted v2 source grid: 36 profile/R0/objective combinations, each with 101 by
101 coordinates (367,236 cells). B improves vaccination against the no-NPI
objective and passes an independent audit; C then improves transitional NPI
with B's vaccination fixed. Two propagation rounds, one polish round and at
most one conditional rescue retain unsmoothed policies and all warnings.
Strict replay, complete audit starts, zero numerical failures and scaled audit
gaps at most `1e-6` remain hard gates; finite search does not prove global optimality.

The independent `simple_run.py` entry point and
`config/experiments/sequential_vaccination_transition_v2_restart.json` use this
original scheduler chain, totaling 40 tasks; it is not the pair repair's final
acceptance route:

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

Outputs and logs belong under
`{outputs,logs}/sequential_vaccination_transition/v2_restart/`. Remote validation
and local hash/coverage verification must complete before the result-only plotter
writes 36 six-panel PNGs to
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Panels show eventual
burden, signed improvement over the original sequential comparator, NPI intensity,
vaccine contact preference, NPI contact preference and actual vaccine use.
Scales are shared within each objective; policies are never smoothed.

An explicitly requested partial preview can copy only combinations individually
confirmed `COMPLETED/0:0` while the remaining jobs continue. The separate
`partial_sync.py` client checks the selected result hashes, B/C audit records,
fixed vaccination and complete coordinates into
`{outputs,logs}/sequential_vaccination_transition/v2_restart_partial_p1/`.
Its dedicated plotter writes unsmoothed, clearly labelled partial figures to
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`.
This snapshot preserves warnings and does not replace the full-run gates or
the 36-figure final result; detailed search histories remain on the server.

The later `v2_restart_partial_p2` snapshot uses the same limited-preview rule
for the current mixed lineage: 33 successful original chunks plus the accepted
chunk-24 repair. `partial_mixed_sync.py` binds both manifests, both released
receipts and captured scheduler evidence, then verifies 34 complete 101-by-101
grids locally. After job38551101 completed, the independently hash-checked compact
chunk12 result added one unsmoothed `v6`, R0=2 cumulative-infections figure to
the same directory, producing a clearly labelled35/36 preview. This preserved
preview excludes chunk0 and does not replace the accepted full36 result and
figures described above. Detailed repair histories remain on the server.

The selected `v6`, R0=2 p2 presentation is under
`figures/plots/sequential_vaccination_transition_v6_r0_2/`. Its infection and
death heatmaps retain only original panels1/4/5: eventual burden, vaccine contact
preference and NPI contact preference. Vmin lines and preference scales are
unchanged; the death-burden scale is0–350 per100,000, matching this selected
grid's actual maximum344.67 rather than p2's all-parameter maximum1155.95.
The two receipt-bound p2 source PNGs and their plotters remain at their original
paths for source verification.
Two accompanying time examples use the saved policies at initial screening15%
and vaccine budget10%. Vaccination runs300–400 under initial NPI. At400,
transitional NPI begins immediately, with one introduction of10 infections per
100,000 proportional to remaining susceptible population by age. It transfers
susceptible mass to infection-age-zero cohorts, retaining population, prior
cohorts and vaccine protection. Both cases withdraw NPI at800 and end observation
at1000; those prescribed times have no final-state requirement. There is no
post-vaccination wait or seed at withdrawal. Vaccine efficacy is immediately90%.
See the [reproduction guide](docs/ReproducibleWorkflow.md#selected-v6r02-sequential-presentation).

Four additional figures in the same folder use the suffixes
`_rebound_comparison.png` and `_time_evolution_comparison.png`, preserving the
original four images. Each comparison heatmap stacks direct withdrawal above
vaccination only in a left column, followed by three larger panels in one row:
vaccination plus transitional NPI and the two saved allocation preferences.
The first large panel labels the shared vaccine-budget y-axis. Wider gaps after
each colorbar label keep it visually associated with its own panel;
compact top and bottom margins keep the canvas close to the labels. The first
two outcomes come from accepted zero-budget B and
coordinate-specific B results. The time comparisons withdraw directly at300 or
vaccinate300–400 and withdraw at400, alongside the original sequential path;
all three receive10 infections per100,000 at400 and are observed through1000.
The time legend uses two rows and three columns across the main and allocation
panels. Both controls are gray: direct withdrawal uses a standard thin dotted line and vaccination-only
is dashed, with complete equal-length dash samples in the legend.
The comparison widths exactly match their original PNGs:2845 pixels for heatmaps,
3907 for infection time curves and3964 for death time curves. Their data and
analysis owners are `sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/`.

The comparison plotter's `--budget-slices-only` option uses the accepted grids
to add two `_rebound_comparison_budget_slices.png` figures in the same folder.
The two controls stack at left. The larger combined-outcome heatmap spans
both rows in the middle. At right, the $B=0,10,20$ slices sit centered above
the two allocation heatmaps. The 2845 × 953 pixel canvas at 240 DPI matches
the width of the original comparison. Each slice uses the 101 saved grid
points. The legend labels open circles $U_{\mathrm{crit}}(B)$, the initial
screening intensity where budget $B$ meets the vaccine-only withdrawal
threshold. The $B=0$ circle uses the right endpoint of the initial
zero-requirement segment.

The user-authorized restart replaces the unsubmitted sequential v1 orchestration.
Its source recipe, numerical kernels and historical calibration evidence remain
preserved; its packed48/resource-release procedure is retired. Existing joint
results and previews remain unchanged. Submission IDs and completion are reported
from actual scheduler receipts, not inferred from implementation or test success.
See the [sequential experiment guide](experiments/sequential_vaccination_transition/README.md)
and [submission policy](docs/ServerSubmissionPolicy.md).

## Vaccination and transitional-NPI time examples

The two intervention examples use the accepted `run_day200` vaccination data
and `run_withdraw550_day700` NPI data from `experiments.screening_transition_examples`,
at `v6`, R0=3 and initial population-weighted screening 25%.
Both use the exact vaccine and NPI allocations behind the source figures, without
reoptimization. Vaccination starts on day200, is delivered over60 days with the
original NPI retained, and is followed by withdrawal on day260. The other path
switches to transitional NPI on day200, then withdraws on the user-selected day550.
Infection-age histories continue without resets or new seeds. A policy switch
replaces the effective infectious-duration profile for all current cohorts.
Vaccination CSV/eight-age NPZ curves and baseline metadata/validation belong under
`outputs/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/`; execution records use
the matching root `logs/` owner. The result-only command
`analysis_pipeline.scripts.plot_screening_transition_cumulative_windows` adds two figures
to `figures/plots/vaccination_and_transitional_npi_screening_v6_c/` and records
their hashes under `analysis_pipeline/logs/screening_transition_examples/`.
The earlier30-day, terminal-separated examples remain under `v6_r0_3_initial25/`.
`experiments.screening_transition_examples.check_withdraw500` separately checks
the earlier transitional-NPI withdrawal on day500. It saves its comparison
under `outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/`
while preserving the day700 baseline. The current NPI data are under
`outputs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700/`.
Each current time figure shows cumulative infections on a linear time
axis: vaccination through day400, transitional NPI through day700 and direct
withdrawal through day500. Each has a separate age-allocation bar panel below
the time curve: vaccine
coverage, transitional screening or initial screening, respectively. The three
figures match the source folder's1344-by-1152-pixel,720-dpi single-figure canvas. Bars use
the recorded fractions in percent, without normalization to sum100%.
These are display/window
endpoints, not claimed asymptotic final states. Vaccine protection still starts
immediately at the configured90% efficacy; no vaccine-effect delay is modeled.
The curated directory retains its nine original strategy figures plus the three
current cumulative time curves, with thicker lines and phase legends. Only six
superseded time-evolution versions are kept in the cumulative-window analysis
log owner's `retired_figures/` directory; non-time-evolution figures stay in place.
The direct-withdrawal reference is computed first by
`experiments.screening_transition_examples.run_direct_withdraw200_day700`:
same initial NPI through200, then no vaccination or transitional NPI through700.
Its accepted CSV/NPZ data are under
`outputs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700/`.
`analysis_pipeline.scripts.plot_screening_direct_withdrawal` validates those
saved data before adding the third time curve in the same curated directory.
The direct-withdrawal display and derived curve CSV stop at500; the accepted
simulation through700 remains intact.
See the [reproduction commands](docs/ReproducibleWorkflow.md#vaccination-and-transitional-npi-time-examples).
