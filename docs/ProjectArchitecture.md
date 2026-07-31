# Project Architecture

This opening section records the repository as it exists now. The project is at
the data-preprocessing, model/function-testing, and notebook-analysis stage;
formal experiments have not yet been implemented.

## Current research flow

```mermaid
flowchart LR
    Src["src reusable scientific code"] --> Tests["tests function and model checks"]
    Src --> Notebooks["notebooks parameter exploration"]
    Tests --> Experiments["experiments formal runs"]
    Notebooks --> Experiments
```

Pytest is the active software-validation layer. Small scientific runs, when
needed, use explicitly named parameters in the normal notebook or experiment
workflow; the project has no independent smoke-test layer.

## Current data flow

```mermaid
flowchart LR
    AgeInputAcquisition["pinned Prem/WPP acquisition"] --> PremRaw["Prem 152-region setting contact workbooks"]
    AgeInputAcquisition --> WPPRaw["WPP 2019 age population workbook"]
    PremRaw --> AgePreprocessing["age-region preprocessing"]
    WPPRaw --> AgePreprocessing
    AgePreprocessing --> AgeComplete["v3 complete.npz: 150 regions x published-derived/reciprocal x 4 settings x 8 ages"]
    AgeComplete --> AgeValidation["age-region validation receipt"]
    AgeValidation --> AgeSmoke["smoke.npz: China and Mozambique"]
    AgeComplete --> Loader
    AgeSmoke --> Loader
    IFRAcquisition["pinned Levin 2020 XML acquisition"] --> IFRRaw["source XML and provenance"]
    IFRRaw --> IFRPreprocessing["integer-age and WPP five-year IFR curves"]
    IFRPreprocessing --> IFRValidation["IFR validation receipt"]
    LifeAcquisition["WHO + Taiwan MOI + Hong Kong C&SD 2019 life tables"] --> LifeRaw["JSON, XLSX, PDF, and provenance"]
    LifeRaw --> LifePreprocessing["country anchors + 18 source-age + 8 model-age YLL weights"]
    WPPRaw --> LifePreprocessing
    IFRPreprocessing --> LifePreprocessing
    LifePreprocessing --> LifeValidation["life expectancy/YLL validation receipt"]
```

The retained workflow implementation is `workflow/rules/data.smk`. It builds
and validates the Prem/WPP age-region catalogue, Levin IFR curves, and
life-expectancy/YLL weights, then
derives and validates the age-region smoke product. Live acquisition is not
scheduled by Snakemake. The retired city/province spatial-contact raw and
processed assets, acquisition/preprocessing code, configurations, workflow
snapshot, and focused tests are preserved locally under
`archive/spatial_contacts_20260731/`.
The retired residence-density, double-sided contact, and left-sided contact
closure implementations, tests, and dependent validation notebooks are
preserved under `archive/retired_closure_strategies_20260801/` and are not part
of the active import or test surface.

## Current code ownership

- `src/models/` contains stateful epidemic dynamics, contact construction,
  intervention parameterization, and application of already selected controls.
  `src.models` exports the open baseline `nm_sir` plus exactly two active NPI
  models:
  - `_mixins/age_region_contacts.py` prepares one country's age groups from the
    four Prem setting matrices in the fixed order `home`, `school`, `work`,
    `other`; its dimension follows the validated input (eight groups in active
    v3 and sixteen in legacy v2). Each model instance selects one region.
    `_mixins/closure_age_region.py` then applies a four-setting vector within
    that region through \(M(c)=\sum_s(1-c_s)M^{(s)}\); the public model is
    `nm_sir_age_region_closure` in `sir_age_region_closure_model.py`.
  - `_mixins/screening.py` implements continuous group-specific screening and
    effective isolation. The public `nm_sir_age_region_screening` class lives in
    `sir_age_region_screening_model.py` and reuses the same Prem age inputs. For
    screening rates \(\nu_i\) and the unit-intensity `srv_screening_unit`
    \(\Psi_{\mathrm{screen},i}^{(1)}(\tau)\), it constructs
    \(\Psi_{\mathrm{screen},i}(\tau)=[\Psi_{\mathrm{screen},i}^{(1)}(\tau)]^{\nu_i}\)
    and replaces the active
    removal survival by
    \(\Psi_{\mathrm{rem},i}\Psi_{\mathrm{screen},i}\). It therefore changes
    `effective_infectiousness` while preserving contacts and the biological
    infection hazard. Live rates may be changed only before the first simulation
    step; calendar-time changes for existing infection cohorts need a different
    history model. Population-weighted capacity constraints such as
    \(p^\mathsf{T}\nu=T\) remain in external optimization problems.
  The generic `nm_sir` and its contact-input helpers do not expose an NPI.
  Optimization problems and experiments call one of the two retained
  parameter mappings directly. Time-stepped live simulations use the retained
  model's explicit setting-closure or screening setter.
- `src/final_state/` owns model-independent terminal-state prediction across
  arbitrary terminal-separated phases, explicit `EpidemicState` snapshots,
  immutable per-phase `FinalStateParameters`, weighted terminal summaries, and
  Torch differentiation. Predictors receive state plus an ordered parameter
  sequence rather than a model object. The explicit
  `predict_zero_memory_final_state` and
  `predict_zero_memory_final_state_sequence` wrappers are for fresh epidemics
  and genuinely terminal-separated phases; they replace every supplied
  `memory_term` by a backend-compatible zero vector while reusing the generic
  fixed-point solver. They do not change the non-Markovian model itself.
  `EpidemicState` contains only the population state carried between phases:
  `total`, `susceptible`, and `removed`. `FinalStateParameters` contains the
  complete phase-specific transmission environment: `transmission_matrix`,
  `effective_infectiousness`, and `memory_term`. An NPI transformation may
  replace any of these three parameters; it is not restricted to changing the
  transmission matrix.
- `src/age_region_closure/` adapts the four-setting age-region model to the
  generic final-state layer. It constructs arbitrary ordered phase sequences,
  selects cumulative or phase-increment terminal targets at any phase, and
  builds a four-variable `OptimizationProblem` with an optional setting-cost
  budget. It does not select or run a numerical solver; experiments pass the
  returned problem to `src/optimizers/`.
- `src/screening/` is the external exact prediction and optimization layer for
  age-group screening allocation. For an open infectiousness kernel
  \(B_{\tau i}\), unit screening survival \(U_{\tau i}\), and group rate
  \(\nu_i\), it evaluates

  \[
  \lambda_i(\nu_i)
  =-\sum_\tau\log\left(1-B_{\tau i}U_{\tau i}^{\nu_i}\right)
  \]

  directly in NumPy or Torch. This terminal-state path is stateless and does
  not construct `lambda_arr`; `lambda_arr` remains a live-history quantity in
  the stateful model. `calculations.py` replaces only
  `FinalStateParameters.effective_infectiousness`, builds arbitrary ordered
  screening/reopening phases, and always calls the zero-memory predictor.
  `problems.py` builds solver-independent first- or later-terminal objectives
  under either \(p^\mathsf{T}\nu=T\) or \(p^\mathsf{T}\nu\le T\), with optional
  operational rate caps and opt-in exact Torch gradients. Numerical solvers
  remain in `src/optimizers/`; no interpolation table is used by this exact
  path.
- `src/prevaccination/` is the feature package for pre-vaccination work.
  `calculations.py` contains stateless susceptible-state, feasible-coverage,
  weighted-coverage, and post-vaccination reproduction-number calculations;
  `problems.py` constructs the two pre-vaccination objectives and constraints.
  Neither file executes a numerical solver.
- `src/optimizers/` owns the optimizer-independent problem specification and the
  single- and multi-start numerical backends. Its SciPy backend calls
  `scipy.optimize.minimize`; `irprop_plus.py` provides a NumPy implementation
  of objective-conditioned iRprop+ for gradient-providing problems with optional
  box bounds. The iRprop+ backend rejects general equality and inequality
  constraints, projects outward boundary directions to zero, and returns the
  best evaluated point. Optimizer code has no knowledge of models, final states,
  closure, vaccination, or R0.
  `minimize_multistart` accepts an injected `optimizer(problem, **kwargs)`
  callable, so a study-specific algorithm does not depend on SciPy. A custom
  result needs only `solution` and `success`; `message` is optional. The caller
  must explicitly supply either the SciPy backend or a project-specific
  optimizer, so `multistart.py` does not select a backend.
- `src/epidemiology/` contains stateless survival, generation-interval,
  transmission, immunity, allocation, final-size, growth, and calibration APIs.
- `src/data_loaders/` retains legacy spatial-workbook loaders but the active
  input chain uses its age-region loader, which validates
  the pickle-free NPZ plus same-stem metadata contract and selects one region by
  M49 code, canonical name, or Prem source name. The age-region dataset retains
  both the published and population-reciprocal contact-rate variants; selection
  defaults explicitly to `reciprocal` and can be overridden with
  `contact_variant="published"` for sensitivity analysis.
- `src/support/` is the shared, domain-independent support package:
  `numerics.py` contains deterministic scalar solvers, while `utilities.py`
  contains small collection, integer-splitting, and history-index helpers.
- `data_pipeline/acquisition/` contains three active external-source entry points.
  `acquire_age_region_inputs.py` restores the fixed Prem 2017 S1 Dataset
  ZIP and WPP 2019 POP/7-1 workbook used by the age-region chain. It extracts
  only the ten required Prem workbooks, verifies all eleven inputs against
  pinned SHA-256 values, preserves retrieval receipts, and refuses to overwrite
  an existing raw dataset. The retired UN single-workbook URL is attempted
  before a byte-preserving archived snapshot and a commit-pinned fallback in
  the Prem author repository; the current 723 MB UN WPP2019 archive remains the
  canonical source location recorded in provenance.
  `acquire_infection_fatality_rate.py` retrieves the pinned Levin 2020 full-text
  XML from Europe PMC and validates its hash, identifiers, title, formula, and
  reported age range before atomic publication.
  `acquire_life_expectancy.py` retrieves canonical-content-pinned WHO 2019
  both-sex life tables plus byte-pinned official Taiwan and Hong Kong fallbacks.
  It validates source structure and publishes all four files atomically.
- `data_assets/raw/` contains only the active Prem contact, WPP population,
  Levin IFR, and life-table source datasets. Acquisition refuses to overwrite
  them silently.
- `tests/` contains fast synthetic pytest checks; `notebooks/` is reserved for
  exploratory parameter work.
- Validation notebooks that imported the three retired closure models are
  archived with those models under
  `archive/retired_closure_strategies_20260801/notebooks/validation/`.
- `notebooks/validation/20260722_china_age_region_closure_slices.py` validates
  the four-setting China age model on three pairwise `101 x 101` planes. Home
  closure and one of school, work, or other closure are fixed at zero while the
  remaining two coordinates vary; every controlled first phase is followed by
  a fully reopened phase. The three second-final heatmaps share one color scale,
  and their grids and minima are written under
  `notebooks/outputs/china_age_region_closure_slices/`.
- `notebooks/validation/20260729_us_age_region_closure_direct.py` uses the
  current eight-age-group United States catalogue to optimize school and other
  closure while home and work closure remain zero. Original, globally oriented
  DIRECT searches the two-dimensional box against the external two-phase
  cumulative second-final objective. An independent `101 x 101` grid checks the
  returned value and supplies the heatmap; the optimization audit, grid, and
  figure are written under
  `notebooks/outputs/us_age_region_closure_direct/`.
- `notebooks/validation/20260729_us_age_region_fixed_contact_budget_grid.py`
  keeps home open and fixes the population-weighted contact reduction allocated
  across school, work, and other. On a `51 x 51` baseline-R0 and budget grid it
  independently minimizes first-final and cumulative reopened second-final
  burden, cross-evaluates both policies, and measures the share of the fixed
  contact-reduction budget reassigned between them. A separate two-panel
  difference figure subtracts each second-opt outcome heatmap from the matching
  first-opt heatmap. Exact elimination reduces
  each equality-constrained policy problem to a two-dimensional polygon; SHGO
  with derivative-free COBYQA polishing is the primary search and an exactly
  feasible capped-simplex DIRECT map is the failure fallback. Four outcome
  heatmaps, the policy-difference and outcome-difference heatmaps, representative
  baseline-R0 budget-response curves, policies, solver audits, and arrays are written under
  `notebooks/outputs/us_age_region_fixed_contact_budget_grid/`.
- `notebooks/validation/20260730_us_age_region_first_opt_buffer_vaccination.py`
  consumes that archived `51 x 51` first-opt grid without rerunning closure
  optimization. It recomputes the eight age-specific first-wave and fully
  reopened terminal states, then uses deterministic multistart SLSQP to find
  the best validated population-weighted, susceptible-targeted vaccine coverage
  equivalent whose reopened spectral radius satisfies `R_eff <= 1` at every
  grid cell. This is an empirically stable candidate, not a certified global
  optimum. Separately, every archived R0-budget cell starts a three-phase,
  no-vaccine counterfactual: the stored first-opt closure reaches its terminal
  state, a new unconstrained school/work/other buffer closure reaches a second
  terminal state, and the buffer is then completely removed to reach the final
  reopened state. Home remains open. A deterministic hybrid candidate search
  uses box starts, threshold rays, neighboring-grid warm starts, and local
  polishing, but every candidate is selected by the original cumulative final
  state after buffer removal. The buffer total is a derived contact-volume-
  weighted quantity rather than a constraint. The hybrid candidate search also
  includes a deterministic 64-point Sobol design over the three-dimensional
  box. Because the objective may have a
  near-flat valley, the strict best validated candidate and the near-optimal
  buffer-total range are both reported; neither is presented as a certified
  unique global optimum. The output includes `51 x 51` heatmaps for the buffer
  total, its three-setting allocation, the buffer terminal state, and the final
  state after buffer removal, together with age-specific tables, solver audits,
  vaccine allocations, and compressed arrays under
  `notebooks/outputs/us_age_region_first_opt_buffer_vaccination/`.
- `notebooks/validation/20260729_us_age_region_fixed_contact_budget_deaths.py`
  keeps the same United States eight-age-group contact-budget experiment but
  changes the external objectives to expected COVID-19 deaths. Pre-vaccine
  age-specific IFRs follow the Levin et al. (2020) age meta-regression and are
  population-weighted from the local WPP 2015 five-year populations into the
  model's eight groups. On an exploratory `21 x 21` baseline-R0 and budget grid,
  it compares policies minimizing first-wave deaths and cumulative deaths after
  full reopening, cross-evaluates mortality and infection burden, and exports
  IFR provenance, policies, solver audits, arrays, closure heatmaps, and death
  heatmaps under
  `notebooks/outputs/us_age_region_fixed_contact_budget_deaths/`.
- `notebooks/validation/20260731_us_age_region_three_strategy_two_npi_objectives.py`
  is the unified United States policy-path comparison. It keeps the
  transmission model at eight age groups while representing screening with
  four paired policy bands (`0-19`, `20-39`, `40-59`, and `60+`); closure keeps
  home open and controls school, work, and other. A generic capped-simplex map
  applies an exact NPI-specific normalized resource equality to either the
  three-dimensional closure space or four-dimensional screening space. For
  cumulative infections, expected deaths, and undiscounted expected YLL, the
  notebook compares a path-aware fixed-budget NPI followed by direct reopening,
  a first-wave-optimal NPI followed by minimum susceptible-targeted
  vaccination to `R_eff <= 1`, and a first-wave-optimal NPI followed by an
  unconstrained same-family buffer and complete reopening. Death and YLL
  weights are evaluated on WPP five-year ages before aggregation to the eight
  model groups; YLL uses the United States 2019 period-life-table anchors.
  Cached age-specific states support objective cross-evaluation without
  rerunning the model. The full experiment uses a `50 x 50` grid with normalized
  NPI total on the horizontal axis (`0` to `1`) and baseline R0 on the vertical
  axis (`1.1` to `10`). For every NPI and
  objective pair, it writes the four first-opt/second-opt fixed-grid figures
  and the seven vaccination/buffer diagnostic figures used by the two reference
  notebooks, together with tidy policy, downstream-action, outcome, optimizer,
  and age-specific audits plus compressed arrays. Results are written under
  `notebooks/outputs/us_age_region_three_strategy_two_npi_objectives/`;
  optional quick-run artifacts use its `quick/` subdirectory. Long full runs may be
  split deterministically by NPI and objective with `ASWD_NPI_FILTER`,
  `ASWD_OBJECTIVE_FILTER`, and `ASWD_SHARD_NAME`. The former six-way shard merger
  has been retired to
  `archive/scripts_20260801/merge_unified_npi_shards.py`; there is no active
  repository-level `scripts/` layer. Closure and screening NPI totals remain
  within-family normalizations and are not interpreted as cross-mechanism cost
  equivalences.
- `notebooks/validation/20260727_synthetic_two_group_screening_grid.py` is the
  exact two-group screening-allocation diagnostic. It evaluates the full
  `101 x 101` landscape in both screening-intensity and groupwise
  `lambda_eff`-reduction coordinates. Across a grid of identical
  population-weighted screening totals, it separately minimizes first- and
  second-final burden on the exact feasible line, cross-evaluates both policies,
  and compares them with uniform allocation. It also extracts a regret-limited
  near-optimal valley after complete reopening. Bidirectional profile
  refinement, descriptive relationship fits, mechanistic diagnostics, and
  secondary optimization identify minimum-intensity, allocation-fair, and
  outcome-fair representatives. Grids, fixed-total comparisons, optimizer
  audits, fitted relations, representative policies, diagnostics, and figures
  are written under
  `notebooks/outputs/synthetic_two_group_screening_valley/`.
- `notebooks/validation/20260727_china_sixteen_age_group_screening_valley.py`
  extends the exact two-phase screening workflow to the China 2015 population
  and reciprocal Prem contact inputs with 16 age groups. Scrambled Sobol
  prescreening and multistart local refinement locate a best-found policy;
  canonical-objective radial boundary tracing samples its epsilon-near-optimal set without a
  16-dimensional grid. PCA, held-out affine diagnostics, and targeted
  constrained searches characterize that set and select minimum-intensity and
  fairness-oriented representatives. Auditable tables, arrays, diagnostics,
  and plots are written under
  `notebooks/outputs/china_sixteen_age_group_screening_valley/`.

The active model-to-objective boundary is:

```mermaid
flowchart LR
    Model["src/models state and NPI parameterization"] --> State["explicit EpidemicState"]
    Model --> OpenParameters["open FinalStateParameters: T, effective infectiousness, memory"]
    OpenParameters --> AgeRegionClosure["age_region_closure: scale home, school, work, other"]
    OpenParameters --> AgeRegionScreening["age_region_screening: shorten active removal survival"]
    AgeRegionClosure --> ControlledParameters["controlled FinalStateParameters: any phase parameter may change"]
    AgeRegionScreening --> ControlledParameters
    ControlledParameters --> PhaseSequence["ordered phase parameters"]
    OpenParameters --> ReopenedParameters["reopened parameters: open T and effective infectiousness, zero memory"]
    ReopenedParameters --> PhaseSequence
    State --> Prediction["generic final-state sequence prediction and gradient"]
    PhaseSequence --> Prediction
    Prevaccination["src/prevaccination calculations and problem construction"] --> Model
    Prevaccination --> Problem["explicit scientific optimization problem"]
    Prediction --> Problem
    Problem --> Optimizer["src/optimizers numerical backend"]
```

Both retained Prem contact variants are per-person, per-day contact-rate
matrices. The age-region mixin therefore converts the explicitly selected
matrix internally as `contacts_ij = M_ij / p_j`, so the existing core operation
`totmat = k * contacts * populations[None, :]` gives exactly `totmat = k * M`.
This compatibility conversion prevents a second, erroneous population weight;
users should inspect `contact_rates`, not the internal legacy `contacts` kernel,
when plotting the selected age-contact rates.

For terminal-separated phases, reaching a terminal state updates only the next
`EpidemicState`: `susceptible = total - terminal_cumulative` and
`removed = terminal_cumulative`. Infection-age memory is a phase parameter, not
part of that carried population state. Because a genuinely terminal separation
contains no surviving infections from the preceding phase, every subsequent
reopening phase must use `memory_term = 0`. Reopening otherwise reuses the open
baseline `transmission_matrix` and `effective_infectiousness`; it must not reuse
the controlled matrix, a controlled infectiousness value, or the first phase's
memory term. With zero infection and zero memory, a system does not restart by
itself. The final-size sequence deliberately reports a later non-trivial wave as
the major-outbreak branch conditional on an arbitrarily small reintroduction.
At the exact reopening threshold this branch is non-smooth and its implicit
Jacobian is singular, so age-region optimization leaves gradients disabled by
default; callers opt in only away from the threshold or use a derivative-free
backend near it.

## Age-region input preprocessing

`python -m data_pipeline.acquisition.acquire_age_region_inputs` is the manual
raw-data entry point, and `snakemake age_region_preprocessing` is the public
processing entry point for the Prem/WPP chain. Acquisition preserves source
files unchanged; all year selection and transformations start in preprocessing.
The builder detects both raw contact layouts independently: part 1 sheets contain
an `X1`--`X16` header row, while part 2 sheets are numeric `16 x 16` matrices.
The published `all_locations` matrix is used only to validate
`home + school + work + other` and is not stored as a fifth setting. Raw Prem
matrices and WPP populations are first aligned at the source's sixteen age
groups. Active v3 then pairs adjacent groups into
`0-9`, `10-19`, ..., `60-69`, and `70+`. For source groups \(i,j\), output
groups \(A,B\), population counts \(N_i\), and per-person rates \(C_{ij}\), it
aggregates contact flows rather than matrix cells:

\[
N_A=\sum_{i\in A}N_i, \qquad
C^{(8)}_{AB}=\frac{\sum_{i\in A,j\in B}N_iC^{(16)}_{ij}}{N_A}.
\]

This preserves total directed contact flow separately for `home`, `school`,
`work`, and `other`. The resulting published-derived eight-group matrices are
stored as `contact_rates_published_by_setting`. Preprocessing then derives a
separate, model-consistent population-reciprocal version. For directed flows
\(F_{ij}=N_iC_{ij}\), the correction is

\[
F^* = \frac{F+F^\mathsf{T}}{2}, \qquad
C^*_{ij}=\frac{F^*_{ij}}{N_i}.
\]

Thus \(N_iC^*_{ij}=N_jC^*_{ji}\). This is not numerical matrix
symmetrization: neither `C.T + C` nor `(C + C.T) / 2` is used. Because the
operation is applied independently to `home`, `school`, `work`, and `other`,
any setting-weighted closure combination remains reciprocal. The transformation
uses the same WPP 2019 population counts for reference year 2015 that accompany
the processed matrices. It is an explicit arithmetic-flow symmetrization, not a
unique reconstruction of the original contact process or a full demographic
projection; those alternatives would require a defensible source-demography
contract. The published variant therefore remains a first-class input for
sensitivity analysis.

Population counts use the WPP 2019 estimate for 2015. WPP groups from `75-79`
through `100+` are first combined as Prem's `75+`; adjacent Prem groups are
then paired into the eight active output groups, ending in `70+`. Values are
converted from thousands to persons. Explicit
aliases reconcile historical names and Excel-truncated sheet names. The
supplied WPP workbook has no matching age rows for Andorra or Monaco, so those
two exclusions are recorded instead of imputed: complete contains 150 regions,
and smoke contains China plus Mozambique.

The active versioned processed contract lives under
`data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/`. Version
3 uses eight age groups; v2 remains the compatible sixteen-group robustness
contract, and v1 is the historical published-only contract. Version 3 uses
pickle-free NPZ files, same-stem metadata, raw-file SHA-256 hashes, aggregation
provenance, reciprocity diagnostics, and validation receipts. Both contact arrays
follow `(region, setting, participant_age, contacted_person_age)`. A model
instance selects one region and one contact variant; countries are not
concatenated into an artificial block-diagonal epidemic system. Although the
public control is four-dimensional, formal studies must justify a freely
reducible home setting, fix its bound, add a defensible cost, or model
compensating home contacts explicitly.

- `reports/` contains human-authored progress reports. Runtime logs never live
  there; active data logs are under `data_pipeline/logs/`.
- `archive/` is historical reference, not an import source or active workflow
  layer.
- `README.md` and `README.zh-CN.md` are the complete current-project entry
  points. This file retains the detailed current architecture;
  `docs/ProjectHistory.md` records material past decisions without becoming an
  active specification.
- `docs/DocumentationMaintenance.md` defines which records must change with each
  kind of repository update. `AGENTS.md` makes that matrix mandatory for Codex
  work.

Update this current-state section according to the documentation-maintenance
matrix whenever module ownership, data flow, experiment entry points, or task
scheduling changes.

## Superseded target-design notes

The material below records an earlier proposed full workflow. Paths referring
to `src/second_wave_dynamics`, `scripts/`, `validation/`, or removed rule files
are historical design notes, not descriptions of the current repository.

## Principle

The project keeps the epidemic model implementation as durable scientific code.
Every reproducible scientific run is defined once as an experiment module and
is exercised through explicitly named parameter sets. Small validation runs,
preflight runs, and main runs share code and data-loading contracts while
keeping outputs independent inside the experiment-owned tree.

## Repository Layers

```mermaid
flowchart TD
    User["Researcher"] --> Workflow["Snakefile"]
    User --> Notebooks["notebooks exploratory Jupyter work"]
    User --> Tests["tests pytest software tests"]

    Workflow --> Config["config paths resources parameters"]
    Workflow --> Rules["workflow/rules data experiments figures qc reports provenance"]
    Rules --> DataLogs["data_pipeline/logs"]
    Rules --> ExperimentLogs["experiments/logs"]
    Rules --> ExperimentOutputs["experiments/outputs"]

    Config --> ExperimentConfig["one experiment config with named parameter sets"]
    Rules --> ExpRunner["experiment entry point shared by all parameter sets"]

    ExpRunner --> Runtime["second_wave_dynamics.runtime reusable execution helpers"]

    Runtime --> FormalExperiments["second_wave_dynamics.experiments formal experiment modules"]

    ExperimentConfig --> ExpRunner
    FormalExperiments --> Models["second_wave_dynamics.models model logic"]
    Tests --> Models

    Acquisition["Prem/WPP, Levin, WHO, Taiwan MOI, and Hong Kong C&SD acquisition"] --> RawData["age contacts, population, IFR, and life-table raw data"]
    RawData --> Preprocessing["active data_pipeline/preprocessing builders"]
    Preprocessing --> AgeData["age-region complete and smoke NPZ catalogues"]
    Preprocessing --> IFRData["integer-age and WPP five-year IFR CSVs"]
    Preprocessing --> LifeData["country life-expectancy and YLL-weight CSVs"]
    AgeData --> DataValidation["age validation receipts"]
    IFRData --> IFRValidation["IFR validation receipt"]
    LifeData --> LifeValidation["life expectancy/YLL validation receipt"]
    AgeData --> Loader["src.data_loaders age-region loader"]
    Loader --> FormalExperiments
```

## Code Ownership

- `src/models/` contains the stateful epidemic-model logic that should be
  preserved and evolved carefully.
- `src/epidemiology/` contains reusable, stateless survival distributions,
  transmission probabilities, generation intervals, immunity profiles,
  allocation helpers, final-size equations, growth transforms, and calibration
  routines. Model code may consume these functions, while state transitions
  and intervention controls remain in `src/models/`.
- `src/support/` contains shared domain-independent support code:
  `numerics.py` provides deterministic bounded numerical primitives, while
  `utilities.py` provides small collection, chunking, and history-index helpers.
- `experiments/` contains workflow-managed scientific experiment entry points,
  outputs, and logs. Reusable scientific logic remains under `src/`; the same
  implementation serves all explicitly named parameter sets.
- `src/second_wave_dynamics/runtime/` contains shared execution helpers for
  writing result tables, parameter snapshots, and run metadata.
- `data_pipeline/acquisition/` contains the pinned Prem/WPP, Levin, WHO,
  Taiwan, and Hong Kong source
  acquisition scripts. Live retrieval is deliberately not managed by
  Snakemake.
- `data_assets/raw/` is the acquisition landing area. Acquisition scripts
  write source data there, and local asset builders read their default inputs
  from the same root.
- `data_pipeline/preprocessing/` constructs the versioned Prem/WPP age-region
  catalogue, Levin IFR curves, and country/age YLL weights from raw acquisition
  outputs.
- `src/data_loaders/` validates the processed age-region NPZ schema, alignment,
  metadata, and numerical invariants before returning model arrays. Legacy
  spatial loaders remain in `src/`, outside the active data pipeline.
- `tests/` contains fast pytest checks for software correctness, including
  function-level tests for `src/epidemiology/` and interface-level tests for
  model code. Test logs are under `tests/logs/`.
- `notebooks/` contains exploratory Jupyter notebooks. Notebooks are allowed
  for thinking and inspection, but they are not workflow contracts. Their
  generated results and logs are under `notebooks/outputs/` and
  `notebooks/logs/`.

## Age, IFR, and life-expectancy input preprocessing flow

`snakemake preprocessing` is the aggregate public entry point for the active
age-region, IFR, and life-expectancy/YLL chains. `snakemake age_region_preprocessing` builds and
validates complete and smoke Prem/WPP NPZ catalogues. The complete profile has
150 regions, two contact variants, four settings, and eight age groups; the
smoke profile retains China and Mozambique. The IFR target generates and
validates both its integer-age and WPP-compatible five-year CSV contracts. The
life-expectancy target covers all 150 model regions with 148 WHO tables and
official Taiwan/Hong Kong fallbacks, then writes country anchors, 18 age-block
weights, eight model-age weights, metadata, and an independent validation
receipt. Hong Kong combines official male/female tables using equal-radix
survivors and total person-years. The open `85+` group explicitly uses `e_85`.

The retired city/province spatial-contact implementation and data are isolated
under `archive/spatial_contacts_20260731/` and are not scheduled by the root
Snakefile.

## Active Snakemake Flow

```mermaid
flowchart TD
    A1["Prem contacts + WPP population"] --> A2["age-region complete NPZ"]
    A2 --> A3["validate age complete"]
    A3 --> A4["age-region smoke NPZ"]
    A4 --> A5["validate age smoke"]
    I1["Levin source XML"] --> I2["integer-age + WPP five-year IFR CSVs"]
    I2 --> I3["validate IFR"]
    L1["WHO + Taiwan + Hong Kong life tables"] --> L2["country anchors + source/model-age YLL weights"]
    A2 --> L2
    I2 --> L2
    L2 --> L3["validate life expectancy/YLL"]
    A5 --> P["preprocessing target"]
    I3 --> P
    L3 --> P
```

At the current project stage, the root `Snakefile` includes only
`workflow/rules/data.smk`. Experiment, figure, report, provenance, and
other scheduling will be added when those stages have executable contracts; no
placeholder rules are loaded now.

## Validation and Exploration

Systematic convergence, sensitivity, pilot, and robustness calculations should
be represented as explicit experiment stages or parameter sets under
`config/experiments/`, then executed by Snakemake. One-off legacy scripts under
`validation/studies/` are not workflow contracts.

Software tests live under `tests/`. They should use small synthetic inputs and
verify model state updates and strategy parameterization separately from the
external final-state prediction, gradient, and optimization APIs.

Jupyter notebooks live under `notebooks/`. Use them for exploration, visual
inspection, and temporary analysis. Once notebook logic becomes reusable, move
the code into `src/`, move parameters into `config/`, and expose execution
through Snakemake.

## Artifact Roots

- `data_assets/processed/`: versioned, model-ready preprocessing products.
- `data_pipeline/logs/`: acquisition, preprocessing, and validation logs.
- `tests/logs/`: pytest logs.
- `notebooks/outputs/` and `notebooks/logs/`: exploratory results and notebook
  execution logs.
- `experiments/outputs/` and `experiments/logs/`: formal experiment results,
  per-run provenance, and execution or scheduler logs.

Repository-root `logs/` and `outputs/` directories are not part of the project
contract. The retired NBS review workbooks and spatial logs are preserved under
`archive/spatial_contacts_20260731/`.

Human-authored progress updates and supervisor-facing material belong under
`reports/`. This directory remains empty until a real report is needed;
generated workflow diagnostics do not belong there.

Each workflow stage writes logs only inside its owning domain. Add a new log
root only inside the corresponding domain when that stage is implemented.
