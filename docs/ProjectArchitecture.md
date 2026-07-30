# Project Architecture

This opening section records the repository as it exists now. The project is at
the data-preprocessing and model/function-testing stage; formal smoke runs and
experiments have not yet been implemented.

## Current research flow

```mermaid
flowchart LR
    Src["src reusable scientific code"] --> Tests["tests function and model checks"]
    Tests --> Notebooks["notebooks parameter exploration"]
    Notebooks --> Smoke["smoke_tests miniature parameters"]
    Smoke --> Experiments["experiments formal runs"]
```

The future smoke and formal experiment stages will use the same Snakefile and
scientific implementation, differing only in YAML parameters and output scope.
At present `smoke_tests/` and `experiments/` are peer-level placeholders; pytest
is the active model and function validation layer.

## Current data flow

```mermaid
flowchart LR
    PartitionAcquisition["Baidu partition and other model inputs"] --> ModelRaw["model-input raw snapshots"]
    ModelRaw --> Preprocessing["data_pipeline/preprocessing"]
    Preprocessing --> Complete["spatial complete.xlsx"]
    Complete --> Validation["data_pipeline/validation"]
    Validation --> Smoke["spatial smoke.xlsx"]
    Complete --> Loader["src/data_loaders"]
    Smoke --> Loader
    ProvinceAcquisition["Baidu 31-province acquisition"] --> ProvinceRaw["independent province raw snapshot"]
    NBSPopulationAcquisition["NBS table 2-5 acquisition"] --> NBSPopulationRaw["independent 2024 province population snapshot"]
    AgeInputAcquisition["manual pinned Prem/WPP acquisition"] --> PremRaw["Prem 152-region setting contact workbooks"]
    AgeInputAcquisition --> WPPRaw["WPP 2019 age population workbook"]
    PremRaw --> AgePreprocessing["age-region preprocessing"]
    WPPRaw --> AgePreprocessing
    AgePreprocessing --> AgeComplete["v3 complete.npz: 150 regions x published-derived/reciprocal x 4 settings x 8 ages"]
    AgeComplete --> AgeValidation["age-region validation receipt"]
    AgeValidation --> AgeSmoke["smoke.npz: China and Mozambique"]
    AgeComplete --> Loader
    AgeSmoke --> Loader
```

The retained workflow implementation is `workflow/rules/data.smk`. It builds
and validates the city and province spatial-mixing workbooks and the Prem/WPP
age-region catalogue, then derives and validates each smoke product. Acquisition
is not currently scheduled by Snakemake.

## Current code ownership

- `src/models/` contains stateful epidemic dynamics, contact construction,
  intervention parameterization, and application of already selected controls.
  The closure mechanisms expose separate, explicit APIs:
  - `_mixins/closure_residence.py` implements `ResidenceClosureMixin`; the
    public `nm_sir_residence_closure` class lives in
    `sir_residence_closure_model.py`. Its parameter-mapping method
    `calc_param_from_residence_closure_strategy` acts on activity-location
    effective density before reconstructing contacts,
    \(C(c)=R^\mathsf{T}\operatorname{diag}((1-c)\odot d)R\).
  - `_mixins/closure_contact.py` implements `ContactClosureMixin`; the public
    `nm_sir_contact_closure` class lives in `sir_contact_closure_model.py`. Its
    parameter-mapping method `calc_param_from_contact_closure_strategy` acts
    directly on a baseline contact matrix,
    \(C(c)=D(1-c)C_0D(1-c)\), where \(D(1-c)=\operatorname{diag}(1-c)\).
  - `_mixins/closure_contact_left.py` implements
    `LeftContactClosureMixin`; the public `nm_sir_left_contact_closure` class
    lives in `sir_left_contact_closure_model.py`. Its parameter-mapping method
    `calc_param_from_left_contact_closure_strategy` scales only the first
    matrix index,
    \(C(c)=D(1-c)C_0=(1-c)[:,\mathrm{None}]\odot C_0\).
  - `_mixins/age_region_contacts.py` prepares one country's age groups from the
    four Prem setting matrices in the fixed order `home`, `school`, `work`,
    `other`; its dimension follows the validated input (eight groups in active
    v3 and sixteen in legacy v2). `_mixins/closure_age_region.py` applies one four-vector through
    \(M(c)=\sum_s(1-c_s)M^{(s)}\); the public model is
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
  The residence model is therefore for activity-location controls. The two
  direct-contact models provide, respectively, double-sided pair scaling and
  left-sided row scaling for group-indexed controls. Because the left-sided
  transform is not invariant to matrix transposition, callers must verify what
  the first contact-matrix index represents before interpreting the strategy.
  Optimization problems and experiments call the relevant parameter-mapping
  method directly. Time-stepped live simulations instead use the corresponding
  explicit `set_*_closure` / `clear_*_closure` pair.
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
- `src/data_loaders/` validates processed workbook schemas, city alignment,
  matrix orientation, and numerical invariants. Its age-region loader validates
  the pickle-free NPZ plus same-stem metadata contract and selects one region by
  M49 code, canonical name, or Prem source name. The age-region dataset retains
  both the published and population-reciprocal contact-rate variants; selection
  defaults explicitly to `reciprocal` and can be overridden with
  `contact_variant="published"` for sensitivity analysis.
- `src/support/` is the shared, domain-independent support package:
  `numerics.py` contains deterministic scalar solvers, while `utilities.py`
  contains small collection, integer-splitting, and history-index helpers.
- `data_pipeline/acquisition/` contains the external-source entry points.
  `acquire_baidu_migration.py` owns the shared Baidu request, parsing,
  flattening, and monthly-run implementation;
  `acquire_baidu_province_migration.py` builds an isolated snapshot for all 31
  mainland province-level units with `api_dt=province`. This live acquisition
  is manual; its snapshot is consumed by the province-level spatial-mixing
  builder only after its path is pinned in configuration.
  `acquire_nbs_province_population.py` preserves China Statistical Yearbook
  2025 table 2-5 and publishes its verified 2024 transcription as a separate
  31-province population snapshot. It is joined to the province migration
  snapshot by six-digit code and does not replace the city-level population
  input. `acquire_age_region_inputs.py` restores the fixed Prem 2017 S1 Dataset
  ZIP and WPP 2019 POP/7-1 workbook used by the age-region chain. It extracts
  only the ten required Prem workbooks, verifies all eleven inputs against
  pinned SHA-256 values, preserves retrieval receipts, and refuses to overwrite
  an existing raw dataset. The retired UN single-workbook URL is attempted
  before a byte-preserving archived snapshot and a commit-pinned fallback in
  the Prem author repository; the current 723 MB UN WPP2019 archive remains the
  canonical source location recorded in provenance.
- `data_assets/raw/` is the acquisition landing area. Timestamped Baidu
  directories are independent snapshots and are not silently overwritten or
  mixed, because the upstream service may return different data on a later run.
- `tests/` contains fast synthetic pytest checks; `notebooks/` is reserved for
  exploratory parameter work.
- `notebooks/validation/20260716_complete_closure_r0_grid.{py,ipynb}` is the
  current 31-province exploratory closure grid. For each of the 10 R0 values
  and 10 population-weighted closure budgets, it explicitly snapshots model
  state, embeds each candidate closure matrix in complete phase parameters,
  constructs a solver-independent closure problem, and sends it to the generic
  SciPy backend from one uniform and four random feasible initial strategies. It then retains the
  successful run with the smallest independently evaluated objective. Its outputs live under
  `outputs/notebook_outputs/province_closure_r0_grid/`, including pair-level,
  province-level, and per-start results. The `.py` percent-format notebook and
  the `.ipynb` version contain the same clean cells.
- `notebooks/validation/20260719_two_province_closure_grid.{py,ipynb}` is a
  configurable two-province diagnostic. It conditions and renormalizes the
  selected 2 x 2 residence subsystem, recalibrates its open baseline to one
  target R0, and directly evaluates all `101 x 101` independent closure pairs
  without a budget constraint or optimizer. Its grid data, heatmap, and 3D
  surface are written under
  `outputs/notebook_outputs/two_province_closure_grid/`.
- `notebooks/validation/20260719_synthetic_two_province_contact_grid.{py,ipynb}`
  is the corresponding theoretical strong-mixing residence-closure diagnostic.
  It uses the real Guangdong and Shandong population and density inputs with the
  deliberately specified residence matrix `[[0.8, 0.4], [0.2, 0.6]]`. The
  percent-format validation evaluates the unconstrained `101 x 101` grid and
  runs box-aware iRprop+ once from `(1, 1)` using the same NumPy final-state
  objective. Its comparison tables, grids, heatmaps, and 3D surfaces live under
  `outputs/notebook_outputs/synthetic_two_province_contact_grid/`; the plots
  distinguish the grid minimum from the optimizer result.
- `notebooks/validation/20260721_synthetic_two_province_contact_closure_grid.py`
  is the controlled comparison using the identical two-province open baseline,
  R0 calibration, grid, optimizer, plots, and exports. Its only scientific
  change is the direct contact intervention
  `C(c) = D(1-c) C0 D(1-c)` supplied by `nm_sir_contact_closure`. Outputs are
  isolated under
  `outputs/notebook_outputs/synthetic_two_province_contact_closure_grid/`.
- `notebooks/validation/20260724_synthetic_two_province_left_contact_closure_grid.py`
  repeats that validation with the single-sided target-group transformation
  `C(c) = D(1-c) C0` supplied by `nm_sir_left_contact_closure`. It retains the
  same `101 x 101` grid, one iRprop+ start, plots, and table exports, with
  outputs isolated under
  `outputs/notebook_outputs/synthetic_two_province_left_contact_closure_grid/`.
- `notebooks/validation/20260722_china_age_region_closure_slices.py` validates
  the four-setting China age model on three pairwise `101 x 101` planes. Home
  closure and one of school, work, or other closure are fixed at zero while the
  remaining two coordinates vary; every controlled first phase is followed by
  a fully reopened phase. The three second-final heatmaps share one color scale,
  and their grids and minima are written under
  `outputs/notebook_outputs/china_age_region_closure_slices/`.
- `notebooks/validation/20260729_us_age_region_closure_direct.py` uses the
  current eight-age-group United States catalogue to optimize school and other
  closure while home and work closure remain zero. Original, globally oriented
  DIRECT searches the two-dimensional box against the external two-phase
  cumulative second-final objective. An independent `101 x 101` grid checks the
  returned value and supplies the heatmap; the optimization audit, grid, and
  figure are written under
  `outputs/notebook_outputs/us_age_region_closure_direct/`.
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
  `outputs/notebook_outputs/us_age_region_fixed_contact_budget_grid/`.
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
  `outputs/notebook_outputs/us_age_region_first_opt_buffer_vaccination/`.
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
  `outputs/notebook_outputs/us_age_region_fixed_contact_budget_deaths/`.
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
  `outputs/notebook_outputs/synthetic_two_group_screening_valley/`.
- `notebooks/validation/20260727_china_sixteen_age_group_screening_valley.py`
  extends the exact two-phase screening workflow to the China 2015 population
  and reciprocal Prem contact inputs with 16 age groups. Scrambled Sobol
  prescreening and multistart local refinement locate a best-found policy;
  canonical-objective radial boundary tracing samples its epsilon-near-optimal set without a
  16-dimensional grid. PCA, held-out affine diagnostics, and targeted
  constrained searches characterize that set and select minimum-intensity and
  fairness-oriented representatives. Auditable tables, arrays, diagnostics,
  and plots are written under
  `outputs/notebook_outputs/china_sixteen_age_group_screening_valley/`.

The active model-to-objective boundary is:

```mermaid
flowchart LR
    Model["src/models state and NPI parameterization"] --> State["explicit EpidemicState"]
    Model --> OpenParameters["open FinalStateParameters: T, effective infectiousness, memory"]
    OpenParameters --> ResidenceClosure["residence_closure: change activity-location density"]
    OpenParameters --> ContactClosure["contact_closure: D(1-c) C D(1-c)"]
    OpenParameters --> LeftContactClosure["left_contact_closure: D(1-c) C"]
    OpenParameters --> AgeRegionClosure["age_region_closure: scale home, school, work, other"]
    OpenParameters --> AgeRegionScreening["age_region_screening: shorten active removal survival"]
    OpenParameters --> OtherStrategy["one other NPI strategy transformation"]
    ResidenceClosure --> ControlledParameters["controlled FinalStateParameters: any phase parameter may change"]
    ContactClosure --> ControlledParameters
    LeftContactClosure --> ControlledParameters
    AgeRegionClosure --> ControlledParameters
    AgeRegionScreening --> ControlledParameters
    OtherStrategy --> ControlledParameters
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

- `reports/` is reserved for human-authored progress reports and remains empty
  until one is requested. Only `logs/data_pipeline/` is active now.
- `archive/` is historical reference, not an import source or active workflow
  layer.

Update this current-state section whenever module ownership, data flow,
experiment entry points, or task scheduling changes.

## Superseded target-design notes

The material below records an earlier proposed full workflow. Paths referring
to `src/second_wave_dynamics`, `scripts/`, `validation/`, or removed rule files
are historical design notes, not descriptions of the current repository.

## Principle

The project keeps the epidemic model implementation as durable scientific code.
Every reproducible scientific run is defined once as an experiment module and
is exercised through smoke, preflight, and main configurations. These stages
share code and data-loading contracts while keeping outputs independent.

## Repository Layers

```mermaid
flowchart TD
    User["Researcher"] --> Workflow["Snakefile"]
    User --> Notebooks["notebooks exploratory Jupyter work"]
    User --> Tests["tests pytest software tests"]

    Workflow --> Config["config paths resources parameters"]
    Workflow --> Rules["workflow/rules data experiments smoke_tests figures qc reports provenance"]
    Rules --> Logs["logs command records"]
    Rules --> Outputs["outputs generated products"]

    Config --> ExperimentConfig["one experiment config with smoke preflight main"]
    Rules --> ExpRunner["scripts/run_experiment.py shared by all experiment stages"]
    Rules --> InfraSmokeRunner["scripts/run_smoke_test.py infrastructure checks"]

    ExpRunner --> Runtime["second_wave_dynamics.runtime reusable execution helpers"]
    InfraSmokeRunner --> Runtime

    Runtime --> FormalExperiments["second_wave_dynamics.experiments formal experiment modules"]
    InfraSmokeRunner --> SmokeTests["validation/smoke_tests infrastructure checks"]

    ExperimentConfig --> ExpRunner
    FormalExperiments --> Models["second_wave_dynamics.models model logic"]
    SmokeTests --> Models
    Tests --> Models

    Acquisition["data_pipeline/acquisition web data acquisition scripts"] --> RawData["data_assets/raw source data"]
    RawData --> Preprocessing["data_pipeline/preprocessing spatial-mixing input builder"]
    Preprocessing --> CompleteData["complete.xlsx"]
    CompleteData --> DataValidation["validated complete receipt"]
    DataValidation --> SmokeData["population-ranked smoke.xlsx"]
    CompleteData --> Loader["src.data_loaders validated workbook loader"]
    SmokeData --> Loader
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
- `src/second_wave_dynamics/experiments/` contains workflow-managed scientific
  experiments. The same `execute(parameters, file_idx)` implementation serves
  smoke, preflight, and main runs.
- `src/second_wave_dynamics/runtime/` contains shared execution helpers for
  writing result tables, parameter snapshots, and run metadata.
- `data_pipeline/acquisition/` contains `acquire_baidu_migration.py`,
  `acquire_hongheiku_population.py`, and `acquire_amap_city_centers.py` for
  retrieving source data from external websites and APIs. These scripts are
  not yet managed by Snakemake.
- `data_assets/raw/` is the acquisition landing area. Acquisition scripts
  write source data there, and local asset builders read their default inputs
  from the same root.
- `data_pipeline/preprocessing/` constructs versioned, experiment-ready data
  assets from raw acquisition outputs. The direct-formula core is shared by
  complete and smoke profiles; it is not an independent experiment entry point.
- `src/data_loaders/` validates processed workbook schemas, city alignment,
  matrix orientation, and numerical invariants before returning model arrays.
- `validation/smoke_tests/` contains infrastructure-only checks such as
  `frametest`; experiment smoke tests do not duplicate scientific modules here.
- `validation/studies/` contains legacy diagnostics awaiting conversion into
  pytest checks, notebooks, or workflow-managed experiment stages.
- `tests/` contains fast pytest checks for software correctness, including
  function-level tests for `src/epidemiology/` and interface-level tests for
  model code.
- `notebooks/` contains exploratory Jupyter notebooks. Notebooks are allowed
  for thinking and inspection, but they are not workflow contracts.

## Spatial-mixing input preprocessing flow

`snakemake preprocessing` is the aggregate public entry point for both spatial
resolutions. `snakemake city_preprocessing` builds
`data_assets/processed/spatial_mixing_inputs/direct_formula/<version>/complete.xlsx`,
while `snakemake province_preprocessing` builds
`data_assets/processed/spatial_mixing_inputs/province_level/direct_formula/<version>/complete.xlsx`.
Each chain validates its complete workbook, derives a deterministic
population-ranked smoke subset, and validates `smoke.xlsx`. Smoke assets are
never produced by duplicate scientific implementations.

Both workbooks use identical `metadata`, `cities`, `residence`, `contacts`,
`observed_pairs`, `probability_checks`, and `source_coverage` sheets. Matrix
rows and columns are keyed by six-digit city codes and must match the ordered
`cities` registry. Population counts, normalized population weights, and
effective density are part of the same spatial-mixing input contract.
Experiments load either profile through `load_spatial_mixing_inputs`.

The province chain joins the 31-unit Baidu migration snapshot to the NBS 2024
year-end population table by six-digit province code. It reads `provincerank`
rather than the city pipeline's `cityrank`, preserves pair-specific observation
day counts, and does not impute missing days as zero. Province `v1` sets
effective density uniformly to one, so it is a migration-driven theoretical
baseline rather than a claim about empirical province contact density. The
workbook keeps the compatibility names `cities`, `city_code`, and
`city_name_model`; metadata records `spatial_unit_level=province_level_unit`.

## Active Snakemake Flow

```mermaid
flowchart TD
    C1["City raw assets"] --> C2["city complete.xlsx"]
    C2 --> C3["validate city complete"]
    C3 --> C4["derive city smoke.xlsx"]
    C4 --> C5["validate city smoke"]
    P1["Province Baidu + NBS raw assets"] --> P2["province complete.xlsx"]
    P2 --> P3["validate province complete"]
    P3 --> P4["derive province smoke.xlsx"]
    P4 --> P5["validate province smoke"]
    C5 --> A["preprocessing target"]
    P5 --> A
```

At the current project stage, the root `Snakefile` includes only
`workflow/rules/data.smk`. Experiment, figure, report, provenance, and
infrastructure-smoke scheduling will be added when those stages have executable
contracts; no placeholder rules are loaded now.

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

## Output Roots

- `data_assets/processed/`: versioned, model-ready preprocessing products.
- `outputs/notebook_outputs/`: exploratory notebook results.
- `outputs/figure_data/`: intermediate data used to construct figures.
- `outputs/experiment_outputs/` and `outputs/smoke_outputs/`: reserved output
  roots; they are not currently scheduled by the root `Snakefile`.
- `outputs/nbs_province_population_*/`: review workbooks for acquired NBS data.

Human-authored progress updates and supervisor-facing material belong under
`reports/`. This directory remains empty until a real report is needed;
generated workflow diagnostics do not belong there.

Logs for active workflow stages live under `logs/`. At the current project
stage, only `logs/data_pipeline/` is used for data acquisition, cleaning, and
derived-data build logs. Add new log roots only when their corresponding
workflow stages are implemented.
