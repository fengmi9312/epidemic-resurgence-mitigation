# Research Workflow Architecture

This repository is being organized as a reproducible research workflow for
second-wave epidemic dynamics.

The central rule is simple: preserve and maintain the model logic, and make the
surrounding research process explicit through configuration, Snakemake rules,
domain-owned logs, outputs, and provenance records.

## Current Structure

```text
config/
  project.yaml
  experiments/
  preprocessing/

data_assets/
  raw/
  processed/

data_pipeline/
  acquisition/
  preprocessing/
  validation/
  logs/

workflow/
  rules/
    data.smk

src/                   durable scientific libraries and models
tests/
  logs/                pytest logs
exploration_pipeline/
  prototypes/          exploratory and diagnostic programs
  logs/                exploratory execution logs
  outputs/             exploratory results
analysis_pipeline/
  scripts/             formal result analysis and deterministic plotting
  logs/                analysis logs and plotting caches
  outputs/             derived plot-ready data when needed
experiments/
  first_opt_dynamics/   fixed-first continuation experiment and SLURM launchers
  first_opt_screening_dynamics/ fixed-first screening continuation and SLURM launchers
  free_screening_dynamics/ independent 303-cell local screening experiment
  second_opt_dynamics/  fixed-total second-final experiment and SLURM launchers
  second_opt_screening_dynamics/ fixed-total screening second-final and SLURM launchers
  second_wave_dynamics/ independent 303-cell local experiment
  single_group_rebound_dynamics/ optimizer-free 10,201-point SIR withdrawal benchmark
logs/                   formal command and scheduler log root
outputs/                formal result and provenance root
figures/                final curated images and frozen report figures
docs/                 architecture and reproducibility documentation
manuscript/           writing materials
```

The six age-structured formal experiment families are the independent local
`second_wave_dynamics/v1` and `free_screening_dynamics/{v5,v6,v7}` studies plus the staged
`first_opt_dynamics/v2`, `second_opt_dynamics/v1`,
`first_opt_screening_dynamics/{v5,v6,v7}`, and
`second_opt_screening_dynamics/{v5,v6,v7}` production studies. The seventh
formal family, `single_group_rebound_dynamics`, is a local one-group mechanism
benchmark with fixed in-code settings, separate grid and withdrawal-example
runners, no age-structured JSON configuration, and one unversioned current
output/log tree. Each age-structured version retains its own configuration and
matching root output/log trees. A read-only formal-analysis
entry point combines the two validated fixed-total aggregates into
first-opt/second-opt comparison and continuation results. Exploratory artifacts
stay with their pipeline. The project does not maintain a separate smoke-test
package, configuration tier, workflow target, or output tree.

## Management Systems

- Environment management: `environment_setup/environment.yml`, `.conda-env`,
  and `.snakemake-env`.
- Configuration and parameter management: `config/*.yaml` and focused
  domain-specific configuration subdirectories.
- Workflow management: `Snakefile` and `workflow/rules/*.smk`.
- Model management: durable model code under `src/`.
- Data management: raw and derived scientific assets under `data_assets/`,
  data code under `data_pipeline/`, data logs under `data_pipeline/logs/`, and
  data-building rules under `workflow/rules/data.smk`.
  The age-region loader accepts only the complete v3/schema-3.0 eight-age-group
  product; there is no separate smoke or legacy schema-v2 workflow branch.
- Experiment management: all six age-structured United States experiment families place orchestration under
  `experiments/`, declared parameters under `config/experiments/`, results
  under separate `outputs/` subtrees, and logs under separate `logs/` subtrees.
  All four complete fixed-total studies own active scheduler launchers.
- Validation management: deterministic properties belong in pytest, systematic
  convergence and sensitivity runs belong in configured experiments, and
  interactive inspection belongs in the exploration pipeline.
- Software testing management: pytest tests under `tests/` for function-level
  and interface-level correctness checks; file logs go to `tests/logs/`.
- Exploration management: prototypes under `exploration_pipeline/prototypes/`;
  reusable logic should move back into `src/` and Snakemake. Prototype results
  and logs stay in `exploration_pipeline/outputs/` and
  `exploration_pipeline/logs/`.
- Analysis management: formal-result analysis and plotting code belongs under
  `analysis_pipeline/scripts/`; the active fixed-total comparison heatmap entry
  point reads both validated aggregates directly. Derived plot-ready data and
  logs stay in that pipeline, while final images are rendered to `figures/`.
- Provenance management: run metadata stays beside the result it describes,
  normally as `run_metadata.json` inside an exploration or experiment output tree.
- Documentation and writing management: architecture docs under `docs/`, paper
  materials under `manuscript/`.

## Model, Closure, and Screening Strategy Contract

The active public model surface contains exactly two parallel concrete classes:
`AgeRegionClosureModel` and `AgeRegionScreeningModel`. Both select one
age-contact region and share the same four-setting contact, population,
transmission-scale `k`, survival, pre-vaccination, and dynamics contracts. Each
composes four focused mixins: contacts, exactly one control, pre-vaccination,
and dynamics. Their control APIs are mutually exclusive: only the closure model
exposes four setting controls in the fixed order `home`, `school`, `work`,
`other`, and only the screening model exposes four policy-band screening rates.
The model state is fixed at eight age groups. Screening bands are `0-19`,
`20-39`, `40-59`, and `60+`, expanded by the fixed map
`[0, 0, 1, 1, 2, 2, 3, 3]` over the required ordered model labels `0-9`,
`10-19`, ..., `60-69`, `70+`; pre-vaccination remains an eight-value model-age
allocation. The
concrete classes own initialization and coordination; neither uses a generic
config bus, helper/accessor mixin, or string-keyed parameter accessor. The
closure mapping constructs

\[
M(c)=\sum_s(1-c_s)M^{(s)}.
\]

Both models expose the reusable pre-vaccination capability, which applies a susceptible-targeted coverage
equivalent once: `S_after = S_before - efficacy * coverage_equivalent`, with
the per-age bound `min(1, S_before / efficacy)`. It records coverage equivalent,
efficacy, and protected mass and exposes `epidemic_total` for automatic
final-state conversion. The
`src.prevaccination` package also provides six direct calculation and
fixed-supply/Rt-target problem-construction functions. Builders require
normalized population weights, the standalone total also accepts counts, and
  an unreachable Rt target fails before optimization. The two fixed-first
  continuation studies use this capability; the 303-cell studies do not.

The retained closure studies keep home open and optimize the three bounded controls
`school`, `work`, and `other`, each in `[0, 1]`. Its resource total is the
normalized population-weighted non-home contact volume removed, not the
unweighted sum of the three controls. Fixed-total problems enforce that total
as an equality; free and buffer problems search the complete physical box.

`AgeRegionScreeningModel` requires `srv_screening_unit` at construction. It may
be one shared time curve or four band-specific curves; band curves are expanded
to the eight model groups with the policy map above. `screening_rates` is an
optional four-value vector that defaults to zero, and every value must be in
`[0, 1]`. Its screening acts on effective infectious duration. At unit
intensity, expanded `q_i(tau)` is the probability that an infected person in
model age group `i` remains undetected or not effectively isolated through
infection age `tau`; band rate `nu_b` contributes
`q_i(tau) ** nu_{b(i)}`. This factor multiplies
the model's unscreened removal survival and infectiousness kernel, so screening
changes effective infectiousness while leaving contacts and the transmission
matrix unchanged. Live screening can be set or cleared only at
`current_step == 0`. Terminal-separated screening uses the stateless
`effective_infectiousness_for_screening` method and an explicit zero memory
term. `screening_total = sum_i w_i * nu_b(i)` uses normalized population weights
over the eight expanded rates; it is not the unweighted mean of the four policy
variables.

All three active screening families use the four-rate model and shape 3 in
`q(tau) = exp[-(tau / scale)^3]`. Their aligned versions are `v5` (90%
unit-rate effective-infectiousness reduction, scale `2.6153859309891234`
days), `v6` (80%, `3.477820939284191` days), and `v7` (70%,
`4.198179362913628` days). They remain focused experiments and do not
reactivate the retired generic screening problem framework. Superseded formal
screening configurations and artifacts are archived and are not current inputs.

The numerical implementation mirrors each small policy geometry directly.
`src/optimizers/search.py` owns repeated differential evolution, SLSQP,
deterministic seeds, strict rescoring, and repeat agreement;
`src/optimizers/closure.py` generates deterministic, duplicate-free feasible
fixed-total starts from the optional incumbent, uniform point, exact plane-cube
vertices, adjacent polygon-edge midpoints, and nearby feasible points around
those bases. `src/optimizers/screening.py` validates four positive group weights
and generates the optional incumbent, uniform policy, all hyperplane--four-cube
vertices, and deterministic convex interior starts. Free search has no slack
variable, and fixed search adds only `weights @ policy == total`.

The closure model's zero-control state and the screening model's zero-rate state
are their respective open baselines; with the same shared inputs, both describe
the same uncontrolled dynamics. There is no third independent open-model API.
Age-targeted distancing and obsolete generic model or loader surfaces remain
absent from active source, tests, configuration, and workflows. Screening and
pre-vaccination are explicit focused capabilities of the parallel models, while
their archived predecessors are not active dependencies. Retained historical
report artifacts are frozen and are not active workflow inputs.

Optimization-problem code places the closure parameter mapping in the phase's
`FinalStateParameters`; numerical optimizer backends remain outside the model.

The empirical matrices are per-person, per-day contact rates. The closure model
uses their selected closure-weighted sum, while the screening model uses their
unchanged sum. Both construct
`transmission_matrix = transmission_scale * contact_rates`; neither applies
a second hidden contacted-group population factor.

## Final-State Phase Contract

Final-state calculations keep population state separate from the transmission
environment:

- `EpidemicState` contains only `total`, `susceptible`, and `removed`; model
  conversion obtains `total` from `epidemic_total` when pre-vaccination has
  protected population mass.
- `FinalStateParameters` contains `transmission_matrix`,
  `effective_infectiousness`, and `memory_term` for exactly one phase.
- Every phase receives a complete parameter object. The active closure mapping
  replaces its transmission matrix, preserves effective infectiousness, and
  preserves live memory only for the initial controlled phase.

Predictors receive one initial state and an ordered parameter object for every
phase. When two phases are separated by a terminal epidemic state, the next
state carries forward only the updated susceptible and removed populations.
No infection-age memory survives that boundary, so all later terminal-separated
phases use a zero `memory_term`.

A reopening phase is constructed from the zero-closure state of
`AgeRegionClosureModel`, not from the controlled phase: it reuses that
state's open `transmission_matrix` and `effective_infectiousness`, while
replacing the initial-history memory with zero. This rule must remain explicit
in experiment/problem construction so that a controlled parameter or stale
first-phase memory cannot leak into reopening.

```mermaid
flowchart LR
    State0["EpidemicState: total, susceptible, removed"] --> Phase1["controlled FinalStateParameters"]
    Open["open T and effective infectiousness"] --> Closure["closure mapping constructs the controlled parameters"]
    Closure --> Phase1
    Phase1 --> Terminal["terminal cumulative state"]
    Terminal --> State1["next EpidemicState: updated susceptible and removed"]
    Open --> Reopen["reopened FinalStateParameters"]
    Zero["memory = 0"] --> Reopen
    State1 --> Phase2["reopened final-state prediction"]
    Reopen --> Phase2
```

## Formal experiment status

The six age-structured studies share declared United States inputs and reusable code, but their
coordinates, orchestration, and artifact trees are independent.

The additional unversioned `single_group_rebound_dynamics` experiment isolates the SIR
control-withdrawal mechanism and therefore uses no age-structured inputs or
optimizer. `run_grid` writes the 10,201-point final-state grid and its own
metadata/validation receipts; `run_withdrawal_example` independently writes the
`R0=2`, `u=0.4` trajectory and its receipts. Their logs are likewise separate,
but both write directly below the experiment's current result/log root rather
than a version child. The example removes control at fixed `t=60` from the
actual state: cumulative infections are `0.321164844`, infectious prevalence is
`1.904984e-5`, and reopened `Rt=1.357670`. This first-stage endpoint is not the
strict asymptotic first-final; continued control would approach `0.321248518`.
The reopened infection peaks at `t=84.456478` with prevalence `0.0259691`, and
cumulative infections approach second-final `0.644321895`, a post-withdrawal
increment of `0.323157051` of the population. The same CSV is a `scenario`-keyed
long table: 1,562 `controlled_then_reopened` rows plus 435 `no_control` rows.
The matching no-control trajectory keeps `R0=2` and the same initial infection,
peaks at `t=6.053266` with infectious prevalence `0.1544274`, and terminates at
`t=43.327271` with cumulative infections `0.797495443`. Its final exceeds the
controlled-then-reopened result by `0.153173548` of the population. Separate
analysis entry points read only these result files; the withdrawal-example plot
overlays both cumulative trajectories from the one long table.

### Free-second/matched-first study

The independent local study uses United States M49 code 840, reciprocal Prem
contacts with WPP 2019 reference-year-2015 populations, Levin IFR, and WHO 2019
life expectancy/YLL weights. It evaluates 101 values
`R0 = 1.0, 1.1, ..., 11.0` for cumulative infections, deaths, and YLL. For each
of the 303 cells it runs a three-restart DE/SLSQP free second-opt search, then an
up-to-eight-start equality-constrained SLSQP first-opt search at the closure
total selected by second-opt. Both policies are strictly re-evaluated at the
first and reopened-second terminal states.

If matched first-opt improves the second objective beyond its configured
tolerance, it exposes a missed direction in the initial free search. The
selected weighted total remains fixed; the matched policy becomes the first
feasible start for up to eight equality-constrained SLSQP starts minimizing
second-final on the same plane. Initial and refinement diagnostics are combined
before final QC. This conditional fallback refines allocation but does not
rerun DE or optimize the total again.

Each objective has an agreement threshold of one natural United States total
unit, converted to normalized scale for the optimizer. The initial free method
is `repeated_de_then_slsqp`; a triggered fallback is recorded as
`repeated_de_then_slsqp_with_fixed_total_crosscheck`, with DE repeat count
separate. Search disagreement or
a stage whose every run reports an error enters cell QC. A full run is
`complete` only when all cells pass; it is otherwise
`complete_with_warnings`.

`experiments.second_wave_dynamics.run` owns process-level parallelism,
resumable atomic cell JSON, a 303-row summary, a 9,696-row age-distribution
table, logging, and code/configuration/input/runtime provenance.
`experiments.second_wave_dynamics.validation` reloads the declared inputs,
strictly recomputes each saved policy, compares regenerated aggregate content,
and writes `valid` or `valid_with_warnings`. Results and logs stay under
`outputs/second_wave_dynamics/v1/` and `logs/second_wave_dynamics/v1/`.

### Free-screening second-opt study

The independent local `free_screening_dynamics/{v5,v6,v7}` profiles are declared
by matching versioned configurations. They use the same United
States reciprocal contacts, WPP 2019 reference-year-2015 population, Levin
IFR, WHO 2019 life-expectancy/YLL weights, 101 R0 values, and three objectives
as the local free-closure study, producing 303 cells per profile. Unit-rate
survival uses the selected calibrated profile above.

Each cell minimizes absolute cumulative second-final over four `[0, 1]`
screening rates for `0-19`, `20-39`, `40-59`, and `60+`. Screening is applied
in the first phase and fully withdrawn before the second; phase parameters use
explicit zero infection-age memory. A separate matched-total search minimizes
first-final at the population-weighted screening total selected by second-opt,
and both policies are evaluated at both terminal states. The matched policy
also provides a same-total cross-check and can trigger fixed-total second-opt
refinement without reopening the choice of total.

`experiments.free_screening_dynamics.run` owns local process parallelism,
resumable atomic cell JSON, a 303-row summary, a 9,696-row two-policy/two-phase/
eight-age table, logs, and provenance. Both normalized and United States
absolute infections, deaths, and YLL are retained.
`experiments.free_screening_dynamics.validation` strictly replays the declared
policies and checks aggregate content before writing the validation receipt.
Results and logs belong under `outputs/free_screening_dynamics/{v5,v6,v7}/`
and matching `logs/` trees. The experiment itself creates no plot and is
local-only: it has no Snakemake target or SLURM launcher. Each profile uses a
new result tree; archived versions are not active selectors.

### Fixed-total second-opt screening study

Each `second_opt_screening_dynamics/{v5,v6,v7}` profile crosses the three objectives, the same 101
R0 values, and 101 exact population-weighted screening totals for 30,603
coordinates. Each cell minimizes cumulative second-final burden after screening
is completely withdrawn, subject to four `[0, 1]` band rates and the selected
total. The first and reopened second terminal states and eight-age
distributions are serialized in resumable gzip shards.

Hard cell validation precedes aggregation into 30,603 summary rows and 489,648
pathway/phase/age rows. Its scheduler-resident graph is a configurable full-node
compute array (20 elements by default), cell validation, aggregation, and
aggregate validation. Outputs and logs stay below
the selected `outputs/second_opt_screening_dynamics/{v5,v6,v7}/` and matching
`logs/` tree. Each version's four-node DAG is guarded by hard
gates; only a fully validated output subtree is synchronized to the identical
local path. Archived artifacts are not reused.

### Fixed-total first-opt screening continuation study

Each `first_opt_screening_dynamics/{v5,v6,v7}` profile crosses the same objectives, 101 R0 values,
and 101 exact screening totals for 30,603 coordinates. Its fixed stage minimizes
first-final burden at each total. The dependent continuation stage starts from
that terminal state, independently searches for minimum susceptible-targeted
vaccination coverage equivalent at efficacy `0.9` subject to
`Rt <= 0.999999`, and finds a temporary screening buffer before evaluating the
fully withdrawn third-final state.

Hard fixed and continuation validation precede aggregation into 30,603 summary
rows and 1,224,120 pathway/phase/age rows. Its scheduler-resident graph uses
matching configurable fixed and continuation arrays (20 elements by default),
fixed validation, continuation validation, aggregation, and aggregate
validation. Outputs and logs stay below
the selected `outputs/first_opt_screening_dynamics/{v5,v6,v7}/` and matching
`logs/` tree. Each version's six-node DAG is guarded by hard
gates; only a fully validated output subtree is synchronized to the identical
local path. Archived aggregates and heatmaps are not active inputs.

The coordinated v5--v7 remote handoff submits all six versioned DAGs together.
Each first-opt DAG uses chunk count 4 and each second-opt DAG uses chunk count
1, for 48 scheduler submission slots in total and at most 15 exclusive nodes /
1,440 CPU cores concurrently. This fits the checked `MaxSubmit=50` and
`GrpCPU=1920` limits, which must be checked again immediately before
submission. Automatic completion means that every hard gate succeeds, each
versioned result tree is synchronized to its identical local path, all six
local validation receipts are accepted, and the v5--v7 figures are rendered;
submitting the jobs alone is not completion.

### Fixed-total second-opt study

`second_opt_dynamics/v1` crosses three objectives, the same 101 R0 values, and
101 exact weighted closure totals for 30,603 coordinates. Each cell minimizes
cumulative second-final burden after complete reopening at
`resource_weights @ closure == target_total`. Endpoint totals are singleton
direct evaluations; interior totals use up to 32 deterministic feasible SLSQP
starts and strict rescoring. First-final and cumulative second-final totals and
eight-age distributions are saved with the school/work/other allocation.

Cells are resumable gzip shards of at most 64 coordinates. Strict replay
validation precedes aggregation into 30,603 summary rows and 489,648
phase/age rows. Restart disagreement remains visible as a warning with the
best-found feasible policy; hard feasibility, scientific, identity, or
provenance errors stop the dependency chain. Outputs and logs stay under
`outputs/second_opt_dynamics/v1/` and `logs/second_opt_dynamics/v1/`.

Its BSCC graph is a 20-element full-`v6_384`-node compute array, cell
validation, aggregation, and aggregate validation. At 96 CPU cores per array
element, the 20-element concurrency uses the declared 1,920-core account
allowance. Validated results are returned to the identical local path only
after every job succeeds and final validation reports no hard errors.

### Fixed-total first-opt continuation study

`first_opt_dynamics/v2` crosses the three objectives with the same 101 R0 values
and 101 exact weighted closure totals `0.00, 0.01, ..., 1.00`, yielding 30,603
coordinates. The `fixed` stage minimizes first-final at each total with up to
32 starts covering the complete three-control polygon base set and its
specified feasible neighborhoods; restart disagreement remains a hard error.
It records first-final plus open second-final. The dependent `continuation` stage starts
from that fixed terminal and independently searches for minimum population-
weighted susceptible-targeted coverage equivalent at efficacy `0.9` subject to
`Rt <= 0.999999`, and a best-found temporary buffer policy for
post-withdrawal third-final. Vaccination records age coverage equivalent and
second-final. Buffer records its closure allocation, controlled second-final,
and reopened third-final; within one natural absolute objective unit of the
best-found primary score, a secondary search seeks the smallest weighted buffer
total. Final selection agreement covers both primary repeat agreement and the
within-valley secondary-search agreement. Any unresolved component remains a
warning beside the best-found policy and is not a global-optimality claim.
The buffer minimum-total secondary search has a separate 16-start cap, while
vaccination keeps its independent 12-start configuration.

Both stages serialize deterministic gzip shards of at most 64 cells. Hard stage
validation precedes the next stage and aggregation. The aggregate contract is
30,603-row `summary.csv.gz`, 1,224,120-row `age_distributions.csv.gz`,
`run_metadata.json`, and `validation.json` below
`outputs/first_opt_dynamics/v2/`; stage gates also write
`fixed_validation.json` and `continuation_validation.json`, while scheduler
receipts and logs stay below `logs/first_opt_dynamics/v2/`. Later terminal states are absolute
cumulative values, and the experiment creates no plot.

Aggregate vaccination quantities use `total_coverage_equivalent` and
`equivalent_dose_count`; the latter is a modeled dose equivalent rather than a
real vaccinated-person count. Shard compatibility uses a code digest that
binds the actual shared model dependencies and the Python, NumPy, and SciPy
versions.

The scheduler-resident BSCC graph is a 20-element fixed compute array, hard fixed
validation, a 20-element continuation compute array, hard continuation
validation, aggregation, and aggregate validation. Each compute element owns
one `v6_384` node with 96 cores and `--mem=375G`. The code tree is deployed
through `sync_to_server.ps1`; only a fully successful, aggregate-validated
result subtree is returned to its identical local path.

The root `Snakefile` remains data-only. The formal-result heatmap entry point is
an independent read-only command, not a Snakemake target. Fast software
validation remains in pytest, and a small scientific run uses explicit
objective/R0/total selectors rather than a separate smoke tier.

## Exploration and analysis contract

Prototypes are for exploration and inspection. When a prototype produces
reusable logic, move that logic into `src/`. A deliberate formal promotion must
then add declared parameters, orchestration, validation, and provenance rather
than treating an exploratory output as a formal result. Generated results belong in
`exploration_pipeline/outputs/`, and captured stdout/stderr or launcher logs
belong in `exploration_pipeline/logs/`.

The active formal-result analysis command is
`analysis_pipeline/scripts/plot_first_opt_dynamics_heatmaps.py`. It validates
and reads `outputs/first_opt_dynamics/v2/summary.csv.gz` and
`outputs/second_opt_dynamics/v1/summary.csv.gz` without modifying them or
rerunning optimizers, requires identical fixed-total grids, then writes the
eight-panel cumulative-infections, deaths, and YLL heatmap composites to
`figures/`. The formal summaries are already plot-ready, so this command creates
no duplicate analysis table. Other analysis may place necessary derived data
and manifests under `analysis_pipeline/outputs/` and logs under
`analysis_pipeline/logs/`; final curated images remain under `figures/`.
Historical progress-report figures and derived artifacts are frozen records and
are not regenerated by the active workflow.

The two active screening analysis entry points are also read-only. The
fixed-total command accepts only `screening_v5`, `screening_v6`, or
`screening_v7`; each selector validates the matching first-opt and second-opt
aggregate pair before rendering three objective-specific eight-panel
heatmaps. The free-screening command accepts only `--screening-version v5`,
`v6`, or `v7` and renders one four-panel R0 comparison per version. The active
screening contract therefore produces 9 fixed-total plus 3 free-screening
figures (12 in total). Archived screening versions are neither reproducible
selectors nor inputs to these commands.

## Test Contract

Pytest tests under `tests/` check software behavior. They are fast,
deterministic, and independent of large external datasets. Model tests use
small synthetic arrays to verify both parallel public models, mutually exclusive
control interfaces, state updates, closure parameterization,
screening survival and validation, exact unscreened restoration, and separation
between contact and infectious-duration controls;
final-state tests use explicit `EpidemicState` and `FinalStateParameters`
objects and verify terminal-separated zero-memory behavior. Optimizer tests
separately cover strict rescoring, deterministic seeds, repeated search, and
three-control closure plus four-control screening fixed-total feasibility.
Formal-experiment tests cover all seven experiment families and every active
version contract, United States objective
weights, age-distribution formulas, both free-second/matched-first sequences,
fixed and continuation semantics, compressed
shards, hard validation, and aggregate serialization with small substitutes;
complete scientific output is validated by the owning experiment validator.
The retained lazy Torch branch is a compatibility path, not a separate formal
workflow.
