# Workflow Refactor Status

The project uses a domain-owned artifact structure.

Completed decisions:

- Durable scientific logic lives under `src/`.
- Data acquisition, preprocessing, validation, and their logs live under
  `data_pipeline/`; scientific data products live under `data_assets/`.
- Pytest checks and their file logs live under `tests/`.
- Exploratory prototypes, results, and execution logs live under
  `exploration_pipeline/`.
- Six independent age-structured formal experiment families and one single-group
  mechanism experiment are active. The 303-cell local
  `second_wave_dynamics/v1` study keeps its original result and log trees. The
  parallel local screening family has three aligned 303-cell profiles:
  `free_screening_dynamics/{v5,v6,v7}`. All use
  `q(tau) = exp[-(tau / scale)^3]` with shape 3; v5, v6, and v7 respectively
  use scales `2.6153859309891234`, `3.477820939284191`, and
  `4.198179362913628` days for 90%, 80%, and 70% unit-rate effective-
  infectiousness reductions, with separate result and log trees.
  The
  30,603-coordinate `first_opt_dynamics/v2` fixed-first continuation study has
  separate result and log trees plus a declared BSCC SLURM chain. The new
  30,603-coordinate `second_opt_dynamics/v1` study independently optimizes the
  reopened second terminal at every exact R0/closure-total coordinate and has
  its own result, log, validation, aggregation, and BSCC SLURM contracts. The two
  30,603-coordinate screening studies independently mirror those fixed-first
  continuation and fixed-second designs over exact population-weighted
  screening totals, with separate artifacts, validators, and BSCC graphs. Both
  fixed-total screening families use the same aligned v5--v7 profiles as the
  free family. Superseded free v1--v4 and fixed-total v1--v3 formal screening
  configurations and artifacts are archived and are not current selectors.
  Only completed and validated aggregates feed read-only analysis.
- The local unversioned `single_group_rebound_dynamics` benchmark is deliberately
  optimizer-free and self-contained. `run_grid` crosses 101 R0 values with 101
  direct R0-reduction strengths, while `run_withdrawal_example` independently
  writes the `R0=2`, `u=0.4` trajectory. Each runner owns a separate result,
  metadata receipt, validation receipt, and log directly under one current
  experiment root. Two result-only plotting entry points produce separate,
  generically named grid and withdrawal-example figures. The selected example
  withdraws control at fixed `t=60` from the actual state, with cumulative
  infections `0.321164844`, infectious prevalence `1.904984e-5`, and reopened
  `Rt=1.357670`. This first-stage endpoint is distinct from the continued-control
  asymptotic first-final `0.321248518`. Reopening produces an infectious peak at
  `t=84.456478` and cumulative second-final `0.644321895`, adding `0.323157051`
  of the population after withdrawal. `withdrawal_example.csv` is a 1,997-row
  `scenario` long table: 1,562 controlled-then-reopened rows and 435 matching
  no-control rows. The no-control trajectory peaks at `t=6.053266` with
  infectious prevalence `0.1544274` and terminates at `t=43.327271` with
  cumulative infections `0.797495443`, `0.153173548` above the intervention
  result. The withdrawal plot overlays both cumulative trajectories from this
  saved table. The experiment does not add a JSON, scheduler, shard, registry,
  or Snakemake layer.
- Three active formal experiments remain age-region setting-closure studies;
  three are focused age-group screening studies. The reusable model
  surface also supports screening and pre-vaccination.
  `AgeRegionClosureModel` and `AgeRegionScreeningModel` are parallel public
  concrete models. Each composes four focused mixins: shared contacts,
  pre-vaccination, and dynamics plus exactly one mutually exclusive closure or
  screening control. Zero closure and zero screening are their respective open
  baselines. The screening model is fixed to eight model age groups but exposes
  four independent `[0, 1]` policy rates for `0-19`, `20-39`, `40-59`, and
  `60+`, expanded by `[0, 0, 1, 1, 2, 2, 3, 3]`. Its unit survival input is one
  shared curve or four band curves expanded by the same map, and its total is
  the eight-group population-weighted mean. Screening shortens age-specific
  effective infectious duration without changing contacts; pre-vaccination
  remains eight-dimensional, records protected mass separately,
  allows one state-changing application, and exposes the remaining
  `epidemic_total` to final-state conversion. The active source
  contains no generic config-bus or helper/accessor mixin hierarchy, string
  accessors, or age-targeted distancing. The focused screening experiments do
  not restore the retired generic screening framework.
- `src/prevaccination/` exposes six direct state, Rt, resource, and
  optimization-problem functions. Problem builders use normalized population
  weights, the standalone total also accepts counts, and unreachable Rt targets
  fail before optimization. The two fixed-first continuation experiments use
  this reusable capability without changing either experiment's control-model
  path.
- The closure helper package exposes only non-home expansion, resource weights,
  and multi-phase closure prediction. The final-state package exposes explicit
  state/phase objects, prediction, conversion, and diagnostics rather than
  strategy selectors or zero-memory convenience wrappers.
- The optimizer package keeps one shared numerical backend and two small
  geometry helpers: `search.py` holds repeated DE/SLSQP, `closure.py` constructs
  feasible starts for the three-control exact-total plane, and `screening.py`
  constructs starts for the four-control population-weighted plane. Free search
  uses the physical box directly and fixed search adds only
  `weights @ policy == total`; no slack resource domain remains.
- The age-region data contract is complete v3/schema 3.0 only. The former
  schema-v2 and smoke-product branches are not active.
- The former broad formal second-wave configuration, runners, scheduler
  launchers, analysis entry point, tests, and generated formal results/logs were
  retired together. A new narrow local study now evaluates only free
  second-opt and matched-total first-opt for three objectives over 101 R0
  values, with resumable cell results and strict independent validation.
  A matched policy that exposes a better second objective triggers a
  same-total multistart SLSQP refinement without reopening the choice of total.
  Objective agreement is defined in natural absolute units; unresolved search
  or QC diagnostics remain explicit warning statuses.
- A separate fixed-total formal study crosses 101 R0 values, 101 weighted
  closure totals, and three objectives. It stores fixed first-opt/open-second
  results, then derives minimum Rt-target vaccination and minimum-third-final
  temporary buffer closure from each fixed terminal. Within the configured
  primary tolerance, buffer selection minimizes weighted closure total. Fixed
  and continuation results use compressed 64-cell shards; hard validation
  gates the two 20-element full-node arrays, aggregation, and final aggregate
  validation. The root `Snakefile` remains data-only.
- A third fixed-total formal study crosses the same 101 R0 values, 101 weighted
  closure totals, and three objectives, but minimizes the reopened second
  terminal directly. It records the school/work/other second-opt allocation
  and the first and second absolute cumulative terminal distributions. Its
  compressed 64-cell shards feed a hard cell validator, aggregate, and final
  aggregate validator through a 20-element full-node BSCC compute array. It is
  independent of both the matched-total local study and the first-opt
  continuation results, and it does not add rules to the data-only root
  `Snakefile`.
- Each independent `free_screening_dynamics/{v5,v6,v7}` profile crosses the
  same 101 R0 values and three objectives without a fixed-total grid. It applies bounded
  four-band screening in the first phase, withdraws it before the second,
  minimizes absolute cumulative second-final, and compares that policy with a
  first-opt policy at the same population-weighted screening total. Its 303-row
  summary and 9,696-row age table have separate root output/log ownership and
  an independent validator. Each active version uses its own isolated result
  tree and the calibrated v5, v6, or v7 profile declared above.
- Each independent `first_opt_screening_dynamics/{v5,v6,v7}` profile crosses 101 R0 values,
  101 exact screening totals, and three objectives. It minimizes fixed
  first-final, then derives minimum Rt-target vaccination and a temporary
  screening buffer before the fully withdrawn third-final. Two matching
  configurable full-node arrays (20 elements by default) and four hard serial
  gates form its six-node BSCC graph.
- Each independent `second_opt_screening_dynamics/{v5,v6,v7}` profile crosses the same
  30,603 coordinates and minimizes fully withdrawn second-final directly. A
  configurable full-node compute array (20 elements by default) feeds cell
  validation, aggregation, and aggregate validation. Both fixed-total screening
  studies synchronize only aggregate-validated output trees to identical local
  paths. The coordinated remote handoff uses first-opt chunk count 4 and
  second-opt chunk count 1 for each of v5--v7: six DAGs, 48 submission slots,
  and at most 15 exclusive nodes / 1,440 CPU cores. The accepted end state is
  synchronized, locally validated output plus 9 fixed-total and 3 free-screening
  figures; archived versions are not reproducible selectors.
- Independent closure prototypes remain active. Historical progress reports and
  their retained figures or analysis products are frozen records and are not
  active workflow inputs.
- There is no independent smoke-test package or workflow tier. Fast software
  checks use pytest; small scientific runs use explicitly named prototype
  parameters or formal objective/R0 selectors.

Remaining maintenance targets:

- Move any remaining hard-coded scientific parameters into `config/`.
- Add further formal-result analysis only when a completed experiment is ready
  for a declared analysis stage; do not make the data-only Snakefile an
  experiment scheduler or couple the seven independent result contracts.
- Keep future figure and report generation under `analysis_pipeline/`, with
  rendered final images in `figures/`.
- Do not reintroduce any further retired model, loader, generic mixin layer,
  scientific API, or intervention into active imports incidentally. The
  restored screening model, focused screening experiments, and
  pre-vaccination capability are deliberate, tested exceptions; any future
  restoration must likewise be an explicit scope
  decision with code, tests, and current-state documentation, plus
  configuration and manifests whenever execution or artifacts are affected.
