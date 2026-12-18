# Tests

`experiments/test_screening_full_space.py` checks the requested complete-grid
extension using one explicit1331-point v6/R0=3 prefix, atomic reuse and
identity rejection, failure/duplicate-row non-publication, conflicting receipt
rejection, scheduler resource/dependency/path acceptance, complete accounting
without array-parent duplication, and Windows-to-POSIX client paths with exact
released-receipt bytes. The seven checks do not certify a server run;
production still requires its full prefix and aggregate hard gates.

`test_age_contact_scale_plot_data.py` checks that historical dynamics plotting
uses the hash-bound frozen manifest, requests read-only aggregate validation,
and rejects modified CSV data, modified manifests and wrong dataset identity.
These four software checks use fixtures; the actual10201-row aggregate is
also validated read-only when rendered. Color/text edits are verified on the
three actual figures and their text bounds rather than by duplicating plot code
in tests.

`exploration_pipeline/test_screening_policy_dependency_refinement.py` checks
exact resource feasibility over extreme/interior budgets, completeness of the
unit-cube map over polytope vertices, both requested scopes and their one-cell
rings, invalid-input rejection, retention of a saturated-control threshold
candidate when no radial root can be bracketed, exact eight-age replacement
of dependent vaccine allocations and rejection of changed raw evidence. Scientific improvement and
all dependent terminal states are checked separately by the12-point pilot and
full independent replay/search audit; these tests do not certify an optimum.

The four-case transition-threshold refinement has focused tests in
`exploration_pipeline/test_screening_transition_objective_refinement.py`.
They check exact band/diagonal-ring ownership, corner non-wrapping, numerical
critical-plateau exclusion, pilot coverage on both boundary sides, immutable
evidence and protected-path rejection. They do not run the scientific search
or certify objective improvements; those are checked by the named32-point
pilot and independent direct terminal replays of the complete selected scope.

The isolated Sequential chunk24 repair has focused mocked tests in
`experiments/test_sequential_repair24.py`, `test_sequential_repair24_run.py`, and
`test_sequential_repair24_sync.py`, plus its scheduler/additive tests. These
check finite history adoption, exact frozen B, two repair epochs, independent
audit failure and coverage, mixed source identity, scheduler dependencies and
safe transfers. They do not execute epidemiological science or certify a
server result. Test logs/caches/temporary files remain under the normal tests
owners.

The chunk16 targeted repair adds focused software tests in
`experiments/test_sequential_repair16_spots.py` and
`test_sequential_repair16_spots_additive.py`. They check the exact one-cell halo,
balanced12-way ownership, deterministic wide-start inventory, strict
primary-objective replacement rule, 40-task/576-allocated-CPU graph (552 cell
workers) and exact additive allowlist. They do not run production epidemiology
or certify server completion.

Pytest software tests live under this directory. File-based test logs belong in
`tests/logs/`; pytest is configured to write `tests/logs/pytest.log`.

The active scientific test surface covers:

- the parallel public `AgeRegionClosureModel` and `AgeRegionScreeningModel`,
  each composed from contacts, one control, pre-vaccination, and dynamics;
- closure mapping, open-state behavior, phase transitions, and live memory;
- mutually exclusive closure/screening control interfaces; the fixed eight-age
  screening model; its four independent `[0, 1]` bands (`0-19`, `20-39`,
  `40-59`, `60+`); the `[0, 0, 1, 1, 2, 2, 3, 3]` expansion; shared or four-band
  unit-survival inputs; eight-group population-weighted screening totals;
  eight-value pre-vaccination; exact unscreened restoration; stateless
  terminal-phase effective infectiousness; and live mutation guards;
- the one-time pre-vaccination state transformation and protected-mass
  accounting;
- the local joint vaccination/transitional-screening pilot's protected-mass
  persistence through both terminal phases, independently solved scalar
  terminal equations, and equivalence to the existing zero-vaccine and
  zero-transition evaluation paths;
- explicit final-state objects, terminal transitions, and diagnostics;
- the independent age-contact-scale `dynamics_v1` grid: two consecutive
  non-overlapping convergence windows, rejection of premature extinction for
  supercritical seeds, phase-two initialization from simulated cumulative
  infections, susceptible-proportional reintroduction, a conservative bound on
  remaining infections, and hard non-convergence
  at the simulation limit. The shared block-convolution tests also protect
  the original terminal policy when the new window policy is not selected;
- repeated free search and exact fixed-total geometry for three-control closure
  and four-control screening, including their uniform, boundary-vertex, and
  deterministic interior/nearby feasible-start coverage;
- the complete v3/schema-3.0 age-region data contract;
- retained independent closure prototypes and their lightweight search adapter,
  plus the calibrated free-screening exploration's 20-point `R0=1..11` grid
  and five exact reduction-to-Weibull-scale roots, complete input/code
  provenance digest, and exclusive runner lock;
- the independent 303-cell free-closure experiment's 101-point configuration, United States
  objective weights and absolute-unit agreement scaling, age-distribution
  formulas, free-second/matched-first sequence, and aggregate serialization
  contract;
- the parallel 303-cell free-screening contract: United States inputs, four
  `[0, 1]` policy bands, population-weighted matched total, screening withdrawal,
  first/second terminal replay, aggregate row counts, and provenance;
- the `v6`, `R0=3` screening boundary grid: all 24 fixed-band/endpoint cases,
  the two varying axes, eight-age cumulative NPI-on/off states, weighted
  outcomes, and rejection of inconsistent saved arrays, identities, and
  provenance, including resumed artifacts;
- the `v6`, `R0=3` penalty case study: population-weighted penalty definitions
  and derivatives, scale-invariant fairness/age shares, undefined zero-total
  shares, known constrained-search solutions, feasible fallback selection,
  and baseline improvement repair; shared-pool selection excludes known
  dominated candidates, updates caps after baseline improvement, and checks
  candidates across primary objectives; its trajectory tests distinguish natural
  removal from screening isolation, compare accelerated block convolution
  with the direct infection recurrence, and prevent a tiny supercritical
  seed from being mistaken for extinction, preserve cohorts across adaptive
  horizon windows, and check smaller-seed terminal stability. Saved-array
  validation rejects infection-time deaths, screening isolation counted as
  natural removal, and IFR applied a second time to the YLL weights;
- the single-group SIR mechanism experiment's exact 101 by 101 grid, direct
  `R_controlled = R0 * (1-u)` semantics, scalar final-size values, and separate
  grid/result-receipt contract; plus the independent `R0=2`, `u=0.4`
  withdrawal runner's two-scenario long-table contract. Tests cover the
  `controlled_then_reopened` fixed `t=60` phase boundary, mass conservation,
  event order, finite infection at withdrawal, and rebound trajectory; they
  keep 32.1165% cumulative infection at withdrawal distinct from the strict
  continued-control asymptotic final, and verify reopened `Rt=1.357670`, the
  `t=84.456478` peak with 2.5969% infectious, 64.4322% cumulative second final,
  and a 32.3157-percentage-point post-withdrawal increase. The parallel
  `no_control` scenario uses the same `R0=2` and initial infection with `u=0`
  throughout, peaks at `t=6.053266` with 15.4427% infectious, and reaches
  79.7495% cumulative infection at `t=43.327271`, 15.3174 percentage points
  above the intervention final. The artifact contract requires 1,997 rows:
  1,562 `controlled_then_reopened` and 435 `no_control`; and
- the fixed-total experiment's 30,603-coordinate grid, fixed and continuation
  dependencies, susceptible-targeted coverage-equivalent vaccination semantics,
  two-part buffer selection agreement, compressed 64-cell shards, runtime-bound
  code digests, aggregation, hard-validation, and SLURM resource/DAG contracts.

Pre-vaccination tests cover its six public functions, preview versus mutation,
automatic `epidemic_total` conversion, normalized population weights for
problem builders, totals computed from weights or counts, and early rejection
of unreachable Rt targets. The formal continuation tests additionally verify
efficacy `0.9`, target `Rt <= 0.999999`, and correct propagation of the fixed
terminal state. They check
`S_after = S_before - efficacy * coverage_equivalent`, the per-age upper bound
`min(1, S_before / efficacy)`, the `total_coverage_equivalent` and
`equivalent_dose_count` naming, and that dose equivalents are not labeled as
real vaccinated people. Buffer tests require `selection_agreement` to combine
primary-search and within-valley minimum-total secondary agreement, while
unresolved searches retain warnings and best-found feasible policies. Digest
tests cover actual shared model dependencies and Python/NumPy/SciPy versions.
Archived broad screening payloads, superseded formal screening versions, and
age-targeted distancing are not part of test discovery. The active screening
surface consists of the focused model, the calibrated free-screening
exploration, and the `v5`, `v6`, and `v7` contracts for each of the free,
fixed-first, and fixed-second screening studies. Configuration tests bind these
versions to shape 3 and the calibrated 90%, 80%, and 70% effective-
infectiousness reductions; launcher tests reject every archived version. The
independent screening boundary grid reuses the `v6` parameters and checks its
terminal-state equations, duplicate edges, and strict scientific replay.

Scientific exploration or experiment results are not test artifacts. For
concurrent runs, give each process a distinct base and log:

```powershell
.\.conda-env\python.exe -m pytest -q --basetemp=tests/.pytest-tmp/<run-id> -o log_file=tests/logs/<run-id>.log
```

Do not select the shared `tests/.pytest-tmp` parent while another process uses
one of its children because pytest clears its selected base directory.

The separate joint-grid tests under `tests/experiments/` check objective/budget
weight separation, persistent vaccine protection, phase bounds, threshold
feasibility, row identity, and guarded scheduler submission/resource limits.
See [the experiment guide](../experiments/joint_vaccination_transition/README.md).
Scientific completeness and all saved policies additionally pass the scheduled
cell and aggregate hard validators; optimizer iteration warnings do not waive
these checks.

Joint-grid recovery tests additionally cover susceptible rounding at valid
vaccination bounds, rejection of materially excessive coverage, completed-cache
release without changing selected results, adopted-file tampering, original/new
manifest distinctions, checkpoint continuation, and recovery execution paths.

Validation-only joint-grid revisions are covered by
`tests/experiments/test_joint_vaccination_transition_validation_revision.py`
and `tests/experiments/test_joint_validation_retry.py`. They exercise exact
old/new code provenance, unchanged source data, forbidden compute/preflight
exceptions, preserved failed gates, complete revised postprocessing, original
compute inheritance, duplicate-submission protection, dependency acceptance,
and the accepted fingerprints across synchronization/local checking.

Final-policy refinement checks in `test_joint_grid_refinement.py`,
`test_joint_refinement_validation.py`, `test_joint_refinement_v3_provenance.py`,
`test_joint_refinement_submission.py`, `test_joint_refinement_plot.py` and
`test_joint_refinement_analysis.py` cover unconditional local retuning of worse
direct neighbors, attempted-versus-expected distinct starts, complete shortage-
cell auditing, full flagged-cell strong-search coverage, incumbent retention
and unchanged v2 diagnostics. Infrastructure tests cover versioned roots,
explicit validation resources, rounded scheduler allocations, array-parent
`afterok:ID_*(unfulfilled)` dependencies, nested manifest seed bindings and the
single-exclusion result-sync contract. They also reject invalid local-search
gates and changed figure baselines without contacting the cluster. v3 server
acceptance was not achieved for the abandoned v3 attempt: focused tests do not
replace full strict replay, independent local/neighbor audits or scheduler
completion across the saved grid.
Smooth-looking figures are not an acceptance criterion.

The separate `test_joint_targeted_plan.py` checks saved-metadata selection for
`v4_targeted`: inclusive jump threshold, explicit bands, orthogonal halo,
coordinate identity, complete starts, audit validity, exact payload hashes and
repository ownership. These checks run without new epidemic/optimizer calls or
remote connections. Their artifact owner is `tests/logs/joint_targeted_plan_v1/`;
the donor-metadata-only v2 comparison preserves every frozen coordinate and is
recorded separately under `tests/logs/joint_targeted_plan_v2/`.

`experiments/test_screening_transition_examples.py` checks the 30-day linear
rollout, retained NPI, protected-versus-infected mass balance, later seeds from
remaining susceptibility, finite-terminal rejection and invalid rollout inputs.
The eight focused checks use synthetic small arrays without rerunning the source
grid. Their logs/cache/temp owners are under the standard `tests/` paths. The
two real examples additionally run full saved-trajectory/hash/aggregate checks
and a smaller-seed endpoint comparison before curated plotting.

`experiments/test_screening_transition_examples_day200.py` checks the scheduled
replacement-profile model: three block sizes match the existing fixed-screening
renewal equation; a split constant policy preserves state; switching screening
uses each cohort's existing infection age; withdrawal restores the unscreened
profile for existing cohorts; the60-day rollout conserves mass with ongoing
infection; invalid dose schedules and exhausted finite horizons are rejected.
Two additional full-history direct-recurrence comparisons cover switched NPI
with and without vaccination, independently of the block convolution. The ten
checks use small synthetic inputs and standard `tests/` artifact owners. The
finite-horizon exception retains state/arrays for an incomplete checkpoint.
