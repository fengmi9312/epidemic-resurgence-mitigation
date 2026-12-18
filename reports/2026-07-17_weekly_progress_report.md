# Initial Project Progress Report: Analysis of Second-Wave Dynamics

**Reporting date:** Friday, 17 July 2026  
**Project stage:** Research framing, data preparation, model validation, and exploratory optimization

## Executive summary

This project investigates whether temporary closure policies optimized for the first epidemic wave can be systematically misaligned with policies optimized for the complete first-wave–reopening–second-wave horizon. The data pipeline, residence-based two-wave model, and core software tests are now operational, and an exploratory 297-city grid provides proof-of-concept evidence for the proposed susceptible-preservation mechanism. In particular, a strategy producing a smaller first wave can produce a larger post-reopening increment and a higher cumulative final burden than a feasible strategy using the same closure budget. The exact allocation surfaces are not yet reliable, however, because the current high-dimensional SLSQP procedure did not perform genuine multistart optimization and some saved solutions are demonstrably suboptimal. The immediate priority is numerical validation before the core comparison is promoted from a notebook into formal Snakemake experiments and extended to the planned three policy pathways.

## 1. Project motivation and overall idea

Temporary epidemic interventions are often evaluated by how much they reduce infections during the first outbreak. This is an incomplete criterion when the intervention will eventually be lifted. Strong first-wave suppression leaves a larger susceptible population; if vaccination, lasting behavioral change, or another control measure is not introduced before reopening, the remaining susceptibility can support a later outbreak.

This project studies the resulting mismatch between a **short-horizon objective** and a **full-horizon objective** in a spatially heterogeneous population. The central idea is that, under the same total closure budget, the allocation that minimizes the first wave need not minimize the cumulative epidemic burden after reopening. A first-wave-optimal strategy may appear highly successful during the intervention period while creating less favorable conditions for the second wave. Conversely, a strategy designed for the entire two-wave horizon may tolerate more transmission during the first stage but produce a lower final cumulative burden.

The intended contribution is therefore not merely to demonstrate that a second wave can occur after restrictions are lifted. The more specific question is whether the **time horizon of the objective changes the optimal spatial allocation of a fixed intervention resource**, and whether optimizing the visible first-wave outcome can systematically worsen the later outcome.

The study is primarily theory-oriented. Real population and mobility data are used to provide a plausible heterogeneous spatial system, but the main aim is to identify a qualitative mechanism and the parameter regimes in which it occurs, rather than to forecast a particular epidemic in a particular year. Empirical contact assumptions, density scaling, and age structure will subsequently be used to test robustness. Any result suggesting that controlled first-wave transmission can reduce a later epidemic should be interpreted as a mathematical mechanism, not as a policy recommendation to permit infection; realistic policy evaluation would also need to include mortality, health-system capacity, timing, vaccination, and ethical constraints.

## 2. Central research question

The main research question is:

> Under a fixed population-weighted temporary-closure budget, can a strategy that minimizes the first epidemic wave lead to a worse post-reopening outcome, and when and why does its spatial allocation differ from the strategy that minimizes the full two-wave burden?

This leads to four supporting questions:

1. For which combinations of baseline reproduction number and closure budget do the first-wave and full-horizon objectives agree or diverge?
2. Which features of spatial heterogeneity determine where closure should be allocated: resident population, effective population presence, residence mobility, density-scaled contact intensity, or network position?
3. Does the counterintuitive trade-off remain under alternative contact structures, age stratification, and Markovian versus non-Markovian infectious-period assumptions?
4. How does the preferred strategy change when reopening is followed by vaccination, continued weaker mitigation, or no additional intervention?

## 3. Research objectives and working hypotheses

### 3.1 Research objectives

The project has six objectives:

1. **Construct a reproducible two-wave spatial epidemic model.** Represent movement through a residence matrix, allow city-specific closure decisions, calibrate transmission to a target \(R_0\), and predict both the first-wave and post-reopening final states.
2. **Separate the two optimization horizons.** Compare the allocation minimizing the first-wave final size with the allocation minimizing the cumulative final size after reopening under the same closure budget.
3. **Map the qualitative regimes.** Determine how the trade-off changes across \(R_0\), closure intensity, initial infection, and intervention duration or endpoint assumptions.
4. **Explain the allocation mechanism.** Identify which city-level or network-level quantities drive the two optima and explain any transition between concentrated and broadly distributed closure.
5. **Compare alternative post-first-wave policy pathways.** Extend the core mechanism to no-vaccine reopening, vaccination after first-wave control, and continued relaxed mitigation.
6. **Establish robustness and reproducibility.** Test alternative mixing and disease-duration assumptions, and move validated experiments from notebooks into a shared Snakemake workflow with explicitly named small, preflight, and formal parameter sets.

### 3.2 Working hypotheses

- **H1 — Horizon mismatch:** minimizing the first wave can preserve sufficient susceptibility to increase the post-reopening epidemic and, in some regimes, the full-horizon cumulative burden.
- **H2 — Different allocations:** the first-wave and full-horizon objectives can favor materially different spatial closure allocations even when their total population-weighted cost is identical.
- **H3 — Intermediate-regime effect:** the divergence should be strongest at intermediate closure budgets. Very weak closure changes little; very strong temporary closure approaches pure postponement, whereas sustained control or timely vaccination may prevent renewed transmission.
- **H4 — Heterogeneity matters:** population distribution and residence mixing create opportunities to redistribute transmission spatially; these opportunities determine when targeted and uniform strategies differ.
- **H5 — Qualitative robustness:** exact allocations will depend on the contact specification, but the susceptible-preservation mechanism should persist across a reasonable family of city-level, density-scaled, and age-structured mixing models.

## 4. Conceptual model and study design

### 4.1 Core two-stage mechanism

Let \(p_i\) denote the resident population share of city \(i\), and let \(u_i\in[0,1]\) denote its closure level, where larger values mean stronger closure. For a fixed closure budget \(B\), the current pilot imposes

\[
\sum_i p_i u_i = B.
\]

A residence matrix describes where residents of each city spend time and therefore with whom they mix. The model combines this matrix with population and a location-level contact-intensity assumption to construct the transmission matrix. A scalar transmission multiplier is then calibrated so that the open, fully susceptible system has the specified \(R_0\).

For a closure vector \(\mathbf u\), let \(\mathbf C^{(1)}(\mathbf u)\) be the city-level cumulative removed fraction at the end of the first wave, and let \(\mathbf C^{(2)}(\mathbf u)\) be the cumulative removed fraction after closure is lifted and any second wave has ended. The two core objectives are

\[
J_1(\mathbf u)=\mathbf p^\mathsf{T}\mathbf C^{(1)}(\mathbf u),
\qquad
J_2(\mathbf u)=\mathbf p^\mathsf{T}\mathbf C^{(2)}(\mathbf u).
\]

Here, \(J_2\) includes infections accumulated across both waves; the post-reopening increment is \(J_2-J_1\). The first-wave strategy minimizes \(J_1\), whereas the second-wave-aware strategy minimizes \(J_2\). Comparing both strategies at the same \((R_0,B)\) isolates the effect of changing only the policy horizon.

The conceptual sequence is:

1. construct spatial mixing from residence, population, and contact-intensity inputs;
2. calibrate the open system to a target \(R_0\);
3. allocate a temporary closure budget across cities;
4. predict the first-wave terminal susceptible distribution;
5. lift or modify the intervention;
6. predict the post-reopening terminal state; and
7. compare strategies under first-wave and full-horizon objectives.

### 4.2 Planned policy comparison

The core two-objective comparison is intended to support a later comparison of three policy pathways:

1. **No vaccine, second-wave-aware closure:** allocate the temporary closure budget to minimize the final burden after full reopening.
2. **Suppress the first wave while waiting for vaccine:** allocate closure to minimize the first wave, then determine the minimum spatial pre-vaccination needed to reduce the post-intervention reproduction number below one.
3. **No vaccine, continued relaxed mitigation:** use a strong first-stage closure and then replace it with a weaker, lower-budget mitigation pattern after the first wave rather than reopening completely.

No-control and population-uniform closure will serve as reference strategies. The formal three-pathway experiment has not yet been run; the current notebook addresses the more fundamental first-wave versus full-horizon optimization problem needed to understand and validate it.

### 4.3 Planned robustness structure

The proposed main specification is a transparent theory-oriented city model using empirical residence and population structure with a normalized baseline contact scale. Robustness analyses would then introduce:

- empirical effective-density scaling of location-level contact intensity;
- alternative residence or contact normalizations;
- age-based contact matrices, followed if necessary by a city-by-age model;
- exponential infectious periods as a Markovian benchmark; and
- Weibull infectious periods as the current non-Markovian specification.

This hierarchy keeps the mechanism interpretable while testing whether it depends on a particular contact construction.

## 5. Progress to date

### 5.1 Reproducible project structure

The repository has been reorganized around the intended research sequence:

1. reusable scientific implementations in `src/`;
2. function and model verification in `tests/`;
3. parameter and mechanism exploration in `notebooks/`;
4. future focused workflow verification through pytest or explicit small experiment parameters; and
5. future formal studies in `experiments/`.

The reusable code is now separated into `src/models/` for epidemic dynamics and interventions, `src/epidemiology/` for stateless epidemiological calculations, `src/data_loaders/` for validated model inputs, and `src/support/` for general numerical utilities. A fresh full test run on 17 July completed with **143 tests passed**.

### 5.2 Spatial-mixing data pipeline

The archived spatial-mixing builder has been migrated into an active preprocessing pipeline. It combines Baidu mobility records, city population data, prefecture-level coordinates, and built-up-area data. The raw mobility source currently contains **521,278 date-specific records**.

Preprocessing aligns all inputs through one ordered city registry and produces population counts and weights, residence probabilities, effective density, contact or mixing matrices, source-coverage checks, and numerical diagnostics. Two versioned model-input workbooks have been generated and validated:

| Profile | Purpose | Cities | Status |
|---|---|---:|---|
| `complete.xlsx` | Full exploratory and future formal analysis | 297 | Valid |
| `smoke.xlsx` | Small deterministic workflow check | 6 | Valid |

Both are loaded through the same validated interface. The active preprocessing and validation rules are in `workflow/rules/data.smk`. The root `Snakefile` still contains references to removed legacy configurations and rules, so the top-level Snakemake entry point must be simplified before the pipeline is considered fully reproducible from one command.

The current theory-oriented baseline reconstructs a city-level transmission matrix (`totmat`) from residence and population while setting the location-level effective-density multiplier to one. The corresponding population distribution is shown beside it.

![City-level totmat and resident population distribution](../exploration_pipeline/outputs/complete_closure_r0_grid/spatial_totmat_and_population.png)

*Figure 1. The 297-city transmission matrix (`totmat`, shown on a logarithmic color scale) and resident population shares used by the exploratory model. White cells in the matrix are zero or masked values. This figure describes the normalized theory-oriented baseline rather than the empirical density-scaled contact specification.*

The residence data imply substantial heterogeneity in effective population presence \(R\mathbf p\), even in the current theory-oriented specification where the location-level density multiplier is held constant.

![Effective population presence across the 297 cities](../exploration_pipeline/outputs/complete_closure_r0_grid/effective_presence_by_city.png)

*Figure 2. Effective population presence across the 297-city system. This quantity is generated by combining the residence matrix with resident population weights and is one candidate explanation for spatial allocation patterns.*

### 5.3 Model capabilities implemented and tested

The current model can:

- construct residence-based spatial mixing from population, residence, and effective-density inputs;
- use non-Markovian infectious and removal survival functions;
- calculate and calibrate the open-system reproduction number;
- apply a city-level closure vector to transmission;
- predict city-level first-wave final states;
- reopen the system from the first terminal state and predict the final state after a possible second wave;
- calculate gradients of first- and second-horizon final-size objectives; and
- call constrained optimization routines for closure and pre-vaccination strategies.

Unit tests cover these components on small synthetic systems. The remaining challenge is not basic model execution, but reliable optimization on the 297-city problem.

### 5.4 Current exploratory grid

The current notebook uses the complete 297-city dataset and evaluates:

- 20 values of \(R_0\), from **1.2 to 5.0** in increments of 0.2;
- 20 population-weighted closure budgets, from **0.05 to 1.00** in increments of 0.05;
- an initial infected fraction of **0.002**;
- a Weibull infectious-period survival function with shape **2** and scale **5**; and
- both \(J_1\) and \(J_2\) at every grid point.

This creates 400 \((R_0,B)\) pairs and 800 constrained optimization tasks, each with 297 city-level decision variables. The run exports terminal-state grids, allocation vectors, heatmaps, line plots, and solver diagnostics.

## 6. Preliminary exploratory findings

### 6.1 Overall parameter-grid pattern

The four-panel overview contrasts the first-wave and full-horizon outcomes obtained under the two currently saved strategy families.

![Exploratory heatmaps over R0 and closure budget](../exploration_pipeline/outputs/complete_closure_r0_grid/closure_r0_heatmaps.png)

*Figure 3. Exploratory final-size heatmaps. The top row evaluates the first-wave-oriented allocation; the bottom row evaluates the second-wave-oriented allocation. The left column shows the first-wave final removed fraction and the right column shows the cumulative final removed fraction after reopening. These are current local-solver outputs and not certified global optima.*

Three broad patterns are visible:

1. the budget required to suppress the first wave increases with \(R_0\);
2. the current full-horizon curves often attain their lowest values at an intermediate closure budget and rise again as temporary closure becomes very strong; and
3. the first-wave and second-wave-oriented allocations differ most in the intermediate region where closure changes the distribution of immunity without permanently preventing transmission.

Representative values from the current run are shown below. They are descriptive outputs from the present local solutions, not final estimates.

| \(R_0\) | First-wave final size at budget 0.05 | First budget where first-wave final size is below 0.05 | Observed intermediate-budget minimum of full-horizon final size | Full-horizon final size at budget 1.00 |
|---:|---:|---:|---:|---:|
| 1.2 | 0.2435 | 0.20 | 0.1694 at budget 0.10 | 0.3121 |
| 2.2 | 0.7831 | 0.60 | 0.5540 at budget 0.35 | 0.8432 |
| 3.0 | 0.8866 | 0.70 | 0.6692 at budget 0.45 | 0.9402 |
| 4.0 | 0.9279 | 0.80 | 0.7658 at budget 0.55 | 0.9800 |
| 5.0 | 0.9458 | 0.85 | 0.8025 at budget 0.60 | 0.9930 |

The apparent intermediate minima are consistent with the susceptible-preservation explanation: a weak intervention has little effect, an intermediate intervention changes the amount and distribution of first-wave immunity, and a very strong but temporary intervention largely postpones transmission until reopening. However, the exact minima and the detailed allocation patterns must be re-estimated after the optimization procedure is validated.

### 6.2 Evidence for the proposed horizon trade-off

The current feasible-strategy comparisons support the hypothesized mechanism. Two representative examples are:

| \(R_0\) | Budget | Strategy evaluated | First-wave final size \(J_1\) | Full-horizon final size \(J_2\) |
|---:|---:|---|---:|---:|
| 1.2 | 0.20 | First-wave-oriented | 0.0347 | 0.2860 |
| 1.2 | 0.20 | Second-wave-oriented feasible candidate | 0.1468 | 0.2042 |
| 3.0 | 0.45 | First-wave-oriented | 0.3705 | 0.9301 |
| 3.0 | 0.45 | Second-wave-oriented feasible candidate | 0.6692 | 0.6692 |

At the same intervention budget, stronger first-wave suppression can therefore be associated with a much larger post-reopening increment and a higher cumulative final burden. The second-wave-oriented candidate accepts more first-wave infection but leaves too little remaining transmission potential for a substantial second outbreak. These comparisons establish the qualitative possibility of horizon mismatch without requiring the candidate allocations to be certified global optima.

The first-wave outcome curves show the immediate cost of using a strategy selected for the longer horizon.

![First-wave final size by closure budget](../exploration_pipeline/outputs/complete_closure_r0_grid/first_final_by_closure.png)

*Figure 4. First-wave final size under the first-wave-oriented and second-wave-oriented saved strategies. The second-wave-oriented strategy generally accepts more first-wave infection, especially at intermediate and high \(R_0\).* 

The same strategies give a different ordering when evaluated after reopening.

![Full-horizon final size by closure budget](../exploration_pipeline/outputs/complete_closure_r0_grid/second_final_by_closure.png)

*Figure 5. Cumulative final size after reopening under the two saved strategies. The current second-wave-oriented curves often display an intermediate-budget minimum, illustrating the proposed non-monotonic relationship between temporary closure strength and the full-horizon outcome. Exact curve locations remain subject to optimizer validation.*

### 6.3 Possible allocation transition

The first-wave results appear to contain a transition between concentrating residual transmission in a relatively small part of the population and suppressing transmission more broadly. This could represent a genuine change of optimal branch near the epidemic threshold and may explain some sharp corners in the objective curves. It could also be amplified by local optimization or the coarse closure grid. A finer, independently initialized analysis around the apparent transition is needed before assigning it a scientific interpretation.

## 7. Current numerical limitations

The exploratory run has exposed an important optimization problem. This is useful at the present stage, but it prevents the allocation surfaces from being treated as final results.

### 7.1 Solver success is not a certificate of optimality

The notebook screens several feasible candidate allocations but accepts the first successful SLSQP optimization whenever it does not worsen the best screened candidate. Although all 800 saved tasks report `success=True`, every task retained the result from its first optimized start (`run_count = 1`). Moreover, 168 of 400 first-wave tasks and 33 of 400 second-horizon tasks stopped after only one SLSQP iteration. A genuinely independent multistart comparison was therefore not performed. Warm starts from neighboring budgets or \(R_0\) values can also propagate one local branch through the grid.

### 7.2 Some stored second-horizon solutions are demonstrably suboptimal

Separate diagnostic spot checks found alternative feasible strategies satisfying the same exact budget but producing lower objective values than the stored result. The candidate vectors from these checks have not yet been archived with the main grid output, so they must be regenerated and saved during the optimizer-validation stage:

| \(R_0\) | Budget | Stored full-horizon objective | Better feasible objective |
|---:|---:|---:|---:|
| 2.2 | 0.40 | 0.632022 | 0.605372 |
| 2.6 | 0.45 | 0.684503 | 0.674825 |
| 5.0 | 0.55 | 0.853859 | 0.824003 |

These comparisons establish that `success=True` from SLSQP cannot currently be interpreted as evidence of global optimality. Separate feasible-direction checks also show that solver success alone is insufficient to certify local optimality.

### 7.3 Objective and gradient accuracy are not yet aligned

The SciPy objective uses a NumPy fixed-point calculation, whereas the supplied gradient differentiates through a truncated Torch fixed-point calculation. The current inner epidemic convergence tolerance is `ctol = 10^-6`, while SLSQP requests changes as small as `ftol = 10^-8`. At one tested point, \(R_0=5.0\) and \(B=0.20\), a feasible-direction finite-difference derivative and the Torch derivative even had opposite signs. Tightening the inner convergence tolerance to approximately `10^-10` substantially improved agreement.

### 7.4 High dimension amplifies, but does not fully explain, the problem

The 297-city system contains small-population directions with little influence on the population-weighted objective, producing flat or weakly identified allocation directions. This makes SLSQP more sensitive to scaling and initialization. However, dimension alone is not the root cause: inconsistent numerical accuracy, non-convexity, loose stopping behavior, and accepting only one successful local run are more immediate issues.

### 7.5 Correlation plots are currently diagnostic rather than substantive

The current allocation-correlation heatmaps contain abrupt changes and undefined cells. Twenty of the 400 first-wave allocations and 26 of the 400 second-horizon allocations are exactly uniform at numerical precision. The 20 budget-one allocations in each strategy family are necessarily uniform; the remaining six exact-uniform second-horizon allocations occur at nontrivial budgets. Uniform and near-uniform strategies make Pearson correlations unstable or undefined. Abrupt neighboring changes may also reflect inconsistent local branches rather than a reliable scientific relationship.

![Current allocation-correlation diagnostics](../exploration_pipeline/outputs/complete_closure_r0_grid/strategy_correlations.png)

*Figure 6. Population-weighted correlations between the saved allocations and effective population presence, and between the two allocation objectives. White or sharply changing cells should not be interpreted substantively at this stage; the figure is included to document the numerical problem that motivated the optimizer audit.*

The qualitative feasible-strategy trade-off is promising, but the following should not yet be presented as scientific conclusions:

- the exact optimal allocation for any city;
- the exact location of the intermediate-budget minimum;
- abrupt changes between neighboring allocation vectors;
- allocation-correlation heatmaps; or
- claims that one city attribute explains the optimum.

These quantities will be revisited only after the optimizer passes finite-difference, feasible-direction, multistart, and small-system benchmark checks.

## 8. Next-stage work plan

The immediate priority is to validate the numerical foundation before launching formal experiments.

1. **Unify objective and gradient calculations.** Tighten the inner final-size tolerance and ensure that objective and Jacobian values use numerically consistent model calculations.
2. **Implement genuine multistart optimization.** Optimize from several geometrically distinct starts even when the first run succeeds, and retain the best independently verified feasible result.
3. **Use bidirectional continuation and reconciliation.** Sweep both forward and backward over budgets and \(R_0\), project neighboring solutions onto the target budget, and rerun whenever a neighboring feasible candidate improves the incumbent.
4. **Add optimality diagnostics.** Record iteration counts, budget residuals, projected-gradient or KKT residuals, start provenance, objective improvements, and gaps to the best known candidate.
5. **Benchmark before rerunning the full grid.** Compare SLSQP with enumeration or dense search on two- and six-city systems, then test selected 297-city points before repeating all 800 tasks.
6. **Clarify the intervention constraint.** Decide whether \(B\) is an exact required closure level or an upper resource limit; the second-horizon optimum may not use the entire budget if the constraint is \(\sum_i p_i u_i\leq B\).
7. **Repair the Snakemake entry point.** Remove stale references from the root `Snakefile`, retain the active data rules, and add experiment rules only when the scientific calculation is stable.
8. **Run the formal mechanism and policy comparisons.** First establish the two-objective phase diagram, then implement the three planned reopening pathways and robustness specifications.

## 9. Questions for supervisor discussion

I would appreciate guidance on the following choices before the experiment design is fixed:

1. Is the central framing sufficiently strong: **optimizing temporary control for the first wave can be misaligned with the optimal full-horizon policy**?
2. Should the primary outcome remain cumulative final size, or should peak prevalence, deaths, hospital-capacity exceedance, or time discounting be included in the main objective rather than only in extensions?
3. Should the main model remain a transparent theory-oriented city system, with empirical density contacts as robustness, or should the empirical contact construction be the primary specification?
4. Should the closure budget be an exact intervention level or a maximum available budget?
5. Are the proposed three policy pathways—full reopening without vaccine, waiting for vaccination, and continued relaxed mitigation—the most useful comparison for the main paper?
6. Should age structure be reserved for robustness after the city-level mechanism is established, and is the non-Markovian Weibull specification appropriate as the main disease-duration model?

## 10. Overall status

The project now has a clear candidate research question, a validated spatial-data foundation, a tested two-wave model implementation, and initial evidence for the proposed counterintuitive mechanism. The present results are best described as **proof-of-concept exploratory evidence**, not final optimized estimates. The main technical bottleneck is reliable high-dimensional strategy optimization. Resolving that issue will determine whether the preliminary horizon-mismatch pattern can be converted into a robust scientific result and then extended to the planned three-policy comparison.
