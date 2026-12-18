# Literature library

This directory is the curated primary-literature library for the project. It currently contains 14 foundational papers on pandemic mitigation, multi-wave dynamics, age/setting heterogeneity, screening, vaccination, and policy optimization. The article files are preserved locally so that scientific assumptions can be audited without relying on changing publisher interfaces; every paper directory also contains a detailed Chinese `summary.md` tied explicitly to this project's model and experiment design.

## Storage contract

- Git includes this index, the paper summaries, and the source metadata. Downloaded articles and supplements stay local and can be verified with `data_pipeline/validation/validate_references.py` after acquisition.
- One paper occupies one directory named `YEAR - Author(s) - Title`.
- The main article is renamed to exactly `DIRECTORY_NAME.pdf`.
- Supplementary files retain the filenames supplied by the publisher or archival repository.
- `summary.md` records the research question, methods, results, mechanisms, limitations, relevance, and concrete next research steps.
- `source_metadata.json` records DOI/PMCID, landing page, acquisition source, UTC acquisition time, source URL, byte count, and SHA-256 for every downloaded file.
- `data_pipeline/acquisition/download_references.py` reproduces the acquisition from official publisher or PMC Open Access endpoints. It rejects a `.pdf` response unless the payload has a PDF header, preventing an HTML access-denial page from being silently stored as an article.

The collection is deliberately selective rather than a systematic review. A paper is included when it supplies a model mechanism, empirical test, input contract, optimization principle, or validation target directly relevant to the current second-wave workflow.

## Corpus map

| Paper | Theme | Direct use in this project |
|---|---|---|
| Ferguson et al. (2006) | Large-scale layered influenza mitigation | Separates peak reduction, delay, and cumulative burden; motivates setting-specific and combined controls |
| Germann et al. (2006) | U.S. agent-based mitigation and resource thresholds | Shows R0-dependent feasibility boundaries, child-first vaccination, and overlapping intervention benefits |
| Glass et al. (2006) | Age- and network-targeted distancing | Motivates transmission-backbone diagnostics and contact re-routing after school/work closure |
| Bootsma & Ferguson (2007) | 1918 intervention timing and two peaks | Direct empirical basis for control–release–resurgence and absolute reopened final states |
| Hatchett et al. (2007) | Early combined NPIs in 1918 cities | Supports timing, duration, multi-NPI, peak versus cumulative-outcome comparisons |
| Halloran et al. (2008) | Cross-model layered containment | Motivates mechanism ensembles and policy consensus across models, not only optimizers |
| Matrajt & Longini (2010) | Time-dependent vaccine allocation | Validates the switch from transmission groups to high-risk groups as an epidemic progresses |
| Prem et al. (2017) | Country- and setting-specific contact matrices | Supplies the home/school/work/other age-contact data contract and its uncertainty limits |
| Davies et al. (2020) | Age-dependent susceptibility and clinical fraction | Separates contact opportunities from biological susceptibility, symptoms, and severity |
| Ferretti et al. (2020) | Infectiousness timing and contact tracing | Motivates infection-age-specific removal and explicit detection/notification delays |
| Kissler et al. (2020) | Seasonality, waning immunity, and recurrence | Extends the project from one reopening to recurrent multi-year dynamics and feedback control |
| Acemoglu et al. (2021) | Optimal age-targeted lockdown | Adds health–economic Pareto analysis, implementable semi-targeting, and burden distribution |
| Bubar et al. (2021) | Vaccine prioritization by age and serostatus | External validation for infections/deaths/YLL objective-dependent allocation |
| Larremore et al. (2021) | Repeated population screening | Maps screening efficacy to frequency, turnaround, sensitivity, participation, and isolation |

## Cross-study synthesis

### 1. “More control” is not a complete scientific answer

The literature repeatedly distinguishes four outcomes: epidemic peak, peak timing, burden accumulated during control, and cumulative burden after control is removed. Ferguson shows that school closure can strongly reduce the peak with little effect on the total attack rate. Bootsma and Hatchett show that early temporary NPIs can flatten the 1918 curve while leaving enough susceptible people for renewed transmission. Kissler shows that seasonality and immunity duration can move this resurgence across seasons or years.

Accordingly, the project's primary question should not be whether a stronger NPI monotonically improves the state while it is active. It should be:

> Given a finite, implementable first-stage intervention, what age/setting allocation and release rule minimize the absolute cumulative health burden after reopening, and what additional vaccination or buffer intervention is required to keep the post-release system below an agreed risk threshold?

This framing justifies retaining both first absolute terminal state and reopened absolute final state. A stage increment is useful diagnostically but must not replace the absolute objective.

### 2. Age heterogeneity has four distinct sources

Prem describes contact opportunity by age and setting. Davies separates susceptibility and probability of clinical illness from those contacts. Bubar and Acemoglu add age-specific severe-outcome risk and socioeconomic cost. Glass shows that network concentration and repeated contacts can matter beyond an average matrix.

The model should therefore preserve the factorization

`contact opportunity × recipient susceptibility × source infectiousness × outcome risk`,

with intervention-specific changes applied to the correct factor. Closure/distancing modifies contacts; screening modifies the infectiousness/removal trajectory; vaccination may modify susceptibility, infectiousness, symptoms, or severe outcomes; objective weights translate infections into deaths or YLL. Collapsing these mechanisms into one age coefficient makes policy interpretation unreliable.

### 3. Timing, delay, and duration are decision variables

Ferguson, Hatchett, Bootsma, Matrajt, Ferretti, and Larremore all find strong timing effects. A one-day treatment or reporting delay can remove much of a screening benefit; vaccination allocation switches as the epidemic approaches its peak; control lifted too early generates renewed transmission. Static optimization at a prescribed stage is a useful building block, but the next scientific advance is to optimize or sweep start time, duration, and release triggers.

### 4. Screening rate needs an operational interpretation

The continuous age-group rate is mathematically convenient. It is not itself a test schedule. Larremore implies that a screening strategy must be specified by test interval, time-varying sensitivity over infection age, turnaround, participation, and isolation compliance. Ferretti adds that notification delay interacts with presymptomatic transmission.

The active per-group upper bound of 32 is therefore a numerical saturation guard, not a recommendation for “32 tests per person per day.” All reports should show both:

- the idealized continuous-rate result and its boundary/saturation diagnostics; and
- an operational scenario obtained by matching the infectiousness removed under a periodic testing schedule.

If the unconstrained mathematical optimum lies at saturation, the correct conclusion is that the health-only objective values additional screening until its biological effect is nearly complete. It does not establish that such a strategy is feasible or cost-effective. A resource cost or operational cap is required for that question.

### 5. Optima depend on the objective

Matrajt and Bubar show why high-transmission groups may minimize infections while high-risk groups minimize deaths or YLL. Acemoglu shows that adding economic loss changes the policy frontier. The project should treat cumulative infections, deaths, and YLL as genuinely separate objectives, cross-evaluate every optimized strategy under all outcomes, and report Pareto frontiers rather than declaring a single universal allocation.

### 6. Robust conclusions require more than optimizer agreement

Halloran shows that three models with similar unmitigated attack rates can disagree substantially about intervention efficacy at high R0 because their presymptomatic infectiousness and setting structure differ. Numerical optimizer consensus establishes that a specified objective was solved; it does not establish that the underlying scientific model is correct. Model-kernel, contact-matrix, behavior, and outcome-risk uncertainty must form a second robustness layer.

## Recommended research programme

### Priority A — make the current results scientifically interpretable

1. **Screening calibration.** Derive a tested mapping from periodic test interval, sensitivity curve, turnaround, participation, and isolation compliance to the continuous removal rate. Plot rate versus infectiousness removed and demonstrate where rate 32 lies on the saturation curve.
2. **Complete terminal-state diagnostics.** For every fixed/free/buffer cell store the first absolute final state, state at buffer removal, reopened absolute final state, phase increments, peak size/time, and R_eff immediately before and after release.
3. **Objective cross-evaluation.** Evaluate infection-, death-, and YLL-optimal allocations under all three outcome functions. Add allocation distance and health-regret summaries.
4. **Contact re-routing.** Add explicit school/work-to-home/other compensation scenarios. A zero-compensation closure result should be labeled an idealized upper bound.

### Priority B — add the mechanisms most likely to change conclusions

1. **Age biology.** Add separate susceptibility, clinical fraction, infectiousness, IFR, and remaining-life weights, with influenza-like and SARS-CoV-2-like parameter profiles.
2. **Timing and release.** Sweep or optimize intervention start, duration, and release criteria. Compare fixed-date, prevalence-triggered, R_eff-triggered, and vaccine-arrival release.
3. **Vaccine rollout.** Replace instantaneous vaccination in a new experiment line with finite daily rollout, protection delay, multiple vaccine mechanisms, and age-specific serostatus inherited from the first wave.
4. **Waning and seasonality.** Add SEIRS and seasonal transmission scenarios to test whether a strategy that minimizes one reopened wave remains good over multiple years.
5. **Combined interventions.** Analyze closure + screening, screening + vaccination, and targeted distancing + screening. Decompose synergy and duplicated targeting.

### Priority C — quantify scientific robustness and feasibility

1. Define ensembles over contact matrices, setting shares, presymptomatic timing, screening delay, participation, age susceptibility, IFR/YLL weights, immunity duration, and external introductions.
2. For each ensemble calculate optimal policy, objective regret of the nominal policy, and allocation stability. Report robust/minimax-regret candidates where point optima are unstable.
3. Add operational costs: tests, false-positive isolation days, closure contact-volume loss, intervention duration, vaccine doses, and group burden. Produce health–resource and health–equity Pareto frontiers.
4. Compare four-band targeting with simpler implementable strategies, especially one high-risk group versus everyone else. Report the incremental value of policy complexity.

### Priority D — validation targets

1. Reproduce the qualitative literature checks: closure reduces peak more than total burden; temporary suppression can yield a renewed peak; vaccine priorities switch by timing/objective; 20–49 tends to minimize transmission while 60+ tends to minimize deaths under high spread; screening frequency/turnaround dominate small detection-limit improvements.
2. Validate age incidence and outcome profiles before optimizing policies. A model matching only overall R0 and total final size is insufficient.
3. Where historical PNAS tables become accessible, use the 1918 city timing/mortality data to test release/resurgence mechanisms. Keep empirical fitting separate from normative policy optimization.

## Immediate hypotheses for the next formal experiment

1. At a fixed population-weighted resource total, the allocation minimizing the first controlled terminal state is not generally the allocation minimizing the reopened absolute final state.
2. Once screening is mapped to periodic testing, finite turnaround creates a practical effectiveness ceiling well below the idealized rate-32 numerical saturation point.
3. Contact compensation from school/work to home shifts closure resources away from the groups/settings favored under zero compensation.
4. The infection-optimal strategy targets high-transmission groups, whereas deaths/YLL increasingly favor high-risk groups as R0, rollout delay, or screening delay rises.
5. A coarse semi-targeted strategy captures most health benefit when age risk differences dominate, but finer targeting matters more when the objective is transmission and contact assortativity is strong.
6. Policies optimized under one infectiousness kernel incur substantial regret under kernels with more presymptomatic transmission; a robust policy will be less extreme than the nominal optimum.

## Source completeness note

All 14 main articles have been opened, parsed, and visually checked. All supplementary assets listed by the accessible PMC Open Access packages or publisher endpoints were downloaded under their original names. Four legacy PNAS articles expose additional attachments on their PMC article pages, but the current automated attachment endpoints return an NCBI human-verification page, an expired Europe PMC link, or no OA S3 package. Their exact expected filenames are recorded under `unavailable_supplements` in the relevant `source_metadata.json`; no third-party or fabricated placeholder was substituted. These should be retried from the official endpoints when access is restored.
