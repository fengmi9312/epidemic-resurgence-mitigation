# Repository Structure

This is the canonical inventory of the active Git-visible repository. It
describes source and ownership contracts, not the generated files currently
present on one machine.

Directories ignored in their entirety by `.gitignore` are omitted, including
local environments, caches, `archive/`, `data_assets/`, `manuscript/`, and
generated previews under `figures/tmp/`.
The archive is not part of a fresh clone and is never an active dependency.
Runtime artifact roots are shown because tracked `.gitkeep` files preserve
their ownership contracts; the formal experiments write generated,
Git-ignored artifacts below them.
The unplotted-experiment archive collects isolated studies and preserves their
original paths. The active tree keeps every study contributing to a curated
plot, its dependencies, and all results of those producers.

## Git-visible directory tree

```text
Containment-of-Second-Wave-Dynamics/
├── analysis_pipeline/
│   ├── scripts/
│   ├── script_tmp/
│   ├── outputs/
│   │   ├── screening_transition_examples/
│   │   │   ├── day400_withdraw550_day700_cumulative/
│   │   │   └── direct_withdraw200_day700_cumulative/
│   │   └── sequential_vaccination_transition/
│   │       ├── v6_r0_2_rebound_comparisons/v1/
│   │       ├── v6_r0_2_selected_p2/
│   │       └── v6_r0_2_time_examples_immediate_c/
│   └── logs/
├── config/
│   ├── experiments/
│   └── preprocessing/
├── data_pipeline/
│   ├── acquisition/
│   ├── preprocessing/
│   ├── validation/
│   └── logs/
├── docs/
├── environment_setup/
├── experiments/
│   ├── age_contact_scale_rebound/
│   │   └── slurm/
│   ├── closure_equal_settings/
│   ├── closure_penalty/
│   ├── sequential_closure_transition/
│   ├── first_opt_dynamics/
│   │   └── slurm/
│   ├── first_opt_screening_dynamics/
│   │   └── slurm/
│   ├── free_npi_on_screening_continuations/
│   │   └── slurm/
│   ├── free_screening_dynamics/
│   ├── free_screening_susceptible_ensemble/
│   ├── two_group_screening_coupling/
│   ├── screening_profiles.py
│   ├── joint_vaccination_transition/
│   │   └── slurm/
│   ├── second_opt_dynamics/
│   │   └── slurm/
│   ├── second_opt_screening_dynamics/
│   │   └── slurm/
│   ├── second_wave_dynamics/
│   ├── screening_boundary_grid/
│   ├── screening_case_study/
│   ├── screening_penalty_case_study/
│   ├── screening_penalty_r0_sweep/
│   │   └── slurm/
│   ├── screening_transition_examples/
│   ├── sequential_vaccination_transition/
│   │   └── slurm/
│   └── single_group_rebound_dynamics/
├── exploration_pipeline/
│   ├── prototypes/
│   ├── outputs/
│   └── logs/
├── figures/
│   └── plots/
│       ├── framework_illustration/
│       ├── npi_off_closure_c/
│       ├── npi_off_closure_d/
│       ├── npi_off_screening_v5_c/
│       ├── npi_off_screening_v5_d/
│       ├── npi_off_screening_v6_c/
│       ├── npi_off_screening_v6_d/
│       ├── npi_off_screening_v7_c/
│       ├── npi_off_screening_v7_d/
│       ├── penalty_closure_c/
│       ├── penalty_closure_d/
│       ├── penalty_v6_c/
│       ├── penalty_v6_d/
│       ├── resurgence_illustration/
│       ├── sequential_closure_transition_r0_2/
│       ├── shared_model_parameters/
│       ├── vaccination_and_transitional_npi_closure_c/
│       ├── vaccination_and_transitional_npi_closure_d/
│       ├── vaccination_and_transitional_npi_screening_v5_c/
│       ├── vaccination_and_transitional_npi_screening_v6_c/
│       ├── vaccination_and_transitional_npi_screening_v6_d/
│       ├── vaccination_and_transitional_npi_screening_v6_y/
│       └── vaccination_and_transitional_npi_screening_v7_c/
├── logs/
├── outputs/
├── references/
│   └── YEAR - Author(s) - Title/
├── reports/
├── src/
│   ├── age_region_closure/
│   ├── data_loaders/
│   ├── epidemiology/
│   ├── final_state/
│   ├── models/
│   ├── optimizers/
│   ├── prevaccination/
│   └── support/
├── tests/
│   ├── age_region_closure/
│   ├── data_loaders/
│   ├── data_pipeline/
│   ├── epidemiology/
│   ├── experiments/
│   ├── exploration_pipeline/
│   ├── logs/
│   ├── models/
│   ├── prevaccination/
│   └── support/
├── workflow/
│   ├── profiles/
│   │   └── local/
│   └── rules/
├── .gitignore
├── AGENTS.md
├── pytest.ini
├── README.md
├── README.zh-CN.md
├── sync_to_server.ps1
└── Snakefile
```

## Directory responsibilities

| Path | Responsibility |
|---|---|
| `analysis_pipeline/` | Downstream analysis of validated formal experiment results and explicit promotion of the transition-refinement companion; original experiment artifacts remain read-only. |
| `analysis_pipeline/scripts/` | Formal result transformation and deterministic plotting code, including the broad fixed-total heatmaps, focused fixed-total, free-screening, free NPI-on continuation, and penalty-case v6 cumulative-infections views, compact framework-scale screening comparisons, free closure/free screening comparison, and separate single-group and eight-age contact-scale rebound entry points. |
| `analysis_pipeline/script_tmp/` | Diagnostic plotters retained for active visualization, validation, or experiment delivery contracts. They read saved formal or explicitly exploratory outputs and write generated previews under `figures/tmp/`. |
| `analysis_pipeline/scripts/screening_transition_refinement.py` | Validates and promotes 1,766 completed cumulative-objective transition cells into `outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/`, with source receipts under the matching root `logs/` path; provides the canonical patch loader without changing original aggregates or rerunning optimization. |
| `exploration_pipeline/prototypes/screening_transition_objective_refinement.py` | Local four-case infection/death/YLL transition search over the threshold band plus one eight-neighbor ring; immutable cells and search receipts use the matching `screening_transition_objective_refinement/v1/` exploration owners. |
| `analysis_pipeline/scripts/screening_transition_objective_refinement.py` | Independently replays the8,510 selected cells, promotes genuine objective improvements into separate per-version/objective companions, and applies their buffer-only patches to validated original grids. Full search histories remain in their hashed exploration owners. |
| `exploration_pipeline/prototypes/screening_policy_dependency_refinement.py` | Local18-cell v5_c transition and814-cell v6_d initial-policy repair; exact-budget global/multistart searches and fresh dependent vaccination/transition calculations use the matching v3 exploration owners. |
| `analysis_pipeline/scripts/screening_policy_dependency_refinement.py` | Direct phase replay, distinct-seed optimization audits and latest companion promotion/loader; supplies updated summary fields and eight-age vaccine allocation to scoped curated rendering. |
| `analysis_pipeline/outputs/` | Derived plot-ready tables and provenance. Git includes the selected screening-transition and sequential-vaccination figure data described in the [analysis README](../analysis_pipeline/README.md#tracked-figure-data). Other generated files are ignored. |
| `analysis_pipeline/logs/` | Analysis, rendering, and plotting-cache logs; the active plotting commands keep their Matplotlib cache here. |
| `config/experiments/` | Declarative formal-experiment parameters for age-structured United States optimization families. Closure uses `second_wave_dynamics/v1`, `first_opt_dynamics/v2`, `second_opt_dynamics/v1`, and `closure_penalty/contact_v1`, with equal-setting companions to the free and fixed-first studies. The fixed/free screening and free NPI-on continuation families use calibrated `v5`, `v6`, and `v7` profiles for 90%, 80%, and 70% unit-rate effective-infectiousness reductions, while the terminal screening penalty R0 sweep fixes `v6`. The small single-group benchmark keeps its fixed contract directly in its model module. Superseded screening configurations are archived outside the Git-visible inventory. |
| `config/preprocessing/` | Data-source and preprocessing contracts for mixing, IFR, and life-expectancy/YLL inputs. |
| `data_pipeline/` | Reproducible acquisition, preprocessing, and validation code; `file_ops.py` holds the three shared file helpers. |
| `analysis_pipeline/scripts/plot_screening_case_study.py` | Reads the saved case-study tables and renders three curated comparison figures without modifying formal results. |
| `analysis_pipeline/scripts/plot_closure_vaccination_transition_panels.py` | Uses the validated fixed-total closure v2 grid and matched contacts to render vaccination and transitional NPI heatmaps for cumulative infections and deaths, including signed preference for initial and transitional closure by setting contact volume. |
| `analysis_pipeline/scripts/plot_closure_equal_settings.py` | Renders validated fixed and free closure previews for cumulative infections and deaths, including signed setting preference and arithmetic-mean intensity. Writes four preview directories under `figures/tmp/closure_equal_settings/` and receipts under `analysis_pipeline/logs/closure_equal_settings/`. |
| `analysis_pipeline/scripts/plot_closure_penalty.py` | Reads the accepted contact-weighted sweep and two complete setting grids. Defaults to 16 PNGs in the curated penalty directories. The 24-image preview uses `--separate-boundary-slices`. Records source and figure hashes under `analysis_pipeline/logs/closure_penalty/contact_v1/`. |
| `figures/plots/penalty_closure_c/`, `figures/plots/penalty_closure_d/` | Eight curated closure penalty figures per objective, including two boundary-slice figures for $R_0=3,9$. |
| `data_pipeline/acquisition/` | Explicit pinned-source retrieval entry points; live acquisition is outside the default DAG. |
| `data_pipeline/preprocessing/` | Deterministic builders for scientific input products. |
| `data_pipeline/validation/` | Independent validators for generated data and metadata. |
| `data_pipeline/logs/` | Acquisition, preprocessing, and validation logs; generated contents are ignored. |
| `docs/` | Current architecture, reproducibility, structure, policy, migration, and historical records. |
| `environment_setup/` | Local and server Conda environment specifications. |
| `experiments/` | Formal scientific orchestration and serialization entry points. |
| `experiments/sequential_vaccination_transition/` | Original v2_restart `simple_run.py`/`simple_grid.py` own complete B/C combinations. Current `repair_pair.py`/`repair_pair_run.py` adopt accepted B and repair C0/12, with `repair_pair_sync.py`/`repair_pair_transport.py` handling mixed-source completion. Independent `repair16_spots.py`/`repair16_spots_run.py` own a primary-death-only 552-cell chunk16 repair without changing that mapping. The successful repair24 source and retired v1 orchestration remain preserved. |
| `experiments/sequential_vaccination_transition/slurm/` | `submit_repair_pair.py`/`run_repair_pair.sbatch` own the six-task pair continuation; `submit_repair16_spots.py`/`run_repair16_spots.sbatch` own the separate held 40-task targeted graph. Preserved `submit_simple.py`/`run_simple.sbatch` and repair24 launchers retain their original finite-resource graphs; original submit/run files are retired v1 code. |
| `experiments/age_contact_scale_rebound/` | Optimizer-free United States eight-age mechanism experiment: one uniform contact scale across all ages, prediction grid and finite-day lifting example, plus the independent `dynamics_v1` two-phase time-evolution grid and its atomic results, validation, aggregation and synchronization entry points. |
| `experiments/age_contact_scale_rebound/slurm/` | Guarded submission and stage runner for the preflight -> time-evolution compute-array -> hard cell validation -> aggregation -> hard aggregate validation chain. |
| `experiments/first_opt_dynamics/` | United States fixed-total first-opt experiment with separate fixed and continuation stages, compressed shard storage, hard validation, aggregation, and provenance. |
| `experiments/closure_equal_settings/` | Runtime snapshot, held Slurm graph, worker dispatch, accounting and verified aggregate retrieval for the 20,402-cell equal-setting fixed closure study. |
| `experiments/closure_penalty/` | Shared contact-weighted closure evaluation, complete two-grid scan, continuous contact-weighted penalty sweep, held Slurm submission, validation, and verified aggregate retrieval. |
| `experiments/sequential_closure_transition/` | Fixed-B vaccine-first closure grid, prescribed time comparisons, held Slurm chain, independent validation, and verified aggregate retrieval. |
| `analysis_pipeline/scripts/plot_sequential_closure_transition.py` | Eight default curated heatmaps and time comparisons, plus two optional curated four-panel rebound comparisons. The ten-image preview with budget slices uses `--include-budget-slices`. All modes verify the accepted experiment. |
| `figures/plots/sequential_closure_transition_r0_2/` | Ten curated sequential closure figures, five per objective, including five-panel and four-panel rebound comparisons. Budget-slice layouts remain temporary previews. |
| `experiments/screening_boundary_grid/penalty_tolerances.py` | Complete 1%-grid strict final states at $R_0=3,9$, with validated eligible death and infection profiles in the `v6_penalty_tolerances_v1` owner. The adjacent submitter and client manage the held job graph and curated figure follow-up. |
| `config/experiments/screening_tolerances_v1.second_wave_configuration.py.txt` | Exact historical configuration bytes used to verify the two frozen source manifests when rendering the four accepted screening penalty tolerance overviews. |
| `experiments/first_opt_dynamics/slurm/` | Bounded full-node compute-array and post-processing launchers for the declared BSCC dependency chain. |
| `experiments/first_opt_screening_dynamics/` | United States fixed-total screening first-opt experiment with fixed and vaccination/buffer-screening continuation stages, compressed shards, hard validation, aggregation, and provenance. |
| `experiments/first_opt_screening_dynamics/slurm/` | Full-node compute-array and post-processing launchers for the six-node screening continuation DAG. |
| `experiments/free_npi_on_screening_continuations/` | Independent 303-cell-per-version vaccination and transitional-screening continuation of validated matched-total NPI-on free-screening policies; exact matching validated fixed-total continuations can be reused, with all other cells computed and validated in new result trees. |
| `experiments/free_npi_on_screening_continuations/slurm/` | BSCC compute-array and hard validation/aggregation launchers for the separate free NPI-on continuation DAG. |
| `experiments/free_screening_dynamics/` | Independent local United States free screening `v5`–`v7` second-opt followed by same-population-weighted-total first-opt study, using calibrated shape-3 Weibull unit-detection survival, resumable cell aggregation, and independent validation. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_ensemble.py` | Seeds and verifies a shared v6 eight-age susceptible sample, runs free second-opt on the 20 objective-by-$R_0$ cases, and validates the final-burden aggregate. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_submit.py`, `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_ensemble.sbatch`, `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_client.py` | Stage and launch the isolated BSCC runtime and synchronize accepted output, accounting, and logs. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_critical_*` | Targeted v6 review driver, branch search, isolated SLURM launcher and local result client. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_critical_extension*` | Review the 28 lower-threshold cases with the frozen search, merge both batches, and deliver the verified comparison. |
| `analysis_pipeline/scripts/build_screening_v6_susceptible_lower_bounds.py` | Extracts and verifies the 20 endpoint susceptibility bounds from the v6 infection and death final-state figure sources. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_lower_bound*` | Samples each v6 case above its own age bounds, runs the held SLURM chain and checks the accepted result and scheduler transfers. |
| `experiments/free_screening_susceptible_ensemble/free_screening_susceptible_lower_bound_review*` | Reviews 317 lower-bound restart gaps using the archived initial states, validates the derived ensemble, and delivers the comparison. |
| `analysis_pipeline/script_tmp/plot_screening_v6_susceptible_ensemble.py` | Verifies the 20,000 accepted policies and plots the infection and death distributions by baseline $R_0$ in `figures/tmp/`. |
| `analysis_pipeline/script_tmp/plot_screening_v6_susceptible_lower_bound.py` | Validates the case-specific lower-bound data and renders the corresponding two-panel preview in `figures/tmp/`. |
| `analysis_pipeline/script_tmp/plot_screening_v6_susceptible_lower_bound_review.py` | Verifies the lower-bound audit and renders paired original and reviewed distributions in `figures/tmp/`. |
| `analysis_pipeline/scripts/plot_screening_v6_susceptible_lower_bound_final_burden.py` | Renders the two-panel supplementary figure from the accepted lower-bound review. |
| `experiments/second_opt_dynamics/` | United States exact-total second-final experiment with compressed shard storage, strict replay validation, aggregation, and provenance. |
| `experiments/second_opt_dynamics/slurm/` | Twenty-element full-node compute-array and post-processing launchers for its BSCC dependency chain. |
| `experiments/second_opt_screening_dynamics/` | United States exact-total second-final screening experiment with compressed shards, strict replay validation, aggregation, and provenance. |
| `experiments/second_opt_screening_dynamics/slurm/` | Configurable full-node compute-array (20 elements by default) and post-processing launchers for its four-node BSCC dependency chain. |
| `experiments/second_wave_dynamics/` | Independent local United States free second-opt followed by matched-total first-opt experiment, including a conditional same-total second-opt refinement, configuration loading, model construction, aggregation, resumption, and independent validation. |
| `experiments/screening_case_study/` | Local, unversioned `R0=3`, 25%-weighted-total United States screening illustration comparing terminal-state prediction, first-opt and best-found second-opt, feasible alternatives, and independent trajectories; `point_kind` marks simulated samples versus display-only plateaus. |
| `experiments/two_group_screening_coupling/model.py`, `experiments/two_group_screening_coupling/run.py` | Local two-age-group v6 model and exhaustive two-rate screening grids at five or six selectable between-group contact scales and common open $R_0=3$ or $4$. Artifacts are under `outputs/two_group_screening_coupling/` in `v1/` for the 40-year age boundary and `v1_age30/` for the 30-year boundary. Runs at $R_0=4$ use `v1_r0_4/` and `v1_age30_r0_4/`, respectively. Nondefault coefficient sets append a suffix containing the selected coefficients. |
| `experiments/screening_boundary_grid/` | Direct v6/R0=3 final states: the original24 two-dimensional boundary planes and the independent full-space1% scan. `full_space.py` owns101 atomic prefixes over104,060,401 points; the adjacent submitter, batch script and serial client own its complete scheduler chain, validated synchronization and tmp-plot follow-up. `matched_on_reference.py` separately computes one exact-strength on-intervention comparator; `on_strength_grid.py` computes and validates ten such reference policies across the accepted post-loss sets' intensity range. |
| `experiments/screening_penalty_case_study/` | Local `v6`, `R0=3` comparison of three unpenalized NPI-off baselines and 45 total/fairness/older-age penalty policies, plus the independent `first_final.py` addition of 15 same-metric first-final-minimizing policies under the same five loss caps; saves selected policies, final states, natural-removal death/YLL trajectories, and separately scoped validation. |
| `experiments/screening_penalty_r0_sweep/` | Formal terminal-only `v6` sweep over 101 R0 values; each atomic cell contains three baselines, 60 loss-constrained total/fairness/older-age/first-final policies, and one bounded endpoint-only candidate pool, with hard cell validation, aggregation, aggregate validation, and provenance-gated synchronization. |
| `experiments/screening_penalty_r0_sweep/slurm/` | Production 34-chunk compute-array and post-processing launchers for the four-stage screening-penalty R0-sweep DAG. |
| `experiments/screening_transition_examples/` | Local `v6`, R0=3/initial25% time examples: current continuous-cohort day200 switch/60-day rollout using exact source-figure policies, plus preserved terminal-separated30-day examples; owns formal CSV/NPZ trajectories and validation without editing the frozen source experiment. |
| `experiments/single_group_rebound_dynamics/` | Optimizer-free one-group SIR mechanism experiment whose unversioned grid and fixed-`t=60` withdrawal comparison have separate runners, result/metadata/validation files, and logs; the example CSV is a long table containing matching `controlled_then_reopened` and `no_control` trajectories for `R0=2`. |
| `exploration_pipeline/` | Closure and screening explorations and diagnostics not promoted to the formal workflow. |
| `exploration_pipeline/prototypes/` | Percent-format Python notebooks and supporting closure/screening exploration modules, including the calibrated free-screening effectiveness sweep. |
| `exploration_pipeline/prototypes/screening_transition_threshold_refinement.py` | Resumable local low-intensity and threshold-guided transition search for the cumulative-infection band `1 < R_eff^post <= 1.6`; owns diagnostic cells/tables under `exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/` and receipts under the matching exploration log path. |
| `exploration_pipeline/outputs/` | Prototype-owned results and preview figures; generated contents are ignored. |
| `exploration_pipeline/logs/` | Prototype execution logs; generated contents are ignored. |
| `figures/` | Curated figures under `plots/` are included in Git. Top-level artwork and image exports, report figure snapshots, and temporary previews stay local. Plotting code normally belongs under `analysis_pipeline/scripts/`, with the focused screening-case plotter in `data_pipeline/`. |
| `figures/plots/` | Clean presentation plots organized by study; the new free NPI-on continuation plotter creates a dedicated child directory only after validated rendering. |
| `figures/plots/shared_model_parameters/` | Two curated shared model-parameter figures and the editable parameter table, produced by `analysis_pipeline/scripts/plot_shared_model_parameters.py`. |
| `analysis_pipeline/scripts/plot_two_group_screening_coupling.py` | Verifies accepted two-group landscapes and renders curated or preview layouts. The combined age-30, $R_0=4$ case with couplings $1,0.5,0.2,0.1,0$ defaults to the formal directory. |
| `figures/plots/two_group_screening_coupling_age30_r0_4/` | Curated two-row cumulative infection and death comparison at the 30-year age split, $R_0=4$, and five levels of between-group contact. |
| `figures/plots/screening_v6_susceptible_ensemble/` | Supplementary two-panel empirical violins for the shared-sample ensemble's merged 155-case review and the lower-bound ensemble's 317-case review. |
| `figures/plots/framework_illustration/` | Screening case-study prediction, trajectory, and age-allocation comparisons, compact redraws of the four validated v6 free-screening figures, and three 1166 × 864 compact v6 cumulative-infections trade-off figures at $R_0=2,5,8$. |
| `figures/plots/npi_off_closure_c/` | Four compact free-closure cumulative-infection views from `second_wave_dynamics/v1`, plus three fixed-intensity trade-off figures at $R_0=2,5,8$. |
| `figures/plots/npi_off_closure_d/` | Four compact free-closure deaths views and three fixed-intensity trade-off figures at $R_0=2,5,8$. Deaths use counts per 100,000 population. |
| `figures/plots/npi_off_screening_v5_c/` | Compact contact-preference and final-state figures for the v5 cumulative-infections objective. |
| `figures/plots/npi_off_screening_v5_d/` | Compact contact-preference and final-state figures for the v5 deaths objective. |
| `figures/plots/npi_off_screening_v6_c/` | Four v6 free-screening figures for cumulative infections cover final states, selected screening total, contact preference, and age allocations at baseline $R_0=4,8$. Three figures show the fixed-intensity trade-off at $R_0=2,5,8$. |
| `figures/plots/npi_off_screening_v6_d/` | Compact contact-preference and final-state figures for the v6 deaths objective, with standard 2851 × 1805 and separately named compact 648 × 480 fixed-intensity trade-off figures at $R_0=2,5,8$. |
| `figures/plots/npi_off_screening_v7_c/` | Compact contact-preference and final-state figures for the v7 cumulative-infections objective. |
| `figures/plots/npi_off_screening_v7_d/` | Compact contact-preference and final-state figures for the v7 deaths objective. |
| `figures/plots/penalty_v6_c/` | The five default v6 cumulative-infections figures cover four boundary slices at $R_0=3$; three final-state panels grouped by penalty objective (screening inequality, screening intensity, on-intervention infections), comparing 1%/2%/5% post-withdrawal loss caps and the unpenalized baseline; three penalty-reduction panels; an age-allocation example at $R_0=3$; and three contact-preference panels comparing the same caps by penalty objective over $R_0=1.1$--$11$ (the degenerate $R_0=1$ source allocation is retained but not plotted). Contact preference is `100 * (sum(rho * chi * eta) / sum(rho * chi) - sum(rho * eta))`, using all four screening bands and matched population-weighted band contacts; signed values are in percentage points, without a high-contact threshold. Final-state insets retain post-withdrawal minus on-intervention cumulative infections in percentage points. Existing canvases retain their sizes; the targeting figure is 7.2 by 2.5 inches. The full-space figures show age-specific susceptibility, contact preference, and overall screening intensity distributions for the three loss tolerances at $R_0=3$. |
| `figures/plots/resurgence_illustration/` | Single-group and eight-age uniform-contact-scale final-state grids, $R_0=2$ slices, and lifting comparisons; independent age-structured time-evolution figures use `_dynamics.png` suffixes. |
| `figures/plots/penalty_v6_d/` | Death-objective v6 penalty curves, reductions and $R_0=3$ allocation examples, with $R_0=3,9$ boundary slices and tolerance overviews. The cumulative-infections folder also has a dedicated $R_0=9$ slice and overview pair. |
| `figures/plots/sequential_vaccination_transition_v6_r0_2/` | Two v6/R0=2 p2 heatmaps retaining source subplots1/4/5, with the selected death-burden range0–350 per100,000; two time examples at initial15%/vaccine budget10% start vaccination on300 and retain later phase-final gates. The four existing image names are reused and tmp previews are preserved. |
| `figures/plots/vaccination_and_transitional_npi_closure_c/` | Fixed-total closure cumulative-infection heatmaps and three-panel post-transition burden and age susceptibility slices, with vaccine contact preference and closure setting preference views. |
| `figures/plots/vaccination_and_transitional_npi_closure_d/` | The corresponding fixed-total closure heatmaps and three-panel slices for deaths per 100,000 population and age susceptibility. |
| `figures/plots/vaccination_and_transitional_npi_screening_v5_c/` | v5 cumulative-infection heatmaps and three-panel burden and age susceptibility slices from the validated base results, matching transition companion and isolated-point latest companion. |
| `figures/plots/vaccination_and_transitional_npi_screening_v6_c/` | v6 cumulative-infection heatmaps, $R_0=3$ allocation slices, and a 5736 × 1512 pixel three-panel figure combining post-transition final-size slices at $R_0=2,4,6,8,10$ with two $R_0=4$ eight-age susceptibility panels after initial suppression and transitional screening. The curve legend sits alongside the first panel and the age panels share a vertical colorbar at the right. Both threshold types are marked and the age panels use saved intensities between them. Transition plots use the validated `transition_refinement_v1` companion, including its revised age endpoints. |
| `figures/plots/vaccination_and_transitional_npi_screening_v6_d/` | v6 death heatmaps and three-panel slices of deaths per 100,000 population and age susceptibility, including the latest validated initial-policy and dependent outcome updates. |
| `figures/plots/vaccination_and_transitional_npi_screening_v6_y/` | v6 YLL heatmaps and three-panel slices of YLL per 100,000 population and age susceptibility with the validated YLL transition companion. |
| `figures/plots/vaccination_and_transitional_npi_screening_v7_c/` | v7 cumulative-infection heatmaps and three-panel burden and age susceptibility slices from the validated base results and matching objective-specific transition companion. |
| `figures/tmp/` | Git-ignored diagnostic image output created on demand by plotters. |
| `logs/` | Formal command and scheduler logs; optimization families own experiment/version subtrees, original rebound artifacts use unversioned experiment subtrees, and age-contact-scale time evolution uses `age_contact_scale_rebound/dynamics_v1/`. |
| `outputs/` | Formal results and provenance, with versioned optimization-family and unversioned original rebound subtrees; independent age-contact-scale time evolution is isolated in `age_contact_scale_rebound/dynamics_v1/`. |
| `references/` | The literature index, per-paper source metadata, and detailed summaries are included in Git. Main PDFs and downloaded supplements stay local. |
| `reports/` | Progress report location. New reports and exports are ignored. Previously tracked reports remain in Git until explicitly removed from tracking. |
| `src/` | Reusable scientific library code used by tests, active exploration, and the active formal experiment. |
| `src/age_region_closure/` | Three public helpers for non-home closure expansion, resource weights, and closure phase-sequence prediction. |
| `src/data_loaders/` | Validated v3/schema-3.0 age-region mixing loader; no legacy or smoke branch. |
| `src/epidemiology/` | The survival, generation-interval, transmission, reproduction-number, and multigroup final-size calculations used by closure, screening, and pre-vaccination. |
| `src/final_state/` | Explicit terminal-state inputs, single/multi-phase prediction, and diagnostics; model conversion honors protected mass through `epidemic_total` and retains the lazy Torch compatibility branch. |
| `src/models/` | Parallel public `AgeRegionClosureModel` and `AgeRegionScreeningModel` concrete models. They share four-setting contact, `k`, pre-vaccination, and dynamics contracts but expose mutually exclusive closure and screening controls. |
| `src/models/_mixins/` | Five internal capability boundaries in total: age-region contacts, closure control, screening, pre-vaccination state transformation, and epidemic dynamics. Each public model composes contacts, exactly one control, pre-vaccination, and dynamics. |
| `src/optimizers/` | `search.py` owns repeated DE/SLSQP and strict validation; `closure.py` owns deterministic three-control fixed-total polygon starts, while `screening.py` owns four-control population-weighted fixed-total starts. |
| `src/prevaccination/` | Six public functions for efficacy-weighted susceptible reduction, feasible coverage, weighted totals, post-vaccination Rt, and fixed-supply/Rt-target optimization problems. |
| `src/support/` | Lazy tensor compatibility helpers required by final-state prediction. |
| `tests/` | Fast deterministic pytest checks for both public models, their separate closure/screening controls, pre-vaccination, final-state, data, exploration, and formal-experiment contracts. |
| `tests/experiments/` | Fast configuration, objective-weight, age-distribution, optimization-sequence, shard, aggregation, validation, and single-group rebound checks for all formal studies. |
| `tests/logs/` | Pytest logs; generated contents are ignored. |
| `tests/prevaccination/` | Stateless calculation and optimization-problem checks for the reusable pre-vaccination package. |
| `workflow/` | Data-only Snakemake rules and the local execution profile. |
| `workflow/profiles/local/` | Local data-workflow defaults. |
| `workflow/rules/` | Data preprocessing and validation rules only. |

## Root files

| File | Responsibility |
|---|---|
| `.gitignore` | Defines ignored environments, caches, generated data, runtime artifacts, and large scientific files. |
| `AGENTS.md` | Mandatory repository-local operating, safety, documentation, remote-access, and SLURM rules. |
| `pytest.ini` | Pytest discovery and test-owned log/cache/temp paths. |
| `README.md` | English project entry point and current-state overview. |
| `README.zh-CN.md` | Chinese semantic mirror of the project entry point. |
| `sync_to_server.ps1` | Guarded one-way deployment of the local code tree, required inputs, tests, documentation, and curated assets to the authorized BSCC project root; it preserves server runtime artifacts and environments. |
| `Snakefile` | Root Snakemake entry point; its default target builds the three complete validated data products. |

## Artifact flow

```text
exploration_pipeline/prototypes/
    -> exploration_pipeline/outputs/
    -> reusable calculations may be promoted into src/

exploration_pipeline/prototypes/20260909_us_free_screening_effectiveness_sweep.py
    + experiments/free_screening_dynamics/ + src/ + validated data_assets/
    -> exploration_pipeline/outputs/free_screening_effectiveness_sweep/{cells,summary.csv,profile_calibration.csv,validation.json,run_metadata.json,*.png}
    -> exploration_pipeline/logs/free_screening_effectiveness_sweep/
    -> no formal outputs, logs, or root-level figures

exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/
    + unchanged outputs/first_opt_screening_dynamics/v6/ source aggregate
    -> analysis_pipeline/scripts/screening_transition_refinement.py
    -> outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/{cells,source_curves.csv,summary.csv,run_metadata.json,validation.json}
    -> logs/first_opt_screening_dynamics/v6/transition_refinement_v1/{source_validation.json,source_review.json,extra_direction_review.json}
    -> cumulative panel and R0=3 allocation-slice plotters (--transition-only)
    -> three revised PNGs in figures/plots/vaccination_and_transitional_npi_screening_v6_c/
    -> original v6 summary/shards/receipts and exploratory source retained

outputs/first_opt_screening_dynamics/v{5,6,7}/ + unchanged configs/inputs
    -> exploration_pipeline/prototypes/screening_transition_objective_refinement.py
    -> exploration_pipeline/{outputs,logs}/screening_transition_objective_refinement/v1/
    -> analysis_pipeline/scripts/screening_transition_objective_refinement.py
    -> outputs/first_opt_screening_dynamics/<version>/transition_refinement_<objective>_v1/
    -> plot_vaccination_transition_panels --transition-only
    -> eight updated transition PNGs across v5_c/v7_c/v6_d/v6_y
    -> original aggregates, v6_c and sixteen other same-set PNGs retained

references/
    -> assumptions, validation targets, and interpretation

Snakefile + config/preprocessing/ + workflow/rules/data.smk
    -> data_assets/
    -> data_pipeline/logs/

config/experiments/second_wave_dynamics.json
    + experiments/second_wave_dynamics/ + src/ + validated data_assets/
    -> outputs/second_wave_dynamics/v1/
    -> logs/second_wave_dynamics/v1/

config/experiments/free_screening_dynamics_{v5,v6,v7}.json
    + experiments/free_screening_dynamics/ + src/ + validated data_assets/
    -> outputs/free_screening_dynamics/{v5,v6,v7}/{cells,summary.csv,age_distributions.csv,run_metadata.json,validation.json}
    -> logs/free_screening_dynamics/{v5,v6,v7}/

config/experiments/free_screening_dynamics_v6.json
    + experiments/screening_boundary_grid/ + experiments/free_screening_dynamics/model.py
    + src/ + validated United States data_assets/
    -> outputs/screening_boundary_grid/v6_r0_3/{case_*.npz,cases.csv,run_metadata.json,validation.json}
    -> logs/screening_boundary_grid/v6_r0_3/
    -> --grid-count n uses separate v6_r0_3_grid_n/ trees when n differs from 101

config/experiments/screening_penalty_case_study_v6_r0_3.json
    + config/experiments/free_screening_dynamics_v6.json
    + experiments/screening_penalty_case_study/ + src/ + validated United States data_assets/
    -> outputs/screening_penalty_case_study/v6_r0_3/optimization/{objective}.json
    -> experiments/screening_penalty_case_study/selection.py shares and refines raw candidates
    -> outputs/screening_penalty_case_study/v6_r0_3/selected_policies.json
    -> outputs/screening_penalty_case_study/v6_r0_3/{policies.csv,penalty_comparison.csv,final_states.npz,trajectories,trajectories_index.csv,trajectory_comparison.csv,run_metadata.json,validation.json}
    -> logs/screening_penalty_case_study/v6_r0_3/

experiments/screening_penalty_case_study/seed_extension.py
    + original screening_penalty_case_study/v6_r0_3 artifacts and unchanged scientific source
    -> outputs/screening_penalty_case_study/v6_r0_3/extensions/{183ee9b6eb9ea52cc3ce_seed_1e-10.npz,183ee9b6eb9ea52cc3ce_seed_1e-12.npz,metadata.json,validation.json}
    -> logs/screening_penalty_case_study/v6_r0_3/seed_extension.log
    -> original primary trajectories, metadata, and invalid main validation remain unchanged

experiments/screening_penalty_case_study/first_final.py
    + original screening_penalty_case_study/v6_r0_3 baselines and candidates
    + unchanged v6 scientific configuration and model/trajectory code
    -> outputs/screening_penalty_case_study/v6_r0_3/first_final/{optimization,selected_policies.json,policies.csv,penalty_comparison.csv,final_states.npz,trajectories,trajectories_index.csv,trajectory_comparison.csv,metadata.json,validation.json}
    -> logs/screening_penalty_case_study/v6_r0_3/first_final/
    -> 15 added policies; original 48 policies, baselines, and 57 artifact hashes preserved

experiments/screening_penalty_case_study/first_final_seed_check.py
    + first_final/ policies, original 1e-10 seed checks, and unchanged trajectory model
    -> outputs/screening_penalty_case_study/v6_r0_3/first_final/seed_checks/{*_seed_1e-12.npz,metadata.json,validation.json}
    -> logs/screening_penalty_case_study/v6_r0_3/first_final/seed_checks.log
    -> two-policy diagnostic preserves all 26 added artifacts and their invalid full receipt

config/experiments/screening_penalty_r0_sweep_v6.json
    + experiments/screening_penalty_case_study/terminal_sweep.py
    + experiments/screening_penalty_r0_sweep/ + src/ + validated United States data_assets/
    -> 34-chunk compute array -> cells_validation.json -> aggregate -> validation.json
    -> outputs/screening_penalty_r0_sweep/v6/{cells,summary.csv.gz,penalty_comparison.csv.gz,age_distributions.csv.gz,final_states.npz,run_metadata.json,validation.json}
    -> logs/screening_penalty_r0_sweep/v6/{receipts,slurm,sync}/
    -> 101 R0 cells, 6,363 policies, 25,452 policy-by-penalty rows, 101,808 phase-by-age rows; endpoint pool <=10,000/cell; no trajectories

experiments/screening_case_study/ + src/ + validated United States data_assets/
    -> outputs/screening_case_study/{policies.csv,age_final_states.csv,trajectories.csv,metadata.json}
    -> logs/screening_case_study/run.log
    -> analysis_pipeline/scripts/plot_screening_case_study.py
    -> figures/plots/framework_illustration/screening_case_study_{prediction,first_opt,second_opt}.png
    -> analysis_pipeline/scripts/plot_screening_case_study_allocations.py
    -> figures/plots/framework_illustration/screening_case_study_allocations.png

outputs/free_screening_dynamics/v6/ + validated United States reciprocal contacts
    -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c_compact.py
    -> figures/plots/framework_illustration/npi_off_screening_v6_c_*_compact.png

experiments/single_group_rebound_dynamics/
    + src/final_state/
    -> run_grid
        -> outputs/single_group_rebound_dynamics/{final_state_grid.csv,final_state_grid_metadata.json,final_state_grid_validation.json}
        -> logs/single_group_rebound_dynamics/grid.log
    -> run_withdrawal_example
        -> outputs/single_group_rebound_dynamics/{withdrawal_example.csv,withdrawal_example_metadata.json,withdrawal_example_validation.json}
           scenario={controlled_then_reopened,no_control}
        -> logs/single_group_rebound_dynamics/withdrawal_example.log

experiments/age_contact_scale_rebound/
    + validated reciprocal United States age contacts and population + src/
    -> run.py --stage grid
        -> outputs/age_contact_scale_rebound/{final_state_grid.csv,grid_metadata.json,grid_validation.json}
    -> run.py --stage example
        -> outputs/age_contact_scale_rebound/{withdrawal_example.csv,example_metadata.json,example_validation.json}
           scenario={controlled_then_reopened,no_npi}
    -> logs/age_contact_scale_rebound/
    -> dynamics.py + dynamics_run.py
        -> slurm/submit_dynamics.py -> slurm/dynamics.sbatch
        -> preflight -> time-evolution array -> hard cell validation -> aggregate -> hard aggregate validation
        -> outputs/age_contact_scale_rebound/dynamics_v1/
        -> logs/age_contact_scale_rebound/dynamics_v1/
        -> sync_dynamics_from_server.ps1 -> matching local validated subtrees

config/experiments/first_opt_dynamics_v2.json
    + experiments/first_opt_dynamics/ + src/ + validated data_assets/
    -> fixed compressed shards -> hard fixed validation
    -> continuation compressed shards -> hard continuation validation
    -> outputs/first_opt_dynamics/v2/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    -> logs/first_opt_dynamics/v2/

config/experiments/first_opt_dynamics_v2_equal_settings.json
    + experiments/closure_equal_settings/ + validated data_assets/
    -> fixed array -> validation -> continuation array -> validation -> aggregate -> validation
    -> outputs/first_opt_dynamics/v2_equal_settings/
    -> logs/first_opt_dynamics/v2_equal_settings/
config/experiments/second_wave_dynamics_v1_equal_settings.json
    + experiments/second_wave_dynamics/ + pinned contact-weighted reference
    -> local free and matched search -> independent validation
    -> outputs/second_wave_dynamics/v1_equal_settings/
    -> logs/second_wave_dynamics/v1_equal_settings/
    fixed and free validated outputs -> analysis_pipeline/scripts/plot_closure_equal_settings.py
        -> figures/tmp/closure_equal_settings/

config/experiments/closure_penalty_contact_v1.json
    + experiments/closure_penalty/ + validated contact inputs and reference candidates
    -> preflight -> complete grid scan -> scan aggregate -> penalty sweep -> sweep aggregate -> validate
    -> outputs/closure_penalty/contact_v1/{summary.csv.gz,grid.npz,grid_candidates.json,scan_validation.json,sweep_validation.json,validation.json}
    -> logs/closure_penalty/contact_v1/
    validated outputs -> analysis_pipeline/scripts/plot_closure_penalty.py
        -> figures/plots/{penalty_closure_c,penalty_closure_d}/

config/experiments/second_opt_dynamics_v1.json
    + experiments/second_opt_dynamics/ + src/ + validated data_assets/
    -> second-opt compressed shards -> strict cell validation
    -> outputs/second_opt_dynamics/v1/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    -> logs/second_opt_dynamics/v1/

config/experiments/first_opt_screening_dynamics_{v5,v6,v7}.json
    + experiments/first_opt_screening_dynamics/ + src/ + validated data_assets/
    -> fixed compressed shards -> hard fixed validation
    -> continuation compressed shards -> hard continuation validation
    -> outputs/first_opt_screening_dynamics/{v5,v6,v7}/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    -> logs/first_opt_screening_dynamics/{v5,v6,v7}/

config/experiments/second_opt_screening_dynamics_{v5,v6,v7}.json
    + experiments/second_opt_screening_dynamics/ + src/ + validated data_assets/
    -> second-opt compressed shards -> strict cell validation
    -> outputs/second_opt_screening_dynamics/{v5,v6,v7}/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    -> logs/second_opt_screening_dynamics/{v5,v6,v7}/

config/experiments/free_npi_on_screening_continuations_{v5,v6,v7}.json
    + validated outputs/free_screening_dynamics/{v5,v6,v7}/ cells
    + exactly matching validated outputs/first_opt_screening_dynamics/{v5,v6,v7}/ continuation cells when available
    + experiments/free_npi_on_screening_continuations/ + src/
    -> reuse manifest -> compute array -> hard cell validation -> aggregate -> aggregate validation
    -> outputs/free_npi_on_screening_continuations/{v5,v6,v7}/{summary.csv,age_distributions.csv,run_metadata.json,validation.json}
    -> logs/free_npi_on_screening_continuations/{v5,v6,v7}/

validated formal-result analysis:
    outputs/first_opt_dynamics/v2/summary.csv.gz
    outputs/second_opt_dynamics/v1/summary.csv.gz
        -> shared validated grid and receipt checks
            -> analysis_pipeline/scripts/plot_first_opt_dynamics_heatmaps.py
            -> figures/first_opt_dynamics_v2_*_heatmaps.png
            -> analysis_pipeline/logs/matplotlib/

    outputs/second_wave_dynamics/v1/summary.csv
    outputs/free_screening_dynamics/{v5,v6,v7}/summary.csv
        -> analysis_pipeline/scripts/plot_free_intervention_final_states.py --screening-version v5|v6|v7
        -> figures/free_closure_screening_v{5,6,7}_final_states_vs_r0.png
    outputs/free_screening_dynamics/v6/{summary.csv,run_metadata.json,validation.json}
    + data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/complete.npz
        -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c.py
        -> figures/plots/npi_off_screening_v6_c/npi_off_screening_v6_c_{final_states,screening_total,contact_preference,r0_4_8_allocations}.png
    outputs/screening_boundary_grid/v6_r0_<R0>_fixed_strength_tradeoff<suffix>_v1/{points.npz,validation.json}
        -> analysis_pipeline/scripts/plot_screening_fixed_strength_tradeoff.py --r0 <R0> --objective <objective>
        -> figures/plots/npi_off_screening_v6_<c_or_d>/npi_off_screening_v6_<c_or_d>_r0_<R0>_fixed_strength_tradeoff.png
        -> add --compact for _compact.png under framework_illustration/ (infections) or npi_off_screening_v6_d/ (deaths)
    outputs/free_screening_dynamics/{v5,v6,v7}/{summary.csv,run_metadata.json,validation.json}
    + data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/complete.npz
        -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c_compact.py --case v5_c|v5_d|v6_d|v7_c|v7_d
        -> figures/plots/npi_off_screening_<case>/npi_off_screening_<case>_{contact_preference,final_states}.png
    outputs/second_wave_dynamics/v1/{summary.csv,run_metadata.json,validation.json}
    + matching United States reciprocal contacts by setting
        -> analysis_pipeline/scripts/plot_npi_off_closure.py --objective cumulative_infections|deaths
        -> figures/plots/npi_off_closure_{c,d}/npi_off_closure_{c,d}_*.png
    accepted second_wave_dynamics/v1 policies + matched reciprocal contacts
        -> experiments/second_wave_dynamics/fixed_strength_tradeoff.py
        -> outputs/closure_fixed_strength_tradeoff/v1/r0_<R0>_<objective>/{points.npz,validation.json}
        -> analysis_pipeline/scripts/plot_closure_fixed_strength_tradeoff.py
        -> figures/plots/npi_off_closure_{c,d}/npi_off_closure_{c,d}_r0_{2,5,8}_fixed_strength_tradeoff.png
    validated outputs/free_npi_on_screening_continuations/v6/{summary.csv,run_metadata.json,validation.json}
    + validated outputs/free_screening_dynamics/v6/{summary.csv,run_metadata.json,validation.json}
        -> analysis_pipeline/scripts/plot_free_npi_on_screening_continuations.py --version v6 --objective cumulative_infections
        -> figures/plots/free_npi_on_screening_continuations/free_npi_on_screening_continuations_v6_cumulative_infections.png (after rendering)

    outputs/first_opt_screening_dynamics/{v5,v6,v7}/summary.csv.gz
    outputs/second_opt_screening_dynamics/{v5,v6,v7}/summary.csv.gz
        -> shared validated grid and receipt checks
            -> analysis_pipeline/scripts/plot_first_opt_dynamics_heatmaps.py --intervention screening_v5|screening_v6|screening_v7
            -> figures/first_opt_screening_dynamics_v{5,6,7}_*_heatmaps.png
            -> analysis_pipeline/logs/matplotlib/

    outputs/first_opt_screening_dynamics/v6/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    + outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/ (cumulative transition companion)
    + data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/complete.npz
        -> analysis_pipeline/scripts/plot_screening_v6_cumulative_panels.py
        -> screened NPI-on R0=1 and post-first-lift Rt=1 threshold contours
        -> figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_*.png
        -> analysis_pipeline/logs/matplotlib/

    outputs/screening_penalty_r0_sweep/v6/{summary.csv.gz,penalty_comparison.csv.gz,run_metadata.json,validation.json}
        -> analysis_pipeline/script_tmp/plot_screening_penalty_r0_sweep.py
        -> figures/tmp/screening_penalty_v6_r0_sweep_*.png (13 temporary R0 comparisons; display caps 1%/2%/5%)
        -> analysis_pipeline/logs/screening_penalty_r0_sweep/{matplotlib,render_metadata.json}
        -> three objectives and baseline/total/fairness/older-age/first-final strategies; includes three 2-by-4 penalty-versus-unpenalized figures and one 3-by-4 reduction overview; synchronized zero-error production input; no trajectories

    outputs/screening_boundary_grid/v6_r0_3/
        + outputs/screening_penalty_r0_sweep/v6/{summary.csv.gz,penalty_comparison.csv.gz}
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py
        -> boundary selects cumulative infections at R0=3. Final-state and contact-preference panels group 1%/2%/5% loss-cap curves and the reference by penalty. Final-state insets show infections added after withdrawal. Allocation examples select the R0=3 sweep policies.
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_{boundary_slices,final_states,allocations,allocation_examples,high_contact_preference}.png
        -> analysis_pipeline/logs/penalty_v6_c/{matplotlib/,render_metadata.json}; manifest separates boundary_source and r0_sweep_source plus contact provenance and five per-figure selections
           allocation_examples_render_metadata.json records the scoped R0=3 example render

    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --susceptible-by-age
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_susceptible_by_age.png
        -> analysis_pipeline/logs/penalty_v6_c/susceptible_by_age_render_metadata.json
    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        + original contact input pinned by the full-space manifest
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --contact-preference-by-tolerance
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_contact_preference_by_tolerance.png
        -> analysis_pipeline/logs/penalty_v6_c/contact_preference_by_tolerance_render_metadata.json
    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        + population shares and screening groups pinned by the full-space manifest
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --screening-intensity-by-tolerance
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_screening_intensity_by_tolerance.png
        -> analysis_pipeline/logs/penalty_v6_c/screening_intensity_by_tolerance_render_metadata.json
    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        + the saved unpenalized reference, population weights and contact input
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --tolerance-distributions
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_distributions.png
        -> analysis_pipeline/logs/penalty_v6_c/tolerance_distributions_render_metadata.json
    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        + the saved unpenalized reference
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --final-size-by-tolerance
        -> figures/plots/penalty_v6_c/screening_penalty_v6_c_final_size_by_tolerance.png
        -> analysis_pipeline/logs/penalty_v6_c/final_size_by_tolerance_render_metadata.json
    outputs/screening_boundary_grid/v6_r0_3_full_space_v1/{feasible.npz,aggregate.json,validation.json}
        or outputs/screening_boundary_grid/v6_penalty_tolerances_v1/
        + the original manifest and its historical configuration snapshot
        + the saved unpenalized reference, population weights and contact input
        -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py --tolerance-overview --r0 {3,9}
        -> figures/plots/penalty_v6_{c,d}/ (age susceptibility and six strategy and outcome panels)
        -> analysis_pipeline/logs/penalty_v6_{c,d}/ (render metadata)

    outputs/single_group_rebound_dynamics/final_state_grid.csv
        -> analysis_pipeline/scripts/plot_single_group_final_state_grid.py
        -> figures/plots/resurgence_illustration/single_group_final_state_grid.png
        -> analysis_pipeline/scripts/plot_single_group_r0_2_final_size_slice.py
        -> figures/plots/resurgence_illustration/single_group_r0_2_final_size_slice.png

    outputs/single_group_rebound_dynamics/withdrawal_example.csv
        -> analysis_pipeline/scripts/plot_single_group_withdrawal_example.py
        -> overlay controlled_then_reopened and no_control cumulative trajectories
        -> figures/plots/resurgence_illustration/single_group_withdrawal_example.png

    outputs/age_contact_scale_rebound/{final_state_grid.csv,withdrawal_example.csv}
        + corresponding metadata and validation receipts
        -> analysis_pipeline/scripts/plot_age_contact_scale_rebound.py
        -> figures/plots/resurgence_illustration/age_contact_scale_{final_state_grid,r0_2_final_size_slice,lift_example}.png

    outputs/age_contact_scale_rebound/dynamics_v1/ validated aggregate
        -> analysis_pipeline/scripts/plot_age_contact_scale_dynamics.py
        -> figures/plots/resurgence_illustration/age_contact_scale_{final_state_grid,r0_2_final_size_slice}_dynamics.png

superseded formal screening configurations, results, logs, and thirteen figures
are archived locally; current code and fresh clones do not depend on them

other analysis may write derived plot-ready data to analysis_pipeline/outputs/
before rendering final images to figures/
```

Update this inventory whenever a Git-visible directory is added, removed,
renamed, or assigned a different responsibility.

## Joint vaccination and transition grid

`experiments/joint_vaccination_transition/` owns configuration loading, source
preparation, objective-specific joint search, row-bundle validation and
aggregation; `slurm/` owns the five-stage dependency graph. Results and logs use
`outputs/joint_vaccination_transition/v1/` and
`logs/joint_vaccination_transition/v1/`. The temporary plotter
`analysis_pipeline/script_tmp/plot_joint_vaccination_transition.py` owns
`figures/tmp/joint_vaccination_transition_v1/` and its analysis log directory.
See [the experiment guide](../experiments/joint_vaccination_transition/README.md).

The same package's `recovery.py` owns adoption audits and explicit inherited
provenance. `config/experiments/joint_vaccination_transition_v1_recovery1.json`
selects isolated `outputs/joint_vaccination_transition/v1_recovery1/` and
`logs/joint_vaccination_transition/v1_recovery1/` roots. Preserved manifests and
checkpoint evidence belong to the recovery output's `provenance/` directory;
runtime caches remain in its log tree. Original `v1` artifacts are read-only
sources for recovery, and the temporary figure destination remains unchanged.

The retired scientific final-policy refinement retains `refinement_configuration.py`,
`grid_refinement.py` and `refinement_run.py` within the existing experiment
package, with `slurm/submit_refinement.py`, `slurm/refinement.sbatch` and
`sync_refinement_from_server.ps1` for its isolated five-stage execution. Results
and logs for the `user_abandoned` v3 run remain under
`joint_vaccination_transition/v3_refinement` under the respective existing roots;
accepted v2 results remain immutable seeds. The v3 log root owns the pinned
`v2_source_snapshot.json` ledger and `source_snapshots/v2/` source bytes.
The temporary plotting entry point is
`analysis_pipeline/script_tmp/plot_joint_vaccination_transition_refined.py`; it
is retained as code but is not an active replacement-rendering task: full v3
acceptance was never achieved. Preserve the 45 v2 temporary images, 35 curated
images, 33 successful v3 computations and both p1 previews without deleting data.
`analysis_pipeline/script_tmp/analyze_joint_vaccination_transition_refined.py`
owns version-selected numerical comparisons and their analysis receipts.
This introduces no new Git-visible directory or ownership category. Retirement
does not remove or move any artifact. A separate user authorization now creates
`v4_targeted`, described below; it does not reopen any old scheduler job.
The independently running sequential restart uses the isolated v2_restart workflow.

The new joint follow-up adds `targeted_plan.py`, `targeted.py` and
`targeted_run.py` to the existing experiment package. The first freezes a
metadata-only coordinate plan; the latter modules own bounded targeted search,
independent auditing and the new attempt's stages. Its configuration and frozen
plan are `config/experiments/joint_vaccination_transition_v4_targeted.json` and
`joint_vaccination_transition_v4_targeted.plan_v2.json` in that same directory.
Outputs and logs use `joint_vaccination_transition/v4_targeted/` below their
existing roots. Future accepted temporary figures have the separate
`figures/tmp/joint_vaccination_transition_v4_targeted/` destination, with analysis
receipts under `analysis_pipeline/logs/joint_vaccination_transition/v4_targeted/`.
No existing result owner or protected data directory is changed.

`environment_setup/deploy_additive.py` is the narrowly scoped new-file deployer
used by `sync_to_server.ps1 -AdditiveManifest`; it is not an environment installer.
Its manifests and local/remote transfer evidence are owned by
`logs/joint_vaccination_transition/v4_targeted/deployment/`. The new
`experiments/joint_vaccination_transition/slurm/targeted_submit.py` and
`targeted.sbatch` own the held 17-task chain and serial chunk groups. All existing
sequential scientific modules and the ordinary synchronization queue guard stay
unchanged.
The active accepted chain is 38517402 -> 38517403[0-12]%13 -> 38517404 -> 38517405
-> 38517406. Its separate `release_existing_38517402.json` receipt in the new
submissions owner binds the preserved original submission and one actual release;
this administrative evidence is not a scientific-completion receipt.

## Independent sequential restart

The current pair continuation uses `repair_pair.py`, `repair_pair_run.py`,
`repair_pair_sync.py` and `repair_pair_transport.py`, with configuration
`config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.json`.
It owns `{outputs,logs}/sequential_vaccination_transition/v2_restart_repair0_12_r1/`.
Its six-task graph repairs C0/12 while preserving accepted B,33 original
combinations and the completed repair24. The new mixed36-result validator and
aggregate precede matching local synchronization. Result-only
`analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_repair_pair.py`
uses the unchanged final figure destination and a new analysis receipt owner at
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/`.
Existing original/repair24 source modules, output trees, manifests and figures
remain intact; no new Git-visible directory or test tier is introduced.

The independent chunk16 spot repair uses `repair16_spots.py`,
`repair16_spots_run.py` and configuration
`config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.json`.
It owns `{outputs,logs}/sequential_vaccination_transition/v2_restart_repair16_spots_r1/`.
The three balanced12-element arrays and four serial gates search, synchronously
propagate, independently audit and validate only the 552-cell death-objective
rectangle. `environment_setup/deploy_additive.py` recognizes an exact seven-file
spot scope and protects the original, repair24 and active pair manifests and
receipts. No existing source or result file is overwritten.

`experiments/sequential_vaccination_transition/simple_run.py` and `simple_grid.py`
own the original `v2_restart` five-stage execution and per-combination B/C epochs.
The existing `optimization.py`, `rounds.py`, `certificates.py` and `sources.py`
provide scientific search, independent audit, analytical proof and accepted-source
verification. New configuration is
`config/experiments/sequential_vaccination_transition_v2_restart.json`.
The v1 configuration remains a pinned read-only source recipe; its `run.py`,
`runtime.py`, `grid.py`, `streamed_grid.py` and original scheduler adapter are
preserved retired orchestration. Historical exploration prototypes and artifacts
remain under their original `exploration_pipeline/` owners.

The original artifact flow is pinned accepted source -> preflight -> 36 independent
B-search/audit/freeze/C-search/audit tasks -> hard cell validation -> aggregate
-> hard aggregate validation -> matching local synchronization -> temporary
figures. Formal outputs/logs stay under
`{outputs,logs}/sequential_vaccination_transition/v2_restart/`.
`analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart.py`
owns result-only rendering; images go to
`figures/tmp/sequential_vaccination_transition_v2_restart/` and plot receipts to
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart/`.
No new top-level directory or independent test tier is introduced.

The explicitly requested partial consumer is
`experiments/sequential_vaccination_transition/partial_sync.py`, with rendering
in `analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart_partial.py`.
It uses isolated `{outputs,logs}/sequential_vaccination_transition/v2_restart_partial_p1/`
snapshot owners, `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`
images and `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/`
plot receipts. It consumes only completed combinations and does not alter the
active experiment graph, scientific source or final-result ownership.

The mixed-source follow-up uses
`experiments/sequential_vaccination_transition/partial_mixed_sync.py`. The p2
plotter is `analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart_partial_p2.py`.
Its isolated owners are `{outputs,logs}/sequential_vaccination_transition/v2_restart_partial_p2/`,
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/` and the
matching `analysis_pipeline/logs/` directory. It records 34/36 diagnostic output
without changing the final repair-pair graph or the original p1 snapshot.

The curated selection entry point is
`analysis_pipeline/scripts/plot_sequential_v6_r0_2_selected.py`. It owns the
three-panel heatmaps in `figures/plots/sequential_vaccination_transition_v6_r0_2/`
and uses `v6_r0_2_selected_p2` under analysis `outputs/` and `logs/` for CSVs,
selected source cells and render records. It reads original p2 deaths chunk13
and the accepted cumulative-infections chunk12 addition.
`experiments/sequential_vaccination_transition/time_examples_immediate_c.py`
owns the current prescribed time simulations under formal
`{outputs,logs}/sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c/`.
The result-only time plotter validates those curves/arrays and writes derived
curve/allocation CSVs and receipts under matching analysis owners. The same two
curated time PNG names show vaccination300–400, immediate transitional NPI at400
with a single10-per100,000 introduction, withdrawal800 and observation end1000.

`experiments/sequential_vaccination_transition/time_comparisons.py` adds direct
withdrawal300 and vaccine-only withdrawal400 using the saved phase prefixes,
with the same day400 exposure and day1000 observation horizon. Its isolated
formal data/log owners are
`{outputs,logs}/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/`.
`analysis_pipeline/scripts/plot_sequential_v6_r0_2_comparisons.py` reads those
completed trajectories and accepted B/grid results to add four comparison PNGs
in the same curated folder, retaining all four originals and their widths.
Derived heatmap/curve/allocation CSVs and render records use matching
`analysis_pipeline/{outputs,logs}/sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/`
owners. These comparison figures have five heatmap panels or three time paths.

The preceding60-day immediate-transition data, completion, derived CSVs, receipt,
code and PNGs are retained under the formal log's `before_fixed100/` archive.
Earlier delayed-transition observations/full tails remain under
`v6_r0_2_time_examples_observation500` and `v6_r0_2_time_examples_converged` owners,
including the former analysis log's `before_immediate_c/` archive. Historical
checkpoints, failures and original p2 figures remain intact; current figures
use only the new prescribed-schedule data.

## Vaccination and transitional-NPI time examples

`config/experiments/screening_transition_examples_v6_r0_3.json` and
`experiments/screening_transition_examples/run.py` consume the validated
`outputs/first_opt_screening_dynamics/v6/` source, producing two curve datasets
under `{outputs,logs}/screening_transition_examples/v6_r0_3_initial25/`.
`analysis_pipeline/scripts/plot_screening_transition_examples.py` validates
those saved curves and adds two time-evolution figures to the existing
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/` directory.
Its image/source receipt belongs under
`analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25/`.
Focused software checks live in
`tests/experiments/test_screening_transition_examples.py`; no new top-level
directory or independent test tier is introduced.

`run_day200.py` and `scheduled_dynamics.py` add the continuous-cohort schedule
configured by `screening_transition_examples_v6_r0_3_day200_60d.json`. Its
result/execution owner is
`{outputs,logs}/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/`.
`analysis_pipeline/scripts/plot_screening_transition_examples_day200.py` owns
the two `day200` figures and a matching analysis-log receipt. Focused checks are
in `tests/experiments/test_screening_transition_examples_day200.py`.

The additional `check_withdraw500.py` entry point owns the separate
`{outputs,logs}/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/`
comparison, including its report and age-resolved trajectories. It reads the
accepted day200 baseline and leaves its curated images unchanged.

The preserved two-panel presentation entry point is
`analysis_pipeline/scripts/plot_screening_transition_time_curves.py`. It selects
the r3 vaccination result and the day500 NPI result, validates CSV curves against
their eight-age arrays, and renders two epidemic-only figures with receipt owner
`analysis_pipeline/logs/screening_transition_examples/day200_60d_withdraw500_time_curves/`.
It adds no scientific stage or data regeneration.

The current finite-window runner is
`experiments/screening_transition_examples/run_withdraw550_day700.py`, owning
`{outputs,logs}/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700/`.
It supplies the day550-withdrawal trajectory through day700.
`analysis_pipeline/scripts/plot_screening_transition_cumulative_windows.py`
selects that result and the vaccination result through day400. It owns
derived figure CSVs and render receipts under the corresponding analysis
`outputs/` and `logs/` paths ending in
`screening_transition_examples/day400_withdraw550_day700_cumulative/`, and adds
two cumulative-infection figures with separate allocation bar panels below the
time curves in the existing curated folder.
That curated directory contains nine original strategy PNGs and three current
time-evolution PNGs. Only six superseded time-evolution versions remain below
the current analysis log owner in `retired_figures/`, with a relocation manifest.
The nine non-time-evolution images retain their original paths and hashes,
verified by the restoration manifest. Previous styles and receipts remain in
the same log owner's versioned backups.

`experiments/screening_transition_examples/run_direct_withdraw200_day700.py`
owns the direct-withdrawal data-first reference under
`{outputs,logs}/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700/`.
Its result-only plotter is
`analysis_pipeline/scripts/plot_screening_direct_withdrawal.py`, with derived
curve data and a receipt under the analysis
`{outputs,logs}/screening_transition_examples/direct_withdraw200_day700_cumulative/`
owners. It adds a third current time curve to the existing curated directory;
the nine original strategy figures and both intervention curves are preserved.
The plot and derived curve stop at day500, while the formal source retains700
days. Both plotters call
`analysis_pipeline/scripts/screening_allocation_panels.py`, which renders the
recorded age allocations and writes their figure-source CSVs beside the curve
CSVs. It has no simulation or optimization responsibility. Initial/transitional
NPI use four age bands; vaccination uses the eight source age groups.
The three time figures share a1344-by-1152-pixel canvas at720dpi, matching the
same-folder single-figure size, with aligned main/allocation panels.
