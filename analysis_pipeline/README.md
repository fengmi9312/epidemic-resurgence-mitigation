# Analysis pipeline

This directory contains analysis of validated formal experiment results,
an explicitly requested isolated partial-result preview with its own subset
checks and full-validation-pending labels, and
an explicit promotion command for the validated transition-refinement
companion. Original experiment artifacts remain read-only. The active plotting
entry points are
`scripts/plot_first_opt_dynamics_heatmaps.py`, which renders the fixed-total
first-opt/second-opt comparison and continuation surfaces, and
`scripts/plot_screening_v6_cumulative_panels.py`, which renders the focused
v6 cumulative-infections sequence and contact-targeting surfaces, and
`scripts/plot_screening_v6_r0_3_allocation_slices.py`, which renders the
v6 $R_0^{\mathrm{base}}=3$ vaccination, transitional-NPI, and NPI-on allocation
views, and
`scripts/plot_npi_off_screening_v6_c.py`, which renders four v6
free-screening cumulative-infection views,
`scripts/plot_npi_off_closure.py`, which renders the corresponding four
free-closure views per objective, and
`scripts/plot_npi_off_screening_v6_c_compact.py`, which draws the compact
v6 cumulative-infection framework suite and the compact free-screening
contact-preference and final-state pairs for v5_c, v5_d, v6_d, v7_c and v7_d, and
`scripts/plot_screening_case_study.py`, which renders the saved prediction and
time-course comparisons at a fixed screening total, and
`scripts/plot_screening_case_study_allocations.py`, which renders the saved
$R_0=3$ NPI-on versus NPI-off screening allocation comparison, and
`scripts/plot_screening_v6_r0_diagnostics.py`, which renders three temporary
validated v6 final-size-versus-$R_0$ diagnostics, and
`scripts/plot_free_npi_on_screening_continuations.py`, which extends the
validated free-screening final-state comparison with vaccination and
transitional-NPI continuation outcomes in a separate figure, and
`scripts/plot_screening_penalty_v6_c.py`, which renders five curated v6
cumulative-infections penalty figures from the $R_0=3$ boundary grid and
terminal R0 sweep, including the $R_0=3$ allocation example, and
`scripts/plot_free_intervention_final_states.py`, which compares four terminal
outcomes across R0 for free closure and free screening, and
`scripts/plot_single_group_final_state_grid.py` and
`scripts/plot_single_group_withdrawal_example.py`, which independently render
the one-group first/second-final surfaces and selected withdrawal example, plus
`scripts/plot_single_group_r0_2_final_size_slice.py`, which renders their R0=2 slice.
`scripts/plot_age_contact_scale_rebound.py` independently renders the matching
eight-age uniform-contact-scale grid, R0=2 slice, and finite-day lifting
example from its saved, validated result files.
`scripts/plot_age_contact_scale_dynamics.py` separately renders the independently
simulated grid and `R0=2` slice from validated `dynamics_v1` artifacts.
`scripts/plot_control_withdrawal_schematic.py` also uses the validated withdrawal
example to render a bilingual introductory mechanism and exit-strategy schematic.
The archived temporary penalty-case plotter records the explicitly documented
main-data validation exception and labels its diagnostics accordingly.
`scripts/plot_shared_model_parameters.py` renders the shared model-input
figures and table from the formal US contact and risk data and the v5–v7 screening and
contact-weighted closure configurations. Run
`python -B -m analysis_pipeline.scripts.plot_shared_model_parameters` from
the repository root to create `population_and_contacts.png`,
`infection_timing_and_screening.png`, and the Markdown table in
`figures/plots/shared_model_parameters/`. Input and artifact checksums are
recorded in `analysis_pipeline/logs/shared_model_parameters/`.
`script_tmp/plot_screening_penalty_r0_sweep.py` is the temporary result-only
consumer for the validated terminal `v6` penalty comparison over 101 R0 values.
The archived `script_tmp/plot_penalty_v6_c_susceptible_tolerances.py` renders temporary
pre-withdrawal susceptibility diagnostics from the four saved $R_0=3$ slices.
`script_tmp/plot_screening_full_space_susceptible.py` reads the independently
validated and synchronized full-space aggregate. It plots all eligible policies
as eight-age density bins and exact empirical population-susceptibility CDFs;
no configuration is sampled or smoothed. Its outputs are
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{by_age,cdf}.png`, with
the receipt in `analysis_pipeline/logs/screening_boundary_grid/full_space_v1/`.
The same entry point with `--distribution-view` renders the grouped empirical
violin and filled-density alternative as
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{age_distributions,total_distribution}.png`.
White points show medians, thick age bars show the interquartile range, and
thin age bars retain the full observed range. All accepted configurations
contribute to0.1-pp age bins and0.025-pp total bins, without kernel smoothing.
Histogram masses are checked; `distribution_plot_receipt.json` records exact
summaries, source digests and the two additional images in the same analysis log owner.
`--overall-view` adds
`figures/tmp/screening_full_space_v6_r0_3_susceptible_overall.png` and
`overall_plot_receipt.json`. This standalone violin view verifies that the saved
total equals the population-weighted sum of the eight age fractions, uses all
eligible policies with0.025-pp empirical bins, and shows exact median/quartile/range
markers plus the weighted reference value.
`--matched-on-reference` reads the separately validated exact-strength
on-intervention optimum and adds its eight-age susceptibility and weighted
overall susceptibility as a second reference. The two additional images are
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{age,overall}_with_on_reference.png`;
the overall image uses an explicit broken y-axis. The original post-loss
tolerance sets retain their counts; the new comparator is a reference rather
than an added member of those sets. `matched_on_reference_plot_receipt.json`
binds both references, scientific validation, histogram summaries and images.
The archived `script_tmp/plot_on_strength_grid.py` separately reads the validated ten-strength
reference family and checks point hashes and age-weighted totals. It plots all
eight age fractions and the weighted overall fraction against total screening
intensity in `figures/tmp/screening_on_strength_grid_v6_r0_3_susceptible.png`.
Each line has exactly ten computed points; connecting segments are visual
guides. Its receipt belongs to
`analysis_pipeline/logs/screening_boundary_grid/on_strength_grid_v1/`.
Its `--as-reference` option reuses the full-space distribution loader and
empirical-violin renderer, overlays all ten on-intervention policies, and
retains the post-withdrawal reference. A purple color scale identifies total
intensity. Age and overall images use the suffix
`{age,overall}_with_strength_references.png` under `figures/tmp/`, with a separate
receipt owner `analysis_pipeline/logs/screening_boundary_grid/on_strength_grid_reference_v1/`.
The same union-wide reference family is shown against all three tolerance
distributions; it is not inserted into their policy sets.

`scripts/plot_screening_fixed_strength_tradeoff.py` reads the local v6
experiment for infections or deaths at $R_0=2,5,8$. It plots each allocation's
cumulative burden during screening and the increment after withdrawal.
Diagonal lines show constant final burden. Points and optimum markers share the
continuous `managua` gradient for the withdrawal reproduction number. The color
bar places its ticks on a linear scale and emphasizes $1.0$ at the dark-purple
midpoint. The plot marks the matched on-intervention optimum and the
post-withdrawal reference. Deaths are shown per 100,000 people.
The renderer writes the selected case under `figures/plots/npi_off_screening_v6_c/`
for infections or `figures/plots/npi_off_screening_v6_d/` for deaths. Without
case arguments, it renders cumulative infections at $R_0=5$. The `--preview`
flag writes the same filename under `figures/tmp/`.
All six default curated plots and the standard previews match the 3.96 × 2.508
inch screening-total figure, or 2851 × 1805 pixels at 720 DPI.
The `--compact` flag uses the 2.16 × 1.60 inch framework final-state
canvas for deaths, or 648 × 480 pixels at the default 300 DPI. The three
cumulative-infections figures scale to 1166 × 864 pixels at 300 DPI,
matching the combined height of the framework contact-preference and
final-state figures. The flag appends `_compact` to the basename and writes to
`figures/plots/framework_illustration/` for
infections or `figures/plots/npi_off_screening_v6_d/` for deaths.
Combine `--compact` and `--preview` to write the compact file under `figures/tmp/`.

`python -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_ensemble`
reads the accepted 20,000 policy results from
`outputs/free_screening_susceptible_ensemble/v1/`. The two panels show empirical
violins of final cumulative infections and deaths, each with 1,000 matched
profiles per baseline $R_0$. The dot marks the median and the thick segment
spans the interquartile range. The figure is
`figures/tmp/screening_v6_susceptible_ensemble_final_burden.png` and its receipt is
`analysis_pipeline/logs/free_screening_susceptible_ensemble/v1/plot_receipt.json`.

`python -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_critical_review`
validates the original and reviewed aggregates and audit records. It writes
`figures/tmp/screening_v6_susceptible_critical_review_comparison.png` with paired
violin distributions for both objectives at each baseline $R_0$.

`python -m analysis_pipeline.script_tmp.plot_screening_v6_susceptible_critical_extension`
checks the 155-case merged audit and writes
`figures/tmp/screening_v6_susceptible_critical_review_155_comparison.png`.
The first review figure remains available.

`python -m analysis_pipeline.scripts.plot_screening_v6_susceptible_final_burden`
renders the reviewed distributions from the same accepted aggregate into
`figures/plots/screening_v6_susceptible_ensemble/`. The supplementary panel pair
uses empirical violins with a median dot and interquartile segment.

`scripts/build_screening_v6_susceptible_lower_bounds.py` verifies the
figures' source hashes and the corresponding age distributions, then
writes the 20 post-withdrawal vectors to
`logs/free_screening_susceptible_ensemble/lower_bound_v1/reference_bounds.json`.
`script_tmp/plot_screening_v6_susceptible_lower_bound.py` reads the validated
case-specific samples and selected outcomes. Its paired infection and
death panels show the empirical distributions at each baseline $R_0$ in
`figures/tmp/screening_v6_susceptible_lower_bound_final_burden.png`.

`script_tmp/plot_screening_v6_susceptible_lower_bound_review.py` checks the
317-case audit and compares the original and reviewed lower-bound ensemble
outcomes at each $R_0$. It writes
`figures/tmp/screening_v6_susceptible_lower_bound_review_comparison.png`.

`scripts/plot_screening_v6_susceptible_lower_bound_final_burden.py` draws
the accepted lower-bound review outcomes as two final-distribution panels.
It uses all 20,000 outcomes with 317 accepted improvements and writes
`figures/plots/screening_v6_susceptible_ensemble/screening_v6_susceptible_lower_bound_final_burden.png`.
The render receipt is
`analysis_pipeline/logs/free_screening_susceptible_ensemble/lower_bound_review_v1/supplementary_plot_receipt.json`.

`scripts/plot_screening_penalty_v6_c.py --objective deaths` renders the death
penalty set from the accepted v6 sweep and boundary grid. The output and
receipt owners are `figures/plots/penalty_v6_d/` and
`analysis_pipeline/logs/penalty_v6_d/`. The deaths reduction figure
`screening_penalty_v6_d_reductions.png` uses the same 34 saved $R_0$ points at
intervals of 0.3 as the infections reduction figure. Its
shared legend sits in the upper-right open region of the on-intervention deaths
panel. Both objectives support
`--boundary-slices --r0 9` for the fixed 40–59 and 60+ pair. At either $R_0=3$
or $9$, `--all-boundary-slices` writes one compact four-panel figure per fixed
age-band pair. The two varying bands label the axes. Each panel title gives
the fixed age pair and its percentages in the form `(0–19, 20–39): (0%, 0%)`.
The filenames for the additional pairs identify the fixed bands. The `--tolerance-overview` mode also supports
the death objective at $R_0=3,9$ and cumulative infections at $R_0=9$ using
the validated `outputs/screening_boundary_grid/v6_penalty_tolerances_v1/`
aggregates. Tolerances are 1%, 2% and 5% on the selected post-withdrawal
outcome relative to its accepted unpenalized reference. The death panels
report deaths per 100,000. Every eligible policy contributes to its
empirical violins.

The four overview renders verify the saved historical configuration against
the original source records and validate the synchronized artifacts and
eligible policy counts. Pass `--output-directory` with a fresh directory
under `figures/tmp/` to render an isolated copy. The optional
`--log-directory` selects a metadata directory under
`analysis_pipeline/logs/`.

`scripts/plot_screening_penalty_v6_c.py --susceptible-by-age` uses the same
validated full-space loader and empirical violins from
`scripts/screening_susceptibility.py`. It renders the eight age groups at
the three loss tolerances with a tolerance-only legend. The figure is
`figures/plots/penalty_v6_c/screening_penalty_v6_c_susceptible_by_age.png`.
Its metadata is stored in
`analysis_pipeline/logs/penalty_v6_c/susceptible_by_age_render_metadata.json`.
The `--contact-preference-by-tolerance` mode reads the same accepted tolerance
sets and evaluates contact preference for each policy using its four screening
rates and the original contact input. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_contact_preference_by_tolerance.png`
and records the source, policy counts and quantiles in
`analysis_pipeline/logs/penalty_v6_c/contact_preference_by_tolerance_render_metadata.json`.
The `--screening-intensity-by-tolerance` mode weights each policy's four
screening rates by the corresponding population shares. It plots all
eligible policies in
`figures/plots/penalty_v6_c/screening_penalty_v6_c_screening_intensity_by_tolerance.png`
and records the inputs, counts and quantiles in
`analysis_pipeline/logs/penalty_v6_c/screening_intensity_by_tolerance_render_metadata.json`.
The `--tolerance-distributions` mode combines the three full-space violins
in a 7.2-by-2.5-inch canvas. The age panel is wider and all three panels
mark the saved unpenalized allocation with a dashed line. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_distributions.png`
and `analysis_pipeline/logs/penalty_v6_c/tolerance_distributions_render_metadata.json`.
The `--final-size-by-tolerance` mode draws on-intervention and
post-withdrawal cumulative infection distributions with a shared y-axis.
Both panels mark the saved optimal allocation. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_final_size_by_tolerance.png`
and `analysis_pipeline/logs/penalty_v6_c/final_size_by_tolerance_render_metadata.json`.
The `--tolerance-overview` mode uses the same accepted policies and saved
optimal allocation in seven panels. Age susceptibility spans the right side.
The left side shows screening inequality, overall screening intensity and
on-intervention final size in the top row. The bottom row shows contact
preference, the distribution of infections added after withdrawal and
post-withdrawal final size. It writes
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_overview.png`
and `analysis_pipeline/logs/penalty_v6_c/tolerance_overview_render_metadata.json`.

Use this ownership contract:

- `scripts/`: result transformation, validated companion promotion, and
  deterministic plotting code;
- `script_tmp/`: current preview plotters used by formal clients, tests, or
  frozen source manifests;
- `outputs/`: plot-ready tables and provenance manifests;
- `logs/`: analysis, rendering, and plotting-cache logs;
- repository-root `figures/`: final curated images, with new temporary
  diagnostics written under `figures/tmp/`.

The local `archive/2026-12-18-temporary-figures/` snapshot preserves the existing
preview images and corresponding sources under their original relative paths.
Commands marked as archived preview commands require restoring the named
plotter and any archived imports to their original paths. Restore any earlier
PNGs pinned by a saved Joint or sequential preview check to their exact paths
when replaying that check. See the [temporary figure archive section](../docs/ReproducibleWorkflow.md#temporary-figure-archive).

The local `archive/2026-12-18-unplotted-experiments/` snapshot also preserves
retired preview experiments and their derived tables and receipts. Its
manifest records the original paths for local recovery.

`scripts/plot_two_group_screening_coupling.py` renders the
two-group v6 post-withdrawal landscapes for cumulative infections and deaths.
It supports `--age-cutoff`, `--r0`, and `--couplings` selections, tighter
vertical spacing through `--tight-vertical`, and two-row output through
`--combined`. The combined 30-year split at $R_0=4$ with couplings
$1,0.5,0.2,0.1,0$ defaults to
`figures/plots/two_group_screening_coupling_age30_r0_4/`. Use
`--output-directory` with a fresh directory under `figures/tmp/` for a copy.

### Tracked figure data

Four sets of existing tables are included with the source code under `outputs/`
in this directory:

- `screening_transition_examples/` contains the direct-withdrawal,
  vaccination, and transitional-screening figure curves and allocations.
- `sequential_vaccination_transition/v6_r0_2_selected_p2/` contains the two
  grid CSVs from the validated p2 selection and its `selected_points.json`.
- `sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/` contains
  the comparison heatmaps, time curves, and allocation tables.
- `sequential_vaccination_transition/v6_r0_2_time_examples_immediate_c/`
  contains the prescribed-schedule curves and allocation tables.

The exact file list is maintained in the root `.gitignore`. Saved tables retain
their original bytes. Earlier presentation copies and render receipts stay
local. Some rendering commands also require formal experiment results or
validation receipts in the repository-root `outputs/` and `logs/`.

The dependency direction remains one-way:

```text
outputs/{first_opt_dynamics/v2,second_opt_dynamics/v1}/
    -> analysis_pipeline/scripts/ -> figures/
                                  \-> analysis_pipeline/logs/
                                  \-> analysis_pipeline/outputs/ when a derived table is needed

outputs/{second_wave_dynamics/v1,free_screening_dynamics/v5|v6|v7}/
    -> analysis_pipeline/scripts/ -> figures/

outputs/first_opt_dynamics/v2/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    + matching validated United States reciprocal contacts by setting
    -> analysis_pipeline/scripts/plot_closure_vaccination_transition_panels.py
    -> figures/plots/vaccination_and_transitional_npi_closure_{c,d}/

outputs/first_opt_screening_dynamics/v6/{summary.csv.gz,age_distributions.csv.gz,run_metadata.json,validation.json}
    + matching validated United States reciprocal contact input
    -> analysis_pipeline/scripts/plot_screening_v6_cumulative_panels.py
    -> figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_*.png
    -> analysis_pipeline/scripts/plot_screening_v6_r0_3_allocation_slices.py
    -> figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_{vaccination,transitional_npi}_slice.png
    -> figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_npi_on_allocations.png

outputs/free_screening_dynamics/v6/{summary.csv,run_metadata.json,validation.json}
    + matching validated United States reciprocal contact input
    -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c.py
    -> figures/plots/npi_off_screening_v6_c/npi_off_screening_v6_c_{final_states,screening_total,contact_preference,r0_4_8_allocations}.png
    -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c_compact.py
    -> figures/plots/framework_illustration/npi_off_screening_v6_c_*_compact.png

outputs/screening_boundary_grid/v6_r0_<R0>_fixed_strength_tradeoff<suffix>_v1/{points.npz,validation.json}
    -> analysis_pipeline/scripts/plot_screening_fixed_strength_tradeoff.py --r0 <R0> --objective <objective>
    -> figures/plots/npi_off_screening_v6_<c_or_d>/npi_off_screening_v6_<c_or_d>_r0_<R0>_fixed_strength_tradeoff.png
    -> add --compact for the _compact.png version under framework_illustration/ or npi_off_screening_v6_d/

outputs/free_screening_dynamics/{v5,v6,v7}/{summary.csv,run_metadata.json,validation.json}
    + matching validated United States reciprocal contact input
    -> analysis_pipeline/scripts/plot_npi_off_screening_v6_c_compact.py --case v5_c|v5_d|v6_d|v7_c|v7_d
    -> figures/plots/npi_off_screening_<case>/npi_off_screening_<case>_{contact_preference,final_states}.png

outputs/second_wave_dynamics/v1/{summary.csv,run_metadata.json,validation.json}
    + matching validated United States reciprocal contacts by setting
    -> analysis_pipeline/scripts/plot_npi_off_closure.py --objective cumulative_infections|deaths
    -> figures/plots/npi_off_closure_{c,d}/npi_off_closure_{c,d}_*.png

outputs/screening_case_study/{policies.csv,metadata.json}
    -> analysis_pipeline/scripts/plot_screening_case_study_allocations.py
    -> figures/plots/framework_illustration/screening_case_study_allocations.png

outputs/free_screening_dynamics/v6/ + outputs/first_opt_screening_dynamics/v6/
    -> analysis_pipeline/scripts/plot_screening_v6_r0_diagnostics.py
    -> figures/tmp/screening_v6_*_vs_r0.png

outputs/free_npi_on_screening_continuations/{v5,v6,v7}/{summary.csv,run_metadata.json,validation.json}
    + matching validated outputs/free_screening_dynamics/{v5,v6,v7}/ summaries
    -> analysis_pipeline/scripts/plot_free_npi_on_screening_continuations.py
    -> figures/plots/free_npi_on_screening_continuations/

outputs/{first_opt_screening_dynamics,second_opt_screening_dynamics,free_screening_dynamics}/{v5,v6,v7}/
    -> archived screening diagnostics -> original figures/tmp/ paths

outputs/screening_boundary_grid/v6_r0_3/{case_*.npz,cases.csv,run_metadata.json,validation.json}
    -> archived analysis_pipeline/script_tmp/plot_screening_boundary_grid_heatmaps.py
    -> figures/tmp/screening_boundary_grid_v6_r0_3_{cumulative_infections,deaths,yll}_{npi_on,npi_off}.png
    -> analysis_pipeline/logs/screening_boundary_grid_heatmaps/

outputs/screening_penalty_case_study/v6_r0_3/ + saved supplemental validation
    -> archived analysis_pipeline/script_tmp/plot_screening_penalty_case_study.py
    -> figures/tmp/screening_penalty_v6_r0_3_*.png
    -> analysis_pipeline/logs/screening_penalty_case_study/

outputs/screening_penalty_r0_sweep/v6/{summary.csv.gz,penalty_comparison.csv.gz,run_metadata.json,validation.json}
    -> analysis_pipeline/script_tmp/plot_screening_penalty_r0_sweep.py
    -> figures/tmp/screening_penalty_v6_r0_sweep_*.png
    -> analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json

outputs/screening_boundary_grid/v6_r0_3/
    + outputs/screening_penalty_r0_sweep/v6/{summary.csv.gz,penalty_comparison.csv.gz,run_metadata.json,validation.json}
    -> analysis_pipeline/scripts/plot_screening_penalty_v6_c.py
    -> figures/plots/penalty_v6_c/screening_penalty_v6_c_{boundary_slices,final_states,allocations,allocation_examples,high_contact_preference}.png
    -> analysis_pipeline/logs/penalty_v6_c/render_metadata.json

outputs/single_group_rebound_dynamics/{final_state_grid.csv,final_state_grid_metadata.json,final_state_grid_validation.json}
    -> analysis_pipeline/scripts/plot_single_group_final_state_grid.py
    -> figures/plots/resurgence_illustration/single_group_final_state_grid.png
    -> analysis_pipeline/scripts/plot_single_group_r0_2_final_size_slice.py
    -> figures/plots/resurgence_illustration/single_group_r0_2_final_size_slice.png

outputs/single_group_rebound_dynamics/{withdrawal_example.csv,withdrawal_example_metadata.json,withdrawal_example_validation.json}
    -> analysis_pipeline/scripts/plot_single_group_withdrawal_example.py
    -> figures/plots/resurgence_illustration/single_group_withdrawal_example.png

outputs/age_contact_scale_rebound/{final_state_grid.csv,grid_metadata.json,grid_validation.json,withdrawal_example.csv,example_metadata.json,example_validation.json}
    -> analysis_pipeline/scripts/plot_age_contact_scale_rebound.py
    -> figures/plots/resurgence_illustration/age_contact_scale_{final_state_grid,r0_2_final_size_slice,lift_example}.png
```

The same entry point reads one calibrated fixed-total screening pair under
`outputs/{first_opt_screening_dynamics,second_opt_screening_dynamics}/{v5,v6,v7}/`
when invoked with `--intervention screening_v5`, `screening_v6`, or
`screening_v7`. These versions respectively encode unit-rate effective-
infectiousness reductions of 90%, 80%, and 70%. Superseded screening selectors
and their formal figures are archived and are not reproducible current inputs.

Analysis code may read but must not mutate existing formal results or rerun
formal optimizers. The explicit transition-refinement promotion writes a new
validated companion beside the immutable source aggregate. Reusable scientific
calculations belong in `src/`.

From the repository root, render the validated 101 by 101 grids with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v7
```

The command verifies both aggregate validation states, 30,603-row counts,
summary hashes, required columns, and identical 101 by 101 objective grids
before overwriting the three objective-specific 300-dpi PNGs in `figures/`.
Each composite shows first-final and uncontrolled cumulative second-final for
first-opt and second-opt without vaccination or buffer, followed by vaccination
second-final, post-buffer-withdrawal third-final, minimum vaccination, and
buffer closure total. It reads the already plot-ready
`outputs/first_opt_dynamics/v2/summary.csv.gz` and
`outputs/second_opt_dynamics/v1/summary.csv.gz` directly, so it writes no
duplicate aggregate under `analysis_pipeline/outputs/`. Cumulative infections
are shown as percent of the population; deaths and YLL are shown per 100,000
population; vaccination and buffer totals are population-weighted percentages.
Gray stippling identifies second-opt or buffer cells whose repeat-search
agreement remains unresolved; the plotted values are validator-accepted
best-found policies, not certified global optima.
After both result trees for a version pass validation and local verification,
each screening command writes the parallel
`figures/first_opt_screening_dynamics_v{5,6,7}_{objective}_heatmaps.png` files and
uses screening totals on the vertical axis and buffer-screening total in panel
(h). A certified `vaccination_infeasible` cell remains in the aggregate as a
full-bound certificate but is masked with a cross in panels (e) and (g), where
showing it as a minimum vaccination would be incorrect. Three versions by
three objectives produce nine fixed-total screening figures after completion.

Render the cumulative-infection and death objectives of fixed-total closure with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_vaccination_transition_panels
```

Each closure directory contains six PNGs.
The layout uses the same black or white region labels and threshold contours
as the screening figures. The `_npi_on_contact_targeting.png` figures each
show one signed preference heatmap. The `_buffer_and_targeting.png` figures
show the transitional total and its signed preference. Closure preference
is `100 * (sum(q_s * c_s) - mean(c_s))` percentage points across school,
work, and other. Each `q_s` is the setting's share of baseline non-home
contacts and each `c_s` is its closure rate. Positive values favor settings
with larger baseline contact volumes. Vaccine preference uses the saved
eight-age coverage-equivalent allocation. `--setting-preference-only`
selects the two closure allocation PNGs in each objective folder. The
render receipt records the validated source and figure hashes and the
number of buffer cells with unresolved repeat-search agreement.

The audited cumulative-infection closure companion, its dedicated
`plot_closure_buffer_refinement.py`, and the render receipt are in the
unplotted-experiment archive. The validated aggregate supplied transition
policies and final sizes and the first-opt base supplied contour coordinates.
The three unsmoothed heatmaps are in the temporary figure archive under
`figures/tmp/vaccination_and_transitional_npi_closure_c_buffer_refinement/`.

Render accepted equal-setting closure results with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_equal_settings --family both
```

Use `--family fixed` or `--family free` to render one accepted family. Add
`--setting-preference-only` to redraw only the corresponding strategy figures.
The initial and transitional closure heatmaps use the same −15 to +15 pp
setting-preference scale. The transitional figure also shows mean closure
intensity. The free preview shows two matched-strategy preference curves with
a zero reference line. The allocation examples show the three setting rates
on a shared 0–100% scale. The twelve fixed and eight free PNGs live under four
directories in `figures/tmp/closure_equal_settings/`. Input hashes, figure
hashes and verified curated PNG hashes are recorded under
`analysis_pipeline/logs/closure_equal_settings/`.

Render the accepted contact-weighted closure penalty results with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_penalty
```

The renderer reads the validated continuous sweep and complete 1 pp grids in
`outputs/closure_penalty/contact_v1/`. For each objective, it draws four sweep
figures, two grouped boundary-slice figures at $R_0=3,9$, and two tolerance
overviews from the eligible full-grid policies. The setting preference is the
contact-weighted intensity minus the equal-setting mean in percentage points.
The tolerance overviews use age-specific susceptible fractions from before
withdrawal. The $R_0=3$ and $R_0=9$ overviews share a six-panel layout with
two widened panels for the added and post-withdrawal outcomes in the
lower-left row. Extra horizontal space accommodates the on-intervention
y-axis label. Both use 5184-by-1908 pixel canvases at 720 DPI.
The default mode writes eight PNGs per objective to
`figures/plots/penalty_closure_c/` and `figures/plots/penalty_closure_d/`.
Use `--separate-boundary-slices` for twelve preview PNGs per objective under
`figures/tmp/`. Use `--combined-boundary-slices` to render only the four
grouped boundary-slice figures. Each grouped figure has two
rows for 0% and 100% closure and three fixed-setting columns. The heatmaps
omit tolerance contours. Each fixed-setting label is on a second line below
its lower x-axis. The filename identifies $R_0$. Supply `--output-directory`
and `--log-directory` to use separate destinations for verification. Render receipts,
`boundary_slices_compact_layout_publication.json`, and
`tolerance_overview_publication.json` are under
`analysis_pipeline/logs/closure_penalty/contact_v1/`.
`tolerance_overview_r0_3_layout_publication.json` records the two
curated $R_0=3$ overviews with the widened outcome panels.
`tolerance_overview_r0_3_label_spacing_publication.json` records the wider
space for the on-intervention y-axis labels.
`tolerance_overview_r0_9_layout_publication.json` records the same layout
for the two curated $R_0=9$ overviews.

The sequential closure plotter reads the verified BSCC aggregate, draws the
unsmoothed grid and trajectory figures, and writes its hash receipt under
`analysis_pipeline/logs/sequential_closure_transition/r0_2_v1/curated/`.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_sequential_closure_transition --input-directory outputs/sequential_closure_transition/r0_2_v1
```

The command writes eight PNGs into
`figures/plots/sequential_closure_transition_r0_2/`. Add
`--rebound-four-panel-row` in a separate invocation to render one
four-panel comparison per objective in the same directory. The
`--include-budget-slices` preview mode writes ten figures into
`figures/tmp/sequential_closure_transition_r0_2/`. Pass
`--output-directory` and `--receipt-path` to render verification copies.
The analysis log directory preserves `publication.json` for the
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

Render the additional v5_c, v7_c, v6_d and v6_y heatmap sets with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --dpi 720
```

Each `figures/plots/vaccination_and_transitional_npi_screening_<case>/` folder
receives six PNGs containing nine heatmap panels: the two first-opt final
states, initial allocation, post-vaccination outcome, vaccination amount and
allocation, post-transition outcome, and transitional NPI amount and allocation.
No time curves or slices are included. `c` selects cumulative-infection-optimal
policies, `d` death-optimal policies, and `y` YLL-optimal policies from the
matching version's validated base aggregate and age distributions, with the
matching objective-specific transition companion applied. The v6_c companion
is not reused for other cases. Missing or conflicting companions fail explicitly.

The renderer shares the v6_c grid, contour, layout and contact-preference helpers.
The III, II and I labels prefer the upper-left, upper-right and lower-right,
respectively, in plain black or white. The renderer selects a nearby interior
position when the full label and its margin cannot fit in the preferred corner
or clear the 5.1 pt threshold equations there.
Onset R0 is evaluated with each version's own screening profile. Infections use
percent of population, deaths and YLL per100,000 population. The four outcome
panels in each set share limits from zero to a rounded bound covering all saved
values; resource and signed contact-preference scales remain0–100% and±15pp.
All four101-by-101 grids are drawn without smoothing or visual selection.
Aggregate/fixed/continuation errors must be zero; existing search warnings remain
in the render receipt and do not establish global optimality. Each invocation
writes a timestamped source/figure-hash receipt under
`analysis_pipeline/logs/vaccination_transition_panels/`, preserving old receipts
and existing v6_c images. It performs no optimization or epidemic integration.

`scripts/screening_policy_dependency_refinement.py` separately audits the latest
18-cell v5_c and814-cell v6_d refinement. It directly replays first, withdrawal,
vaccinated and transitional terminal states through the core API, reconstructs
population/IFR/YLL weights, and checks exact resources and positive target gains.
Distinct-seed searches audit initial policies, transitions and minimum vaccine
coverage without adopting audit candidates. Formal companions are
`outputs/first_opt_screening_dynamics/<version>/policy_dependency_refinement_<objective>_v1/`;
their summaries layer over the preceding accepted transition companions.
Raw eight-age states and vaccine allocations remain in the hashed exploration
cells. The plotter automatically uses these allocations as well as updated
summary outcomes. `--case v5_c --transition-only` replaces its two transition
images; `--case v6_d` replaces all six dependent images. Other cases and the
original aggregates remain unchanged. Finite-search warnings remain explicit;
original consensus/secondary-selection flags are not inherited. Measured whole
cell cost is kept in raw receipts; unmeasured new per-stage times remain unknown.

The completed latest companions contain18 v5_c transitions and648 v6_d initial
policies with their complete descendants. All832 scoped points pass the fresh
direct replay/search audit with zero errors. The two v5_c central final sizes
are71.4536% and80.1575%, compared with83.1275% and87.8480% in the preceding
accepted layer. All19,736 unaccepted grid coordinates remain unchanged, as do
all v5_c first-stage/vaccine fields. Delivery, layer consistency and cost
receipts are under
`analysis_pipeline/logs/vaccination_transition_panels/policy_dependency_refinement_v1/`.
The original image copies are retained in the first pilot owner's `before/`
directory. The visible initial-policy patchiness is removed by numerical
optimization; remaining transitional resource/preference variation is kept raw.

For the preceding threshold-band repair of these four sets, first run the named local
pilot/full search in `exploration_pipeline.prototypes.screening_transition_objective_refinement`.
Then independently replay and promote the completed evidence:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --pilot-check --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --promote --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --transition-only --dpi 720
```

The independent verifier uses the core final-state API directly, rather than
the search evaluator, to replay all8,510 selected initial/transition/withdrawal
states and the old incumbent. It independently constructs population/IFR/YLL
objective weights, checks eight-age bounds and ordering, resources and reopened
Rt, and admits only strict improvements over both the replayed incumbent and
original source objective. Original initial and vaccine fields remain fixed.
The canonical buffer-only patch, hashed cell manifest, review, metadata and
zero-error validation live under
`outputs/first_opt_screening_dynamics/<version>/transition_refinement_<objective>_v1/`.
Full candidate evidence remains in the immutable exploration cells; the
companion references those exact hashes without copying the search histories.
Original aggregate files and the v6_c companion are retained. Search consensus,
global optimality and minimum-resource secondary selection are not certified;
source/local-search warnings remain visible. Unreplaced source diagnostics are
historical, and the new unknown primary-gap diagnostic is not filled with zero.

`--transition-only` updates exactly the post-transition outcome and the
transition-intensity/contact-preference pair in each folder (eight images).
It retains the other sixteen images, uses the same720-DPI canvases and color
scales, and draws the saved values without smoothing. Previous images/code are
preserved under
`analysis_pipeline/logs/vaccination_transition_panels/objective_threshold_refinement_v1/before/`.
The accepted four-case companions contain1,299/1,973/2,017/2,007 improving cells
for v5_c/v7_c/v6_d/v6_y. All8,510 selected points passed independent terminal
replay with zero maximum state discrepancy. Original fields and unaccepted
coordinates remain exact. The outcome valley is substantially reduced; resource
and preference boundaries retain unsmoothed variation because a secondary
minimum-resource solution is not certified. Two observed v5_c isolated outcome
pixels at R0=5.7/initial21% and R0=9.5/initial32% lie outside that preceding
band plus ring (initial reopened Rt1.8222 and1.7361). The separate latest
policy/dependency layer above explicitly includes both points and their rings;
its publication requires independently reproduced objective gains.

Render the six focused v6 cumulative-infections PNGs with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --dpi 720
```

This entry point verifies the aggregate and age-distribution receipts, the
v6 configuration, and the reciprocal United States contact input. It uses
the 101 by 101 grid of unscreened baseline $R_0$ (horizontal,
displayed with only the mathematical symbol as its axis label)
and population-weighted initial screening intensity (vertical, labeled
`Screening intensity (%)` with numeric 0–100 ticks). Paired figures are
4 by 1⅔ inches and single-panel figures are 2.1 by 1⅔ inches; 720 DPI
retains the earlier pixel dimensions. Each of the nine heatmap plotting areas
is exactly 1.22 by 1.27 inches, regardless of canvas size. The thin dash-dot
contour, colored to
contrast with each panel's background and drawn without an outline, is
$R_0^{\mathrm{on}}=1$ at onset,
recomputed from each saved first-opt policy;
the thin, widely spaced dashed contour is $R_{\mathrm{eff}}^{\mathrm{post}}=1$
immediately after the first NPI is lifted at its terminal state, before
vaccination or buffer. Its color also contrasts with each panel's background,
and it has no outline. Both thresholds appear in every panel, including the
paired first-final and second-final heatmaps. No figure-level explanatory
heading is drawn; inline contour labels show
the complete equations rather than just `1`, at 5.1 pt. Each heatmap marks
I where onset $R_0>1$ and post-lift $R_{\mathrm{eff}}\leq1$, II where both exceed
one, and III where onset $R_0<1$ and post-lift $R_{\mathrm{eff}}>1$. The complete
text and its margin stay inside the region. III, II and I prefer the upper-left,
upper-right and lower-right, respectively, in plain black or white selected from
the local background. The four additional v5_c, v7_c, v6_d and v6_y sets use
the same region style. The two v6_c resource/preference slices use 5.5 pt
threshold labels.
The six images comprise nine heatmaps titled, in figure order,
`On-intervention final size` / `Post-withdrawal final size`, `On-intervention allocation`,
`Post-vaccination final size`, `Minimum vaccine requirement` /
`Vaccine allocation`, `Post-transition final size`, and `Transitional NPI intensity` /
`Transitional-NPI allocation`. The transitional panels use the internally
named buffer-screening policy.
The allocation colorbars read `Contact preference (pp)`, defined as
`100 * (sum(population share * contact rate * allocation) / sum(population share * contact rate) - sum(population share * allocation))`.
The shared `_targeting_excess` helper includes all groups. Screening uses four
policy bands with population-weighted band contacts; vaccination uses eight
model ages. Expanding screening rates with `[0, 0, 1, 1, 2, 2, 3, 3]` gives the
same value. Positive values indicate higher-contact targeting and negative values
lower-contact targeting. Uniform allocation gives zero; proportional intensity
scaling scales the metric, whereas a common additive increment cancels within the
allowed intensity range. Allocation heatmaps use a zero-centred diverging `RdBu_r`
scale spanning -15 to 15 pp; preference curves share that signed range and mark zero. Both contour strokes remain light, and axis and colorbar label padding is reduced. Infeasible
vaccination cells are masked; unresolved repeat-search selection of the
buffer policy remains a best-found result, with the caveat stated in the
accompanying text rather than in the short panel titles.
No optimizer runs or derived aggregate is written. The selected v6 panels
are separate from the broad v5/v6/v7 by-objective composites.
Use `--preference-only` to overwrite only the three allocation-preference
images; the default still renders all six images. The allocation-slice command
also accepts `--preference-only` to redraw its two resource/preference images
without replacing the separate NPI-on age-allocation image.

This signed metric applies to the curated `figures/plots/` allocation views.
The archived temporary diagnostics retain their signed
contact-weighted minus population-weighted index in percentage points through
`_targeting_excess`. They are not regenerated by these curated commands.

Render the $R_0^{\mathrm{base}}=3$ allocation views from those same saved
v6 cumulative-infections data and United States reciprocal contacts with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --dpi 720
```

Each three-panel figure uses a 3.5:3 landscape (approximately 1.87 × 1.6 inch)
canvas: an upper dual-axis
resource-total and `Contact preference (pp)` curve versus initial
population-weighted screening intensity, with two shorter, separated
age-contribution panels below for 25% and 50% initial screening. Their shared
x-axis reads `Vaccine allocation (%)` or `Screening allocation (%)`, respectively.
The upper curve also marks the
$R_0^{\mathrm{on}}=1$ onset and $R_{\mathrm{eff}}^{\mathrm{post}}=1$ post-lift
crossings calculated with the same state definitions as the source heatmaps. The
vaccination figure multiplies each eight-age coverage equivalent by its age
population share; the transitional-NPI figure likewise multiplies each
four-band screening intensity for the saved post-first-final buffer policy by
its population share. Lower bars are percentages of the total population;
their sum equals the corresponding upper resource total. These are read-only
views, not new optimizations. Larger type is retained at this small physical
size, with compact spacing between the lower x-axis ticks and their shared label.
Blue and ochre identify vaccination's two upper metrics; green and magenta
identify transitional NPI's, while line styles also distinguish the metrics.
Vaccination is feasible throughout this 101-point
slice. Transitional-NPI search agreement failed at 80 points, including both
displayed allocation examples; those strategies are saved best-found candidates,
not certified global optima.
The same command also renders
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_npi_on_allocations.png`, a square
1.6 × 1.6 inch figure containing only two side-by-side first-opt NPI-on screening
allocations at 25% and 50% initial screening. Its four age-band bars are each
saved screening intensity times age-population share, expressed as a percentage
of the total population and summing to the selected screening total. Its shared
x-axis is labeled `Screening allocation (%)`. It has no resource curves or
reproduction-number threshold lines.

Compare the free closure and free screening studies with:

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v7
```

Each command first requires an independently validated 303-row free-screening
summary, verifies it and the closure summary against their metadata receipts,
requires complete identical R0 grids, and writes
`figures/free_closure_screening_v{5,6,7}_final_states_vs_r0.png`. The 2 by 3 composite
uses rows for intervention type and columns for objective. Every panel shows
first-final and cumulative second-final under free second-opt and under the
first-opt policy matched to the total selected by second-opt. It connects the
101 original R0 samples without smoothing and reports optimizer-agreement
counts in each panel.

The screening row is read from the selected calibrated Weibull-detection
`free_screening_dynamics/{v5,v6,v7}` result. Retained search-agreement warnings
are reported in the figure rather than smoothed away. The three commands
produce three free-screening composites; together with the nine fixed-total
figures above, they make twelve broad screening composites, in addition to
the six focused v6 cumulative-infections PNGs.

For the $R_0=3$, 25%-total case-study prediction and time-course comparisons, run:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_case_study
```

This reads `outputs/screening_case_study/` without running a model or optimizer,
and writes `screening_case_study_{prediction,first_opt,second_opt}.png` under
`figures/plots/framework_illustration/`. The prediction panel compares
asymptotic final-state predictions with a trajectory withdrawn on day 150;
the first comparison shows days 0--150, and the second shows days 0--400.
Strategy legends use `On-intervention optimized` and `Post-withdrawal optimized`
to identify the objective used in the search, not a global-optimality
certificate. Alternatives are the uniform and `60+`-focused allocations,
plus the post-withdrawal allocation in the first comparison. The latter
final state includes infections accumulated during both phases.

For the separate $R_0=3$, 25%-total case-study allocation, run
`.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_case_study_allocations`.
This reads saved policies and weights, writes a 2.16 × 1.28 inch figure with two
side-by-side horizontal-bar age-allocation panels under
`figures/plots/framework_illustration/`, and leaves the existing three
case-study PNGs unchanged. Bars are screening rates times population
shares, not raw age-specific rates.

Render a more focused v6 cumulative-infections free-screening comparison as
four independent plots:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c --dpi 720
```

This command reads the validated `outputs/free_screening_dynamics/v6/`
summary and matching United States contacts. Under
`figures/plots/npi_off_screening_v6_c/` it writes
`npi_off_screening_v6_c_final_states.png` (first-/second-final comparisons
for free NPI-off second-opt and same-total NPI-on first-opt),
`npi_off_screening_v6_c_screening_total.png` (their shared screening total,
with vertical axis `Screening intensity (%)`),
`npi_off_screening_v6_c_contact_preference.png` (both strategies' allocation
preference for high-contact ages), and `npi_off_screening_v6_c_r0_4_8_allocations.png`
(four-age NPI-on versus NPI-off allocations at baseline R0 4 and 8). Each canvas
is 3.96 × 2.508 inches (2851 ×
1805 pixels at 720 DPI). The latter uses the same
`Contact preference (pp)` index as the fixed-total panels:
$100[(\sum_i w_i c_i u_i)/(\sum_i w_i c_i)-\sum_i w_i u_i]$ for population
shares $w_i$, baseline contacts $c_i$, and screening intensities $u_i$ across
all four policy bands, with population-weighted band-average contacts.
The fourth figure has four panels: NPI-on optimized in the upper row,
NPI-off optimized in the lower row, and $R_0^{\mathrm{base}}=4$ and $8$ in the
left and right columns. Each panel has four separate horizontal age-group bars,
not stacked segments. Their lengths are $100$ times screening intensity times
population share, labelled
`Screening allocation (% of population)`. The first figure shows
first-final as two unconnected, distinct hollow-marker series at 29 representative
R0 positions and second-final as blue dashed and
orange solid lines through all 101 original values. The total uses green hollow
triangles; the preference figure uses blue hollow circles and orange hollow
diamonds. Both strategy plots exclude the degenerate $R_0^{\mathrm{base}}=1$
boundary and draw unsmoothed lines through all 100 saved values from $1.1$ to
$11$, with hollow markers at 29 positions ($1.1$, $1.2$–$1.8$ by $0.2$,
$2.0$–$10.8$ by $0.4$, and $11.0$). The underlying
$R_0^{\mathrm{base}}=1$–$11$ cumulative-infections slice still has
101 rows; neither model simulation nor optimization runs.
On this slice, repeat-search agreement holds at 100/101 matched-total
NPI-on first-opt coordinates but only 1/101 free NPI-off second-opt
coordinates. These are validator-accepted best-found strategies, not a
certificate that the NPI-off allocation is globally optimal.

Run `python -m analysis_pipeline.scripts.plot_npi_off_closure --objective cumulative_infections`
or replace the objective with `deaths` to render the corresponding free-closure
views. The plotter reads the validated `second_wave_dynamics/v1` summary and
matching United States reciprocal contacts by setting. The
`_contact_preference.png` figures show two curves for the on-intervention
and post-withdrawal optimized policies, using the same signed setting
preference as the fixed-total closure maps. The allocation bars at
$R_0=4$ and $8$ show the `100 * q_s * c_s` setting contributions. Add
`--setting-preference-only` to redraw just the preference plot for the
selected objective. At 300 DPI, the final-state figure is 648 × 480 pixels.
The preference, total, and allocation figures are 648 × 384 pixels. The
final-state and preference layouts match the compact v6 deaths screening
figures. The outputs are
`figures/plots/npi_off_closure_{c,d}/npi_off_closure_{c,d}_*.png`.
Use `python -B -m analysis_pipeline.scripts.plot_npi_off_closure --stacked-allocations`
to render `npi_off_closure_c_stacked_allocations.png` in the cumulative-infection
folder. Add `--objective deaths` to render `npi_off_closure_d_stacked_allocations.png`
in the deaths folder. The same `100 * q_s * c_s` contributions form one stack per saved
$R_0$ from $1.1$ to $11$ for each policy. The post-withdrawal panel is on
the left and the matched-total on-intervention panel is on the right.
Use `python -m analysis_pipeline.scripts.plot_closure_fixed_strength_tradeoff`
to draw the six additional fixed-intensity closure comparisons at $R_0=2,5,8$.
The renderer reads the validated case samples under
`outputs/closure_fixed_strength_tradeoff/v1/`. Each 2851 × 1805 PNG uses the
regular v6 deaths screening layout and compares on-intervention burden with
the additional burden after withdrawal. Points and both saved policy markers
use the screening plots' continuous `managua` gradient with the emphasized
tick at $1.0$. The `--r0` and `--objective` options select cases,
and `--overwrite` replaces the selected PNGs in place.
See [fixed-intensity closure trade-off](../docs/ReproducibleWorkflow.md#fixed-intensity-closure-trade-off).

To redraw the four cumulative-infections screening comparisons at compact case-study scale, run
`.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact --dpi 300`.
The default writes the four `npi_off_screening_v6_c_*_compact.png` files under
`figures/plots/framework_illustration/`. Pass `--allocation-only` to redraw
the compact $R_0=4,8$ allocation figure by itself.

Pass `--case v5_c` to render the compact contact-preference and final-state
pair for v5 cumulative infections. The other pair cases are `v5_d`, `v6_d`,
`v7_c` and `v7_d`. Each pair uses its matching validated free-screening
summary and contact inputs and goes in `figures/plots/npi_off_screening_<case>/`.
The main v6 plotter's `--objective deaths` option also renders the compact
`v6_d` pair. Contact-preference canvases are 2.16 × 1.28 inches. Final-state
canvases are 2.16 × 1.60 inches with two strategy legends above the axes.
Death outcomes are cumulative deaths per 100,000 population.

For three temporary v6 cumulative-infections views against
$R_0^{\mathrm{base}}$, use the neighboring result-only plotter:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_diagnostics --dpi 360
```

It validates the free-screening and fixed-total first-opt summary receipts,
screening profile, and R0 grid. It writes
`figures/tmp/screening_v6_npi_off_optimized_final_size_vs_r0.png` for the
free NPI-off-optimized NPI-off final size, and
`figures/tmp/screening_v6_first_opt_final_size_ranges_vs_r0.png` for the
minimum, mean, and maximum fixed-total first-opt cumulative second-final
after full NPI lifting and third-final after transitional-NPI lifting across
the 101 initial screening intensities at each R0. Infection values are
percentages of population. The companion
`figures/tmp/screening_v6_combined_final_sizes_vs_r0.png` overlays all three
outcomes, showing the two fixed-total means with min–max bands beside the
free NPI-off-optimized curve. Saved strategies remain best-found. The code is
under `scripts/` beside the heatmap plotter, while the images are temporary.
No model or optimizer runs.

Pass `--density-only` to the same command to write only
`figures/tmp/screening_v6_final_size_density_vs_r0.png`. Its two panels bin
the fixed-total second- and third-final sizes in 2-percentage-point intervals
and color each R0 column by the share of 101 equally spaced screening totals
in each bin. A shared square-root color scale and the free NPI-off-optimized
full-lift curve make the distributions comparable. These are sampled-parameter
shares, not epidemic-outcome probabilities; the existing three images are not
overwritten in this mode.

The new free NPI-on continuation plotter extends that final-state comparison
without replacing the existing v6 PNG. After the separate continuation
aggregate and source receipts have passed validation and the results are local,
render the requested v6 cumulative-infections figure with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_free_npi_on_screening_continuations --version v6 --objective cumulative_infections
```

It checks the source/continuation digests and carried NPI-on values, then writes
`figures/plots/free_npi_on_screening_continuations/free_npi_on_screening_continuations_v6_cumulative_infections.png`.
The saved free-screening four-curve comparison gains separate post-vaccination
and post-transitional-NPI final-size series for the NPI-on strategy. Cells
marked vaccination-infeasible are not plotted as achieved minimum-vaccination
outcomes. Other validated versions/objectives can be selected explicitly; the
command never invokes an optimizer or edits formal results. The plotter sets
0.65 pt axes spines and 5.8 pt tick labels. Pass `--output-directory` with a
fresh directory under `figures/tmp/` for a verification copy.

The optional temporary screening diagnostics read the same saved aggregates
without rerunning optimization or replacing the twelve broad curated
composites or six focused v6 images:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_contact_correlations
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_final_state_differences
```

The first command compares saved first-/second-opt screening, minimum
vaccination, and buffer-screening allocations with the corresponding baseline
age-group contact intensity. It plots the contact-weighted allocation minus
the population-weighted allocation in percentage points: positive values favor
higher-contact ages, while uniform, zero, and full allocation yield zero.
Fixed-total panels use four screening ages or eight vaccination ages per cell;
free-screening curves vary with R0. Infeasible vaccination certificates remain
blank. The first command retains its historical filenames so it overwrites the
earlier Pearson images. The second command subtracts panel
(a) from panels (b)--(f) of each original screening heatmap on the same cells.
Both commands write only to `figures/tmp/` when restored to their original
`analysis_pipeline/script_tmp/` source paths.

An additional temporary diagnostic compares the original contact preference
with `100 * (sum(rho * c * exp(x))/sum(rho * c) - sum(rho * exp(x)))`,
using raw screening intensities `x` in `[0,1]`:

> **Archived preview.** For this and the following two contact-weighted
> comparisons, restore the plotter from the temporary figure archive. The
> derived tables and receipts are in the unplotted-experiment archive.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_preference_exponential --dpi 300
```

`script_tmp/plot_contact_preference_exponential.py` reads validated v6
free-screening and terminal penalty-sweep policies, comparing matched-total
on-intervention, post-withdrawal, and minimum-total penalty allocations at
1%, 2%, and 5% loss caps across R0. The two-panel figure is
`figures/tmp/contact_preference_exponential_comparison.png`; the derived
table and validation receipt are
`analysis_pipeline/outputs/contact_preference_exponential/curves.csv` and
`analysis_pipeline/logs/contact_preference_exponential/validation.json`.
The exponential contrast is computed equivalently with `expm1(x)` and is
reported in scaled units, not original-intensity percentage points. This
comparison does not change the curated metric, source results, or optimization.

To compare the original preference with its linear first term alone:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_weighted_intensity --dpi 300
```

`script_tmp/plot_contact_weighted_intensity.py` reads the same five saved
policies over 101 R0 values and computes `A = 100 * sum(rho*c*p)/sum(rho*c)`
using all four screening groups and raw intensities in `[0,1]`. The quantity
equals population-average intensity (%) plus original contact preference
(pp); it retains absolute strength but not a signed targeting direction.
Outputs are `figures/tmp/contact_weighted_intensity_comparison.png`
(2400 by 1080 pixels at 300 DPI),
`analysis_pipeline/outputs/contact_weighted_intensity/curves.csv`, and
`analysis_pipeline/logs/contact_weighted_intensity/validation.json`.
The formal metric, curated plots, and saved optimization results are unchanged.

For the two specific v6 source presentations, run once with a fresh owner:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_npi_contact_weighted_comparisons
```

`script_tmp/plot_npi_contact_weighted_comparisons.py` uses the accepted101-by-101
NPI-on allocation grid and two matched-total free-screening policies across101
R0 values. Each temporary figure compares original signed preference on the left
with the same linear first term on the right, in0–100%. It retains all four age
groups, saved allocations and grid contours; the free curves omit R0=1 only in
the display, as in the source figure, while retaining it in the CSV.
The two PNGs are `npi_on_contact_weighted_intensity_comparison.png` and
`npi_off_contact_weighted_intensity_comparison.png` under
`figures/tmp/npi_contact_weighted_comparisons/`. Derived `npi_on_grid.csv` and
`npi_off_curves.csv` use `analysis_pipeline/outputs/npi_contact_weighted_comparisons/`;
the receipt is `analysis_pipeline/logs/npi_contact_weighted_comparisons/receipt.json`.
It checks the first-term identity against the original metric and preserves
source warnings, scientific results and curated images. Existing preview owners
are refused rather than overwritten.

To visualize the separate exploratory transition-threshold refinement after
its complete band run:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_transition_refinement --dpi 300
```

The plotter reads the original v6 cumulative-infection summary and
`exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/summary.csv`.
It requires complete, unique coverage of `1 < R_eff^post <= 1.6`, checks
coordinate/source agreement and non-worsening final burdens, and overlays only
these selected cells. Unselected values retain their original meaning and are
not presented as reoptimized results. It produces
`figures/tmp/screening_transition_refinement_comparison.png` (saved, refined,
and improvement heatmaps) and
`figures/tmp/screening_transition_refinement_slices.png` (five fixed-R0 slices).
Input hashes, image dimensions, and unchanged curated-image hashes are recorded
in `analysis_pipeline/logs/screening_transition_refinement/validation.json`.
The original formal surface contains missed transition solutions in the
selected band. The diagnostic comparison shows the resulting overestimates
of attainable burden; it does not validate unrefined cells. It explicitly uses
`apply_refinement=False` when reading the saved grid, keeping the historical
baseline distinct from the companion used by the curated plots.

After restoring the archived plotter to its original path, run
`python -m analysis_pipeline.script_tmp.plot_screening_v6_transition_r0_slices`
for slices of the curated v6 cumulative-infection transition surface at
$R_0=2,4,6,8,10$. Open circles mark the $R_{\mathrm{eff}}^{\mathrm{post}}=1$
crossings, linearly interpolated between adjacent screening intensities.
The preview uses the validated grid with its installed refinement and writes
`figures/tmp/screening_v6_cumulative_buffer_third_final_r0_slices.png`.

`python -m analysis_pipeline.scripts.plot_screening_v6_final_state_r0_slices`
draws post-transition final-size slices at the same five baseline reproduction
numbers, marking both the onset $R_0^{\mathrm{on}}=1$ and initial-withdrawal
$R_{\mathrm{eff}}^{\mathrm{post}}=1$ crossings. Two adjoining panels show
the eight-age susceptible fractions at $R_0=4$, after initial suppression and
after transitional screening, for saved percent-grid intensities between the
two thresholds. Susceptibility is one minus the saved cumulative infection
fraction within each age group; revised transition cells use the validated
`transition_refinement_v1` age endpoints rather than the original age table.
The three panels fill the 5736 × 1512 pixel canvas at 720 DPI. The curve
legend sits alongside the first panel, and a shared vertical colorbar sits at
the right of the age panels. The command writes
`screening_v6_cumulative_final_state_r0_slices.png` alongside the curated v6
cumulative-infection heatmaps. Sources, thresholds, selected intensities and
numerical checks are recorded in
`analysis_pipeline/logs/vaccination_transition_panels/screening_v6_cumulative_final_state_r0_slices_susceptible_r0_4.json`.

`python -m analysis_pipeline.scripts.plot_vaccination_transition_final_state_r0_slices`
renders the same three-panel layout for screening `v5_c`, `v6_d`, `v6_y`,
and `v7_c` and for cumulative-infection and death closure. The left panel
shows post-transition burden at $R_0=2,4,6,8,10$ in the figure's original
outcome units. Markers show the onset and initial-withdrawal crossings that
occur on each slice. The middle and right panels show the eight-age
susceptible fractions at $R_0=4$ after initial and transitional intervention.
Each case uses its own validated grid, age endpoints and companion refinements.
The legend sits alongside the first panel and the two age panels share one
vertical intensity colorbar on the right. All six canvases stay at
4392 × 1158 pixels and 720 DPI. The receipt records source hashes, threshold
coordinates and displayed intensities under
`analysis_pipeline/logs/vaccination_transition_panels/final_state_r0_slice_sets_susceptible_r0_4.json`.

To promote the completed search results and redraw only the affected formal
transition plots:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --transition-only --dpi 720
```

`scripts/screening_transition_refinement.py` validates the existing source and
complete 1,766-cell search, then writes
`outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/` at the
repository root. It contains byte-exact `source_curves.csv` and `cells/*.json`
copies, a canonical buffer-only `summary.csv` patch, `run_metadata.json`, and
`validation.json`. Root `logs/first_opt_screening_dynamics/v6/transition_refinement_v1/`
holds the copied `source_validation.json`, `source_review.json`, and
`extra_direction_review.json` receipts. Matching installed artifacts are reused;
conflicting revisions are rejected. `--check-only` checks without replacing
the revision. Original v6 aggregate files, shards, and receipts are immutable.

`apply_transition_refinement(rows)` validates the installed revision and
returns patched rows plus its metadata. The cumulative plotter's
`_checked_inputs(..., apply_refinement=True)` uses it by default for the
cumulative objective. Only selected-band transition fields change: initial
policies, vaccine allocations, other optimization objectives, and outside-band
cells are retained. Deaths and YLL are recomputed from the new cumulative-policy
age states, not optimized anew. Previous search-consensus flags do not certify
the refined candidates; neither global optimality nor the minimum screening
total among equivalent final burdens is established. Screening intensity and
contact preference display the selected feasible strategy.

The two `--transition-only` commands overwrite exactly
`screening_v6_cumulative_buffer_third_final.png` (1512 by 1200 pixels),
`screening_v6_cumulative_buffer_and_targeting.png` (2880 by 1200 pixels), and
`screening_v6_cumulative_r0_3_transitional_npi_slice.png` (1344 by 1152 pixels)
under `figures/plots/vaccination_and_transitional_npi_screening_v6_c/` at
720 DPI. They do not rerun scientific searches or assemble manual composites
and manuscript copies. Generic plotters that read the raw source aggregate
continue to show its original values.
The completed promotion/redraw checks are recorded in
`analysis_pipeline/logs/screening_transition_refinement_promotion/validation.json`,
including unchanged source hashes, scope checks, and the three fixed image sizes.

The local limited-vaccine/transitional-NPI pilot is archived. Restore its
validated results and receipts from the unplotted-experiment archive and its
plotter from the temporary figure archive to replay the historical command:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_pilot --dpi 300
```

The plotter reads the completed 35-cell `R0=3` exploratory result under
`exploration_pipeline/outputs/joint_vaccination_transition_pilot/v1/` and checks
its validation/provenance before drawing
`figures/tmp/joint_vaccination_transition_pilot.png`. Six panels share initial
screening intensity on the horizontal axis and available vaccine coverage
equivalent `B` on the vertical axis: eventual cumulative infections, improvement
over sequential design, transitional screening intensity, vaccine contact
preference, transitional-screening contact preference, and measured cell time.
The sufficient-vaccination boundary follows the saved, verified minimum
coverage for each initial state. A common vaccine budget across each row is
used, rather than equal fractions of different column-specific minima.

Contact preference retains the signed linear contact-weighted minus
population-weighted allocation, in percentage points. At sufficient vaccine
supply, zero transition is a feasible lower-bound-attaining solution;
zero preference there means no transitional intervention, not a positive
uniform allocation. The figure reports coarse pilot results without smoothing
strategy switches or claiming globally optimal allocations. Rendering checks
belong under `analysis_pipeline/logs/joint_vaccination_transition_pilot/`.
The gain panel is relative to this pilot's best-found sequential design. That
comparator uses finite local search, whereas the joint search also uses DE;
the displayed difference is not a certified gap to a globally optimal
sequential solution.
The plotter does not change formal results, the transition-refinement companion,
or curated images in `figures/plots/`.

The deaths-objective vaccination diagnostic reuses the cumulative-infections
reference's two-panel layout, threshold contours, and infeasible-cell masking:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_deaths_vaccination --dpi 720
```

It selects `objective=deaths` from saved v6 first-opt results: the initial NPI
minimizes deaths, while vaccination minimizes coverage equivalent to prevent
resurgence. Minimum vaccine requirement and contact preference are written to
`figures/tmp/screening_v6_deaths_vaccination_and_targeting.png` (2880×1200 at
720 DPI). Source hashes, allocation/reproduction checks and render metadata are in
`analysis_pipeline/logs/screening_v6_deaths_vaccination/render_metadata.json`.
No optimization or simulation is rerun, and formal results, curated figures
and cumulative-infections defaults remain unchanged.

The post-withdrawal diagnostic selects `objective=cumulative_infections` from
validated `outputs/second_opt_screening_dynamics/v6/` results:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_post_withdrawal_panels --dpi 720
```

It writes `figures/tmp/screening_v6_cumulative_second_opt_final_states.png`
(2880×1200 pixels) and
`figures/tmp/screening_v6_cumulative_post_withdrawal_contact_targeting.png`
(1512×1200 pixels), retaining the curated cumulative panels' layout and fonts.
Both endpoint panels follow the same post-withdrawal-optimized strategy;
contact preference is contact-weighted minus population-weighted screening
allocation in percentage points. The render receipt is
`analysis_pipeline/logs/screening_v6_post_withdrawal_panels/render_metadata.json`.
The figure and receipt explicitly identify the hatched post-withdrawal
critical band `abs(R_eff_post - 1) <= 1e-6`; this avoids fragmented contours
from numerical noise near one. Other shared-renderer callers retain the
default zero tolerance and their existing contour behavior.
The source's `valid_with_warnings` status is preserved. This result-only
command does not rerun optimization or dynamics or overwrite formal results
or curated figures.

Render all 24 boundary cases from the separate validated `v6`, `R0=3` dataset:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_boundary_grid_heatmaps --dpi 240
```

This result-only entry point reads `outputs/screening_boundary_grid/v6_r0_3/`,
checks its validation receipt, file hashes, labeled axes, and complete 24-case
grid, and writes six PNGs to
`figures/tmp/screening_boundary_grid_v6_r0_3_{cumulative_infections,deaths,yll}_{npi_on,npi_off}.png`.
Each objective has separate NPI-on and cumulative NPI-off figures, each with
six rows for the fixed age-group pairs and four columns for their
`(0%,0%)`, `(0%,100%)`, `(100%,0%)`, and `(100%,100%)` settings. Within each
101 by 101 heatmap, the horizontal axis is `varying_groups[0]` and the vertical
axis is `varying_groups[1]`, both displayed as screening percentages from 0
to 100. The plotter uses saved `normalized_totals`: cumulative infections are
population percentages, while deaths and YLL are per 100,000 population.
The `viridis` palette uses power normalization with gamma 3 to expand color
contrast among the higher outcomes. The colorbar labels retain actual outcome
values and explicitly identify the power mapping; stored scientific values
are unchanged. The two phase figures
share the same color range for each metric across all 24 cases, so both case
and phase comparisons use consistent scales. It does
not import experiment code or rerun the model. Logs and plotting caches stay
under `analysis_pipeline/logs/screening_boundary_grid_heatmaps/`.

Render the saved penalty case study with:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

This result-only plotter reads `outputs/screening_penalty_case_study/v6_r0_3/`
and its `first_final/` addition, combining 48 original and 15 additional records,
and writes 14 PNGs under `figures/tmp/`, prefixed `screening_penalty_v6_r0_3_`:

| Filename suffix | Comparison |
|---|---|
| `allocations`, `resource_shares` | Three primary-objective rows by five loss-cap columns; four-age rates or resource shares for the baseline and four penalty strategies |
| `penalty_reductions` | Three primary objectives by four penalties; each strategy's relative penalty reduction versus its matching baseline across all five caps |
| `final_states_npi_on`, `final_states_npi_off` | Three primary objectives by three health outcomes; analytical final-state changes versus the matching baseline |
| `trajectories_{objective}_{npi_on,npi_off}` | Six figures, each with infection/death/YLL rows and five loss-cap columns |
| `increments_{objective}_npi_off` | Three figures with phase-start burdens subtracted to show the withdrawal-phase increments |

The objective identifiers are `cumulative_infections`, `deaths`, and `yll`.
Every cap bounds the selected objective at the second final, relative to its
original unpenalized second-final baseline. The fourth strategy minimizes the
same objective at the first final. Its penalty is
`J_first(s)/J_first(s_baseline)`, and its relative reduction is
`100*(1-J_first(s)/J_first(s_baseline))`; the denominator is the **first** final
of that same second-final baseline policy. Saved analytical NPI-on outcomes
supply this value for every original and added policy, without model replay.
The five strategy colors remain consistent across all figures; the first-final
strategy uses green, dotted lines, and downward-triangle markers. NPI-on uses linear time;
NPI-off uses a symmetric-log time axis with a linear region through day 100,
retaining the long near-critical tails. Phase clocks are independent. Every
NPI-off curve uses the saved common `1e-8` primary seed; supplemental smaller-seed
curves are never substituted. NPI-on uses the saved common initial state.
Trajectory deaths/YLL use saved natural removals,
while analytical final-state panels use cumulative-infection weighting.
Rendering retains all stored daily samples through day 300, then at most 2,000
log-spaced stored sample indices plus the endpoint; it does not smooth curves
or generate new epidemic samples.

Before rendering, the plotter checks source hashes and the separate supplemental
and first-final-addition receipts. For this saved addition, the plotter accepts
only the exact five known seed-sensitivity errors for the death- and
YLL-optimized policies at the 0.1% cap. Both policies' primary and check curves
have converged; the exception concerns seed-size agreement. Its independent
`first_final/seed_checks/` receipt must be complete and valid, with matching
source, metadata, receipt, and trajectory hashes. The addition's full receipt
remains `invalid`, and its errors and warnings remain in
`render_metadata.json`. Original and added artifact hashes are checked before
and after rendering. The additional seed diagnostics are recorded, not treated
as independent long-time or higher-precision limiting-seed validation: both
new `1e-12` curves stop at day 20 under the original absolute stopping threshold.
The plotter also retains the original main receipt's known three errors
for the cumulative-infections minimum-total strategy at the 0.5% cap, flags
that condition in figures and the manifest, and rejects unrelated validation
errors. These diagnostic figures do not assert that the main dataset passed
full validation. A dagger marks the original exception and a double dagger
marks the two added policies; unrelated invalid receipts are rejected.
Logs, the Matplotlib cache, and the source/output manifest
are `render.log`, `matplotlib/`, and `render_metadata.json` beneath
`analysis_pipeline/logs/screening_penalty_case_study/`; the plotter
does not modify experiment artifacts or rerun epidemic calculations.
The manifest's `source` also records `first_final_metadata_sha256`,
`first_final_validation_sha256`, the complete `first_final_validation` receipt,
and `first_final_artifact_hashes` for the addition's aggregate and trajectory
files. Its policy count is 63; the curve count reflects deduplicated rates.

Render the validated terminal-only R0 sweep with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240
```

The input defaults to `outputs/screening_penalty_r0_sweep/v6/`, and the thirteen
PNGs default to `figures/tmp/`. `--input-root` and `--output-root` select other
compatible repository-owned locations; `--dpi` controls resolution. The
plotter requires aggregate `validation.json` to have status `valid` or
`valid_with_warnings` and zero errors. It checks the receipt against
`run_metadata.json`, verifies the SHA-256 and byte count of both compressed
source tables, and requires the complete 101-by-63 policy identity grid before
rendering.

The output inventory is:

| Filename pattern | Layout and comparison |
|---|---|
| `screening_penalty_v6_r0_sweep_tradeoffs_{objective}.png` | One 2-by-3 figure for each health objective. Columns are the 1%, 2%, and 5% loss caps; rows show first-final relative change and NPI-off second-final relative loss across R0. |
| `screening_penalty_v6_r0_sweep_final_state_levels_{objective}.png` | One 2-by-3 figure per objective with absolute-scale analytical NPI-on first-final and cumulative NPI-off second-final levels; infections use percent of population and deaths/YLL use per 100,000 population. |
| `screening_penalty_v6_r0_sweep_allocations_{objective}.png` | One 5-by-3 figure per objective. Rows are the unpenalized baseline plus minimum-total, fairness, older-age-preference, and minimum-first-final strategies; columns are the 1%, 2%, and 5% caps, and each panel contains four age-band screening intensities. |
| `screening_penalty_v6_r0_sweep_penalty_comparison_{objective}.png` | One 2-by-4 figure per objective. Columns are the four penalty definitions; the upper row compares no-penalty and penalty-optimized values, while the lower row shows `100 * (no-penalty value - penalty-strategy value) / no-penalty value` for the 1%, 2%, and 5% caps. |
| `screening_penalty_v6_r0_sweep_penalty_reductions.png` | One 3-by-4 figure: health objectives by screening total, allocation unfairness, departure from older-age preference, and matching first-final objective, with separate 1%, 2%, and 5% cap curves. |

The tables retain 0.1% and 0.5% caps even though this temporary presentation
shows only 1%, 2%, and 5%. All plots use the baseline and four penalty
strategies; older-age preference is included. No time-course data exist in this
sweep. The synchronized production aggregate has passed validation with zero
errors, and all thirteen figures have been rendered from it. The source/output
record and all thirteen output hashes are written to
`analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json`, and
the Matplotlib cache remains under the same log subtree.

Render the five curated cumulative-infections figures with:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --dpi 720
```

For the separate temporary susceptibility view, run:

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_penalty_v6_c_susceptible_tolerances --dpi 480
```

The diagnostic retains all40,804 saved points from cases20–23 and applies
`F_post <= (1 + tolerance) * F_reference` with one common saved best-found
cumulative-infections reference at $R_0=3$. Caps1%,2%,5% retain14,46,772 points.
It derives `S_on_age = 1 - cumulative_on_age` and population-weighted `S_on`.
The12-panel masked slice image and three-panel age-profile image are
`figures/tmp/screening_penalty_v6_c_tolerance_susceptible_{slices,by_age}.png`.
Gray cells lie outside the cap; every eligible eight-age profile is drawn,
with the saved reference overlaid separately. This is not a full four-dimensional
scan or a global-optimality certificate. No smoothing, subsampling, optimization
or simulation occurs. All-point and eligible-point tables, counts and receipts
use analysis `penalty_v6_c/slice_susceptible_tolerances_20261110/v1` owners.
Existing outputs cause a refusal, preserving the diagnostic and source figures.

The curated formal, result-only entry point fixes `v6` and cumulative infections. It
reads the complete validated $R_0^{\mathrm{base}}=3$ boundary grid plus the validated terminal
R0-sweep summary and penalty-comparison tables. It writes five PNGs under
`figures/plots/penalty_v6_c/`:

| Filename | Contents |
|---|---|
| `screening_penalty_v6_c_boundary_slices.png` | A 1-by-4 view of boundary panels 21--24 (internal case IDs 20--23). The 40–59 and 60+ bands are fixed to the four 0%/100% combinations, with ages 0–19 varying horizontally and ages 20–39 vertically. The shared right-side colorbar shows `Post-withdrawal cumulative infections (%)`. |
| `screening_penalty_v6_c_final_states.png` | Three panels for screening allocation inequality, overall screening intensity, and on-intervention cumulative infections. Each compares the 1%, 2%, and 5% post-withdrawal loss caps with the unpenalized baseline across all 101 $R_0$ values from 1 through 11. Main axes show analytical post-withdrawal cumulative infections on a 0%--100% scale with 25-point ticks. Each `Post-withdrawal infections (pp)` inset equals `100 * (post-withdrawal final size - on-intervention final size)`. The shared legend identifies loss caps and baseline. |
| `screening_penalty_v6_c_reductions.png` | A 1-by-3 cumulative-infections penalty-reduction figure marking 34 saved points from $R_0^{\mathrm{base}}=1.1$ through $11$ at intervals of 0.3. Its panels are titled `Screening allocation inequality`, `Overall screening intensity`, and `On-intervention cumulative infections`, and it omits older-age preference. The y-axis is `Reduction relative to reference (%)`; the middle quantity is the population-weighted mean of the four age-specific intensities. Its shared loss-cap/reference legend is inside the lower-right open region of the first panel. |
| `screening_penalty_v6_c_allocation_examples.png` | A 4:1 paper figure at $R_0^{\mathrm{base}}=3$ with four equal-width outer panels ordered as `Optimal allocation (reference)`, `Screening allocation inequality`, `Overall screening intensity`, and `On-intervention cumulative infections`. The reference panel is one full-height bar chart; each penalty panel stacks three mini bar charts for the 1%, 2%, and 5% loss caps. The three stacks extend slightly higher than the reference chart to reduce the upper and lower margins. Every chart shows four age-specific screening-intensity bars under the shared y-axis `Age-specific screening (%)`, without bar-value annotations; all bars within one outer panel share one color, and the four panels use distinct colors. |
| `screening_penalty_v6_c_high_contact_preference.png` | The same three penalty-objective panels, each comparing `Contact preference (pp)` across $R_0=1.1$--$11$ for the 1%, 2%, and 5% loss caps and unpenalized baseline; the degenerate $R_0=1$ source allocation is retained but not plotted. Saved four-band allocations are evaluated using contact-weighted minus population-weighted intensity over all groups and matched contact inputs, with no new optimization. |

The final-state, reduction and allocation-example figures share the same
objective titles from `PENALTY_LABELS`, with a line break after `On-intervention`
where needed. Their baseline is labeled `Optimal allocation (reference)`; this
is the saved unpenalized reference, without a new global-optimality certificate.
Older-age preference is absent.
All five figures use a 7.2-inch physical width. In table order, their heights
are 2.1, 2.5, 2.5, 1.8, and 2.5 inches, producing 5184-by-1512,
5184-by-1800, 5184-by-1800, 5184-by-1296, and 5184-by-1800 PNGs at 720 DPI. They omit figure-level titles,
subtitles, bottom explanatory text, and panel-letter labels. Panel content
titles, axes, legends, and necessary loss-cap labels remain.
The loss caps constrain analytical NPI-off cumulative infections, and the inset
uses saved analytical terminal states rather than trajectory endpoints. In the
third figure, each panel plots the 1%, 2%, and 5% cap curves and a 0% reference
reference. Reduction is
`100 * (baseline penalty - strategy penalty) / baseline penalty`; a gap denotes
a reference magnitude no larger than `1e-12`. The boundary figure remains fixed at
`R0=3` and uses the NPI-off cumulative-infection surface and a color
normalization shared with the complete 24-case boundary dataset. The plotter
requires valid zero-error receipts for the boundary and aggregate sweep,
verifies the summary and penalty-comparison hashes, and rechecks both sources
after rendering. The manifest records the sweep as `r0_sweep_source`, stores
boundary, final-state, penalty-reduction, allocation-example, and contact-preference selections,
and records the five output hashes and dimensions in
`analysis_pipeline/logs/penalty_v6_c/render_metadata.json`. It does not run
optimization or time evolution.
The $R_0=3$ allocation-example render is recorded in
`analysis_pipeline/logs/penalty_v6_c/allocation_examples_render_metadata.json`.

Render the single-group grid and withdrawal example independently with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_final_state_grid
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_withdrawal_example
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_r0_2_final_size_slice
```

Each script reads only its result CSV, metadata, and validation receipt; neither
imports the experiment package or recomputes the SIR model. The grid plot checks
the complete 101 by 101 coordinates and writes
`figures/plots/resurgence_illustration/single_group_final_state_grid.png`. The example plot writes
`figures/plots/resurgence_illustration/single_group_withdrawal_example.png`. It reads the long-table
`withdrawal_example.csv` and overlays `controlled_then_reopened` with
`no_control`, which uses the same `R0=2` and initial infected fraction `0.002`.
The example's schema 4.0 uses `time_days` and `phase_time_days`. It retains
single-group exponential SIR dynamics with a mean infectious period of
5.046195405173067 days, matching only the mean of the age-structured model's
Weibull removal distribution. The plot shows renewed growth after control is
withdrawn exactly on day 300. The clean figure uses a 0--600 day window,
labels the horizontal axis `Time (days)` and the intervention interval
`NPI implementation`, retains the legend, and omits its title, point
annotations, and explanatory footnotes. The cumulative total at withdrawal is
a first-stage endpoint; the continued-control asymptotic final is a separate
reference. Saved 0.5-day samples and exact event rows extend to infectious
prevalence `1e-10`, independently of the displayed time window. The renderer
reads day-based event times and the mean infectious period from metadata.
The grid, withdrawal example, and R0=2 slice use 300-DPI canvases of 6.72 by
2.8 inches (2016 by 840 pixels), 8/3 by 2.0 inches (800 by 600 pixels), and 3.0
by 2.3 inches (900 by 690 pixels), respectively. The withdrawal and slice plots
use single-line cumulative-infection y-axis labels.

Render the independent eight-age contact-scale comparison with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_age_contact_scale_rebound
```

The result-only plotter reads both validated CSVs and their metadata, not the
experiment model. It writes three separate
`figures/plots/resurgence_illustration/age_contact_scale_*.png` images:
NPI-on/NPI-off cumulative final-state grid, the `R0=2` scale slice, and the
day-210 lift versus no-NPI trajectory in days. These do not replace the
existing single-group mechanism figures.

Withdrawal/post-withdrawal curves are red (`#C62828`), with active-NPI curves
blue and the uncontrolled reference gray. Both `R0=2` slices mark the
zero-contact-reduction first terminal size from their own data and identify
the gray horizontal reference only through the `Uncontrolled` legend entry.
The lifting example adds blue/red horizontal guides for the saved continued-NPI
and actual-day210 post-withdrawal final predictions, with4.6-point single-line
`On-intervention final size` and `Post-withdrawal final size` labels. These
annotations omit numerical values. Predictions remain distinct from finite-day
trajectory endpoints.

To replace only the validated day-210 example figure, retaining its 800-by-600-pixel
canvas at 300 DPI:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_rebound --figure example --dpi 300
```

The independent time-evolution grid has a separate result-only entry point:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_dynamics
```

It consumes the validated, synchronized
`outputs/age_contact_scale_rebound/dynamics_v1/` aggregate and produces
`age_contact_scale_final_state_grid_dynamics.png` and
`age_contact_scale_r0_2_final_size_slice_dynamics.png` under
`figures/plots/resurgence_illustration/`. The grid labels its vertical axis
`Intervention intensity (%)`. The slice uses that label on the horizontal
axis and `Cumulative infections (%)` on the vertical axis.
The 2016-by-840 and 900-by-690 pixel canvases at 300 DPI
match the respective prediction figures. The original
figures remain intact; rendering neither computes missing cells nor certifies
remote completion. Terminal-state differences against prediction are recorded
by the experiment, rather than corrected by the plotter.

The dynamics consumer validates the self-hashed manifest stored in its
metadata, dataset identity, CSV and metadata digests, and original zero-error
receipt. It then runs `validate_aggregate(..., check_only=True)` against that
recorded manifest. This reproduces an accepted historical dataset even after
source files change, without claiming it was computed by current source code.
Modified data, metadata or manifests are rejected. The color/annotation update
and integrity review are recorded under
`analysis_pipeline/logs/age_contact_scale_style_20261107/v1/`.

Render the introductory schematic in both languages with:

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_control_withdrawal_schematic
```

This result-only script uses the same validated `withdrawal_example.csv`,
metadata, and validation receipt without rerunning the model. It combines NPI
implementation, withdrawal on day 300, and potential rebound with the actual
controlled and no-control cumulative-infection curves. The schematic retains
its normalized time axis by dividing saved day values by the metadata's mean
infectious period, placing withdrawal at approximately 59.45 mean infectious
periods. Three conditional paths
show vaccination-assisted exit, a buffer followed by full withdrawal, and
second-opt chosen at the initial decision. These are strategy scenarios, not
simulations of vaccine arrival time or probability; the plotted withdrawal value is
the first-stage endpoint, not an asymptotic first-final. It writes English
`figures/control_withdrawal_schematic.{png,svg,pdf}` and Chinese
`figures/control_withdrawal_schematic_zh.{png,svg,pdf}`. SVG text stays editable
and PDF graphics stay vector-based; the formal data remain unchanged.

Historical progress reports and their retained figures or derived analysis
artifacts are frozen records, not active analysis inputs or reproducible entry
points. The Git-ignored `archive/` is likewise not an active dependency.

## Joint vaccination and transitional-screening grid diagnostics

After the complete validated server result tree is synchronized, run:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition --dpi 240
```

The plotter reads `outputs/joint_vaccination_transition/v1/summary.csv.gz`, checks
the final receipt and content digests, and produces 36 six-panel combination
figures plus nine four-R0 final-burden overviews in
`figures/tmp/joint_vaccination_transition_v1/`. Panels show final burden, gain
over finite sequential search, transitional intensity, vaccine and NPI contact
preferences, and measured cell work. Scales are shared within each objective;
infections are percentages and deaths/YLL are per 100,000 population. Dashed
lines mark feasible minimum-vaccine thresholds. The signed contact preference
is linear, with zero for zero allocation. The analysis receipt is
`analysis_pipeline/logs/joint_vaccination_transition/validation.json`.

To render the isolated recovery, add
`--config config/experiments/joint_vaccination_transition_v1_recovery1.json`.
This selects the validated recovery summary and adoption provenance while
retaining the same 45 temporary figure destinations. The original curated-image
hash record under the `v1` log tree remains the preservation reference.
The recovery plotting receipt is isolated under
`analysis_pipeline/logs/joint_vaccination_transition/v1_recovery1/validation.json`.

If the joint grid was accepted through a validation-only revision, also pass
`--validation-revision r1`. The plotter reads the revised summary and gates from
`validation_revisions/r1/`, verifies their revision fingerprint and the original
generation/preflight/adoption identities, and records both in the rendering
receipt. The 45 temporary image destinations and original curated-image hash
checks remain unchanged.

The original joint v3 attempt remains `user_abandoned`, with its 33 successful
computations, failed/cancelled evidence and both completed p1 previews preserved.
No complete36 v3 result passed independent cell/aggregate validation. The user
has separately authorized `v4_targeted` to restart missing 0/3/6 and improve
selected regions in the completed chunks. That new owner must pass its own full
scientific validation before synchronization and temporary plotting under
`figures/tmp/joint_vaccination_transition_v4_targeted/`. Existing v2, v3 partial
and curated images remain unchanged; no plot is smoothed or visually selected.
The new 17-task chain 38517402..38517406 is accepted and released, with numerical
completion and full scientific acceptance still pending. Its release receipt
is `logs/joint_vaccination_transition/v4_targeted/submissions/release_existing_38517402.json`;
no new v4 result or figure is claimed from scheduler acceptance alone.

The frozen `plot_joint_vaccination_transition_refined.py` and
`analyze_joint_vaccination_transition_refined.py` still require full scientific
acceptance; they are not to be run for this abandoned attempt. Do not manufacture
missing combinations, relabel a subset as accepted, smooth allocations or
select equivalent policies for appearance. Preserve all sources, receipts,
search warnings and prior results without deleting data. New v4 source bindings,
mask, old/new objectives and audit outcomes belong in its separate analysis
receipt. The already running sequential `v2_restart` remains independent.

### Preserved isolated v3 preview without full acceptance

The explicitly requested `v3_partial_preview_p1` snapshot has been copied,
checked and rendered from 31 original compute chunks confirmed `COMPLETED/0:0`,
excluding 0/3/6/9/15. Its 3,131 rows cover 316,231 cells, including 59,217
shortage cells, across seven infection, twelve death and twelve YLL combinations.
Its rows live only under
`outputs/joint_vaccination_transition/v3_partial_preview_p1/`; receipts,
provenance, selected-job accounting, SLURM logs and transfer/hash evidence belong
to `logs/joint_vaccination_transition/v3_partial_preview_p1/`. Existing
experimental results remain read-only. Selected-chunk receipt/row hashes,
source and seed bindings, audit coverage, expected/attempted distinct starts,
zero evaluation failures and `1e-6` direct/local gaps passed subset verification
against the saved chunk audits before rendering.

The separate result-only entry point is:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_partial_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

It has generated 31 six-panel combination figures, each 3024 x 1920 pixels, only in
`figures/tmp/joint_vaccination_transition_v3_partial_p1/`, with the prominent
label `PARTIAL PREVIEW - full validation pending`. It refuses to overwrite an
existing preview image or receipt. The subset is not a complete
36-combination study or a replacement for full independent validation; no
missing combinations or full overviews are fabricated. The plotter does not
optimize, smooth allocation values or select equivalent policies. All earlier
data, the 45 v2 temporary images and 35 curated figures are preserved. The
full refinement wrapper and acceptance gates above remain unchanged.
The rendering receipt is
`analysis_pipeline/logs/joint_vaccination_transition/v3_partial_preview_p1/preview_plot_receipt.json`;
it binds the snapshot SHA256, all figure hashes/dimensions, saved audit gaps and
search warnings. All 92 preserved baseline files (80 images and twelve
result/provenance records) are unchanged.
Representative infection, death and YLL panels passed visual and source-value
checks for labels, layout, units and minimum-vaccine boundaries. This verifies
the preview rendering; full v3 scientific acceptance was never completed.

### Sequential strategy from the immutable p1 snapshot

The separate requested sequential preview is complete for the same
31 combinations and 316,231 cells. It reads the vaccination-first, then
transitional-NPI comparator retained from v2 in every saved cell; it performs
no new optimization, remote access or source-data edits.

> **Archived preview.** Restore the relevant plotter sources to their original paths before running the plotting commands below.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_sequential_preview --snapshot logs/joint_vaccination_transition/v3_partial_preview_p1/snapshot.json --dpi 240
```

The 31 generated six-panel figures are 3024 x 1920 pixels and use only
`figures/tmp/joint_vaccination_transition_sequential_p1/`. Panels are sequential
burden, additional burden versus joint, sequential NPI intensity, sequential
vaccine contact preference, sequential NPI contact preference and actual vaccine
use. The joint search's elapsed time is not assigned to the sequential strategy.
Partial labels identify the inherited v2 comparator, and the saved minimum-
vaccine line is a reference rather than proof of a sequential-policy threshold.
Saved allocation values remain unsmoothed, with no secondary selection.
The separate receipt belongs to
`analysis_pipeline/logs/joint_vaccination_transition/v3_sequential_preview_p1/preview_plot_receipt.json`.
All 316,231 fixed-vaccination checks passed. Objective color scales match the
joint p1 figures without extension; all 111 prior images, 3,230 snapshot input
files and three source records passed unchanged hash checks. Representative
YLL and infection panels passed visual checks, with three representative
source points independently verified. The receipt retains full warning counts
with their scopes; joint-policy diagnostics and audits are not a new sequential
audit. The command refuses to overwrite existing images or its receipt.
This preserved view does not expand p1's coverage or establish full v3
independent acceptance. The abandoned joint task will not complete that validation.

### Validated sequential restart figures

The current `script_tmp/plot_sequential_vaccination_transition_repair_pair.py`
consumes only the accepted `v2_restart_repair0_12_r1` mixed aggregate:33 original
combinations, previously repaired24 and newly repaired0/12. Its new manifest,
mixed validation chain, exact summary hash and all367,236 cells must pass local
checks before rendering36 unsmoothed six-panel figures to
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Its distinct receipt
owner is
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/`.
The36-image delivery is complete: local aggregate replay, plot checks, all image
hashes and3024-by-1920 dimensions passed. Two layouts were visually reviewed.
The bound completion/time/cost record is
`logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/delivery_summary.json`.
Original chunk16 remains the selected source; its optional spot repair is deferred.
The preserved restart and repair24 plotters retain their own source contracts;
neither can substitute an old failed job, old aggregate or partial preview for
this mapping. No plotter runs optimization, smooths policies or selects results
for visual appearance. Detailed scientific histories remain on the server.

`script_tmp/plot_sequential_vaccination_transition_restart.py` consumes only the
accepted `outputs/sequential_vaccination_transition/v2_restart/summary.csv.gz`
and its validation chain. It does not optimize policies or call simulation code.
It requires zero errors, status `valid` or `valid_with_warnings`, matching SHA256
and byte counts, pinned manifest/configuration, 367,236 cells and all 36 complete
101-by-101 combinations. Use the check-only mode after synchronization:

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart
```

It writes 36 six-panel PNGs under
`figures/tmp/sequential_vaccination_transition_v2_restart/`, with a plot receipt
under `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart/`.
Panels show eventual burden, signed improvement over the original sequential
comparator, NPI intensity, vaccine contact preference, NPI contact preference
and actual vaccine use. Positive improvement means lower new burden; regressions
remain visible. Values are unsmoothed, all combinations of an objective share
scales, and the source Vmin line is a reference rather than a new certificate.
No image is produced until actual complete data pass these checks; existing
figures are never replaced. Historical pilot/compact/patch plotting entry points
and their images remain preserved under their original owners. The unsubmitted
v1 orchestration is retired; its historical evidence is summarized in
[ProjectHistory.md](../docs/ProjectHistory.md).

### Requested partial sequential restart figures

`script_tmp/plot_sequential_vaccination_transition_restart_partial.py` consumes
the isolated snapshot produced by
`experiments.sequential_vaccination_transition.partial_sync`. Selection is based
on individual `COMPLETED/0:0` compute records, with matching hashes and complete
per-combination coordinates, fixed-B and recorded B/C audit checks. The snapshot
is a partial preview; the complete run's global validation remains pending.

It renders only selected combinations under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`, with
source/output receipts under
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/`.
Six panels retain the final plotter's definitions, signed improvements and
unsmoothed policies; scales are shared within the selected objective groups.
Each figure prominently states partial coverage and pending full validation.
The plotter neither invokes optimization nor fills missing combinations, and
preserves existing final and historical figures. Detailed search/audit histories
are retained remotely rather than claimed as part of this local snapshot.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json --dpi 240
```

The default snapshot is the path shown above; the rendering receipt is
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/plot_receipt.json`.

The mixed-source p2 preview uses
`script_tmp/plot_sequential_vaccination_transition_restart_partial_p2.py` and the
verified `v2_restart_partial_p2/snapshot.json`. It renders exactly 34 unsmoothed
figures (33 original successes plus repaired chunk 24) under
`figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/`; chunks 0
and 12 are omitted rather than filled from failed results. The matching analysis
receipt records all 3024-by-1920 image hashes and keeps full-grid validation false.

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2 --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p2/snapshot.json --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_restart_partial_p2 --snapshot logs/sequential_vaccination_transition/v2_restart_partial_p2/snapshot.json --dpi 240
```

The result-only additive entry point
`script_tmp/plot_sequential_vaccination_transition_restart_partial_p2_add_chunk12.py`
authenticates the completed chunk12 compact record and all101 final rows, checks
10,201 cells and the unchanged original source, then preserves the first34
images and their receipt. It adds only
`v6_cumulative_infections_r0_2.png` to the same directory using the original p2
cumulative-infections scale. Its independent receipt is
`analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p2_add_chunk12/plot_receipt.json`.
Replay of the complete historical preview set uses the original PNGs in the
temporary figure archive.

### Selected v6/R0=2 panels and time curves

`scripts/plot_sequential_v6_r0_2_selected.py` redraws only the requested
cumulative-infection/death panels1/4/5 from p2: eventual infections/deaths, vaccine contact
preference and NPI contact preference. It verifies the selected source-image
receipts, prepared identities, accepted chunks12/13,202 final-row hashes and
20,402 complete coordinates/audits. Its two receipt-bound $R_0=2$ preview
images are available at their original paths. The original preference and infection
scales are retained; death burden uses0–350 per100,000 because the actual
selected maximum is344.67061226. Its preceding1155.94822243 scale is preserved
under `before_death_colour_scale/`, with unchanged source CSV hashes. Nearest-cell
rendering and Vmin dashed lines are retained. Two2845-by-774 PNGs, tightly
cropped from3024-by-912 canvases at240dpi with0.01-inch padding, go under
`figures/plots/sequential_vaccination_transition_v6_r0_2/`; figure CSVs and
`selected_points.json` use the analysis `v6_r0_2_selected_p2` output owner, with
a matching numerical-selection log receipt, retained byte-for-byte as a source
for the time examples. The first heatmap title is `Eventual cumulative infections`
or `Eventual deaths`, according to its objective; the remaining titles are
`Vaccine allocation` and `NPI allocation`. The presentation receipt is
`v6_r0_2_selected_p2/objective_titles_20261107/plot_receipt.json` under the matching analysis
log owner. The original35 tmp images remain unchanged. Use
`-B -m analysis_pipeline.scripts.plot_sequential_v6_r0_2_selected`, or
`--check-only` for source checks.

At the same initial15%/vaccine budget10% coordinate, the separately executed
`experiments.sequential_vaccination_transition.time_examples_converged` data stage saves
two accepted continuous-cohort trajectories before any time plot is made.
`scripts/plot_sequential_v6_r0_2_time_examples.py` reads the completed
`time_examples_immediate_c.py` stage, authenticates source hashes and checks
CSV/eight-age array agreement. It replaces the time PNGs at720dpi:3907-by-1956
for infections and3964-by-1956 for deaths, tightly cropped from4032-by-1920
canvases with0.01-inch padding;
the large left panel shows cumulative infections/natural-removal deaths, with
the exact vaccine allocation at upper right and transitional-NPI allocation at
lower right. Derived data
and receipts use analysis `v6_r0_2_time_examples_immediate_c` owners.

`scripts/plot_sequential_v6_r0_2_comparisons.py` adds four comparison PNGs after
`experiments.sequential_vaccination_transition.time_comparisons` completes its
independent data stage. The original four images are retained. The two five-panel
heatmaps add accepted vaccine-only B outcomes and the zero-budget B control,
with the latter repeated across unused vaccine budgets. Existing sequential
outcomes/preferences and Vmin lines are retained; the three outcome panels use
one burden scale. The two time figures add direct withdrawal300 and vaccine-only
withdrawal400 to the original sequential path. All three paths receive the same
day400 total exposure; the source phase prefixes and histories remain exact.
Observation ends1000, without a terminal-state claim or policy reoptimization.
The heatmaps stack two controls at left and align three larger panels at right
at2845-by-888 pixels; time comparisons are3907-by-2436
for infections and3964-by-2436 for deaths. Saved widths exactly match their
original images. Derived grid/curve/allocation CSVs and render/source receipts
use analysis `v6_r0_2_rebound_comparisons/v1` owners. The heatmap source remains
the accepted asymptotic grid; the time source is the prescribed finite schedule.
Time legends use three columns and two rows, expanded over all three axes.
Both controls are gray: direct withdrawal uses a standard `:` dotted line at2 pt with flat caps and
vaccination-only uses flat-ended dashes. A three-font-unit legend handle shows
two complete equal-length dashes. The preceding three-column legend render and identical
derived curve/allocation CSVs use the analysis
`v6_r0_2_rebound_comparisons/legend_three_columns_20261108/v1` owners; the
initial comparison receipt, preceding images and raw trajectories are preserved.
The preceding single-row heatmap and current standard-dot time revision, with byte-identical
numeric CSV copies, uses analysis
`v6_r0_2_rebound_comparisons/single_row_standard_dots_20261108/v1` owners.
The current heatmap layout uses analysis
`v6_r0_2_rebound_comparisons/stacked_ylabel_spacing_20261108/v1` owners.
The1.35-inch control panels share a left column; the three2.10-inch main panels
are centered beside them, with larger main-panel text and wrapped control
colorbar labels. The first main panel labels the shared vaccine-budget y-axis;
wider horizontal gaps separate all groups without changing font sizes.
The2845-by-888 canvas retains10–12-pixel top and bottom margins.
Grid CSV bytes, color scales and time figures are unchanged.

`plot_sequential_v6_r0_2_comparisons --budget-slices-only` also renders a
six-panel version for each objective from the accepted grid CSVs recorded in
the existing heatmap render receipt. The 2845 × 953 pixel canvas at 240 DPI
retains the original comparison's width. Two 330 × 330 pixel control
heatmaps stack at left, and the 650 × 650 pixel combined-outcome heatmap
spans both rows in the middle. At right, the 550 × 330 pixel panel with
$B=0,10,20$ slices sits centered above the two 330 × 330 pixel allocation heatmaps.
Each slice uses the 101 saved grid points along initial screening intensity.
The open-circle legend entry
$U_{\mathrm{crit}}(B)$ denotes the initial screening intensity where fixed
budget $B$ meets the plotted piecewise-linear vaccine-only withdrawal threshold
$B=V_{\min}$. At $B=0$, the circle marks the right endpoint of the initial
zero-requirement segment. The two added PNGs end in
`_rebound_comparison_budget_slices.png` and use the existing figure directory.

Both examples use vaccination300–400, one completion-time introduction of10
infections per100,000 at400, immediate transitional NPI400–800 and withdrawal
800–1000. There is no post-vaccination wait or later seed. C and observation
endpoints have no final-state requirement. Both views contain2,004 samples,
with linear0–1000 axes; colors remain blue/green/orange/red. No titles, endpoint
annotations, smoothing or policy optimization are added.
The canvas is5.6 by2.667 inches, reducing both preceding dimensions by1.5 while
retaining readable typography and stacked right allocation panels. Main labels
use11 points, main ticks9 points and the legend8 points; allocation labels use9
points and ticks7.5 points. Curves remain2.75 points.
The death time axis uses ylim0–100 with ticks0/25/50/75/100; infections retain0–30.
Its displayed ylabel is `Deaths (per 100,000 population)`; the saved cumulative
death series is unchanged. The label-only presentation record is under the
matching analysis log's `death_ylabel_20261107/` owner.
Main-axis labels use2-point padding, allocation-axis labels1.5 points;
both age-allocation panels use55-degree, right-aligned age tick labels. Extra
vertical separation keeps the upper age labels clear of the lower panel.
The layout predecessors are preserved in the matching analysis log's
`before_scale2p5/`, `before_tight_margins/`, `before_width1p2/` and
`before_bar_width_and_fonts/` and `before_reduction1p5/` archives; numerical curve/allocation
CSVs are unchanged. Only the four images in this selected folder use this
tight-crop change; shared plotters retain their existing margins.

The replaced60-day data, derived CSVs, receipt, plotter and PNGs remain under the
formal log's `before_fixed100/` archive. Earlier delayed-transition/full-tail
owners and the old observation log's `before_immediate_c/` remain preserved.
Original p2 figures are unchanged. Plotting consumes saved current data and
runs no model.

The preserved image is explicitly labelled35/36 and excludes chunk0. The accepted
full36 result and figures are tracked separately above; detailed chunk12
search/audit histories remain remote. No optimization or smoothing occurs.

### Vaccination and transitional-NPI time evolution

`scripts/plot_screening_transition_examples.py` reads the validated formal
`outputs/screening_transition_examples/v6_r0_3_initial25/` curves. It adds
`screening_v6_cumulative_r0_3_vaccination_30day_time_evolution.png` and
`screening_v6_cumulative_r0_3_transitional_npi_time_evolution.png` under
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/`, preserving the
nine existing source figures. Each 300-dpi, 2160-by-1620 figure shows incidence,
cumulative infections, intervention schedule and effective reproduction number,
with phase-switch markers and explicit later-seed/rollout assumptions. No
optimization or smoothing occurs in plotting. Data/image hashes and original
image preservation are recorded in
`analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25/plot_receipt.json`.
Use `-B -m analysis_pipeline.scripts.plot_screening_transition_examples` to render
a fresh owner, or append `--check-only` to check existing source data without
rendering. Numerical terminal times depend on seed and stopping tolerances;
reference/discrete Rt differences and source search warnings remain in the data.

The preserved four-panel scheduled examples use `scripts/plot_screening_transition_examples_day200.py`
and the checked `v6_r0_3_initial25_day200_60d_r3` result owner. It adds
`screening_v6_cumulative_r0_3_day200_vaccination_60day_time_evolution.png` and
`screening_v6_cumulative_r0_3_day200_transitional_npi_time_evolution.png` to the
same curated directory, preserving all previous images. The four-panel plots
show actual continuous cohort dynamics, day200 policy changes and day260 vaccine
completion/withdrawal. Tails longer than2,000 days use an explicitly labelled
time axis linear through day400 and logarithmic thereafter; no data are smoothed
or suppressed. The matching plot receipt is under the scheduled analysis-log
owner. Rendering and `--check-only` commands are in the reproduction guide.

The preserved two-panel presentation is
`scripts/plot_screening_transition_time_curves.py`. It reads the accepted r3
vaccination case and the selected `v6_r0_3_initial25_withdraw500_check` NPI case.
Each2700-by-1020 PNG contains only daily incidence and cumulative infections;
the intervention-schedule and reproduction-number panels are removed. Vaccines
are delivered on days200–260 with withdrawal on260; transitional NPI runs from
day200 to500. Phase colors/markers and the labelled linear-to400/log-later axis
are retained without smoothing or truncating the saved tail.

The files are
`screening_v6_cumulative_r0_3_vaccination_60day_epidemic_curves.png` and
`screening_v6_cumulative_r0_3_transitional_npi_withdraw500_epidemic_curves.png`
under `figures/plots/vaccination_and_transitional_npi_screening_v6_c/`. Source
identities, selected policies/times and CSV-to-eight-age agreement are checked
before rendering. Its receipt is
`analysis_pipeline/logs/screening_transition_examples/day200_60d_withdraw500_time_curves/plot_receipt.json`.
Use `-B -m analysis_pipeline.scripts.plot_screening_transition_time_curves` to
render fresh images or add `--check-only` to check source selection only. Existing
figures/receipts are preserved; no experiment or optimizer is invoked.

The current requested presentation is
`scripts/plot_screening_transition_cumulative_windows.py`: one cumulative-
infection panel above a separate allocation bar panel per figure, with linear time axes. It reuses vaccination data
through day400 and consumes the finite day550-NPI-withdrawal trajectory through
day700. Both still use the original `v6`, R0=3/initial25% source allocations and
the immediate90%-efficacy vaccine assumption. No new efficacy delay is added.
CSV points are checked against eight-age arrays, without asserting final-state
convergence or suppressing data within the window. The current style removes
titles, subtitles and in-plot endpoint text. Curves use1.1-point lines at720dpi and a
lower-right phase legend. Axis labels and phase-switch guides remain.
The three current time figures use6-point main-axis labels,5-point main ticks
and4.5-point legends; allocation labels use4.8 points and ticks4 points. Main
panels leave extra space above the bars, and the full vertical label is kept
inside the unchanged1344-by-1152 canvas.
Initial NPI is blue, the post-withdrawal curve is red, vaccination is green and
transitional NPI is orange. The post-withdrawal legend label remains
`NPI withdrawn`. Allocation bars match their corresponding intervention color.
Vaccine ylim is0–40 with10-point ticks; NPI ylim is0–60 with20-point
ticks, keeping both bounds at multiples of10 and limiting tick density.
The lower vaccine panel shows the eight original-age-group coverage fractions;
the lower transitional-NPI panel shows four screening bands0–19,20–39,40–59,60+. The shared
`scripts/screening_allocation_panels.py` renders exact saved fractions times100
and exports `vaccination_allocation.csv` and `transitional_npi_allocation.csv`
beside the curve CSVs. These bars are not normalized to sum100%, and vaccine
coverage is not multiplied by efficacy. Receipts bind the helper and exact
fractions, labels, displayed heights and axes.

It adds
`screening_v6_cumulative_r0_3_vaccination_60day_cumulative_day400.png` and
`screening_v6_cumulative_r0_3_transitional_npi_withdraw550_cumulative_day700.png`
to `figures/plots/vaccination_and_transitional_npi_screening_v6_c/`. The images
are1344-by-1152 at720dpi, matching the same-folder single-figure canvas. Main
and allocation panels are aligned vertically. The curated directory contains its nine original
strategy figures plus three current time curves. Only six superseded
time-evolution versions remain under the analysis log owner's `retired_figures/`
directory. Its `manifest.json` records their original/archived paths and hashes;
`restoration_manifest.json` records the original nine strategy images. The
NPI-on contact-allocation image now uses1406-by-1200 pixels: its right margin is
8 pixels, and all retained pixels match the original1512-by-1200 image. The
other eight strategy images retain their original hashes. This presentation-only
change is recorded in
`analysis_pipeline/logs/screening_transition_examples/npi_on_right_margin_20261107/receipt.json`.
Figure CSVs and the
`plot_receipt.json` use matching
`analysis_pipeline/{outputs,logs}/screening_transition_examples/day400_withdraw550_day700_cumulative/`
owners. Run `-B -m analysis_pipeline.scripts.plot_screening_transition_cumulative_windows`
to render fresh images, or add `--check-only` for source/window checks.

`scripts/plot_screening_direct_withdrawal.py` adds the no-additional-intervention
reference from the completed
`outputs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700/`
data. The scenario retains initial NPI until200, then fully withdraws it without
vaccine or transitional NPI and evolves through700. The plotter checks completed
data/validation receipts, source hashes, CSV/age-array agreement and the absence
of post-withdrawal screening/protection. It produces
`screening_v6_cumulative_r0_3_direct_withdraw200_cumulative_day500.png` in the same
curated directory, with1.1-point lines at720dpi, a lower-right two-stage legend, no title
or endpoint text, and ylim0–80 with20-point ticks. The full source through700
is validated before cropping the plot/curve CSV to500. Its lower panel uses the saved
four-band initial NPI allocation and exports `initial_npi_allocation.csv`.
Derived CSVs and provenance
are under the analysis `direct_withdraw200_day700_cumulative` output/log owners.
It performs no simulation and verifies all existing images unchanged. Use
`-B -m analysis_pipeline.scripts.plot_screening_direct_withdrawal`, optionally
with `--check-only` for saved-data checks.
Previous time plots/data/receipts are retained under each log owner's
`before_allocation_insets/`; no scientific output is replaced by this presentation.
The prior embedded-bar layout is preserved separately under
`before_separate_allocation_panels/` in each log owner.
The preceding smaller-font layout is preserved under `before_larger_fonts/`
in both current time-figure log owners; curve/allocation CSVs are unchanged.
