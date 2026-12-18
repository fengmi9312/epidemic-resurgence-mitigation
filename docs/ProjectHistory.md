# Project History

This file records material decisions and completed changes to the project. It
is a historical record, not the source of truth for the current repository.
Current structure and behavior are documented in the root `README.md` and
`docs/ProjectArchitecture.md`.

Entries are newest first. They summarize intent, resulting contracts, and
verification rather than reproducing command transcripts or chat history.

## 2026-12-18

### Publish selected figure data alongside the code

- Added the 23 original curve, grid, allocation, and selection files from four
  curated screening-transition and sequential-vaccination data sets to Git.
- Kept byte-identical presentation copies and all other generated data ignored.
  Disabled Git line-ending conversion for the published tables and selection
  record to preserve existing plot-receipt hashes.

### Define the Git publication scope for local artifacts

- Extended ignore rules for local previews, figure production files, new
  reports, test remnants, and downloaded literature while keeping curated plots,
  their dependencies, and the literature index, summaries, and metadata visible.
- Made the repository layout test check the published literature records.
  Downloaded files retain their separate byte-count and SHA-256 validation.

### Group the susceptible ensemble and two-group coupling experiment code

- Moved the susceptible-ensemble drivers, review code, clients and Slurm
  launchers into one package and the two-group coupling runner and model
  into a separate package. The shared screening profile definitions remain
  directly under `experiments/`.
- Updated the commands, imports and staging paths. Completed-run
  verification still uses the exact frozen execution manifests and their
  original runtime files.
- Verified the five historical deployment requests and rerendered the two
  susceptible-ensemble figures and the two-group coupling figure in
  isolation. All three PNGs matched their curated versions byte for byte.

### Restore the screening penalty tolerance overview command

- Restored the four curated tolerance overview renders from the accepted
  local results. Preserved the manifest-bound historical settings as an exact
  configuration snapshot for plotting and retained the source, artifact and
  policy-count checks.
- Added separate figure and metadata destinations for isolated rendering.
  All four PNGs reproduced byte for byte, and the full curated figure
  inventory retained its hashes. Verified that missing or altered frozen
  sources and mismatched result digests still block rendering.

### Align curated figure commands with their published output paths

- Made `figures/plots/` the default destination for the 16 closure penalty
  figures, ten sequential closure figures, and the combined five-coupling
  screening figure. Kept explicit preview modes for the existing delivery
  clients and moved the sequential closure and two-group coupling plotters to
  `analysis_pipeline/scripts/`.
- Set the free screening continuation axes to 0.65 pt spines and 5.8 pt tick
  labels. All 28 isolated renders matched the existing curated PNGs byte for
  byte. The complete curated directory retained its original hashes.

### Archive experiments outside the curated figure dependencies

- Traced the existing `figures/plots/` files to their producers and protected
  whole experiments, upstream dependencies, and sibling outputs from the same
  producers. Archived 22 independent or retired experiment and diagnostic groups
  with 855 files. All 190 curated files matched their pre-archive hashes.
- Restored the receipt-bound p2 and two-group coupling source previews and their
  plotters from the temporary snapshot. The p2 source verifier accepted both
  objective combinations and all 20,402 cells.

### Archive the existing temporary figures and plotting sources

- Moved 480 preview PNGs and one parameter table to a dated local archive,
  preserving their original relative paths and SHA-256 values. Future
  previews can be rendered into the Git-ignored `figures/tmp/` directory.
- Archived all 41 temporary plotting sources and 18 related source files.
  Moved 24 standalone scripts and kept original-path copies of 17 modules
  referenced by active code, tests, or frozen provenance records.

## 2026-12-15

### Use a continuous gradient in trade-off figures

- Updated the fixed-intensity screening and closure trade-off plots to use
  a continuous blue–light gray–orange gradient for samples and optima, with
  light gray and an emphasized tick at $R_{\mathrm{eff}}^{\mathrm{post}}=1.0$.
- Adopted the continuous `managua` palette for all 18 curated trade-off panels.
  The gradient transitions from gold through dark purple at the emphasized
  $1.0$ tick to cyan, with tick positions linear in the reproduction number.

## 2026-12-14

### Mark the withdrawal reproduction threshold in trade-off figures

- Added a color boundary at $R_{\mathrm{eff}}^{\mathrm{post}}=1$ to the
  fixed-intensity screening and closure trade-off plots, including compact
  screening panels. The sample points and optimum markers share the blue
  scale below the threshold and the orange scale at and above it.

## 2026-12-11

### Compare free-closure allocations across the reproduction-number sweep

- Added a curated cumulative-infection figure showing how school, work,
  and other settings contribute to total closure intensity at each saved
  $R_0$ from $1.1$ to $11$. The two panels show the post-withdrawal policy
  and the on-intervention policy at the matched intensity.
- Added `--stacked-allocations` to render the comparison from the validated
  free-closure summary and reciprocal contacts.
- Rendered both comparisons with the same panel layout and setting colors.
  Scaled both to 1205 × 480 pixels to match the height of the compact
  final-state figure.

## 2026-12-10

### Widen the outcome panels in the closure tolerance overviews

- Removed the setting-preference panel from both curated $R_0=3$ overviews
  and used its space for the added and post-withdrawal outcomes. The revised
  figures use the validated closure grid and the original 5184-by-1908
  canvases at 720 DPI. Recorded the publication in
  `tolerance_overview_r0_3_layout_publication.json`.
- Increased the horizontal spacing for the on-intervention y-axis labels
  in both overviews and recorded the updated figures in
  `tolerance_overview_r0_3_label_spacing_publication.json`.
- Applied the same six-panel layout and y-axis label spacing to both
  $R_0=9$ overviews and recorded the updated figures in
  `tolerance_overview_r0_9_layout_publication.json`.

## 2026-12-09

### Update screening penalty reduction figures

- Plotted 34 saved $R_0$ points at intervals of 0.3 for the cumulative-infections
  and deaths reduction figures. The full sweep remains the source, and the
  final-state figures use all 101 points.
- Renamed `screening_penalty_v6_{c,d}_allocations.png` to
  `screening_penalty_v6_{c,d}_reductions.png` to match the plotted relative reductions.
- Moved the deaths legend to the upper right of the on-intervention
  deaths panel, above the curves.

## 2026-12-08

### Compare post-withdrawal screening landscapes across age-group coupling

- Added a local v6 grid experiment for age groups 0–39 and 40+. Six levels of
  between-group contact share the same calibrated open $R_0=3$.
- Defined validation for all 61,206 screening policies and separate previews
  for cumulative infections and deaths. The plots show discrete grid minima
  and the withdrawal reproduction threshold.
- Added the 0–29 versus 30+ comparison using the same eight-age US inputs,
  six coupling levels and calibrated open $R_0=3$. It uses its own
  validated landscape and two preview figures.
- Added an open $R_0=4$ option and evaluated the 30-year split using the same
  age-specific inputs and full six-grid scan. The run uses a separate
  landscape, validation receipt and two previews.
- Added a configurable six-coefficient set. The 30-year comparison at
  $R_0=4$ uses $1,0.8,0.4,0.2,0.1,0$ in a separate landscape and preview
  directory.
- Added a two-row comparison from the accepted landscape. It aligns the six
  couplings, uses a shared scale within each outcome row and records the
  combined preview in its own receipt.
- Added a 51,005-policy comparison and narrower two-row preview for the
  30-year split at $R_0=4$ with five couplings $1,0.5,0.2,0.1,0$.
- Copied the approved five-coupling figure to
  `figures/plots/two_group_screening_coupling_age30_r0_4/` after verifying
  that its bytes matched the combined plot receipt.

### Sample v6 susceptible states with case-specific lower bounds

- Derived an eight-age lower bound for each objective and integer
  $R_0=2,\ldots,11$ from the second-opt post-withdrawal state behind the v6
  final-state figures. Matched both figure sources to the validated aggregate
  and checked 20 age profiles against the saved cells and plotted outcomes.
- Added an isolated lower-bound ensemble with 1,000 supercritical profiles
  per case, the frozen original v6 optimizer, strict validation and a
  temporary two-panel final-burden renderer.
- Added a separate review for 317 archived restart gaps in the accepted
  lower-bound ensemble. The 200 cumulative-infection and 117 death targets
  use the frozen critical review search and two strict replays before an
  improved policy enters the derived ensemble.
- Added a separate supplementary plot of the accepted lower-bound review's
  final distributions. It uses all 20,000 rows with 317 validated improvements
  and the established two-panel, 2760 × 1095 layout.

### Connect the v6 transition slices to age susceptibility

- Replaced the v6 cumulative-infection four-pathway slice layout with
  post-transition curves at $R_0=2,4,6,8,10$ and two $R_0=4$ age-susceptibility
  panels, after initial suppression and after transitional screening. Both
  threshold types are marked. The age panels use saved percent-grid intensities
  between the thresholds. The three panels occupy the full canvas, with
  the curve legend alongside the first and a shared vertical colorbar on the right.
- Retained the 5736 × 1512 pixel canvas and 720 DPI. Age endpoints come from
  the validated formal table with the official transition-refinement overrides;
  no epidemic simulation or strategy optimization is rerun. The new render
  receipt is `screening_v6_cumulative_final_state_r0_slices_susceptible_r0_4.json`
  under `analysis_pipeline/logs/vaccination_transition_panels/`.
- Extended the three-panel format to the six companion screening and closure
  figures, each with its own validated outcomes, threshold crossings and
  $R_0=4$ age endpoints. Preserved their 4392 × 1158 pixel canvases at 720 DPI
  and recorded the refreshed figures in
  `final_state_r0_slice_sets_susceptible_r0_4.json`.

## 2026-12-07

### Publish the shared model-parameter figures

- Published the two approved figures and editable parameter table in
  `figures/plots/shared_model_parameters/`. The first figure combines population,
  reciprocal contact matrices and IFR. The second shows the baseline timing
  distributions and calibrated screening profiles.
- Moved their renderer to the formal analysis scripts and checked the
  published files against the approved preview checksums.

## 2026-12-06

### Compare the four curated v6 final-state surfaces

- Added a horizontal slice comparison at $R_0=2,4,6,8,10$ using the existing
  validated cumulative-infection heatmap data and transition refinement. The
  shared marker records the initial-screening withdrawal threshold.
- Extended the slice layout to the other six curated vaccination and transition
  sets, using each folder's accepted data layers and original outcome units.
- Set the six additional slice figures to 4392 × 1512 pixels at 720 DPI using
  the combined width of the two v6 cumulative-infection transition heatmap
  figures. Then scaled the layout proportionally to 4392 × 1158 pixels,
  rounding the height to the nearest pixel. The v6 cumulative-infection slice
  figure retains its 5736 × 1512 pixel canvas.

### Audit the largest v6 susceptible-ensemble restart differences

- Added a separate 127-case critical-threshold review, with 73 infection and
  54 death coordinates selected by the archived objective differences.
- Preserved the original archive and execution snapshot. The follow-up uses
  strict replay to gate objective improvements and produces a paired violin
  comparison from the separate validated result.
- Extended the review to 28 additional cases using the archived search and
  acceptance functions unchanged, with an isolated aggregate and paired
  comparison bound to all 155 decisions.
- Published the supplementary two-panel figure using the accepted combined
  review, with one distribution per objective and baseline reproduction number.

### Add the free-screening v6 susceptible ensemble

- Defined a fixed-seed set of 1,000 initially supercritical eight-age profiles
  reused across ten baseline reproduction numbers and two free second-opt
  objectives. Initial removed mass and its age-specific IFR-weighted deaths
  enter the corresponding final cumulative burdens.
- Added the BSCC dependency chain, aggregate validation, and a temporary
  empirical violin renderer for the accepted 20,000-policy result.
- Froze a separate v6 runtime and input inventory so that the ensemble uses
  the same dependency versions on the cluster and in the local pilot.

### Select the original sequential closure rebound comparisons

- Retained both objectives' original rebound comparisons and four-panel row
  figures in `figures/plots/sequential_closure_transition_r0_2/`, while
  withdrawing the two budget-slice layouts from that curated directory.
  The current selection contains ten PNGs, five per objective. The budget
  slices remain as identical temporary previews.
- Recorded the selection in the analysis
  `rebound_comparison_selection_publication.json`, preserving the earlier
  publication records.

## 2026-12-04

### Match free-closure figures to the compact screening format

- Redrew the eight free-closure overview PNGs at 300 DPI. Final-state plots
  use 648 × 480 pixels and grouped strategy legends. Setting-preference,
  total-closure and weighted setting-allocation plots use 648 × 384 pixels.
- Aligned the six regular 2851 × 1805 closure trade-off figures with the
  v6 deaths screening layout. Added `--overwrite` to the trade-off renderer
  for updating the selected PNGs from the accepted case data.

### Add fixed-intensity closure trade-off figures

- Evaluated feasible closure allocations on the contact-weighted intensity
  section defined by the accepted free-closure post-withdrawal policy.
  The new local experiment covers infections and deaths at $R_0=2,5,8$ and
  strictly replays both saved policies at matched intensity.
- Added six curated trade-off figures for the on-intervention burden and
  the additional burden after withdrawal, colored by the reproduction
  number at withdrawal. Recorded the figures and case gates in
  `analysis_pipeline/logs/closure_fixed_strength_tradeoff/v1/publication.json`.

### Add the sequential vaccination and weighted closure comparison

- Added a separate $R_0=2$ sequential vaccination and closure experiment that
  pins the accepted first-opt policies and compares cumulative infections and
  deaths over a shared initial closure and vaccine-budget grid.
- Added a held Slurm chain with strict policy replay, two independent audit
  gates, three matched time paths at weighted initial closure 60% and vaccine
  budget 10%, and ten validation-bound temporary figures.
- Verified publication of 61 immutable runtime files against 13 read-only
  inputs and released Slurm jobs `39288290` through `39288294` at 04:09:52 on
  December 4 (Asia/Shanghai). The compute array has 20 elements at 96 CPUs
  each. The released receipt and background retrieval logs are under
  `logs/sequential_closure_transition/r0_2_v1/`.
- Published all ten accepted PNGs in
  `figures/plots/sequential_closure_transition_r0_2/` and recorded their
  matching hashes in the analysis publication receipt.
- Added one 2845-pixel-wide four-panel rebound comparison per objective
  from the accepted closure grid and recorded the two curated PNGs in
  `rebound_four_panel_row_publication.json`.

### Add the contact-weighted closure penalty study

- Added a server-run closure penalty study for cumulative infections and
  deaths with 1%, 2%, and 5% relative post-withdrawal loss caps. It computes
  contact weights from the same reciprocal contact matrices and population
  vector as the formal closure plots.
- Added a held Slurm chain for the two complete three-setting grids and the
  continuous penalty sweep. Strict grid minima enter the sweep reference
  search before caps freeze. Validation binds the accepted cap membership,
  2,020 sweep records, 2,060,602 grid policies, and exact transfer hashes.
- Added a result-only renderer for off-intervention burden, penalty
  improvements, setting preference, allocations, boundary slices, and
  full-grid tolerance overviews in two temporary preview directories.
- Completed all 44 physical Slurm allocations with exit code `0:0`. The
  delayed cleanup of sweep task `39287341_16` cleared before the original
  aggregation and validation jobs ran. The final gate reported zero errors
  and retained 133 local-search disagreement warnings. Active compute took
  565 seconds along the critical path, with 16.77 allocated CPU-hours and
  1.90 node-hours. Verified the hashes of 138 synchronized data and log files
  and 24 preview PNGs. The 42 original screening-penalty and free-closure
  figures matched their pre-run hashes.
- Published all 24 accepted PNGs in `figures/plots/penalty_closure_c/` and
  `figures/plots/penalty_closure_d/` and recorded their matching hashes in
  the analysis publication receipt.
- Replaced the six separate boundary-slice figures per objective with one
  contour-free figure. The two rows show $R_0=3,9$, and each of the three
  fixed-setting columns retains its 0% and 100% faces. Recorded the
  replacement hashes in `boundary_slices_publication.json`.
- Split the combined boundary slices into separate $R_0=3$ and $R_0=9$
  figures per objective. Each figure uses 0% and 100% rows and one
  column per fixed setting, with tolerance contours omitted. Recorded the
  four replacement PNGs in `boundary_slices_by_r0_publication.json`.
- Removed the qualifying-strategy header from the four curated tolerance
  overviews and recorded their hashes in `tolerance_overview_publication.json`.
- Adjusted legend spacing on the two curated allocation figures and recorded
  their hashes in `allocations_layout_publication.json`.
- Increased the space between the legend and panel titles in the four
  curated final-state and setting-preference figures. Recorded their hashes
  in `final_states_and_preference_layout_publication.json`.

### Add equal-setting closure sensitivity versions

- Added fixed and free closure versions for cumulative infections and deaths
  that use the arithmetic mean of the three setting rates as the resource
  total. They retain contact-weighted closure intensity for comparison. The
  fixed version derives new first states for vaccination and transitional
  closure. Its secondary transition search minimizes equal-setting intensity
  within the original primary objective tolerance.
- Added a held, manifest-pinned Slurm chain for the 20,402-coordinate fixed
  study and a separate local configuration for the 202-coordinate free study.
  The twelve-point pilot passed strict replay and retained four continuation
  warnings. Validation and scoped synchronization precede separate preview
  rendering with direct setting rates.
- The free run completed all 202 coordinates on eight local workers in
  1,091 seconds. The independent gate reported zero errors and warnings.
  All 45 physical Slurm allocations for the fixed run completed with exit
  code `0:0`. Its 20,402-coordinate aggregate passed with zero errors.
  Continuation validation retained 4,624 buffer search and selection warnings
  across 3,889 coordinates. Active compute critical path was 462 seconds.
  Slurm accounted for 228.26 allocated CPU-hours and 2.40 node-hours. The
  scoped transfer verified six aggregate files and 130 log files or worker
  receipts by SHA-256. The four preview directories contain 20 verified PNGs,
  and all 20 source figures retained their pre-render checksums.
- Updated the equal-setting strategy previews to use signed setting
  preference. The initial and transitional figures each show one preference
  heatmap, with mean intensity also shown for transitional closure. The free
  strategy figures compare both policies against zero. Added
  `--setting-preference-only` to redraw these six previews.

### Show closure contributions by setting

- Replaced the age contact-preference panels for initial, transitional, and
  free closure in the four curated closure plot directories. The school,
  work, and other panels plot `100 * q_s * c_s` from the validated policies
  and matched non-home contact shares. Their contributions sum to the
  closure total. The free curves compare on-intervention and post-withdrawal
  optimized policies using the same measure as the existing allocation bars.
- Added `--setting-contributions-only` to both plotters for scoped
  redrawing at the existing PNG paths. Vaccine allocation panels continue
  to show age-based contact preference.
- Updated the closure preference figures to show one signed value per
  policy, `100 * (sum(q_s * c_s) - mean(c_s))`. The measure compares closure
  intensity weighted by baseline contact volume with the arithmetic mean
  across school, work, and other. The fixed-total figures
  show signed initial and transitional preference heatmaps, paired with
  total intensity for the transition. The free figure compares the two
  optimized policies over $R_0$. The scoped redraw flag is
  `--setting-preference-only`.

## 2026-12-03

### Add vaccine-budget slices to sequential rebound comparisons

- Added infection and death comparison figures with six equal-size panels at
  v6 and $R_0=2$. The new line panel reads the saved combined-intervention
  outcomes at vaccine budgets of 0%, 10%, and 20% across the initial-screening
  grid. The five heatmaps use the accepted comparison data and all original
  figures are retained.
- Matched the six-panel canvas to the 2845-pixel comparison width using
  456 × 456 pixel plot areas and a tighter gap between the two right columns.
  Open circles show where the saved budget slices meet the plotted minimum
  vaccine requirement. The $B=0$ marker uses the right endpoint of the
  initial zero-requirement segment.
- Widened the plot areas to 552 × 456 pixels and narrowed the column gaps
  within the 2845-pixel canvas. The slice legend now denotes the initial
  screening intensity at the vaccine-only withdrawal threshold by
  $U_{\mathrm{crit}}(B)$.
- Extended the plot areas vertically to 552 × 552 pixels within a
  2845 × 1430 pixel canvas. Horizontal spacing and the slice legend stayed
  the same.
- Reduced the canvas to 2845 × 953 pixels by centering the larger
  combined-outcome heatmap across both rows. The budget slices span the
  two allocation heatmaps at right, and the two controls remain stacked at
  left.

## 2026-11-29

### Compare screening allocations at a fixed total

- Added a v6 experiment at $R_0=5$ that fixes the population-weighted
  screening intensity to the validated post-withdrawal reference. It
  evaluates feasible age allocations and compares the infections accumulated
  during screening with those added after withdrawal.
- Added a preview plot that marks the two strategies at the shared total.
  The effective reproduction number at withdrawal is derived from the
  remaining age-specific susceptibility and shown by point color.
- Added the trade-off figure to `figures/plots/npi_off_screening_v6_c/` at
  the screening-total figure's 3.96 × 2.508 inch size.
- Extended the experiment for cumulative infections at $R_0=2,8$ and deaths
  at $R_0=2,5,8$. The selected post-withdrawal reference supplies the
  matched screening total for each case, and the renderer writes those
  comparisons as temporary previews on the same canvas.
- Published the five additional trade-off figures in the cumulative-infections
  and deaths plot directories at 2851 × 1805 pixels and 720 DPI.
- Added six compact renditions at 648 × 480 pixels and 300 DPI, matching the
  framework final-state figure. The infections plots go into
  `figures/plots/framework_illustration/` and the deaths plots into
  `figures/plots/npi_off_screening_v6_d/`.
- Scaled the two $R_0=5$ compact figures to 1166 × 864 pixels at 300 DPI
  to match the combined height of the framework contact-preference and
  final-state figures.

## 2026-11-16

### Standardize compact free-screening comparisons

- Reduced the left margin of the compact v6 cumulative-infection allocation
  figure at $R_0=4,8$ from 103 to 26 pixels on the 648 × 384 canvas.
- Published compact contact-preference and final-state pairs for v5 cumulative
  infections and deaths, v6 deaths, and v7 cumulative infections and deaths.
  The v6 deaths pair replaces the four-view suite. The deaths panels share
  a 0–1,000 cumulative-deaths-per-100,000 scale.
- Checked the plotted values against the corresponding validated summaries,
  the contact-preference calculation, and the 300-DPI canvas dimensions.

### Render all penalty boundary slice pairs

- Grouped the validated $R_0=3,9$ screening boundary grids into six four-panel
  figures per objective and reproduction number. Added 20 pair figures and
  tightened the vertical margins on the four existing figures. The $R_0=9$
  identifier appears in filenames and render metadata.
- Checked the 96 plotted arrays against their source planes and verified the
  fixed endpoint order, the axis bands, and the 720-DPI dimensions.

### Refine cumulative-infection closure transitions

- Replayed the existing fixed-total first states and identified 266
  supercritical coordinates whose saved zero transition missed a strictly
  lower cumulative-infection solution. Added a separate full-grid companion
  that prioritizes these coordinates and audits the complete supercritical
  subset with independent search starts.
- Bound the original states, runtime, independent audit, acceptance and
  synchronization to a new run owner. The preview renderer uses the validated
  companion to draw the three transitional-closure heatmaps in `figures/tmp/`.
- Slurm jobs 38765960–38765966 completed all 50 physical allocations with
  exit status `0:0`. The 10,201-point validation reported zero errors and
  1,789 improvements larger than one infection, including all 266 priority
  coordinates. Independent search found 25 primary scores more than one
  infection below the initial enhanced search. The compute critical path took
  117 seconds and the run used 44.51 allocated CPU-hours and 0.504 node-hours.
- Verified the hashes of the six synchronized scientific files and the 100
  scheduler streams. Rendered three 720-dpi heatmaps directly from the
  accepted grid.

### Recalculate free closure at R0=1.3 for YLL

- Used the validated 21% fixed-total allocation as the first start for the
  local free-closure search. The lowest strictly evaluated candidate used
  18.6736% weighted closure and reduced cumulative post-withdrawal YLL by
  1,263.15 relative to the original cell. Recalculated first-opt at the same
  weighted total.
- Recorded the supplementary result in
  `outputs/second_wave_dynamics/v1_yll_r0_013_refinement/result.json` and its
  run recipe in the corresponding logs directory. A tighter terminal-state
  replay reproduced both selected allocations' YLL. The result records
  disagreement among the unconstrained differential-evolution runs.
- Rendered a temporary YLL comparison with free screening v6. The closure
  panel uses both recalculated allocations at $R_0=1.3$ and includes a
  close-up of that point. The PNG records the source summary and refinement
  hashes.

### Draw NPI-off comparisons for screening deaths and free closure

- Rendered four figures each for v6 screening deaths and for free-closure
  cumulative infections and deaths from the validated summaries. The three
  figure sets cover terminal states, the shared intervention total, contact
  preference and allocations at $R_0=4$ and $8$.
- The closure panels report setting contributions as shares of baseline
  non-home contact volume. Contact preference uses the age-specific fractions
  of total baseline contacts removed. Checked the plotted values against the
  source rows and contacts and verified the 720-DPI canvases.

### Draw fixed-total closure vaccination and transition heatmaps

- Rendered six PNGs each for cumulative infections and deaths from the
  validated `first_opt_dynamics/v2` grid. The panels share the screening layout
  and delineate regions I, II and III using the closure-specific thresholds.
- Verified contact-volume-weighted closure totals and eight-age vaccine totals
  against the saved allocations. The render receipt preserves 1,883 infection
  cells and 1,571 death cells with unresolved buffer repeat-search agreement.

### Extend the v6 screening penalty figures to deaths and R0=9

- Validated all 244,824 v6 boundary-grid points at $R_0=9$. Rendered the
  death-objective figures from the accepted penalty sweep and the two
  objective-specific $R_0=9$ slice figures.
- Prepared the complete 1%-grid tolerance extension at $R_0=3,9$, with
  objective-specific references from the accepted sweep and shared
  $R_0=9$ final-state evaluations. The dedicated run owner records its
  deployment, scientific checks, submission and synchronization.
- All 24 physical jobs completed successfully. Validated both
  104,060,401-point grids and verified the three synchronized aggregates
  and 720-DPI overview figures. The run's `completion.json` records the
  measured timings, allocation costs and final figure hashes.

## 2026-11-14

### Use the R0=3 screening allocation examples

- Replotted the reference and nine penalty allocations at $R_0=3$ from the
  validated v6 cumulative-infection sweep on the 7.2-by-1.8-inch canvas.
  Recorded the selected policies and figure hash in
  `analysis_pipeline/logs/penalty_v6_c/allocation_examples_render_metadata.json`.

## 2026-11-13

### Add full-space tolerance distributions to the penalty figures

- Added `screening_penalty_v6_c_susceptible_by_age.png` to the curated penalty
  figures. The plot shows the complete age distributions at the 1%, 2% and
  5% loss tolerances from the accepted $R_0=3$ full-space scan. It retains
  median, interquartile range and full range markers and omits the reference
  overlays. The `--susceptible-by-age` mode records the source and quantiles
  beside the other penalty figure metadata.
- Added `screening_penalty_v6_c_contact_preference_by_tolerance.png` for the
  same three tolerance sets. The `--contact-preference-by-tolerance` mode
  derives the metric from the saved screening rates and validated contact
  matrix. The empirical violins use all 46,488, 271,121 and 2,364,066 eligible
  policies, with median contact preferences of -7.23, -6.03 and -4.17 pp.
- Added `screening_penalty_v6_c_screening_intensity_by_tolerance.png`.
  The `--screening-intensity-by-tolerance` mode plots each policy's
  population-weighted mean screening rate for the same three tolerance sets.
  The medians are 38.35%, 34.64% and 33.40%. The ranges agree with the
  earlier calculation of total screening intensities for the reference family.
- Combined these three distributions in `screening_penalty_v6_c_tolerance_distributions.png`
  with a wider age panel and the final-state figure's 7.2-by-2.5-inch canvas.
  The `--tolerance-distributions` mode marks the saved unpenalized allocation
  in each panel. Its contact preference is -10.90 pp and its overall screening
  intensity is 52.33%.
- Added `screening_penalty_v6_c_final_size_by_tolerance.png`. The
  `--final-size-by-tolerance` mode compares cumulative infections during
  intervention and after withdrawal for the same three tolerance sets.
  Both panels use a shared scale and mark the saved reference allocation
  at 53.44% of the population.
- Added `screening_penalty_v6_c_tolerance_overview.png` with the age
  distribution on the left and the other four distributions on the right
  in a two-by-two grid. The `--tolerance-overview` mode uses the final-state
  canvas and marks the saved optimal allocation in all five panels.
- Expanded the tolerance overview to seven panels on the same canvas.
  The right grid adds screening inequality from the penalty objective and
  empirical exceedance curves for infections added after withdrawal. The
  reference allocation has inequality 0.736 and zero added infections.
- Changed the added-infections panel to empirical violins by tolerance
  and marked the zero reference with a horizontal dashed line.
- Moved age susceptibility to the right of the six tolerance panels.

## 2026-11-10

### Complete the requested full-space screening susceptibility computation

- Added an independent1%-step four-band v6/R0=3 forward scan of104,060,401
  configurations, with the saved best-found reference and all three relative
  caps unchanged. No optimizer or model equation was changed.
- Added101 resumable atomic prefixes, complete-coordinate/physical-state/replay
  validation and aggregate gates. Full scalar scores/susceptibility and every
  largest-cap eight-age profile remain available for synchronization.
- Added a complete held scheduler chain, direct headroom/actual-acceptance checks,
  serial existing-client follow-up, local digest verification and all-policy
  age-density/empirical-CDF tmp plots. The implementation supports up to20
  concurrent96-core allocations under the observed1920-core user limit.
- Seven focused checks passed, including a real1331-point prefix and Windows
  client path/receipt-byte verification; seven original
  reference points also replayed within1e-10. Original failed fixture evidence
  is retained. Runtime/deployment/submission status is owned by
  `logs/screening_boundary_grid/v6_r0_3_full_space_v1/handoff.json`.
- Guarded deployment and its preview/post-transfer checks passed. The complete
  24-allocation chain was accepted and released at03:44:17UTC:
  `38649435 -> 38649436[0-19] -> 38649437 -> 38649438 -> 38649439`.
  The compute array requests20 nodes with96 CPUs and64 GiB each; all stage
  dependencies, finite wall limits and owned paths passed actual acceptance.
  The frozen released receipt and deployment evidence are retained in
  `post_submission_handoff.json` beside the live handoff.
- Completed all24 physical tasks with `COMPLETED/0:0`; full-grid and aggregate
  validation report zero errors. The compute calendar window was338 seconds;
  cell validation, aggregation and final validation used7,32 and8 seconds.
  Actual allocation accounting is147.0106 CPU-hours and1.5431 node-hours,
  without array-parent/step duplication. Process busy-CPU time remains unknown
  because the scheduler returned zero `TotalCPU` for every allocation.
- Corrected the local transfer helper to use papp's supported compression and
  exclusion flags; its `-a` option selects an API gateway rather than archive
  mode. The original transfer failure and client snapshot remain preserved.
  Two focused checks and the corrected real transfer preview passed. Frozen
  scientific sources, manifest and submission identity remain unchanged.
- Synchronized all106 scientific files, including101 complete prefixes, and71
  scheduler/compute/submission log files; runtime caches remain remote. Local
  hashes, full-grid coverage, nested tolerance counts and age-weighted mass
  checks passed. The1%,2%,5% caps contain46,488,271,121 and2,364,066 policies.
  Validated synchronization took192.84 seconds and plotting5.50 seconds.
- Rendered and visually reviewed
  `figures/tmp/screening_full_space_v6_r0_3_susceptible_by_age.png` and
  `figures/tmp/screening_full_space_v6_r0_3_susceptible_cdf.png`, using every
  eligible policy without subsampling or smoothing. The first uses1-percentage-
  point age-density bins and the immutable best-found reference curve; the
  second is the exact population-susceptibility empirical CDF. Completion and
  numeric/visual review are recorded in the run's `completion.json` and
  `analysis_pipeline/logs/screening_boundary_grid/full_space_v1/final_review.json`.
- Added the requested local presentation revision through `--distribution-view`:
  a single grouped empirical-violin figure with median, quartile and range
  markers, plus a filled total-susceptibility density figure. Both share the
  blue/teal/ochre tolerance palette, larger labels and a plain white background.
  Every accepted configuration contributes to0.1-pp age bins and0.025-pp total
  bins; histogram masses and exact summaries are checked. Previous images,
  receipts and the preceding plotter are retained. Scientific data and server
  execution are unchanged. Numeric/visual review is under the same analysis
  owner's `distribution_view_v1/` directory.
- Added the requested standalone overall-susceptibility violin comparison via
  `--overall-view`. The figure uses the same three tolerance colors and exact
  median/quartile/full-range markers, with a weighted reference line. Saved
  totals were checked against the population-weighted eight-age fractions;
  all46,488,271,121 and2,364,066 eligible policies contribute. The new image is
  `figures/tmp/screening_full_space_v6_r0_3_susceptible_overall.png`, and its
  numeric/visual review is under the same analysis owner's `overall_view_v1/`.
- Added the requested same-intensity on-intervention comparator at the frozen
  reference's exact weighted total0.523335652257432. A32-start constrained
  production search and16 independent audit starts agreed within4.83e-11;
  all48 starts succeeded, the selected resource residual is zero, and strict
  replay passed. The eight-age reference gives98.9438% overall susceptibility
  before withdrawal, compared with46.5622% for the post-withdrawal optimum.
  The new comparator's post-withdrawal cumulative infection fraction is0.827280,
  so it is shown separately from the unchanged1%/2%/5% post-loss sets.
- Added two local comparison figures via `--matched-on-reference`, with a
  purple on-intervention reference, the original gray post-withdrawal reference
  and an explicit overall y-axis break. The separate policy/search owner is
  `screening_boundary_grid/v6_r0_3_matched_on_reference_v1/`; plotting review
  uses the full-space analysis owner's `matched_on_reference_v1/` directory.
  The local search/audit took52.64 seconds and49.59 process CPU-seconds.
  Existing grid data and all earlier figures remain intact; finite search
  agreement is retained without claiming a global mathematical certificate.
- Added the requested ten-strength reference family across the union of the
  current1%/2%/5% post-loss sets. Their respective ranges are
  0.22200019–0.53705772,0.16293448–0.55234070 and0.14538430–0.57551982.
  Ten equally spaced totals, including union endpoints, each use32 production
  starts and16 independent audit starts for on-intervention cumulative infections.
  All480 starts succeeded; maximum objective disagreement was5.20e-12 and
  resource residual5.56e-17. Independent first-state replay at ctol1e-12 matched
  every saved age fraction exactly. Finite search is not a global certificate.
- The ten-reference computation took52.18 calendar seconds and125.89 summed
  worker process CPU-seconds with eight local single-threaded workers. Overall
  pre-withdrawal susceptibility spans44.1225%–99.1708%. Saved ten allocations,
  age/overall susceptibility, design, CSV and validation under the new
  `screening_boundary_grid/v6_r0_3_on_strength_grid_v1/` output/log owners.
  Rendered and visually reviewed the new tmp age/overall-versus-strength image;
  the accepted full-space data, single-strength reference and seven earlier
  images remain unchanged.
- Rendered the ten validated policies as references on the existing age and
  overall susceptibility distributions through `plot_on_strength_grid
  --as-reference`. Purple strength colors distinguish the reference family;
  the original post-withdrawal reference remains dashed gray. All tolerance
  counts, empirical quantiles and previous figures are preserved. Separate
  `{age,overall}_with_strength_references.png` tmp images and the
  `on_strength_grid_reference_v1/` analysis owner contain this presentation.
  No model, optimization, scientific result or server job changed.

### Inspect susceptibility across near-reference screening boundary policies

- Added the requested temporary diagnostic for the four saved v6/R0=3
  boundary slices, using on-intervention susceptibility before withdrawal.
  Applied common1%,2%,5% relative post-withdrawal cumulative-infection caps
  against the saved penalty reference, retaining all14,46,772 eligible points.
- Wrote masked population-susceptibility slices and every eligible eight-age
  profile under `figures/tmp/`, together with complete40,804-point tables,
  eligible-point tables, counts and source/render records under analysis
  `penalty_v6_c/slice_susceptible_tolerances_20261110/v1` owners.
- Preserved the original curated figures, scientific inputs and source warnings.
  No model simulation, new optimization, four-dimensional scan, smoothing or
  sampling was used; the reference retains its best-found search limitation.

## 2026-11-08

### Add direct-withdrawal and vaccine-only Sequential comparisons

- Added four images beside the preserved four selected v6/R0=2 originals:
  two five-panel heatmap comparisons and two time comparisons. Direct-withdrawal
  heatmaps use accepted zero-budget B results repeated across unused vaccine
  budgets; vaccine-only heatmaps use each coordinate's accepted B result.
- Computed two additional continuous-cohort branches per objective: withdrawal
  at300 without vaccination, or withdrawal400 after the original100-day rollout.
  All three schemes receive10 infections per100,000 once at400 and are observed
  through1000. Original initial/vaccine arrays and incoming histories remain
  exact. Source policies and the original sequential trajectories are unchanged.
- Four new trajectory datasets passed zero-error mass, seed, cohort, timing and
  CSV/age-array checks. All four new figures passed text/range/width checks and
  visual review. Heatmaps retain2845-pixel width; infection/death time figures
  retain3907/3964-pixel width, with more height for comparisons. Original figures
  and source records are preserved. Comparison data and receipts use the
  `v6_r0_2_rebound_comparisons/v1` formal and analysis owners.
- Revised both comparison time legends to two rows and three columns spanning
  the main and right allocation panels. Both control lines are gray; direct
  withdrawal uses round dots, vaccination-only uses flat-ended dashes, and each
  legend dash sample contains two complete equal strokes. Numeric CSV bytes and
  both image dimensions are unchanged. Scoped render checks, preceding images
  and current figure records use analysis
  `v6_r0_2_rebound_comparisons/legend_three_columns_20261108/v1` owners.
- Repacked both heatmap comparisons into one row of five smaller square
  panels, retaining2845-pixel width and reducing height from1680 to600 pixels.
  Replaced the bead-like round-capped control dots with a standard `:` dotted
  line at2 pt and flat caps in both time comparisons. The three-column legend,
  gray vaccination-only dashes, time-image dimensions and all numeric CSVs
  remain unchanged. The scoped review and preserved preceding PNGs use analysis
  `v6_r0_2_rebound_comparisons/single_row_standard_dots_20261108/v1` owners.
- Increased the gaps between both comparison heatmaps' five panels and placed
  colorbar labels closer to their own bars. Square panels are now1.45 inches;
  both canvases remain2845-by-600 pixels. Source arrays, color scales, numeric
  CSV bytes and all six other curated images are unchanged. Preserved preceding
  PNGs and the scoped review use analysis
  `v6_r0_2_rebound_comparisons/heatmap_spacing_20261108/v1` owners.
- Reduced the two comparison heatmaps' top and bottom whitespace to10–12
  pixels, lowering canvas height from600 to468 pixels at unchanged2845-pixel
  width. Panel sizes, horizontal gaps, fonts and numerical data remain unchanged.
  Preserved preceding PNGs and scoped layout checks use analysis
  `v6_r0_2_rebound_comparisons/compact_vertical_margins_20261108/v1` owners.
- Stacked direct withdrawal above vaccination only in a left control column
  and enlarged the three main heatmaps into a centered row to its right.
  Controls are1.35-inch squares and main panels are2.30-inch squares, with
  larger main-panel text and wrapped control colorbar labels. Both canvases
  are2845-by-888 pixels at unchanged width, with compact outer margins.
  Numeric data, scales and all other figures are preserved. Layout checks,
  preceding PNGs and byte-identical grid copies use analysis
  `v6_r0_2_rebound_comparisons/stacked_controls_20261108/v1` owners.
- Added the shared vaccine-budget y-label to the first large heatmap and
  increased horizontal separation between all groups. Main panels are now
  2.10-inch squares; the two controls,2845-by-888 canvases, font sizes and
  numerical data remain unchanged. Scoped layout checks and preserved
  preceding figures use analysis
  `v6_r0_2_rebound_comparisons/stacked_ylabel_spacing_20261108/v1` owners.

### Label the screening suppression regions

- Added I, II and III to all nine heatmap panels in the six curated v6_c
  figures. Their positions are checked against the onset and post-lift
  reproduction numbers: I has onset greater than one and post-lift at most
  one; II has both greater than one; III has onset less than one and post-lift
  greater than one.
- Enlarged threshold equations from 4.5 to 5.1 pt on these heatmaps and from
  5.0 to 5.5 pt on their two resource/preference slices. Scientific inputs,
  thresholds, colormaps, dimensions, other case folders, age-bar-only figures
  and time-evolution figures retain their existing values and behavior.
- All eight updated images passed text-bound checks and visual review; all
  region anchors satisfy their stated inequalities. Input and companion hashes,
  canvas dimensions and the other 28 case images checked remain unchanged.
  Original images and the scoped render review are recorded under
  `analysis_pipeline/logs/screening_v6_region_labels_20261108/v1/`.
- Revised the region labels to plain black or white with no outline and moved
  III, II and I to the upper-left, upper-right and lower-right corners. The
  six heatmaps retain identical numerical arrays and canvas dimensions; the
  follow-up render review is under the same owner directory's `v2/` sibling.
- Extended the same plain black/white labels and 5.1 pt threshold text to
  all24 v5_c, v7_c, v6_d and v6_y heatmaps (36 panels). The fixed upper-right
  anchor correctly rejected v7_c because that point belongs to I; II now moves
  left along the top into its actual region, preserving its original definition.
- All108 region anchors,72 threshold labels, image bounds, numerical array
  identities and canvas dimensions passed the scoped review. All24 figures
  were visually reviewed together; the original v6_c images and scientific
  inputs remain unchanged. Preserved originals, the initial label rejection
  and the completed reviews are under
  `analysis_pipeline/logs/vaccination_transition_panels/region_labels_20261108/v1/`.

### Align curated penalty-figure labels and reference naming

- Changed `screening_penalty_v6_c_allocations.png` to the y-axis label
  `Reduction relative to reference (%)`. The final-state and allocation-example
  figures now share its objective titles: screening allocation inequality,
  overall screening intensity and on-intervention cumulative infections.
- Replaced visible `No penalty` labels in the three requested figures with
  `Optimal allocation (reference)`, including the example's baseline heading
  and the final-state/reduction legends. Data selection, reduction formula,
  curves, bar values, colors, caps and canvas dimensions remain unchanged.
- Re-rendered only those three figures at720 DPI from the validated sweep.
  Exact text/legend checks and all displayed text bounds passed; all three
  images were visually inspected. Original files and the scoped render/source
  review are preserved under
  `analysis_pipeline/logs/penalty_v6_c/label_update_20261108/v1/`.

## 2026-11-07

### Clarify age-contact withdrawal colors and final-size references

- Changed withdrawal curves and their legend handles to red in the lifting
  example and prediction/dynamics `R0=2` slices, retaining active-NPI blue.
  Added blue/red final-size guides and22.4%/52.5% labels to the lifting example
  from its validated continuation predictions. These remain distinct from
  the day210 cumulative value22.1651% and finite post-lift endpoint52.4235%.
- Added a gray uncontrolled reference and source-specific percentage to both
  slices:65.3678% for the prediction and65.3309% for independent dynamics.
- The initial dynamics rendering gate rejected the current repository manifest
  because three historical experiment files changed after that run. The
  original CSV, metadata and self-hashed scientific manifest remain consistent
  with their zero-error validation. The result-only consumer now verifies those
  frozen identities and rechecks the complete aggregate read-only, preserving
  all original scientific evidence and making no claim of a new execution.
- Four provenance/integrity software checks passed. The actual10201-row dynamics
  aggregate passed its read-only validation. All three300-DPI figures retain
  their original canvases; requested colors and displayed text bounds passed
  checks, and all three images were visually reviewed. A layout-checker false
  positive from an undrawn out-of-range500-day tick was corrected to respect
  actual axis limits. The original images/source copies and rendering review
  are retained in `analysis_pipeline/logs/age_contact_scale_style_20261107/v1/`.
- At the user's subsequent request, removed numerical callouts from all three
  figures. Both slices identify the unchanged uncontrolled reference in the
  legend only. The example's two final-size labels are now single-line4.6-point
  text, with the same saved prediction levels and red/blue colors. Re-rendered
  only those three PNGs at their existing sizes and inspected all text bounds
  and legend contents. This revision is recorded separately in the v2 analysis
  owner; the previous images and receipts remain preserved.

### Refine isolated transitions and initial-policy dependent paths

- Added the local `screening_policy_dependency_refinement` search and verifier
  for18 v5_c points around the remaining two isolated outcome artifacts and814
  v6_d initial-policy points in the upper-left rectangle plus a grid ring.
- A numerical diagnostic reproduced the v6_d first-stage stopping issue:
  positive death-risk normalization yields lower target values at the same
  screening budget. New initial policies require fresh withdrawal, vaccine and
  transition calculations; original files and preceding companions are retained.
- The first pilot's independent search rejected an insufficient transition
  optimum. A constrained Rt=1 search was added; its pilot exposed discarded
  feasible candidates at saturated controls when radial bracketing failed.
  These endpoints are now retained and a focused regression test covers the
  case. The two rejected owners and source snapshots remain preserved; neither
  pilot was promoted. The current immutable owner is v3.
- Eight distinct software checks passed, including dependent vaccine-allocation
  replacement and evidence-integrity checks. The corrected12-point pilot passed
  independent replay/search in30.17 seconds, with maximum state error3.55e-11,
  transition scaled gap2.86e-16 and vaccine coverage gap6.63e-14. The832-cell
  full computation reuses those12 pilot cells. Full independent audit is
  required before publication. Curated rendering supports scoped case selection
  and updated dependent eight-age vaccine allocations; only two v5_c and six
  v6_d figures are eligible for replacement.
- Completed all832 selected cells locally with16 processes in2,369.00 seconds
  (39.48 minutes), reusing12 pilot cells. The full independent replay/search
  audit passed all832 with zero errors in1,496.65 seconds (24.94 minutes),
  reusing the12 pilot reviews. Maximum terminal-state discrepancy is5.88e-11;
  maximum scaled initial/transition gaps are9.17e-11/1.35e-13 and the maximum
  independent vaccine-coverage gap is4.22e-13. Audit candidates were not adopted.
- Published18 accepted v5_c transition points and648 genuinely lower-death
  v6_d initial policies with fully recomputed descendants. The two v5_c centers
  change from83.1275% to71.4536% and87.8480% to80.1575% cumulative infections.
  The648 v6_d first-stage improvements range from1.73e-7 to0.00524 deaths per
  100,000; their visible allocation improvement therefore reflects precision
  on a relatively flat death objective, rather than a large burden reduction.
- Current accepted search/review work uses34,910.19/17,066.17 measured worker
  CPU-seconds, counting cached pilots once. Rejected-pilot searches cost a
  further476.86 worker CPU-seconds; complete rejected-audit, parent, diagnostic
  and plotting CPU costs remain unknown. No server job was submitted.
- Replaced the two v5_c transition and six v6_d curated image paths at their
  original720-DPI canvas sizes. Visual review confirms the requested outcome
  outliers and initial-allocation patchiness are removed. The independent
  latest-layer loader preserves all19,736 unaccepted coordinates across the
  two grids and all v5_c initial/vaccine fields. Other original results and
  prior companions are preserved. Transitional resource/preference variation
  remains unsmoothed; a global optimum or minimum-resource tie solution is
  not certified.
- Final delivery checks confirm all28 non-target curated PNGs retain their
  hashes. Eight paths were redrawn; five image hashes change and three render
  identically at the original color resolution despite refreshed dependent
  data. All648 updated eight-age vaccine allocations match their new raw cells;
  independent weighted vaccine/screening totals and first-state Rt comparisons
  have zero reconstruction discrepancy. The maximum vaccine contact-preference
  change is0.002502 percentage points. All eight images were visually reviewed.

### Extend transition-threshold refinement to four more objectives/profiles

- Added the local entry point
  `exploration_pipeline.prototypes.screening_transition_objective_refinement`
  and the independent verifier/promoter
  `analysis_pipeline.scripts.screening_transition_objective_refinement`.
- Added a separate local v5_c/v7_c/v6_d/v6_y threshold-band repair, retaining
  initial NPI/vaccine policies, all original aggregates and the old v6_c
  companion. The scope covers6,543 band cells plus1,967 eight-neighbor boundary
  cells;7,467 are supercritical searches and1,043 are subcritical controls.
- Supplemented weak-intensity rays with threshold roots and both sides of each
  root, followed by four bounded local starts using the correct infection,
  death or YLL target. Original incumbents remain eligible; ties retain their
  policy. Checkpoints are fingerprinted and immutable, with a bounded local
  worker queue and explicit failure preservation. Pilot points additionally
  check32 independently seeded directions. Finite search does not establish
  global optimality, consensus or a minimum-resource tie-break.
- Six scope/ownership/evidence-safety tests passed. The32-point pilot completed
  in27.86 seconds with8 processes, using160.48 worker CPU-seconds. Each case
  supplied seven strictly improving candidates and one unchanged boundary
  control. A separate verifier replayed all32 initial/transition/withdrawal
  states and incumbents through the core API, independently constructed risk
  weights, and reproduced the saved states exactly.
- Added independent full-scope replay/promotion and a buffer-only companion
  loader. The four-case plotter now requires the matching validated companion;
  `--transition-only` updates two images per case and preserves the other
  sixteen same-set images and the original v6_c figures. Preceding transition
  images and plotting code are retained in the analysis log's
  `objective_threshold_refinement_v1/before/` owner.
- Completed all8,510 scoped cells locally with12 processes in3,331.32 seconds
  (55.52 minutes), reusing the32 pilot cells. Newly computed full-run work used
  38,724.61 worker CPU-seconds; together with the pilot, measured search-worker
  CPU time is38,885.09 seconds, without double-counting cached cells. Validation,
  parent-process and plotting CPU costs are not included in that worker total.
- Independent direct replay of every selected policy and incumbent passed in
  277.59 seconds, with maximum eight-age terminal-state error0. The accepted
  patches contain1,299 v5_c,1,973 v7_c,2,017 v6_d and2,007 v6_y cells. Single-point
  maximum reductions are21.4696 and10.9311 infection percentage points,
  137.468 deaths per100,000 and1,395.189 YLL per100,000, respectively. Canonical
  patch consumers passed `--check-only`; full-grid checks retain every initial/
  vaccine field and all33,508 unaccepted coordinates exactly.
- Redrew exactly eight720-DPI transition images and checked full text/contour
  bounds. Visual review shows the prominent outcome valley largely removed;
  resource/allocation boundaries retain unsmoothed variation. Two observed
  v5_c isolated outcome pixels at(R0=5.7, initial21%) and(R0=9.5, initial32%)
  have initial reopened Rt1.8222 and1.7361 and lie outside this repair's band
  plus ring; their original values are retained, without asserting their cause.
  All source search warnings and443 non-successful local-search terminations
  remain in the evidence; no terminal-evaluation failure occurred.

### Add focused vaccination and transitional-NPI panels for four more cases

- Added v5_c, v7_c, v6_d and v6_y curated folders, each with six PNGs containing
  nine heatmaps, following the v6_c layout without time evolution or slices.
  Every set uses its own objective-optimal policies and version-specific
  screening profile from the validated base results; the v6_c-only transition
  refinement is not applied to these cases.
- Shared the existing plotting helpers with explicit version/objective inputs.
  Infection burdens retain a0–100% scale, deaths use0–1200 per100,000 and YLL
  uses0–14,000 per100,000; all four outcome panels within a set share the same
  limits. Resource/contact-preference scales remain0–100% and±15pp. Moved the
  new figures' contour labels inside the plotting area without changing the
  contours or scientific values; preserved the initial render in analysis logs.
- Verified all four101-by-101 grids, source/gate hashes and zero-error validation
  records, retaining existing search warnings and finite-search limitations.
  Checked all24 PNGs and text bounds, and preserved the16 checked prior figures
  plus21 scientific/configuration source records byte-for-byte. No optimization,
  smoothing or epidemic integration was performed. Timestamped render and
  review receipts are owned by `analysis_pipeline/logs/vaccination_transition_panels/`.

### Compare the NPI contact-weighted first term without subtraction

- Added a temporary two-figure comparison for the saved NPI-on allocation grid
  and matched-total NPI-on/off curves. Each displays original contact preference
  beside `100 * sum(p_i*c_i*u_i)/sum(p_i*c_i)` using the same saved strategies.
  The first term uses all four screening groups and a0–100% scale, without a
  population-mean subtraction or exponential transformation.
- Retained10,201 grid policies and202 curve-policy records in derived CSVs;
  maximum additive-identity error is4.27e-14. Both previews are under
  `figures/tmp/npi_contact_weighted_comparisons/`, with matching analysis data/log
  owners. The17 checked curated images and source results remain unchanged;
  no optimization or epidemic integration was repeated.

### Clarify the selected Sequential objective titles

- Replaced `Eventual burden` with `Eventual cumulative infections` and
  `Eventual deaths` in the corresponding v6/R0=2 heatmaps. Retained capitalization,
  layout, color scales and saved numerical values; only the first subplot title
  changes in each image. Preserved preceding images/code/receipt under the
  analysis log's `objective_titles_20261107/before/` owner.
- Shortened only the death time-figure ylabel to `Deaths`, retaining the
  per100,000-population unit, cumulative data,0–100 limits, fonts and layout.
  The preceding figure/code/receipt is preserved under the time-figure analysis
  log's `death_ylabel_20261107/before/` owner.

### Enlarge screening time-figure text and trim the NPI-on margin

- Enlarged labels, ticks and legends in the three curated v6/R0=3 time figures,
  keeping their1344-by-1152 canvases, time windows, colors and saved values.
  Main labels/ticks are6/5 points, legends4.5 points, and allocation labels/ticks
  4.8/4 points. Adjusted label placement and panel separation; full text bounds
  fit without clipping or cross-panel overlap. Preceding styles and receipts are
  preserved under the two analysis log owners' `before_larger_fonts/` archives.
- Narrowed only `screening_v6_cumulative_npi_on_contact_targeting.png` from1512
  to1406 pixels, keeping its1200-pixel height and reducing right whitespace
  from114 to8 pixels. Pixel comparison confirmed every retained pixel unchanged.
- Verified all six derived curve/allocation CSVs, eight other same-folder
  figures, four Sequential figures and formal source records unchanged. No
  epidemic simulation or optimization was repeated.

## 2026-11-06

### Curate v6/R0=2 Sequential panels and simulate selected time examples

- Redrew cumulative-infection and death p2 source subplots1/4/5 in a new
  `figures/plots/sequential_vaccination_transition_v6_r0_2/` directory, retaining
  original scales, Vmin references and unsmoothed values. Authenticated accepted
  chunks12/13 and202 final-row files; all20,402 selected coordinates and recorded
  audits passed. All35 original p2 PNGs remain unchanged.
- Chose initial screening15% and vaccine budget10% for both objectives: each
  coordinate is below Vmin and has nonzero transitional NPI. An initial
  200/550/700-day trial used fixed dates; the user correctly noted that those
  dates did not wait for phase-final states. Preserved its data and plots,
  then implemented a separate convergence-driven run using the exact same
  initial/B/C policies. No policy was reoptimized, no seed was added and no
  cohort history was reset.
- That convergence-driven run required two50-day terminal windows, infectious mass
  at most1e-8, cumulative increments and future-infection bounds at most1e-7,
  and discrete Rt at most1. The finite110,000-day ceiling per phase is not a
  selected stopping date. Initial NPI converged750; vaccination ran750–810;
  settling under initial NPI ended910. Infection-targeted C converged2610 and
  withdrawal converged62910; death-targeted C converged1660 and withdrawal1760.
- Saved and validated full trajectories before separately plotting:125,825
  infection-targeted and3,525 death-targeted phase-tagged samples. The corrected
  simulation/serialization took129.506018 seconds and124.8125 local CPU-seconds.
  Final outcomes are26.93410597% cumulative infections and88.81407076 natural-
  removal deaths per100,000 for the respective targets. All data remain in the
  CSVs/NPZs. The infection plot explicitly uses linear time to1000 days and log
  time thereafter to retain the complete near-critical tail; the death plot
  remains linear. Two time figures retain vaccine/NPI allocation bars and the
  blue/green/orange/red phase colors. Earlier fixed-window computation cost
  remains recorded separately in its original completion metadata.
- On the user's later instruction, replaced the two time images in place with
  vaccination on300–360. The initial300-day stage is explicitly prescribed,
  not declared terminal; later settling/C/withdrawal gates retain both terminal
  windows and all previous tolerances. Infection-targeted settling ended560,
  C ended2060 and withdrawal converged30460; the death-targeted dates were710,
  1410 and1510. Both data stages completed before plotting. The run took
  65.023662 seconds and62.84375 local CPU-seconds; final corresponding outcomes
  are26.94461050% infections and88.76828489 deaths per100,000. Preserved prior
  accepted data, figures, code and receipts under the formal log's
  `before_day300/` archive; retained the existing four curated filenames.
- Corrected only the selected death-burden color normalization from the p2
  all-parameter upper limit1155.94822243 to350, covering actual values
  2.92565749–344.67061226 per100,000 without clipping. Kept the magma palette,
  exact CSV bytes, other two panels and the cumulative-infection heatmap
  unchanged. The old death figure/scale/receipt are retained under
  `before_death_colour_scale/`.
- Shortened vaccination from60 to30 days at the user's request, retaining the
  day300 start, exact saved B/C policies, total doses and later convergence
  criteria. Actual dosing is300–330; settling under initial NPI ends530/730,
  transitional NPI ends1980/1430, and withdrawal converges24430/1530 for the
  infection/death targets. The infection horizon decreases from30460 to24430;
  the death horizon increases from1510 to1530, so faster dosing does not shorten
  every epidemic tail. The run took51.668928 seconds and49.328125 local CPU-seconds,
  with48,865/3,065 saved samples and final corresponding outcomes26.94743353%
  infections and88.75186806 deaths per100,000. Saved data passed before plotting.
  Replaced the same two time-image filenames; original60-day data, figures,
  code and receipts remain in `before_rollout30/`. Only the actual vaccination
  interval is green; subsequent settling under initial NPI is blue. Both
  heatmaps and all35 p2 preview images remain unchanged.
- Restored60-day vaccination and added the user's selected one-time introduction
  of10 infections per100,000 at day360, proportional to remaining susceptible
  population by age. Transfers conserve population and preserve vaccine
  protection and prior cohorts; focused checks on both source policies passed.
  The infection case settled at610 and withdrew transitional NPI at2110, but
  reopened discrete Rt was1.00012565235. Its110,000-day post-withdrawal budget
  ended at112110 with Rt still1.00007112478 and no terminal future-infection
  bound, so execution closed incomplete before starting the death case.
  Preserved the failed checkpoint and review, with unavailable total timing
  left unknown. No seeded figure was accepted. Restored the previous accepted
  unseeded60-day time PNGs for display; retained the30-day predecessor under
  `before_seeded60/`. Requested a separate user choice before any additional
  introduction at withdrawal.
- The user retained only the day360 introduction and the resulting long tail.
  Added an explicit single-owner continuation from the intact112110-day
  checkpoint, with50,000-day saved segments and a finite500,000-day total
  post-withdrawal ceiling. No infection is added at withdrawal, no samples are
  dropped from the retained prefix, and0.01-day steps and original terminal
  thresholds remain unchanged. A100-day restart check against50+50 days gave
  zero maximum cumulative difference; checkpoint inputs and protection were
  unchanged. The original finite-limit failure remains preserved.
- Infection-target continuation converged at450560 with901,125 saved samples.
  The death-target withdrawal then reached its original110,000-day ceiling at
  111510, retaining its checkpoint. An attempted failure-record write collided
  with the preserved original `failed.json`; the checkpoint and completed
  infection data were intact. Fixed record naming and added a separate
  death-tail continuation with the same finite500,000-day withdrawal ceiling.
  It verifies and reuses the infection arrays/CSV rather than repeating that
  tail. Independent terminal-window checks use saved actual future increments
  plus a replayed endpoint bound, retaining the original thresholds. A separate
  death-checkpoint100 versus50+50-day restart check gave zero maximum cumulative
  difference. Preserved the partially completed source/data identity under
  `infection_complete_death_limit/`; its unavailable total timing remains unknown.
- The finishing source run completed both tails at450560/156560, with zero-error
  validation. It reused the completed infection files byte-for-byte and took
  108.759927 wall-seconds and104.84375 CPU-seconds; prior failed/partial costs
  remain unknown. Full source endpoints are26.93393387% infections and88.86178917
  deaths per100,000 for the corresponding objectives.
- The user then removed the requirement to wait for a post-withdrawal final
  state. Replaced the same two time PNGs with fixed500-day post-withdrawal
  observations, ending2610/2010 with5,225/4,025 samples. All1,001 post-withdrawal
  half-day samples are retained in each view; endpoints are explicitly recorded
  as observations, not final states. Displayed endpoint outcomes are26.92109905%
  infections and88.73433883 deaths per100,000. The result-only plotter reads the
  saved source, checks the displayed CSV prefixes against age arrays and uses
  analysis `v6_r0_2_time_examples_observation500` data/log owners. It does not
  simulate, smooth or require post-withdrawal terminal gates. Pre-withdrawal
  checks, exact allocations, day360-only seed, both heatmaps and all original
  p2 previews remain intact; full long-tail data and failure evidence are kept.
- Corrected the user's intended timing: vaccination300–360 is now followed
  immediately by transitional NPI at360, with the same one-time introduction
  of10 infections per100,000. Removed the extra settling phase under initial
  NPI. The new `time_examples_immediate_c.py` uses four phases, retained source
  policies and infection cohorts, C terminal checks, and a fixed500-day
  withdrawal observation. Infection/death cases withdraw1210/860 and end1710/1360
  with3,424/2,724 samples. Added fractions are normalized by population-weighted
  remaining susceptibility; total population, protection and older cohorts
  are conserved. The data stage completed with zero errors in6.880626 wall-
  seconds and6.640625 CPU-seconds. Replaced the same two PNGs using matching
  formal/analysis `v6_r0_2_time_examples_immediate_c` owners. Displayed endpoints
  are26.99763490% infections and88.83811244 deaths per100,000. The former delayed-
  transition plotter and PNGs are retained under the old observation analysis
  log's `before_immediate_c/`; earlier data, full tails and heatmaps are unchanged.
- Applied the user's final fixed schedule:100-day vaccination300–400, immediate
  transitional NPI and the one-time10-per100,000 introduction at400, withdrawal
  at800 and observation end1000 for both objectives. C and post-withdrawal no
  longer require terminal gates for this illustration. Both runs passed timing,
  mass, uniform-dose and cohort-continuity checks with2,004 saved samples each.
  The data stage took4.498002 wall-seconds and4.21875 CPU-seconds. Replaced the
  same two PNGs, with observed endpoints27.27210224% cumulative infections and
  88.84443450 deaths per100,000 for the corresponding targets. Preserved the
  preceding60-day immediate-transition data/code/figures under the formal
  log's `before_fixed100/`; policies, both heatmaps and earlier evidence remain
  intact. The completion-time seed moved with vaccination completion to400;
  no extra seed was introduced at800.
- Tightened only the two Sequential time-figure layouts: main x/y label padding
  is0.8 points and allocation labels0.6 points; transitional-NPI age tick labels
  now rotate40 degrees and align right, matching the vaccine panel. Replaced
  both PNGs from existing data without a new simulation; the prior layout,
  plotter, CSVs and receipts remain under the analysis log's
  `before_label_spacing/` archive.
- Removed the `Sequential` prefix from both selected heatmaps' subplot titles,
  using `Eventual burden`, `Vaccine allocation` and `NPI allocation`. Re-rendered
  from the existing CSVs; values, color scales, Vmin lines and both time figures
  remain unchanged. The `title_cleanup/` presentation receipt binds the new
  images, with preceding images/code preserved and the numerical-selection
  receipt kept byte-for-byte for downstream source bindings.
- Enlarged both selected time figures by2.5 in each dimension, from1344-by-1152
  to3360-by-2880 pixels at720dpi. Fonts, curve/spine/tick widths and point-based
  spacing scale by the same factor, retaining relative panel positions and age
  label angles. Regenerated from existing data and preserved the preceding
  layout/code/receipts under `before_scale2p5/`; no scientific run was repeated.
- Tightened the outer margins of all four selected-folder images with content
  cropping and0.01-inch padding, preserving complete labels and legends. Saved
  heatmaps are2845-by-774 at240dpi and time figures3079-by-2750 at720dpi; the
  latter retain the2.5-scaled fonts/lines and nominal3360-by-2880 canvas.
  Pre-crop layouts and receipts remain preserved, and all numerical CSVs are
  byte-identical. Shared plotting helpers and other figure folders are unchanged.
- Widened the time-figure canvas to8.4-by-4 inches and moved allocations into a
  wider right column: vaccination above transitional NPI, beside the enlarged
  left time curve. Increased main labels to12 points, allocation labels to10
  and allocation ticks to8. Death ylim is0–100 with ticks0/25/50/75/100.
  Tight exports are5679-by-2841 pixels for infections and5746-by-2841 for deaths.
  All six curve/allocation CSVs and both heatmaps remain byte-identical; preceding
  layouts and receipts are preserved in `before_width1p2/` and
  `before_bar_width_and_fonts/`.
- Reduced both time canvases by1.5 to5.6-by2.667 inches while keeping main labels
  at11 points, allocation labels at9, and allocation ticks at7.5. Rotated age
  ticks55 degrees and increased separation between the right panels; measured
  full label bounds do not overlap. Exports are3907-by-1956 and3964-by-1956 for
  infections/deaths. The larger predecessor is in `before_reduction1p5/`;
  death ylim0–100, all numerical data, heatmaps and phase colors are unchanged.

### Add allocation panels and limit direct withdrawal to day500

- Added separate lower age-allocation bar panels to the three cumulative time curves: initial
  screening for direct withdrawal, eight-age vaccine coverage for vaccination,
  and four-band screening for transitional NPI. Bars use the original saved
  fractions times100, with no normalization or efficacy scaling. Shared plotting
  code serves both plotters; allocation CSVs and receipts preserve exact values.
- Restricted the direct-withdrawal image and figure-source curve CSV to day500,
  after verifying the complete accepted trajectory through700. Vaccination and
  transitional-NPI displays remain400 and700 days. No simulation or optimization
  was repeated. Preserved the preceding plots/data/receipts/plotters in each
  analysis log owner's `before_allocation_insets/` directory.
- Replaced the first embedded-bar layout with aligned upper time curves and
  lower allocation panels. Matched the existing single-figure canvas:
  1344 by1152 pixels at720dpi, with1.1-point curves and scaled text. The earlier
  embedded-bar version remains under `before_separate_allocation_panels/`.
- Standardized initial NPI to blue, the post-withdrawal phase to red,
  vaccination to green and transitional NPI to orange in all three time figures;
  allocation bars match their intervention color. Kept the legend text
  `NPI withdrawn`, without adding `Eventual final state`. Saved preceding
  palettes and records under `before_phase_colors/` and `before_phase_colors_r2/`.
- Verified exact source fractions, bar heights and allocation CSVs; both
  intervention curve CSV hashes are unchanged, and the1,002-row direct curve
  is the exact saved-data crop through500. All nine original strategy PNG
  hashes remain unchanged. Reviewed all three final1344-by-1152 images and
  checked plotting-source syntax; the analysis review records zero errors.

### Compute and plot the direct-withdrawal reference

- Followed the user's data-first request: computed the shared `v6`, R0=3,
  initial25% screening trajectory through day200, then directly withdrew NPI
  with no vaccination or transitional stage and evolved through day700.
  Retained all infection-age history without new seeds or state resets.
- The real run passed source identity, common-initial-trajectory, switch-state
  continuity, physical mass and monotonicity checks with zero errors. Saved
  1,402 phase-tagged samples in full CSV/eight-age NPZ data before plotting.
  Day700 cumulative infections are71.12258316%. Simulation/serialization took
  1.579696 seconds and1.484375 local CPU-seconds; this is a finite-window result.
- The separate plotter required completed accepted data and checked CSV/age-array
  agreement before adding one1620-by-1080 PNG. It uses the existing thick-line,
  sparse-tick, phase-legend style, with ylim0–80 and no title/endpoint text.
  All11 existing PNGs were verified unchanged; the directory now has nine
  original strategy figures and three current time curves. Data, logs, derived
  curves and render records have separate direct-withdrawal owners.

### Restore original strategy figures and correct the cleanup scope

- Corrected the assistant's overly broad interpretation of removing other
  time-evolution versions. Restored all nine non-time-evolution strategy PNGs
  from backup to their original curated paths, verifying exact original hashes.
- The directory now contains those nine original figures and the two current
  cumulative time curves. Only six superseded time-evolution versions remain
  archived. The current thicker-line/legend curve images, figure CSVs and all
  scientific outputs are unchanged; nothing was permanently deleted.
- Preserved the preceding relocation manifest/receipt and added a source-bound
  restoration manifest. Corrected all current-state directory descriptions;
  cleanup must remain limited to superseded time-evolution figures.

### Thicken curves, restore legends and retain only the two current PNGs

- Increased cumulative-curve width from1.7 to2.6 points and restored a
  lower-right three-stage legend on both plots. Titles and endpoint annotations
  remain absent; y limits/ticks and the400/700-day windows are unchanged.
- Misinterpreting the cleanup scope, moved15 older PNGs out of the directory into
  the cumulative-window analysis log owner's `retired_figures/` backup. Verified
  every archived file against the preceding receipt's hash and recorded an
  original-to-archived path manifest. The directory temporarily contained only
  the two current PNGs; the scope correction above restores all nine strategy
  figures. Scientific results and derived figure CSVs are unchanged.
- Preserved the preceding no-legend style under `before_thicker_legend/`.
  The new render receipt binds the archive manifest and records actual line
  widths and legend entries. Both figures were visually reviewed.

### Simplify cumulative-curve axes and remove figure text

- Rounded vaccine/NPI y limits to0–40 and0–60, using sparse10/20-point ticks.
  Removed titles, subtitles, legends and in-plot date/value annotations, while
  retaining axis labels, curves and phase-switch guides. Time windows and
  underlying scientific data remain unchanged.
- Preserved the preceding images, figure CSVs, receipt and plotter under the
  cumulative-window analysis log owner's `before_minimal_style/` directory.
  The current renderer records actual y limits/ticks and title/legend/text
  counts in its receipt. No epidemic or optimizer run is needed for this style.

### Show only cumulative curves to days400/700 and withdraw NPI on550

- Confirmed that the existing vaccination rollout assumes immediate90%
  efficacy, without delayed effect; the user's question did not select a new
  delay parameter. Reused that vaccine trajectory and restricted its plot to
  day400, retaining day200–260 dosing and withdrawal on260.
- Computed the newly selected NPI schedule on0–200,200–550 and550–700 with
  unchanged source allocations and continuous infection-age history. The
  finite-window run passed source, switch continuity, mass-balance and
  monotonicity checks with zero errors, in1.548135 seconds of simulation/
  serialization and1.4375 local CPU-seconds. Day700 cumulative infections are
  54.25329638%; the endpoint is not labelled an asymptotic final state.
- Added the cumulative-window result-only plotter, checked CSV/age-array
  agreement and rendered two1620-by-1080 single-panel PNGs on linear time axes
  in the requested curated folder. Derived window CSVs and render provenance
  use the `day400_withdraw550_day700_cumulative` analysis owners. Previous15
  PNGs remain unchanged; a first annotation-layout draft is preserved in logs.

### Select day500 withdrawal and simplify both figures to epidemic curves

- The user chose day500 transitional-NPI withdrawal. Reused that accepted
  trajectory and the accepted day200–260 vaccination trajectory, without another
  epidemic simulation or optimization. Existing strategies and results remain
  unchanged.
- Added `plot_screening_transition_time_curves.py`: both figures now show only
  daily incidence and cumulative infections, with switch markers and the
  labelled long-tail time axis. Policy schedules, Rt panels and technical
  footers are removed from this presentation.
- Checked source/code hashes, common initial policies/curves, selected switch
  times and CSV aggregates against eight-age NPZ arrays. Rendered and visually
  reviewed two2700-by-1020 PNGs in the requested curated folder. All13 prior PNGs
  are preserved and hash-bound in the new analysis receipt under
  `day200_60d_withdraw500_time_curves/`.

### Check earlier transitional-NPI withdrawal on day500

- Preserved the day700-withdrawal baseline and ran one separate finite day500
  comparison with the exact same source allocation. At withdrawal, cumulative
  infections were54.25176690% and residual natural infections were0.414238 per
  100,000 population; open reference/discrete Rt were1.00028164/0.99956433.
- The continued epidemic passes both terminal checks by day11,150, with a
  remaining infection bound9.19252e-8. Final cumulative infections are
  54.40816126%, an increase of0.15533645 percentage points over day700 withdrawal.
  This separates a visually flat curve from an exactly exhausted infectious
  tail. No strategy reoptimization, new seed, state reset or figure replacement
  was performed.
- Saved the comparison and CSV/NPZ data under
  `outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/`,
  with a source-bound completion record in the matching root log owner. The
  comparison simulation/serialization took22.407205 seconds and21.203125 local
  CPU-seconds; source checks, switch continuity and mass balance passed.

### Move the two examples to day200 and a60-day vaccination rollout

- Added a continuous-cohort schedule while preserving the first30-day result.
  At the user's clarification, it uses the exact vaccine/NPI policies behind
  the original `v6`, R0=3/initial25% figures: vaccine coverage19.41469743%, not
  the first example's reoptimized19.46039666%. Both paths switch on day200;
  original NPI stays during vaccination through day260, while transitional NPI
  is withdrawn only after its terminal checks.
- Corrected an initially added permanent-isolation assumption: policy switches
  replace the effective infectious-duration profile at existing infection ages.
  Natural histories remain intact, without new seeds or cleared tails. The
  rejected implementation/configuration and finite-horizon failure are preserved
  under `logs/screening_transition_examples/v6_r0_3_initial25_day200_60d_attempt1/`.
- Ten replacement-profile/continuous-history software checks passed. The
  initial200-day trajectory is also compared against the first saved renewal
  calculation. The bounded r2 run reached its100,000-day cap with a remaining
  infection bound1.45574e-7, above the unchanged1e-7 target; its failure and source
  snapshot are retained. The current owner is `v6_r0_3_initial25_day200_60d_r3`,
  with original0.01-day integration,0.5-day sampling and a finite110,000-day
  horizon. Terminal precision is not loosened; exhausted terminal segments now
  retain incomplete arrays/state instead of discarding the numerical tail.
- The successful r3 simulation/serialization took214.751232 seconds and
  207.421875 local CPU-seconds; these exclude the preserved failed attempts and
  subsequent saved-data validation/rendering. Validation has zero errors.
  The shared first200-day trajectory differs from the previous renewal result
  by at most2.9421e-15. Saved206,523 vaccine-path samples and1,603 transitional
  samples, including all eight ages, full switch histories and aggregate CSVs.
- Vaccination is delivered on days200–260. Its nearly critical post-withdrawal
  segment passes the terminal bound at day103,260, with remaining infections
  bounded by9.92277e-8 per age. Transitional screening is withdrawn on day700;
  its final check ends on day800 with bound3.10980e-8. These are deterministic
  numerical horizons, not calendar forecasts. Final cumulative infections are
  33.08745750% and54.25282481%, respectively.
- Rendered and visually checked two2160-by-1620 day200 figures in the requested
  curated directory. A first layout draft is preserved under the r3 analysis-log
  owner; the final layout fixes transformed-axis limits/tick spacing. All11
  prior curated images retain their hashes, and no scientific rerun was used
  for the layout correction. The final image/data receipt is under
  `analysis_pipeline/logs/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/plot_receipt.json`.

### Add two vaccination/transitional-NPI time-evolution examples

- Added the independent `screening_transition_examples` companion at `v6`,
  R0=3 and initial population-weighted screening 25%. Both cases share the same
  simulated first endpoint. Minimum vaccination is recalculated there using
  the existing solver; its 19.46039666% coverage-equivalent allocation is delivered
  uniformly over 30 days with original NPI retained and configured 90% efficacy.
  The no-vaccine pathway reuses the saved transitional screening allocation.
- Explicitly recorded the terminal-separated convention: negligible residual
  infectious tails become natural removals and later epidemics receive seeds
  from remaining susceptibility. The 1e-10 versus 1e-12 seed endpoint differences
  were 9.615e-9 and 1.849e-8 by age. All epidemic phases passed two terminal windows
  and future-infection bounds. Discrete versus analytical endpoint/Rt differences
  and the source search-disagreement warnings remain recorded, without a global
  optimality claim.
- The local run completed in 15.824709 seconds (10.90625 local CPU-seconds), with
  zero validation errors. Final cumulative infections are 33.03877896% with
  vaccination and 54.25027140% without vaccination under transitional NPI.
  Saved two CSV and two eight-age NPZ datasets plus metadata/validation. Eight
  focused software checks passed. Two unsmoothed 2160-by-1620 PNGs were rendered
  in the requested curated folder and visually inspected; the frozen source
  code identity, grid and nine existing images remain unchanged. No server job
  was submitted.

## 2026-11-05

### Synchronize the accepted36-combination Sequential result

- Captured42 required physical successes, three preserved failed original
  computes and six unstarted cancelled old post-stages. The accepted mixed grid
  contains367,236 cells with zero errors/numerical failures; maximum C scaled
  gap is `8.024003340934005e-7` against the unchanged `1e-6` gate.
- Downloaded the75,991,040-byte final-result archive and verified its3,889-file
  inventory:3,787 copied files and102 identical local files reused. The transfer
  closed at13:39 Asia/Shanghai. Detailed search/audit histories remain remote.
- Read all three nonempty application stderr files; each is the preserved old
  C-audit failure for original0/12/24. Their failures remain explicit; accepted
  repairs supply those three combinations. Started a local-only continuation
  from the closed receipt, passed aggregate replay, and proceeded to plot
  checks/rendering without another remote operation. The continuation completed
  at13:54:34 Asia/Shanghai with36 unsmoothed3024-by-1920 figures. All image hashes
  and dimensions passed independent checking; two layouts were visually reviewed.
  Original chunk16 remains selected at the user's request. The plot receipt
  SHA256 is `d990e671ff85e13816d30947001335e8a0a8345bf32d9a86b4802886749e6d7b`.
- Recorded936.477069 seconds for transfer/initial local checks and761.029132
  seconds for local continuation. The latter includes225.787215-second aggregate
  replay,138.484240-second plot-source check and179.103616-second plot command;
  its narrower image-render interval is51.517269 seconds. These overlapping
  quantities are not added. Server costs total12,247.817778 allocated CPU-hours,
  6,981.174876 reported used CPU-hours and385.333333 node-hours, counting each
  physical allocation once and retaining failed original0/12/24 costs separately.
  Pure queue delay remains unknown apart from the recorded submit-to-start waits
  including dependencies. The hash-bound delivery summary stores the full report.

### Defer optional Sequential chunk16 spot repair and retain its original result

- The user chose to defer the optional `v6`/R0=5/deaths spot repair and retain
  the original accepted chunk16 for result synchronization and final figures.
  The existing mixed36 mapping already selects this original source, so no
  optimizer, configuration, source mapping, result or image change is needed.
- Updated the three handoffs and current documentation to record the decision.
  The failed preflight and its terminal descendants retain their actual states;
  source manifests, pinned policy files, old results and figures are preserved.
  Resumption requires a later explicit user request. No remote operation or
  scheduler mutation was performed for this decision.

## 2026-11-04

### Add completed Sequential chunk12 to the preserved p2 preview

- A bounded scheduler check confirmed repair job38551101 for chunk12 (`v6`,
  R0=2, cumulative infections) `COMPLETED/0:0` in2:33:13 while chunk0 remained
  running. Synchronized only its compact `chunk.json` and101 final row files
  (102 files,2,221,709 bytes) to the matching local repair owner; detailed
  search/audit histories remain on the server.
- Remote and local verification covered all10,201 cells, exact source coordinates,
  compact file hashes and the unchanged `1e-6` audit gate. The maximum saved
  scaled gap is `1.7079919895079954e-7`; the compact-source record-set SHA256 is
  `4a134e011790859ecb40c9d5d3dd77064b8b3452274a5efc88507ca97a7e423a`.
- Added the result-only temporary plotter and one unsmoothed3024-by-1920 figure,
  `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/v6_cumulative_infections_r0_2.png`
  (SHA256 `4715e128669d72991505554afc06c984d7346004efd5145b23ea871a81adbbdf`).
  It preserves the prior34 images and receipt, reuses their objective scale and
  labels the directory as a35/36 compact preview. Its independent plot receipt
  SHA256 is `01f3739dc1bad1bdd8f79245f1a1ad108ca7e6aa52773b087a741cab3d3a86f6`;
  chunk0 and full mixed validation remain pending.

### Define the chunk16 primary-death spot repair

- The user identified a remaining patch in the chunk16 (`v6`, R0=5, deaths)
  transitional-NPI panel and authorized stronger computation over the affected
  region. The fixed target is the observed core plus one grid-cell halo:
  initial indices44–66 and vaccine-budget indices13–36, 552 cells total.
- Added the isolated `v2_restart_repair16_spots_r1` contract. It authenticates
  the successful original chunk, preserves B bytes and every outside cell,
  performs stronger wide-start local/global search, one synchronous frozen-grid
  propagation pass and a fresh independent non-adopting global audit. Only a
  primary death-score improvement greater than `1e-10` can replace an original
  policy; smoothing, visual selection, numerical failures and audit gaps above
  `1e-6` remain forbidden.
- Added a held40-task graph with three12-element arrays. Each shard owns46 cells
  and48 allocated CPUs, allowing all552 cells to run as simultaneous workers
  per wave while retaining24 CPUs across the twelve allocations for parent
  process/orchestration overhead. Direct account CPU and MaxSubmit admission
  checks remain mandatory. The additive deployment
  scope contains only the new config, manifest, four runtime/SLURM files and
  pinned supplement, and protects all active predecessor manifests and receipts.
  This isolated owner does not silently change the running chunk0/12 mapping.
- Frozen manifest
  `ffcf729ecaf3899e5476a05df15a05599caf665254b4f24bd14d688f3e0ec8c7`,
  deployed seven exact additions while preserving118 pinned files, and accepted
  all40 physical tasks as jobs38552244–38552250. The first acceptance pass
  stopped before release because the array-parent `scontrol` record represents
  an unexpanded `%a` as `4294967294`; a fresh exact review accepted this Slurm
  sentinel, all resources/dependencies/paths and the manifest, then released
  existing preflight38552244 without resubmission or cancellation. The released
  preflight subsequently failed in45 seconds because the launcher passed absolute
  config/manifest paths to a runner requiring relative string literals. All39
  descendants were cancelled without starting, no scientific result was produced,
  and the failed chain is preserved rather than automatically resubmitted.

### Synchronize and plot the current 34 successful Sequential combinations

- At the user's request, added a second isolated partial path while the two
  remaining repairs continue. The fixed mapping contains 33 successful original
  chunks and accepted repaired chunk 24; original failed chunks 0/12/24 retain
  their recorded failures, and the new repairs 0/12 are neither queried nor
  represented as complete by this snapshot.
- `partial_mixed_sync.py` copied 3,652 allowlisted files into
  `v2_restart_partial_p2` owners, binding both scientific manifests, both complete
  released receipts and captured scheduler evidence. Archive and local hashes,
  compact B/C receipts, byte-identical frozen B, all 3,434 rows and 346,834 cells
  passed. Selected stderr was empty, numerical failures were zero, and the
  maximum recorded scaled gap was `4.225899475074346e-7` against `1e-6`.
- Rendered 34 unsmoothed 3024-by-1920 six-panel PNGs under
  `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/` with a
  hash-bound receipt under the matching analysis log owner. The two missing
  figures are v5/v6, R0=2, cumulative infections (chunks 0/12). Detailed search
  histories and final 36-combination mixed validation remain pending; automatic
  monitoring remains paused.

### Authorize the remaining Sequential C0/C12 repair

- The user requested repair of the two remaining failed combinations, v5/R0=2
  and v6/R0=2 for cumulative infections. Both original B stages were accepted;
  the first recorded C-audit gaps were1.0117028810541218e-6 and
  3.123806265786788e-5 against the unchanged1e-6 gate. These are first reported
  failures, not a census of all failing coordinates. Original3 and repaired24
  completed their combination gates; all old computations were terminal.
- Defined the isolated `v2_restart_repair0_12_r1` continuation: preserve accepted
  B, original C histories and completed repair24, and apply two finite
  endpoint-aware C local passes with local_maxiter800 followed by a fresh full-C
  independent audit. Failed-audit candidates, smoothing, relaxed tolerances and
  automatic retries remain excluded.
- The six-task continuation comprises preflight, two parallel computes and three
  serial validation/aggregate stages. The new final mapping combines33 original
  results, repaired24 and new repairs0/12, with42 required physical task successes.
  The three original failed computes and six cancelled old post-stages retain
  their real states and separate costs. Original/repair24 code and manifests,
  including `SequentialRepair24.md`, remain immutable. New source identities and
  actual deployment/submission/completion evidence belong to the new handoff;
  this contract alone establishes none of those execution outcomes.
- Automatic monitoring remains paused at the user's request. New repair
  authorization does not resume scheduled checks; a direct user request uses
  the new completion route once, with verified synchronization and36 unsmoothed
  figures only after all mixed gates pass.
- At2026-11-04T01:57:35.466560Z the full six-task chain was accepted and
  released: preflight38551099 -> parallel C0/38551100 and C12/38551101 ->
  validate-cells38551102 -> aggregate38551103 -> validate-aggregate38551104.
  Manifest SHA256 is `a0d3657a705423b3ce88a015789be36f4ca2310410350ec3694b6464e72b40c0`.
  The complete121502-byte released receipt at
  `logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json`
  has SHA256 `8a45222726da60a062e335921c44056d0935934736ee32b166b5d6cc895df6d6`.
  Submission acceptance is established; scientific completion, final local
  synchronization and36 figures are still pending. Automatic monitoring remains
  paused, and this chain must not be submitted or released again.

## 2026-11-03

### Explicit Sequential chunk24 repair

- The user requested repair of the failed v7/R0=2/cumulative-infections
  combination. Its independent C audit found a remaining scaled improvement
  6.383005252796892e-6, above1e-6; B was already accepted. Prepared an isolated
  `v2_restart_repair24_r1` implementation that preserves B bytes and all old C
  history, adds two endpoint-aware local passes and repeats independent full-C
  audit without adopting audit candidates or weakening numerical gates.
- Added a five-stage repair chain, explicit35-original/one-repair validation,
  mixed synchronization and unsmoothed plotting. Ordinary additive deployment
  protects both running manifests; original jobs, failures and partial figures
  remain unchanged. Implementation and software checks do not establish actual
  submission or scientific acceptance; the repair handoff records those states.
- The first additive inspection rejected a different existing server
  `simple_sync.py` before any deployment write. Isolated transport/plot support
  files remove that shared-client dependency; the rejected owner and original
  manifest candidate remain preserved, with no overwrite or automatic retry.
- At13:22:58UTC the new chain38540141 →38540142 →38540143 →38540144
  →38540145 was fully accepted and its held preflight released once. The
  compute stage requests32CPU/120GiB/120h; only96 original CPUs were observed
  running against the direct1920CPU limit at admission. Validation also waits
  for original0/3/12. The new manifest is58d3343934fb5f6dbda279bbae6979e0290f5c96f0588647935f752ea19a4c59;
  the full115089-byte receipt isb99e8dbfd7919349a4d8a6daef2b8188681a708b702daadb366fa4a15defa051.
  Additive post-verification matched all13 additions and93 protected files.
  The local receipt replay initially used Windows paths for POSIX comparison;
  a local-only correction reused the already captured bytes and passed, with
  no repeat connection/submission. Actual repair science/runtime is pending.

### Reauthorize joint restart and targeted allocation refinement

- The user requested that the missing latest joint combinations be restarted
  and visible allocation patches receive stronger optimization on spare server
  resources while sequential continues. Created independent `v4_targeted`
  ownership; the old v3 attempt remains abandoned and all successes, partials,
  receipts, costs and figures remain unchanged. The completed source mapping is
  31 original chunks plus c1 replacements 9/15; missing 0/3/6 use accepted v2.
- Added a metadata-only plan builder and froze 20,506 targeted numerical cells
  using saved policy jump >=0.2, an orthogonal one-cell halo, and explicit bands
  for the user-identified chunks12/16. Missing chunks contain 12,964 numerical
  cells by saved threshold. The corrected plan v2 preserves all coordinates and
  replaces the initial donor-radius description with distances 1/2/4/8; the
  earlier frozen plan is retained. These are workload counts, not error labels,
  cost estimates or new scientific measurements.
- The new optimizer's finite first pass combines wider donors, distinct
  vaccine/NPI crossover starts, complete local starts and two independent DE
  searches. Two subsequent passes use immediate-neighbor local starts. Adoption
  strictly improves the primary objective; ties preserve incumbents and
  unselected cells stay unchanged. Full neighbor/local audits, independent
  strict replay, zero failures and gap <=1e-6 remain required. No smoothing,
  visual selection, automatic mask expansion or alteration of the running
  sequential chain is introduced.
- The 15 focused metadata tests passed without science or remote access. A
  separately bounded comparison verified that plan v2 changes only donor
  metadata and preserves all 36 chunk coordinate records. Deployment, accepted
  job IDs and scientific outcomes are recorded by the new attempt's handoff;
  metadata preparation alone is not a completed or submitted experiment.

- Added a narrow manifest-bound additive deployment entry to the existing sync
  script so new v4 files can coexist with running sequential jobs without
  overwriting any pinned file. The ordinary whole-tree queue guard is unchanged.
  The new submission path groups 36 combinations into 13 allocations plus four
  serial stages, checks all 17 accepted tasks before release, and stops on
  partial/unknown outcomes without retry or cancellation.
- Deployed only the new manifest-bound additions while verifying the active
  sequential pins unchanged. Submitted the complete 17-task chain
  `38517402 -> 38517403[0-12]%13 -> 38517404 -> 38517405 -> 38517406`.
  The first acceptance checker stopped on the literal parenthesized `%R`
  hold reason, leaving preflight held. Preserved that original receipt and used
  an independently reviewed administrative adapter to normalize only the exact
  hold-reason field, recheck all 17 tasks and fresh direct user limits, and release
  only 38517402 once at 2026-11-02 20:15:31 UTC (November 3 04:15:31 local).
  No job was resubmitted/cancelled and deployed scientific bytes were unchanged.
- The released receipt SHA256 is
  `e967f046a5b7a3dd4b0bc5e5ae64626c3c47275f5339e1efc0cc3c5c7a5123d7`.
  Its snapshot recorded 512 existing running user CPUs against 1920, and 36
  submitted tasks including these 17. New compute is capped at 13 x 96 CPUs,
  360 GiB and 120 h per allocation. Those limits are not measured completion time;
  scientific completion, accepted results and new figures remain pending.

### Preview completed sequential combinations while the run continues

- The user explicitly requested local copies and temporary figures for the
  completed `v2_restart` combinations. Added a separate partial synchronization
  and plotting path with isolated `v2_restart_partial_p1` owners. Selection uses
  actual individual `COMPLETED/0:0` accounting, followed by result hashes,
  complete per-combination coordinates, fixed-B and recorded audit checks.
- Partial figures retain unsmoothed values, signed comparisons and warnings,
  and identify the pending full-run validation. Detailed search histories stay
  on the server; no global gate is synthesized. The existing 40-task chain,
  scientific code/configuration and final completion requirements are unchanged.
- Captured and locally verified 18 completed combinations: chunks
  10/11/18/19/20/21/22/23/25/27/28/29/30/31/32/33/34/35, totaling 1,818 rows
  and 183,618 cells. The isolated copy contains 1,892 result files and 39 selected
  logs/provenance records (1,931 files, 16,976,249 payload bytes); its plain tar
  is 20,643,840 bytes. Capture, packaging, transfer and local verification took
  161.077 seconds, from 03:18:27 to 03:21:08 Asia/Shanghai on 2026-11-03.
- The selected scheduler stderr files were empty. Copied compact audits report
  zero numerical evaluation failures and maximum scaled gap
  `8.566200826454207e-08`, within the unchanged `1e-6` threshold; warnings remain
  retained. Evidence is bound by
  `logs/sequential_vaccination_transition/v2_restart_partial_p1/snapshot.json`.
  Detailed search/audit histories were not downloaded, numerical replay was not
  repeated locally and full-grid validation remains pending.
- Rendered 18 six-panel PNGs at 3024 by 1920 pixels in
  `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`.
  The plot receipt records 51.328 seconds (51.647 seconds for the enclosing
  process), exit zero and no optimization or smoothing. Figure hashes passed
  verification; representative death and infection panels were visually checked
  for readable labels and layout. Some allocation spots remain in the raw
  policies; no claim of eliminating all spots or achieving full-run acceptance
  is made. The snapshot remains explicitly partial, with its 18-image receipt at
  `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_partial_p1/plot_receipt.json`.

## 2026-11-02

### Authorize a fresh sequential run with ordinary finite SLURM scheduling

- The user requested actual improved sequential computation, synchronization and
  temporary figures. Introduced the isolated `v2_restart` configuration and
  `simple_run.py`/`simple_grid.py` path: 36 complete 101-by-101 B/C combinations,
  B search/audit and freeze before C search/audit, followed by full validation,
  aggregation and aggregate validation. The five-stage graph totals 40 tasks.
- Retired the unsubmitted v1 packed48 release/admission procedure for this fresh
  authorization. Its 148 stage claims, 197 bootstrap guards, cgroup-v2 requirement
  and full-platform-visibility proof do not gate the new run. General path,
  guarded deployment, finite scheduler requests and all scientific hard gates
  remain. Historical source recipes, numerical kernels, results and sample
  evidence are preserved, with no change to accepted source data or old figures.
- Added a result-only plotter that verifies pinned local summary/validation
  records and all 367,236 coordinates before rendering 36 unsmoothed six-panel
  images in `figures/tmp/sequential_vaccination_transition_v2_restart/`. It retains
  signed changes versus the original sequential comparator and objective-shared
  scales. No scientific result or image is manufactured from software fixtures.
- Nine focused plot-verification tests passed using metadata fixtures only, covering
  complete-grid identity, duplicate/missing coordinates, failed audits, infeasible
  budgets, tampered hashes, signed scales and output ownership. No scientific
  computation or production image was generated by these tests.
- Corrected the completion client's transfer to match the installed ParaCloud
  options: an isolated, bounded plain tar contains exactly 3,786 accepted
  result files and 81 logs, is previewed and copied with supported `rsync -z`,
  and is extracted locally with exact member, path, accepted per-file hash and
  no-overwrite checks. Login-node packaging performs only file copying, without
  compression or a whole-archive hash pass; its receipt retains byte/member counts.
  Detailed science histories remain on the server. Seventeen focused software
  checks passed; archive creation and synchronization remain deferred until all
  actual jobs and final gates pass. Frozen scientific code and manifests were
  unchanged by this client-only compatibility correction.
- The new chain was accepted on 2026-11-02 and released at 08:50 UTC:
  preflight `38504770`, compute `38504771[0-35]`, cell validation `38504772`,
  aggregation `38504773`, and aggregate validation `38504774`. The initial
  acceptance parser rejected Slurm's equivalent `NumNodes=1-1` representation
  and its pending array-parent log sentinel. A separate verifier checked the
  original and current exact 40-task evidence and released the same chain;
  no duplicate jobs or scientific code changes were made. Both receipts remain.
  Completion, local synchronization and image creation are still pending and
  are followed by the new background monitor.
- At the user's request, raised the existing compute array `38504771` throttle
  from 12 to 36. Read-only evidence showed a 1,920-CPU direct account limit,
  384 CPUs in use and 24 elements waiting on `JobArrayTaskLimit`. Slurm accepted
  the single update and its readback confirmed 36; the theoretical maximum is
  1,152 CPUs at the unchanged 32 CPUs per task. The original scientific files,
  submission receipt, task identities and dependencies remain intact. No task
  was cancelled or resubmitted. Before/after records are retained under
  `logs/sequential_vaccination_transition/v2_restart/concurrency_20261102/`.

### Retire the server joint task at the user's request

- The user explicitly abandoned further server joint computation and authorized
  cancelling only remaining c2 elements `38490984_0` and `38490984_6`.
  The task state is `user_abandoned`, not accepted or completed. Both reached
  `CANCELLED by 21735 / ExitCode 0:0` at 2026-11-02 05:17:37 Asia/Shanghai,
  verified by `sacct`; physical IDs were 38490994 and 38490984 respectively.
  The verification snapshot showed an empty account queue and all 33 preserved
  compute successes still `COMPLETED/0:0`. Each cancelled job consumed 15,873
  allocated seconds at 32 CPUs and one node: 141.093333333 CPU-hours and
  4.409166667 node-hours, separate from prior original/c1 attempts. The local
  `logs/joint_vaccination_transition/v3_refinement/user_cancellation_20261102_verification.json`
  SHA256 is `081a8f4dd1567a1bbbb9732dd42e0cc054e66f529e603de1670ff4ebce06358e`;
  matching request and execution receipts are retained. Cancellation is not
  scientific success, and no additional preview is filled automatically.
- Preserve 33 successful computations (31 originals and c1 replacements 9/15),
  all atomic results/checkpoints, immutable claims/receipts, source snapshots,
  failures, stderr and measured attempt costs. The fixed 31-chunk joint and
  inherited sequential p1 previews remain unchanged; no data is deleted.
- Original chunks 0/3/6/9/15 failed. Original/c1/c2 downstream validation and
  aggregation were dependency-cancelled; no complete36 v3 independent acceptance
  was achieved. Retired instructions must not trigger new joint recovery,
  repair, submission, recomputation, full-result synchronization or replacement
  plotting. Earlier dated records remain historical evidence.
- Sequential continues under the original bounded validation/preparation plan,
  not an immediate server submission. Existing calibration, independent review,
  patch-round and production/resource release gates remain required. Unrelated
  jobs, automations and all accepted v1/v2 artifacts are preserved.

### Implement independent sequential optimization diagnostics

- Completed B-only sampled rounds after the 38-test software review: exec 39442
  exited zero and strict plus independent review accepted 85 phases/29 cases
  with warnings. Fourteen numerical cases covered 183 round starts/62 audit
  starts, and 15 analytical proofs passed. Numerical gaps were zero and maximum
  certificate tolerance gap was `3.2198114212365865e-11`. All 29 B coverage
  arrays were byte-identical with NPI zero. No rescue/new unsuccessful exit;
  preserve 27 inherited initial exits and seed offset 100000019, distinct from
  production grid offset zero. The [independent B review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/B_rounds_independent_contract_review.json)
  and [root B gate](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/B_rounds_completion_gate.json) retain the sample scope.
  B calendar 321.596389 seconds and measured worker 382.625 CPU seconds include
  preparation 361.375 (not pure I/O); numerical round/direct/audit/proof CPU was
  11.90625/0.15625/4.6875/0.234375. Strict replay 176.436 wall/171.4375 CPU
  seconds is separate.
- Completed and independently reviewed 10 synthetic capacity loads after B
  closure and a fresh quiescence gate. Next C-initial 1,616 stopped before
  allocation at conservative memory/disk bounds; five entries were unmeasured.
  No failed execution, timeout or observed OOM occurred. Measured cost 132.03125
  parent-plus-worker CPU seconds over 104.7931 calendar seconds; combined sampled
  RSS peaked at 1,230,196,736 bytes. B reached 16 row-equivalents, C initials and
  C patch histories four each. The [capacity completion review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/capacity_completion_review.json)
  preserves synthetic-data, sampling and full-chunk limitations.
- Completed the unique C29 sampled-round run after the 58 author, 14 independent
  and 31 launch-wrapper tests. Science exec 12278 and strict review exec 55725
  both closed with exit zero. All 97 phases across 17 numerical and 12 analytical
  cases passed strict and [independent review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/C_rounds_independent_contract_review.json)
  and the separate [root completion gate](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/C_rounds_completion_gate.json)
  with warnings and zero errors: 243 round starts, 115 final-audit starts and
  6,595 historical candidates. Numerical/direct gaps were zero; the largest
  analytical tolerance gap was `3.2198114212365865e-11`. All 29 fixed-B coverage
  arrays and C screening policies stayed unchanged from reused calibration
  initials. Initial searches, B optimization and the completed C9 patch were
  not repeated; all 17 numerical objective changes were zero against those
  calibrated initials, not against raw v2 or the original screenshot baseline.
- Retained four new SLSQP iteration-limit exits, 48 inherited initial optimizer
  non-success reports, one inherited initial-audit report and the two true C DE
  disagreements: K00/I52/B17 `8.603737285090007e-6` and K09/I64/B20
  `1.902356935645777e-6`. No rescue was selected; rescue cost remains unmeasured.
  C science used 622.042554 calendar seconds and 796.390625 measured worker CPU
  seconds; numerical round/direct/audit/proof CPU was
  108.984375/0.234375/61.515625/0.15625 (170.890625 total). Preparation 620.5 CPU
  seconds is not pure I/O; serialization used 1.25 CPU seconds. These scopes
  overlap and must not be added to worker CPU. Strict review used
  277.777670 wall/269.5 CPU seconds separately. Acceptance is limited to these
  29 cases; full36, global optimality and production resources remain unapproved.
  Complete36 B-freeze residency remains an implementation/resource concern.
- The [v4 streaming design](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/full_stage_streaming_followup_proposal_v4.json)
  passed [independent design-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/full_stage_streaming_followup_proposal_v4_independent_review.json).
  A [pre-revision snapshot](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/pre_streaming_revision_snapshot/snapshot.json)
  preserved 16 distinct original files (base 12, preparation config and three
  sampled runners) before scientific source changes. Option A keeps freeze
  schema 1.0, authenticates the complete freeze once in each parent/serial
  invocation, releases the decoded graph before dispatch and forbids complete
  freeze reads in workers. After preserving these bytes, implemented the new
  13-file schema2 scientific orchestration candidate: streamed row/epoch and
  parent-freeze consumers, installed scheduler normalization, complete held
  eight-stage/148-task submission, exclusive runtime claims and raw-evidence
  gate identity. Explicit manifest/M1 hashes bind the CLI entry. The
  [pinned 13-file candidate](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_integration_candidate.json) passed
  [independent software-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_integration_code_review.json):
  311 tests passed, zero failures/errors/skips; JUnit recorded 221.152 seconds
  (pytest stdout 221.19 seconds), with empty stderr. The final review also
  confirms the saved original bytes, six fixed modules, preparation config
  and 71 scientific dependencies. No new scientific
  run, release configuration, remote deployment or sequential JobId was created.
- Replaced the old all-measured resource admission assumption with explicit
  observations, structural bounds, estimates and unresolved components with
  independent dispositions and enforced ceilings. Old measurements retain
  original code/seed scope; full-stage actual measurement may truthfully remain
  false. Unknown costs may not be erased and new scientific samples are not a
  default prerequisite. Scientific orchestration changes require their own
  revision review, never an administrative waiver. Capacity verification,
  resource approval and production release remain pending. The
  [first capacity-plan review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_followup_plan_review.json)
  retained four required revisions: evict before source decode; first-allocation
  and cumulative disk admission; bounded child closure; and one in-flight IPC
  task. The [revised v2 plan](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_followup_plan_v2.json)
  passed [independent design-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_followup_plan_v2_review.json)
  with zero errors. The new streaming capacity runner subsequently passed
  [independent software-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_code_review.json),
  with 78 author tests and 24 independent counterexamples passing. Default
  metadata preflight closed with exit 0. A separate
  [capacity-only admission](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_admission.json) preceded
  the single I/O-only attempt (exec 91222). It subsequently closed with exit 1
  after a startup timeout: elapsed wall time reached 1,000.4465245 seconds,
  beyond the declared 900-second budget. The root verified host parent PID
  13156 by command/start identity and zero direct children, then stopped only
  that owned parent; the [stop record](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_timeout_stop.json)
  and [closed execution record](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_execution_exit.json)
  preserve the evidence. Parent CPU 2.515625 seconds was observed before the
  stop, not a final total; final process and worker CPU remain unknown/null.
  Four small log artifacts remain; no completed phase, result, worker or
  per-phase execution receipt exists. All evidence is retained with no retry.
  [Independent timeout diagnosis v2](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_timeout_review_v2.json) subsequently verified the closed
  timeout failure with zero review errors and unchanged 119 inputs, 16 code
  records and 71 scientific dependencies; capacity remains unaccepted. The
  installed socket fallback performs blocking listener.accept before the
  watchdog and child creation, making it the leading hypothesis. No stopped
  process stack exists, so the root cause remains unproven; spawn/resource
  transfer is another possible pre-watchdog gap. PID-namespace visibility is
  not host quiescence proof. This is not evidence of
  OOM or scientific failure. The 78+24 software-test result remains historical
  evidence, not runtime success. The [startup follow-up plan](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_startup_followup_plan.json)
  subsequently passed [independent design-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/streaming_capacity_startup_followup_plan_review.json);
  implementation and probe remain unexecuted, with no retry.
- Prepared the [scientific-revision candidate](../logs/sequential_vaccination_transition/v1/releases/streaming_r1/scientific_revision.candidate.json)
  from the preserved 16-file snapshot and current 13-file inventory. Its
  [independent review](../logs/sequential_vaccination_transition/v1/releases/streaming_r1/scientific_revision.review.json)
  passed with zero errors and the [accepted identity wrapper](../logs/sequential_vaccination_transition/v1/releases/streaming_r1/scientific_revision.json)
  was saved. This accepts the code/source revision identity, not a full-stage
  measurement, resource approval or RELEASE. All current
  source/configuration bytes and 71 old dependencies remain unchanged. The
  [resource structural review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_structural_review.json) returned
  `needs_revision` with two findings: 77,951 source-shortage cells do not
  bound numerical branches, and estimates must charge the additional
  `10N_B + 5N_C` strict authentication replays. The [v2 model review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_preparation_proposal_v2_review.json)
  subsequently passed `pass_model_only`, and [v2 cost review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_cost_estimates_v2_review.json)
  passed `pass_arithmetic_only`, both with zero errors. Branch bounds, strict
  replay passes, serial-work splitting and unknown preflight cost are corrected;
  the earlier failed model/arithmetic records remain preserved. All 152 actual
  resource fields remain null. The 8-worker, C-576-hour and 235,132-CPU-hour
  illustrative stress allowances were not adopted. The [three historical sample
  transfer identities](../logs/sequential_vaccination_transition/v1/releases/streaming_r1/transferability.json)
  were independently accepted with their original core/seed and clock scopes.
  Neither acceptance is full-stage measurement or resource/RELEASE approval.
  Authentication subsequently recovered after the user resumed work. The
  [read-only live snapshot](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/live_resources_20261102T0345/independent_review.json)
  confirmed identity/root and UP `v6_384` nodes with 96 CPUs, 375 GiB and
  `MaxMemPerCPU=4096 MiB`. User Lustre soft/hard quotas were 450/500 GiB,
  with 18.267 GiB used; these are not project reservations. The
  [Slurm 23.11.8 compatibility check](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/scheduler_compatibility_20261102T0420/snapshot.json)
  identified `MaxTRESPerJob`/`MaxTRESMinsPerJob`; the [quota follow-up](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/quota_fields_20261102T0422/snapshot.json)
  found user `MaxSubmitJobs=50` and `GrpTRES=cpu=1920`, so the complete
  148-task chain did not fit. The user subsequently selected adaptation to the
  existing 50-task limit, superseding the platform-increase question. Blank normal-QOS fields do
  not prove ancestor capacity. Missing ancestor visibility, group-1003
  name RPC failure and a 12-second visibility timeout were retained
  without retry. Batch memory/swap, log/storage bounds and enforcement
  remain unresolved. No science, source/resource change, deployment,
  submission, resource approval or server JobId followed; full-stage
  measurement remains false.
- The user selected a schedule within the existing 50-task limit. The
  [packed scheduling plan](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/schedule50_v1/plan.json)
  preserves the prior 13 source files, preparation configuration and handoffs
  before the local orchestration change. The selected complete graph has 48
  scheduler tasks: 12 B compute, 10 B audit, 12 C compute, 10 C audit and four
  serial jobs, while retaining all 148 scientific stage/chunk work units.
  Strided assignment runs three compute chunks or three/four audit chunks
  sequentially in fresh Python invocations under one finite allocation limit.
  All eight stage barriers and per-chunk gates remain mandatory; first failure
  stops later assigned chunks, with no retry, requeue or automatic cancellation.
  The new revision owner is packed48_r2; prior streaming_r1 identity and transfer
  reviews remain immutable and do not approve the changed code. Packed time,
  CPU/node accounting, resources, environment compatibility and release review
  remain separate requirements. No scientific run, deployment, scheduler job or
  resource approval follows from this scheduling selection. The
  [independent packed48_r2 software review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/schedule50_v1/independent_code_review.json)
  subsequently passed with zero errors: 257 software tests, six final metadata
  checks and four independent counterexamples passed. These reports overlap
  and do not constitute 263 unique tests. Original scientific work and its 74
  full-freeze decodes are unchanged; recursive prefix-metadata verification adds
  read/hash/admission overhead that remains unknown in the resource assessment.
  Scientific revision/transfer, resources, RELEASE and deployment remain pending.
- Implemented the [local scheduler compatibility follow-up](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/scheduler_compatibility_v1/plan.json)
  after preserving the packed48 code/configuration/handoff baseline. The scope is
  the installed Slurm 23.11.8 field names, finite/unlimited partition limits,
  requested-CPU per-CPU memory checks and explicit visibility/authorization
  rejection. Exact QOS identity, unique valid TRES and unsupported per-node QOS
  limits are checked without weakening inherited limits or the 48-task graph.
  The [independent software review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/scheduler_compatibility_v1/independent_code_review.json) passed with zero errors:
  251 combined tests passed, followed by 61 affected-file tests after making the
  saved-metadata fixture self-contained; these reports overlap and are not 312
  unique tests. Five independent counterexamples passed, and the literal fixture
  was verified against its saved source. This accepts software only. Actual ancestor,
  group and queue visibility, batch memory/swap, storage/enforcement and resources
  remain unresolved; no new remote inspection, science, deployment or submission
  is authorized by these local changes.
- Prepared the [conditional resource envelope](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_envelope_v1/plan.json) without changing
  production code or running science, capacity workloads or remote queries.
  [Conditional successful-producer recurrences](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_envelope_v1/conditional_representation_example_v2.json)
  retain target formatter/backend/codec and copied-input length assumptions;
  the corrected compact worker-row template and nullable scheduler-token floor
  preserve their superseded evidence. The scoped inventory is 171398 scientific
  files plus 148 claims, 148 gates and 96 scheduler streams, or 171790 named
  success destinations before extra metadata/failure/temp. A successful metadata
  `.publishing` hard link adds a second name, not another payload/inode.
  The v2 conditional included-payload subtotal of 2,705,788,612,595 bytes exceeds the saved 450/500 GiB
  user quotas; this conservative conditional example cannot establish fit and
  does not predict actual output or prove it must exceed quota.
  [Packed cost arithmetic](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_envelope_v1/packed_cost_estimates.json) preserves all 148
  scientific work units while costing 48 whole allocations; parent-serial,
  preflight and other unmeasured components remain explicit. Stage-entry prefix
  verification counts 260 prior-gate checks; one traversal reading all 148 gates
  once gives 408 identity checks, not the whole-pipeline total or measured cost.
  The [revised enforcement proposal](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_envelope_v1/enforcement_design.json) preserves its
  initial candidate and separates finite containment from complete diagnostics.
  Its final allocation receipt follows all assigned chunks and points backward
  to their gates; same-allocation prefix checks do not wait for that future
  receipt. Retention of normal-exception temporaries is a proposed change to
  current cleanup, not an existing guarantee. The [independent review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/resource_envelope_v1/independent_review.json)
  passed with zero errors, limited to conditional arithmetic and design. Review
  covered 18 producer field sets, 1010 checkpoint-prefix sums and 141 grouped
  service values across three scenarios; these are metadata/arithmetic checks,
  not scientific measurements. At that preparation step enforcement was
  unimplemented/unadopted, resources null, fresh scientific revision/transfer
  and release pending.
- Prepared the [complete current publication/call-site inventory](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_preparation_v1/publication_inventory.json)
  and [concrete enforcement contract](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_preparation_v1/implementation_contract.json) without changing production
  code. The inventory corrects the submission-control subtotal from 22 to 23 by
  adding `release_outcome.json`; the earlier 2,705,788,612,595-byte example remains
  preserved as an incomplete included-payload subtotal. Current cold-success raw
  scheduler publications are `401+P_before+P_release`, final destinations
  `172214+P_before+P_release`, and retained metadata hard-link aliases
  `572+P_before+P_release`, sharing their payload/inode. The 295526 scientific
  success/failure path union is not simultaneous occupancy or a byte bound.
  Whole-chain identity accounting is 28992 gate checks plus 148 direct entries,
  or 29140 runtime checks. Its metadata read/hash subset is
  `3292524+29140*(P_before+P_release)` plus explicit accounting `A_g`/`K_g` terms;
  the former 260/408 figures are subsets, and no CPU/byte/I/O measurement follows.
  The concrete contract specifies terminal hard-limit failure, complete payload
  or refusal, partial/unknown diagnostic disposition, monotone inherited hard AS,
  all-helper bounded capture and fixed publication owners within the existing
  local-preparation authorization. It prevents both same-allocation prefix and
  final-validator receipt cycles. Enforcement remains unimplemented and actual
  caps unselected. The [three-query target plan](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_preparation_v1/target_fact_plan.json) preserves its initial
  candidate and adds base64 capture with independent serialized control budgets;
  no collector or remote query was run. The [independent review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_preparation_v1/independent_review.json)
  passed with zero errors, limited to concrete design and static inventory; the
  target queries passed scope review only. No new science, capacity/startup probe,
  resource admission, revision or release occurred.
- Implemented the [enforcement candidate](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_implementation_v1/plan.json)
  and passed [independent software-only review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_implementation_v1/independent_review.json),
  zero errors. Final distinct checks total 313: 260 integration, 39 publication and
  14 shell checks; prior overlapping runtime reports are not added. The six
  changed producer/orchestration files implement finite publication policies,
  exact worker policy bindings, complete payload admission, full writes/fsync,
  retained fixed temporaries, monotone hard AS, bounded helper/application
  capture, cgroup v2 checks and allocation bootstrap/final/overflow records.
  An independent review found an early scratch-owner gap; 197 fixed bootstrap
  budget guards now precede scratch (1 submission + 48 allocation + 148 science),
  bind accepted batch ownership, verify readback before capability and preserve
  the same science-child adapter budget through stage entry. They are budget
  locks, not full-release or scientific acceptance.
  The [final producer inventory](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_implementation_v1/publication_inventory.json)
  preserves its [initial candidate](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/enforcement_implementation_v1/publication_inventory.initial.json).
  Cold-success raw publications are `449 + P_before + P_release`, final destinations
  `172652 + P_before + P_release` and retained hard-link aliases
  `914 + P_before + P_release`,
  sharing payload/inode. The factory path union remains `296740 + 2*P_max`; 197 separate
  bootstrap owners make `296937 + 2*P_max` application-owned paths, before 96 scheduler
  stream paths. The 49 scratch roots do not bound their contents or filesystem
  overhead. The old saved-reader cost table remains historical; new guard,
  bootstrap/final and predecessor readers add unmeasured work. No path count is
  a byte, quota-fit or simultaneous-occupancy proof.
  Shell now enters `runtime --allocation-supervisor`, then fresh
  `runtime --science-child`; direct `run` module execution is rejected before
  scientific imports. [Focused publication evidence](../tests/logs/sequential_enforcement_publication_v1/execution.json)
  retains complete logs and stable hashes. The earlier 221.53-second regression
  exceeded the declared 120-second per-check limit without an armed timeout;
  this execution deviation is preserved. Only affected mock checks were rerun
  with 120-second timeout, not the whole suite. Actual target cgroup v2 support,
  batch memory/swap, scheduler streams, shared storage and numerical limits
  remain unresolved. No remote command, scientific computation, capacity/startup
  probe, fresh scientific identity/transfer, resource admission, deployment or
  release occurred.
- Implemented the three-key metadata collector under a new
  [target_facts_v1 owner](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/target_facts_v1/independent_review.json),
  with exact request/source pins, finite capture, file handshake and an owned-handle
  fallback armed before the client. Its 72 author mock tests and six independent
  categories passed; overlapping coverage is not added into 78 distinct tests.
  Author suites lacked a prearmed 120-second watchdog, which remains an explicit
  verification limitation. After separate root admission, the once-only
  [inspection](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/target_facts_v1/result.json)
  completed with launcher/client elapsed 10.9676/10.6976 seconds, no timeout,
  overflow or termination, and all three owned command groups closed.
  It observed UID/eUID/GID/eGID 21735, supplementary GIDs 1003/21735 and a blank
  explicit `normal.MaxTRESPerNode` field. The one `bscc-t6_all` lookup returned
  RPC errors and `KeyError` with exit 1; group membership remained unknown,
  not disproven. The existing client's known-host warning and raw streams were
  preserved. No retry, proactive remote project write, configuration change,
  scientific run, probe or job submission occurred. All 13 formal source files
  remained unchanged; the earlier 313 enforcement software checks were not rerun.
  The [post-execution review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/target_facts_v1/post_execution_review.json)
  accepted the two metadata observations with zero review errors, preserving
  the failed group mapping as unknown. It verified saved evidence only; no
  collector, test or remote operation was repeated. The normal transport path
  completed; forced termination and abnormal cleanup remain mock-reviewed.
  Controller group, complete ancestry/visibility, actual batch memory/swap and
  scheduler/Lustre evidence remained unresolved; resources and release were not
  admitted, production stayed false and sequential JobIds remained empty.
- Implemented unintegrated sequential scheduler candidates in `runtime.py`,
  `slurm/submit.py` and `slurm/run.sbatch` under the independent experiment.
  The [launcher plan](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/slurm_launch_implementation_plan.json),
  [addendum](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/slurm_launch_implementation_plan_addendum.json)
  and design review were followed by an [independent software review](../exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/slurm_candidate_code_review.json):
  105 in-memory tests passed in 1.46 seconds. The review binds candidate/review
  wrappers, preserved original bytes, exact 148-task/eight-stage admission,
  held preflight, allocation and identity checks, and retained partial/unknown
  outcomes without retries or cancellation. Boolean error-count and interpreter
  path-traversal counterexamples were fixed; earlier test evidence is retained.
- At the earlier 105-test review, that candidate remained unintegrated and its
  CLI/sbatch refused execution. It had no real scheduler adapter, source/core
  reconstruction, exclusive stage claim or scientific-gate hookup; the later
  schema2 revision above supersedes this software status without retroactively
  changing the old review. Existing nine modules/config
  and 71 scientific dependencies remained byte-identical. There was no remote
  operation, live release/claim or scientific execution. Lexical path tests do
  not replace future remote realpath evidence. Production stays false,
  resources null and server IDs empty; exact-seed compatibility, complete-history
  memory/I/O, final-version resource evidence and release approval remain blockers.
- Completed the separate 29-coordinate cross-regime calibration at 2026-11-02
  05:29:32 Asia/Shanghai. Exec 40933 exited zero, with empty stderr and
  2,184.8798 seconds (36.4147 minutes) of calendar time. All 119 phases passed
  strict and independent review with warnings: 2,318 search starts, 6,749 retained
  candidates, 777 audit starts, zero numerical failures and maximum scaled gap
  `3.2198114212365865e-11`. This sample freezes only its 29 B policies and uses
  accepted-v2 neighbors with zero propagation; it does not accept full36.
  `cross_regime_completion_review.json` SHA256 is
  `716ebaa9c8be8b813131c880c116edc009583bd88cacfc6de874255db5875b78`;
  the independent saved-contract review SHA256 is
  `872721199f5316d8b7cde4d54f0c7a490202f2b768a002e0c4fff7a6e3788d75`.
  Both records belong to the sequential preparation `v1` log owner.
- Retained all 79 unsuccessful optimizer states: 37 DE limits, 41 SLSQP limits
  and one positive-directional-derivative exit. C DE-repeat spreads remain
  `8.603737285090007e-6` at K00/I52/B17 and `1.902356935645777e-6` at K09/I64/B20;
  audit copies produce four warning occurrences, not four distinct cases.
  Measured numerical CPU seconds were B search/certificate 93.421875,
  B audit 4.765625, C search/certificate 2578.828125, C bounded audit 53.96875
  and three C history audits 715.8125, totaling 3446.796875
  (0.9574435764 CPU-hours). Separately recorded preparation is excluded.
  Worker-before-write CPU was 3602.28125 seconds (1.0006336806 hours), including
  numerical work, not complete process CPU. Startup/postwrite CPU and pure I/O
  remain unmeasured. The once-only strict review used 31.6653 wall seconds and
  28.46875 CPU seconds, separately from the calibration and earlier pilots/joint.
- Published the separate `cross_regime_completion_gate.json`, SHA256
  `a181f8f5a7bb411494474677b97e4ba9fa516e1e2e36de9d9c9916c07192c05e`,
  after both calibration and strict-review sessions were confirmed closed. The
  gate retains `production_ready=false`, resources unapproved and no server IDs.
  Independently reviewed `launch_patch_rounds.py` (eight memory-only mock tests)
  claimed and launched the bounded nine-point patch run once at 05:36:54
  Asia/Shanghai as exec 11327, child 12568. Output owner is
  `exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/patch_rounds_9cells/`;
  manifest SHA256 is `f64800856fd86eb6710ae6cd72ed64f57c54329c84571023235626a56779b243`.
  The preparation log owner retains launch/claim/stream and final exit records.
  It reuses saved initial C searches and pilot B without repeating either;
  two propagation epochs, one polish, at most one selected rescue and independent
  final audits completed: 45 phases (27 rounds, nine direct checks and nine
  audits), no selected rescue, exit zero and empty stdout/stderr at 05:39:20
  Asia/Shanghai after 146.0528788 seconds. The saved aggregate SHA256 is
  `922467988014d6bf6cce854d678396cd194af81aecee44172f2894d1a4bdf450`;
  independent strict review accepted the nine points with warnings. It covered
  135 local-round and 74 final-audit starts, with every final/direct gap zero,
  four new SLSQP iteration-limit exits and 57 warning-type occurrences including
  inherited warnings. The `patch_rounds_completion_review.json` SHA256 is
  `8c7818b60967d8216040e3c2be511eba3a78fb0713659253913c37794da16702`.
  The second saved-contract review SHA256 is
  `cecd5dcdbafdd538b2a92e35b46d1492369122bba657c61a48cc414d80b79d33`:
  3,791 history candidates checked, seven improved and two unchanged objectives,
  maximum scaled improvement `1.5606426866099365e-7`, and unchanged fixed B.
  Same-budget adjacent NPI-preference jumps decreased from 0.01013017249 to
  0.00051789471 percentage points against formal initial C, not old screenshot
  policies; no smoothing or aesthetic acceptance gate was used.
  Numerical CPU seconds were 97.03125 rounds + 0.171875 direct + 47.875 audit
  = 145.078125. Input-I/O/preparation used 43.03125, receipt writing 0.21875 and
  worker-before-output 189.484375 CPU seconds; those overlapping clocks are not
  additive or complete process CPU. Strict review itself used 22.36744 wall and
  20.859375 CPU seconds separately. No rescue executed, so rescue cost remains
  unmeasured. At most two single-thread workers and
  1,200/5,400-second phase/run limits are bounds, not ETAs. There was no overlap,
  retry, SLURM submission or change to old joint abandonment. This accepts only
  the bounded nine-point patch; full36 resource/release checks remain outstanding.
- Completed and independently reviewed the formal-C nine-point implementation
  regression. Exec 78326 exited zero at 2026-11-02 04:31:59 Asia/Shanghai after
  1,652.242 seconds (27 minutes 32 seconds). All nine searches, nine bounded
  audits and three new-search history audits passed; zero numerical failures,
  maximum scaled gap `6.35275290705728e-10`, and all 90 optimizer limit exits
  remain recorded. The worst signed new-C regression against old C is
  `7.089581798014333e-8`, not rounded away. Measured local search/bounded/history
  CPU-hours are 0.6002821181/0.0170833333/0.2644227431, separate from calendar,
  source-preparation and process overhead. The independent preparation
  `completion_review.json` SHA256 is
  `822eadd279a027fdaa962f86be9747241a0221305e0b5a89f1f0ffbf68854756`.
  This checks nine v6/R0=2 infection points with old B fixed, not new-B cost or
  full36 scientific acceptance; no completed pilot or figure was rerun.
- Added and independently reviewed `artifacts.py`, `certificates.py` and
  `rounds.py` under the separate sequential package. They provide canonical
  atomic no-replace artifacts and exact epoch/freeze inventories, target-specific
  B-zero or tolerance-bounded initial-burden certificates, and at most two
  propagation rounds, one polish and one rescue with final independent audit.
  Fixed B bytes, strict incumbent retention, source pins and numerical failure
  diagnostics are preserved. Structural B inventories require subsequent
  scientific record verification; these kernels do not complete full36 wiring.
  The combined 238 software tests passed in 24.76 seconds. The new preparation
  `calibration_code_review.json` SHA256 is
  `0a9b456798a67bb559fe3f08cd56b2f359b78a1be43242896b1355765a8939d2`.
- Launched the separate 29-coordinate cross-regime calibration once at
  2026-11-02 04:53:07 Asia/Shanghai, exec 40933 (child PID 5860), into
  `exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/cross_regime_calibration/`.
  Manifest SHA256 is
  `1a91d83e1dfcf91ccf925afc5527cbf6fbf6d365d01dfaddf009488abbc46f10`.
  The 119 phases require all 29 B searches/certificates and 29 B audits before
  sample-only B freeze, then 29 C searches/certificates, 29 C audits and three
  new-search history audits. It uses accepted-v2 neighbors, zero propagation,
  at most two single-thread workers, 1,200-second phase limits and a 7,200-second
  dispatch bound, not an ETA. At launch numerical completion was not claimed;
  the completed calibration reviews and later non-overlapping patch launch are
  recorded above. Its implementation history is retained below.
  No sequential server JobId or new frozen scientific manifest exists.
- Implemented and independently reviewed the new nine-point patch-round runner.
  All 60 combined mock tests passed. It preserves the original initial C
  searches and pilot B, authenticates phase-specific complete epochs and the
  all-nine-cell rescue decision, and separates final audit into fresh processes.
  It remained unstarted until the pinned independent completion gate for all
  119 calibration phases was published; the actual once-only launch is recorded
  above. No overlap, at most two single-thread workers and 1,200/5,400-second
  phase/run bounds remain mandatory. Its
  `patch_rounds_code_review.json` SHA256 is
  `10414b94a263b63de4162a2297dda9c45c689497705cbd24080d220ce4900f7f`.
- Added candidate `grid.py`/`run.py` under the independent sequential package.
  They implement complete immutable rows/checkpoints/epochs and the explicit
  eight-stage preflight -> B compute -> B audit -> full-B freeze -> C compute
  -> C audit -> aggregate -> final validation graph. Final independent software
  review passed all 60 mock tests in 64.66 seconds with empty stderr; no
  production stage was run. The initial 57-pass/3-failure review exposed missing
  final-summary schema/global-claim checks; its evidence is retained and the
  corrected frozen version passed the complete rerun. The independent
  `grid_orchestration_code_review.json` SHA256 is
  `1fe2ee77a3a69b151ca971b15213b2b3cf04d797e62c5be54fcef88d459f2e8b`. The entry point refuses the
  unchanged `production_ready=false` configuration. Retained full-chunk history
  memory/I/O measurement, SLURM launcher, JobId/array/submission-receipt binding,
  allocation memory/time checks and approved resources remain release blockers.
  Future ready/resource changes alter configuration and source identity; release
  design must bind measured final implementation to administrative changes, not
  relabel old eight-pin kernel timings as complete-stage measurements.
- Prepared and independently software-reviewed the read-only calibration review
  helper, SHA256
  `c60e041f7125d4c0b899961dc321cf142442fbcf2bb3a6f98bdee991d0e871d6`.
  Default dry checks verified all eight frozen implementation pins and disabled
  optimizer entry points without reading running artifacts. The later strict
  completion review ran once as recorded above. Closed failed/incomplete runs retain phase costs, warnings and
  explicit unattempted/unknown CPU; only all 119 successful phases can enter
  strict replay. It does not publish a completion gate or infer unmeasured
  I/O-only costs. The completed calibration's eight pins remain unchanged.
- Implemented the independent `experiments/sequential_vaccination_transition/`
  B/C core, complete-v2 source loader and configuration, with
  `config/experiments/sequential_vaccination_transition_v1.json`. Source loading
  verifies v2 metadata, original v1/r1 pins, historical snapshots and 71 frozen
  dependencies without scanning all final rows; each case hashes at most three
  rows for its target/four neighbors. Forty-two focused source/configuration
  tests passed. The subsequent independent combined review passed all 85 tests;
  its `code_review.json` SHA256 is
  `1ad63a97baa4032a070f07be253880c8f386412b4bbfdc32ab5ae6b7e2bc81ed`.
- Added `exploration_pipeline.prototypes.sequential_vaccination_transition_regression`,
  and launched the nine-point formal-C implementation regression once as exec
  78326 (child PID 18956), with output
  `exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/no_a_c_9cells/`.
  It holds accepted pilot B and the seeds/limits fixed, but changes four details:
  no old A/C search endpoints, terminal evaluation preserving B bytes without
  inherited clipping, deduplicated DE seed policies, and fresh-process bounded
  audits. It is not a one-variable A-removal experiment. All candidates remain
  retained; three B25 all-history audits compare this new search history, not
  the old pilot. Completion and independent review are recorded above. Each phase
  is limited to 1,200 seconds and dispatch to 5,400 seconds. At most two
  workers use new exclusive `sequential_vaccination_transition_preparation`
  exploration owners. Candidate code/config/source pins are not a frozen full36
  scientific manifest. At this initial launch, full36 orchestration, analytical
  branches, propagation/rescue, launcher and cross-regime B/C calibration were
  incomplete; the subsequent kernel implementation is recorded above. Production
  is not ready, resource requests are null and no sequential job is submitted.

- The user requested improving sequential strategies after inspecting their
  allocation patches. Implemented the separate local prototype
  `exploration_pipeline/prototypes/sequential_vaccination_transition_pilot.py`
  and new `exploration_pipeline/{outputs,logs}/sequential_vaccination_transition_pilot/v1/`
  artifact roots. The initial diagnostic sample comes from the immutable p1
  v6/R0=2 infection combination (chunk 12). The user specified numerical and
  visual checks of the sample first, then preparation of all 36 server
  combinations if the identified patches are addressed. Started A/B/C runs for I=74/75/76%, B=25% with at most
  two concurrent single-worker processes and one BLAS thread each. The disjoint
  `initial_two_cells` and `adjacent_I76` output roots and exec sessions
  45152/13038 are recorded in `pilot_handoff.json` in the exploration log root.
  Five mocked contract tests and independent implementation review passed.
- Strictly replayed the stored policy and four neighboring NPI policies at six
  selected target states while holding each target's vaccine allocation fixed.
  Thirty evaluations had zero failures; five targets admitted improvements of
  0.012207 to 0.084875 infection percentage points. All eight original NPI
  optimizer exits at each target had reported success, demonstrating that those
  success flags did not establish sufficient optimization. Saved the evidence in
  `exploration_pipeline/logs/sequential_vaccination_transition_pilot/v1/neighbor_replay_diagnostic.json`.
  This was replay without new optimization; the sample is not a full-grid
  prevalence estimate or an optimality certificate for the sixth target.
- Defined separate fixed-old-vaccination NPI refinement, no-NPI vaccination
  refinement, and NPI refinement after freezing the latter vaccine policy by
  hash. Vaccine selection cannot use downstream NPI performance. Implemented
  unconditional incumbent/four-neighbor local starts and two DE repeats are
  followed by independent audits with all warnings retained, without smoothing
  or global-optimality claims.
- Completed the three-point, nine-stage numerical review in
  `exploration_pipeline/logs/sequential_vaccination_transition_pilot/v1/completion_review.json`
  (SHA256 `cfcd5995939b7fc467ba763f3266f728726ca1bbec6b2855a088a80c93a2694c`).
  All 851 search starts and 1,620 audit starts matched expected coverage,
  numerical failures and recorded audit gaps were zero, and both run stderr
  files were empty. All 3,230 p1 inputs and 71 frozen scientific files were
  unchanged. Retained 91 optimizer limit exits (84 SLSQP, seven DE), all finite-
  search warnings, and measured 0.94174045 consumed local CPU-hours, separate
  from parallel wall time and server allocations.
- At I74/I75/I76, B25, stage C infection burden changed from
  11.09177955/11.03833597/11.09092296% to
  11.03824452/11.03833488/11.03842188%. The adjacent NPI-preference jumps fell
  from 10.560617/10.516549 to 0.00041545/0.00040143 percentage points without
  smoothing. B's no-NPI objective changes were only about `1e-15`, so there is
  no substantive vaccine-improvement evidence. The selected three points
  justify a bounded expansion, not a full-map repair or global-optimality claim.
- Started the six distinct I74/I75/I76 points at B24 and B26 in new
  `patch_B24`/`patch_B26` output children (exec 15711/43275), retaining the
  completed B25 results to form a 3 x 3 patch. Both runs use the same frozen
  prototype and limits, at most two single-thread workers in total. The
  extension subsequently passed the numerical and visual checks recorded below.
- Completed and visually checked the compact three-point comparison through the
  separate `analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_pilot_compact`
  adapter. The 3024 x 2592 image at
  `figures/tmp/sequential_vaccination_transition_pilot_v1_compact/v6_cumulative_infections_r0_2_sampled_policies.png`
  has SHA256 `c2d6881072a60c77d7c221d23c4a42f07da58d14e1567ef56bfd3f83d4563a99`.
  The layout receipt in the matching analysis log root has SHA256
  `f6fca14122b61021b8ffce4acd92376896af10c4fddfbcfb580d546bc99c514d` and binds
  the plot receipt and adapter hashes. Numerical values and color scales are
  unchanged; 144 prior images, the original plotting module and 3,230 p1 inputs
  remain intact. This image covers the three B25 points only; the completed
  nine-point patch has a separate image and receipts.
- A separate line scan strictly evaluated 101 feasible mixtures between two
  stored NPI allocations at each of I74/I75/I76, holding each target's own
  vaccination fixed. All 303 evaluations succeeded; the curves rise to a
  sampled peak at alpha=0.36 and then fall, supporting an objective barrier
  on that path rather than a flat-equivalence explanation. The source
  `exploration_pipeline/logs/sequential_vaccination_transition_pilot/v1/npi_line_scan.json`
  has SHA256 `e1f13efcd0ec8793ec404b82dca12c9a8935838e05bcf0901e6d23d48638f369`.
  The new result-only plot entry point
  `analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_pilot`
  rendered `figures/tmp/sequential_vaccination_transition_pilot_v1/npi_line_scan.png`
  at 3024 x 1296, with its own analysis receipt. All 142 prior images and
  3,230 p1 input files remained unchanged. This diagnostic performed no
  optimization and does not establish global basin structure or full-map repair.
- Completed all nine I74/I75/I76, B24/B25/B26 points and 27 stages. The independent
  `patch_completion_review.json` in the exploration log root has SHA256
  `03f34cf548827ef81dfe87b9a116aac51409506fcdf3dba2a8966961db3018df`.
  All 2,561 search and 4,881 audit starts matched expected coverage; numerical
  evaluation failures and recorded gaps were zero. Eight of nine A/C points
  improved substantively. C's maximum adjacent NPI-preference jump along initial
  intensity fell from 10.560617 to 0.009304 percentage points while genuine
  cross-budget gradients remained. B's maximum objective gain was only
  `4.7684e-14`. All 316 limit exits (296 SLSQP, 20 DE), finite-search warnings
  and small signed C-versus-A regressions remain disclosed.
- Recorded 2.825122 consumed local CPU-hours for all 27 stages: A 5,252.625,
  B 81.515625 and C 4,836.296875 CPU-seconds. These include their audits;
  search/audit time was not separately measured. Summed stage wall time
  10,340.538 seconds is not concurrent elapsed time or a server allocation.
- Completed `analysis_pipeline.script_tmp.plot_sequential_vaccination_transition_pilot_patch`
  and numerical/visual QA of the separate nine-point 3024 x 2592 image at
  `figures/tmp/sequential_vaccination_transition_pilot_v1_patch/v6_cumulative_infections_r0_2_sampled_policies.png` (SHA256
  `35bba050cffb7d9f26be45ad3eafeeffc24cf0bd073b002faf3e980b72678c9b`).
  Its `numeric_visual_qa.json` in the matching analysis log root has SHA256
  `4c9d9339b0b7710744682af7facb9449f5539f2c1f1c10b1e0cb58ee9974e528`.
  Raw numerical values, signed differences and shared color scales were verified;
  no smoothing/interpolation was applied. All 145 prior images, 3,230 p1 inputs
  and 71 frozen scientific files remained unchanged. The nine points support
  further preparation, not full-grid repair or global optimality.
- Created the exclusive `exploration_pipeline/logs/sequential_vaccination_transition_pilot/v1/full36_preparation.json` with status
  `prepared_design_not_implemented_or_submitted`. Complete accepted v2 sources
  were checked against four key pins and all 3,636 compressed-row hashes,
  provenance and coordinates, yielding 36 mappings/367,236 cells/77,951 shortage
  cells. The proposed independent chain audits vaccination-only B, freezes all
  B, then computes/audits NPI C with each cell's B fixed before aggregate/final
  checks. Production omits diagnostic A, while pilot C used successful A as an
  extra start; production C without it requires explicit regression. The proposed
  bounded local-audit set is narrower than pilot all-history reoptimization and
  also requires regression comparison, with history retained and replayed.
  Scientific implementation, resource calibration, deployment and server IDs
  remain absent; no precise full36 forecast follows from this small sample.
- Preserved the existing joint jobs, frozen science, p1 data and both completed
  previews. No sequential server task was submitted. New scientific deployment
  remains subject to the active-job guard; the unchanged-science operational
  continuation exception does not apply to this new optimization prototype.

### Complete a sequential-policy view of the fixed partial snapshot

- The user requested figures for vaccination followed by transitional NPI.
  Rendered a separate local result-only view of the 31-combination,
  316,231-cell p1 snapshot, using each cell's inherited v2 sequential comparator
  without reoptimization, remote access or changes to frozen science or p1 data.
- The new
  `analysis_pipeline.script_tmp.plot_joint_vaccination_transition_sequential_preview`
  entry point generated 31 six-panel 3024 x 1920 figures under
  `figures/tmp/joint_vaccination_transition_sequential_p1/`, with its own
  `analysis_pipeline/logs/joint_vaccination_transition/v3_sequential_preview_p1/preview_plot_receipt.json`.
  Panels distinguish sequential burden, additional burden versus joint,
  sequential NPI intensity, vaccine/NPI contact preferences and actual vaccine
  use; joint-search time is not mislabelled as sequential work. Partial labels
  identify the inherited v2 comparator and the minimum-vaccine line as a
  shared reference. Allocation values are not smoothed. The unique rendering
  run exited successfully with no stderr. Its receipt has SHA256
  `13ae96313476354b912446e49a07620317fa5b699c773068515c2e04b7666027`.
- All 316,231 fixed-vaccination checks passed. Objective color scales matched
  the p1 joint preview without extension. Hash verification confirmed all 111
  prior images, 3,230 snapshot inputs and three source records unchanged.
  Representative v5/R0=2 YLL and v6/R0=8 infection images passed visual checks;
  three representative source points were independently checked. Complete
  warning provenance remains in the receipt, with joint-policy diagnostics
  clearly separated from the inherited sequential baseline. No new sequential
  optimization or v3 local audit was performed; complete v3 scientific
  acceptance remains pending.

### Complete an isolated preview of successful joint-grid chunks

- The user explicitly requested copying already successful v3 chunks and
  plotting them without overwriting old data. This authorizes a separate
  partial preview while full v3 acceptance remains pending. `sacct` confirmed
  31 original chunks `COMPLETED/0:0`; chunks 0/3/6/9/15 are excluded, with
  their five effective compute jobs still running at selection.
- Copied and verified a separate snapshot using new
  `outputs/joint_vaccination_transition/v3_partial_preview_p1/` and matching
  `logs/` roots. The transfer was limited to allowlisted final rows, successful
  receipts, provenance and SLURM logs, with source bindings, remote/local hashes,
  selected-chunk audit checks and transfer previews. No old data, code,
  checkpoints, runtime caches or whole-grid gate receipts were overwritten.
  The snapshot contains 3,230 files totaling 192,681,558 bytes, including
  3,131 rows and 31 successful chunk receipts. It covers 316,231 cells and
  59,217 shortage cells across seven infection, twelve death and twelve YLL
  combinations. `snapshot.json` in the preview log root has SHA256
  `0e7562af1ec7ad44ccf446f3294e2d5770553db72e52c33b67a0a712f48903f1`.
- Verification of the saved chunk audits confirmed 292,345 attempted starts
  equal to expected starts, zero numerical evaluation failures, maximum local
  scaled gap `9.06280737539289e-7` and maximum direct-neighbor gap
  `8.899925682814835e-7`, both below the unchanged `1e-6` gate. All selected
  stderr files are empty. Retained 3,681 unsuccessful optimizer statuses,
  six categories of per-cell search warnings, residual-neighbor warnings in
  chunks 2/25 below the hard gate, and the finite-search warning on every chunk.
  This verifies recorded subset evidence, not a new whole-grid independent audit.
- The separate
  `analysis_pipeline.script_tmp.plot_joint_vaccination_transition_partial_preview`
  entry point generated 31 six-panel figures, each 3024 x 1920 pixels, in
  `figures/tmp/joint_vaccination_transition_v3_partial_p1/`, explicitly marked
  `PARTIAL PREVIEW - full validation pending`. Its receipt is
  `analysis_pipeline/logs/joint_vaccination_transition/v3_partial_preview_p1/preview_plot_receipt.json`.
  It records figure hashes, dimensions and all search-warning counts. All 92
  preserved baseline files remain unchanged: 45 old temporary and 35 curated
  images plus twelve result/provenance records. The preview neither implements
  the pending formal mixed-job synchronizer nor waives full acceptance, and
  does not smooth allocations or fabricate missing combinations.
- Representative infection, death and YLL figures from chunks 18, 4, 2 and 35
  passed visual checks for complete labels, axes, color scales and unclipped
  layout. Saved burdens, gains, NPI/contact-preference units and the minimum-
  vaccine dashed boundaries matched the selected source values. No numerical
  smoothing or secondary policy selection was applied.
- Synchronization wall time was 409.856237 seconds, including 190.3207782
  seconds of transfer and 216.9950593 seconds of before/after previews. This is
  I/O/workflow time, separate from scientific compute and prior attempts.
  Full v3 independent validation, aggregation and formal mixed-job acceptance
  remain pending.

### Diagnose original joint-grid failures and prepare bounded continuation

- Original element `38483358_0` (`v5`, R0=2, cumulative infections) ended
  `FAILED/1:0` at 00:03:05 Asia/Shanghai after 44,345 seconds. After four
  initial, four polishing and eight rescue rounds, its independent all-start
  audit still found scaled improvements above `1e-6` at I65%/B19%
  (`1.7338206075856455e-6`) and I97%/B19% (`1.4788777273622156e-6`).
  All 3,311 shortage cells and 16,311/16,311 distinct starts were covered with
  zero numerical evaluation failures; all 747 strong-search targets were
  covered. The direct-neighbor maximum `8.229435691231579e-7` passed its gate.
  Neighbor-dominance and local-improvement diagnostics use `1e-8`, distinct
  from the `1e-6` hard gate. These warnings, the finite-search warning and all
  1,090 unsuccessful optimizer statuses remain disclosed. This is finite
  search insufficiency, not a time/memory failure or numerical evaluation failure.
- The accepted `c1` validator/aggregate/final jobs `38489091`, `38489092` and
  `38489093` were automatically cancelled for dependency failure at 00:03:06,
  each with zero runtime and zero allocated CPUs. They did not run independent
  scientific validation; no `scancel` was issued. The original element's
  measured allocation was 12.318056 node-hours and 394.177778 CPU-hours on one
  node with 32 CPUs, separate from other scientific and submission attempts.
- At diagnosis, 31 original elements were complete, 0/9/15 had failed, and
  original 3/6 plus `c1` replacements 9/15 remained running. The `c1` archive
  was complete. Preserved the accepted receipt, scientific fingerprint,
  operation files, failure receipts and checkpoints. The initial response was
  read-only monitoring and diagnosis, with no resubmission, deployment,
  science/threshold change, sync or plot. The failed prerequisite prevents
  acceptance of this `c1` chain.
- Diagnostic receipt, stderr tail and accounting are recorded as
  `logs/joint_vaccination_transition/v3_refinement/diagnostic_38483358_0_receipt.json`,
  `diagnostic_38483358_0.tail.txt` and
  `diagnostic_38483358_0_accounting.sacct.txt` in the same directory. Updated the
  current-state guides and README mirrors; science and tests are unchanged.
- Original element `38483358_6` (`v5`, R0=8, cumulative infections) ended
  `FAILED/1:0` at 00:28:46 Asia/Shanghai after 45,886 seconds. The unchanged
  four/four/eight search left two scaled local improvements above `1e-6`:
  I44%/B32% (`1.6289082185538817e-5`) and I45%/B33%
  (`4.401996935576857e-6`). All 4,452 shortage cells and 22,098/22,098 distinct
  starts were audited with zero numerical evaluation failures; direct-neighbor
  gap was zero. Retained 395 unsuccessful optimizer statuses and the remaining
  local-improvement/finite-search warnings. This is the same finite-search
  insufficiency. Its measured allocation was 12.746111 node-hours and
  407.875556 CPU-hours, separate from element 0 and all other attempts.
  The diagnostic receipt, tail and accounting use
  `diagnostic_38483358_6_receipt.json`, `diagnostic_38483358_6.tail.txt` and
  `diagnostic_38483358_6_accounting.sacct.txt` under the same v3 log directory.
- The user's instruction to handle the failure authorized a separate c2
  continuation without waiting for disjoint running work. Before any c2
  deployment, claim or submission, the reviewed scope expanded from chunk 0 to
  chunks 0/6. Its archive must preserve and verify all 206 files before moving
  either failed receipt; both computes retain the frozen four/four/eight search
  and all hard gates. The new complete graph uses `compute[0,6]` and three
  full-grid stages, with a 32-original + two-c1 + two-c2 mapping. Active
  prerequisites are original 3 and c1 9/15 plus both new elements; 31 completed
  originals are proven by saved accounting and rechecked at runtime. C1
  failure/cancellation evidence and existing successful work remain unchanged.
- All 113 focused c2 tests passed (65 submission and 48 evidence tests), with
  independent review. All 71 scientific files and c1 operation hashes remain
  unchanged. Requested c2 caps are 75 node-hours and 2,128 CPU-hours, not runtime
  estimates or measured use. The operation-only deployment stopped at the first
  `operate.py` rsync dry-run with a platform 500 response; no file was uploaded
  and no `sbatch` ran. A subsequent read-only connection check also returned
  platform errors. That deployment attempt stopped without uploading or
  submitting; `continuations/c2/deployment.log` preserves its failure evidence.
- Transfer recovered, and read-only checks confirmed the three destination
  operation files were absent before the single actual upload. Operation-only
  deployment completed with all three remote SHA256 values matching the
  manifest and up-to-date post-transfer previews. Frozen scientific files and
  c1 operations were unchanged.
- Submitted once and received scheduler acceptance for the complete c2 chain
  `38490983 -> 38490984[0,6] -> 38490985 -> 38490986 -> 38490987`.
  The immutable receipt is
  `logs/joint_vaccination_transition/v3_refinement/continuations/c2/submissions/submission_20261101T165003Z_58396.json`,
  with SHA256 `c85dcc1c5ec4030a27a9996aea0b8e22540b8f3539ef76545451cba6a21ac247`.
  Receipt, acceptance marker and claim were copied locally with matching
  hashes. The validator's exact `afterok` prerequisites are `38490984_0`,
  `38490984_6`, `38483358_3`, `38489090_9` and `38489090_15`; 31 completed
  original prerequisites retain their `sacct` success records. All new jobs
  were pending in the acceptance snapshot, so scientific acceptance remains
  outstanding. Requested and accepted limits are both 75 node-hours and
  2,128 CPU-hours, not measured consumption. Read-only monitoring continues;
  no mixed original/c1/c2 synchronization entry point is implemented yet.
- C1 element `38489090_15` (v6/R0=5/infections) completed `0:0` at
  2026-11-02 01:18:13 Asia/Shanghai with empty stderr and a valid zero-error
  compute gate; its scientific receipt remains `complete_pending_validation`.
  Independent evidence review passed in
  `logs/joint_vaccination_transition/v3_refinement/continuations/c1/completion_38489090_15_check.json`.
  Saved audits cover all 2,811 shortage cells and 13,917/13,917 starts, with
  zero evaluation failures, maximum local gap `7.079653199237868e-7` and
  direct-neighbor gap zero. The three formerly failing I84/B36, I82/B34 and
  I81/B35 coordinates now have zero saved local/neighbor gaps. Four other
  local gaps exceed the internal `1e-8` diagnostic threshold but remain below
  the unchanged `1e-6` hard gate. Retained 110 unsuccessful optimizer statuses
  and the finite-search warning. This invocation used four propagation, four
  polishing and two rescue rounds, with 749 strong-search targets covered and
  `resume_count=1`. The review checked certificates, source identities and
  hashes; it did not download the 101 new row bundles or rerun numerical
  optimization/full validation.
- This c1 element used 14,308 seconds (3h58m28s), 3.974444 allocated node-hours
  and 127.182222 allocated CPU-hours at 32 CPUs. Its 145-second submit-to-start
  interval includes the archive dependency wait, not only resource queueing.
  The scientific receipt's 36,917.073 cumulative seconds are not this job's
  cost. At that checkpoint, original element 3, c1 element 9 and c2 elements
  0/6 remained running, with c2's three downstream gates pending. Preserved all
  failed/cancelled history, accepted dependencies and the immutable 31-image p1 preview;
  complete scientific acceptance remains pending.
- Original element `38483358_3` (v5/R0=5/cumulative infections) subsequently
  ended `FAILED/1:0` at 2026-11-02 04:20:00 Asia/Shanghai. After all four
  propagation, four polishing and eight rescue rounds, its saved local audit
  still has 12 violations of the unchanged `1e-6` hard gate, with maximum
  scaled gap `1.1464369210871517e-4` at I80%/B60%. The direct-neighbor maximum
  `1.0254168673681785e-4` also exceeds that gate. All 5,201 shortage cells and
  25,830/25,830 distinct starts were covered with zero numerical evaluation
  failures and complete strong-search coverage. Retained 946 unsuccessful
  optimizer statuses, 89 local and four neighbor warnings at the internal
  `1e-8` diagnostic threshold, and the finite-search warning. The terminal
  exception is `local audit retains an improving reoptimized policy`: this is
  insufficient optimization, not a numerical model-evaluation or time/memory
  failure. The receipt's `complete_pending_validation` label is not acceptance.
- Saved the full immutable source receipt and read-only diagnostic in
  [diagnostic_38483358_3_receipt.json](../logs/joint_vaccination_transition/v3_refinement/diagnostic_38483358_3_receipt.json),
  with all 12 coordinates and bindings. Its SHA256 is
  `f13f8a4d1bf284390e9466ab9cc8592d8eee2bcf9783d981fa8670c8a55897be`;
  the source receipt SHA256 is
  `f485c9f97e0b2f2d04ceb635625d6495b651988d0f8a83dbd219b27542a999d9`.
  Accounting and stderr are retained alongside it as
  `diagnostic_38483358_3_accounting.sacct.txt` and
  `diagnostic_38483358_3.err.txt`. The failed job used 59,760 seconds on one
  node with 32 CPUs: 16.6 allocated node-hours and 531.2 allocated CPU-hours,
  separate from earlier attempts. These checks inspect saved certificates;
  they do not rerun independent numerical optimization.
- C2 downstream jobs `38490985`, `38490986` and `38490987` were automatically
  cancelled for dependency failure at 04:20:03, each with zero elapsed time,
  allocated CPUs and nodes. They did not execute independent scientific
  validation, and no `scancel` was issued. At that failure, the effective mapping
  had 32 successful computations (31 originals plus c1 replacement 15), failed
  original 3 and three running replacements: c1 element 9 and c2 elements 0/6.
  Both submitted continuation chains cannot reach acceptance. Preserved their
  immutable mappings, all valid results, checkpoints, failures and active jobs;
  no recovery, claim/submit/repair rerun, scientific change, formal sync or
  replacement plotting was performed. Current work prioritizes independent
  sequential preparation while joint monitoring remains read-only. The p1
  preview stays unchanged and full v3 acceptance remains false.
- Read-only accounting later confirmed c1 replacement 9 (`38489090_9`)
  `COMPLETED/0:0` at 04:46:48 Asia/Shanghai. The effective mapping then had
  33 successful computations, failed original 3 and two running c2 replacements
  0/6. All original/c1/c2 downstream validation and aggregation jobs remain
  cancelled; this compute completion does not establish full scientific
  acceptance or authorize changing the fixed p1 snapshot.
  The independent saved-certificate check
  `logs/joint_vaccination_transition/v3_refinement/continuations/c1/completion_38489090_9_check.json`
  has SHA256 `6a6c78604494a40f04cd4a882bd464ba1bb830434d4d3f4d318714265c97b0f7`.
  It verifies all 2,959 shortage coordinates, 14,648 expected/attempted local
  starts, zero evaluation failures and maximum scaled gap
  `6.467698455692172e-7`, retaining 190 unsuccessful optimizer statuses and two
  soft-gap warnings. The review inspects saved evidence and source bindings;
  it neither pulls new row bytes nor reruns numerical optimization.

## 2026-11-01

### Submit unconditional local refinement of the accepted joint grid

- Preserved the accepted v2 output identity, all 70 scientific source files in a
  hash-checked snapshot, and all 45 temporary images before v3 changes. The new
  `v3_refinement` continues v2 policies in isolated output/log roots and records
  both the direct seed identity and original v1/r1 lineage; historical search
  diagnostics remain attached separately from new improvement accounting.
- Removed the condition that a neighbor must improve the objective before local
  retuning. Every shortage cell now starts local optimization from the incumbent
  and all distinct repaired four-neighbor policies. All cells flagged after
  initial propagation receive two stronger DE searches, followed by propagation
  and at most eight unconditional rescue rounds. Independent full-grid audits
  reoptimize every distinct start, verify attempted versus expected counts,
  reject numerical failures and retain the hard scaled `1e-6` improvement gate.
  No smoothing, continuity penalty or global-optimum claim is introduced.
- Corrected array-parent dependency parsing and the result-sync wrapper's nested
  manifest binding; result/log transfers use one exclusion per invocation for
  compatibility with the installed client. Existing server jobs and frozen v2
  receipts remain untouched. Plotting and analysis select the isolated run and
  enforce its gates before replacing temporary figures.
- All 201 joint-workflow tests passed. Twelve bounded local/audit samples and two
  stronger searches took 170.12 seconds with peak process RSS 190.59 MiB.
  The known I=68%/B=31% and I=85%/B=29% cases improve by more than 0.15 percentage
  points under unconditional local retuning. Whole-grid runtime estimates remain
  extrapolations; deployment, scheduler submission, complete scientific
  acceptance, synchronization and plotting are pending separate verification.
- A full bounded 3 x 3 regression around I=84--86% and B=28--30% completed
  in 241.02 seconds using the production search settings. Every cell improved
  or retained its seed; a fresh distinct-start audit passed with maximum scaled
  improvement `1.656e-7`, below `1e-6`. The I=85%/B=29% burden improves by
  0.164515 percentage points in this coupled grid. This is a local regression,
  not acceptance of the full production grid.

- Guarded deployment, pinned source-snapshot transfer and bounded remote
  verification succeeded with scientific identity
  `a030652cc616db8d27373fc4e761e7e25a2bd3411d694066f5b31df4762db0fd`.
  Submitted and accepted the complete chain `38483357 -> 38483358[0-35] ->
  38483359 -> 38483360 -> 38483361` on the active partition. Compute requests
  are 32 workers, 64 GiB and a 24-hour cap per element, with at most 20 active;
  independent validation requests 24 workers, 64 GiB and a 24-hour cap.
  The 400--3,000 compute CPU-hour and 30--250 independent-validation CPU-hour
  intervals are small-sample extrapolations, not measured accounting. Allocated
  limits are 892 node-hours and 28,284 CPU-hours, with a 76-hour requested
  critical-path upper bound; actual costs will be recorded after completion.
- The complete original submission receipt was copied with an unchanged
  transfer preview and matching remote/local SHA-256. Six additional analysis
  helper tests passed, including Windows spawned-worker handling; v3 comparison
  outputs have their own analysis log root and preserve the earlier v2 report.
- A dedicated `v3` heartbeat continues the accepted chain, gated result-only
  synchronization, local acceptance, 45 temporary plots and numerical analysis.
  No full production v3 result is accepted yet, and existing figures remain v2.
  The current-state guides, README pair, architecture, reproduction, submission
  policy, directory ownership and experiment/analysis/test guides are updated.


- The v6/R0=5/infection element `38483358_15` failed with exit `1:0` after
  24,360 seconds because its independent local audit still finds three scaled
  improvements above `1e-6`: I84%/B36% (`4.355442e-6`), I82%/B34%
  (`3.799194e-6`) and I81%/B35% (`2.686839e-6`). All 2,811 shortage cells
  and 13,917 distinct starts were covered with zero evaluation failures; direct
  neighbor transfer has zero gap, but local reoptimization remains insufficient
  after all four initial, four polishing and eight rescue rounds. Strong search
  covered all 689 flagged cells. The 117 unsuccessful local optimizer statuses
  remain disclosed separately from evaluation failures.
- Preserved the failed receipt (SHA-256
  `4709849521eecab6f4fea7fcefd67b8db34aad601af2d97f6060dbc896af2d21`),
  its 101 row digests and the existing checkpoint; no scientific source,
  parameter, job or result was modified. The receipt's
  `complete_pending_validation` label precedes the hard check and does not mean
  acceptance. An independent code review confirmed that an immediate identical
  retry would recheck this receipt and fail before loading the checkpoint.
  The initial handoff deferred recovery planning while the remaining original
  jobs continued. This failed element consumed
  6.766667 allocated node-hours and 216.533333 allocated CPU-hours according to
  `sacct`; these are measured allocations, not whole-study totals or CPU usage.
  The handoff and README pair record the failed gate; existing figures remain v2.
- Before any `c1` claim or submission, the guard detected a second failed
  original element, `38483358_9`, with exit `1:0` after 32,955 seconds and the
  same still-improvable local-policy hard gate. The guard stopped preparation
  before `sbatch`, and the remote continuation claim remained absent. At this
  check, 31 original elements had completed, 3 remained running (0, 3 and 6),
  and 2 had failed (9 and 15). Element 9 consumed 9.154167 allocated node-hours
  and 292.933333 allocated CPU-hours, separately from element 15's measured
  6.766667 node-hours and 216.533333 CPU-hours.
- Prepared an explicit same-fingerprint `c1` continuation for both failed
  elements after confirming disjoint chunk ownership. It need not wait for
  unrelated running chunks: a bounded archive/replay stage preserves 202
  original row bundles, two checkpoints and two failed receipts, totaling 206
  hashed evidence files, then isolates the active failed receipts so unchanged
  compute code can enter checkpoint loading.
  The original guarded deployment and preflight remain the scientific basis;
  only independently hashed operational sidecars are deployed, without
  changing frozen source/parameters or bypassing the full-tree queue guard.
- The planned continuation graph contains archive, sparse `compute[9,15]`, full
  cell validation, aggregation and final validation. The validator additionally
  depends on all 34 original non-replaced elements. The original failures and
  submission claim stay intact, while a separate claim and explicit effective
  mapping record both replacements. Each search remains one additional bounded
  four/four/eight invocation with the unchanged `1e-6` gate and retained prior
  diagnostics; success is not guaranteed. The frozen ordinary synchronizer cannot
  accept the mixed mapping; a separate fully checked acceptance/sync entry point
  remains required before result transfer or plotting.
- The continuation's requested caps are one hour for archive, 24 hours for each
  of two compute elements, 24 hours for independent validation, and one hour each
  for aggregation and final validation: 75 allocated node-hours and 2,128
  allocated CPU-hours at the requested shapes. These are requested upper limits,
  not runtime estimates or measured use; original failed-job costs remain separate.
- The first `c1` submission created archive `38488991` and sparse compute
  `38488992[9,15]`, then validator submission failed with `Job dependency problem`.
  A successful old element (`38483358_1`) had expired from the controller's
  `scontrol` records while remaining `COMPLETED/0:0` in `sacct`. No complete-chain
  acceptance marker was created. Archive `38488991` failed safely before any
  scientific stage claim, evidence ledger or backup was created; the compute
  elements were automatically cancelled by the scheduler. No job was cancelled
  by the agent and original scientific work remained unchanged. This archive
  spent 133 seconds at an allocation of 16 CPUs: 0.036944 node-hours and
  0.591111 CPU-hours. The cancelled compute elements have zero elapsed time.
- Prepared a separate `repair_submission.py` and exclusive repair claim,
  preserving the partial submission's exact claim/receipt bytes, job IDs and
  all three frozen operation files. The complete replacement chain will use
  scheduler dependencies on both new elements and every still-live old
  prerequisite; saved exact `sacct` success records satisfy already-completed
  originals, with all 34 rechecked at runtime. No failed or unfinished
  prerequisite is waived; the runtime gate still requires every original
  non-replaced element to succeed.
- Submitted and received scheduler acceptance for the complete repaired chain
  `38489089 -> 38489090[9,15] -> 38489091 -> 38489092 -> 38489093`.
  The accepted receipt is
  `logs/joint_vaccination_transition/v3_refinement/continuations/c1/submissions/repair_20261101T131719Z_95935.json`.
  Its acceptance snapshot shows every new job pending. Validator dependencies
  include both replacements and still-running original elements 0, 3 and 6;
  the other 31 original success records are retained. All 61 focused
  continuation tests passed (44 dual-chunk and 17 submission-repair tests),
  followed by independent review. All 71 scientific files and three frozen
  operation files retain their hashes. Original science failures and the
  partial archive failure/cancelled array remain separate history and costs.
  Remote completion, scientific acceptance, a dedicated mixed-job sync sidecar,
  plotting and analysis are still pending.

### Complete final-policy propagation to address allocation-search gaps

- A targeted strict replay of the v6, R0=5 infection grid established genuine
  search omissions: at initial intensity 83%, policies from adjacent final
  rows lower cumulative infections by 0.133774 percentage points at B=40%
  and 0.273360 points at B=43%, with no feasibility repair.
- The previous refinement consumed immutable raw neighbors across initial
  intensity, so later improvements in adjacent final rows could not propagate.
  Prepared an isolated `v2_refinement` scientific workflow to start from
  accepted final policies, propagate in both grid directions across multiple
  passes, and target remaining difficult cells with stronger bounded searches.
  Strict incumbent retention and independent neighbor audits replace visual
  smoothness as evidence of improvement. Original data and identities remain
  preserved; no smoothing or continuity penalty is applied to allocations.
- Added a separate temporary-plot wrapper with hard provenance gates, original
  temporary-image hashes and curated-image preservation. Submission, complete
  validation, synchronization and updated rendering remain separate completion
  milestones and are recorded only when achieved.
- Bounded the refinement cycle to 12 propagation and eight polishing rounds,
  at most 24 stronger-search anchors per combination with a preference for
  three-cell spatial separation, and up to 128 strict-neighbor-only rescue
  rounds when the remaining scaled gap exceeds `1e-6`. Rescue adds no DE or
  local search, and the independent hard acceptance threshold is unchanged.
  Restarts preserve policies, per-cell diagnostics, elapsed work and invocation
  history while using a fresh bounded cycle; all attempts remain in accounting.
- A 3 x 4 v6/R0=5 serial benchmark with two stronger-search anchors, each using
  two 320-iteration DE searches, took 72.327 seconds, peaked at 100.6 MiB and
  ended with zero neighbor gap. This is a small measured benchmark, not a full
  grid result. Planned production requests are 16 workers, 64 GiB and an
  eight-hour compute limit per element; 10--150 CPU-hours is a rough
  extrapolation pending actual scheduler accounting.
- All 148 joint-workflow tests passed. Froze scientific identity
  `bdd021b6e56d6ea1acccd86c6e4705270bee6a4e8729745e2be11d31919d4589`,
  completed guarded deployment and verified the identical remote fingerprint.
  Preserved all 45 original temporary images in a separate comparison folder;
  all 35 recorded curated-image hashes remained unchanged.
- Submitted the complete chain `38480726 -> 38480727[0-35] -> 38480728 ->
  38480729 -> 38480730` on `v6_384`, with at most 20 concurrent compute
  elements. The submitted limits correspond to 294 allocated node-hours,
  4,716 CPU-hours and a 22-hour requested critical-path upper bound; these
  are allocation limits, not predictions of actual consumption.
- The launcher's acceptance parser rejected SLURM's valid
  `afterok:38480727_*(unfulfilled)` array-parent notation after all jobs had
  been submitted. Independently audited all 40 saved acceptance records,
  including exact IDs, dependencies, working directory and resources. Kept
  the original failed acceptance receipt and claim bytes, wrote a separate
  acceptance-review receipt with hashes, and atomically repointed the mutable
  claim. No scientific code, manifests, original receipts or jobs changed.
  Scheduler completion and all scientific gates remain mandatory.
- The complete 40-allocation chain subsequently finished with `COMPLETED/0:0`;
  all stderr files were empty. Adoption, preflight, full-cell and aggregate
  gates covered 3,636 rows and 367,236 cells with zero hard errors. Independent
  neighbor replay reported zero scaled improvement gap, zero replay error and
  maximum equation residual `5.002e-13`. Historical search warnings and 2,008
  cells with refinement warnings remain explicit; no global optimum is claimed.
- Scheduler accounting for this refinement alone records 70 minutes 55 seconds
  of scientific critical-path work, 8 minutes 37 seconds of downstream
  validation/aggregation, 6.4017 allocated node-hours and 103.2156 allocated
  CPU-hours. Actual allocation, including 16 CPUs for each final serial stage,
  replaces requested-resource assumptions. Stage gaps and recorded Eligible
  times are distinguished in the accounting receipt.
- Before any result pull, the original synchronization dry-run exposed a client
  compatibility issue: repeated scalar `papp_cloud rsync --exclude` arguments
  retained only the last rule and listed runtime directories. Preserved the
  frozen script and scientific identity; an explicitly hashed operational copy
  in the run's local `sync/` log subtree uses one exclusion per transfer and
  rejects a remote sync-receipt subtree. Every scheduler, source, scientific
  and local check-only gate remains unchanged; corrected preview and local
  acceptance are separate recorded milestones.
- Corrected transfer completed in 200.80 seconds after an 11.29-second preview;
  local check-only validation passed in 50.77 seconds. All 367,236 coordinates
  are nonworsening relative to the pinned seed; 9,766 improve by more than
  `1e-12` per capita. The diagnosed v6/R0=5/I=83% cells improve from 28.41433%
  to 28.10565% at B=40% and from 25.70025% to 25.21995% at B=43%.
- Replaced all 45 temporary images: 36 six-panel images at 3024x1920 pixels
  and nine overviews at 3360x1032. Independent QA verified their hashes and
  representative layouts, all 45 archived originals and all 35 curated figures;
  no runtime/checkpoint trees were downloaded. The scientific comparison
  helper records full-grid and per-combination results, unsmoothed adjacency
  differences and warning types in the analysis log's `numerical_summary.json`.
  In the focus vaccine-allocation panel, adjacent jumps above five percentage
  points fall from 25 to zero, while smaller and NPI-allocation jumps remain.
  Numerical acceptance does not establish unique, continuous or globally
  optimal allocations.
- Follow-up inspection of remaining patches found an optimization blind spot:
  local refinement was conditional on a directly transplanted neighbor already
  improving the objective. In six v6/R0=5 infection cells, all direct-neighbor
  candidates are worse, but unconditional local searches from the incumbent
  and four repaired neighbors find additional feasible improvements. At
  I=68%, B=31%, infection burden falls from 37.06216% to 36.90547%; at I=85%,
  B=29%, it falls from 39.02254% to 38.86498%. All 30 local runs report success,
  and independent strict replay confirms feasibility and recorded burdens.
  The focused diagnostic takes 31.62 seconds and is saved as
  `analysis_pipeline/logs/joint_vaccination_transition/v2_refinement/remaining_patch_diagnostic.json`.
  This diagnoses remaining search omissions despite the valid finite-neighbor
  certificate; it does not replace production rows or plots. Future search
  must test locally retuned alternate policies even when direct transfer is
  worse; remaining patches are not established equivalent optima.

### Recover joint-grid validation without repeating successful computation

- All 36 `v1_recovery1` compute elements completed with exit `0:0`.
  Cell validation `38478775` failed with 94 source-state errors and one
  resulting count error; dependent aggregation jobs were cancelled by the
  scheduler. At that stage the hard gate remained closed, and no results were
  accepted or plotted before the separate revision below passed.
- Bounded replay located subtraction roundoff in the validator's minimum-vaccine
  susceptibility, ranging from about `-4.44e-16` to `-2.78e-17` across all 94
  rejected source rows. Three saved v5/v6/v7 samples passed all 101 budgets and
  all three method replays; this does not replace full-grid validation.
- Preserved the failed receipt, terminal accounting and diagnostic evidence.
  Backed up the original validator against the generation manifest and locally
  switched source RT verification to the existing pre-vaccination helper.
  Forty-three focused tests passed, including acceptance of boundary roundoff
  and continued rejection of substantive over-allocation and incorrect RT
  certificates. Original manifests, row bytes, and all successful compute jobs
  remain intact.
- Implemented an explicit `r1` validation revision with a separate immutable
  provenance ledger, output subtree and three-job validation/aggregation chain.
  The ledger binds the original generation, four audited old/new code files,
  new execution files, and unchanged prepared/preflight/adoption/failed-gate
  artifacts. Synchronization and temporary plotting verify both identities.
- Integration verification passed 108 tests; 14 targeted tests additionally
  verified the handling of historical jobs purged from the live scheduler.
  Successful historical computation is verified through `sacct`; only the new
  aggregate and final-validation jobs depend on current retry job IDs.
  Independent review found no outstanding blocking issues. Guarded deployment
  completed before preparing the revision and submitting its separate chain.
- Froze revision `36d4a60d7b1a7cd263395e4a83871a62b6eca524fb511b41b9811adc38ac5bae`
  after matching 62 execution files, 18 scientific inputs, four original code
  snapshots and the preserved generation artifacts. The scheduler accepted
  `38480491 -> 38480492 -> 38480493` for revised cell validation, aggregation,
  and aggregate validation, with the verified dependencies and resources.
  All three revised jobs subsequently completed with exit `0:0`; the required
  preflight, 36 compute elements and three revised stages passed scheduler
  verification, with all 40 required stderr files empty.
- Completed full validation and result-only synchronization: all 3,636 rows and
  367,236 coordinates passed with zero hard errors, exact burden replay and a
  maximum final-size equation residual of `5.002e-13`. Both generation and
  revision identities were verified remotely and locally; original generation
  records, adopted row bytes and failed gate evidence remain unchanged.
- Rendered and checked 36 six-panel figures at 3024 x 1920 pixels and nine
  overviews at 3360 x 1032 pixels under
  `figures/tmp/joint_vaccination_transition_v1/`. Representative layouts passed
  visual review, and all 35 original curated-image hashes remained unchanged.
- Compared joint, sequential and vaccine-only results within the 75,748
  positive-budget vaccine-shortage coordinates. Allocation direction depends
  on the objective, while transitional screening predominantly favors
  lower-contact groups. Search warnings remain in 74,105 shortage coordinates
  and independent-search disagreement in 24,530; numerical validity does not
  establish global optimality or minimum resource use.
- Recorded measured accounting for the original attempt, isolated recovery and
  validation revision: 51.490833 allocated node-hours and 2123.866111 allocated
  CPU-hours including failures. Result transfer took 375.21 seconds, local hard
  validation 60.98 seconds and rendering 22.22 seconds. Detailed results,
  verification and timing records are linked from
  `logs/joint_vaccination_transition/v1_recovery1/validation_revisions/r1/completion.json`.
- Marked the original, recovery and revision handoffs complete and deleted only
  the dedicated `npi` heartbeat after end-to-end verification. Other automations
  were left unchanged.

## 2026-10-31

### Prepare the full limited-vaccine and transitional-screening joint grid

- Final completion and verification are recorded in the 2026-11-01 entry above.
- Added an independent `joint_vaccination_transition/v1` server study for
  v5/v6/v7, R0=2/5/8/11, and cumulative infections/deaths/YLL. Both initial
  screening intensity and vaccine budget have 101 values from 0 to 1,
  giving 36 combinations, 3,636 initial-state rows and 367,236 coordinates.
  Each objective uses its own validated saved initial suppression policy.
- Joint search separates population-weighted vaccine constraints from risk-
  weighted objectives and retains vaccinated protected mass through both
  later phases. Verified sufficient-vaccine states attain the existing burden
  without further NPI; infeasible thresholds cannot trigger that shortcut.
- Added stronger independent and local searches, low-strength/threshold
  candidates, budget continuation, and immutable neighboring-row refinement.
  Finite-search comparisons and iteration/agreement warnings remain explicit;
  global optimality and a minimum-resource secondary optimum are not claimed.
- Added atomic row bundles, a five-stage scheduler graph, guarded source
  deployment, duplicate-submission protection, result-only synchronization,
  and temporary diagnostics. All original formal outputs and curated figures
  remain separate. This entry records preparation; scheduler submission,
  validation, synchronization and image completion are recorded when achieved.
- Passed 48 focused evaluator, objective/budget, row/aggregate and scheduler
  safety tests before deployment. Three actual non-analytic benchmarks took
  31.80, 36.26 and 12.37 seconds of scientific work; independent strict replay
  errors were zero and the maximum final-size equation residual was `1.67e-16`.
  Local extrapolation is approximately 700--1,700 CPU-hours including additional
  refinement; this is not measured server usage. All benchmark optimization
  limits and remaining search disagreement are recorded explicitly.
- Added a submission-time expected-manifest gate that rejects a remote/local
  source mismatch before any claim, manifest write or scheduler submission.
  The tested scientific configuration is frozen for the complete run.
- Deployed and submitted the complete graph on the authorized server:
  preflight `38477679` -> compute array `38477680[0-35]` -> cell validation
  `38477681` -> aggregate `38477682` -> aggregate validation `38477683`.
  Every dependency and workdir was accepted. The launcher misreported acceptance
  because Slurm rounded the preflight allocation from one requested CPU to two;
  accounting confirmed `COMPLETED/0:0`, and the array proceeded normally. The
  original receipt is preserved; `submission_handoff.json` records the diagnosed
  successful handoff. No jobs were cancelled or duplicated, and no fingerprinted
  code was changed during execution. Manifest:
  `1908428d4407c38af96bc18634b00dec01f461d9388db59ba46d827e3efe9279`.
- Remote preflight passed with zero errors and the expected 289,285 analytical,
  2,203 zero-budget and 75,748 joint-search coordinates. All 36 elements started;
  end-to-end completion remains pending compute, hard validation, synchronization
  and temporary rendering. Original 35 curated-image hashes remain unchanged.
- Enabled the dedicated ten-minute heartbeat `npi` for validated result-only
  synchronization, temporary rendering and final accounting. It stops after
  end-to-end completion and leaves the existing paused code-sync automation
  unchanged.
- The subsequent compute check identified failures in array elements 19, 27
  and 29 at the same vaccine-boundary susceptibility calculation. Bounded
  reproduction with actual initial-policy states found subtraction residuals
  of approximately `-2.17e-19` to `-3.47e-18` at valid vaccine upper bounds;
  the existing pre-vaccination state function handles these rounding values,
  but the screening-threshold candidate path bypasses that function. Scientific
  sources remain frozen while sibling jobs run, and all saved atomic results
  and checkpoints are retained. The handoff records recovery pending terminal
  original jobs; a separately fingerprinted correction and explicit result-reuse
  provenance are required before subsequent validation and synchronization.
- A separate raw-computation failure in array element 3 was confirmed as
  memory exhaustion at the 64-GiB allocation with 48 workers. Existing
  atomic results remain intact; recovery must include bounded worker-memory
  measurements and cache-lifetime review before resource sizing and retry.
  This is distinct from the vaccine-boundary rounding failure, and neither
  failure has been treated as successful scientific completion.
- The original array ended with 27 successful elements, seven vaccine-boundary
  failures and two memory-exhaustion failures; the scheduler automatically
  cancelled its impossible downstream dependencies. No jobs were manually
  cancelled. Preserved all 57 original scientific source files against the
  original manifest and started an isolated `v1_recovery1` recovery with explicit
  adopted-result provenance and independent hard gates.
- Corrected the screening-onset subtraction through the existing vaccination
  state helper and released completed per-cell evaluation caches. Twenty-one
  focused tests passed. Eight representative old/new repeated-cell runs produced
  identical scientific hashes and 14,006 evaluations each. Deliberately delayed
  cyclic collection retained 28,012 old cached evaluations versus zero after
  cleanup; peak process RSS was about 110 versus 97 MiB. This verifies cache
  release, not the full cause or size of the remote memory failure. Recovery
  resource requests provide additional per-worker memory headroom; acceptance,
  validation and end-to-end completion remain pending.
- Completed recovery integration with byte-preserving audited adoption,
  checkpoint lineage, isolated deployment/sync/plot configuration, scheduler
  allocation accounting, and rejection of nested write-path aliases. All 84
  focused scientific, recovery, submission, plotting-provenance and pilot tests
  passed. Verified all 57 preserved original source hashes and all 35 curated
  figure hashes before recovery deployment. The new complete dependency chain
  and its later validation remain distinct from the unsuccessful original run.
- Completed guarded recovery deployment and verified the original manifest plus
  all 57 preserved source files on the server. Submitted recovery preflight
  `38478773` -> compute array `38478774[0-35]` -> cell validation `38478775`
  -> aggregate `38478776` -> aggregate validation `38478777`, with manifest
  `faa2e4329692e9493e395206c1bb8a45f08014168caf8f79a6c08211ae639aac`.
  The acceptance parser rejected Slurm's whole-array dependency spelling
  `38478774_*`; independent review confirmed all 40 records and dependency edges.
  Preserved the original receipt and claim bytes, wrote a separately audited
  acceptance receipt, and repointed only its claim index. No jobs were cancelled
  or duplicated and no frozen scientific code changed. Recovery preflight was
  running at handoff; scientific validation, result synchronization and plotting
  remain pending. Requested limits are 22 critical-path hours, 294 allocation
  node-hours and 7,020 CPU-hours, not measured execution costs.

### Add a local limited-vaccine and transitional-screening pilot

- Added a separate 35-cell exploratory benchmark at `R0=3`, scanning initial
  screening totals from 10% to 50% and vaccine coverage-equivalent budgets
  from 0% to 60%, both in 10-percentage-point steps. Initial v6 policies and
  their terminal states remain fixed; subsequent eight-age vaccination and
  four-band screening jointly target eventual cumulative infections.
- Preserved vaccine-protected mass explicitly through the transition and
  complete-withdrawal phases. Vaccine use is bounded above by the available
  budget. A verified sufficient-vaccine policy with zero transition attains
  the initial cumulative burden; insufficient-supply cells use bounded
  differential evolution, multi-start local refinement, structural candidates,
  and neighboring-policy checks. Separate vaccination-only and sequential
  designs provide numerical comparators, not certified global baselines.
- Kept scientific data and timing/validation records under the exploration
  output/log roots at `joint_vaccination_transition_pilot/v1/`. The diagnostic
  plotter owns `figures/tmp/joint_vaccination_transition_pilot.png` and its
  analysis receipt. The pilot does not alter formal results, model code, or
  curated images, and does not submit a server job. No global-optimality or
  minimum-resource secondary-selection guarantee is claimed.
- Passed 13 focused evaluator tests in 0.88 seconds, including independent
  scalar terminal solutions, preserved vaccine-protected mass, and existing
  zero-vaccine/zero-transition equivalence. The JUnit record is
  `tests/logs/joint_vaccination_transition_pilot.xml`; these are evaluator
  correctness checks, not a proof of optimization quality.
- Completed all 35 cells locally with four workers in 137.15 seconds including
  validation: 28.70 seconds preparation, 64.41 seconds parallel forward search,
  42.11 seconds neighboring-policy repair, and 1.93 seconds validation. The
  grid contains 12 positive-budget joint-search cells, four zero-budget
  transition searches, and 19 verified sufficient-supply cells. Joint-search
  cell elapsed times including repairs ranged from 11.74 to 19.33 seconds,
  with a median of 15.67 seconds; summed cell work is not parallel wall time.
- Strict replay of all 35 saved policies passed with zero recorded terminal
  discrepancy. Budget feasibility, cumulative-state bounds, incumbent
  dominance, and non-increasing final burden with increasing available budget
  passed. Original source hashes and all 35 curated PNG hashes were unchanged.
  The maximum reduction relative to the pilot's finite-search sequential
  comparator was 0.863 percentage points at initial intensity 40% and vaccine
  budget 10%; this is not a certified advantage over a globally optimized
  sequential design. The run receipt is
  `exploration_pipeline/logs/joint_vaccination_transition_pilot/v1/validation.json`.
- Independent review of all 35 cells passed with a maximum fixed-point
  equation residual of `1.67e-16`; `--check-only` also passed. The review checks
  protected-mass accounting, all displayed metrics, budget monotonicity,
  source minimum-vaccination feasibility, and the nontrivial terminal branch.
  Its record is the exploration log's `review.json`.
- All 24 DE runs reached the 40-generation limit; 18 joint and 11 screening
  SLSQP calls also reached their iteration limit. There were no reported
  terminal-evaluation failures. The timings and allocations therefore describe
  a bounded-search pilot, not fully converged optimal policies.
- Rendered and inspected the 3780-by-2400-pixel six-panel temporary figure.
  The receipt at
  `analysis_pipeline/logs/joint_vaccination_transition_pilot/validation.json`
  confirms all 35 curated PNGs remained unchanged. The panel comparing
  sequential design explicitly concerns the pilot's finite-search comparator;
  no full-resolution experiment or formal-result promotion was performed.

### Diagnose and refine transitional-screening search near the withdrawal threshold

- Added a separate local exploratory refinement for 1,766 v6
  cumulative-infection cells with initial `1 < R_eff^post <= 1.6`, covering
  all 837 saved supercritical zero-transition policies. Initial policies and
  vaccine results remained fixed; the diagnostic stage preserved formal data
  and curated images.
- Added low-intensity allocation-ray samples and bracketed threshold
  candidates before four-start SLSQP refinement. The saved incumbent remains
  eligible and full third-stage cumulative burden is strictly evaluated;
  threshold equality is not imposed and global optimality is not certified.
- Added fingerprinted atomic checkpoints and comparison/slice plot commands.
  Scientific diagnostics belong under the exploration output/log roots;
  temporary images belong under `figures/tmp/`, with rendering receipts under
  `analysis_pipeline/logs/screening_transition_refinement/`.
- The eight-cell local pilot completed in about seven seconds, with a median
  cell time of about 1.8 seconds. These measurements support a local parallel
  band run without submitting a server job.
- Completed all 1,766 cells locally with eight workers in 674.80 seconds
  (11.25 minutes); the median cell time was 2.66 seconds. A total of 839 cells
  improved by more than 0.01 percentage points. The maximum improvement was
  15.21 percentage points at `R0=1.3`, initial intensity `0.56`, reducing final
  infections from 30.22% to 15.01% of the population.
- Rendered the 3600-by-1260-pixel comparison and 3240-by-1890-pixel slice
  figures. The prominent threshold-adjacent valley and spikes largely
  disappeared; shallow variation remains and the diagnostic does not certify
  global optimality. Source artifacts and all 35 curated PNG hashes remained
  unchanged during this diagnostic stage; refinement and rendering receipts
  record the checks.
- Independently checked all 1,766 policy bounds, age-state ordering, weighted
  burdens, and reopened reproduction numbers. Five representative final-state
  replays reproduced the stored values exactly; three pilot policies retained
  their best values after 32 additional independently seeded random directions.
  These checks are recorded in the exploration log's `review.json` and
  `extra_direction_review.json`.
- Promoted the completed refinement into the validated companion
  `outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/`, retaining
  byte-exact source curves and 1,766 cell checkpoints, a canonical buffer-only
  `summary.csv` patch, metadata, and validation. The matching root log tree
  stores source validation and independent reviews. Promotion and independent
  `--check-only` validation passed without rerunning optimization or changing
  the original v6 aggregate, shards, or receipts.
- The focused cumulative loader now applies the companion by default;
  historical comparisons explicitly opt out. Initial/vaccine policies, other
  objectives, and outside-band cells remain unchanged. Death/YLL outcomes are
  evaluated for the refined cumulative-infection policies, not newly optimized
  policies. Original search-consensus flags are not carried over, and no
  minimum-resource tie-break or global optimum is claimed.
- Redrew the transition final-size heatmap, transition-intensity/contact-
  preference pair, and `R0=3` transitional allocation slice in the formal
  cumulative figure directory, preserving their 1512-by-1200,
  2880-by-1200, and 1344-by-1152-pixel canvases. Visual inspection found no
  clipping; remaining local allocation/intensity jumps were not smoothed.
  The promotion rendering receipt at
  `analysis_pipeline/logs/screening_transition_refinement_promotion/validation.json`
  confirms exactly these three PNGs changed, the other 32 PNGs and four
  original aggregate files remained byte-identical, all initial/vaccine fields
  were retained, and the 8,435 cumulative cells outside the patch were unchanged.
  Manual figure composites and manuscript copies were not overwritten.

## 2026-10-28

### Use absolute high-contact preference in curated plots and regroup penalty comparisons

- Defined the curated `High-contact preference (%)` as
  `100 * sum(population share * baseline contact rate * allocation) / sum(population share * baseline contact rate)`.
  The metric retains absolute intervention strength: a uniform allocation `u`
  gives `100*u`. It replaces the signed allocation difference in the curated
  heatmaps, resource slices, and free-screening comparison plots.
- Preserved the old signed helper for active temporary diagnostics under
  `figures/tmp/`; those artifacts and the manuscript text are outside this
  change. Saved optimization results are read without rerunning experiments.
- Regrouped `screening_penalty_v6_c_final_states.png` by penalty objective,
  comparing the 1%, 2%, and 5% post-withdrawal loss caps with the unpenalized
  baseline within each panel. Added
  `screening_penalty_v6_c_high_contact_preference.png` with the same objective
  panels and loss-cap comparisons across R0.
- Updated eight existing PNGs (seven metric views and the penalty final-state
  figure) and added one penalty high-contact-preference figure. All existing
  dimensions and DPI are unchanged; 26 unrelated PNGs and all 1,380 checked
  source-result files retain their hashes. The new figure is 5184 by 1800
  pixels at 720 DPI, showing R0=1.1--11; final-state curves retain R0=1--11.
- Checked five plotting scripts for syntax and verified the metric against
  zero, full, uniform, and two-group cases plus all 30,603 saved initial,
  transitional, and vaccination allocation rows. Independent formulas agree
  to within `4.263e-14` percentage points. Images were visually inspected.
  Verification records are
  `analysis_pipeline/logs/high_contact_preference_20261028/verification.json`
  and `analysis_pipeline/logs/high_contact_preference_20261028/penalty_verification.json`.
- Renamed the displayed metric to `High-contact targeting (%)` in the eight
  curated metric figures and current documentation. This is a terminology-only
  update: the contact-weighted mean still includes all age groups, with no
  high-contact-only subset or threshold. Existing filenames, entry points,
  source data, and the temporary-diagnostic definitions are retained.
- Verified the eight renamed metric images at unchanged dimensions and DPI;
  all 27 other curated PNGs and 1,380 source-result files retain their hashes.
  Five plotting scripts pass syntax checks, and representative heatmaps,
  resource slices, compact curves, and penalty panels pass visual review.
  The receipt is
  `analysis_pipeline/logs/high_contact_targeting_20261028/verification.json`.
- Subsequently restricted `High-contact targeting (%)` to baseline model age
  groups with contact rates strictly above the population-weighted mean:
  `100 * sum_H(rho * chi * eta) / sum_H(rho * chi)`.
  Screening and vaccination now use the same eight-model-age selection;
  four screening intensities expand with `[0, 0, 1, 1, 2, 2, 3, 3]` before
  calculation. The matched United States reciprocal input selects ages 10--49
  at a mean contact rate of approximately 12.7551. Increasing intensity only
  in excluded model ages cannot increase this metric. The zero, full, and
  uniform-intensity reference values remain 0, 100, and `100*u`.
- This formula revision retains the eight curated figure filenames, the
  existing display name, and the separate signed metric used by temporary
  diagnostics. It changes the plotted allocation statistic, not the saved
  optimization results or epidemic model.
- Verified all eight regenerated metric PNGs at their original dimensions and
  DPI; the other 27 curated PNGs and 1,380 source-result files retain their
  hashes. Independent calculations agree within `2.843e-14` percentage points
  across 30,603 initial/transitional/vaccination allocations, 202 free-screening
  allocations, and 1,010 penalty points. Reference values, excluded-group
  invariance, proportional scaling, monotonicity, strict threshold selection,
  empty-set errors, and NaN handling pass checks, as do five script syntax
  checks. Visual review passed after moving the full-size free-screening
  legend and outlining high-contact heatmap thresholds for contrast. Records:
  `analysis_pipeline/logs/high_contact_targeting_groups_20261028/verification.json`,
  `analysis_pipeline/logs/high_contact_targeting_groups_20261028/formula_validation.json`,
  and `analysis_pipeline/logs/high_contact_targeting_groups_20261028/penalty_verification.json`.

- Restored all eight curated allocation-statistic figures to the original
  `Contact preference (pp)` at the user's request. The shared `_targeting_excess`
  formula is `100 * (sum(rho * chi * eta) / sum(rho * chi) - sum(rho * eta))`
  over all groups, without the above-mean-contact filter. Screening uses the
  four policy bands and population-weighted band contacts; vaccination uses
  eight model ages. The metric retains sign, scales with proportional intensity
  changes, and vanishes for uniform allocation. Curated heatmaps return to a
  zero-centred diverging scale and curve panels to signed axes. Existing image
  filenames, dimensions, source results, and the penalty-objective panel layout
  are retained.
- Verified the restored eight PNGs at unchanged dimensions and DPI, with the
  other 27 curated PNGs and all 1,380 checked source files byte-identical. All
  preference axes and diverging heatmap scales span -15 to 15 pp; curves mark
  zero. Independent formula checks cover 30,603 initial/transitional/vaccination
  allocations, 202 free-screening allocations, and 1,010 penalty points, with
  errors below `3.198e-14` pp after the original `1e-10` pp numerical-zero rule.
  Five plotting scripts pass syntax checks and all affected figures pass visual
  review; resource-slice labels retain two lines to avoid clipping. Records are
  `analysis_pipeline/logs/contact_preference_restore_20261028/verification.json`,
  `analysis_pipeline/logs/contact_preference_restore_20261028/formula_validation.json`,
  `analysis_pipeline/logs/contact_preference_restore_20261028/free_verification.json`,
  and `analysis_pipeline/logs/contact_preference_restore_20261028/penalty_verification.json`.

### Trial exponential intensity weighting in contact preference

- Added a separate temporary diagnostic comparing original contact preference
  with the weighted-mean difference after substituting `exp(x)` for raw
  screening intensity `x` in `[0,1]`. The equivalent `expm1(x)` implementation
  removes the cancelling constant; the new quantity is a scaled contrast,
  not an original-intensity percentage-point measure.
- Reused validated v6 free-screening and terminal penalty-sweep strategies: the
  matched-total on-intervention comparator, post-withdrawal optimum, and
  minimum-total penalties at 1%, 2%, and 5% loss caps. The trial changes no
  epidemic model, saved policy, or curated metric.
- The entry point is
  `analysis_pipeline/script_tmp/plot_contact_preference_exponential.py`;
  the diagnostic figure is
  `figures/tmp/contact_preference_exponential_comparison.png`, with derived
  curves under `analysis_pipeline/outputs/contact_preference_exponential/`
  and validation under `analysis_pipeline/logs/contact_preference_exponential/`.
- Verified all 505 saved policy points against an independent exponential
  formula (maximum difference `3.020e-14` scaled units), uniform-zero behavior,
  common-increment scaling, and normalization equivalence. No sign changes
  occurred relative to the original metric in these saved policies.
  At R0=11, the minimum-total 2% and 5% loss-cap indices relative to the
  on-intervention comparator fall from approximately 0.675 and 0.539 to
  0.595 and 0.450 under the exponential transform. This is a diagnostic
  comparison, not a change to the epidemiological objectives.
- Rendered and visually checked the 2400-by-1080-pixel figure at 300 DPI.
  All 35 curated PNGs and 1,380 source-result files retain their hashes;
  the source's `valid_with_warnings` status and 4,356 warnings are retained.
  The verification receipt is
  `analysis_pipeline/logs/contact_preference_exponential/validation.json`.

### Trial the linear contact-weighted term without subtraction

- Added `analysis_pipeline/script_tmp/plot_contact_weighted_intensity.py` to
  compare original contact preference with `A = 100 * sum(rho*c*p)/sum(rho*c)`
  over all four screening groups. The trial uses raw intensity without an
  exponential transform or population-average subtraction. `A` is absolute
  contact-weighted intensity (%), equal to population-average intensity (%)
  plus original contact preference (pp).
- Reused the same five saved v6 strategies over 101 R0 values; no optimization
  is rerun or formal metric replaced. The comparison figure is
  `figures/tmp/contact_weighted_intensity_comparison.png`, derived curves are
  under `analysis_pipeline/outputs/contact_weighted_intensity/`, and validation
  is under `analysis_pipeline/logs/contact_weighted_intensity/`.
- Verified all 505 policy points against the first-term identity, with maximum
  error `2.93e-14` percentage points, and rendered the 2400-by-1080-pixel
  comparison. All 35 curated PNGs and 1,380 checked source-result files retain
  their hashes; `validation.json` and `review.json` record the checks.

## 2026-10-27

### Add temporary panels for the post-withdrawal-optimized screening strategy

- Added a result-only temporary plotter for the validated v6 second-opt
  `cumulative_infections` results. The paired on-intervention and
  post-withdrawal endpoints refer to the same post-withdrawal-optimized
  strategy, accompanied by contact-weighted minus population-weighted
  screening allocation in percentage points.
- Reused the curated cumulative panels' layout and fonts for two diagnostics
  under `figures/tmp/`, with a render receipt under
  `analysis_pipeline/logs/screening_v6_post_withdrawal_panels/`. The source's
  `valid_with_warnings` status is retained; no optimization or dynamics is
  rerun and formal results and curated images are preserved.
- Added an optional critical-band tolerance to the shared renderer, with zero
  as the default to preserve existing figure behavior. These diagnostics mark
  `abs(R_eff_post - 1) <= 1e-6` with hatching and an explicit footnote instead
  of tracing numerical noise near one; 3,579 saved cells lie in this band.
- Rendered and visually checked the 2880×1200 and 1512×1200 images at 720 DPI.
  Verified all 10,201 cumulative-infections cells, including 7,244 with
  consensus and 2,957 with unresolved consensus. The maximum age-aggregation
  versus summary difference is `4.263e-14` percentage points; the original
  search warnings remain visible and do not certify global optimality.
- Independently verified unchanged hashes for all nine curated PNGs and four
  source result files, matching dimensions against both reference images,
  and successful syntax checks for both plotting scripts. The final receipt
  is `analysis_pipeline/logs/screening_v6_post_withdrawal_panels/verification.json`.

## 2026-10-26

### Fix the age-contact-scale example withdrawal at day 210

- Set the existing `R0=2, s=0.6` eight-age example to withdraw NPI exactly on
  day 210 instead of selecting the day from the near-terminal NPI-on state.
  Baseline contacts are restored while retaining the actual residual
  infection-age history, without reseeding.
- Added example-only validation through `--stage example`, with the existing
  default checking both example and grid. The example CSV, metadata, validation
  receipt, and figure retain their established paths; the figure retains its
  800-by-600-pixel canvas at 300 DPI.
- Reran the example through day 422, producing 847 rows and zero validation
  errors; all eight focused tests passed. At withdrawal the cumulative infected
  fraction is `0.2216508645` and the infectious fraction is `0.0004194697`;
  the realized final cumulative fraction is `0.5242354860`. The existing figure
  was replaced at its original dimensions, while 41 other audited artifacts
  remained unchanged.
- Preserved the grid results and provenance receipts. The strict `dynamics_v1`
  rendering gate now detects changed hashes for the shared `model.py`, `run.py`,
  and `validation.py` files, so the retained dynamics results cannot be
  re-rendered against this code revision without reconciling their provenance.

### Add independent time-evolution verification of the age-contact-scale grid

- Added a separate `age_contact_scale_rebound/dynamics_v1` computation for the
  existing 101-by-101 grid, with two simulated phases, explicit infinitesimal
  reintroduction from remaining susceptible mass, and no predicted terminal
  state in initialization or stopping. Original prediction results are preserved.
- Reused the checked block-convolution recurrence with an optional two-window
  convergence rule, a conservative remaining-infections bound for near-critical
  tails, and a hard simulation horizon. Record discrete and reference
  reproduction numbers separately and retain finite-step discrepancies;
  representative tighter-tolerance and smaller-seed checks accompany preflight.
- Added a guarded server compute/validation/aggregation chain and validated
  result synchronization, with separate `_dynamics.png` grid and slice plots
  retaining the reference dimensions. The preflight, eight compute shards,
  cell validation, aggregation, and aggregate validation all completed with
  exit code zero; all 10,201 coordinates converged in both phases, and remote
  and local validation reported zero errors. The 28 focused tests passed.
- Synchronized the validated results and inspected the 2016-by-840 grid and
  900-by-690 slice. Hash checks confirm that the original prediction CSV,
  metadata, validation receipt, and both figures remain unchanged. Maximum
  population-weighted simulation-versus-prediction differences are 0.077465
  percentage points on intervention and 0.085134 after withdrawal. Both
  methods minimize the post-withdrawal burden at 30% contact reduction for
  `R0=2`; finite-step differences are retained rather than forced to zero.
- Recorded final accounting under
  `logs/age_contact_scale_rebound/dynamics_v1/completion_audit.json`: preflight
  took 634 seconds, the parallel production computation took 192 seconds,
  validation and aggregation took 52 seconds, and synchronization took 251
  seconds. Scheduler accounting totals 0.538611 allocated node-hours and
  8.734444 allocated CPU-hours, including preflight and validation jobs.

## 2026-10-24

### Add vaccination diagnostics following deaths-optimized initial NPIs

- Added a result-only temporary plotter selecting `objective=deaths` from the
  validated v6 first-opt screening summary and age distributions. The deaths
  objective selects the initial NPI; vaccination retains the minimum-coverage
  equivalent objective subject to preventing resurgence.
- Reused the cumulative-infections reference's two-panel layout, thresholds,
  and infeasible-cell masking through optional objective selection and output
  directory arguments; existing defaults remain unchanged. The diagnostic is
  `figures/tmp/screening_v6_deaths_vaccination_and_targeting.png`, with a render
  receipt under `analysis_pipeline/logs/screening_v6_deaths_vaccination/`.
- Verified the 10,201-cell deaths grid, allocation totals and reproduction
  targets, and inspected the 2880×1200-pixel render at 720 DPI. There are 6,401
  minimum-vaccination cells and 3,800 already below target, with no infeasible
  cells. The four source files and 32 curated images remain unchanged, and the
  default cumulative-infections selection is unchanged. No optimization or
  simulation was rerun; the source's `valid_with_warnings` status is retained
  and does not certify global optimality.

## 2026-10-21

### Refine framework figure labels and align plotter ownership

- Reduced the strategy-comparison and prediction legends, displayed the two
  allocation titles on single lines, and raised the compact contact-preference
  legend. Re-rendered only the four requested images; each remains 648×384
  pixels at 300 DPI. Checked text bounds and inspected every image; hashes
  confirm the other 28 curated plots are unchanged.
- Replaced the compact final-size legend matrix with two aligned strategy
  groups, each identifying its on-intervention and post-withdrawal outcomes,
  and made the contact-preference ylabel a single line. Preserved the
  respective 648×480 and 648×384 canvases at 300 DPI; text-bound checks and
  visual review passed, with the other 30 curated images unchanged.
- Moved the result-only screening case-study plotter from `data_pipeline/`
  to `analysis_pipeline/scripts/`, following the formal-analysis ownership
  rule. Updated its project-root lookup and documented entry points without
  changing scientific data or calculations.

### Express the single-group withdrawal example in days

- Recalibrated the existing exponential single-group SIR example to a mean
  infectious period of `5.665 * Gamma(1 + 1/2.826) = 5.046195405173067` days,
  matching only the mean of the age-structured model's Weibull removal
  distribution. Kept `R0=2`, reduction `u=0.4`, and initial infected fraction
  `0.002`, and withdrew control exactly on day 300.
- Advanced only the example to schema 4.0, with `time_days`,
  `phase_time_days`, daily rates and calibration provenance. Both intervention
  and no-control trajectories use 0.5-day samples plus exact event rows and
  continue to infectious prevalence `1e-10`. Added artifact-specific validation
  while preserving the default validation of both results.
- Replaced the existing example result and figure at their established paths.
  The figure uses a 0--600 day window, `Time (days)`, and
  `NPI implementation`; its 800×600-pixel canvas at 300 DPI is unchanged.
  The grid's numerical contract and schema 3.0 remain unchanged.
- Updated the dependent introductory schematic renderer to convert the saved
  day values to its existing mean-infectious-period display units without
  changing its strategy pathways or regenerating its retained figures.
- Verified all 33 focused tests and both saved artifacts with zero validation
  errors (2,007 trajectory rows and 10,201 grid rows). Recomputed the grid to
  refresh code provenance and confirmed its CSV hash is unchanged. Checked
  state continuity at day 300, preserved image size and DPI, and rendered the
  dependent schematic in memory without overwriting its outputs.

## 2026-10-14

### Extend the rebound illustration to eight United States age groups

- Added an optimizer-free, local `age_contact_scale_rebound` experiment using
  validated reciprocal United States contacts. One scalar scales the entire
  eight-age contact matrix during NPI; the 101-by-101 baseline-$R_0$/scale
  grid stores age-specific and population-weighted NPI-on and conditional
  post-lift terminal cumulative infections, without changing the one-group
  benchmark.
- Added an independent `R0=2, s=0.6` time-course comparison with finite-day
  NPI lifting while infection remains present and a no-NPI control. The
  terminal grid's second state instead conditions on infinitesimal
  reintroduction after the first terminal state, so the two constructions are
  explicitly distinguished.
- Added separate result-only rendering of the grid, $R_0=2$ slice, and
  lifting example beside, rather than over, the existing single-group figures.
  The local run produced 10,201 grid rows and 837 example rows; both independent
  validation receipts are `valid` with zero errors. The example lifted NPI on
  day 207, with 0.000469 of the population still infectious, and all three
  new figures were rendered from the saved results.

## 2026-10-10

### Add compact screening comparisons to the framework illustration set

- Added a result-only, population-weighted four-age allocation comparison for
  the saved $R_0=3$ NPI-on and NPI-off case-study policies.
- Added four independent 2.16 × 1.28 inch redraws of the validated v6 free-
  screening final-state, screening-total, contact-preference, and $R_0=4,8$
  allocation views under `figures/plots/framework_illustration/`. Their larger
  source figures and the three existing case-study figures remain unchanged;
  no scientific experiment or optimizer was rerun.
- Subsequently increased only the compact final-state canvas height to 1.60
  inches to move its full-text legend above the original-size plotting area;
  the other three canvas sizes and all saved scientific results were unchanged.

## 2026-10-07

### Add independent free NPI-on screening continuations

- Added a separate `v5`/`v6`/`v7` continuation contract for the validated
  matched-total NPI-on policies already saved by the free-screening study.
  Each version has 303 objective/R0 cells and records minimum-vaccination
  coverage/allocation or explicit infeasibility, plus transitional screening
  allocation/total and cumulative second/third finals. The original free and
  fixed-total code and results remain unchanged.
- Restricted reuse of existing fixed-total continuation results to matching
  validated source provenance, screening total and age-band allocation, and
  eight-age first-final state within declared tolerances; all other cells use
  the existing continuation optimizers and write only to a new versioned
  output/log tree. A checked-in
  BSCC dependency chain orders reuse, full-node compute-array work, hard cell
  validation, aggregation, and aggregate validation; the long table contains
  12,120 phase/age rows per complete version.
- Added a result-only plotting entry point that can extend the four-curve
  free-screening final-state comparison with vaccination and transitional-NPI
  outcomes at a new figure path after aggregate validation. The requested
  render is the separate `v6` cumulative-infections figure; the original v6
  figure remains untouched.

## 2026-09-17

### Clarify the curated screening-penalty figure terminology

- Replaced minimum-style strategy names in the four `penalty_v6_c` figures
  with penalty-based labels: `No penalty`, `Screening-inequality penalty`,
  `Screening-intensity penalty`, and `NPI-on-infections penalty`. This avoids
  implying that the retained best-found policies are certified global optima.
- Renamed the three reduction panels `Screening allocation inequality`,
  `Overall screening intensity`, and `NPI-on cumulative infections`;
  population-weighted intensity is the
  population-weighted mean across age groups. Labeled final-state insets
  `Post-lifting infections (pp)` while retaining their NPI-off-minus-NPI-on
  terminal-state calculation, and identified sweep horizontal axes as the
  calibrated unscreened baseline $R_0^{\mathrm{base}}$.
- Fixed the final-state main axes at 0%--100% with ticks at 0%, 25%, 50%, 75%,
  and 100%, and positioned the shared legend so it does not obscure a curve.
- Relabeled the allocation-example y-axis `Age-specific screening (%)` to
  distinguish the four age-group controls from the overall screening intensity.
- Kept the $R_0^{\mathrm{base}}=1$ source result but left it unplotted in the colored
  penalty-reduction curves; that figure uses the other 100 saved values from
  $R_0^{\mathrm{base}}=1.1$ through $11$, while the final-state figure retains
  the complete 101-value sweep.

## 2026-09-16

### Complete the penalty R0 figures and extend the curated final-state view

- Synchronized the complete 101-cell `screening_penalty_r0_sweep/v6`
  production result. Its aggregate receipt is `valid_with_warnings` with zero
  errors and contains 6,363 policy rows, 25,452 policy-by-penalty rows, and
  101,808 phase-by-age rows; the retained warnings remain optimizer diagnostics.
- Expanded the temporary production render from ten to thirteen PNGs. Three
  new objective-specific 2-by-4 figures compare each penalty-optimized strategy
  with the matching no-penalty strategy in original units and as
  `100 * (baseline - penalty strategy) / baseline`; the 3-by-4 combined
  reduction overview remains. All thirteen output hashes are recorded in the
  render manifest.
- Replaced the curated `screening_penalty_v6_c_final_states.png` paired bars
  with three R0-sweep panels at the 1%, 2%, and 5% loss caps. Each panel plots
  analytical NPI-off cumulative-infection second finals from `R0=1` through
  `11` for the unpenalized, fairness, minimum-total, and minimum-first-final
  strategies. Fairness is the only solid curve; the other three strategies are
  dashed. Each panel includes an
  inset of `100 * (NPI-off second final - NPI-on first final)` in population
  percentage points. Older-age preference is omitted.
- Replaced the curated `screening_penalty_v6_c_allocations.png` allocation grid
  with the cumulative-infections row of the R0-sweep penalty-reduction
  overview. Its three panels place per-capita inequality first, followed by
  screening total and first-final objective, omit older-age preference, and show 1%, 2%, and
  5% cap curves against the no-penalty 0% reference. The boundary figure
  remains fixed at `R0=3`.
- Added `screening_penalty_v6_c_allocation_examples.png` at `R0=2`. Its four
  equal-width outer panels place the full-height unpenalized age allocation
  first, followed by fairness, minimum-total, and minimum-first-final panels;
  each penalty panel stacks the 1%, 2%, and 5% loss-cap allocations slightly
  higher than the baseline chart to reduce the upper and lower margins. The
  final paper layout uses a 4:1 width-to-height ratio, removes bar-value
  annotations, and gives every outer
  panel one consistent color distinct from the other panels.
- Standardized all four curated penalty figures to one physical width while
  retaining figure-specific heights: all are 7.2 inches wide, while the
  boundary, final-state, penalty-reduction, and allocation-example canvases are
  2.1, 2.5, 2.5, and 1.8 inches high, respectively. At 720 DPI these are
  5184×1512, 5184×1800, 5184×1800, and 5184×1296 pixels. Also
  removed figure-level titles, subtitles, bottom explanatory text, and panel
  letters while retaining panel content titles, axes, legends, and necessary
  loss-cap labels. Moved the boundary figure's shared colorbar to the right as
  a vertical scale labeled `NPI-off cumulative infections (%)`. Moved the
  final-state figure's shared strategy legend inside the upper-left open region
  of its first panel and the penalty-reduction figure's shared cap legend inside
  the lower-right open region of its first panel.
- Set the three `resurgence_illustration` canvases to 6.72×2.8 inches for the
  final-state grid, 3.0×2.3 inches for the R0=2 slice, and 8/3×2.0 inches for
  the withdrawal example (2016×840, 900×690, and 800×600 pixels at 300 DPI).
  The slice and withdrawal renderers use single-line cumulative-infection
  y-axis labels.
- Extended the curated render manifest with a separately validated
  `r0_sweep_source`, both sweep table hashes, and per-figure boundary,
  final-state, penalty-reduction, and allocation-example selections. The four
  720-DPI curated images were regenerated without changing experiment outputs.

## 2026-09-15

### Add the terminal v6 screening-penalty R0 sweep

- Added `config/experiments/screening_penalty_r0_sweep_v6.json` and
  `experiments/screening_penalty_r0_sweep/` for a terminal-only comparison at
  101 values `R0=1.0, 1.1, ..., 11.0`. Each cell contains the three
  objective-specific unpenalized NPI-off baselines plus total, fairness,
  older-age-preference, and matching first-final strategies at 0.1%, 0.5%, 1%,
  2%, and 5% loss caps, giving 63 policies per R0 and 6,363 in total.
- Factored the reusable file-free single-R0 calculation into
  `experiments/screening_penalty_case_study/terminal_sweep.py`. Proposals shared
  across objectives or explicitly supplied from another R0 are rate vectors
  only and are strictly reevaluated in the destination R0 context before
  selection; the production runner does not import neighboring cells.
- Bounded each cell's serialized candidate evidence to one deduplicated
  endpoint-only pool with a 10,000-rate hard limit; the formal no-import path is
  conservatively below 2,000. Internal DE/SLSQP evaluations are counted rather
  than copied into raw records; best-second and best-feasible endpoints are
  retained, and all strategies receive a final shared refinement after the
  first-final search. Stable proposal deduplication is linear-time and the
  evaluator cache is capped.
- Kept the scientific output strictly terminal: NPI-on is the screened first
  final and NPI-off the cumulative unscreened second final. Deaths and YLL at
  both endpoints directly weight age-specific cumulative infections; the new
  experiment writes no trajectory, incidence, peak, or natural-removal time
  series.
- Added atomic resumable `cells/r0_010/cell.json` through `r0_110/cell.json`,
  hard cell validation, aggregate generation, and independent aggregate
  validation. A complete tree contains 101 cells, 6,363 `summary.csv.gz` rows,
  25,452 `penalty_comparison.csv.gz` rows, and 101,808
  `age_distributions.csv.gz` rows, plus labeled `final_states.npz`, metadata,
  and both validation receipts. Dense policy IDs are globally unique across R0;
  the NPZ also preserves the within-R0 policy identity explicitly.
- Added the production 34-chunk scheduler graph: three-CPU, 16-GiB, three-hour
  compute elements feed an exclusive 96-CPU, 375-GiB cell validator, then a
  one-CPU, 64-GiB, 30-minute aggregate and one-CPU, 64-GiB, one-hour aggregate
  validator. The launcher submits the complete graph with `afterok` and
  invalid-dependency cancellation, dynamically derives compute concurrency from
  current `GrpCPU`, and requires `MaxSubmit` headroom for the 34 array elements
  plus three serial jobs.
- Added `sync_from_server.ps1` as the terminal gate. It requires all configured
  jobs and array elements to be `COMPLETED` with exit code `0:0`, verifies the
  remote zero-error aggregate receipt and exact result counts, previews the
  transfer, pulls only the matching output/log trees, then runs local aggregate
  validation in `--check-only` mode and records a synchronization receipt.
- Extended provenance to hash the referenced base-v6 configuration alongside
  every scientific input and both experiment configurations. The result pull
  now checks configuration/code/input digests before rsync, rejects local
  reparse-point ancestors, preserves earlier local `logs/.../sync/` receipts,
  and leaves local result paths unchanged in dry-run mode.
- Added `analysis_pipeline/script_tmp/plot_screening_penalty_r0_sweep.py`. Its
  final inventory contains three objective-specific trade-off figures, three
  terminal-level figures, three allocation figures, three 2-by-4
  penalty-versus-unpenalized figures, and one 3-by-4 penalty-reduction overview
  under `figures/tmp/`. The display uses the 1%, 2%, and 5% caps and all five
  strategies; the source keeps every cap. Production synchronization,
  validation, and rendering are recorded in the 2026-09-16 entry.

### Add the v6 screening penalty case study

- Added the local `screening_penalty_case_study` experiment and its declared
  configuration, reusing `v6` scientific parameters at `R0=3`. For each of
  infections, deaths, and YLL, it compares one unpenalized best-found NPI-off
  baseline with three separate penalty-minimizing strategies under 0.1%, 0.5%,
  1%, 2%, and 5% relative loss caps, giving 48 policy records.
- Defined penalties for population-weighted screening total, unequal
  per-capita allocation, and departure from older-age resource preference.
  Every strategy records all three epidemic outcomes and all three penalties,
  with absolute and relative improvement from its objective-specific baseline.
  These constrained numerical searches do not certify global optimality.
- Added shared-candidate selection across all objectives and penalties before
  finalizing the 48 strategies. Short local refinements feed the same pool,
  and final selection rechecks each objective's loss bound and penalty ranking
  against known feasible alternatives. The experiment preserves raw search
  files while `selected_policies.json` records selected policies, candidate
  rates, and raw-result/selection-code hashes; all downstream data use this
  selected artifact.
- Kept final-state deaths/YLL as weighted cumulative infections. Time courses
  instead weight natural removals obtained from infection cohorts and the
  unscreened removal CDF, so screening isolation cannot advance the death/YLL
  clock. NPI-on uses the common initial state; NPI-off uses a terminal-separated
  strict first final and a common small reintroduction with a reduced-seed
  check, including completed first-stage burdens.
- Added staged local optimization and trajectory entry points, deduplicated
  trajectory artifacts, comparison tables, provenance, and saved-data
  validation under `outputs/screening_penalty_case_study/v6_r0_3/` with matching
  logs. The experiment generates data only and adds no plotting, Snakemake,
  or SLURM stage.
- Added 96 policy-by-phase trajectory comparisons with incidence peaks and
  times, natural-removal terminal deaths/YLL, baseline changes, and deviations
  from analytical final-state references. Unconverged trajectories extend
  their initial 5,000-day horizon, up to 64 times its length, while rolling
  infection-age windows keep working memory bounded.
- Preserved the existing discrete-time transmission equation's endpoint
  differences from the analytical final-state formula. A representative
  NPI-on infection trajectory differed by approximately 0.063% relative;
  such discrepancies are recorded and warned about rather than hidden with
  adjusted endpoints. Loss constraints remain attached to the strict
  final-state model, and simulated baseline comparisons are reported separately.
- Completed the three raw objective searches locally in approximately 19.3
  minutes. Shared-candidate selection took another 32.2 seconds, retained
  16,987 evaluated candidates, and changed 14 of the 48 policy records;
  46 selected rate vectors are distinct. The three baselines were unchanged,
  and no selected policy was dominated within the saved candidate pool.
- Passed all 22 focused software tests for penalty optimization, shared-pool
  selection, trajectory accounting, and validation.
- Generated all 48 policy records and 46 distinct primary trajectory files;
  all primary NPI-on/off curves converged. The main trajectory stage took
  approximately 922.6 seconds.
  Full validation replayed all 48 strict final states and 16,987 shared
  candidates, but retained an `invalid` receipt with three errors for the
  cumulative-infections minimum-total strategy at the 0.5% loss cap: its
  `1e-10` seed check had not converged at 320,000 days, and relative death/YLL
  seed sensitivities were `0.000143741` and `0.000128853`, above `1e-4`.
  The original trajectory files, metadata, and validation receipt are preserved;
  these data are not described as having passed full validation.
- Added the separate `seed_extension.py` diagnostic for the outlier, replaying
  its NPI-off phase with `1e-10` and `1e-12` seeds and a larger horizon. Results
  and a narrowly scoped validation receipt belong under `extensions/`; the
  original common-seed trajectories and failed main receipt remain unchanged.
  The diagnostic records original-artifact hashes, execution overrides, and
  overlap comparisons with original samples.
- Completed the supplemental replays in 709.3 seconds overall. Seeds `1e-10`
  and `1e-12` converged at days 347,221 and 490,903, taking 488.3 and 695.4
  seconds respectively. Their relative infection/death/YLL differences were
  `1.076212e-6`, `1.954605e-6`, and `1.752205e-6`, below `1e-4`; the supplemental
  receipt is `valid` with zero errors. The 320,001 overlapping original
  samples had identical times and maximum cumulative/natural-removal fraction
  differences of `1.11e-16`, and all 57 original artifact hashes were unchanged.
- Preserved the main `invalid` receipt and its three errors. Even against the
  completed `1e-10` replay, the original `1e-8` curve's death/YLL differences
  were `0.000142536` and `0.000127773`, still above tolerance. Supplemental
  validity covers only the smaller-seed diagnostic and does not replace the
  common primary curves or constitute full main-dataset acceptance.
- Added the result-only temporary plotter
  `analysis_pipeline/script_tmp/plot_screening_penalty_case_study.py`, covering
  screening rates, resource shares, all penalty reductions, both analytical
  final states, both cumulative phase trajectories, and NPI-off increments
  across the three primary objectives and five loss caps. Its 14 PNGs belong
  under `figures/tmp/`, with rendering logs, cache, and manifest under
  `analysis_pipeline/logs/screening_penalty_case_study/`.
- Preserved the common `1e-8` primary-seed comparisons and natural-removal
  death/YLL timing. Separate phase clocks and a symmetric-log NPI-off time
  axis retain the long critical tails. The plotter checks source provenance,
  annotates the known original main-validation exception, and does not treat
  the supplemental smaller-seed receipt as full acceptance.
- Rendered all 14 PNGs at 240 DPI and visually checked every figure for
  overlapping or clipped annotations. PNG integrity checks and manifest
  output/script hashes passed; all 57 original experiment-artifact hashes
  remained unchanged before and after rendering. This verifies the plotting
  artifacts while preserving the source dataset's known numerical exception.
- Added `first_final.py` as an independent fourth-penalty stage, minimizing
  the first-final value of the same health metric constrained at the second
  final. Its five caps use the original objective-specific second-final
  baseline, while the penalty and its percentage reduction use that same
  policy's first-final value. The three metrics and five caps add 15 policy
  records to the original 48; original policies, baselines, scientific source,
  input configuration, and main validation remain preserved.
- Assigned the new search results, first/second final states, natural-removal
  trajectories, comparisons, metadata, and separately scoped validation to
  `outputs/screening_penalty_case_study/v6_r0_3/first_final/` with matching logs.
  Original-artifact hashes and the main validation's three known errors remain
  part of the addition's provenance. The unchanged natural-removal accounting,
  common primary seed, and independent phase clocks permit direct comparison.
- Extended the same 14 temporary figure paths to combine the 63 records,
  displaying the original baseline and four strategies. The penalty comparison
  now has three objective rows by four penalty columns; first-final reductions
  for all strategies come from saved analytical NPI-on values. Figure labels
  explicitly identify the loss caps as second-final constraints.
- Completed the added run in approximately 888 seconds, saving all 15 policies
  and 15 distinct trajectory files. All 45 on/off/check phases converged;
  51,056 shared-candidate strict evaluations and 15 selected-policy replays
  confirmed the optimization comparisons. The four focused extension tests
  passed, all 57 original artifact hashes stayed unchanged, and no added
  simulated second final exceeded its analytical loss cap.
- Retained the added full receipt as `invalid` for five seed-sensitivity errors:
  death/YLL for the death-optimized 0.1%-cap policy, and all three metrics for
  the YLL-optimized 0.1%-cap policy. The maximum relative seed difference was
  `0.000261936`; 90 analytical/discrete endpoint warnings reached `0.001793262`.
  Strict final-state constraints and converged trajectories do not override
  these full-validation errors.
- Added and ran `first_final_seed_check.py` for those two policies at `1e-12`,
  comparing their saved `1e-10` checks in `first_final/seed_checks/`. The
  separately scoped diagnostic completed in 3.4 seconds with zero errors and
  maximum relative difference `8.50205e-6`. Its new tiny-seed trajectories met
  the unchanged numerical stopping rule at day 20. All 26 added and 57 original
  artifacts remained unchanged; the diagnostic does not clear either failed
  full receipt or replace the common `1e-8` plot curves, and does not establish
  independent long-time or higher-precision limiting-seed validation.
- At the 1% second-final loss cap, the added first-final reductions were
  0.902698% for infections, 0.527933% for deaths, and 0.577742% for YLL. At 5%,
  they were 4.680245%, 2.651270%, and 2.915270%, respectively. Each comparison
  uses its matching original objective-specific baseline and metric.
- Rendered the updated 14 PNGs at 240 DPI from 63 policies and 61 source
  trajectory files. Visual review of all five overview figures and all nine
  trajectory/increment figures found no overlapping or clipped content. PNG
  integrity, dimensions and hashes, and plot-script AST/hash checks passed.
  Rendering preserved all 57 original and 26 added artifact hashes, plus the
  supplemental seed-check files and receipts, before and after the run. The
  original three-error and added five-error validation exceptions remain
  explicitly marked; figure QA does not reclassify either full-data receipt.
- Promoted a focused cumulative-infections subset to the formal analysis entry
  `analysis_pipeline/scripts/plot_screening_penalty_v6_c.py`. At `v6`, `R0=3`,
  it combines boundary-grid panels 21--24 with the 1%, 2%, and 5% second-final
  loss-cap policies for the unpenalized baseline, minimum screening total,
  fairness, and minimum first-final strategies; the older-age-preference
  strategy is intentionally omitted.
- Initially added three curated figures under `figures/plots/penalty_v6_c/`:
  the four older-age endpoint boundary surfaces, paired analytical first/second-final
  cumulative-infection bars, and a 3-by-4 age-screening allocation grid. The
  grouped-bar panels share a zero-origin axis and directly label
  `Δ = second - first` for each strategy, with one centered value badge for
  equal or near-equal pairs. The plotter reads saved results only, verifies the
  valid complete boundary receipt
  and exact documented penalty-source exceptions, and records source/output
  hashes in `analysis_pipeline/logs/penalty_v6_c/render_metadata.json`.
- Rendered the three figures at 720 DPI. The recorded dimensions are
  5184-by-1872, 5184-by-2376, and 5184-by-3780 pixels for the boundary,
  final-state, and allocation figures, respectively; the manifest records all
  three output hashes without changing any source experiment artifact.

### Add the v6 screening boundary final-state grid

- Added the local `experiments/screening_boundary_grid/` entry point using the
  existing `free_screening_dynamics/v6` scientific parameters with `R0=3`,
  without policy optimization. Six fixed screening-band pairs and four binary
  endpoint combinations give 24 cases; each remaining two-band rate grid has
  101 by 101 points, for 244,824 saved policies including shared boundaries.
- Defined NPI-on as the screened first final and NPI-off as the cumulative
  second final after complete withdrawal on the infinitesimal-reintroduction
  major-outbreak branch. Per-case NPZ arrays retain both eight-age states,
  absolute infection/death/YLL distributions, normalized and absolute totals,
  and labeled axes. The case index, provenance, and validation receipt use a
  separate `outputs/screening_boundary_grid/v6_r0_3/` tree with matching logs.
- Added checks for array contracts, finite values, mass and phase ordering,
  risk-weighted totals, all-point equation residuals, duplicate boundary
  consistency, and deterministic replay samples. Explicit smaller `--grid-count`
  runs use isolated output/log
  trees. The experiment adds no Snakemake or SLURM stage.
- Completed a 3-by-3 verification grid across all 24 cases (216 points), then
  the full 24-by-101-by-101 dataset (244,824 points) locally with eight workers.
  All 24 NPZ files passed saved-output validation; computation and validation
  together took about 87 seconds. The focused model, existing free-screening
  core, and new corruption/replay checks passed all 24 tests.
- Added the result-only temporary plotter
  `analysis_pipeline/script_tmp/plot_screening_boundary_grid_heatmaps.py` for
  these saved arrays. It checks receipts, hashes, and grid labels, then renders
  six images in `figures/tmp/`: infections, deaths, and YLL, each split into
  NPI-on and cumulative NPI-off. Every image has 24 heatmaps arranged as six
  fixed-age pairs by four binary endpoint settings. Each metric shares one
  scale across all cases and both phases; infections use population percent,
  while deaths/YLL use per 100,000 population. Plotting logs and caches belong
  under `analysis_pipeline/logs/screening_boundary_grid_heatmaps/`.
- Rendered all six 4,080 by 5,040 pixel PNGs at 240 DPI, verified their saved
  hashes and shared phase color ranges, and visually checked all six figures.
  The heatmap orientation was independently checked against the saved arrays;
  no epidemic calculation was rerun.
- Retained the original `viridis` palette and strengthened contrast among high
  outcomes using power normalization with gamma 3. Colorbars identify this
  nonlinear mapping and label actual outcome values; scientific arrays and
  shared NPI-on/off limits remain unchanged.

## 2026-09-14

### Classify curated presentation plots by study

- Moved the existing screening case-study, single-group resurgence, and v6
  screening figures into three corresponding subdirectories of `figures/plots/`.
  Updated plotter defaults and current documentation to point to those paths;
  the scientific data and figure contents did not change.
- Aligned the v6 fixed-total figure output directory with its renamed
  `vaccination_and_transitional_npi_screening_v6_c/` classification.

### Add focused v6 free-screening NPI-off views

- Added a read-only plotter for the saved v6 cumulative-infections free-screening
  slice ($R_0^{\mathrm{base}}=1$–$11$), with three independent 3.0 × 1.9 inch
  figures: first-/second-final comparisons for NPI-on matched-total first-opt
  and NPI-off free second-opt, their shared screening total, and the two
  strategies' high-contact preference. The preference reuses the existing
  contact-weighted minus population-weighted age-allocation index in percentage
  points. All three figures are filed under
  `figures/plots/npi_off_screening_v6_c/` and use the validated v6 aggregate and
  reciprocal contact input, without a new optimization or simulation.
- The plotted validator-accepted best-found policies have repeat-search
  agreement at 100/101 matched-total NPI-on first-opt and 1/101 free NPI-off
  second-opt cumulative-infections coordinates; the latter is not a global-
  optimality certificate.
- For legibility, first-final in the comparison now uses hollow blue circular
  and orange diamond markers at 24 representative R0 positions, while the two
  second-final series use blue dashed and orange solid lines through all 101
  positions. The screening-total and contact-preference figures use the same
  24 unconnected hollow markers; the underlying 101-point results are unchanged.
- Enlarged the canvases to 3.6 × 2.28 inches, increased the first three views to
  29 representative marker positions without changing their 101-point source
  data, and added a fourth two-panel allocation comparison at baseline R0 4 and
  8. The new bars report screening intensity times age-group population share
  as a percentage of the full population; all four figures use saved results
  only.

### Add focused v6 cumulative-infections screening panels

- Added two $R_0^{\mathrm{base}}=3$ three-panel slice figures from the same
  validated v6 cumulative-infections result: dual-axis resource/preference
  curves and 25%/50% age-allocation examples for minimum vaccination and
  transitional NPI. Each figure initially used a 4:3 landscape canvas (approximately
  2.13 × 1.6 inches) with tight side margins and enlarged typography, the
  dual-axis curve above two shorter,
  separated age-allocation panels with compact tick-to-label spacing. After the
  final layout adjustment, the lower examples use compact `25%` and `50%`
  titles; both refer to initial screening totals.
  Vaccination uses blue/ochre metrics and transitional NPI green/magenta metrics
  to distinguish the two kinds of resource. Their shared lower x-axis labels
  are `Vaccine allocation (%)` and `Screening allocation (%)`. The lower bars
  show age-specific
  vaccine coverage equivalents or transitional screening intensities
  multiplied by each group's population share, as percent-of-population
  contributions that sum to the corresponding upper resource total. The upper
  curve marks the same
  $R_0^{\mathrm{on}}=1$ onset and $R_{\mathrm{eff}}^{\mathrm{off}}=1$ post-lift
  thresholds as the heatmaps. The transitional allocations remain saved
  best-found candidates because 80/101 slice coordinates, including both
  examples, lack repeated-search agreement; that caveat belongs in the
  accompanying text rather than a figure footer. No formal result or
  optimizer behavior changed.
- Narrowed those two three-panel canvases to 3.5:3 (approximately 1.87 × 1.6
  inches) while preserving the 1.6 × 1.6 inch NPI-on allocation figure. This
  changes layout only; the v6 results, plotted values, and 720 DPI export remain
  unchanged.
- Added a third 1.6 × 1.6 inch figure at the same baseline $R_0^{\mathrm{base}}=3$
  and 25%/50% initial-screening coordinates, displaying only the saved
  first-opt NPI-on allocations. The four vermilion age-band bars in each
  panel show screening intensity times population share and sum to the
  selected total. Its side margins and baseline annotation were tightened and
  lowered, respectively, at the final size. It reuses the same result-only
  plotting command and does not add a new experiment, curve, or threshold
  annotation.
- Added a result-only plotter under `analysis_pipeline/scripts/` and six
  curated PNGs under `figures/plots/`, separating nine heatmaps into the
  first-stage/fully reopened final-state pair, NPI-on screening targeting,
  minimum-vaccination second-final and resource/targeting pair, and buffer
  third-final and resource/targeting pair. V5/v7 and deaths/YLL are unchanged.
- Adopted concise manuscript-facing panel titles: `NPI-on optimal final size`
  / `Post-lift final size`, `NPI-on allocation`, `Post-vaccination final size`,
  `Minimum vaccine requirement` / `Vaccine allocation`,
  `Post-transition final size`, and `Transitional NPI intensity` /
  `Transitional-NPI allocation`.
  Internal buffer filenames and policy terms were retained.
- Kept the saved grid's unscreened baseline $R_0^{\mathrm{base}}$ and initial
  population-weighted screening intensity as coordinates; the horizontal axis
  displays only $R_0^{\mathrm{base}}$ as its label, while the vertical axis uses
  `Screening intensity (%)` with numeric 0–100 ticks. The physical width and
  height of each figure were reduced to one-third of their earlier values;
  720 DPI preserves the earlier pixel dimensions. Each panel marks the recomputed
  $R_0^{\mathrm{on}}=1$ threshold with a thin, panel-contrasting dash-dot line
  without an outline and the
  post-first-lift $R_{\mathrm{eff}}^{\mathrm{off}}=1$ threshold before
  vaccination or buffer with a thin, widely spaced dashed line on both panels
  of the paired final-state image and every other heatmap. Both threshold colors
  are chosen to contrast with each panel background; neither line has an outline.
  The figure-level explanatory headings were removed; inline contour labels
  display full threshold equations instead of bare numbers.
  The allocation colorbars now read `High-contact preference (pp)` for the
  contact-weighted minus population-weighted allocation; larger values mean
  stronger preference for high-contact ages. Both threshold strokes remain
  light, and axis and colorbar labels were brought closer to the ticks.
  Vaccination infeasibility is masked and unresolved buffer selection remains
  best-found, with the numerical-agreement caveat left to the accompanying
  text rather than the short panel titles. Input receipts and the matching
  contact data are checked before rendering; no optimization or formal output
  is rerun.

### Add temporary screening-allocation diagnostics

- Added two result-only plotters under the user-designated
  `analysis_pipeline/script_tmp/` exception and rendered 15 temporary images
  under `figures/tmp/`, leaving the curated screening figures and formal
  experiment outputs unchanged.
- Compared saved v5--v7 screening and buffer allocations across four age bands,
  and minimum-vaccination coverage across eight age groups, with matching
  baseline reciprocal contact intensity. Undefined constant-allocation
  correlations remain blank. Also plotted free-screening correlation versus R0.
- Replaced those six Pearson renderings in place with population-weighted
  contact-targeting excess after checking that near-full allocations could
  retain large positive or negative correlations. The new percentage-point
  index reaches zero for zero, uniform, and full allocations, while preserving
  the direction and magnitude of contact targeting; the legacy PNG filenames
  remain stable. The v6 cumulative-infections 99%-total check gives +0.631 pp
  for first-opt and -0.267 pp for second-opt at R0=3.5.
- Added five-cellwise-difference panels per screening version and objective,
  subtracting the original first-opt first-final panel from panels (b)--(f).
  The vaccination difference is effectively zero in all current feasible
  cells; repeat-search disagreement remains visible for second-opt and buffer.
  Both plotters were run from the saved validated aggregates and sample images
  were visually checked.

### Lift screening continuously at fixed day 150 in the case study

- Replaced the case study's terminal-separated, reseeded display trajectory
  with a single continuous infection-age recurrence. Screening is lifted at
  day 150 while retaining the simulated susceptible and incidence histories;
  pre-lift cohorts keep the screening survival already accrued at lifting and
  no further screening hazard or artificial infection seed is added.
- Kept the first/second final-size predictions as asymptotic references. The
  saved `simulated_first_at_lift` is instead the actual cumulative state at day
  150, and `simulated_second_final` is the long-run result after that lift.
  Re-running the `v6`, `R0=3`, 25%-total case gave a representative predicted
  first/second final of 0.418981/0.649749 versus a simulated day-150/post-lift
  value of 0.418572/0.649661; the largest aggregate difference among policies
  was 0.000954 of the population. The representative predicted ratio remains
  1.5508. First-opt retained search agreement; second-opt remains best-found.
- Re-rendered the first-final allocation comparison only through day 150 with
  a narrower physical width. The second-final comparison retains the full
  post-lift trajectories, including the first-opt policy's continuous rebound.

## 2026-09-13

### Add a focused age-screening final-state case study

- Added a local, unversioned United States `R0=3` case study at exact 25%
  population-weighted screening total, reusing the `v6` unit-rate screening
  profile. It compares two-stage terminal-state predictions with independent
  time evolution and demonstrates separately optimized first-final and
  second-final allocations against other feasible policies.
- Kept the strict infection-free first endpoint scientifically distinct from
  a live second-wave seed: a small reintroduction is explicit before
  post-lifting dynamics. The experiment saves policies, age-resolved final
  states, trajectories, metadata, and its run log under dedicated root artifact
  subtrees. A separate result-only plotter renders three curated comparison
  figures without rerunning the experiment.
- The completed `v6`, `R0=3`, 25%-total run selected a representative
  second/first-final ratio of 1.5508; its maximum aggregate prediction versus
  time-evolution difference was 0.000475 of the population. First-opt met
  search agreement, while second-opt did not and is reported only as
  best-found. The second-stage seed is `1e-6` per age group only when predicted
  post-lifting `Rt>1`; saved trajectory rows distinguish simulated samples
  from display-only terminal plateau extensions via `point_kind`.
- Refined the two allocation-comparison figures to match their distinct
  objectives: first-final compares only trajectories while screening is active;
  second-final follows the full trajectory after NPI lifting and highlights
  the first-final allocation's rebound alongside the second-final best-found
  policy and other equal-total allocations. The saved experiment results and
  scientific calculations are unchanged.

## 2026-09-11

### Simplify the single-group withdrawal figure

- Moved the default output to
  `figures/plots/single_group_withdrawal_example.png` and redrew it with a
  0--120 time window, retaining the legend while removing the title,
  annotations, and explanatory footnotes.
- Moved the companion final-state grid to
  `figures/plots/single_group_final_state_grid.png` and reformatted its two
  heatmaps at a final 6.72-by-2.8-inch physical size and 300 DPI.
- Added the matching 2.8-inch-high R0=2 slice plot, showing both the NPI-stage
  and post-withdrawal cumulative final sizes across the 101 reduction values.

## 2026-09-10

### Add a single-group control-withdrawal mechanism experiment

- Added the intentionally small `single_group_rebound_dynamics/v1` formal
  experiment: one normalized SIR group, `R_controlled = R0 * (1-u)`, a 101 by
  101 grid over `R0=1..11` and `u=0..1`, and no optimization, JSON registry,
  shards, workers, scheduler, or new public model abstraction.
- Recorded first-final, cumulative reopened second-final, second-wave increment,
  and per-100,000 values for all 10,201 coordinates. Added a dimensionless
  `R0=2`, `u=0.5` trajectory that withdraws control at `I=1e-8` while retaining
  that residual, explicitly distinguishing a conditional major outbreak from
  impossible spontaneous restart at exactly zero infection.
- Added independent artifact/provenance validation, focused pytest coverage,
  and a receipt-gated three-panel final-state/rebound figure. The completed run
  produced 10,201 grid rows and 2,705 trajectory rows with zero validation
  errors; all four focused tests passed and the final figure was visually
  checked.
- Replaced the active combined contract with
  `single_group_rebound_dynamics/v2`: `run_grid` and
  `run_withdrawal_example` now write independent CSV, metadata, validation, and
  log artifacts, while two separate analysis entry points consume only their
  corresponding result files and write the grid and withdrawal-example figures.
- Changed the selected trajectory to `R0=2`, `u=0.3`. Its controlled first wave
  leaves reopened `Rt=0.971832`, so first-final and second-final are both
  `0.514084` and no rebound occurs. The implementation and figure now expose
  this result rather than implying a second wave; the critical reduction for a
  possible rebound is approximately `u=0.308855`.
- The completed v2 run produced 10,201 grid rows and 2,271 trajectory rows; both
  independent validation receipts reported zero errors. All 24 focused
  mechanism, final-size, and repository-layout regressions passed, and both
  figures were visually checked after rendering from the saved result files.
- Advanced the active split contract to `single_group_rebound_dynamics/v3` and
  changed the selected example to `R0=2`, `u=0.4` so it demonstrates the
  intended post-withdrawal rebound. The controlled reproduction number is
  `1.2`; analytic first-final is `0.321249`, reopened `Rt=1.357503`, and
  cumulative second-final is `0.644221`, an increment of `0.322972` of the
  population (32.2972 percentage points). The critical reduction remains
  approximately `u=0.308855`.
- The completed v3 run produced 10,201 grid rows and 2,181 trajectory rows; both
  independent validation receipts reported zero errors. All 24 focused
  mechanism, final-size, and repository-layout regressions passed. The two
  result-only plotting entry points rendered the separate v3 grid and
  withdrawal-example figures, which were visually checked.
- Removed the active single-group version layer after the short v1--v3
  iteration cycle. The two runners now replace one current result/log tree
  directly under `outputs/single_group_rebound_dynamics/` and
  `logs/single_group_rebound_dynamics/`; the withdrawal CSV, receipts, and both
  figures use generic names. After the replacement passed validation, the old
  v1--v3 output/log directories and five versioned figures were removed; the
  preceding history records remain.
- Replaced terminal-threshold withdrawal with fixed-time withdrawal at `t=60`.
  The example now continues from the actual state at that instant: cumulative
  infections are `0.321164844`, infectious prevalence is `1.904984e-5`, and
  reopened `Rt=1.357670`. This is a first-stage endpoint, not the strict
  asymptotic first-final; continued control would approach `0.321248518`.
  Reopened infection peaks at `t=84.456478` with prevalence `0.0259691`, and
  cumulative infections reach second-final `0.644321895`, adding `0.323157051`
  of the population after withdrawal.
- The unversioned run produced 10,201 grid rows and 1,562 trajectory rows with
  zero errors in both independent validation receipts. All 25 focused mechanism,
  final-size, and repository-layout regressions passed. Both generic result-only
  figures were rendered and visually checked.
- Extended the unversioned `withdrawal_example.csv` from one trajectory to a
  `scenario`-keyed comparison table without changing the grid contract. It now
  contains 1,997 rows: 1,562 `controlled_then_reopened` rows and 435
  `no_control` rows using the same `R0=2` and initial infected fraction. The
  no-control trajectory peaks at `t=6.053266` with infectious prevalence
  `0.1544274` and terminates at `t=43.327271` with cumulative infections
  `0.797495443`; this is `0.153173548` of the population above the
  controlled-then-reopened second-final `0.644321895`.
- Updated the result-only withdrawal plot to read both scenarios from that one
  validated CSV and overlay their cumulative-infection curves. The regenerated
  1,997-row artifact passed independent validation with zero errors.
- Added `analysis_pipeline/scripts/plot_control_withdrawal_schematic.py` to
  render English and Chinese introductory schematics from the validated
  withdrawal example without rerunning the model. PNG, editable-text SVG, and
  vector PDF outputs under `figures/control_withdrawal_schematic*` connect NPI
  withdrawal and the actual cumulative-infection curves to three conditional
  exit strategies. The schematic preserves the finite-time first-stage endpoint
  label and treats vaccine availability as a scenario rather than an arrival
  process.

### Complete the calibrated 90%/80%/70% screening production study

- Completed all six BSCC fixed-total screening DAGs for v5, v6, and v7. All
  48 actual SLURM allocations, including array elements and serial gates,
  finished as `COMPLETED 0:0`. The first-opt top-level job chains were
  `36271176`--`36271181`, `36271333`/`36271335`--`36271339`, and
  `36271428`--`36271433`; the second-opt chains were
  `36271241`--`36271244`, `36271375`--`36271378`, and
  `36271527`/`36271529`/`36271530`/`36271532`.
- Accepted all remote hard-validation gates and independently checked the
  synchronized local artifacts. Every version contains 30,603 summary rows;
  first-opt contains 1,224,120 age-distribution rows and second-opt contains
  489,648. All aggregate receipts report zero errors, and local file sizes,
  SHA-256 digests, and decompressed row counts match their run metadata.
  Retained numerical-search warning counts decrease with weaker screening:
  first-opt fixed/continuation warnings are 455/30,963, 257/22,631, and
  167/13,158 for v5/v6/v7; second-opt stage warnings are 11,309, 6,916, and
  3,794. These warnings remain visible as repeat-search mismatch markers and
  the figures therefore describe the displayed policies as best-found, not as
  certified unique global optima.
- Synchronized all validated result and scheduler-log trees to the matching
  local `outputs/` and `logs/` paths. The production allocations consumed
  51.655833 node-hours and 4,930.982222 allocated CPU-hours. Scientific-compute
  critical paths were 5:19:47, 4:04:46, and 2:24:12 for first-opt v5/v6/v7,
  and 2:17:16, 1:45:37, and 1:23:44 for second-opt; submit-to-final-gate
  elapsed times were 7:53:38, 4:11:43, 2:36:12, 2:21:29, 1:49:47, and 1:31:24,
  respectively.
- Rendered and visually checked all 12 required formal figures: three free
  closure/screening comparisons and nine objective-specific fixed-total
  heatmaps. Shortened displayed calibration precision and moved repeat-search
  diagnostics outside the heatmap data regions without suppressing them.
  Focused screening regression verification completed with 106 passing tests.

## 2026-09-09

### Replace formal screening profiles with calibrated 90%/80%/70% contracts

- Replaced the single active screening profile with three aligned shape-3
  profiles across all three formal screening families: v5 uses scale
  `2.6153859309891234` days for a 90% unit-rate effective-infectiousness
  reduction, v6 uses `3.477820939284191` days for 80%, and v7 uses
  `4.198179362913628` days for 70%.
- Archived the superseded free v1--v4 and fixed-total v1--v3 screening
  configurations, results, logs, and 13 formal figures under the local ignored
  archive boundary. Current code, documentation, selectors, and reproducible
  commands do not depend on that archive being present.
- Updated the active version gates, analysis selectors, scheduler launchers,
  synchronization inventory, focused tests, and current-state documentation
  for v5--v7. The coordinated remote plan consists of six complete DAGs:
  first-opt uses chunk count 4 and second-opt uses chunk count 1 for each
  profile, totaling 48 submission slots and at most 15 exclusive nodes / 1,440
  CPU cores under the checked `MaxSubmit=50` and `GrpCPU=1920` limits.
- Isolated each scheduled stage's XDG cache, configuration, and data directories
  by study, version, stage, and job token before the six-DAG launch, and added
  the actual job-ID dependency edges to the first-opt submission receipt. This
  prevents concurrent cache writers and makes the handoff graph auditable.
- Defined the final acceptance boundary as three validated local 303-cell free
  runs, six synchronized and locally validated 30,603-coordinate fixed-total
  aggregates, and 12 rendered formal figures (9 fixed-total plus 3 free). This
  entry records the contract and execution plan; it does not claim that the
  new scientific runs, synchronization, or figures have completed.

### Add a calibrated free-screening effectiveness exploration

- Added
  `exploration_pipeline/prototypes/20260909_us_free_screening_effectiveness_sweep.py`
  as an exploratory, screening-only sensitivity study. It calibrates shape-3
  Weibull scales against the model's discrete infectiousness kernel for unit-
  rate effective-infectiousness reductions of `90%`, `80%`, `70%`, `60%`, and
  `50%`; the corresponding scales are approximately `2.615386`, `3.477821`,
  `4.198179`, `4.894063`, and `5.628904` days.
- Fixed the scan at 20 equally spaced R0 values including `1` and `11`. Each
  effectiveness/R0 task constructs one model context and evaluates cumulative
  infections, deaths, and YLL, giving 100 resumable checkpoints and 300
  aggregate rows. Each objective compares free second-opt screening with
  first-opt at exactly the same population-weighted screening total and keeps
  both first- and second-final states.
- Kept the entire contract within
  `exploration_pipeline/outputs/free_screening_effectiveness_sweep/` and its
  matching exploration log subtree. Aggregation writes the summary and
  calibration CSVs, validation and metadata receipts, and five three-panel PNG
  previews; `--plot-only` reuses all compatible checkpoints. The exploration
  does not change or overwrite formal results, formal logs, or root-level
  curated figures.
- Included the exploration script itself and all six formal input files in the
  checkpoint digest, used unique atomic-write temporaries, and added a
  cross-process single-run lock. Focused tests cover the exact 20-point
  endpoint-inclusive R0 grid, all five calibrated reductions, provenance
  coverage, and rejection of a concurrent second runner.
- Completed all 100 checkpoints locally with eight workers in 827.6 seconds and
  aggregated all 300 objective rows. Validation reported zero hard errors and
  265 warning rows; every warning is a repeated-search agreement warning under
  the objective-specific absolute tolerance, with no invalid policy bounds,
  resource-total residual, task failure, or dominance-reversal warning. The
  five generated previews passed visual inspection.

### Recalibrate active screening to a 2.6-day Weibull scale

- Declared `q(tau) = exp[-(tau / 2.6)^3]` with Weibull shape `3` and scale
  `2.6` days as the active unit-intensity screening survival. Under the
  configured infection/removal clocks, full screening retains
  `0.09850341717917602` of effective infectiousness, a `90.1496582820824%`
  reduction.
- Added isolated contracts for `free_screening_dynamics/v4`,
  `first_opt_screening_dynamics/v3`, and
  `second_opt_screening_dynamics/v3`. The completed scale-5 free v3 and
  fixed-total v2 trees, scale-2 free v2 and fixed-total v1 trees, their logs,
  configurations, validation receipts, and figures remain unchanged; no old
  shard is a resume source for the new versions.
- Kept the established local 303-cell free-screening workflow and the remote
  six-node first-opt/four-node second-opt DAGs. Updated the version gates,
  server synchronization paths, focused tests, analysis selectors, and current
  documentation without changing grids, objectives, optimizer settings,
  scientific inputs, or the epidemic infection/removal Weibull parameters.
- Completed and independently validated the local `free_screening_dynamics/v4`
  run: all 303 cells are present, the final receipt reports zero errors and 284
  retained optimizer-agreement warnings, and the aggregate contains 9,696
  policy/phase/age rows.
- Completed both BSCC production DAGs with every required job in
  `COMPLETED 0:0`: the first-opt top-level DAG job IDs are `36243007` through
  `36243012`, and the second-opt top-level IDs are `36243013` through
  `36243016`; all associated array tasks also completed successfully. The
  aggregate gates accepted 30,603 summary rows plus 1,224,120 first-opt and
  489,648 second-opt age-distribution rows with zero errors; their two and one
  final warnings, respectively, preserve declared best-found or certified
  infeasibility evidence rather than hide it.
- Synchronized both validated remote result subtrees to their identical local
  `outputs/` paths and confirmed no remaining file-content differences with
  post-transfer dry runs. The two production DAGs consumed 2,296.89 allocated
  CPU-hours in total; their compute-to-final-gate critical paths were 1:32:01
  for first-opt and 0:52:25 for second-opt.
- Rendered and visually checked the three objective-specific
  `first_opt_screening_dynamics_v3_*_heatmaps.png` files and
  `free_closure_screening_v4_final_states_vs_r0.png`. All scale-5, scale-2, and
  earlier figures and result versions remain unchanged.

### Recalibrate active screening to a five-day Weibull scale

- Declared `q(tau) = exp[-(tau / 5)^3]` with Weibull shape `3` and scale `5`
  days as the active unit-intensity screening survival. The recalibrated
  contracts are `free_screening_dynamics/v3`,
  `first_opt_screening_dynamics/v2`, and
  `second_opt_screening_dynamics/v2`, each with independent versioned output,
  log, configuration, and provenance paths.
- Retained the completed scale-2 `free_screening_dynamics/v2` and fixed-total
  screening v1 outputs, logs, configurations, and figures. Recalibrated runs do
  not overwrite or resume their old shards; the earlier exponential free v1
  contract remains historical provenance.
- Kept the established four-node second-opt and six-node first-opt BSCC DAG
  topologies while making their launchers version-aware and defaulting them to
  the scale-5 v2 contracts. Periodic code synchronization remains paused; the
  guarded one-time deployment immediately before submission remains mandatory.
- Completed and independently validated the local 303-cell free v3 run: its
  303-row summary and 9,696-row age table have zero hard validation errors, with
  277 retained search-agreement warnings. Rendered
  `figures/free_closure_screening_v3_final_states_vs_r0.png` without replacing
  the retained scale-2 figure.
- Completed both remote scale-5 fixed-total DAGs and their aggregate gates,
  synchronized the validated results and logs to the identical local v2 paths,
  and repeated aggregate validation locally. The second-opt result contains
  30,603 summary rows and 489,648 age rows; the first-opt continuation result
  contains 30,603 summary rows and 1,224,120 pathway/phase/age rows. Both have
  zero hard errors and retain their numerical-search warnings explicitly.
- Rendered and visually checked the cumulative-infections, deaths, and YLL
  `figures/first_opt_screening_dynamics_v2_{objective}_heatmaps.png` composites.
  All scale-2 v1 outputs and figures remain unchanged.

### Complete the warning-aware first-opt screening validation chain

- Corrected the continuation-stage preflight gate so a fixed-stage receipt with
  zero hard errors and status `valid_with_warnings` is accepted consistently by
  computation, stage validation, aggregation, and aggregate validation.
- Added a focused regression test that exercises the continuation validator
  itself, preventing a warning-only fixed receipt from being rejected before
  continuation cells receive strict validation. Existing coordinate,
  feasibility, replay, provenance, digest, and content failures remain hard
  errors.
- Reconciled the full screening grid with its 90%-efficacy vaccination contract.
  A cell is now accepted with `vaccination_infeasible` only when strict replay at
  every age group's susceptible-targeted coverage bound still exceeds the Rt
  target; the bound allocation and second-final remain an explicit certificate,
  while malformed or falsely claimed infeasibility remains a hard error.
- Added regression coverage for both an authentic direct infeasibility
  certificate and a tampered bound-Rt claim. Downstream figures mask certified
  infeasible cells wherever a minimum-vaccination interpretation would be
  misleading.

## 2026-09-08

### Promote Weibull screening and add fixed-total screening studies

- Promoted `free_screening_dynamics/v2` as the active local free-screening
  contract. Its four policy-band rates remain bounded by `[0, 1]`, while the
  declared unit-rate survival is now `q(tau) = exp[-(tau / 2)^3]` for `tau` in
  days. The experiment still evaluates 101 R0 values by three objectives,
  minimizes free second-final burden, and compares it with matched-total
  first-opt. The earlier exponential `free_screening_dynamics/v1` contract remains historical
  provenance and is no longer the active run or analysis input.
- Added the independent `first_opt_screening_dynamics/v1` fixed-total screening
  continuation contract over 101 R0 values, 101 screening totals, and three
  objectives. Its fixed stage minimizes first-final; continuation independently
  searches for minimum vaccination coverage and a temporary screening buffer
  before the fully withdrawn third-final. The production graph is two matching
  configurable compute arrays (20 elements by default) separated by hard stage
  gates, followed by aggregation and aggregate validation.
- Added the independent `second_opt_screening_dynamics/v1` contract over the
  same 30,603 coordinates. It minimizes fully withdrawn second-final at each
  exact screening total and uses a configurable compute array (20 elements by
  default) followed by hard cell validation, aggregation, and aggregate
  validation.
- Assigned both fixed-total screening studies independent output and log trees.
  Remote-to-local result synchronization is gated on successful scheduler
  accounting, zero hard validation errors, aggregate receipt/digest checks, and
  exact row counts; partial shards are never treated as synchronized results.
- Completed and independently validated the local `free_screening_dynamics/v2`
  aggregate. Its receipt covers all 303 cells and reports
  `valid_with_warnings` with zero hard errors; retained warnings are explicit
  search-agreement diagnostics.
- Corrected the fixed-stage gate for `first_opt_screening_dynamics/v1` so a
  feasible, strictly replayed best-found policy with unresolved restart
  agreement is retained as `valid_with_warnings` instead of being mislabeled a
  hard scientific failure. Fixed warnings now propagate through continuation,
  aggregate metadata, and final validation; all coordinate, feasibility,
  selected-best, replay, provenance, and content checks remain hard gates.
- Updated the current-state English and Chinese workflow documentation, the
  repository and experiment maps, analysis ownership, reproducibility commands,
  and server submission policy for six active formal studies. The two new
  remote fixed-total screening contracts are not a claim that their production
  results have already completed.

### Compare free closure and free screening terminal outcomes

- Added a receipt-checked read-only analysis entry point for the validated
  303-row `second_wave_dynamics/v1` and `free_screening_dynamics/v1` summaries.
  It requires matching complete R0 grids and never reruns either optimizer.
- Added one 2 by 3 composite with intervention type by row and objective by
  column. Each panel connects the original unsmoothed first-final and cumulative
  second-final samples for free second-opt and its matched-total first-opt, uses
  percent or per-100,000 units, and reports repeat-search agreement counts so
  best-found warning cells are not presented as certified global optima.

### Add an independent local free-screening experiment

- Added `config/experiments/free_screening_dynamics_v1.json` and the focused
  `experiments.free_screening_dynamics` package without coupling it to any
  closure result tree. The declared United States contract uses reciprocal
  Prem/WPP contacts, Levin IFR, WHO 2019 life-expectancy/YLL weights, 101 values
  `R0 = 1.0, 1.1, ..., 11.0`, and cumulative infections, deaths, and YLL for
  303 independent objective/R0 cells.
- Defined screening as four bounded `[0, 1]` rates for `0-19`, `20-39`,
  `40-59`, and `60+`. Each cell applies screening during the first phase,
  fully withdraws it before the zero-memory second phase, minimizes absolute
  cumulative second-final, and then minimizes first-final at the same
  population-weighted screening total. Both policies are evaluated at both
  terminal states; the declared unit-rate undetected survival is
  `exp(-0.3 * infection_age_days)`.
- Added `src/optimizers/screening.py` as a geometry-only helper for deterministic
  four-control fixed-total starts; repeated DE, SLSQP, strict rescoring, and
  agreement remain in `src/optimizers/search.py`. The matched first-opt policy
  also supplies the same-total cross-check and conditional second-opt refinement.
- Declared resumable cells, a 303-row `summary.csv`, a 9,696-row
  `age_distributions.csv`, run metadata, and an independent validation receipt
  under `outputs/free_screening_dynamics/v1/`, with logs under
  `logs/free_screening_dynamics/v1/`. The package is local-only and adds no
  Snakemake target, SLURM launcher, plot, or assertion that the complete
  scientific result has already been generated.
- Extended focused optimizer, model/experiment, output-schema, replay, and
  documentation contracts for the new formal study.

### Restore screening as a parallel public model

- Restored `AgeRegionScreeningModel` beside `AgeRegionClosureModel` as two
  parallel concrete public models rather than combining both controls in one
  class or reviving the generic strategy framework. Both use the same
  four-setting contact, population, transmission-scale `k`, pre-vaccination,
  and dynamics contracts, but each composes exactly one control mixin and
  exposes no setter for the other strategy.
- Fixed `AgeRegionScreeningModel` at eight model age groups while defining
  screening as four independent policy rates for `0-19`, `20-39`, `40-59`, and
  `60+`. The rates are each bounded by `[0, 1]` and expand with
  `[0, 0, 1, 1, 2, 2, 3, 3]` over the required ordered labels `0-9`, `10-19`,
  ..., `60-69`, `70+`; pre-vaccination remains an eight-value allocation.
  The required unit-intensity survival input accepts one shared curve or four
  band curves and expands it with the same map.
- Defined the expanded profile as the probability of remaining undetected or
  not effectively isolated through each infection age: band rate `nu_b`
  contributes `q_i(tau) ** nu_b(i)`, which multiplies baseline removal survival
  and the infectiousness kernel without changing contacts or the transmission
  matrix. `screening_total` is the expanded eight-group population-weighted
  mean. Reapplying or clearing screening always uses exact unscreened snapshots
  and is permitted only before the first live simulation step.
- Added the stateless `effective_infectiousness_for_screening` path for phases
  beginning after a terminal state; callers must pair it with zero
  infection-age memory.
- Added focused model/API tests for the parallel public surface, mutually
  exclusive controls, formulas, validation, non-compounding restoration,
  stateless calculation, terminal zero memory, and live mutation guards.
  Verification passed with 55 model tests, 15 focused existing-
  experiment core tests, and three repository-layout tests.

### Add an independent fixed-total second-opt experiment

- Added `config/experiments/second_opt_dynamics_v1.json` and the focused
  `experiments.second_opt_dynamics` package. The United States contract uses
  M49 code 840, reciprocal Prem/WPP contacts, Levin IFR, and WHO 2019 life-
  expectancy/YLL weights without depending on the saved first-opt or matched-
  total experiment results.
- Defined 30,603 coordinates from 101 values
  `R0 = 1.0, 1.1, ..., 11.0`, 101 exact population-weighted non-home closure
  totals `0.00, 0.01, ..., 1.00`, and the cumulative-infections, deaths, and
  YLL objectives. Each coordinate minimizes the absolute reopened second
  terminal over school/work/other closure, then records that allocation and
  its absolute first and second terminal totals and eight-age distributions.
- Kept the fixed-total numerical surface explicit: the two singleton endpoints
  are evaluated directly, while interior planes use up to 32 deterministic
  feasible SLSQP starts with strict rescoring. One-natural-unit repeated-search
  agreement is a recorded warning-level diagnostic rather than a claim of a
  unique or certified global optimum.
- Added resumable deterministic gzip shards containing at most 64 cells under
  `outputs/second_opt_dynamics/v1/second_opt/shards/`. Aggregation produces a
  30,603-row `summary.csv.gz`, a 489,648-row
  `age_distributions.csv.gz`, run metadata, and an independent validation
  receipt; execution and scheduler records belong under
  `logs/second_opt_dynamics/v1/`. This experiment deliberately adds no figure.
- Added a scheduler-resident BSCC graph consisting of one 20-element full-node
  compute array, hard cell validation, aggregation, and aggregate validation.
  The dependency edges use `afterok` plus `--kill-on-invalid-dep=yes`; the
  compute elements and cell validator each request one `v6_384` node with 96
  CPUs and 375 GiB, while the two aggregate stages use smaller explicit
  allocations. Result synchronization remains gated on terminal `0:0` states,
  zero hard validation errors, and local aggregate verification.
- Added focused tests for the exact grid and paths, endpoint and interior
  optimization behavior, shard identity/provenance, strict saved-cell replay,
  and aggregate row contracts.
- Strengthened the submission gate after independent review: an all-run SLSQP
  non-convergence condition now remains an explicit cell/validation warning;
  the cell-validation receipt binds the exact input manifest; the deployment
  script creates the scheduler-log parent before submission and fails when its
  post-transfer dry-run still reports differences.
- Completed the production BSCC chain under jobs `36185671`, `36185683`,
  `36185687`, and `36185692`. All 20 compute-array elements and all three
  dependent stages completed with exit code `0:0`; scheduler stderr files were
  empty. The compute array used 20 full nodes concurrently and finished in
  57--64 seconds per element, followed by 46 seconds of hard cell validation,
  39 seconds of aggregation, and 70 seconds of aggregate validation.
- Accepted the result as `valid_with_warnings` with zero hard errors. All
  30,603 cells passed strict replay; 118 cells retained the declared
  repeated-search disagreement diagnostic (114 cumulative-infections, one
  deaths, and three YLL cells). The final aggregate contains exactly 30,603
  summary rows, 489,648 phase-by-age rows, and 480 compressed shards.
- Synchronized the validated output subtree to the identical local
  `outputs/second_opt_dynamics/v1/` path and verified code/configuration
  provenance, the complete coordinate sets, row counts, and both aggregate
  SHA-256 receipts. The scheduler chain consumed 0.378 node-hours and 33.844
  allocated CPU-hours; active critical-path work was 3 minutes 39 seconds,
  while first submission through final validation took 11 minutes 58 seconds.

### Activate validated fixed-total comparison and continuation heatmaps

- Added `analysis_pipeline/scripts/plot_first_opt_dynamics_heatmaps.py` as a
  read-only formal-analysis entry point for the completed
  `first_opt_dynamics/v2` and `second_opt_dynamics/v1` aggregates. It verifies
  both validation states, metadata receipts, summary hashes and row counts,
  required fields, and the identical 101 by 101
  `(R0, target closure total)` grid before rendering.
- Rendered one 300-dpi composite for each of cumulative infections, deaths, and
  YLL, extending the original six-panel figures to eight panels and overwriting
  the same three paths. Each contains first-final and uncontrolled cumulative
  second-final for first-opt and second-opt without vaccination or buffer,
  minimum vaccination, vaccination second-final, buffer closure total, and
  post-withdrawal buffer third-final. Second-opt and buffer repeat-search
  warnings are retained as gray stippling rather than discarded or presented as
  certified global optima.
- Kept formal results immutable and avoided a duplicate analysis table because
  both validated aggregates are already plot-ready. Final PNGs belong to
  `figures/`, while plotting code and Matplotlib cache ownership remain under
  `analysis_pipeline/`.

### Established guarded one-way BSCC code deployment

- Added `sync_to_server.ps1` as the single local-to-server deployment entry
  point. It checks the account queue, validates every destination beneath the
  authorized project root, performs a dry-run before each explicit subtree
  transfer, and verifies the result with a second dry-run.
- Defined the local working tree as the code source of truth while preserving
  server-specific environments, caches, temporary state, logs, and generated
  outputs. Remote result retrieval remains a separate validated pull rather
  than a bidirectional merge.
- Made the same guarded deployment mandatory immediately before any future
  project `sbatch` preflight, even when a periodic Codex synchronization check
  is active.
- Archived the previous remote deployment in the server-local recovery area,
  populated the current managed project hierarchy, and verified the deployed
  structure and focused runtime contracts with 63 passing server tests.

### Promote a narrow local United States second-wave closure experiment

- Added `config/experiments/second_wave_dynamics.json` and the active
  `experiments.second_wave_dynamics.run` entry point. The `v1` study uses United
  States M49 code 840, reciprocal Prem setting contacts with WPP 2019
  reference-year-2015 populations, Levin IFR, and WHO 2019 life expectancy/YLL
  weights.
- Defined 303 independent cells from 101 values
  `R0 = 1.0, 1.1, ..., 11.0` and the cumulative-infections, deaths, and YLL
  objectives. Each cell first performs free second-opt over school/work/other
  closure, then performs first-opt at exactly the weighted closure total chosen
  by second-opt, and records both policies at the first and reopened-second
  absolute cumulative terminal states.
- Reused the focused optimizer contract: three deterministic differential-
  evolution restarts with SLSQP polishing and strict rescoring for free
  second-opt, followed by up to eight feasible equality-constrained SLSQP starts
  for matched-total first-opt. Agreement is configured separately by objective
  as one absolute United States total unit and converted to per-capita scale at
  runtime; the method name and repeat count are recorded separately. Search
  disagreement or all-run errors enter cell QC. The experiment layer owns only
  model assembly, orchestration, serialization, resumption, aggregation, and
  provenance.
- Added a conditional consistency fallback after matched-total first-opt. If
  that policy improves second-final beyond the objective tolerance, the
  initially selected weighted closure total remains fixed and the matched
  policy seeds an up-to-eight-start constrained SLSQP refinement of second-final
  on the same plane. Initial and refinement diagnostics are combined before
  final QC; the fallback neither reruns differential evolution nor reselects
  closure total.
- Assigned formal results to `outputs/second_wave_dynamics/v1/` and execution
  logs to `logs/second_wave_dynamics/v1/`. The complete result contract contains
  303 resumable cell JSON files, a 303-row summary, a 9,696-row age-distribution
  table, run metadata, and an independent validation receipt.
- Distinguished numerical completion from QC acceptance: a full run with any
  unresolved cell QC is `complete_with_warnings`, and independent validation is
  `valid_with_warnings` when only warnings remain. Validation reloads the
  declared inputs, strictly recomputes saved policies, and compares complete
  regenerated aggregate content rather than accepting self-consistent saved
  values alone.
- Kept the root `Snakefile` data-only and added no plotting program,
  experiment-specific Snakemake rule, or SLURM launcher. Formal-result analysis
  remains a later, one-way consumer of immutable formal outputs.

### Add an independent fixed-total first-opt continuation experiment

- Added `config/experiments/first_opt_dynamics.json` and the independent
  `experiments.first_opt_dynamics` package without replacing the 303-cell
  `second_wave_dynamics/v1` study. The new `v1` contract uses United States M49
  code 840, reciprocal Prem/WPP contacts, Levin IFR, WHO 2019 life-expectancy
  weights, 101 values `R0 = 1.0, 1.1, ..., 11.0`, 101 weighted closure totals
  `0.00, 0.01, ..., 1.00`, and three objectives, for 30,603 coordinates.
- Split computation into a `fixed` stage and a dependent `continuation` stage.
  Fixed first-opt enforces the requested closure total and records the first
  terminal plus open second terminal. From the saved fixed terminal,
  continuation independently searches the inherited susceptible-targeted
  coverage-equivalent vaccination problem with efficacy `0.9` and
  `Rt <= 0.999999`, and a temporary buffer closure for post-withdrawal
  third-final. Vaccination uses
  `S_after = S_before - efficacy * coverage_equivalent`, bounded by
  `min(1, S_before / efficacy)` per age. Its aggregate quantities are named
  `total_coverage_equivalent` and `equivalent_dose_count`; the latter is a model
  equivalent and not a count of real vaccinated people. The vaccination branch
  records second-final; the buffer branch records controlled second-final and
  reopened third-final age distributions.
- Defined buffer selection agreement across both numerical decisions: repeated
  agreement on the best-found primary third-final score and agreement in the
  minimum-total secondary search within the one-natural-unit valley. If either
  remains unresolved after the stronger retry, the cell retains a warning and
  its best-found feasible policy rather than claiming a certified global
  optimum.
- Replaced a one-file-per-coordinate layout with deterministic gzip-compressed
  fixed and continuation shards containing at most 64 cells. Aggregation writes
  `summary.csv.gz`, `age_distributions.csv.gz`, `run_metadata.json`, and
  `validation.json` beneath `outputs/first_opt_dynamics/v1/`; experiment and
  scheduler logs belong beneath `logs/first_opt_dynamics/v1/`. The experiment
  deliberately generates no figures.
- Bound shard compatibility and provenance to the actual shared model
  dependencies plus Python, NumPy, and SciPy versions, so a runtime or shared-
  dependency change invalidates reuse even when the experiment-local files are
  unchanged.
- Added a scheduler-resident BSCC production graph: a 20-element fixed compute
  array, hard fixed validation, a 20-element continuation compute array, hard
  continuation validation, aggregation, and aggregate validation. Each compute
  element requests one complete `v6_384` node with 96 CPU cores and
  `--mem=375G`. The graph is deployed through `sync_to_server.ps1`; result retrieval
  begins only after every required job succeeds and final aggregate validation
  passes, and copies only the validated result subtree to its matching local
  path.
- The first v1 remote fixed stage completed all 30,603 coordinates, but its hard
  validator found 640 restart-agreement failures rather than model, data,
  feasibility, or completeness failures. The v1 configuration and diagnostic
  evidence remain preserved and are neither deleted nor overwritten.
- Promoted `config/experiments/first_opt_dynamics_v2.json` as the active rerun
  contract. Its fixed search uses up to 32 deterministic starts covering the
  uniform point, every feasible plane-cube vertex, adjacent polygon-edge
  midpoints, and independent nearby starts, while the buffer minimum-total
  secondary search keeps a separate 16-start cap and vaccination keeps 12.
  The one-unit restart-agreement requirement remains a hard gate. Both SLURM
  launchers now default their configuration, runtime version, and scheduler-log
  paths to v2; dependent resubmissions must request automatic cancellation for
  invalid dependencies so a failed gate cannot strand another pending chain.
- Replayed all 640 v1 disagreement coordinates locally against the declared
  United States inputs: all 640 established agreement with the v2 start pool,
  including the reported infection and low-R0 death examples. This focused
  replay changed search coverage only and did not relax scientific tolerances.
- The first v2 continuation hard gate exposed 13 negative valley gaps: in each
  case, the minimum-total secondary search had found a strictly better primary
  objective than the preceding DE incumbent. Updated buffer selection to
  promote that genuine improvement to the best-found baseline and recompute
  primary agreement against it; the validator's non-negative one-unit valley
  bound remains unchanged.

## 2026-09-07

### Retire the current formal experiment and preserve a smaller active project

- Retired the formal second-wave configuration, experiment runners, validation,
  SLURM launchers, experiment-specific Snakemake rules, formal tests, active
  analysis script, and generated formal outputs and logs. The root `Snakefile`
  now owns only the three validated data-product chains; there is no active
  formal experiment, experiment version, or formal-result analysis entry point.
- Retained `experiments/`, repository-root `outputs/` and `logs/`, and
  `analysis_pipeline/` as reserved ownership boundaries for a future deliberately
  promoted formal study. Retained the reusable closure, pre-vaccination,
  epidemiology, final-state, optimizer, and data capabilities under `src/`.
- Retired the three 20260903 closure explorations that depended on the formal
  second-wave package, together with their helper code, tests, results, and
  logs. Kept the independent dated closure prototypes active.
- Kept historical progress reports and their associated figures or analysis
  products as frozen records. Retired material may exist in the local
  Git-ignored `archive/`, but active code and current documentation do not
  import it or require it to reproduce the current repository.

### Tighten the retained optimizer implementation

- Kept the two active numerical paths unchanged: repeated differential
  evolution with SLSQP polishing for free boxes, and feasible multistart SLSQP
  for constrained closure and pre-vaccination problems. Strict rescoring,
  candidate feasibility checks, failure isolation, agreement diagnostics, and
  the configured formal retry budgets remain intact.
- Removed the single-use `OptimizationProblem.with_initial` forwarding method,
  duplicate SLSQP bounds normalization, unused `disp` and
  `finite_diff_rel_step` option passthroughs, unused non-JSON seed-key branches,
  and unused loop indices. The private SLSQP adapter now receives each validated
  start explicitly, while the package-level public optimizer exports and formal
  result schema remain unchanged. Rebuilt the 47-record formal runtime manifest
  with bundle SHA-256
  `0e1767e18d2026b8fe3fed3dfc8203615b741e88dd4696a69a43702842db4759`;
  78 focused optimizer/dependent checks and all 359 project tests passed.

### Restore reusable pre-vaccination without widening the formal study

- Restored `src/prevaccination/` as three direct modules exposing six public
  functions for susceptible-state reduction, feasible coverage, weighted
  totals, post-vaccination Rt, and fixed-supply/Rt-target optimization
  problems. Problem builders require normalized population weights, while the
  standalone total accepts either weights or counts; an unreachable Rt target
  is rejected before numerical optimization.
- Added `PrevaccinationMixin` as the fourth focused model capability.
  `preview_prevaccination` is non-mutating, while `set_prevaccination` may be
  called once and records coverage, efficacy, effective immunization, and the
  remaining `epidemic_total`. Final-state model conversion now reads that total
  automatically so protected mass is not counted as epidemic population.
- Kept `v2-closure-only`, its 60,300-cell `fixed`/`free`/`buffer` lattice, and
  its Snakemake topology unchanged. The restored API is reusable library code,
  not a formal vaccination stage, and does not reactivate archived screening,
  age-targeted-distancing, or mixed-strategy workflows.
- Added focused state, calculation, optimization, closure-to-vaccination, and
  end-to-end final-state checks; the complete suite now contains 358 passing
  tests. Rebuilt the formal
  runtime manifest with 47 records and bundle SHA-256
  `c8743c641bbdce57b9ef1545ea3d2eb1f35addf3dcb1c95b710652ff9b2146b3`.

### Restore focused model capability mixins

- Initially split the internal implementation of `AgeRegionClosureModel` into
  three narrow capability mixins: age-region contacts, closure-dependent
  matrices, and non-Markovian epidemic dynamics. The concrete model keeps
  initialization order and closure-change coordination explicit; its public
  API is unchanged.
- At that step, did not restore the former mutable config-dictionary bus,
  helper/accessor mixins, string-keyed state access, generic strategy dispatch,
  or retired non-closure controls. Updated the Codex implementation rules to
  preserve the three meaningful mixin boundaries without permitting a deep
  mixin framework.
- Compared open evolution, closure, reopening, history-array growth, all state
  values, infection probabilities, and final-state memory against the archived
  implementation; all printed double-precision values were identical.
- At that step, rebuilt the formal runtime manifest with 43 path-sorted records;
  its bundle SHA-256 is
  `dadb21d27635d9eabe51e902b2b087b45408cdc93d68158462a6ff5f70bf5c36`.

## 2026-09-06

### Collapse the closure-only runtime to explicit, readable modules

- Replaced the remaining mixin-based public model with the single explicit
  `AgeRegionClosureModel`. Removed string-keyed model accessors and the hidden
  contact-kernel conversion while preserving the state update, closure mapping,
  live infection-age memory, and open-baseline equations. Direct numerical
  comparison covered 12 time steps, three closure policies, and the final-state
  memory term.
- Reduced `src/age_region_closure` to non-home expansion, resource weights, and
  phase-sequence prediction. Reduced `src/final_state` to explicit state and
  phase records, single/multi-phase prediction, conversion, and diagnostics;
  removed redundant selectors, zero-memory wrappers, and the separate gradient
  facade. Terminal susceptible validation/conversion now has one implementation
  in `inputs.py`; sequence length remains supported for callers and tests, while
  the unused item-indexing convenience was removed.
  The lazy Torch-compatible final-state branch remains available.
- Consolidated `src/optimizers` to `search.py`, `closure.py`, and `__init__.py`.
  Free closure now searches the physical `[0, 1]^3` box directly with repeated
  differential evolution and SLSQP polishing. Fixed-total closure keeps the
  same three variables, adds only `weights @ policy == total`, and uses feasible
  plane/unit-cube starts with multistart SLSQP. The generic slack resource
  domain and unused alternative optimizers were removed. The internal repeated
  search result no longer carries an invariant success field; the validated
  formal payload continues to serialize `success: true`.
- Reduced the formal serialized search record to one `objective_consensus`
  flag and the compact `candidate_audit`/`retry_audit` lists. Removed duplicate
  method/search diagnostics and empty placeholder fields, named the two methods
  `differential_evolution_restarts` and `slsqp_multistart`, and aligned the
  configuration keys around consensus retry/tolerance and local iterations.
  Advanced the formal configuration schema to `1.2`, renamed the grid and cell
  total field to `closure_total`, and removed the constant strategy label from
  every cell payload. Removed duplicated free/buffer total bounds, the dead
  retry-count setting, and the unreachable total-search branch; unit-box bounds
  now come from the controls and the retry flag denotes one escalation.
- Removed the always-zero `near_optimal_diameter` field from the 20260903
  free-R0 and 20-by-20 exploration cells, tables, arrays, validators, and plots.
  Their shared helper now emits only `objective_consensus`; summary reports use
  `consensus_count`/`consensus_semantics`, and the diagnostics figure shows only
  reopened Rt, repeated-search consensus, and QC status. The second-opt matched-
  total CSV dropped its repeated optimizer column (17 to 16 columns), records
  complete-search wall times, and keeps optimizer identity once in run metadata.
- Kept Snakemake focused on the three formal cell rules and
  `second_wave_experiment_chunk`. Moved shared SLURM preflight/configuration/path
  logic into `experiments/slurm/second_wave_common.sh`; QC, complete-output
  validation, and direct aggregation remain explicit post-compute entry points
  and cannot expand the cell DAG.
- Simplified the active data contract to the complete v3/schema-3.0,
  eight-age-group catalogue only, removing the independent smoke and legacy
  schema-v2 paths. Centralized repeated acquisition/preprocessing/validation
  file operations in `data_pipeline/file_ops.py` without changing the generated
  scientific values. Updated the active China closure-slice prototype to read
  that same complete-v3 path.
- Kept the active analysis entry closure-only and updated current-state,
  migration, workflow, domain, and bilingual entry documentation to describe
  the smaller API and scheduling surface. Historical generated outputs and the
  local ignored recovery archive were not rewritten.
- Rebuilt the formal runtime manifest around the 39 files that can affect a
  second-wave run, including every active launcher and the output validator;
  its bundle SHA-256 is
  `1734c91c70dc015930d62b78953827ee312a12c643286abd5de450efb4fdbe4f`.
- Made the repository's coding contract explicit in `AGENTS.md`: choose direct
  scientific data flow, require real callers before adding abstractions, remove
  unused compatibility surfaces, and keep equations, optimization, and
  experiment orchestration dependent in one direction.

### Narrow the active model scope to age-region setting closure

- Retired screening, age-targeted distancing, and
  prevaccination/vaccination source packages, controlled models and mixins,
  dedicated explorations, mixed-strategy analysis, formal screening
  configurations, and focused tests to the local Git-ignored
  `archive/non_closure_strategies_20260906/` tree. The move preserves original
  repository-relative paths for deliberate recovery. The vaccination-only
  `src/epidemiology/allocation.py` and the otherwise unused delayed-immunity
  helper were retired with their public exports and focused tests in the same
  change. A self-contained 66-file copy of the exact legacy `v1` runtime bundle
  was also assembled under the archive and verified against its original
  manifest (SHA-256
  `f9d9751644f478cddceb6cc415c49bbd81c4accb3461fcbfdba10ca2f9994515`).
- Tightened that boundary again so the sole public model is
  `nm_sir_age_region_closure`; zero closure within this model represents the
  all-open baseline. The independent public `nm_sir` wrapper, its
  residence-contact adapter, the obsolete spatial-mixing loader, and the
  unused growth/Euler–Lotka API and focused tests were preserved under
  `archive/non_closure_strategies_20260906/strict_age_closure_only/`. Shared
  Core, final-state, and generation-interval tests now exercise the retained
  age-closure model directly.
- Replaced the active formal contract with `v2-closure-only`: one closure NPI,
  three objectives, and only `fixed`, `free`, and closure `buffer` stages. Its
  canonical lattice contains 60,300 cell files and 90,300 policy-result records;
  `buffer` remains dependent on its matching first-optimal `fixed` cell while
  `free` remains independent.
- Rebuilt the active runtime manifest with 45 path-sorted source records and
  bundle SHA-256
  `f727fec30ffd37e932a52461d8d6e2f0309f40aabf636c3d5db413e3375b5069`.
  Twenty-seven focused model/core tests and the 430-test full suite passed, and
  dry runs accepted each of the three stages with the intended fixed-to-buffer
  dependency.
- Kept the closure-only heatmap analysis for the immutable `v1` closure
  aggregates, made its axes and provenance derive from those historical
  aggregate records instead of the active v2 configuration, and removed
  non-closure entry points from the active exploration, analysis, test,
  configuration, model, and workflow surfaces. Existing
  outputs, figures, logs, references, and server state were not modified.

## 2026-09-05

### Simplify active code paths without changing the bounded scientific study

- Removed the model `HelpersMixin` forwarding file and inheritance layer;
  models call the existing survival, history, and tensor utilities directly.
  Consolidated three identical terminal-target selectors in `final_state`,
  retaining domain-level names as aliases, and made prevaccination exports
  direct rather than dynamically resolved.
- Removed duplicate formal model validations, obsolete result adapters, and
  the unused screening adaptive-envelope/infimum search. Formal optimizers now
  expose only fixed-resource and finite-free searches. Old
  `unbounded_screening_total` configurations fail explicitly; v1's total
  ceiling of one, v2's per-group ceiling of 32, historical result readers,
  solver budgets, and scientific equations are preserved.
- Deleted unused prototype repair/projection methods, vaccine-result checkers,
  and optimizer keyword compatibility. Kept diagnostic lattices, interactive
  plots, all dated entry points, and their output contracts.
- Consolidated Snakemake cell paths and command construction; enumeration uses
  only grid indices. Four explicit stages, their dependencies, chunk ordering,
  and artifact paths remain intact.
- Made both analysis scripts safe to import: data loading, logging, Matplotlib
  initialization, and rendering now start explicitly through `main()`. Retained
  the command-line/Run All entry points and plotting calculations, and ensured
  Matplotlib caches stay in `analysis_pipeline/logs/`.
- Rebuilt all three runtime manifests after checking their source coverage:
  66 files in the base bundle and 75 in each screening bundle. Existing formal
  results were not regenerated or overwritten, and no server jobs were changed.
- Checked nine fixed/free/buffer bounded-search cases before and after the
  simplification using real DE/SLSQP with deterministic test objectives. Seeds,
  starts, bounds, budgets, policies, objective values, and payloads match exactly
  when wall-clock timing is held fixed. Snakemake dry runs confirm fixed-to-
  buffer, fixed-to-vaccination, and independent-free dependencies.
- Final verification: 584 pytest tests passed, including import-side-effect,
  bounded-domain, workflow-path, and public-alias regressions. All three runtime
  manifests and local documentation links were checked independently. Pytest
  used a fresh run-specific temporary directory to avoid clearing concurrent
  runs or inaccessible old test artifacts.
- Updated the English/Chinese README pair, architecture, reproducibility,
  legacy API mapping, experiment/exploration/analysis/test READMEs, and this
  history. No Git-visible directory was added, removed, or reassigned, so the
  repository directory inventory remains unchanged.

## 2026-09-04

### Standardize policy optimization on the lightweight repeated-search backend

- Retired the generic SHGO/DIRECT ensemble, iRprop+, and injected legacy
  multistart implementations from `src/optimizers/`. The retained numerical API
  consists of seeded differential-evolution restarts with SLSQP polishing and
  feasible multistart SLSQP.
- Migrated the formal fixed, free, vaccination, and buffer paths and active
  exploration programs away from the retired APIs. Fixed-resource searches use
  feasible starts on their exact resource constraint, while finite free boxes
  use independently seeded differential-evolution repeats. Historical saved
  outputs are retained as records of the algorithms that originally produced
  them; repeated-search agreement in new outputs is explicitly not an
  independent-algorithm consensus or a proof of global optimality.
- Removed the retired implementations and their implementation-specific tests,
  updated current-state documentation and runtime manifests, and retained
  focused regression coverage for strict rescoring, failed-repeat isolation,
  fixed-resource feasibility, deterministic seeds, and formal result contracts.
- Removed no-op legacy optimizer/profile switches from the 20260903 closure
  entries, assigned fresh lightweight runs the default name `study_light_v1`,
  and renamed the age-targeted preview's larger budgets `strict` and `ultra`.
  Existing result directories remain untouched and retain their original
  provenance.
- Advanced all three formal experiment configurations to schema `1.1` and
  regenerated their path-sorted code manifests after the API migration. The
  v1 bundle now contains 67 files; each screening-only bundle contains 76.
- Completed the optimizer-package cleanup by removing the unused generic
  `Optimizer`/`OptimizerResult` protocols and the old fixed-resource vertex,
  lattice, polygon-triangulation, and multi-chart APIs. The active domain now
  retains only projection, feasibility checks, one canonical free-total chart,
  and fixed-total SLSQP starts; optimizer behavior and scientific objectives
  are unchanged.
- Consolidated `src/optimizers/` from eight source files to five without
  changing the retained numerical behavior. `__init__.py` now directly exports
  the supported API; `specification.py` retains the problem and constraint
  contracts; `lightweight.py` absorbs bound handling, strict candidate
  validation, and the private SLSQP adapter; `resource_domain.py` retains
  projection, the canonical chart, feasibility checks, and feasible starts;
  and `seeding.py` remains responsible for deterministic cell seeds. Removed
  `_bounds.py`, `candidate_validation.py`, and `scipy_backend.py`, together with
  the obsolete public `Candidate*` and `minimize_problem` surfaces.
- Verified 154 focused optimizer, model, formal-runtime, exploration, and public-
  API tests. Rebuilt all three path-sorted runtime manifests and independently
  checked every source hash, configured bundle digest, and 67/76 file count.

## 2026-09-03

### Add a compact closure exploration and matched-budget comparison

- Initially added `exploration_pipeline/prototypes/20260903_closure_second_only.py` for
  40 evenly spaced R0 values from `1.1` to `11.0`, optimizing only reopened
  cumulative infections over free school/work/other closure. It records the
  selected second terminal, its corresponding first terminal, and weighted
  total in per-point CSV rows and one three-panel PNG. Preserved the earlier dual-objective
  prototype and its partial results; the compact entry has its own
  exploration-owned output/log paths and does not change the formal workflow.
- Verified 12 passing core tests and checked the three displayed quantities
  against 14 saved second-optimal results from the cancelled run. Rendered
  and visually checked the three-panel preview without re-optimizing or
  starting the full 40-point computation at that initial preview stage.
- Extended the same entry to optimize first-final at exactly the weighted total
  selected by free second-opt, verifying the two totals agree numerically.
  Added both terminal outcomes, allocation, and consensus for this budget-matched
  first-opt to the CSV; the three-panel figure now compares both policies'
  second and first cumulative terminals and their shared total. Kept paths and
  CLI unchanged; this comparison is not the earlier independently free first-opt.
- Verified 13 core tests (0.45 s), including free-second then fixed-first ordering
  with the actual selected total and rejection of an unmatched old free-first
  policy at `B = 1`. At one R0 (`2.1153846153846154`), reused the saved free
  second-opt and computed matched first-opt with pilot and conditional retry;
  the total residual was `5.55e-17`. Visually checked all five curves in the
  three-panel figure; no full 40-point computation was started at that single-point stage.
- Changed the compact entry's default to `--optimizer lightweight`: three seeded
  DE searches in `[0, 1]^3` (`maxiter=80`, `popsize=8`, `polish=False`) with
  SLSQP refinement and strict re-evaluation for free second-opt, followed by
  matched-budget first-opt from at most eight feasible SLSQP starts. Omitted
  four-chart/SHGO/DIRECT/auxiliary-threshold searches and automatic high-budget
  retry without changing the model or terminal-solver tolerances. Repeat
  agreement at `1e-6` is not independent-algorithm consensus or a global proof.
  Retained the formal path through `--optimizer ensemble` and its `--profile`
  options; new runs default to `study_light_v1`, preserving `study_v1` outputs
  and the existing three-panel comparison.
- Named the new CSV flags `second_search_agreement` and `first_search_agreement`
  to distinguish lightweight repeat-search agreement from ensemble independent-
  family consensus, and added optimizer and per-target wall times (17 columns).
  Added a small `run_metadata.json` for budgets, model/terminal settings, and
  schema definitions, without altering old CSVs or PNGs.
- Completed all 40 R0 points (80 targets) in `study_light_v1` in 77.319 s with
  eight workers, versus 1,719.036 s for `study_v1`: an observed 22.23-fold
  whole-run speedup, not a general performance guarantee. All cumulative-state,
  range, and cross-policy objective checks passed; the largest weighted-total
  residual was `9.992e-16`, and all 80 repeat-search agreement flags passed.
  Maximum second-opt second-final difference from the old run was `9.111e-8`.
  The selected totals differed by up to `1.317e-5`, so matched first-opt outcome
  differences are not same-budget optimization-error estimates. Detailed checks
  are in the new run's `comparison_to_study_v1.json`.
- Verified 45 tests (0.46 s), including isolation of one failed DE repeat and
  clearing agreement when the other feasible policy provides a counterexample.
  Visually checked the final three-panel figure and confirmed that the old
  `study_v1` CSV and PNG hashes were unchanged.
- Extracted the lightweight numerical searches into `src/optimizers/lightweight.py`
  with lazy public `RepeatedSearchResult`, `minimize_de_restarts`, and
  `minimize_slsqp_multistart` APIs, reusing the existing problem, audit, and
  numerical-backend contracts. Added generic `fixed_total_starts` to
  `resource_domain.py`. The prototype now supplies model-backed objectives and
  constraints, search settings, scientific checks, and outputs; search budgets,
  repeat-agreement semantics, CLI, 17-column CSV, and three-panel PNG remain unchanged.
- Verified the extraction with 112 related tests (0.65 s) and same-seed model
  regressions at R0 `1.1`, `2.1153846153846154`, and `11.0`. All four cumulative
  outcomes, weighted total, and both allocations matched saved `study_light_v1`
  values exactly; agreement flags also matched, with only timing differences.
  Did not rerun the full 40-point study, and confirmed the saved CSV and PNG
  hashes were unchanged.

### Add free-total closure exploration over 40 R0 values

- Added `exploration_pipeline/prototypes/20260903_closure_free_r0.py`, using
  the formal United States reciprocal-contact model on 40 evenly spaced R0
  values from `1.1` through `11.0`. It independently optimizes first and
  reopened second cumulative infections through `optimize_policy(total=None)`.
- Kept home open and allowed school/work/other closure throughout `[0, 1]^3`,
  without a prescribed total or resource penalty. The weighted closure total
  is selected by the optimizer and naturally remains in `[0, 1]`, rather than
  being an additional cap that excludes otherwise feasible controls. Added
  `first_opt_total` and `second_opt_total` alongside the four cumulative
  terminal outcomes and two policy vectors retained by the fixed-total study.
- Added exploration-owned outputs under
  `exploration_pipeline/outputs/closure_free_r0/<run-name>/`, execution logs
  under `exploration_pipeline/logs/`, and resume/render-only entry options.
  Preview curves cover outcomes, setting allocations, selected totals, and
  diagnostics. The new entry preserves the earlier 20-by-20 study, formal
  output trees, model logic, and Snakemake workflow.
- Updated the root README pair, exploration README, architecture, and
  reproduction instructions without adding or redefining a Git-visible
  directory.
- Kept saved data and rendering provenance distinct: complete-cell reuse
  validates published NPZ/CSV/validation receipts before preserving a completed
  run, incomplete publication can recover through resume, and render-only
  updates four preview PNGs without replacing computation timing or validation
  results. Recorded near-optimal spread as a candidate-only diagnostic in the
  extended policy/slack domain, not a global allocation-uniqueness claim.
- Verified 121 passing contract tests (76 new and 45 existing fixed-grid
  checks). A two-R0 endpoint pilot completed all four optimization targets;
  three reached objective-value consensus, while the second-terminal optimum
  at `R0=1.1` retained an explicit consensus warning after retry. All four
  preview PNG layouts were visually checked. These checks validate the entry
  and reporting contract without certifying global optimality.

### Add an independent 20-by-20 closure allocation exploration

- Added `exploration_pipeline/prototypes/20260903_closure_20x20.py` to examine
  closure allocation changes using 20 evenly spaced R0 values from `1.1` to
  `11.0` and 20 exact weighted closure totals from `0` to `1`, including both
  endpoints. The study reuses the formal United States reciprocal-contact
  model and biology and only optimizes cumulative infections.
- Kept first- and reopened second-terminal optimization independent in each
  cell, using the formal production optimizer and conditional consensus retry,
  without neighboring-policy warm starts or allocation smoothing. Retained
  both school/work/other policies and all four policy-by-terminal cumulative
  infection outcomes, together with age states, counts, and optimizer audits.
- Added resumable exploration-owned results and a render-only path, with
  configuration/input provenance and preview PNGs under
  `exploration_pipeline/outputs/closure_20x20/<run-name>/` and execution logs
  under `exploration_pipeline/logs/`. Formal outputs, model logic, Snakemake
  stages, and curated figures remain unchanged.
- Synchronized the root README pair, architecture, reproduction instructions,
  and exploration README. No Git-visible directory was added or redefined, so
  the repository directory inventory did not require a change.
- Verification includes 45 new contract tests and 91 passing combined tests
  covering the entry, exact resource domain, global optimizer, and formal
  runtime. A separate 3-by-3 pilot completed all 9 cells/18 targets without
  warnings; a final-source 2-by-2 endpoint run completed all 4 cells/8 targets
  and successfully exercised render-only reuse. Preview layout was visually
  checked, including the exact axis range and small-grid footer spacing.
- Completed the production `study_v1` grid: all 400 cells and 800 optimization
  targets passed physical validation, all 800 targets reached objective-value
  consensus, and no cell retained a QC warning. The maximum weighted-resource
  residual was `2.22e-16`. The run took 2,790.04 seconds (about 46.5 minutes)
  and produced the CSV table, NPZ arrays, complete cell audits, and six preview
  PNGs under `exploration_pipeline/outputs/closure_20x20/study_v1/`. Numerical
  consensus is not a mathematical global-optimality certificate.

## 2026-08-10

### Separate formal experiments, exploration, analysis, and final figures

- Moved formal experiment results and logs from `experiments/outputs/` and
  `experiments/logs/` to repository-root `outputs/` and `logs/`, and updated the
  formal configuration, SLURM launchers, tests, manifests, and operating policy
  to use the new ownership contract.
- Replaced the former `notebooks/` tree with `exploration_pipeline/`, grouping
  exploratory programs under `prototypes/` and retaining pipeline-local
  `outputs/` and `logs/`.
- Added `analysis_pipeline/` as the one-way consumer of formal results. Analysis
  and plotting code now lives under `analysis_pipeline/scripts/plotting/`,
  plot-ready tables and provenance manifests live under
  `analysis_pipeline/outputs/`, analysis logs live under
  `analysis_pipeline/logs/`, and final curated images live under `figures/`.
- Migrated the existing v1 heatmap atlas and progress-report figures to the new
  analysis/figure split, and updated report image references without rerunning
  any formal optimizer or changing scientific result cells.
- Regenerated four v1 heatmap plot-data tables and 15 final heatmaps, plus three
  progress-report plot-data tables and eight final report figures. The migrated
  analysis scripts verify the immutable v1 source-config digest while recording
  the current layout-aware config separately. All 402 pytest checks passed, and
  every formal runtime-manifest record and configured manifest digest was
  revalidated after the path change.
- Added `docs/RepositoryStructure.md` as the canonical Git-visible directory
  inventory, excluding directories ignored in their entirety while retaining
  `.gitkeep`-defined runtime ownership roots. Added the same concise structure
  and responsibility map to both root README files and made future directory
  changes require a synchronized structure-document update.

### Established the curated primary-literature evidence layer

- Added `references/` with 14 foundational papers spanning layered pandemic
  mitigation, 1918 intervention timing and renewed waves, age/setting contact
  structure, screening/tracing, vaccination, seasonality, and targeted policy
  optimization. Each paper has a `YEAR - Author(s) - Title` directory, a
  same-named main PDF, publisher-named supplements when officially available,
  source provenance, and a detailed Chinese project-facing summary.
- Added a corpus-wide synthesis and research roadmap. It prioritizes operational
  screening calibration, contact re-routing, separate contact/biology/outcome
  mechanisms, intervention timing and release, finite vaccine rollout,
  waning/seasonality, combined interventions, and objective/model-uncertainty
  Pareto and regret analysis.
- Added reproducible literature acquisition from publisher and PMC Open Access
  endpoints plus an independent validator for naming, PDF headers, byte counts,
  and SHA-256. Corrected an AEA access-denial HTML response by using the MIT
  author-hosted published article, and rejected a mismatched PMC package before
  replacing it with the Nature Medicine Davies article and official supplement.
- Recorded, without fabricated placeholders, the exact legacy PNAS supplement
  filenames whose current official automated endpoints require human
  verification or return expired links.

## 2026-08-03

### Replace the unresolved unbounded-screening attempt with a rate-32 group cap

- Diagnosed replacement-chain free job `34917726` as a scientific-domain
  failure rather than an upload, memory, or scheduler failure. The screening
  objective could keep selecting the expanding total boundary through the
  configured maximum envelope, causing `UnresolvedScreeningTotalSearch`. This
  is consistent with a groupwise screening effect whose limiting optimum may
  require a rate tending to infinity even though the epidemiological effect has
  already saturated.
- Preserved the immutable v1 configuration. Replaced the active contents of the
  existing screening-only v2 configuration and manifest with the corrected
  `v2-screening-bounded32` contract; the failed scheduler logs and partial
  `v2-screening-unbounded` outputs remain historical failure evidence rather
  than an active result line.
- Kept the fixed screening grid at totals `0.01` through `1.00`. Changed v2
  `free` and `buffer` to optimize the complete four-group box
  `0 <= rate_i <= 32`; the population-weighted total consequently also lies in
  `[0, 32]`. Rate 32 maps to an added detection/isolation hazard of `9.6/day`
  under the configured `0.3 * rate` screening kernel and is treated as a
  numerical saturation cap rather than an operational testing-capacity claim.
- Extended experiment contexts, free-policy geometry, cell validation, result
  model audits, and the hard output validator to carry and verify the finite
  per-group bound. A finite group cap is mutually exclusive with the older
  adaptive-total search path.
- Passed 40 focused model, runtime, launch-configuration, and output-validation
  tests, all 79 runtime-manifest hashes, configuration resolution, and a
  one-target Snakemake dry run. A free-screening pilot cell completed with a
  feasible zero-residual policy inside the rate-32 box; its deliberately small
  search profile did not establish method-family consensus and is not a
  production certificate. This verification establishes the corrected v2
  runtime contract but does not itself claim production completion.
- The first bounded-32 server launch (`34921227` fixed array and `34921242`
  free) exposed a launcher-only compatibility defect: under the server Bash
  version, expanding an empty optional-argument array with `set -u` raised an
  unbound-variable error before Snakemake started. Replaced that expansion with
  an argument-forwarding launch function, rebuilt the runtime manifest, and
  retained the zero-output failed attempt as scheduler evidence rather than a
  scientific run.
- Submitted the repaired complete bounded-32 chain as jobs `34921327`,
  `34921338`, `34921340`, `34921341`, `34921346`, and `34921348` through
  `34921353`. The one-time acceptance check found all ten fixed array elements
  and free running with the requested 96 CPUs and 375 GiB per node; all
  downstream compute, QC, hard-validation, and direct-aggregation jobs were
  pending on their intended `afterok` dependencies. This records scheduler
  acceptance only, not scientific completion. The durable submission metadata
  is `logs/second_wave_dynamics/v2-screening-bounded32/submission_20260802T192026Z.json`.

## 2026-08-02

### Split screening into an unbounded-total v2 result line

- Preserved the completed `v1` result tree as an immutable historical baseline.
  Its closure results remain the active closure line, while its screening
  results are retained only for comparison rather than overwritten.
- Added the screening-only
  `config/experiments/second_wave_dynamics_screening_unbounded.json` contract
  with version `v2-screening-unbounded`, a separate output/log namespace, and an
  independent configuration-owned runtime manifest. Snakemake now selects a
  formal configuration with `second_wave_config`; all four BSCC launchers use
  the corresponding `SECOND_WAVE_CONFIG` environment value and derive the
  version, axes, artifact roots, and manifest from that file.
- Kept the fixed-total screening study at the original `100 x 100` R0-total
  resolution, but removed policy-level total ceilings from v2 `free` and
  `buffer`. A pilot envelope audit showed that a free-screening objective can
  keep improving at the boundary and have only a total-to-infinity infimum.
  Those stages therefore use audited finite envelopes starting at `1.0`,
  doubling through at most six expansions to `64.0`. A larger interior guard
  with no material objective improvement certifies a finite-total optimum. When
  the best policies remain boundary-active, two consecutive expansions with
  converged objectives instead identify an asymptotic infimum and explicitly
  mark that no finite-total optimum was found. If neither contract is met,
  `64.0` remains a numerical failure envelope rather than a policy cap and the
  cell raises a hard error.
- Added `total_search` and `total_search_audit` provenance for successful
  adaptive searches, including each attempted ceiling, used total, boundary
  diagnostics, objective change/convergence streak, consensus result, method,
  timing, and guard comparison. Summary flags distinguish finite optima from
  asymptotic infima; the latter also retain the normalized population-weighted
  policy direction. Candidate reuse across envelopes is confined to one cell
  and does not reintroduce neighboring-parameter warm starts.
- Defined the v2 canonical lattice as 90,300 result cells: 30,000 fixed, 300
  free, 30,000 vaccination, and 30,000 buffer. This entry records the
  implementation and active execution contract; it does not claim that v2 has
  completed, passed validation, been aggregated, or been synchronized.
- The first v2 submission (`34915127` fixed array and `34915128` free) exposed a
  scheduler-resource error rather than a scientific failure: each exclusive
  96-CPU node job had been limited to 4000 MiB total, reached that cgroup limit
  in about three minutes, and was killed for OOM. The eight unrunnable dependent
  jobs were explicitly cancelled. The durable launcher now requests one task
  with 96 CPUs and the full 375 GiB schedulable node memory, rejects allocations
  below the 384000 MiB/2-GiB-per-worker contract, and records the resource
  allocation before Snakemake starts. Replacement fixed/free stages force
  recomputation so no stale-provenance partial file is reused.
- Submitted the complete replacement chain as jobs `34917725` through
  `34917734`, with the failed-attempt relationship recorded in
  `submission_20260802T144910Z.json`. The one-time scheduler acceptance check
  confirmed 96 CPUs and 375 GiB for every compute job, three CPUs for each v2 QC
  shard launcher, six for the hard validator, and four for direct aggregation.
  This is an accepted-submission record only, not a completion claim. The
  repaired runtime passed 39 focused experiment tests, shell syntax checks,
  configuration resolution, and all 79 manifest hashes before deployment.

### Added age-targeted non-home distancing as a third source-level NPI

- Added the independent public `nm_sir_age_targeted_distancing` model rather
  than combining two contact-control setters in the existing setting-closure
  model. For age activity reductions (c_i), it leaves home unchanged and
  applies (D(1-c)M_{nonhome}D(1-c)) to school, work, and other contacts,
  preserving population-weighted reciprocity for reciprocal inputs.
- Added stateless multi-phase final-state calculations plus free-total and
  fixed-total optimization problems. The fixed total is the actual deleted,
  population-weighted non-home contact fraction, so its equality surface is
  quadratic rather than the setting closure's linear resource plane. The
  degenerate full-removal endpoint is represented canonically by an all-one
  fixed-bound strategy so the generic constrained backend does not fail on a
  zero constraint Jacobian.
- Added an explicit eight-age to four-policy-band helper for `0-19`, `20-39`,
  `40-59`, and `60+`, while keeping identity age controls as the generic
  default. Uniform activity reduction supplies the exact feasible relation
  (c=1-\sqrt{1-T}).
- Added focused model, Torch-gradient, resource, nonlinear-constraint, and
  multi-phase workflow tests. The completed production experiment remains
  configured only for setting closure and screening; it was neither changed
  nor rerun for this source-level addition. The complete local software suite
  passed with `362 passed` after the change.
- Added and ran a notebook-owned `10 x 10` fixed-total preview of the new
  strategy for first/second absolute infections, deaths, and YLL. Its
  cell-independent Sobol/local/DE search conditionally adds a second DE seed
  and four-chart DIRECT audit when the primary methods disagree. The accepted
  run produced 600 selected records in 232 seconds with a maximum resource
  residual of `5e-16`; independent objective-value consensus was retained for
  588 records and the remaining 12 are visibly marked rather than presented as
  certified unique optima. The formal experiment and server outputs were not
  changed. The allocation visualization was subsequently reorganized into six
  objective/phase-specific age-strip figures: each total is a panel, R0 is the
  horizontal axis, and all four policy age groups share the vertical axis. A
  render-only path regenerated these figures from the validated table without
  rerunning optimization and recorded separate optimization/render source
  hashes.

### Established mandatory server submission and monitoring policy

- Added `docs/ServerSubmissionPolicy.md` as the binding BSCC preflight,
  dependency, submission handoff, monitoring, completion, synchronization, and
  time/accounting contract; `AGENTS.md` now requires it before every `sbatch`.
- Required all currently knowable transitions to be scheduler-resident, followed
  by one acceptance check and an immediate job-ID/log-path handoff instead of
  foreground polling. Explicit automatic completion uses a background wake;
  otherwise the task resumes later from recorded job IDs.
- Prohibited production-scale full-DAG dry-runs over the 180,600-cell result
  tree, distinguished diagnostic QC from the hard validator's executable gate,
  and required final reports to separate compute, queueing, postprocessing,
  dry-run, synchronization, node-hours, and CPU-hours.

### Completed, aggregated, and synchronized the formal production grid

- Completed the four configured stages with 60,000 fixed cells (120,000 result
  records), 600 free cells, 60,000 vaccination cells, and 60,000 buffer cells.
- Passed the complete-output gate in BSCC SLURM job `34903086`, which finished
  `COMPLETED` with exit code `0:0` in `21:47`. Its certificate reported
  `passed=true`, 180,600 expected, actual, and validated files, zero hard
  errors, and 6,354 retained consensus warnings.
- Completed direct aggregate job `34903179` with state `COMPLETED`, exit code
  `0:0`, and elapsed time `28:03`. The fixed, free, vaccination, and buffer
  aggregates reported `(missing_objective_consensus_count,
  retry_result_count)` values of `(645, 9428)`, `(143, 536)`, `(0, 0)`, and
  `(5566, 16189)`, respectively. Vaccination contained 38,310
  `already_below_target` and 21,690 `validated_minimum` results.
- Incrementally synchronized all four result and aggregate output subtrees to
  their matching local paths. A local rerun of the hard validator again
  validated all 180,600 expected files with zero hard errors. This completion
  record does not claim that per-cell logs were synchronized.

## 2026-08-01

### Implemented the four-stage formal second-wave experiment

- Added the configured `fixed`, `free`, `vaccination`, and `buffer` experiment
  stages for cumulative infections, expected deaths, and expected YLL under
  closure and screening. The fixed design uses 100 values
  `R0 = 1.1, 1.2, ..., 11.0` by 100 NPI totals
  `0.01, 0.02, ..., 1.00`; every reported terminal state is absolute
  cumulative rather than a phase increment.
- Defined closure as normalized population-weighted non-home contact reduction
  with home open and separate school/work/other bounds of one. Defined
  screening as four paired-age policy rates (`0-19`, `20-39`, `40-59`, `60+`)
  expanded to eight model ages, with a population-weighted total and no
  artificial per-group cap.
- Configured both infection-time and removal-time survival curves as Weibull
  shape `2.826`, scale `5.665` days, yielding the matching discrete Weibull
  generation-time distribution under the model convention. Recorded Ferretti
  et al., *Science* 368, eabb6936 (2020),
  [DOI 10.1126/science.abb6936](https://doi.org/10.1126/science.abb6936), as
  the generation-time reference and distinguished that reference from the
  experiment's choice to use the fit for both internal clocks.
- Made memory handling explicit: the formal closure first phase preserves valid
  live infection-age history, formal screening begins with zero memory, and all
  phases following a terminal state use zero memory.
- Added cold, cell-independent global search with exact resource geometry,
  deterministic lattices and threshold candidates, SHGO, DIRECT, cell-seeded
  differential evolution, local refinement, strict rescoring, and
  independent-method consensus. No neighboring parameter allocation is used as
  a warm start.
- Added Snakemake cell manifests, stage aggregation, a Windows-compatible local
  route, and a BSCC node launcher that fills the assigned CPUs with one-thread
  independent cells. Results and logs remain under the experiment-owned
  `experiments/outputs/second_wave_dynamics/v1/` and `experiments/logs/` trees;
  formal rules generate data only.
- Added `experiments/second_wave_dynamics/qc.py` for read-only partial or
  completed-stage summaries and `experiments/slurm/second_wave_qc.sbatch` for
  six concurrent NPI/objective audits. The stage-specific QC contract treats
  missing method consensus as expected for vaccination, not as a malformed
  result.
- SLURM job `34902612` showed that constructing the full Snakemake aggregate DAG
  did not scale to the 180,600-cell production lattice and timed out. The
  full-DAG dry-run launcher and its proposed gate were therefore removed.
- Replaced that gate with
  `experiments/validation/validate_second_wave_outputs.py` and
  `experiments/slurm/second_wave_validate.sbatch`, which enumerate canonical
  coordinates directly and hard-check result integrity, current provenance,
  the 64-file runtime bundle, and fixed-stage dependencies. Added
  `experiments/slurm/second_wave_aggregate_direct.sbatch` to run the four Python
  stage aggregators in parallel without any path that can schedule cells. At
  that point, production validation and direct aggregation had not yet run.
- Added the audited runtime dependency manifest at
  `config/experiments/second_wave_dynamics_code_manifest.sha256`; all four
  active SLURM launchers verify it with `sha256sum` before their configured
  action. No automatic manifest generator was added, so a covered-file change
  requires a fresh audit of the complete runtime dependency closure and a
  rebuilt manifest rather than reuse of the old hashes.
- Documented minimal remote transfer of the required code, configuration,
  workflow, and processed mixing/risk inputs, followed by validation and
  synchronization of completed result subtrees back to their matching local
  paths. At that stage, the workflow implementation was complete but the
  production grid had not yet received its later completion certificate.

### Established documentation governance

- Expanded `README.md` and `README.zh-CN.md` into complete current-project entry
  points covering scientific scope, active data, module ownership, environments,
  commands, and artifact locations.
- Added this project history and `docs/DocumentationMaintenance.md`.
- Connected the documentation update matrix to `AGENTS.md`, so future Codex
  changes must assess and update affected records in the same task.

### Retired the repository-level scripts layer

- Archived the former `scripts/` directory locally as
  `archive/scripts_20260801/`.
- The archived shard merger was notebook-specific and did not justify a generic
  active script layer.
- Updated the architecture to state that the project has no active root-level
  `scripts/` directory.

### Made runtime artifacts domain-owned

- Retired repository-root `logs/` and `outputs/` directories.
- Assigned data logs to `data_pipeline/logs/`, pytest logs and temporary state
  to `tests/`, notebook logs/results to `notebooks/logs/` and
  `notebooks/outputs/`, and formal experiment artifacts to
  `experiments/logs/` and `experiments/outputs/`.
- Removed the independent `smoke_tests/` package and workflow tier. Fast
  software checks now belong in pytest; small scientific runs use ordinary,
  explicitly named notebook or experiment parameters.
- Added repository-layout regression tests for the domain-owned artifact roots.

### Consolidated the active NPI model surface

- Retained the open `nm_sir` baseline plus exactly two controlled model
  families: age-region setting closure and age-group screening.
- Archived residence-density, double-sided contact, and left-sided contact
  closure implementations, their focused tests, and dependent validation
  notebooks under `archive/retired_closure_strategies_20260801/`.
- Kept reusable closure and screening calculations separate from numerical
  optimizer backends and formal study entry points.

### Added mortality and YLL data contracts

- Added pinned Levin et al. (2020) IFR acquisition, preprocessing, metadata, and
  independent validation.
- Added 2019 life-expectancy acquisition from WHO, Taiwan MOI, and Hong Kong
  C&SD, including explicit official-source fallbacks and provenance.
- Added processing for country life-expectancy anchors, WPP-compatible age
  weights, eight model-age YLL weights, and expected YLL per infection/death.
- Integrated IFR and life-expectancy/YLL products into the active Snakemake
  preprocessing and validation DAG.

### Aligned local and server analysis environments

- Standardized the local and server-compatible manifests on Python 3.13.14 and
  the same pinned analysis dependency set.
- Kept PyTorch 2.6.0 as CPU wheels in the shared compatibility environment.
- Kept Snakemake isolated in its own project-local environment; the verified
  local workflow version is 9.22.0.

### Validated cell-independent fixed-total NPI optimization

- Added a single-cell optimizer benchmark at the formal-grid point `R0=5.0`,
  NPI total `0.70`; a feasible-domain scan selected this point because both
  closure and screening cross the reopened `Rt=1` threshold there.
- Replaced reliance on a single successful global solver with an exact
  contribution-domain lattice, cell-local threshold roots, smooth first-wave
  optimization constrained to the `Rt=1` boundary, multi-chart SHGO and
  DIRECT, fixed cell-derived differential-evolution seeds, and strict
  independent recomputation. No neighboring-grid policy initializes a search.
- The former SHGO-first baseline missed the second-wave infection optimum by
  about 285,000 cumulative infections for closure and 84,000 for screening at
  the stress cell. After threshold-boundary refinement, four independently
  counted methods and the high-resolution reference agreed within two
  cumulative infections and also agreed on the allocation at the configured
  tolerance.
- Kept objective-value agreement separate from allocation agreement and now
  exports near-optimal policy ranges rather than declaring a numerically
  arbitrary unique allocation. At that validation stage, only fixed-total
  first/final problems were covered; the free-total buffer problem had not yet
  received its later formal compact-domain specification and benchmark.

### Promoted fixed-total global optimization contracts into `src`

- Added an exact generic fixed-weight resource domain with projection,
  vertices, cyclic charts, deterministic lattices, and polygon triangulation
  for capped two-dimensional closure planes. Screening remains uncapped except
  for the finite bounds mathematically implied by its fixed total. Weight
  vectors whose dynamic range cannot be resolved safely in float64 are rejected
  up front instead of producing a silently collapsed domain.
- Added cell-derived deterministic SHGO, DIRECT, differential-evolution, and
  local-polish proposal methods plus failure isolation, strict candidate
  rescoring, constraint audits, near-optimal allocation distance, and
  consensus grouped by independent algorithm family. Solver status alone no
  longer accepts or rejects a finite incumbent, and singleton cells do not call
  SciPy. Auxiliary boundary-polish constraints are audited before a candidate
  can enter the main problem audit, and level-set neighbor pairing uses a
  policy-geometry KD-tree instead of a quadratic all-pairs scan.
- Added the formal three-control non-home closure and four-policy-band
  screening builders. They expand to the existing four-setting and eight-age
  model contracts, optimize absolute cumulative final states, and share an
  explicit zero-memory first-phase default without breaking the general legacy
  builders.
- Added reusable post-terminal susceptible and reopened reproduction-number
  diagnostics, including monotonic validation against the initial absolute
  cumulative state. The generic level-set search remains
  epidemiology-agnostic; experiments supply the `Rt=1` callback and may polish
  its smooth first-wave boundary problem before strict full-reopening
  recomputation. Formal screening uses zero initial infection-age memory;
  preserving live memory is rejected until a candidate-specific screening
  history transformation exists.
- Verified the integrated public APIs, backward-compatible builders, numerical
  geometry, global/local orchestration, model workflows, and data code with the
  complete test suite (`306 passed`).

## 2026-07-31

### Reduced the active data scope to age-based inputs

- Retired spatial city/province contact acquisition, preprocessing,
  configuration, tests, workflow rules, and generated artifacts to
  `archive/spatial_contacts_20260731/`.
- Kept only age contacts, age populations, IFR, and the subsequently added life
  expectancy/YLL inputs in the active data surface.
- Re-established raw and processed age contact/population and IFR products
  through the maintained acquisition and preprocessing code paths rather than
  treating manually retained files as authoritative.

### Established the active age-region data contract

- Pinned Prem et al. (2017) setting-specific contact workbooks and WPP 2019
  population-by-age inputs.
- Defined the active v3 catalogue as 150 aligned regions, four settings, and
  eight age groups, while retaining published-derived and reciprocal contact
  variants with metadata and validation receipts.

## Earlier foundation

- Split the former mixed public utility surface into explicit packages for
  epidemiology, final-state prediction, optimization, model behavior, data
  loading, and shared support code.
- Recorded legacy-to-current API mappings and intentional contract improvements
  in `docs/LegacyFuncMigration.md`.
- Established Snakemake as the outer controller for configured data products and
  pytest as the software-correctness layer.

## Recording future changes

Follow `docs/DocumentationMaintenance.md`. Add a dated entry for material
changes to scientific behavior, public APIs, data contracts, workflow topology,
environment compatibility, repository structure, or artifact ownership. Routine
formatting, comment-only edits, and internal fixes with no durable project-level
effect do not need a history entry.
