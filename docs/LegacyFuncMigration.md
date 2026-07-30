# Legacy `func.py` migration map

The external legacy utility file is read-only and is not imported by this
project. Its mixed responsibilities are represented by the following explicit
APIs. Legacy aliases are intentionally not retained because several old
signatures used ambiguous positional parameters.

| Legacy function | Current API or implementation |
|---|---|
| `order_index` | `epidemiology.group_indices_by_priority` |
| `add_list_to_dict` | `support.utilities.ensure_list_entry` |
| `calc_equity` | `epidemiology.normalized_allocation_inequity` |
| `split_int` | `support.utilities.split_integer` |
| `mulf` | `epidemiology.infection_probability_from_exposures` |
| `lambda_eff_weibull` | `epidemiology.effective_infectiousness_weibull` |
| `lambda_eff_inc_weibull` | `epidemiology.conditional_effective_infectiousness_weibull` |
| `get_mean_from_weibull` | `epidemiology.weibull_mean` |
| `get_mean_from_gamma` | `epidemiology.gamma_mean` |
| `get_mean_from_lognormal` | `epidemiology.lognormal_mean` |
| `get_beta_from_weibull` | `epidemiology.weibull_scale_from_mean` |
| `get_beta_from_gamma` | `epidemiology.gamma_scale_from_mean` |
| `get_beta_from_lognormal` | `epidemiology.lognormal_mu_from_mean` |
| `get_mean_from_cum` | `epidemiology.weibull_generation_interval_mean` |
| `srv_exponent` | `epidemiology.exponential_survival` |
| `srv_weibull` | `epidemiology.weibull_survival` |
| `srv_gamma` | `epidemiology.gamma_survival` |
| `srv_lognormal` | `epidemiology.lognormal_survival` |
| `srv_beta` | `epidemiology.beta_survival` |
| `srv_delta` | `epidemiology.deterministic_survival` |
| `lambda_eff_srv` | `epidemiology.effective_infectiousness_from_survival` |
| `get_mean_from_srv` | `epidemiology.discrete_mean_from_survival` |
| `get_haz_from_srv` | `epidemiology.hazard_from_survival` |
| `get_dist_from_srv` | `epidemiology.pmf_from_survival` |
| `get_srv_from_haz` | `epidemiology.survival_from_hazard` |
| `get_gen_srv` | `epidemiology.generation_interval_survival` |
| `generate_imm_dist` | `epidemiology.immunity_survival` |
| `get_head` | `support.utilities.reverse_history_stop`, reused by `HelpersMixin` |
| `get_tail` | `support.utilities.available_history_length`, reused by `HelpersMixin` |
| `get_alloc` | `epidemiology.allocate_vaccine_with_priority` |
| `get_mixed_steady_state` | `epidemiology.solve_homogeneous_final_size` |
| `get_r0_from_mixed_steady` | `epidemiology.reproduction_number_from_final_size` |
| `get_steady_state` | `epidemiology.solve_contact_network_final_size` and `solve_multigroup_final_size` |
| `find_g` | `epidemiology.growth_rate_from_survival` and `growth_rate_from_infectiousness_kernel` |
| `find_g_from_gen` | `epidemiology.growth_rate_from_generation_survival` and `growth_rate_from_generation_pmf` |
| `find_weibull_beta_from_g` | `epidemiology.calibrate_weibull_generation_scale` |
| `find_weibull_coef_from_g` | `epidemiology.calibrate_common_weibull_time_scale` |
| `calc_r0_from_g` | `epidemiology.reproduction_number_from_survival` and `reproduction_number_from_infectiousness_kernel` |
| `get_k_from_steady` | `epidemiology.calibrate_transmission_scale_from_final_size` |
| `binary_search` | `support.numerics.solve_monotone_target` |
| `calc_r0` | `epidemiology.reproduction_number_from_weibull_generation_interval` |
| `fit_g` | `epidemiology.fit_exponential_growth` returning `GrowthFitResult` |

## Intentional contract improvements

- Tail handling is explicit through `append_zero`, `preserve`, and
  `require_zero`; raw model inputs default to the model's `append_zero`
  normalization, while callers reproducing a legacy standalone finite-window
  calculation can request `tail_policy="preserve"`.
- After survival first reaches zero, `hazard_from_survival` returns zero for
  later conditionally undefined intervals; the legacy helper filled those
  intervals with one.
- Distribution means and Weibull closed forms use keyword-only parameters where
  the legacy positional order was easy to confuse.
- `discrete_mean_from_survival` is a left-endpoint discrete mean and requires a
  terminal-zero curve. Continuous Weibull means and Laplace transforms remain
  separate APIs.
- `beta_survival` removes the old `step` argument because it cancelled during
  support normalization, and it applies a maximum output length.
- Final-size, Euler-Lotka, and calibration routines are deterministic, bounded,
  and terminate with explicit exceptions instead of random restarts or infinite
  loops.
- `reproduction_number_from_weibull_generation_interval` and
  `calibrate_weibull_generation_scale` use the continuous Weibull Laplace
  transform rather than the legacy functions' arbitrary truncated grid.
- Finite-grid common Weibull calibration scans for all crossings and tangent
  roots because truncation can make the objective non-monotone; callers choose
  `smallest`, `largest`, `closest_to_one`, or `raise` when roots are ambiguous.
- `fit_exponential_growth` replaces the non-identifiable four-parameter curve
  with an identifiable amplitude/rate/baseline model and does not depend on
  scikit-learn.
- An empty `priority_groups` input now means “no special priority” and allocates
  proportionally across all groups; the legacy function returned `None`.
