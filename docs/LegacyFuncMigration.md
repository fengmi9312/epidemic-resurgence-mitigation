# Legacy `func.py` migration map

The external legacy utility file is read-only and is not imported by this
project. Its mixed responsibilities are represented by the following explicit
APIs. Legacy aliases are intentionally not retained because several old
signatures used ambiguous positional parameters.

| Legacy function or family | Current contract |
|---|---|
| `mulf` | `src.epidemiology.infection_probability_from_exposures` |
| `srv_weibull` | `src.epidemiology.weibull_survival` |
| `get_mean_from_weibull` | `src.epidemiology.weibull_mean` |
| `lambda_eff_srv` | `src.epidemiology.effective_infectiousness_from_survival` |
| `get_haz_from_srv` | `src.epidemiology.hazard_from_survival` |
| `get_gen_srv` | `src.epidemiology.generation_interval_survival` |
| `get_steady_state` | `src.epidemiology.solve_multigroup_final_size` |
| `get_head`, `get_tail` | Internalized in the dynamics capability shared by both public models; there is no public history-index utility. |
| `add_list_to_dict`, `split_int`, `binary_search` | Retired; the active closure workflow has no public generic utility replacement. |
| Gamma, lognormal, beta, delta, exponential, and inverse-parameter helpers | Retired; the active model uses the explicit Weibull survival contract only. |
| Homogeneous/contact-network final-size calibration helpers | Retired; the active API keeps only the multigroup solver and direct R0 calibration in the formal context builder. |
| Growth, Euler-Lotka, and curve-fit helpers (`find_g*`, `calc_r0*`, `fit_g`) | Retired; they are not exported by `src.epidemiology`. |
| Allocation and immunity helpers (`order_index`, `calc_equity`, `generate_imm_dist`, `get_alloc`) | Retired with the non-closure strategies. |

## Former project API replacements

| Removed project API or structure | Current contract |
|---|---|
| `nm_sir_age_region_closure`, the former config-bus/helper/accessor mixin tree, `get_attr`, `get_dist`, `get_val` | `AgeRegionClosureModel`, explicitly composed from contacts, closure, pre-vaccination, and dynamics mixins and exposed through named properties and methods |
| `nm_sir_age_region_screening`, the former standalone screening model and screening problem package | `AgeRegionScreeningModel`, explicitly composed from contacts, screening, pre-vaccination, and dynamics mixins. It fixes the model at eight age groups, exposes four `[0, 1]` screening rates for `0-19`/`20-39`/`40-59`/`60+` through the map `[0, 0, 1, 1, 2, 2, 3, 3]`, accepts one shared or four band-specific unit-survival curves, and keeps pre-vaccination eight-dimensional. Its named APIs are `set_screening_rates`, `clear_screening`, and stateless `effective_infectiousness_for_screening`. The active `free_screening_dynamics/{v5,v6,v7}`, `first_opt_screening_dynamics/{v5,v6,v7}`, and `second_opt_screening_dynamics/{v5,v6,v7}` profiles construct their own small optimization problems and use `src.optimizers.screening` only for fixed-total geometry. All use shape 3 in `q(tau) = exp[-(tau / scale)^3]`: v5, v6, and v7 use scales `2.6153859309891234`, `3.477820939284191`, and `4.198179362913628` days for 90%, 80%, and 70% unit-rate effective-infectiousness reductions. Superseded formal screening versions are archived and are not current selectors; no legacy alias or generic screening framework is active. |
| `PrevacMixin`, `calc_param_from_prevac_strategy`, `set_prevac` | `PrevaccinationMixin.preview_prevaccination`, both public models' `set_prevaccination`, and the named `prevaccination_coverage`, `vaccine_efficacy`, `effective_immunization`, and `epidemic_total` properties |
| Generic age-closure/screening problem builders and target selectors | Each focused experiment constructs a small `OptimizationProblem` around its own policy evaluator; `src.age_region_closure` maps closure and predicts phases, while `src.optimizers.screening` only generates four-control fixed-total starts. |
| `predict_zero_memory_final_state*` and terminal-separated parameter wrappers | `final_state_parameters_after_terminal` followed by `predict_final_state` or `predict_final_state_sequence` |
| `final_state_value` and phase-target selectors | Read `FinalStateSequenceResult.cumulative` or `.incremental` explicitly; formal objectives are evaluated in `PolicyEvaluator`. |
| `src/optimizers/lightweight.py`, `resource_domain.py`, and slack charts | `src/optimizers/search.py` plus geometry-only `src/optimizers/closure.py` and `src/optimizers/screening.py`; free closure/screening searches use `[0, 1]^3`/`[0, 1]^4`, and fixed searches add one weighted-total equality. |

## Intentional contract improvements

- Tail handling is explicit through `append_zero`, `preserve`, and
  `require_zero`; the model normalizes raw survival inputs with `append_zero`.
- `hazard_from_survival` returns zero after survival has already reached zero,
  rather than assigning an arbitrary hazard to conditionally undefined later
  intervals.
- `weibull_mean` uses keyword-only shape and scale arguments.
- `solve_multigroup_final_size` is bounded and deterministic and raises an
  explicit exception if it cannot converge.
- Model history, closure mapping, and phase transitions have named APIs instead
  of positional utility functions. Removed legacy names are not kept as aliases.
- The active API is selected by the closure workflow's actual needs. A function
  having once received a clean replacement is not sufficient reason to keep it
  public after its only caller is retired.
