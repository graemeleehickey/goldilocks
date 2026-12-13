# Changelog

## goldilocks 1.1.0

Version 1.1.0 adds reusable trial paths for calibrating stopping rules
and prespecified changes in endpoint timing. Simulate every planned look
once, then compare candidate rules without repeating predictive
imputation or model fitting.

For changing endpoints, success prediction uses observed follow-up
through the current endpoint, while futility prediction uses a separate
model fitted to available follow-up through the eventual final endpoint.
Both respect the interim calendar date.

### New features

- [`plot_sim_stopping()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_stopping.md)
  now accepts inside or coordinate-based legend positions, legend
  formatting options, y-axis limits and titles, and custom ticks and
  labels. The existing outside legend and y-axis range remain the
  defaults; `ylim = NULL` fits the tallest bar with headroom for labels.
- Added `method = "km-wald"` for single-arm testing against a fixed
  event-risk performance goal `0 < h0 < 1`. The untransformed Wald test
  uses Kaplan-Meier event risk and Greenwood variance, with all three
  alternatives. It retains observed censoring, counts events at the
  endpoint, and reports zero variance or unsupported follow-up as
  non-estimable. Interim predictive imputation, complete trial paths,
  and endpoint-specific performance goals are supported. Final
  multiple-imputation pooling is unavailable; complete final outcomes
  use the direct test with either imputation flag.
- Summaries and plots now omit immediate-success information when the
  stored design disables that rule at every look. Enabled rules remain
  visible even when no trial stops for immediate success. Raw simulation
  results and diagnostic fields are preserved.
- [`sim_trial_paths()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_paths.md)
  evaluates every planned interim look regardless of hypothetical
  stopping decisions. It retains unthresholded predictive scores for the
  current and maximum cohorts, plus final analyses and calendar metrics
  for each possible stopping cohort and maximum *N*.
- [`apply_stopping_rules()`](https://graemeleehickey.github.io/goldilocks/reference/apply_stopping_rules.md)
  evaluates candidate `Fn`, `Sn`, `Qn`, and `prob_ha` values using saved
  trial paths. It preserves strict boundary comparisons and the priority
  of immediate success, expected success, binding futility, and
  continuation. Results support the existing operating-characteristic
  summaries, calendar-time summaries, and simulation plots, with
  optional per-look traces.
- [`sim_horizon_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_trials.md)
  simulates nondecreasing endpoint horizons by interim enrollment size
  and skips unreached looks. An expected-success stop fixes the enrolled
  cohort and its endpoint for final analysis; a failed final analysis
  does not restart enrollment or extend the endpoint.
- [`sim_horizon_paths()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_paths.md)
  now defaults to `horizon_scope = "scheduled"`: current-cohort success
  is evaluated only at each look’s scheduled endpoint, while
  maximum-cohort futility still uses `final_horizon`. Saved paths
  support comparisons of `Fn`, `Sn`, `Qn`, and `prob_ha` with the
  schedule fixed. Select `horizon_scope = "all"` to compare endpoint
  schedules as well. Direct simulation also omits unused current-cohort
  analyses. Shared calculations agree between both scopes and direct
  simulation for the same horizons, settings, and seed. The allocation
  of random draws has changed for simulations with multiple horizons, so
  earlier seeded results can change; previously saved paths retain their
  original calculations and coverage of all horizons.
- `endpoint_schedule` defines the interim looks and endpoint times;
  `final_horizon` defines the maximum-*N* endpoint, every futility
  prediction, and planned outcome collection from enrollment. Event and
  dropout histories are generated once and re-censored for each
  analysis. `dropout_horizon` fixes the time at which `prop_loss` is
  defined.
- Success and futility models use separate Gamma updates when their
  horizons differ. An endpoint inside a hazard interval retains that
  interval’s hazard parameter and prior, but success updating uses only
  events and exposure through the endpoint. `horizon_settings` allows
  endpoint-specific null values, RMST restrictions, and beta priors.
- Path-based results report `success_at_max` and
  `futility_and_success_at_max`. The latter is the joint event of
  binding futility and counterfactual success at maximum *N* and the
  final endpoint.
  [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  reports its probability, Monte Carlo standard error, confidence
  interval, and available and missing comparison counts, separately from
  ordinary `stop_futility`. Horizon results also identify the selected
  endpoint and its analysis and decision times.
- Saved paths retain design settings, priors, posterior diagnostics,
  random-number settings, runtime versions, and calculation failures. A
  trial is excluded only when a failed calculation is needed for the
  candidate’s actual outcome; unavailable counterfactual final analyses
  are reported separately. Paths can be saved and restored with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html).
- Explicit seeds preserve the caller’s random-number state and reproduce
  trial paths across sequential, fork, and PSOCK computation.

### Scope and compatibility

- Building the package no longer requests OpenMP, BLAS, LAPACK, or
  Fortran libraries for the C++ log-rank test. The package requires
  `dplyr` 1.0.0 or later, and running its tests requires `testthat`
  3.2.0 or later.
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now retains the original trial number in `sims$trial`, matching
  `traces$trial` and `failures$trial`. Successful trials keep their
  original numbers when other trials fail, with or without decision
  traces.
- Adding trial identifiers preserves the design information attached to
  `sims`, including whether immediate-success stopping is enabled. The
  saved endpoint-horizon example also includes its direct three-trial
  illustration, so routine builds compare results calculated together
  rather than requiring exact agreement with a new simulation on another
  system.
- Binary analysis methods (`"bayes-bin"`, `"riskdiff-wald"`, and
  `"riskdiff-fm"`) now default to direct Bernoulli endpoint imputation
  when `binary_imputation` is omitted or `NULL`. This is recommended
  because the completed-data analysis discards event times. Explicit
  `"event-time"` remains available, and both horizon simulation
  functions now expose the same choice. Survival methods continue to use
  event-time imputation. The predictive model and endpoint distribution
  are unchanged, but results from a particular random seed can change;
  select `"event-time"` explicitly to reproduce earlier simulations.
  Previously saved paths retain their original calculations and
  imputation settings.
- Simplified simulation summaries by removing support for arbitrary
  grouping. Use
  [`dplyr::ungroup()`](https://dplyr.tidyverse.org/reference/group_by.html)
  before calling
  [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  or
  [`summarise_calendar_time()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_calendar_time.md).
  Comparisons between scenarios and calendar-time summaries by stopping
  reason remain available.
- [`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_trial_data()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_data.md)
  are the preferred names for simulating one adaptive trial and
  generating participant-level trial data, respectively.
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_comp_data()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_data.md)
  remain exported aliases with identical arguments and calculations and
  no deprecation warnings. Examples, vignettes, and reference links use
  the new names.
- Internal analysis and prediction functions use consistent names, with
  `comp`, `post`, and `cond` abbreviating completed, posterior, and
  conditional. These renames do not change statistical calculations or
  simulation results.
- [`prob_to_haz()`](https://graemeleehickey.github.io/goldilocks/reference/prob_to_haz.md)
  is the preferred name for converting cumulative event probabilities to
  piecewise hazards.
  [`prop_to_haz()`](https://graemeleehickey.github.io/goldilocks/reference/prob_to_haz.md)
  remains an alias with the same arguments and calculations. Examples,
  vignettes, and reference links use the new name.
- Within a set of trial paths, the generating model, analysis method,
  priors, null margins, allocation, look sizes, maximum sample size, and
  Monte Carlo settings are fixed. Changes require new paths. Interim
  looks precede maximum *N*; the maximum-*N* final analysis follows
  follow-up. Candidate outcomes from shared paths are paired by trial,
  so comparisons should use paired uncertainty calculations.
- The development `trial_offset` argument has been removed. Use
  different explicit seeds for separate batches and retain a batch
  identifier when combining results, since trial numbering starts at 1
  in each call. Seeded results previously obtained with the default
  offset are unchanged, and previously saved paths remain usable for
  applying stopping rules.
- The development endpoint-horizon functions no longer require separate
  `interim_look`, `endpoint_horizons`, or `followup_horizon` arguments.
  The separate collection summaries `collection_ready_time`,
  `planned_collection_time`, and `collection_person_time` have also been
  removed; analysis and decision times remain available.
- Complete paths use separate trial and stage streams, so their results
  need not match ordinary simulations with the same seed. Horizon
  designs retain existing analysis-method restrictions. Endpoint
  schedules are prespecified; choosing extensions from observed interim
  results is outside their scope.
- For `method = "bayes-surv"` with `empty_interval = "prior"`, both
  `imputed_final` flags now use the observed-data posterior under
  `prior_surv_final`, retaining events and censored exposure. Averaging
  completed-data posterior probabilities and mean effects under this
  same model and prior targets those summaries directly, making final
  imputation redundant. Final precision is controlled by `N_mcmc`;
  `N_impute` continues to control interim prediction. The posterior
  target is unchanged, but seeded results can change because the nested
  final calculation is removed. Regenerate saved Bayesian survival paths
  to use this calculation. Interim predictive calculations, other
  analysis methods, and the other empty-interval policies are unchanged.

### Documentation and verification

- The stopping-rule calibration, endpoint-horizon, inspIRE, and
  reMARQable vignettes use saved results for their larger simulations.
  Package builds regenerate tables and figures from those results. The
  vignettes retain the simulation settings and seeds.
  `data-raw/vignette-results.R` refreshes the results and records the
  source and software versions. ADVENT, ANTHEM-HFrEF, and ThermoCool AF
  recompute their evaluated simulations on one core during each build.
- The reMARQable vignette uses
  [`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  to illustrate the planned Goldilocks enrollment rules for efficacy
  alone. It explains how the simulation differs from the planned joint
  efficacy and safety analysis and compares two thresholds at 300
  patients, two failure-time patterns, and two enrollment rates.
- The inspIRE vignette uses
  [`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  to illustrate sample size selection for effectiveness alone. It
  explains how to approximate a 13-week blanking period, applies binding
  futility, and distinguishes stopping enrollment for expected success
  from passing the final Bayesian test.
- Improved the wording and clarified the examples in the vignettes.
- Help pages and vignettes explain how to choose posterior draw counts
  using Monte Carlo precision and computing cost, without recommending a
  fixed count. The default remains 1,000. The endpoint-horizon vignette
  also clarifies the roles of predictive and analysis priors, how to
  allow immediate success without an expected-success accrual stop, and
  how `imputed_final` interacts with the analysis method.
- Two-arm Bayesian binary quadrature now checks symmetry and posterior
  mean-variance bounds, with one combined warning per simulation run,
  including parallel runs. Diagnostic counts are retained with the
  results. The integration, probabilities, and stopping decisions are
  unchanged; the checks identify some numerical errors but do not
  establish accuracy when no warning is issued.
- Evaluated vignette simulations use one core to avoid the crashes in
  forked R processes reported by CRAN on older R for Apple silicon.
  Simulation sizes, seeds, and statistical settings are unchanged.
- Website articles include a Print / Save as PDF button and a shared
  print layout for equations, tables, figures, and code, with website
  navigation omitted from the printed article.
- The PROMISE II vignette reconstructs the planned 120-patient design,
  including the SAP’s dropout distribution and final analysis after
  enrollment stops for futility. Reproducible simulations compare power,
  sample sizes, and stopping probabilities with the reported
  calculations, with separate enrollment sensitivity analyses.
- [Calibrating stopping rules from complete trial
  paths](https://graemeleehickey.github.io/goldilocks/articles/calibrating-stopping-rules.html)
  demonstrates null and alternative paths, candidate evaluation,
  decision traces, saving results, and failure handling. A reproducible
  benchmark compares repeated simulation with complete-path simulation
  and rule application.
- [Technical details of prespecified endpoint
  horizons](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html)
  explains the separate data restrictions, predictive calculations,
  stopping sequence, and error interpretation, with flow charts and
  references.
- [Extending an endpoint from 12 to 18
  months](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-example.html)
  demonstrates the schedule, cumulative event-risk curves, operating
  characteristics, posterior diagnostics, and endpoint-specific margins.
  A scenario with early benefit but equal final risks illustrates which
  successes count as false positives.
- Tests compare constant-horizon results with the fixed-horizon
  procedure for all seven two-arm methods and check that single-arm
  Kaplan-Meier analyses use the specified performance goal at each
  horizon.
- Vignettes write probability-to-hazard formulas explicitly as
  `-log(1 - p)` and use hyperlinks for cross-references.

### Bug fixes

- Futility-only decisions (`Sn = Qn = 1`) now remain available when the
  current-cohort prediction fails but the maximum-cohort prediction is
  valid. This applies to ordinary simulations, observed interim
  analyses, and saved trial paths. Unavailable current-cohort
  predictions are reported as `NA`.
- Fixed conditional event-time imputation when survival probabilities
  are very small. The calculation uses remaining cumulative hazard, with
  the equivalent conditional-survival and inverse-CDF derivations
  explained in the help and technical vignette. The correction also
  applies to final analyses that impute event times; seeded results may
  change.
- Simplified Cox model fitting by removing the compatibility check and
  its cache, while retaining the existing safeguards.
- Bayesian survival analyses now use numerically stable comparisons when
  endpoint event risks approach one. Zero-margin comparisons use
  cumulative hazards directly; nonzero margins retain the
  risk-difference scale, and single-arm comparisons use the
  corresponding cumulative-hazard threshold. The correction applies to
  interim predictive and final analyses, with regression tests for
  extreme risks, margins, and strict comparisons. Regenerate saved
  Bayesian survival paths to use the corrected calculations.
- Fully disabled interim looks (`Fn = 0`, `Sn = 1`, and `Qn = 1`) are
  now skipped in ordinary and horizon simulations, as well as when
  applying rules to saved paths. These looks cannot exclude a trial and
  are omitted from the decision trace. Ordinary simulations with skipped
  looks may give different seeded results because the unused predictive
  draws are no longer generated.
- Frequentist risk-difference analyses (`method = "riskdiff-wald"` or
  `"riskdiff-fm"`) require `-1 < h0 < 1`, rejecting the degenerate
  boundary null values. Bayesian probability-scale margins retain their
  existing inclusive bounds.
- `N_mcmc` is required to be a positive integer only for analyses that
  use posterior draws: `method = "bayes-surv"` and
  `method = "bayes-bin"` with `bin_method = "mc"`. Other analyses ignore
  it and accept `NULL`, consistently across direct simulation, observed
  interim evaluation, and saved trial paths.
- Block-randomization validation requires `N_total >= max(block)` rather
  than `N_total >= sum(block)`. This permits smaller trials with several
  allowed block sizes while retaining the existing allocation sequence
  for previously valid settings.
- Removed unused intermediate enrollment counts from
  [`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md);
  the reported `N_enrolled` continues to use the final enrolled cohort.
- The internal log-rank calculation now returns a single signed
  statistic when `onlyz = TRUE`.
- Log-rank calculations reject mismatched time and event vectors,
  invalid follow-up times, non-binary or missing event indicators, and
  invalid `onlyz` values before sorting or indexing the data. Fractional
  event indicators are no longer silently converted to integers.
- Log-rank p-values use a direct upper-tail calculation, preserving very
  small probabilities that previously rounded to zero. Comparisons with
  zero variance now return an unavailable p-value instead of 1; trial
  analyses continue to reject these non-estimable comparisons.
- Bayesian binary quadrature probabilities are bounded to \[0, 1\] to
  remove floating-point overshoots in extreme posterior tails. This
  prevents false crossings at `prob_ha = 1` and spurious invalid-score
  failures in saved trial paths.

## goldilocks 1.0.0

CRAN release: 2026-09-09

Version 1.0.0 marks the first stable major release. Highlights include
observed interim evaluation, RMST and Farrington-Manning analyses,
immediate-success stopping, arm-specific priors, and Monte Carlo and
calendar-time summaries.

### Migration from 0.6.0

- Recalibrate designs after updating. Independent exponential dropout,
  the prior-driven empty-interval default, full-horizon Bayesian
  survival analysis, and corrected analysis-prior handling can change
  operating characteristics. Batched imputation also changes some seeded
  Bayesian results.
- `prop_loss` now means the probability of dropout by `end_of_study`
  under an independent exponential distribution, rather than a fixed
  fraction removed from the trial. Values must be in `[0, 1)`;
  `prop_loss = 1` is invalid.
- Empty intervals use their own prior by default. Set
  `empty_interval = "propagate"` explicitly only when the legacy
  adjacent-interval heuristic is intended.
- For Bayesian survival predictions, `prior_surv` generates outstanding
  outcomes and `prior_surv_final` analyzes each completed predictive
  trial as well as the actual final trial. Supply both explicitly to
  separate the roles.
- Replace `method = "riskdiff"` with `"riskdiff-wald"` to retain the
  Wald analysis, or choose `"riskdiff-fm"` for the Farrington-Manning
  score test. The old name remains a deprecated alias. Genuine FM final
  imputation is unsupported, and zero total variance in Rubin pooling is
  non-estimable.
- In direct calls to
  [`sim_comp_data()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_data.md),
  rename `cutpoints` to `generation_cutpoints`. The simulation entry
  points retain `cutpoints` for the analysis partition and accept
  `generation_cutpoints` separately.
- The Monte Carlo defaults are now `N_impute = 500` and `N_mcmc = 1000`.
  Specify them explicitly when reproducing a previous simulation design.
- Log-rank analyses now reject nonzero `h0`. Use a method whose effect
  scale supports the intended nonzero margin.

### New features and improvements

- Internal analysis code is grouped into `analysis_*.R` files, with
  separate files for method implementations, shared calculations, and
  analysis stages. This source reorganization preserves function names
  and calculations.

- `method = "rmst"` adds a two-arm restricted mean survival time
  difference Wald analysis to simulations and observed interim
  monitoring. The fixed `rmst_tau` defaults to `end_of_study`; effects
  and null margins are in time units, with longer event-free time tested
  using `alternative = "greater"`. Observed censoring is retained, and
  final multiple imputation pools RMST differences and Greenwood
  variances using Rubin’s rules. Unsupported positive survival tails and
  zero total variance produce explicit non-estimability errors. A worked
  vignette and reference, calibration, and reproducibility checks
  accompany the option.

- A new calibration vignette demonstrates how to screen a prespecified
  grid of `prob_ha` values against a one-sided type I error target,
  classify candidates using Monte Carlo uncertainty, and independently
  validate a selected threshold with an independent simulation seed
  ([\#67](https://github.com/graemeleehickey/goldilocks/issues/67)).

- Interim monitoring now supports an immediate-success boundary, `Qn`,
  on the same predictive probability used to stop accrual for expected
  success. At each look, the trial declares immediate success when that
  probability is above `Qn`; otherwise it stops accrual and follows
  enrolled participants when it is above `Sn`, stops for futility when
  the predictive probability at the maximum sample size is below `Fn`,
  or continues. The default `Qn = 1` preserves the previous
  three-decision design. A new ThermoCool AF vignette illustrates the
  four-decision design without adding it to the existing worked examples
  ([\#16](https://github.com/graemeleehickey/goldilocks/issues/16)).

- Frequentist binary analyses now require an explicit choice between
  `method = "riskdiff-fm"`, a Farrington-Manning score test that remains
  defined for sparse boundary tables, and `method = "riskdiff-wald"`,
  the previous plug-in Wald test. The former `method = "riskdiff"`
  remains as a deprecated alias for `"riskdiff-wald"` and emits a
  warning. Both explicit methods support nonzero risk-difference margins
  and all three alternatives. Imputed final Wald risk-difference
  analyses use Rubin’s scalar pooling rules and require positive total
  variance. FM final imputation is unsupported.

- For fixed-time binary endpoints, each completed predictive replicate
  is now summarized by the event count and sample size in each arm.
  These are the sufficient statistics for the risk-difference and
  beta-binomial analyses. Identical sufficient statistics are evaluated
  once for deterministic analyses. With `bin_method = "mc"`, every
  replicate continues to receive fresh beta-posterior draws, even when
  its counts match an earlier replicate. Predictive probabilities and
  stopping rules are unchanged. Interim results report how often
  identical completed-data summaries occurred and were reused
  ([\#91](https://github.com/graemeleehickey/goldilocks/issues/91)).

- Interim log-rank, Cox, and Bayesian survival predictions now prepare
  the observed follow-up, event indicators, treatment assignments, and
  imputation positions once per look. Each predictive replicate replaces
  only the follow-up and event values that were imputed, while fixed
  treatment assignments are reused. The completed-data analyses,
  predictive probabilities, stopping rules, and random-number sequence
  are unchanged. This reduces the time and memory required for repeated
  interim analyses without changing the statistical procedure
  ([\#39](https://github.com/graemeleehickey/goldilocks/issues/39)).

- Additional statistical validation now covers piecewise-exponential
  event and conditional-imputation distributions, conjugate Gamma
  posterior moments, frequentist type I error and confidence-interval
  coverage, and invariance to the choice of time unit. Longer non-CRAN
  reference calculations also check predictive probabilities close to
  the futility and expected-success thresholds. Acceptance limits
  reflect Monte Carlo uncertainty and identify the estimand, target,
  estimate, and uncertainty when a check fails.

- Function documentation now states argument types, accepted lengths and
  ranges, defaults, and required inputs more consistently. Titles,
  descriptions, analysis-method explanations, and return values have
  been revised to emphasize their statistical interpretation.

- All `N_impute` completions at an interim look are now generated
  together from the corresponding posterior hazard draws. The
  statistical imputation model and completed-data analyses are
  unchanged, but repeated preliminary work is avoided. Imputations are
  generated in posterior-draw order: current treatment, current control,
  future treatment, then future control. Because all imputations now
  precede the completed-data analyses, a given seed can produce
  different Bayesian results than earlier package versions. Repeated
  runs and supported serial or parallel calculations remain reproducible
  ([\#37](https://github.com/graemeleehickey/goldilocks/issues/37)).

- Bayesian survival calculations now use analysis-interval widths that
  always extend from time zero to `end_of_study`. They are not shortened
  when no participant has yet reached the maximum follow-up time at an
  interim or final analysis. This preserves the specified
  cumulative-hazard estimand while avoiding repeated calculation of the
  same interval widths
  ([\#90](https://github.com/graemeleehickey/goldilocks/issues/90)).

- Repeated Bayesian survival analyses of completed predictive datasets
  now work directly from arm-by-interval event counts and exposure
  times. These are the sufficient statistics for the conjugate Gamma
  posterior. The posterior distribution, treatment-effect calculation,
  empty-interval policy, and reported results are unchanged
  ([\#89](https://github.com/graemeleehickey/goldilocks/issues/89)).

- Documentation now states explicitly that Bayesian binary prediction
  uses a piecewise-exponential Gamma model to impute pending outcomes
  and a separate beta-binomial model to analyze completed endpoint
  statuses. These are separate models rather than one joint Bayesian
  model. Retained analysis information identifies both priors and the
  imputation horizon
  ([\#64](https://github.com/graemeleehickey/goldilocks/issues/64)).

- `prior_surv` and `prior_surv_final` now accept independent
  arm-specific Gamma priors supplied as lists named `control` and
  `treatment` (or `treatment` for a single-arm design). Each arm may use
  one shape-rate pair across intervals or an interval-specific matrix.
  Existing shared priors remain supported and preserve seeded results.
  Individual trial traces and externally evaluated interim looks report
  prior and posterior parameters by arm and interval. Priors remain
  independent; there is no hierarchical or implicit borrowing between
  arms
  ([\#88](https://github.com/graemeleehickey/goldilocks/issues/88)).

- New
  [`evaluate_interim()`](https://graemeleehickey.github.io/goldilocks/reference/evaluate_interim.md)
  applies the same posterior predictive decision rule used by
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  to an observed interim data cut. Follow-up status distinguishes
  events, completed follow-up, pending outcomes, and early censoring.
  The potential number of future participants in each arm is derived
  from `N_total`, observed enrollment, and `rand_ratio`; block details
  and unobserved future assignments are not required. Results include
  predictive probabilities, Monte Carlo uncertainty, allocation and
  imputation summaries, a one-look decision trace, and the design
  information needed for audit
  ([\#81](https://github.com/graemeleehickey/goldilocks/issues/81)).

- [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now allow event-time generation and the predictive model to use
  different piecewise-exponential partitions. `generation_cutpoints`
  defines the intervals for `hazard_treatment` and `hazard_control`;
  `cutpoints` defines the intervals for posterior estimation, predictive
  imputation, Bayesian survival analysis, and interval-specific priors.
  `generation_cutpoints` defaults to `cutpoints`, preserving existing
  calls and seeded results. In direct calls to
  [`sim_comp_data()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_data.md),
  the previous named argument `cutpoints` must now be written as
  `generation_cutpoints`
  ([\#95](https://github.com/graemeleehickey/goldilocks/issues/95)).

- `rand_ratio` and `randomization(allocation =)` now accept vectors
  named `control` and `treatment` in either order. Unnamed vectors
  continue to mean `c(control, treatment)`; unequal unnamed allocations
  warn that names may be required in a future major release. Retained
  analysis information records the control and treatment allocation
  weights in that order.

- `prop_loss` now accepts separate dropout probabilities at
  `end_of_study` for the control and treatment arms through a named
  vector. A single value continues to apply the same dropout
  distribution to both arms. Dropout is sampled separately within each
  randomized arm, and single-arm designs continue to require one value
  ([\#69](https://github.com/graemeleehickey/goldilocks/issues/69)).

- Piecewise event and enrollment times now use the survival
  counting-process convention `(start, stop]`: a time exactly at a
  cutpoint belongs to the interval ending at that cutpoint. Posterior
  sufficient statistics and piecewise enrollment calculations use this
  convention consistently. PWEALL continues to generate continuous event
  times using `[start, stop)` hazard intervals; the two conventions
  differ only at individual boundary points, which have probability zero
  under a continuous distribution
  ([\#70](https://github.com/graemeleehickey/goldilocks/issues/70)).

- Results from
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  and
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now retain all evaluated design and analysis settings, including
  defaults. These values can be saved and supplied to the same function
  with [`do.call()`](https://rdrr.io/r/base/do.call.html) to reproduce
  or modify an analysis without reconstructing the original call
  ([\#86](https://github.com/graemeleehickey/goldilocks/issues/86)).

- [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  now reports the numbers of requested, successfully analyzed, failed,
  and included trials. Every estimated probability and mean sample size
  is accompanied by a 95% Monte Carlo interval. Wilson intervals remain
  informative when no trials, or all trials, have the outcome. The
  optional `max_mcse` criterion warns when a scenario has insufficient
  Monte Carlo precision and distinguishes simulation uncertainty from
  clinical or model uncertainty
  ([\#68](https://github.com/graemeleehickey/goldilocks/issues/68)).

- New
  [`summarise_calendar_time()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_calendar_time.md)
  reports operating characteristics for trial duration, accrual,
  analysis readiness, person-time, peak concurrent follow-up, and
  interim-look timing. Calendar time begins at first enrollment, and the
  requested, analyzed, and failed trial counts remain explicit
  ([\#87](https://github.com/graemeleehickey/goldilocks/issues/87)).

### Bug fixes

- Preserve the selected final test when no outcomes require imputation,
  even with `imputed_final = TRUE`. Genuine FM final imputation is now
  rejected because no validated pooling rule is implemented. FM
  simulations requesting final imputation require zero dropout in both
  arms and reject unsupported configurations before generating trials.
- Rubin pooling now reports a non-estimability error when total variance
  is zero, instead of assigning an infinite test statistic. A zero
  within- or between-imputation component remains supported when total
  variance is positive.
- Bayesian survival predictions now use `prior_surv` to generate
  outstanding outcomes and `prior_surv_final` to analyze each
  hypothetical completed trial, at both the current and maximum sample
  sizes. This permits external evidence in prediction while retaining a
  separate final analysis prior.
  [`evaluate_interim()`](https://graemeleehickey.github.io/goldilocks/reference/evaluate_interim.md)
  now accepts `prior_surv_final` and records both priors. The default
  `prior_surv_final = prior_surv` preserves previous calculations.
  Bayesian survival designs with different priors may change their
  stopping decisions and operating characteristics and should be
  recalibrated.
- Dropout times are now exponential and independent of event times and
  enrollment within each treatment arm
  ([\#61](https://github.com/graemeleehickey/goldilocks/issues/61)).
  `prop_loss = p` specifies `P(D <= end_of_study) = p`, using rate
  `-log1p(-p) / end_of_study`. Observation ends at the first event,
  dropout, or administrative horizon; events before dropout are
  retained. The observed fraction censored by dropout can be lower than
  `p`, and counts vary between trials instead of being fixed by
  [`ceiling()`](https://rdrr.io/r/base/Round.html). Probabilities must
  be in `[0, 1)`; `1` is no longer accepted. Positive dropout
  assumptions change seeded results and operating characteristics;
  `prop_loss = 0` preserves results and RNG use. Vignettes and help now
  explain this interpretation, the migration from the previous
  dependent-censoring mechanism, and the limitations of complete-case
  binary analysis with dropout. Statistical checks cover dropout
  probabilities, event preservation, and Kaplan-Meier recovery with
  common and arm-specific dropout under constant and piecewise event
  hazards.
- Parallel simulations using PSOCK now load `goldilocks` and its
  compiled log-rank calculation correctly on Windows, including when
  vignettes are built from the source package.
- [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  now calculates the probability of reaching the maximum sample size
  from the trial-level stopping indicators. Previously this probability
  could be incorrect because the futility probability and the
  trial-level stopping indicator used the same name during the
  calculation
  ([\#68](https://github.com/graemeleehickey/goldilocks/issues/68)).
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now limits the number of workers to the number useful for the
  requested trials and starts parallel calculation only when there are
  at least two trials per worker. This avoids parallel setup for fewer
  than four trials. Worker processes are closed after an error, and
  timing summaries separate setup time from simulation time
  ([\#93](https://github.com/graemeleehickey/goldilocks/issues/93)).
- A failure in one simulated trial no longer discards the other trials
  in the same
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  call. Successful trials are retained, failed trials are listed
  separately, and one warning gives the number affected. If every trial
  fails, the calculation still stops and provides the failure details.
  Summary denominators report requested, analyzed, and failed trials
  explicitly
  ([\#72](https://github.com/graemeleehickey/goldilocks/issues/72)).
- Repeated Cox analyses use a faster calculation when it is compatible
  with the installed `survival` package and otherwise use
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
  Both calculations target the same Wald test. Singular fits, analyses
  with no events, and convergence warnings now produce specific
  non-estimability errors
  ([\#77](https://github.com/graemeleehickey/goldilocks/issues/77)).
- [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  now accepts a complete
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  result as well as a trial-level results table. Named or grouped
  scenario identifiers are retained, together with the seed, parallel
  method, failures, and design settings. Requested, analyzed, and failed
  trial counts remain explicit so failures cannot silently change the
  denominator
  ([\#78](https://github.com/graemeleehickey/goldilocks/issues/78)).
- Interim Monte Carlo decisions use strict point-estimate comparisons at
  both the completed-data posterior layer and the outer
  predictive-imputation layer, preserving the Goldilocks stopping rule.
  The defaults are now `N_impute = 500` and `N_mcmc = 1000`, and
  decision traces report estimates, diagnostic Monte Carlo standard
  errors and exact bounds, draw counts, uncertainty counts, and the
  decision reason
  ([\#60](https://github.com/graemeleehickey/goldilocks/issues/60)).
- Empty piecewise-exponential intervals are now prior-driven by default.
  The former `empty_interval = "propagate"` behavior remains available
  only as an explicit legacy heuristic. To reproduce earlier results,
  set it explicitly; otherwise review the interval-specific prior
  because it now supplies all information for an empty interval.
  Decision traces identify every interval handled by either policy
  ([\#62](https://github.com/graemeleehickey/goldilocks/issues/62)).
- Unseeded PSOCK simulations now derive independent random-number
  streams for individual trials from the caller’s random-number state.
  Resetting that state reproduces the calculation, whereas consecutive
  calls advance rather than reuse the same streams. Results record the
  parallel method and seed policy
  ([\#71](https://github.com/graemeleehickey/goldilocks/issues/71)).
- Log-rank analyses now reject nonzero `h0` values instead of silently
  testing the equal-survival null. Cox margins remain on the
  log-hazard-ratio scale, while Bayesian and risk-difference margins
  remain on their documented event-probability scales
  ([\#73](https://github.com/graemeleehickey/goldilocks/issues/73)).
- Futility and expected-success thresholds may now be supplied either as
  one value applied to every interim look or as one value per look.
  Incorrect lengths produce an error that states the expected and
  observed numbers, and the resolved thresholds are retained with the
  design information
  ([\#74](https://github.com/graemeleehickey/goldilocks/issues/74)).
- Exported piecewise-exponential utilities now validate draw counts and
  observed times consistently, with explicit zero-draw and zero-length
  behavior. Related binary-outcome validation now rejects missing and
  malformed event indicators before analysis
  ([\#75](https://github.com/graemeleehickey/goldilocks/issues/75)).
- Cumulative-hazard/event-probability conversions now use stable
  [`expm1()`](https://rdrr.io/r/base/Log.html) and
  [`log1p()`](https://rdrr.io/r/base/Log.html) transformations,
  retaining precision near zero and defining exact behavior at zero and
  infinite boundaries
  ([\#76](https://github.com/graemeleehickey/goldilocks/issues/76)).
- Randomization errors now state correctly that every block size must be
  a multiple of the sum of the two-arm allocation weights and include
  the observed values
  ([\#79](https://github.com/graemeleehickey/goldilocks/issues/79)).

### Documentation

- Share local JavaScript dependencies across the HTML vignettes
  containing interactive diagrams, reducing the installed documentation
  size while retaining offline use. Link the ThermoCool trial report
  through PubMed.
- Explain that the Bayesian binary normal approximation can reverse
  success decisions with sparse events or posterior event probabilities
  near 0 or 1. Clarify that increasing `N_mcmc` does not correct
  approximation error and describe the alternative methods.
- Make the predictive and analysis prior roles explicit in the
  simulation and observed-interim help pages, a step-by-step technical
  explanation, and a worked example. Clarify that `prior_surv_final` is
  used in Bayesian survival success tests inside interim predictions,
  and that omitting it shares `prior_surv` across both roles.
  Distinguish this from Bayesian binary analysis.
- Refresh the existing vignettes for RMST effect direction, restriction
  time, observed interim evaluation, and calibration. Align the two-arm
  stopping narrative with its code, derive reported results from the
  stored summaries, and remove knit caches that could outlive changes
  within a development version.
- Match operating-characteristic plot effects by scenario name in
  vignette examples, preventing sorted summaries from swapping null and
  target values.
- Add a Zenodo DOI badge to the README.

## goldilocks 0.6.0

CRAN release: 2026-07-29

### Improvements

- New
  [`plot_enrollment()`](https://graemeleehickey.github.io/goldilocks/reference/plot_enrollment.md)
  displays the expected enrollment curve, simulated trial trajectories,
  interim looks, and the maximum sample size for constant or piecewise
  enrollment rates. Design settings may be supplied directly or taken
  from a
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  or
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  result.
- Survival priors are now specified through `prior_surv` and
  `prior_surv_final`, and the Bayesian binary prior through `prior_bin`.
  `prior_surv_final` defaults to `prior_surv` but may specify a
  different Gamma prior for final imputation and analysis. A survival
  prior may be one shape-rate pair shared across intervals or an
  interval-specific matrix. The ADVENT vignette illustrates interval-
  and stage-specific priors
  ([\#59](https://github.com/graemeleehickey/goldilocks/issues/59)).
- **Major change from goldilocks 0.5.0 and earlier:**
  [`enrollment()`](https://graemeleehickey.github.io/goldilocks/reference/enrollment.md)
  now simulates exact continuous arrival times from a piecewise-constant
  Poisson process. This handles fractional changes in enrollment rate
  without dividing follow-up into unit-time bins. `lambda_time = NULL`
  represents a constant rate, and every positive change time requires
  one additional value of `lambda`. Time zero is the first-patient-in
  origin
  ([\#55](https://github.com/graemeleehickey/goldilocks/issues/55)).
  Existing calls must replace `lambda_time = 0` with `NULL` and remove
  the leading zero from piecewise schedules. Results obtained with a
  fixed seed will differ from earlier versions, and estimated operating
  characteristics may change, particularly for low rates or fractional
  change times.
- The frequentist binary `method = "chisq"` analysis has been replaced
  by `method = "riskdiff"`. It estimates the treatment-minus-control
  event-risk difference and supports one- or two-sided Wald tests
  against `h0`. With `imputed_final = TRUE`, estimates and
  within-imputation variances are combined using Rubin’s rules. The
  previous mean-of-`1 - P` rule is no longer used. Imputed log-rank
  final analyses remain unsupported
  ([\#56](https://github.com/graemeleehickey/goldilocks/issues/56)).
- Cox regression now supports `imputed_final = TRUE`. Log hazard ratios
  and within-imputation variances are combined using Rubin’s rules, and
  `post_prob_ha` reports `1 - P` from the pooled Wald test. Analyses
  without final imputation are unchanged
  ([\#56](https://github.com/graemeleehickey/goldilocks/issues/56)).
- Bayesian survival and Monte Carlo beta-binomial analyses now use
  `N_mcmc` for the number of posterior draws; the separate `bin_N`
  argument has been removed. Results retain the posterior mean treatment
  effect rather than all individual posterior draws.
- [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  can now retain an interim decision trace containing predictive
  probabilities, decision thresholds, stopping outcomes, arm-level
  sample sizes, and relevant warnings. New functions summarize and plot
  traces from individual trials and simulation studies
  ([\#57](https://github.com/graemeleehickey/goldilocks/issues/57)).
- [`plot_sim_stopping()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_stopping.md)
  now provides marginal, conditional, cumulative, and flowchart
  summaries of stopping outcomes by enrolled sample size. Plot
  denominators are stated explicitly, and reached looks with no stopping
  events are retained when simulation traces are available.
- New
  [`plot_sim_ocs()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_ocs.md)
  displays success probability, stopping probability, and expected
  sample size across treatment-effect scenarios.
- `sim_trials(return_trace = TRUE)` retains interim results across
  simulated trials, and new
  [`plot_sim_decisions()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_decisions.md)
  displays predictive probabilities and decision regions at each interim
  look.
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now supports reproducible parallel simulation on Windows, macOS, and
  Linux. The `backend` argument selects the parallel method, with
  `backend = "auto"` choosing an appropriate method for the operating
  system. Setting `seed` leaves the caller’s random-number state
  unchanged
  ([\#40](https://github.com/graemeleehickey/goldilocks/issues/40)).
- Bayesian binary calculations now use a single consistent beta-binomial
  analysis for the Monte Carlo, normal-approximation, and quadrature
  methods.
- The piecewise-exponential Bayesian survival method is now named
  `method = "bayes-surv"`, distinguishing it from the new beta-binomial
  `method = "bayes-bin"` for complete binary outcomes.
- Binary endpoint analyses may set `binary_imputation = "bernoulli"` to
  draw event status from the conditional piecewise-exponential event
  probability. Conditional event-time imputation remains the default
  ([\#21](https://github.com/graemeleehickey/goldilocks/issues/21)).
- Repeated Cox model analyses are faster while retaining the same
  estimated log hazard ratio and Wald test.
- For Cox analyses, `h0` is now the null log hazard ratio.
  Non-inferiority may therefore be specified as `h0 = log(margin)`.
- Performance checks now cover posterior probabilities, posterior
  sampling, imputation, and representative
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  simulations
  ([\#42](https://github.com/graemeleehickey/goldilocks/issues/42)).
- Treatment assignment is described consistently as `treatment = 1` for
  the treatment arm and `treatment = 0` for the control arm
  ([\#35](https://github.com/graemeleehickey/goldilocks/issues/35)).
- The `seed` argument to
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  creates independent random-number streams for individual trials,
  giving reproducible results with one or several cores
  ([\#41](https://github.com/graemeleehickey/goldilocks/issues/41)).
- Piecewise-exponential event probabilities and posterior sufficient
  statistics are now calculated directly from cumulative hazards,
  events, and exposure times, reducing repeated work in simulation
  studies
  ([\#34](https://github.com/graemeleehickey/goldilocks/issues/34)).
- After predictive imputation, Bayesian survival analyses update a fresh
  completed-data posterior from arm-by-interval events and exposure.
  This retains the documented two-stage posterior procedure while
  reducing simulation time
  ([\#38](https://github.com/graemeleehickey/goldilocks/issues/38)).
- Enrollment, randomization, and assembly of simulation summaries have
  been made more efficient
  ([\#43](https://github.com/graemeleehickey/goldilocks/issues/43),
  [\#44](https://github.com/graemeleehickey/goldilocks/issues/44)).

### Bug fixes

- Piecewise Bayesian analyses now work when `N_mcmc = 1`.
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now uses the same default alternative hypothesis and futility
  threshold as
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md),
  so omitted arguments define the same design
  ([\#47](https://github.com/graemeleehickey/goldilocks/issues/47)).
- Interim looks must be strictly increasing, preventing duplicate or
  non-chronological analyses
  ([\#48](https://github.com/graemeleehickey/goldilocks/issues/48)).
- Piecewise hazards must be finite and non-negative. A finite `maxtime`
  is required when the final hazard is zero
  ([\#49](https://github.com/graemeleehickey/goldilocks/issues/49)).
- `h0` must be one finite value and must satisfy the relevant
  probability bounds for Bayesian analyses
  ([\#50](https://github.com/graemeleehickey/goldilocks/issues/50)).
- `cutpoints` now contains only the interior hazard-change times. `NULL`
  represents a constant hazard, and every cutpoint requires one
  additional hazard rate
  ([\#58](https://github.com/graemeleehickey/goldilocks/issues/58)).
  Cutpoints must be finite, positive, and strictly increasing, with the
  study endpoint after the final cutpoint
  ([\#52](https://github.com/graemeleehickey/goldilocks/issues/52)).
- [`enrollment()`](https://graemeleehickey.github.io/goldilocks/reference/enrollment.md)
  now checks the full schedule, including the sample size, positive
  enrollment rates, and strictly increasing change times, before
  generating data
  ([\#53](https://github.com/graemeleehickey/goldilocks/issues/53)).
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  now defaults to `ncores = 1L`, avoiding unexpected parallel
  calculation when the argument is omitted
  ([\#54](https://github.com/graemeleehickey/goldilocks/issues/54)).
- Designs without interim looks now use the documented final success
  rule and ignore the unused interim success and futility thresholds.
- Invalid probabilities, priors, and sample-size arguments are now
  identified before simulation begins.
- [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
  uses one core when the available number of cores cannot be determined.
- Log-rank and Cox analyses now give a specific non-estimability error
  when the test statistic cannot be calculated reliably.
- Two-arm randomization now requires two positive integer allocation
  weights; invalid schedules such as `c(0, 1)` are rejected.
- [`prop_to_haz()`](https://graemeleehickey.github.io/goldilocks/reference/prob_to_haz.md)
  now rejects cumulative event probabilities that are non-finite,
  outside `[0, 1)`, or decreasing over time.
- [`pwe_impute()`](https://graemeleehickey.github.io/goldilocks/reference/pwe_impute.md)
  now rejects a `maxtime` earlier than the participant’s observed
  follow-up time.
- When `Fn = 0`, futility monitoring remains disabled throughout the
  trial
  ([\#33](https://github.com/graemeleehickey/goldilocks/issues/33)).
- `empty_interval` now determines whether an interval with no observed
  exposure borrows information from an adjacent interval, uses its prior
  alone, or produces an error.

### Documentation

- Updated the package title, description, help landing page, README, and
  architecture overview to cover survival and fixed-time binary
  endpoints, all five final-analysis methods, and the available plotting
  functions.
- Corrected the technical-methods vignette’s section numbering and
  updated its overview to cover the package’s binary endpoint methods.
- Expanded the simulation, design, and technical vignettes with examples
  of
  [`plot_enrollment()`](https://graemeleehickey.github.io/goldilocks/reference/plot_enrollment.md),
  [`plot_sim_ocs()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_ocs.md),
  [`plot_sim_stopping()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_stopping.md),
  and
  [`plot_sim_decisions()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_decisions.md).
- Revised function help pages to use clearer tables, links, mathematical
  notation, and formatting.
- Added a new vignette, “Technical details of the Goldilocks design”,
  documenting the design notation, piecewise-exponential event-time
  model, Gamma posterior updating, posterior predictive probabilities,
  interim decision rules, final analysis options, and simulation-based
  calibration.
- Added a new vignette, “Bayesian binary outcome designs”, documenting
  `method = "bayes-bin"` for two-arm and single-arm complete binary
  endpoint analyses.
- Added a new vignette, “ADVENT: a published Goldilocks design”, showing
  how the published ADVENT pulsed field ablation trial maps to
  `method = "bayes-bin"` with beta-binomial non-inferiority endpoints,
  adaptive sample-size thresholds, and pre-computed simulation examples.
- Renamed vignettes for consistency: “Two-arm randomized trials”,
  “Bayesian piecewise-exponential designs”, “Single-arm designs with a
  performance goal”, and “Package architecture”.
- Clarified that `goldilocks` treats enrollment time and randomization
  time as the same time point in its time-to-event simulations.
- Clarified that the single-arm external benchmark `h0` is often
  referred to as a performance goal (PG) or objective performance
  criterion (OPC).
- Expanded technical documentation for the Goldilocks
  predictive-probability algorithm, including notation for final
  analysis quantities, operating characteristics, and method-specific
  decision rules.
- Clarified the `Fn` documentation to state that `Fn = 0` disables
  futility monitoring.
- Added light, dark, and automatic display modes to the documentation
  website.
- Updated the README with CRAN status, download, and license
  information.

## goldilocks 0.5.0

CRAN release: 2026-06-10

### Improvements

- Cox and log-rank analyses now support one-sided alternatives through
  `alternative = "greater"` or `"less"`. The chi-square analysis remains
  two-sided
  ([\#20](https://github.com/graemeleehickey/goldilocks/issues/20)).
- For a non-imputed chi-square final analysis, participants lost to
  follow-up are now excluded. Previously they were counted as
  non-events, diluting the event rate and biasing the comparison
  ([\#22](https://github.com/graemeleehickey/goldilocks/issues/22)).
- `posterior()` now warns when a piecewise interval contains no
  participants and information is carried forward from an adjacent
  interval.
- In a two-arm design, every interim look must be at least as large as
  the randomization block. This prevents an interim analysis before both
  arms can be represented.
- Package maintenance removed calculations inherited from the deprecated
  `fastlogranktest` package that were no longer used and adopted the
  base R pipe in package calculations.

### Bug fixes

- For a piecewise interval with no exposure, information is now carried
  from an adjacent interval within the same treatment arm. Previously,
  an empty first interval in the treatment arm could incorrectly use
  control-arm information, contaminating the treatment posterior. The
  expected arms must also be present in the supplied data; an absent arm
  now produces an informative error.
- Designs with `interim_look = NULL` now proceed directly to the final
  analysis.
- `impute_data()` now continues to work when the supplied dataset
  contains additional columns
  ([\#26](https://github.com/graemeleehickey/goldilocks/issues/26)).
- Multi-element randomization block schedules now cycle correctly rather
  than producing a missing next block
  ([\#31](https://github.com/graemeleehickey/goldilocks/issues/31)).
- Cox model estimates are now extracted reliably from the fitted model
  results
  ([\#29](https://github.com/graemeleehickey/goldilocks/issues/29)).
- One-sided Cox and log-rank P values no longer depend on which other
  packages the user has attached.
- Enrollment exactly at a piecewise rate-change time now uses the
  intended enrollment rate
  ([\#28](https://github.com/graemeleehickey/goldilocks/issues/28)).
- Interim analyses no longer add a small value to every survival time.
  Only a participant with exactly zero follow-up is adjusted by machine
  precision when required for the piecewise calculation
  ([\#24](https://github.com/graemeleehickey/goldilocks/issues/24)).
- Removed an unused loss-to-follow-up calculation.

### Documentation

- Removed the `est_interim` element from the
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  return-value documentation. This field was documented but never
  computed or returned.
- Documented the two-stage posterior procedure used when
  `method = "bayes-surv"` with imputation, clarifying that the
  imputation model’s posterior influences the analysis posterior
  ([\#27](https://github.com/graemeleehickey/goldilocks/issues/27)).
- Clarified `prop_loss` parameter documentation, explaining that LTFU
  times are drawn from `Uniform(0, t)` and that the event has not yet
  occurred at the dropout time
  ([\#25](https://github.com/graemeleehickey/goldilocks/issues/25)).
- Documented the minimum `interim_look` requirement (at least the block
  size for two-arm designs) in the
  [`survival_adapt()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
  `interim_look` parameter.
- Improved the “Example: Two-armed RCT” vignette: the
  [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
  operating characteristics are now rendered as captioned tables, a
  section documents one-sided tests (including that
  `method = "bayes-surv"` requires a one-sided alternative and measures
  the effect on the cumulative-failure-probability scale
  `p_treatment - p_control` against `h0`), and the `cutpoint` argument
  name was corrected to `cutpoints`.
- Added a new vignette, “Bayesian decisions with piecewise-exponential
  hazards”, demonstrating `method = "bayes-surv"` with a piecewise
  hazard via `cutpoints` and
  [`prop_to_haz()`](https://graemeleehickey.github.io/goldilocks/reference/prob_to_haz.md),
  the Gamma-prior / posterior decision rule on the
  cumulative-failure-probability scale, and a worked single-trial
  example.
- Added a new vignette, “Single-arm trials”, documenting the
  `hazard_control = NULL` mode (Bayesian-only), the role of `h0` as a
  benchmark failure rate, the success rule
  `Pr(p_treatment < h0) > prob_ha`, and a worked single-trial example
  with operating-characteristics templates.

### Package maintenance

- Expanded statistical checks for enrollment, randomization, event-time
  simulation and imputation, cumulative event probabilities,
  complete-data simulation, operating-characteristic summaries,
  completed-data analyses, and posterior calculations.
- Added a package architecture vignette with a function-dependency
  diagram.
- Added automated building and publication of the documentation website
  and updated the associated GitHub Actions.
- Improved accessibility text for the documentation website and README
  images.
- Removed obsolete AppVeyor configuration and excluded generated website
  files from the source package.
- Clarified that the C++ log-rank calculation was adapted from the
  deprecated `fastlogranktest` package.
- Clarified that `prior` uses a Gamma shape-rate parameterization and is
  shared across piecewise intervals and treatment arms.

## goldilocks 0.4.0

CRAN release: 2025-01-08

### Main updates

- The log-rank calculation previously obtained from `fastlogranktest` is
  now included in `goldilocks`, because `fastlogranktest` is no longer
  available on CRAN.

### Package maintenance

- Updated automated package checks and README status information.
- Corrected a condition used when summarizing simulated trials.

## goldilocks 0.3.1

### Features

- Added a chi-square test for binary outcomes.

### Bugs

- Corrected an error in
  [`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md).

### Package maintenance

- Assigned complete-trial simulation, interim stopping decisions, and
  final analyses to
  [`sim_comp_data()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_data.md),
  `test_stop_success()`, and `test_final()`, respectively.
- Updated package links and documentation and removed the obsolete
  AppVeyor check.

## goldilocks 0.3.0

CRAN release: 2021-05-10

- Added a `NEWS.md` file to track changes to the package.
- First CRAN submission.
