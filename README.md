
<!-- README.md is generated from README.Rmd. Please edit that file -->

# goldilocks <img src="man/figures/hex.png" width="175" height="200" align="right" alt="goldilocks package hex sticker logo"/>

<!-- badges: start -->

[![CRAN status](https://www.r-pkg.org/badges/version/goldilocks)](https://CRAN.R-project.org/package=goldilocks) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21683363.svg)](https://doi.org/10.5281/zenodo.21683363) [![R-CMD-check](https://github.com/graemeleehickey/goldilocks/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/graemeleehickey/goldilocks/actions/workflows/R-CMD-check.yaml) [![pkgdown](https://github.com/graemeleehickey/goldilocks/actions/workflows/pkgdown.yaml/badge.svg)](https://graemeleehickey.github.io/goldilocks/) [![Codecov test coverage](https://codecov.io/gh/graemeleehickey/goldilocks/graph/badge.svg)](https://app.codecov.io/gh/graemeleehickey/goldilocks) [![CRAN checks](https://badges.cranchecks.info/worst/goldilocks.svg)](https://cran.r-project.org/web/checks/check_results_goldilocks.html) [![CRAN monthly downloads](https://cranlogs.r-pkg.org/badges/goldilocks)](https://CRAN.R-project.org/package=goldilocks) [![CRAN total downloads](https://cranlogs.r-pkg.org/badges/grand-total/goldilocks)](https://CRAN.R-project.org/package=goldilocks) [![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

<!-- badges: end -->

The goal of `goldilocks` is to implement the Goldilocks Bayesian adaptive design proposed by Broglio et al. (2014), for both one- and two-arm trials. Outcomes are generated from an underlying piecewise-exponential event-time model. Final analyses may retain the time-to-event outcome or reduce complete follow-up to event status at a fixed endpoint time.

The method can be used for a confirmatory trial to select a trial’s sample size based on accumulating data. During accrual, frequent sample size selection analyses are made and predictive probabilities are used to determine whether the current sample size is sufficient or whether continuing accrual would be futile. The algorithm explicitly accounts for complete follow-up of all patients before the primary analysis is conducted. Time-to-event final analyses include the log-rank test, Cox proportional hazards regression Wald test, restricted mean survival time (RMST) difference Wald test, single-arm Kaplan-Meier Wald test, and Bayesian piecewise-exponential inference. Fixed-time binary final analyses include frequentist risk-difference Wald and Farrington-Manning score tests, and Bayesian beta-binomial inference.

Broglio et al. (2014) refer to this as a *Goldilocks trial design*, as it is constantly asking the question, “Is the sample size too big, too small, or just right?”

## Endpoint and analysis options

All designs use the piecewise-exponential event-time model for simulation and predictive imputation. The `method` argument selects the final analysis:

- `"logrank"`: log-rank test for a two-arm time-to-event endpoint

- `"cox"`: Cox model Wald test for a two-arm time-to-event endpoint

- `"rmst"`: RMST difference Wald test for two arms at a prespecified `rmst_tau` (defaults to `end_of_study`); positive differences favor longer event-free time

- `"km-wald"`: single-arm Kaplan-Meier event-risk Wald test against a fixed `h0` in `(0, 1)`, retaining observed right-censoring; a 60% survival goal maps to `h0 = 0.40` and `alternative = "less"`

- `"bayes-surv"`: Bayesian piecewise-exponential analysis for one- or two-arm time-to-event endpoints

- `"riskdiff-wald"`: frequentist Wald test for a two-arm fixed-time binary event-risk difference

- `"riskdiff-fm"`: Farrington-Manning score test for a two-arm fixed-time binary event-risk difference, including sparse outcomes

- `"bayes-bin"`: Bayesian beta-binomial analysis for one- or two-arm fixed-time binary endpoints

The former `"riskdiff"` option remains available as a deprecated alias for `"riskdiff-wald"` and emits a warning.

See the package vignettes for worked two-arm, single-arm, piecewise survival, RMST, and Bayesian binary examples. For RMST use `alternative = "greater"` to test longer event-free time and express `h0` in the same time units as follow-up.

For `method = "bayes-surv"`, `prior_surv` generates predictive outcomes, while `prior_surv_final` tests each hypothetical completed trial **at the interim look** and governs the actual final analysis. To incorporate external evidence only in prediction, supply both priors explicitly. Omitting `prior_surv_final` uses `prior_surv` for both roles. Bayesian binary success tests instead use `prior_bin`. See the [worked example of separate priors](https://graemeleehickey.github.io/goldilocks/articles/interim-data.html#using-separate-predictive-and-analysis-priors).

For the final application of `method = "bayes-surv"` with `empty_interval = "prior"`, use substantially more than the default `N_mcmc = 1000`: 50,000 posterior draws is a starting point, with a larger prespecified budget, such as 500,000, near the success threshold. Both `imputed_final` flags use the same observed-data posterior, so `N_impute` does not improve final precision. Assess Monte Carlo uncertainty relative to `prob_ha`. `N_mcmc` also controls interim posterior sampling, so increasing it increases interim computation; assess operating characteristics with the intended settings. See the [final-analysis guidance](https://graemeleehickey.github.io/goldilocks/articles/bayes-piecewise.html#final-analysis-with-incomplete-follow-up) and [runtime and precision benchmark](benchmarks/README.md#bayesian-survival-final-analysis).

## Reuse simulations for threshold calibration

`sim_trial_paths()` evaluates every planned interim look and retains final analyses for each possible stopping cohort. `apply_stopping_rules()` then applies different `Fn`, `Sn`, `Qn`, and `prob_ha` values to the saved trial paths without repeating predictive imputation or model fitting. Data-generating assumptions, analysis settings, and the look schedule remain fixed within a set of trial paths.

Replayed results work with `summarise_sims()` and the existing simulation plots. They also distinguish stopping for futility from stopping for futility when the same simulated trial would have succeeded at maximum *N*. See the [complete-path calibration vignette](https://graemeleehickey.github.io/goldilocks/articles/calibrating-stopping-rules.html) for candidate evaluation, decision traces, and saving results.

## Prespecified changes in endpoint timing

`sim_horizon_trials()` supports a nondecreasing endpoint schedule conditional on reaching each interim. For example, the following design evaluates success at 12 months for the first three looks and at 18 months from N = 400. Maximum enrollment is 500, followed by the 18-month final analysis. At the earlier looks, success imputation uses available follow-up through 12 months, while futility imputation uses a separate model fitted to available follow-up through 18 months. All participants have planned outcome collection through 18 months from the outset.

``` r
schedule <- data.frame(
  N = c(100, 200, 300, 400),
  horizon = c(12, 12, 12, 18)
)
result <- sim_horizon_trials(
  hazard_treatment = c(0.04, 0.03),
  hazard_control = c(0.06, 0.05),
  generation_cutpoints = 12, cutpoints = 12,
  N_total = 500, endpoint_schedule = schedule,
  final_horizon = 18,
  method = "bayes-bin", bin_method = "quadrature",
  alternative = "less", lambda = 10,
  Fn = 0.05, Sn = 0.9, Qn = 1, prob_ha = 0.975,
  N_trials = 1000, seed = 123
)
```

These are illustrative settings, not a calibrated design. For repeated calibration, use `sim_horizon_paths()` with the same `endpoint_schedule = schedule` and `final_horizon = 18`, then compare stopping thresholds with `apply_horizon_rules()`. By default, current-cohort success is evaluated only at each look’s scheduled endpoint; futility retains the final horizon. Select `horizon_scope = "all"` when simulating paths to compare different endpoint schedules as well. Stopping for expected success fixes that cohort’s endpoint for its final analysis. `dropout_horizon` fixes the reference time for `prop_loss`, and `horizon_settings` supplies endpoint-specific analysis assumptions when needed. See [Extending an endpoint from 12 to 18 months](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-example.html) for a worked example and [Technical details of prespecified endpoint horizons](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html) for the calculations and flow charts.

## Key benefits

Other software and R packages are available to implement this algorithm. However, when designing studies it is generally required that many thousands of trials are simulated to adequately characterize the operating characteristics, e.g. type I error and power. Hence, a computationally efficient and fast algorithm is helpful. The `goldilocks` package takes advantage of many tools to achieve this:

- Log-rank tests are implemented via a lightweight C++ implementation originally from the [`fastlogranktest`](https://CRAN.R-project.org/package=fastlogranktest) package. Since `fastlogranktest` has been deprecated and removed from CRAN, a copy of the C++ source code has been ported directly into `goldilocks`

- Piecewise exponential simulation is implemented via the [`PWEALL`](https://CRAN.R-project.org/package=PWEALL) package, which uses a lightweight Fortran implementation

- Simulation of multiple trials can be performed in parallel on Unix-like platforms or Windows using R’s parallel backends

## References

Broglio KR, Connor JT, Berry SM. Not too big, not too small: a Goldilocks approach to sample size selection. *Journal of Biopharmaceutical Statistics*, 2014; **24(3)**: 685–705.

## Installation

The development version extends `goldilocks` 1.1.0 with prespecified changes in endpoint timing and reusable paths for schedule calibration. See [NEWS.md](NEWS.md) for changes and migration guidance from 0.6.0.

You can install the released version of `goldilocks` from CRAN with:

``` r
install.packages("goldilocks")
```

You can install the current source version from [GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("graemeleehickey/goldilocks")
```
