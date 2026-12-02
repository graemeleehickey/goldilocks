# Estimate operating characteristics from trial simulations

Estimates success, stopping, and sample-size operating characteristics
from a collection of simulated trials and quantifies their Monte Carlo
uncertainty.

## Usage

``` r
summarise_sims(data, max_mcse = NULL)
```

## Arguments

- data:

  A required complete result returned by
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md),
  a simulation `data.frame`, or a list of either form. Named list
  elements identify scenarios; a single data frame can identify
  scenarios in a `scenario` column. Grouped and rowwise data frames are
  not supported. Use
  [`dplyr::ungroup()`](https://dplyr.tidyverse.org/reference/group_by.html)
  on the simulation data frame (the `sims` component for a complete
  result) before summarising.

- max_mcse:

  `NULL` (the default), or a named numeric vector of finite, positive
  values giving the largest acceptable Monte Carlo standard error for
  selected estimands. Supported names are `power`,
  `stop_immediate_success`, `stop_success`, `stop_any_success`,
  `stop_futility`, `stop_max_N`, `mean_N`, `stop_and_fail`, and
  `failure_rate`, and (for replayed paths)
  `futility_and_success_at_max`. A warning identifies every scenario and
  estimand whose Monte Carlo standard error exceeds its target.

## Value

A data frame reporting the operating characteristics, including the
power (which will be equal to the type I error in the null case); the
proportion of trials that declared immediate success, stopped accrual
for expected success, stopped for futility, or went to the maximum
sample size. `stop_success` retains its historical meaning of stopping
accrual for expected success; `stop_any_success` combines both
success-stopping decisions. The average stopping sample size (and
standard deviation) are also recorded. The proportion of trials that
stopped accrual for expected success, yet went on to fail, is also
reported. Each probability and mean is accompanied by its Monte Carlo
standard error and 95% Monte Carlo confidence limits, with columns
ending in `_mcse`, `_mc_lower`, and `_mc_upper`. Probability intervals
use the Wilson method; the mean sample-size interval uses a t
distribution.

Immediate-success and combined-success columns, including their Monte
Carlo summaries, are omitted when the stored design disables immediate
success at every look (`Qn = 1`) or has no interim looks.
Expected-success columns remain. Comparisons retain the columns if any
included scenario enables immediate success, even with zero observed
stops. Raw simulation results are unchanged.

Presentation uses the effective thresholds retained with the result,
including the candidate rules applied to saved paths. If thresholds are
unavailable, existing immediate-success columns remain visible; observed
immediate successes are never hidden. The `immediate_success_display`
attribute records the display choice by scenario for downstream plots
and row subsets.

These intervals describe uncertainty from using a finite number of
simulated trials under fixed design and data-generating assumptions.
They are **not clinical confidence intervals**, treatment-effect
intervals, or measures of model uncertainty.

Results from
[`apply_stopping_rules()`](https://graemeleehickey.github.io/goldilocks/reference/apply_stopping_rules.md)
additionally report `futility_and_success_at_max`: the joint probability
of binding futility and success if continued to maximum N with the same
final analysis and `prob_ha`. Its `_n_used` and `_n_missing` columns
identify the available denominator and unavailable comparisons. Its
Monte Carlo interval uses available comparisons only; missing
counterfactual outcomes may be informative. This is distinct from
`stop_futility`, which under an alternative is the probability of
stopping for futility in that scenario.

The output always reports `n_used`, the number of successfully analyzed
simulations used by the operating-characteristic estimands. When
complete
[`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
results are supplied, it also reports requested, analyzed, and failed
counts, the failure rate, computational method, and seed. For a raw
simulation data frame, requested and failed counts are unknown and are
reported as `NA`. Details of the call, random-number generation,
parallel computation, timing, failures, and design assumptions are
retained in the `simulation_metadata` attribute. When quadrature checks
flagged probabilities, their original counts are retained in each
scenario's `simulation_metadata` and, for a single result, in
`quadrature_diagnostics`. These diagnostics do not exclude trials or
change the operating-characteristic estimates.
