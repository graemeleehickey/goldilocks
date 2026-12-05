# Inspecting interim decisions

``` r

library(goldilocks)
```

An adaptive trial is easier to assess when the final result can be
connected back to the interim decisions that led to it. By default,
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
returns a one-row trial summary. Set `return_trace = TRUE` to retain the
summary together with one record for each completed interim look.

## Reviewing one trial’s interim history

This small Bayesian survival design has two interim looks. The treatment
arm is assumed to have a lower cumulative failure probability by 24
months.

The small `N_impute = 20` and `N_mcmc = 20` values keep this
illustration quick to run. For a final survival analysis, choose larger
draw counts using the [guidance on Monte Carlo
precision](https://graemeleehickey.github.io/goldilocks/articles/bayes-piecewise.html#final-analysis-with-incomplete-follow-up).

The common `prop_loss = 0.05` specifies a 5% dropout-time CDF at 24
months. Dropout is exponential and independent of event time within each
arm; an event before dropout remains observed. Actual dropout censoring
can therefore be below 5%, with additional incomplete follow-up at
interim looks due to staged enrollment.

``` r

end_of_study <- 24
hazard_control <- prob_to_haz(c(0.20, 0.35), 12, end_of_study)
hazard_treatment <- prob_to_haz(c(0.12, 0.24), 12, end_of_study)

trial <- sim_trial(
  hazard_treatment = hazard_treatment,
  hazard_control = hazard_control,
  cutpoints = 12,
  N_total = 80,
  lambda = 8,
  lambda_time = NULL,
  interim_look = c(40, 60),
  end_of_study = end_of_study,
  prior_surv = c(0.1, 0.1),
  block = 2,
  rand_ratio = c(control = 1, treatment = 1),
  prop_loss = 0.05,
  alternative = "less",
  h0 = 0,
  Fn = c(0.05, 0.05),
  Sn = c(0.95, 0.90),
  Qn = c(0.99, 0.99),
  prob_ha = 0.95,
  N_impute = 20,
  N_mcmc = 20,
  method = "bayes-surv",
  empty_interval = "prior",
  return_trace = TRUE
)

trial
#> Goldilocks adaptive trial
#>   prob_threshold margin alternative N_treatment N_control N_enrolled N_max
#> 1           0.95      0        less          40        40         80    80
#>   post_prob_ha   est_final ppp_success stop_futility stop_immediate_success
#> 1         0.85 -0.07467928         0.3             0                      0
#>   stop_expected_success trial_success     stopping_reason decision_time
#> 1                     0         FALSE maximum_sample_size      33.09515
#>   accrual_stop_time analysis_ready_time planned_completion_time
#> 1          9.095155            33.09515                33.09515
#>   followup_person_time peak_active_followup
#> 1              1661.71                   76
#> 
#> Interim looks completed: 2
```

The trial summary gives the outcome and any final analysis.
`trial$trace` shows the predictive probabilities and decisions that led
to that outcome.

| Look | Enrolled | PP current cohort | PP maximum N | Decision |
|-----:|---------:|------------------:|-------------:|:---------|
|    1 |       40 |               0.4 |         0.40 | continue |
|    2 |       60 |               0.3 |         0.45 | continue |

For each completed look, `ppp_stop_now` is the predictive probability of
success if enrollment stops at that look. It is compared first with
`immediate_success_threshold` and then with `success_threshold`.
`ppp_success_at_max` is the predictive probability of success if
enrollment continues to the maximum sample size and is compared with
`futility_threshold`. The `decision` column records whether the design
declared immediate success, stopped accrual for expected success,
stopped for binding futility, or continued.

## Visualizing the enrollment plan

Trial and simulation results retain their evaluated enrollment design,
so the enrollment projection can be drawn without repeating `lambda`,
`N_total`, or the interim looks:

``` r

plot_enrollment(
  trial,
  n_sim = 20,
  seed = 20260727,
  time_unit = "months"
)
```

![](decision-traces_files/figure-html/enrollment-plot-1.png)

The blue line is expected cumulative enrollment and the grey step
functions are newly simulated enrollment trajectories. Dashed guides
mark the two interim looks and the maximum sample size. Because this
design has a constant enrollment rate, each displayed milestone time is
its mean arrival time, (N - 1) / \lambda. For piecewise enrollment
rates, the plot instead labels the time at which expected cumulative
enrollment reaches the milestone. Supplying `seed` makes the displayed
enrollment trajectories reproducible.

## Plotting the interim decision history

``` r

plot_trial_trace(trial)
```

![](decision-traces_files/figure-html/trace-plot-1.png)

The first two panels show the two predictive probabilities alongside
their decision thresholds. The final panel shows enrollment and observed
events by arm at each look. Warnings raised during a look, such as
empty-interval handling, are recorded in `warning_messages` and remain
visible as ordinary R warnings.

## Summarizing many simulated trials

Interim histories are intended for examining individual trials’
decisions. By default,
[`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
retains the trial-level outcomes needed to estimate operating
characteristics. Set `return_trace = TRUE` to retain their interim
histories as well.
[`plot_sim_stopping()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_stopping.md)
summarizes where and why enrollment stopped through marginal,
conditional, cumulative, or flowchart views, while
[`plot_sim_decisions()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_decisions.md)
shows how the two predictive probabilities map to the decision regions
at each look. Supplying the complete traced result ensures that stopping
views include reached looks at which no trial stopped.

``` r

sims <- sim_trials(
  hazard_treatment = hazard_treatment,
  hazard_control = hazard_control,
  cutpoints = 12,
  N_total = 80,
  lambda = 8,
  lambda_time = NULL,
  interim_look = c(40, 60),
  end_of_study = end_of_study,
  prior_surv = c(0.1, 0.1),
  block = 2,
  rand_ratio = c(control = 1, treatment = 1),
  prop_loss = 0.05,
  alternative = "less",
  h0 = 0,
  Fn = c(0.05, 0.05),
  Sn = c(0.95, 0.90),
  Qn = c(0.99, 0.99),
  prob_ha = 0.95,
  N_impute = 20,
  N_mcmc = 20,
  N_trials = 500,
  method = "bayes-surv",
  return_trace = TRUE,
  seed = 5702
)

summarise_sims(sims)
plot_sim_stopping(sims)
plot_sim_stopping(sims, type = "flowchart")
plot_sim_decisions(sims)
```

The three simulation plotting functions answer different questions.
[`plot_sim_stopping()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_stopping.md)
describes the terminal sample-size distribution and can re-express the
same stopping outcomes conditionally, cumulatively, or as a flow;
[`plot_sim_decisions()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_decisions.md)
explains how interim predictive probabilities produced those decisions.
To compare operating characteristics across a grid of true treatment
effects, summarize the scenarios together and supply their numeric
effect values to
[`plot_sim_ocs()`](https://graemeleehickey.github.io/goldilocks/reference/plot_sim_ocs.md):

``` r

scenario_oc <- summarise_sims(list(
  "null" = sims_null,
  "moderate" = sims_moderate,
  "target" = sims
))
effect_by_scenario <- c(null = 0, moderate = -0.05, target = -0.10)
scenario_oc$true_event_probability_difference <- unname(
  effect_by_scenario[scenario_oc$scenario]
)

plot_sim_ocs(
  scenario_oc,
  effect = "true_event_probability_difference",
  xlab = "True treatment-control event-probability difference"
)
```

For the statistical details behind the decisions, see [Technical details
of the Goldilocks
design](https://graemeleehickey.github.io/goldilocks/articles/technical-methods.md).
