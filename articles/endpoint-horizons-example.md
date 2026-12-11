# Extending an endpoint from 12 to 18 months

``` r

library(goldilocks)
```

This example plans four interim analyses at enrollment of 100, 200, 300,
and 400 participants. The success endpoint is 12 months at the first
three interims and switches to 18 months if the trial reaches the
fourth. If no early stop occurs, enrollment ends at 500 participants,
followed by one final analysis after 18-month endpoint ascertainment.
There is no enrollment-triggered interim at 500.

The schedule is prespecified; it is not chosen from interim results. All
participants have planned outcome collection through 18 months from
enrollment. At each look, success imputation uses only available
follow-up through that look’s endpoint. Futility imputation uses a
separate model fitted to available follow-up through 18 months and
predicts success at N=500 with the 18-month endpoint. At the fourth
interim, both predictions use the 18-month endpoint.

The [technical
companion](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.md)
explains the separate data cuts, predictive models, and stopping
sequence with generic flow charts. The settings below illustrate the
workflow; they have not been selected to satisfy a type I error or power
requirement.

The larger simulation results in this vignette are saved with the
package. Ordinary builds redraw the tables and figures from those
results. To regenerate the simulations with the displayed settings and
seeds, run
`Rscript data-raw/vignette-results.R endpoint-horizons-example` from the
source repository. Regenerate after changing simulation assumptions or
the relevant statistical calculations; presentation changes can reuse
the saved results.

## Specify the endpoint schedule

``` r

endpoint_schedule <- data.frame(
  N = c(100, 200, 300, 400),
  horizon = c(12, 12, 12, 18)
)

knitr::kable(data.frame(
  Analysis = c(paste("Interim at N =", endpoint_schedule$N), "Maximum-N final"),
  Success_endpoint = c(endpoint_schedule$horizon, 18),
  Futility_target = c(rep("N = 500, month 18", 4), "Not applicable")
), col.names = c("Analysis", "Success endpoint (months)", "Futility target"))
```

| Analysis           | Success endpoint (months) | Futility target   |
|:-------------------|--------------------------:|:------------------|
| Interim at N = 100 |                        12 | N = 500, month 18 |
| Interim at N = 200 |                        12 | N = 500, month 18 |
| Interim at N = 300 |                        12 | N = 500, month 18 |
| Interim at N = 400 |                        18 | N = 500, month 18 |
| Maximum-N final    |                        18 | Not applicable    |

**Figure 1. The prespecified 12-to-18-month schedule.** Only continued
trials reach the next look. The endpoint change occurs at N=400, before
evaluating that look, without using its results to choose the endpoint.
Immediate-success stopping is disabled by `Qn = 1` in this example.
Futility always predicts the final outcome at N=500 and 18 months,
including at the earlier 12-month looks.

> **Stopping for expected success fixes the endpoint.** If accrual stops
> at N=300, the final analysis uses those 300 participants at 12 months.
> A nonsignificant result is a final failure: the trial does not reopen
> at 18 months. Continued outcome collection through 18 months does not
> provide a second opportunity to declare success under this design.

## Define the generating and analysis assumptions

The outcome is an adverse event. Under the null scenario, both arms have
a 30% event risk by month 12 and a further 15% conditional event risk
between months 12 and 18 among those event-free at month 12. Under the
alternative, the treatment risks are 22% and 12%, respectively. These
assumptions define piecewise-constant hazards over both intervals from
the outset.

``` r

control_hazard <- c(
  -log(1 - 0.30) / 12,
  -log(1 - 0.15) / 6
)
treatment_hazard <- c(
  -log(1 - 0.22) / 12,
  -log(1 - 0.12) / 6
)

risk_table <- data.frame(
  Arm = c("Control / null treatment", "Alternative treatment"),
  Hazard_0_12 = c(control_hazard[1], treatment_hazard[1]),
  Hazard_12_18 = c(control_hazard[2], treatment_hazard[2]),
  Risk_12 = 1 - exp(-12 * c(control_hazard[1], treatment_hazard[1])),
  Risk_18 = 1 - exp(-12 * c(control_hazard[1], treatment_hazard[1]) -
    6 * c(control_hazard[2], treatment_hazard[2]))
)
knitr::kable(risk_table, digits = 4, col.names = c(
  "Arm", "Hazard 0-12", "Hazard 12-18", "12-month risk", "18-month risk"
))
```

| Arm | Hazard 0-12 | Hazard 12-18 | 12-month risk | 18-month risk |
|:---|---:|---:|---:|---:|
| Control / null treatment | 0.0297 | 0.0271 | 0.30 | 0.4050 |
| Alternative treatment | 0.0207 | 0.0213 | 0.22 | 0.3136 |

The 18-month risks are cumulative risks from enrollment, not the
conditional risks in the second interval. All times are measured in
months and hazards in events per participant-month.

![Cumulative event risk from enrollment to 18 months. Control and
null-scenario treatment share the same curve, reaching 30 percent at 12
months and 40.5 percent at 18 months. Alternative treatment reaches 22
percent and 31.36 percent, respectively. A vertical dotted line marks
month
12.](endpoint-horizons-example_files/figure-html/generating-event-curves-1.png)

**Figure 2. Cumulative event risk under the main generating
assumptions.** The curves show 1-S(t). Under the null, treatment follows
the control curve. Under the alternative, treatment has lower event risk
at both endpoints: 22% versus 30% at month 12, and 31.36% versus 40.5%
at month 18. The dotted vertical line marks month 12.

Participants are randomized equally in blocks of two and accrue at an
average rate of 10 per month. There is no dropout in the main example.
Predictive imputation uses independent Gamma(0.5, 20) shape-rate priors
for each arm and hazard interval. These have mean hazard 0.025 per
month, with prior contributions of 0.5 events and 20 participant-months
in each interval. The second interval can be entirely prior-driven at
early looks, so its prior is part of the design specification even while
success is assessed at 12 months.

The completed-data analysis is Bayesian binary, comparing
treatment-minus-control event risk against zero in the `"less"`
direction. It uses independent Beta(1, 1) priors and numerical
quadrature. The predictive Gamma model supplies the probabilities for
imputing missing endpoint indicators; it is distinct from this
beta-binomial analysis. With no missing final endpoint outcomes,
`prior_surv_final` does not enter the completed binary analysis, but it
is specified explicitly alongside the other simulation settings.

``` r

fixed_design <- list(
  hazard_control = control_hazard,
  generation_cutpoints = 12,
  cutpoints = 12,
  N_total = 500,
  endpoint_schedule = endpoint_schedule,
  final_horizon = 18,
  dropout_horizon = 12,
  lambda = 10,
  lambda_time = NULL,
  block = 2,
  rand_ratio = c(control = 1, treatment = 1),
  prop_loss = c(control = 0, treatment = 0),
  prior_surv = c(0.5, 20),
  prior_surv_final = c(0.5, 20),
  empty_interval = "prior",
  method = "bayes-bin",
  prior_bin = c(1, 1),
  bin_method = "quadrature",
  alternative = "less",
  h0 = 0,
  imputed_final = FALSE,
  N_impute = 100,
  N_trials = 500,
  ncores = 1,
  backend = "sequential"
)

rule <- list(Fn = 0.05, Sn = 0.90, Qn = 1, prob_ha = 0.975)
```

`generation_cutpoints` describes the true hazard changes; `cutpoints`
describes the predictive hazard model. They coincide here but need not
coincide in a sensitivity analysis. The null value and beta priors are
the same at both endpoints, so `horizon_settings` is not needed. That
argument can specify different null values or analysis settings by
horizon when the design requires them.

There are 500 trial replicates per scenario and 100 predictive
imputations per look and endpoint. Quadrature does not use `N_mcmc`.
These counts keep the example manageable; the resulting Monte Carlo
intervals show the precision available. Increasing `N_trials` improves
the operating-characteristic estimates. Changing `N_impute` changes the
precision of the stopping calculation itself, so it should be specified
when calibrating and validating the design.

## Simulate paths for schedule comparisons

By default,
[`sim_horizon_paths()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_paths.md)
evaluates current-cohort success only at the endpoint scheduled for each
look. It also evaluates maximum-cohort success at 18 months for futility
and retains the final analyses needed to compare stopping thresholds.
Thus, the first three looks need 12-month current-cohort success and
18-month maximum-cohort success; the fourth needs both at 18 months. No
separate 18-month current-cohort success calculation is needed at the
earlier looks.

This example also compares switching endpoints at N=300 versus N=400. We
therefore explicitly select `horizon_scope = "all"` below, evaluating
both horizons at every planned look. The extra calculations allow
different schedules to be applied without repeating model fitting or
imputation. For a fixed schedule, omit this option to use the more
economical default, `horizon_scope = "scheduled"`. Outcome collection
runs through `final_horizon = 18` for every participant from enrollment
in either case.

``` r

null_args <- c(fixed_design, list(
  hazard_treatment = control_hazard,
  seed = 18011
))
alternative_args <- c(fixed_design, list(
  hazard_treatment = treatment_hazard,
  seed = 18012
))
```

``` r

paths <- list(
  null = do.call(sim_horizon_paths, c(null_args, list(horizon_scope = "all"))),
  alternative = do.call(sim_horizon_paths, c(alternative_args, list(horizon_scope = "all")))
)
```

    #> Goldilocks endpoint-horizon paths
    #> 500 trials; 4 interim looks; horizons: 12, 18 
    #> Maximum N: 500 ; final endpoint: 18 
    #> Horizon calculations: all 
    #> Failed calculations: 0 
    #> Memory: 42.5 Mb

Separate seeds generate independent null and alternative simulations.
Within a scenario, candidate schedules will share the same trial
histories and saved predictive evidence.

We now apply the endpoint schedule and stopping thresholds to those
saved calculations.
[`apply_horizon_rules()`](https://graemeleehickey.github.io/goldilocks/reference/apply_horizon_rules.md)
determines when each trial would stop and returns its outcome. With
`return_trace = TRUE`, it also returns the interim decision history: one
row per interim up to and including an early stop, or all four interims
if the trial continues to maximum enrollment. These histories are stored
in `results`; the complete calculations remain in `paths`. No model
fitting or imputation is repeated.

``` r

results <- list()

results$null <- apply_horizon_rules(
  paths$null, endpoint_schedule,
  Fn = rule$Fn, Sn = rule$Sn, Qn = rule$Qn, prob_ha = rule$prob_ha,
  return_trace = TRUE
)

results$alternative <- apply_horizon_rules(
  paths$alternative, endpoint_schedule,
  Fn = rule$Fn, Sn = rule$Sn, Qn = rule$Qn, prob_ha = rule$prob_ha,
  return_trace = TRUE
)
```

## Examine operating characteristics

[`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
reports the probability of success as `power`. Under the joint null used
here, this is the type I error; under the alternative, it is power for
the complete adaptive design, which may establish success at either
endpoint.

``` r

operating <- summarise_sims(results)
operating <- operating[match(names(results), operating$scenario), ]
knitr::kable(operating[c(
  "scenario", "n_used", "power", "power_mc_lower", "power_mc_upper", "mean_N"
)], digits = 3, col.names = c(
  "Scenario", "Trials used", "Success", "MC lower", "MC upper", "Mean N"
))
```

| Scenario    | Trials used | Success | MC lower | MC upper | Mean N |
|:------------|------------:|--------:|---------:|---------:|-------:|
| null        |         500 |   0.036 |    0.023 |    0.056 |  340.8 |
| alternative |         500 |   0.556 |    0.512 |    0.599 |  404.8 |

The limits are 95% Monte Carlo intervals, describing uncertainty from a
finite number of trial replicates. They are not clinical confidence
intervals. Under this example’s null, treatment and control have the
same event risks at both 12 and 18 months. Any success is therefore a
false positive, whichever endpoint establishes it. The example does not
establish type I error control at 0.025: the thresholds and schedule
need calibration together, followed by independent validation and checks
under other plausible null models. Equal risks at 18 months alone would
not guarantee equal risks at 12 months; see [Type I error across
endpoint
times](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html#type-i-error-across-endpoint-times).

Futility is reported in two ways. `stop_futility` is the ordinary
probability of stopping for binding futility; under the alternative, it
is the probability of a futility stop despite the assumed treatment
benefit. `futility_and_success_at_max` is the joint probability of a
futility stop and success had the same simulated trial continued to
N=500 with the 18-month endpoint. It is not conditional on having
stopped for futility.

``` r

knitr::kable(operating[c(
  "scenario", "stop_futility", "futility_and_success_at_max",
  "futility_and_success_at_max_mc_lower", "futility_and_success_at_max_mc_upper",
  "futility_and_success_at_max_n_missing"
)], digits = 3, col.names = c(
  "Scenario", "Futility", "Futility and max-N success", "MC lower", "MC upper",
  "Missing comparisons"
))
```

| Scenario | Futility | Futility and max-N success | MC lower | MC upper | Missing comparisons |
|:---|---:|---:|---:|---:|---:|
| null | 0.722 | 0.000 | 0.000 | 0.008 | 0 |
| alternative | 0.146 | 0.026 | 0.015 | 0.044 | 0 |

For example, if 200 of 1,000 trials stopped for futility and 40 of those
would have succeeded at maximum N, the two reported probabilities would
be 20% and 4%. The fraction among futility stops would instead be 40/200
= 20%, which is a different denominator. If futility were the only early
stopping rule, the 4% would also be the power lost, in percentage
points. When other stopping rules are present, such as stopping for
expected success, the interpretation is more complex. See [Interpreting
the two futility
measures](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html#interpreting-the-two-futility-measures).
The missing-comparison count refers to unavailable hypothetical final
analyses, not to trials that fail to demonstrate benefit.

## Benefit at 12 months but no benefit at 18 months

Equal event risks at the final endpoint do not imply equality at every
earlier endpoint. Keep the control model above, with 30% risk by month
12 and 40.5% by month 18. Now let treatment reduce the 12-month risk to
22%, but have enough events between months 12 and 18 to reach the same
40.5% final risk. The required conditional risk in the second interval
is 1-(1-0.405)/(1-0.22)=23.72\\, compared with 15% on control.

``` r

control_risk18 <- 1 - exp(-sum(control_hazard * c(12, 6)))
early_benefit_hazard <- c(
  -log(1 - 0.22) / 12,
  (-log(1 - control_risk18) + log(1 - 0.22)) / 6
)
early_benefit_risks <- data.frame(
  Arm = c("Control", "Treatment: early benefit only"),
  Risk_12 = 1 - exp(-12 * c(control_hazard[1], early_benefit_hazard[1])),
  Conditional_risk_12_18 = 1 - exp(-6 * c(
    control_hazard[2], early_benefit_hazard[2]
  )),
  Risk_18 = 1 - exp(-c(
    sum(control_hazard * c(12, 6)),
    sum(early_benefit_hazard * c(12, 6))
  ))
)
stopifnot(isTRUE(all.equal(
  early_benefit_risks$Risk_18[1], early_benefit_risks$Risk_18[2]
)))
knitr::kable(early_benefit_risks, digits = 4, col.names = c(
  "Arm", "12-month risk", "Conditional risk, 12-18 months", "18-month risk"
))
```

| Arm | 12-month risk | Conditional risk, 12-18 months | 18-month risk |
|:---|---:|---:|---:|
| Control | 0.30 | 0.1500 | 0.405 |
| Treatment: early benefit only | 0.22 | 0.2372 | 0.405 |

![Cumulative event risk from enrollment to 18 months for control and
treatment with early benefit only. At 12 months, treatment has 22
percent risk compared with 30 percent on control. Treatment risk then
rises faster, and both curves meet at 40.5 percent at 18 months. A
vertical dotted line marks month
12.](endpoint-horizons-example_files/figure-html/early-benefit-event-curves-1.png)

**Figure 3. Early benefit followed by equal event risks at 18 months.**
The curves show 1-S(t), using the same scale as Figure 2. Treatment has
lower risk at month 12, followed by a higher hazard than control between
months 12 and 18, so both arms reach 40.5% risk at month 18. This
scenario has a true treatment benefit at 12 months and a true equality
null at 18 months.

We simulate this scenario with the same enrollment, analysis settings,
priors, endpoint schedule, and decision thresholds, using an independent
seed. Each participant still has one event history spanning both
endpoints.

``` r

early_benefit_args <- c(fixed_design, list(
  hazard_treatment = early_benefit_hazard,
  seed = 18014
))
```

``` r

early_benefit_paths <- do.call(sim_horizon_paths, early_benefit_args)
early_benefit_result <- do.call(apply_horizon_rules, c(list(
  paths = early_benefit_paths, endpoint_schedule = endpoint_schedule
), rule))

early_benefit_failure_count <- nrow(early_benefit_paths$failures)
```

``` r

endpoint_sims <- early_benefit_result$sims
endpoint_outcomes <- list(
  "Success at 12 months: true benefit" = with(
    endpoint_sims, trial_success & endpoint_horizon == 12
  ),
  "Success at 18 months: false positive" = with(
    endpoint_sims, trial_success & endpoint_horizon == 18
  ),
  "Success at either endpoint" = endpoint_sims$trial_success
)
endpoint_counts <- vapply(endpoint_outcomes, sum, numeric(1))
endpoint_intervals <- t(vapply(endpoint_counts, function(count) {
  binom.test(count, nrow(endpoint_sims))$conf.int
}, numeric(2)))
endpoint_summary <- data.frame(
  Outcome = names(endpoint_outcomes),
  Count = endpoint_counts,
  Probability = endpoint_counts / nrow(endpoint_sims),
  MC_lower = endpoint_intervals[, 1],
  MC_upper = endpoint_intervals[, 2]
)
knitr::kable(endpoint_summary, digits = 3, row.names = FALSE, col.names = c(
  "Outcome", "Trials", "Probability", "MC lower", "MC upper"
))
```

| Outcome                              | Trials | Probability | MC lower | MC upper |
|:-------------------------------------|-------:|------------:|---------:|---------:|
| Success at 12 months: true benefit   |     81 |       0.162 |    0.131 |    0.197 |
| Success at 18 months: false positive |      7 |       0.014 |    0.006 |    0.029 |
| Success at either endpoint           |     88 |       0.176 |    0.144 |    0.212 |

All three probabilities use the same denominator: 500 evaluable trials
from 500 requested trials. There were 0 failed path calculations and 0
excluded trials. The intervals are exact 95% binomial Monte Carlo
intervals. The endpoint-specific rows are **unconditional probabilities
across all evaluable trials**, not probabilities conditional on stopping
at that endpoint.

Here, the second row is the probability of a false claim under the full
adaptive procedure: the 18-month null is true, while the 12-month null
is false. Adding both success rows gives overall success, but would
incorrectly count genuine 12-month findings as type I errors.
Conversely, a 12-month success cannot establish an 18-month benefit. In
the original joint-null scenario, both endpoint nulls are true, so every
success counts as a false positive.

This example illustrates which events to count; it does not validate
error control. Assessment across plausible joint and partial null
scenarios, followed by independent validation of the chosen schedule and
thresholds, is needed to support endpoint-specific claims. See [Type I
error across endpoint
times](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html#type-i-error-across-endpoint-times)
for the distinction.

## Inspect a trial and its two predictive models

We first follow the interim decisions for trial 1 in the alternative
scenario. With the seed and settings above, this trial continues through
all four interims, showing the change from a 12-month to an 18-month
success endpoint. It is an illustration; the operating characteristics
above use all evaluable trials.

The decision history below comes from `results$alternative$traces`. For
a trial that stopped at N=200, this table would end at N=200, although
`paths$alternative` would still contain its hypothetical calculations at
N=300 and N=400.

``` r

trial_id <- 1
trial_history <- subset(results$alternative$traces, trial == trial_id)

decision_table <- dplyr::select(
  trial_history,
  N = planned_N,
  Month = calendar_time,
  Endpoint = success_data_horizon,
  P_stop = ppp_stop_now,
  P_max = ppp_success_at_max,
  Decision = decision
)
knitr::kable(decision_table, digits = 3, row.names = FALSE)
```

|   N |  Month | Endpoint | P_stop | P_max | Decision |
|----:|-------:|---------:|-------:|------:|:---------|
| 100 | 11.820 |       12 |   0.00 |  0.29 | continue |
| 200 | 22.258 |       12 |   0.01 |  0.16 | continue |
| 300 | 31.316 |       12 |   0.00 |  0.31 | continue |
| 400 | 39.159 |       18 |   0.01 |  0.05 | continue |

`Month` is calendar time since first enrollment; `Endpoint` is the
success endpoint measured in months of participant follow-up. `P_stop`
is the predictive probability of success if enrollment stops now and the
enrolled participants are followed to that endpoint. `P_max` is the
predictive probability of success if enrollment continues to N=500, with
an 18-month endpoint. A low `P_max` supports stopping for futility. At
N=400, it equals the futility threshold of 0.05. Futility requires a
value strictly below the threshold, so this trial continues to maximum
enrollment.

Next, inspect the data used to fit the two predictive models at N=300.
The success model predicts the 12-month result in the 300 enrolled
participants; the futility model predicts the 18-month result after
enrollment of 500 participants. Both models are fitted using only
follow-up already observed at this interim, at calendar month 31.3.

We retrieve these model summaries from the complete calculations in
`paths$alternative`. The third interim is N=300, and its two saved
models are ordered by endpoint: 12 months first, then 18 months.

``` r

trial_path <- paths$alternative$trials[[trial_id]]
at_300 <- trial_path$interims[[3]]

success_model <- at_300[[1]]$diagnostics$posterior  # 12-month endpoint
futility_model <- at_300[[2]]$diagnostics$posterior # 18-month endpoint

success_model$Model <- "Success: 12 months"
futility_model$Model <- "Futility: 18 months"
model_table <- rbind(success_model, futility_model)

model_table <- dplyr::select(
  model_table,
  Model, Arm = arm,
  From = interval_start, To = interval_end,
  Events = observed_events,
  Follow_up = observed_exposure,
  Mean_hazard = posterior_mean_hazard
)
```

``` r

knitr::kable(model_table, digits = 3, row.names = FALSE)
```

| Model               | Arm       | From |  To | Events | Follow_up | Mean_hazard |
|:--------------------|:----------|-----:|----:|-------:|----------:|------------:|
| Success: 12 months  | control   |    0 |  12 |     34 |  1202.142 |       0.028 |
| Success: 12 months  | treatment |    0 |  12 |     30 |  1250.958 |       0.024 |
| Futility: 18 months | control   |    0 |  12 |     34 |  1202.142 |       0.028 |
| Futility: 18 months | control   |   12 |  18 |      7 |   272.790 |       0.026 |
| Futility: 18 months | treatment |    0 |  12 |     30 |  1250.958 |       0.024 |
| Futility: 18 months | treatment |   12 |  18 |      5 |   280.367 |       0.018 |

`From` and `To` define intervals of time since enrollment, in months.
`Events` and `Follow_up` are the observed event counts and
participant-months in each interval. `Mean_hazard` is the posterior mean
hazard per month after combining those observations with the Gamma prior
specified above.

The 0–12-month rows are identical in the two models. The futility model
additionally uses observed events and follow-up between months 12 and
18; these observations do not enter the 12-month success model. This is
why the two predictions can use different amounts of information at the
same interim. [Technical details of prespecified endpoint
horizons](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html#two-data-cuts-at-the-same-calendar-date)
explains the data restrictions when an endpoint falls within a hazard
interval.

## Compare an earlier switch using the same paths

We now ask whether switching to the 18-month endpoint at N=300, rather
than N=400, changes the probability of declaring success or the average
number of participants enrolled. Under the null scenario, success is a
false positive; under the alternative, its probability is the power of
the adaptive design. The comparison holds the generating assumptions,
analysis methods, and stopping thresholds fixed, so any difference is
attributable to the endpoint schedule.

The earlier schedule uses the same interim enrollment sizes and endpoint
horizons as the original schedule. We can therefore apply both schedules
to the same saved trials. Each simulated trial supplies the enrollment
and event histories needed to determine its outcome under either
schedule; no new trials need to be simulated.

``` r

earlier_schedule <- data.frame(
  N = c(100, 200, 300, 400),
  horizon = c(12, 12, 18, 18)
)
```

``` r

earlier_results <- lapply(paths, function(scenario_paths) {
  do.call(apply_horizon_rules, c(list(
    paths = scenario_paths,
    endpoint_schedule = earlier_schedule
  ), rule))
})
```

``` r

comparison <- rbind(
  data.frame(Switch = "N = 400", summarise_sims(results)),
  data.frame(Switch = "N = 300", summarise_sims(earlier_results))
)
comparison <- comparison[order(
  match(comparison$scenario, names(results)),
  match(comparison$Switch, c("N = 400", "N = 300"))
), ]
knitr::kable(comparison[c(
  "scenario", "Switch", "power", "stop_futility", "mean_N"
)], digits = 3, row.names = FALSE, col.names = c(
  "Scenario", "Switch to 18 months", "Success", "Futility", "Mean N"
))
```

| Scenario    | Switch to 18 months | Success | Futility | Mean N |
|:------------|:--------------------|--------:|---------:|-------:|
| null        | N = 400             |   0.036 |    0.722 |  340.8 |
| null        | N = 300             |   0.032 |    0.724 |  340.4 |
| alternative | N = 400             |   0.556 |    0.146 |  404.8 |
| alternative | N = 300             |   0.560 |    0.146 |  404.8 |

The table describes each schedule separately. To assess the effect of
switching earlier, we also need the **difference between schedules** and
the precision with which the simulations estimate that difference. Here,
define the difference as the success probability with the switch at
N=300 minus that with the switch at N=400. A positive value means higher
power under the alternative, but a higher false-positive probability
under the null.

Both schedules are evaluated on the same simulated trials. To quantify
Monte Carlo uncertainty in their difference in success probability,
calculate the difference between the two success indicators within each
trial, then summarize those differences across trials. The two estimated
probabilities are correlated because they use the same simulated
histories; treating them as estimates from independent simulation runs
would ignore that correlation.

For a worked comparison of power, first match the alternative-scenario
outcomes by trial identifier. The check below requires an outcome under
both schedules for every requested trial, so failed or missing results
cannot be silently dropped from the comparison.

``` r

original <- results$alternative$sims
earlier <- earlier_results$alternative$sims

paired <- merge(
  original[c("trial", "trial_success")],
  earlier[c("trial", "trial_success")],
  by = "trial", all = TRUE,
  suffixes = c("_original", "_earlier")
)
stopifnot(nrow(paired) == fixed_design$N_trials, !anyNA(paired))
```

Subtracting the original schedule’s success indicator from the earlier
schedule’s indicator gives one value per simulated trial:

- **+1** if only the earlier-switch schedule succeeds;
- **−1** if only the original schedule succeeds;
- **0** if both succeed or both fail.

The mean of these values estimates the difference in power. Their
standard deviation, divided by the square root of the number of
simulated trials, is its Monte Carlo standard error (MCSE). This
measures uncertainty from using a finite number of simulations under the
stated assumptions. We multiply both quantities by 100 to express them
in percentage points.

``` r

success_difference <- paired$trial_success_earlier - paired$trial_success_original
n_pairs <- nrow(paired)

power_difference <- mean(success_difference)
difference_mcse <- sd(success_difference) / sqrt(n_pairs)

paired_summary <- data.frame(
  Trials = n_pairs,
  Difference_pp = 100 * power_difference,
  MCSE_pp = 100 * difference_mcse
)
knitr::kable(paired_summary, digits = 3, col.names = c(
  "Paired trials", "Power difference (percentage points)", "MCSE (percentage points)"
))
```

| Paired trials | Power difference (percentage points) | MCSE (percentage points) |
|---:|---:|---:|
| 500 | 0.4 | 0.566 |

In these simulations, 5 trials succeed only with the earlier switch and
3 succeed only with the original switch. These counts cancel, giving an
estimated power difference of 0.4 percentage points, but its MCSE is
0.57 percentage points. The equal power estimates in the first table
therefore do not establish that the two schedules have equal power. More
simulated trials would improve the precision of this comparison.

Using `$null` in both inputs instead gives the change in false-positive
probability. The same principle applies to average enrollment: calculate
the difference in `N_enrolled` within each trial, then summarize those
differences. Assessing a schedule involves these trade-offs as well as
its success probability.

Different `Fn`, `Sn`, `Qn`, and `prob_ha` values can also be compared
using the saved paths. A new generating scenario, prior, null margin,
final horizon, or imputation count requires new paths. If these
comparisons are used to choose a schedule, evaluate the chosen design in
independent simulations; this illustrative comparison does not establish
an optimal switch point or validate error control.

## Optional endpoint-specific margins

The main example uses `h0 = 0` at both endpoints. To illustrate
`horizon_settings`, suppose success instead requires a
treatment-minus-control risk difference below -0.03 at 12 months and
below -0.05 at 18 months. These represent absolute risk reductions
greater than 3 and 5 percentage points, respectively, for the current
`method = "bayes-bin"` and `alternative = "less"` settings.

``` r

margin_args <- alternative_args
margin_args$horizon_settings <- data.frame(
  horizon = c(12, 18),
  h0 = c(-0.03, -0.05)
)
margin_args$seed <- 18015
margin_paths <- do.call(sim_horizon_paths, margin_args)
margin_result <- do.call(apply_horizon_rules, c(list(
  paths = margin_paths, endpoint_schedule = endpoint_schedule
), rule))
```

This is an optional illustration and does not alter the main example.
Changing `h0` changes the success hypothesis, so it requires new paths;
changing only `prob_ha` changes the evidence threshold and can reuse
existing paths. Because `prior_bin` is omitted from `horizon_settings`,
the common Beta(1, 1) priors remain in use at both horizons. The
optional `rmst_tau` column applies to `method = "rmst"`, rather than
this binary analysis.

## Direct simulation and analysis dates

When evaluating one fixed schedule,
[`sim_horizon_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_trials.md)
calculates current-cohort success only at the scheduled endpoint,
retains the required final-horizon futility prediction, and skips
interim calculations after a terminal stop. The short run below
reproduces the first three alternative-scenario trials from the
complete-path calculation. It retains the same set of horizons,
settings, and seed; only the number of requested trials is reduced.

``` r

direct_args <- alternative_args
direct_args$N_trials <- 3
direct <- do.call(sim_horizon_trials, c(direct_args, rule))
```

The three-trial result is saved alongside the complete-path results when
this example is regenerated. The check below compares results calculated
together under the same R and package versions; it does not require a
new simulation on another system to reproduce a saved result exactly.

``` r

reference <- results$alternative$sims[results$alternative$sims$trial <= 3, ]
stopifnot(identical(direct$sims, reference))
direct_table <- direct$sims[c(
  "trial", "N_enrolled", "endpoint_horizon", "stopping_reason", "trial_success"
)]
direct_table$stopping_reason <- paste0("`", direct_table$stopping_reason, "`")
knitr::kable(direct_table, format = "pipe", col.names = c(
  "Trial", "N enrolled", "Endpoint", "Stopping reason", "Success"
))
```

| Trial | N enrolled | Endpoint | Stopping reason       | Success |
|------:|-----------:|---------:|:----------------------|:--------|
|     1 |        500 |       18 | `maximum_sample_size` | FALSE   |
|     2 |        200 |       12 | `expected_success`    | TRUE    |
|     3 |        500 |       18 | `maximum_sample_size` | FALSE   |

The final analysis uses the endpoint fixed when accrual stops. The
following table summarizes the analysis and decision dates in the
alternative scenario, separately by stopping reason and endpoint.

``` r

timing <- results$alternative$sims |>
  dplyr::group_by(stopping_reason, endpoint_horizon) |>
  dplyr::summarise(
    Trials = dplyr::n(),
    Mean_analysis_ready = mean(analysis_ready_time),
    Mean_decision = mean(decision_time),
    .groups = "drop"
  )
timing$stopping_reason <- paste0("`", timing$stopping_reason, "`")
knitr::kable(timing, format = "pipe", digits = 1, col.names = c(
  "Stopping reason", "Endpoint", "Trials", "Analysis ready", "Decision"
))
```

| Stopping reason       | Endpoint | Trials | Analysis ready | Decision |
|:----------------------|---------:|-------:|---------------:|---------:|
| `expected_success`    |       12 |    100 |           34.7 |     34.7 |
| `expected_success`    |       18 |     58 |           58.1 |     58.1 |
| `futility`            |       12 |     48 |           36.9 |     25.0 |
| `futility`            |       18 |     25 |           57.9 |     40.0 |
| `maximum_sample_size` |       18 |    269 |           67.8 |     67.8 |

These are calendar months from first enrollment. For expected-success
stops and maximum-enrollment trials, `decision_time` equals
`analysis_ready_time`. For futility or immediate-success stops, the
decision is made at the interim look; later follow-up does not change
it. The [technical
companion](https://graemeleehickey.github.io/goldilocks/articles/endpoint-horizons-technical.html#analysis-and-decision-dates)
gives a numerical example.

## Add dropout or save results

For a sensitivity analysis with a 5% independent dropout probability by
month 12, retain `dropout_horizon = 12` and set `prop_loss = 0.05`. This
corresponds to a dropout probability of approximately 7.4% by month 18,
before accounting for events that occur first. The snippet also requests
imputation of missing final outcomes. It requires new simulation paths
because the generating and final-analysis assumptions have changed.

``` r

dropout_args <- alternative_args
dropout_args$prop_loss <- c(control = 0.05, treatment = 0.05)
dropout_args$dropout_horizon <- 12
dropout_args$imputed_final <- TRUE
dropout_args$seed <- 18013
dropout_paths <- do.call(sim_horizon_paths, dropout_args)
dropout_result <- do.call(apply_horizon_rules, c(list(
  paths = dropout_paths, endpoint_schedule = endpoint_schedule
), rule))
```

Use the saved paths to compare additional schedules and thresholds
without repeating the trial simulations.

``` r

saveRDS(list(
  paths = paths,
  endpoint_schedule = endpoint_schedule,
  rule = rule,
  results = results,
  early_benefit = list(paths = early_benefit_paths, result = early_benefit_result)
), "endpoint-horizon-calibration.rds")
```

See [Calibrating stopping rules from complete trial
paths](https://graemeleehickey.github.io/goldilocks/articles/calibrating-stopping-rules.md)
and [Calibrating `prob_ha` for type I error
control](https://graemeleehickey.github.io/goldilocks/articles/calibrating-prob-ha.md)
for further calibration guidance.
