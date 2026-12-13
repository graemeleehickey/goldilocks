# Single-arm designs with a performance goal

``` r

library(goldilocks)
```

The [two-arm randomized
trial](https://graemeleehickey.github.io/goldilocks/articles/two-arm.md)
example uses a concurrent control group. The Bayesian binary outcome
vignette includes a [single-arm
example](https://graemeleehickey.github.io/goldilocks/articles/bayesian-binary.html#single-arm-design).
Single-arm trials – in which every subject receives the experimental
therapy and the comparator is an external benchmark, often called a
performance goal (PG) or objective performance criterion (OPC) – are
common in early-phase oncology, rare-disease, and proof-of-concept
studies. This vignette shows how to set up a Goldilocks single-arm
design with
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md).

Two practical constraints on single-arm designs in this package:

- A single-arm trial is signaled by setting `hazard_control = NULL`.
- `method = "km-wald"` supports frequentist testing of Kaplan-Meier
  event risk against a fixed goal. `method = "bayes-surv"` supports
  single-arm survival analyses with piecewise-exponential event-time
  modeling. `method = "bayes-bin"` supports single-arm analyses of
  complete binary outcomes. The two-arm frequentist methods (`logrank`,
  `cox`, `rmst`, `riskdiff-wald`, and `riskdiff-fm`) require two arms
  and will raise an error if used in this mode.

## The Bayesian decision rule

In a single-arm trial there is no concurrent control, so the estimand is
the cumulative event probability in the treatment arm. Let \tau denote
`end_of_study`:

p\_{\text{treatment}} = \Pr(T^\* \le \tau),

where T^\* is the event time.

The argument `h0` plays the role of a benchmark on this scale: a target
failure probability (or, equivalently, 1 - h_0 is a target survival
probability) drawn from external evidence such as a published rate,
registry, or historical cohort. In clinical-trial terminology this
benchmark may be referred to as a performance goal (PG) or objective
performance criterion (OPC). With `alternative = "less"` and success
threshold c specified by `prob_ha`, the trial declares success when

\Pr(p\_{\text{treatment}} \< h_0 \mid \text{data}) \\\>\\ c,

i.e. when the posterior assigns enough mass to “the experimental therapy
has a lower failure rate than the benchmark”. Choosing
`alternative = "greater"` reverses the direction;
`alternative = "two.sided"` is not allowed for `method = "bayes-surv"`.

At each interim look, `prior_surv` is updated with observed events and
exposure to predict remaining follow-up. Each hypothetical completed
dataset is then analyzed with `prior_surv_final`, the prior used for the
actual final Bayesian survival analysis. The fraction that passes the
posterior success threshold drives the futility (`Fn`) and
expected-success (`Sn`) stopping rules. The default `Qn = 1` disables
the optional immediate-success rule in these examples.

The default `prior_surv_final = prior_surv` uses the same prior for
prediction and analysis. To bring external evidence into prediction
while using a weak analysis prior, specify both explicitly. `h0` remains
the fixed performance goal; it is separate from either prior. See the
[observed-interim
example](https://graemeleehickey.github.io/goldilocks/articles/interim-data.html#using-separate-predictive-and-analysis-priors)
for a worked specification of the two prior roles.

## Setting up the design

The examples use `N_mcmc = 2000` to keep them quick to run. For a final
Bayesian survival analysis, assess precision near `prob_ha` using the
[guidance on Monte Carlo
precision](https://graemeleehickey.github.io/goldilocks/articles/bayes-piecewise.html#final-analysis-with-incomplete-follow-up).

Suppose the existing standard of care has a 30% event probability by 24
months, and we are testing a new agent that we hope will reduce this to
20%. We use an interim look at 50 of 80 enrolled subjects:

``` r

end_of_study <- 24
benchmark <- 0.30                       # external standard-of-care failure rate
target    <- 0.20                       # rate we hope the new therapy achieves

# Convert the target failure rate into a constant hazard (so we can simulate)
ht <- prob_to_haz(probs = target, endtime = end_of_study)
ht
#> [1] 0.009297648
```

We set `prop_loss = 0.05`: independently of event time, dropout time is
exponential with rate -\log(0.95)/24 per month, giving a 5% dropout CDF
at 24 months. The observed proportion censored by dropout can be lower
because events can occur first; it is not a fixed count of four losses
among 80 participants. Survival analyses retain the follow-up observed
before dropout.

Now we run
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md):

``` r

out <- sim_trial(
  hazard_treatment = ht,
  hazard_control   = NULL,              # single-arm
  cutpoints        = NULL,
  N_total          = 80,
  lambda           = 5,                 # enrollments per month (constant)
  lambda_time      = NULL,
  interim_look     = 50,
  end_of_study     = end_of_study,
  prior_surv            = c(0.1, 0.1),       # Gamma(0.1, 0.1) on the hazard
  prop_loss        = 0.05,
  alternative      = "less",
  h0               = benchmark,         # benchmark failure probability
  Fn               = 0.05,
  Sn               = 0.95,
  prob_ha          = 0.95,
  N_impute         = 50,
  N_mcmc           = 2000,
  method           = "bayes-surv")

out
#>   prob_threshold margin alternative N_treatment N_control N_enrolled N_max
#> 1           0.95    0.3        less          80         0         80    80
#>   post_prob_ha est_final ppp_success stop_futility stop_immediate_success
#> 1       0.9875 0.1910975        0.08             0                      0
#>   stop_expected_success trial_success     stopping_reason decision_time
#> 1                     0          TRUE maximum_sample_size      39.05894
#>   accrual_stop_time analysis_ready_time planned_completion_time
#> 1          15.05894            39.05894                39.05894
#>   followup_person_time peak_active_followup
#> 1             1702.955                   74
```

There is no need to supply `block` or `rand_ratio`: they are redundant
in a single-arm design because no randomization is performed.

The principal trial-level quantities are:

- `N_control = 0`: no concurrent control was simulated.
- `margin = 0.30`: this is the value of `h0` that the trial is testing
  against. Note that it is on the cumulative-failure scale, not the
  survival scale.
- `est_final` is the posterior mean of p\_{\text{treatment}} at
  `end_of_study`, *not* a treatment effect relative to control.
- `post_prob_ha` is the posterior probability that p\_{\text{treatment}}
  \< h_0.

## Operating characteristics

A single trial replicate does not establish whether the design is well
calibrated. Power and type I error are estimated by repeated simulation
under alternative and null scenarios, respectively. The following
analyses are not evaluated in the vignette because they require several
minutes:

``` r

# Power: simulate under the alternative (true rate = 0.20)
out_power <- sim_trials(
  N_trials         = 1000,
  hazard_treatment = ht,
  hazard_control   = NULL,
  cutpoints        = NULL,
  N_total          = 80,
  lambda           = 5,
  lambda_time      = NULL,
  interim_look     = 50,
  end_of_study     = end_of_study,
  prior_surv            = c(0.1, 0.1),
  prop_loss        = 0.05,
  alternative      = "less",
  h0               = benchmark,
  Fn               = 0.05,
  Sn               = 0.95,
  prob_ha          = 0.95,
  N_impute         = 50,
  N_mcmc           = 2000,
  method           = "bayes-surv",
  return_trace     = TRUE,
  seed             = 3082)

# Type I error: simulate under the null (true rate = benchmark/PG/OPC = 0.30)
ht_null <- prob_to_haz(probs = benchmark, endtime = end_of_study)
out_t1error <- sim_trials(
  N_trials         = 1000,
  hazard_treatment = ht_null,
  hazard_control   = NULL,
  cutpoints        = NULL,
  N_total          = 80,
  lambda           = 5,
  lambda_time      = NULL,
  interim_look     = 50,
  end_of_study     = end_of_study,
  prior_surv            = c(0.1, 0.1),
  prop_loss        = 0.05,
  alternative      = "less",
  h0               = benchmark,
  Fn               = 0.05,
  Sn               = 0.95,
  prob_ha          = 0.95,
  N_impute         = 50,
  N_mcmc           = 2000,
  method           = "bayes-surv",
  seed             = 3083)

oc <- summarise_sims(list(
  "target event probability" = out_power,
  "benchmark event probability" = out_t1error
))
effect_by_scenario <- c(
  "target event probability" = target,
  "benchmark event probability" = benchmark
)
oc$true_event_probability <- unname(effect_by_scenario[oc$scenario])

oc
plot_sim_ocs(
  oc,
  effect = "true_event_probability",
  xlab = "True treatment event probability"
)
plot_sim_stopping(out_power)
plot_sim_decisions(out_power)
```

The operating-characteristic plot compares scenarios on the clinically
natural event-probability scale. The stopping plot then expands one
scenario to show where enrollment ends and why. Finally, the decision
map uses the retained traces to show how interim predictive
probabilities fall relative to the expected-success and futility
thresholds. For large calibration grids, retain traces only for
scenarios whose interim behavior needs closer inspection.

Calibration proceeds as for two-arm designs. Screen candidate `prob_ha`
values under the null, where the true event probability equals the
benchmark, and validate the selected design with a fresh seed and
adequate Monte Carlo precision. If sample size or the stopping
thresholds change to improve power, reassess type I error for the
revised design. The [calibration
vignette](https://graemeleehickey.github.io/goldilocks/articles/calibrating-prob-ha.md)
demonstrates this workflow; its log-rank threshold is specific to that
example.

## Frequentist Kaplan-Meier analysis

Use `method = "km-wald"` to test a single-arm event risk against a fixed
performance goal. Let T be the prespecified `end_of_study` and
p(T)=1-S(T). With `alternative = "less"`, the hypotheses are H_0:p(T)\ge
h_0 against H_1:p(T)\<h_0; the test is calculated at the boundary
p(T)=h_0. `"greater"` reverses the inequalities, and `"two.sided"` tests
equality against inequality. All alternatives refer to event risk. A
survival performance goal of 60% therefore maps to `h0 = 0.40`, with
`alternative = "less"` for superiority. The goal must be strictly
between zero and one and is treated as fixed.

At distinct observed event times t_j\le T, let n_j be the number at risk
immediately before the event time and d_j the number of events. The
Kaplan-Meier estimate and Greenwood variance are

\widehat S(T)=\prod\_{t_j\le T}\left(1-\frac{d_j}{n_j}\right),\qquad
\widehat V(T)=\widehat S(T)^2\sum\_{t_j\le T}\frac{d_j}{n_j(n_j-d_j)}.

The event-risk estimate is \widehat p(T)=1-\widehat S(T), with the same
variance. The untransformed Wald statistic is

Z=\frac{\widehat p(T)-h_0}{\sqrt{\widehat V(T)}}.

The normal-approximation P-values are \Phi(Z) for `"less"`, 1-\Phi(Z)
for `"greater"`, and 2\Phi(-\|Z\|) for `"two.sided"`. The package stores
1-P in `post_prob_ha`, reports \widehat p(T) in `est_final`, and
declares final success when `post_prob_ha > prob_ha`. Thus
`prob_ha = 0.975` specifies a nominal one-sided 2.5% final test. The
estimator and variance follow Kaplan and Meier (1958); the pointwise
normal approximation is the linear-scale procedure described by Klein
and Moeschberger (2003, Sections 4.2-4.3).

With `imputed_final = FALSE`, all participants contribute their observed
right-censored follow-up. A participant censored before T leaves the
risk set at censoring and is not assigned a known non-event outcome.
Observations after T are administratively censored at T. Events exactly
at T count, and events precede censoring at a tied time. With no
censoring before T, the estimate is the event proportion and Greenwood’s
variance reduces to \widehat p(1-\widehat p)/n.

This test assumes independent censoring and adequate information for the
normal approximation. Its finite-sample error rate can depart from the
nominal level, particularly near probability boundaries, with few
events, or with small late risk sets. It uses neither a transformation
nor a binomial score test. Empty data, no events, zero survival, and
zero variance make the Wald analysis non-estimable. Positive survival is
never extrapolated beyond the last observed follow-up. Such calculations
raise errors and use the existing simulation failure reports; they are
not assigned a success or failure score. A binding futility decision
remains an ordinary trial failure even if its optional later diagnostic
analysis is non-estimable.

Final multiple-imputation pooling is unavailable for `km-wald`. If final
outcomes require imputation, `imputed_final = TRUE` gives an informative
error. The check uses actual endpoint status in each realized cohort:
complete final outcomes use the direct analysis with either flag, even
when the generating model allowed dropout. Interim prediction remains
Bayesian: the existing piecewise-exponential model imputes event times,
and the Kaplan-Meier Wald criterion is applied to each completed
dataset.

### Worked example

This example specifies a 12-month endpoint, a 40% event-risk goal, a
true 30% event risk, and independent exponential dropout with a 20%
probability by month 12. The realized fraction censored by dropout is
smaller because events can occur first. The interim looks occur at 100
and 150 enrolled participants, with maximum enrollment 200. Immediate
success is disabled by `Qn = 1`.

``` r

set.seed(14021)
km_trial <- sim_trial(
  hazard_treatment = prob_to_haz(0.30, endtime = 12),
  hazard_control = NULL,
  N_total = 200, lambda = 8, end_of_study = 12,
  interim_look = c(100, 150), prop_loss = 0.20,
  method = "km-wald", h0 = 0.40, alternative = "less",
  prob_ha = 0.975, Fn = 0.05, Sn = 0.95, Qn = 1,
  prior_surv = c(0.1, 0.1), N_impute = 100,
  imputed_final = FALSE
)
km_trial[c("N_enrolled", "est_final", "post_prob_ha", "trial_success")]
#>   N_enrolled est_final post_prob_ha trial_success
#> 1        100 0.2565908    0.9991994          TRUE
```

The same method works in
[`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md),
[`evaluate_interim()`](https://graemeleehickey.github.io/goldilocks/reference/evaluate_interim.md),
and
[`sim_trial_paths()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial_paths.md)
with
[`apply_stopping_rules()`](https://graemeleehickey.github.io/goldilocks/reference/apply_stopping_rules.md).
For prespecified endpoint changes, use
[`sim_horizon_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_trials.md)
or
[`sim_horizon_paths()`](https://graemeleehickey.github.io/goldilocks/reference/sim_horizon_paths.md)
with
[`apply_horizon_rules()`](https://graemeleehickey.github.io/goldilocks/reference/apply_horizon_rules.md).
Supply
`horizon_settings = data.frame(horizon = c(6, 12), h0 = c(0.20, 0.40))`
when the 6- and 12-month event-risk goals differ; each hypothesis uses
its own endpoint and goal. Both goals are explicit, and the null
scenario must reflect the hypotheses being evaluated.

The example is illustrative, not a calibrated design. Assess the full
stopping rule under the null and relevant alternatives, including
censoring and predictive-model sensitivity. A nominal final-test
threshold alone does not control the adaptive design’s type I error. The
[R code for the Kaplan–Meier Wald test
simulations](https://github.com/graemeleehickey/goldilocks/blob/main/benchmarks/km-wald.R)
shows how to assess fixed-sample and adaptive designs, calculate Monte
Carlo intervals, and record calculation failures. If selecting `prob_ha`
for a 2.5% target, select using the estimated type I error below 2.5%,
report its Monte Carlo interval, and assess the selected design with
independent simulations; the interval’s upper limit need not be below
2.5%.

## A practical caveat on benchmarks

Interpretation depends on the benchmark `h0` being applicable to the
enrolled population. Changes in standard of care, patient mix, or
ascertainment can bias a historical comparison. Here `h0` is treated as
fixed; the package does not model uncertainty in the benchmark itself.
Simulating several plausible event rates, especially near the benchmark,
shows how sensitive the design is to this assumption.

## See also

- The [Two-arm randomized
  trials](https://graemeleehickey.github.io/goldilocks/articles/two-arm.md)
  vignette covers the corresponding two-arm randomized design with a
  log-rank decision rule.
- The [Bayesian piecewise-exponential
  designs](https://graemeleehickey.github.io/goldilocks/articles/bayes-piecewise.md)
  vignette covers the same decision rule used here, but in a two-arm
  setting and with non-constant hazards. The same piecewise-exponential
  specification applies to single-arm trials when
  `hazard_control = NULL` and `hazard_treatment` contains one hazard per
  interval.
- The help page for
  [`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.html)
  documents all arguments.

## References

Kaplan EL, Meier P. Nonparametric estimation from incomplete
observations. *Journal of the American Statistical Association*, 1958;
**53**: 457-481.
[doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452).

Klein JP, Moeschberger ML. *Survival Analysis: Techniques for Censored
and Truncated Data*. 2nd ed. Springer, 2003. Sections 4.2-4.3.
[doi:10.1007/b97377](https://doi.org/10.1007/b97377).
