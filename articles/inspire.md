# inspIRE

## Scope of the example

The single-arm inspIRE trial evaluated pulsed field ablation in patients
with drug-refractory, symptomatic paroxysmal atrial fibrillation \[1\].
Wave II included an interim analysis after 180 patients enrolled. Would
those patients provide enough evidence of effectiveness once they
completed follow-up, or should enrollment continue?

The design assumptions come from the Wave II statistical analysis plan
(SAP) \[2\]. The effectiveness endpoint included acute procedural
failure and documented recurrence of atrial fibrillation, atrial
tachycardia, or atrial flutter after the blanking period. Trial success
required both safety and effectiveness \[2,3\]. Since `goldilocks`
analyzes one endpoint at a time, we illustrate sample size selection for
effectiveness alone.

| Feature | Handling |
|:---|:---|
| Population | One fully evaluable Wave II cohort, excluding roll-in patients. |
| Endpoint | Freedom from recurrence during the 39 weeks after a 13-week blanking period. We omit acute procedural failures and assume no loss to follow-up. |
| Enrollment | Assess whether to stop at 180 and 255 patients. Enroll at most 330. |
| Futility | A stop for futility ends the trial without establishing effectiveness. |
| Early success | Omit the separate early-success analysis. Stopping enrollment for expected success still requires a final test. |
| Final test | Use a one-sided Bayesian beta-binomial test. Declare effectiveness if the posterior probability that the 12-month failure-free rate exceeds 50% is greater than 0.9775. |

``` r

library(goldilocks)
```

## Final test of effectiveness

Let p_E denote the probability of remaining recurrence-free from the end
of blanking through 12 months. We test

H_0: p_E \le 0.50 \qquad \text{versus} \qquad H_1: p_E \> 0.50.

If x of the n patients are failure-free, a \operatorname{Beta}(1,1)
prior gives p_E \mid x,n \sim \operatorname{Beta}(1+x,1+n-x). Once all
outcomes are known, we reject H_0 if

\Pr(p_E \> 0.50 \mid x,n) \> 0.9775.

For example, at n=180, at least 104 patients must be failure-free.
`goldilocks` models the probability of failure, 1-p_E, so we specify
`alternative = "less"` and `h0 = 0.50`. For a single arm,
`method = "bayes-bin"` with `bin_method = "quadrature"` evaluates the
posterior probability directly from the Beta distribution.

## Enrollment and follow-up

We use the SAP’s realistic monthly enrollment schedule \[2\]. We assume
enrollment and ablation coincide. The first patient enrolls at week
zero, and subsequent enrollments follow a Poisson process with a
constant rate within each month. We use 52/12 = 4.333\ldots weeks per
month and continue the last rate until enrollment closes.

``` r

monthly <- c(7.5, 10.5, 13.5, 7.5, 15, 18, 24, rep(30, 7), 24)
weeks_per_month <- 52 / 12
```

### Blanking period

A patient enrolled 10 weeks ago counts toward the sample size but
contributes no follow-up to the effectiveness analysis. A patient who
remains failure-free 18 weeks after enrollment contributes 5 weeks.
Setting `end_of_study = 39` would start counting those weeks at
enrollment.

Since `goldilocks` has no explicit blanking period, we use 52 weeks from
enrollment and set the failure hazard to zero for the first 13 weeks.
The SAP divides the next 39 weeks into intervals of 2, 6, and 31 weeks,
with relative hazards of 38.06:1.71:1 \[2\]. We scale the hazards so
that the cumulative hazard at week 52 equals -\log(p_E). For example, we
can check the failure-free probability at 60% effectiveness using
[`ppwe()`](https://graemeleehickey.github.io/goldilocks/reference/ppwe.md).

``` r

cutpoints <- c(13, 15, 21)
relative <- c(38.06, 1.71, 1)
pattern <- c(0, relative / sum(relative * c(2, 6, 31)))
hazard <- -log(0.60) * pattern
1 - ppwe(matrix(hazard, nrow = 1), end_of_study = 52, cutpoints = cutpoints)
#> [1] 0.6
```

### Predicting pending outcomes

For prediction, `goldilocks` requires positive Gamma shape and rate
parameters in every interval. As in the [reMARQable
example](https://graemeleehickey.github.io/goldilocks/articles/remarqable.md),
we approximate a zero hazard during blanking with a prior mean of
10^{-12} per week. The other three columns give the independent
\operatorname{Gamma}(0.1,0.1) priors specified for sample size selection
\[2\].

``` r

prior <- rbind(
  shape = c(1,    0.1, 0.1, 0.1),
  rate  = c(1e12, 0.1, 0.1, 0.1)
)
```

At each interim analysis, the package updates each hazard using the
observed failures and patient-weeks in that interval. For each
imputation, it draws one set of hazards and predicts the remaining
binary outcomes conditional on each patient’s follow-up. It also
predicts outcomes for the additional patients needed to reach 330. The
proportion of completed datasets that pass the final test estimates the
predictive probability of success for each sample size.

## When to stop enrollment

At n=180 and n=255, \mathrm{PP}\_n is the predictive probability of
success with the current patients, and \mathrm{PP}\_{330} is the
corresponding probability with 330 patients. Figure 1 shows the order in
which
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
applies the rules.

1.  If \mathrm{PP}\_n \> 0.90, stop enrollment for expected success and
    complete follow-up.
2.  Otherwise, if \mathrm{PP}\_{330} \< 0.025, stop for futility. The
    SAP describes stopping enrollment \[2\]. We adopt the package’s
    binding futility rule, so the trial cannot subsequently declare
    success.
3.  Otherwise, enroll another 75 patients. At 330 patients, close
    enrollment and complete follow-up.

**Figure 1.** Enrollment decisions and the final test of effectiveness.
Only trials that stop for expected success or reach 330 patients proceed
to the final test.

## A worked trial

We use 1,000 imputations per interim analysis as in the SAP \[2\]. The
design has one arm, so we omit `hazard_control`. Setting `Qn = 1`
disables immediate success at both enrollment looks.

``` r

design <- list(
  N_total = 330, interim_look = c(180, 255), end_of_study = 52,
  lambda = monthly / weeks_per_month, lambda_time = (1:14) * weeks_per_month,
  cutpoints = cutpoints, prior_surv = prior, prop_loss = 0,
  method = "bayes-bin", alternative = "less", h0 = 0.50,
  prior_bin = c(1, 1), bin_method = "quadrature", prob_ha = 0.9775,
  binary_imputation = "bernoulli", N_impute = 1000, Sn = 0.90, Fn = 0.025, Qn = 1
)
```

We first simulate one trial at 60% effectiveness. Setting
`return_trace = TRUE` records the predictions and decisions at each look
(Table 1).

``` r

set.seed(62)
trial <- do.call(sim_trial, c(design, list(
  hazard_treatment = hazard, return_trace = TRUE
)))
```

| Enrolled | Week | Pending | \mathrm{PP}\_n | \mathrm{PP}\_{330} | Decision |
|---:|---:|---:|---:|---:|:---|
| 180 | 42.8 | 152 | 0.817 | 0.872 | Continue enrollment |
| 255 | 51.7 | 210 | 0.986 | 0.985 | Stop for expected success |

**Table 1.** Interim results for one simulated trial at 60%
effectiveness. {.table}

At 180 patients, neither stopping criterion was met. At 255 patients,
\mathrm{PP}\_{255} rose to 0.986. Enrollment stopped with 210 outcomes
still pending.

At the final analysis, 158 of 255 patients were failure-free. The
posterior probability that p_E exceeded 0.50 was 0.99994. The trial
therefore met the 0.9775 threshold for effectiveness.

## Operating characteristics

We simulate 10,000 trials at each of four effectiveness rates, keeping
the enrollment schedule and stopping rules fixed. To reproduce the
simulations in R, run the code in order, starting with
[`library(goldilocks)`](https://graemeleehickey.github.io/goldilocks/).
The code below stores the results for each scenario in `oc`.

``` r

scenarios <- data.frame(
  effectiveness = c(0.50, 0.60, 0.65, 0.70),
  seed = c(20261206, 20261207, 20261208, 20261209)
)
N_trials <- 10000
```

``` r

simulations <- vector("list", nrow(scenarios))
for (i in seq_len(nrow(scenarios))) {
  simulations[[i]] <- do.call(sim_trials, c(design, list(
    hazard_treatment = -log(scenarios$effectiveness[i]) * pattern,
    N_trials = N_trials, seed = scenarios$seed[i], ncores = 8L
  )))
}
oc <- summarise_sims(simulations)
```

Table 2 gives the estimated one-sided type I error at p_E=0.50 and power
at the higher rates. The 95% Monte Carlo intervals from
[`summarise_sims()`](https://graemeleehickey.github.io/goldilocks/reference/summarise_sims.md)
quantify uncertainty due to the finite number of trials.

| True effectiveness | Rejection probability (95% MC interval) | Mean N (95% MC interval) | Futility stop |
|---:|---:|---:|---:|
| 50% | 0.0213 (0.0186, 0.0243) | 289.4 (288.3, 290.6) | 0.3188 |
| 60% | 0.9159 (0.9103, 0.9212) | 274.5 (273.3, 275.8) | 0.0080 |
| 65% | 0.9970 (0.9957, 0.9979) | 235.9 (234.8, 237.1) | 0.0010 |
| 70% | 1.0000 (0.9996, 1.0000) | 207.3 (206.5, 208.2) | 0.0000 |

**Table 2.** Operating characteristics of the effectiveness-only design.
{.table}

At the 50% performance goal, 213 of 10,000 trials met the final
effectiveness criterion. Figure 2 uses
`plot_sim_stopping(simulations[[1]])` to show why enrollment ended. At
both interim analyses, more trials stopped for futility than for
expected success.

![Stacked bars distinguish expected success and futility at 180 and 255
patients from trials reaching 330
patients.](inspire_files/figure-html/stopping-1.png)

**Figure 2.** Final sample size and reason for stopping enrollment at
50% effectiveness. Each percentage uses all 10,000 simulated trials as
the denominator.

At 65% effectiveness, estimated power was 99.70% and mean enrollment was
235.9 patients. These estimates apply to the simplified design. The SAP
simulations assumed 15% dropout for effectiveness, allowed a separate
early-success analysis, and also required success on safety \[2\]. We
retained the SAP’s final threshold without recalibrating it for this
example.

## References

1.  Duytschaever M, De Potter T, Grimaldi M, et al. Paroxysmal atrial
    fibrillation ablation using a novel variable-loop biphasic pulsed
    field ablation catheter integrated with a 3-dimensional mapping
    system: 1-year outcomes of the multicenter inspIRE study. *Circ
    Arrhythm Electrophysiol*. 2023;16:e011780.
    [doi:10.1161/CIRCEP.122.011780](https://doi.org/10.1161/CIRCEP.122.011780).
2.  Biosense Webster, Inc. *Statistical Analysis Plan: inspIRE (Wave
    II)*. Protocol BWI_2019_08. Version 1.0; 20 January 2022. Sections 6
    and 7.4; Appendix I. [Public
    SAP](https://cdn.clinicaltrials.gov/large-docs/64/NCT04524364/SAP_001.pdf#page=42).
3.  Biosense Webster, Inc. *inspIRE clinical study protocol*.
    BWI_2019_08. Version 1.0; 13 March 2020. Section 20.4.4. [Public
    protocol](https://cdn.clinicaltrials.gov/large-docs/64/NCT04524364/Prot_000.pdf).
