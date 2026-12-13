# reMARQable

## Clinical question

reMARQable was a randomized, multicenter trial of catheter ablation in
patients with symptomatic paroxysmal atrial fibrillation who had
recurrent symptoms despite drug therapy or could not tolerate it. The
trial compared two systems for electrically isolating the pulmonary
veins. Patients were randomized 1:1 to ablation with the nMARQ system or
a THERMOCOOL catheter.

Trial success required noninferiority of nMARQ to THERMOCOOL for both
efficacy and safety. For efficacy, the investigators assessed freedom
from electrocardiographically documented, symptomatic atrial
fibrillation, atrial tachycardia, or atrial flutter from 3 to 12 months
after ablation. Recurrences during the first 3 months (the blanking
period) did not count. Procedural failure, certain repeat ablations, and
changes in antiarrhythmic therapy could also constitute failure. The
primary safety endpoint captured prespecified adverse events within 7
days, with longer surveillance for pulmonary vein stenosis and
atrioesophageal fistula.

The trial used a Goldilocks design to select the sample size. At the
first planned interim analysis, many of the 250 patients would still be
in follow-up. How likely was the trial to meet both endpoints with those
patients alone? How likely was success if enrollment continued to 500?

We use the publicly available clinical investigation plan (CIP) \[1\]
and statistical analysis plan (SAP) \[2\] to reconstruct the planned
design. The SAP also describes changes made when the trial ended
prematurely, including cancellation of the 300-patient analysis. The
simulations below retain the planned enrollment schedule.

[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
analyzes one endpoint at a time. We therefore apply the enrollment rules
to efficacy alone. The CIP also allowed an early claim of success if the
predicted probability of meeting both endpoints exceeded 0.99 at a
separate analysis 16 weeks after enrollment closed. The package
schedules interim analyses by enrollment count, so we omit that
analysis. In this example, a trial can establish noninferiority only at
the final analysis.

``` r

library(goldilocks)
```

## Efficacy analysis

We analyze the randomized patients as assigned and exclude the
nonrandomized roll-in cohort. Let s_T and s_C be the probabilities of
remaining free of efficacy failure in the nMARQ and THERMOCOOL arms,
respectively. The noninferiority margin allows a reduction of less than
15 percentage points in s_T relative to s_C. Because `goldilocks` models
failure, we set p_a=1-s_a for arm a\in\\T,C\\ and test

H_0: p_T-p_C\ge 0.15 \qquad \text{versus} \qquad H_1: p_T-p_C\<0.15.

With independent \operatorname{Beta}(1,1) priors and y_a failures among
n_a patients in arm a, the posterior distribution of the failure
probability is

p_a\mid y_a,n_a\sim\operatorname{Beta}(1+y_a,1+n_a-y_a).

Given the complete data D, we conclude that nMARQ is noninferior for
efficacy if

q(D)=\Pr(p_T-p_C\<0.15\mid D)\>0.980.

We use `method = "bayes-bin"` with `bin_method = "quadrature"` to
calculate this probability by numerical integration.

## Predicting pending outcomes

We assume that enrollment, randomization, and ablation coincide. We
represent the first year as 13 weeks of blanking followed by 39 weeks of
efficacy follow-up. At calendar time c, a patient enrolled at time e_i
has up to

u_i(c)=\min\\39,\max(0,c-e_i-13)\\

weeks of efficacy follow-up. An observed failure ends the patient’s time
at risk. For example, a patient enrolled 18 weeks ago who remains
event-free contributes 5 weeks of efficacy follow-up. A patient enrolled
10 weeks ago counts toward enrollment but has yet to enter the efficacy
observation period.

The CIP specifies a piecewise exponential model with three intervals
after blanking. We assign independent Gamma priors to the weekly hazards
in each arm and interval. The shape and rate parameters in Table 1 give
the historical THERMOCOOL data one-fifth of their original weight.

``` r

shape <- c(26, 3, 7) / 5
rate <- c(160.8, 416.8, 1652.4) / 5
```

| Interval j | Weeks after blanking | Shape \alpha_j | Rate \beta_j |
|-----------:|:---------------------|---------------:|-------------:|
|          1 | (0, 2\]              |            5.2 |        32.16 |
|          2 | (2, 8\]              |            0.6 |        83.36 |
|          3 | (8, 39\]             |            1.4 |       330.48 |

**Table 1.** Gamma priors for the failure hazards in each arm. {.table}

In arm a and interval j, let d\_{aj} denote the number of observed
failures and E\_{aj} the exposure in patient-weeks. Given interim data
D_n from n patients, the posterior distribution of the weekly hazard is

\lambda\_{aj}\mid D_n\sim \operatorname{Gamma}(\alpha_j+d\_{aj},\\
\beta_j+E\_{aj}).

`goldilocks` measures time from enrollment, so the cutpoints are at
weeks 13, 15, and 21. We generate no failures during blanking. For
prediction, the package requires positive Gamma parameters in every
interval. We approximate a zero hazard in the first column of `prior`
using a shape of 1 and a rate of 10^{12}. The resulting prior predictive
probability of failure during blanking is approximately
1.3\times10^{-11}.

``` r

prior <- cbind(c(1, 1e12), rbind(shape, rate))
cutpoints <- c(13, 15, 21)
```

For each imputation, the package draws one set of hazards per arm and
predicts each pending outcome conditional on the patient’s event-free
follow-up. For patients yet to enroll, it predicts the entire outcome.
The predictive probability of success is the proportion of completed
trials in which q(D)\>0.980.

## When to stop enrollment

At each interim analysis, \mathrm{PP}\_n is the predictive probability
of establishing noninferiority if enrollment stops with the current n
patients. \mathrm{PP}\_{500} is the corresponding probability if
enrollment continues to 500 patients.

Table 2 gives the thresholds for expected success (S_n) and futility
(F_n). We apply them in the order shown in Figure 1.

1.  If \mathrm{PP}\_n\>S_n, stop enrollment for expected success and
    complete follow-up of the enrolled patients.
2.  If the first criterion is unmet and \mathrm{PP}\_{500}\<F_n, stop
    for futility. This decision is binding.
3.  Otherwise, enroll another 50 patients. At 500 patients, close
    enrollment and complete follow-up.

The CIP lists both 0.95 and 0.90 for S\_{300}. We use 0.95 in the main
analysis and examine 0.90 in a sensitivity analysis. With the main rule,
a predictive probability of exactly 0.95 at 300 patients is insufficient
to stop for expected success.

``` r

looks <- seq(250, 450, by = 50)
Sn <- c(0.95, 0.95, 0.90, 0.90, 0.90)
```

| Enrolled n | Expected success (\mathrm{PP}\_n \> S_n) | Futility (\mathrm{PP}\_{500} \< F_n) |
|---:|---:|---:|
| 250 | 0.95 | 0.05 |
| 300 | 0.95 | 0.05 |
| 350 | 0.90 | 0.05 |
| 400 | 0.90 | 0.05 |
| 450 | 0.90 | 0.05 |

**Table 2.** Predictive probability thresholds for enrollment decisions.
{.table}

**Figure 1.** Enrollment decisions for the efficacy endpoint. Stopping
for expected success fixes the sample size. The final analysis
determines whether the trial succeeds.

## Simulating efficacy failures

The protocol assumed 55% efficacy in each arm. The public documents do
not specify the three hazards used to generate failures. We assume that
their relative magnitudes follow the prior means in Table 1 and scale
them to give the required probability of remaining failure-free at 12
months.

Let s denote that probability in a given arm. For interval j=1,2,3 after
blanking, r_j=\alpha_j/\beta_j is the prior mean hazard and \Delta_j is
the interval length in weeks, with
(\Delta_1,\Delta_2,\Delta_3)=(2,6,31). The generating hazard in interval
j is

h_j(s)=\frac{-\log(s)\\r_j}{\sum\_{k=1}^3 r_k\Delta_k}.

The denominator is the cumulative hazard over all three intervals under
the prior means. Rescaling makes the cumulative hazard -\log(s). We
prepend a zero for blanking and use
[`ppwe()`](https://graemeleehickey.github.io/goldilocks/reference/ppwe.md)
to check the implied efficacy.

``` r

width <- c(2, 6, 31)
r <- shape / rate
pattern <- c(0, r / sum(r * width))
hazard <- -log(0.55) * pattern
hazard
#> [1] 0.000000000 0.194148359 0.008642511 0.005086620
1 - ppwe(matrix(hazard, nrow = 1), end_of_study = 52, cutpoints = cutpoints)
#> [1] 0.55
```

The main model places more failures shortly after blanking. We also
examine a constant hazard of -\log(s)/39 per week after blanking. Figure
2 shows how the two assumptions change the information available at an
interim analysis even when 12-month efficacy is identical.

![Failure-free probability decreases more sharply just after blanking
with the piecewise hazard. Both curves end at
55%.](remarqable_files/figure-html/generating-curves-1.png)

**Figure 2.** Probability of remaining failure-free after blanking under
two assumptions about the timing of failures. Both give 55% efficacy at
12 months.

## A worked trial

We assume that patients enroll according to a Poisson process at five
per week, with the first patient enrolled at week zero. We randomize in
blocks of two without stratification and assume no loss to follow-up. We
model time to the first efficacy failure after blanking without
simulating procedural failures, repeat ablations, or medication changes
separately. Enrollment decisions take effect immediately.

The following settings are common to all scenarios. `Fn = 0.05` sets the
futility threshold at every look. Setting `Qn = 1` disables an immediate
declaration of success during enrollment.

``` r

design <- list(
  N_total = 500, interim_look = looks, end_of_study = 52,
  cutpoints = cutpoints, prior_surv = prior,
  block = 2, rand_ratio = c(control = 1, treatment = 1), prop_loss = 0,
  method = "bayes-bin", alternative = "less", h0 = 0.15,
  prior_bin = c(1, 1), bin_method = "quadrature", prob_ha = 0.980,
  binary_imputation = "bernoulli", N_impute = 1000, Fn = 0.05, Qn = 1
)
```

We simulate one trial with 55% efficacy in both arms. Setting
`return_trace = TRUE` records each interim decision.

``` r

set.seed(1824396)
trial <- do.call(sim_trial, c(design, list(
  hazard_treatment = hazard, hazard_control = hazard,
  lambda = 5, Sn = Sn, return_trace = TRUE
)))
```

| Enrolled | Week | Pending | \mathrm{PP}\_n | \mathrm{PP}\_{500} | Decision |
|---:|---:|---:|---:|---:|:---|
| 250 | 47.3 | 182 | 0.647 | 0.806 | Continue |
| 300 | 54.4 | 206 | 0.920 | 0.938 | Continue |
| 350 | 61.9 | 222 | 0.601 | 0.688 | Continue |
| 400 | 73.7 | 199 | 0.545 | 0.651 | Continue |
| 450 | 83.6 | 204 | 0.904 | 0.905 | Stop for expected success |

**Table 3.** Interim predictions and enrollment decisions in one
simulated trial. {.table}

At the 300-patient analysis, \mathrm{PP}\_{300} was 0.920. This would
have been sufficient to stop enrollment under the 0.90 rule. With the
main threshold of 0.95, enrollment continued. By the next analysis, the
predictive probability for the current cohort had fallen to 0.601.

Enrollment stopped at 450 patients, when 204 outcomes were still
pending. After follow-up, the posterior probability of noninferiority
was 0.9996. This exceeded 0.980, so the trial met the efficacy
criterion.

## Operating characteristics

We simulate 1,000 trials per scenario with 1,000 imputations at each
interim analysis. THERMOCOOL efficacy is 55% throughout. We vary nMARQ
efficacy from 35% to 65%. The sensitivity analyses change one assumption
at a time at 40% and 55% nMARQ efficacy, using the same seeds as the
corresponding main scenarios.

``` r

scenarios <- data.frame(
  setting = c(rep("Main", 4), rep("Lower threshold", 2),
              rep("Constant hazard", 2), rep("Faster enrollment", 2)),
  efficacy = c(0.35, 0.40, 0.55, 0.65, 0.40, 0.55, 0.40, 0.55, 0.40, 0.55),
  Sn300 = c(rep(0.95, 4), 0.90, 0.90, rep(0.95, 4)),
  weekly_rate = c(rep(5, 8), 10, 10),
  seed = c(1824395, 1824396, 1824397, 1824398, rep(c(1824396, 1824397), 3))
)
N_trials <- 1000
```

To reproduce the simulations in R, run the code in order, starting with
[`library(goldilocks)`](https://graemeleehickey.github.io/goldilocks/).
The code below stores the results for each scenario in `oc`. You can set
`ncores <- 1L` to use a single core without changing the simulated
trials.

``` r

ncores <- 8L
simulations <- vector("list", nrow(scenarios))
for (i in seq_len(nrow(scenarios))) {
  s <- scenarios[i, ]
  h <- if (s$setting == "Constant hazard") c(0, rep(1 / 39, 3)) else pattern
  simulations[[i]] <- do.call(sim_trials, c(design, list(
    hazard_treatment = -log(s$efficacy) * h,
    hazard_control = -log(0.55) * h,
    lambda = s$weekly_rate, Sn = c(0.95, s$Sn300, 0.90, 0.90, 0.90),
    N_trials = N_trials, seed = s$seed, ncores = ncores
  )))
}
oc <- summarise_sims(simulations)
oc <- oc[match(seq_len(nrow(scenarios)), oc$scenario), ]
oc$enrollment_week <- vapply(
  simulations, function(x) mean(x$sims$accrual_stop_time), numeric(1)
)
oc$decision_week <- vapply(
  simulations, function(x) mean(x$sims$decision_time), numeric(1)
)
```

### Main analysis

Table 4 reports time from the first enrollment. A futility decision ends
the trial at that interim analysis. Otherwise, the trial reaches a
decision when all efficacy outcomes are known. Figure 3 shows why
enrollment ended in each scenario.

| nMARQ efficacy | Noninferiority | Mean N | Enrollment ends (week) | Decision (week) |
|---------------:|---------------:|-------:|-----------------------:|----------------:|
|            35% |           0.0% |  305.9 |                   61.2 |            63.5 |
|            40% |           2.4% |  360.6 |                   72.0 |            82.8 |
|            55% |          90.0% |  378.3 |                   75.6 |           125.7 |
|            65% |          99.9% |  284.1 |                   56.5 |           108.3 |

**Table 4.** Percentage of trials establishing noninferiority, mean
sample size, and mean time to close enrollment and reach a decision.
{.table}

When efficacy is 40% with nMARQ and 55% with THERMOCOOL, the difference
is exactly the 15-percentage-point noninferiority margin. Of the 1,000
simulated trials, 24 incorrectly concluded that nMARQ was noninferior.
The estimated one-sided type I error is therefore 2.4% at this point on
the null boundary. Assessing control of type I error across the full
null hypothesis would require examining other pairs of efficacy rates.

At 55% efficacy in both arms, estimated power was 90.0% and mean
enrollment was 378.3 patients. These estimates apply to the
efficacy-only design. The original trial required noninferiority for
both efficacy and safety.

![As nMARQ efficacy increases, stops for futility become less frequent
and stops for expected success become more
frequent.](remarqable_files/figure-html/stopping-plot-1.png)

**Figure 3.** Reasons enrollment ended in the main scenarios. Trials
that stopped for expected success still had to meet the final
noninferiority criterion.

### Sensitivity analyses

We lower S\_{300} to 0.90, assume a constant failure hazard after
blanking in both arms, or increase enrollment from five to ten patients
per week. The predictive model stays the same in all three comparisons.

| Assumption           | Type I error | Mean N (40%) | Power | Mean N (55%) |
|:---------------------|-------------:|-------------:|------:|-------------:|
| Main                 |         2.4% |        360.6 | 90.0% |        378.3 |
| S\_{300}=0.90        |         2.4% |        360.1 | 90.2% |        373.3 |
| Constant hazard      |         1.9% |        381.2 | 88.7% |        397.5 |
| 10 patients per week |         2.0% |        435.9 | 90.2% |        431.5 |

**Table 5.** Type I error at 40% nMARQ efficacy and power at 55%, with
mean enrollment under each assumption. {.table}

Faster enrollment leaves less time for outcomes to accrue before each
analysis. At 55% efficacy in both arms, doubling the weekly enrollment
rate increased the mean sample size from 378.3 to 431.5 patients. Under
the constant hazard, more failures occurred later in follow-up. Mean
enrollment rose to 397.5 patients even though 12-month efficacy was
unchanged.

## References

1.  Biosense Webster, Inc. [*reMARQable: nMARQ Pulmonary Vein Isolation
    System for the Treatment of Paroxysmal Atrial
    Fibrillation*](https://cdn.clinicaltrials.gov/large-docs/94/NCT01824394/Prot_000.pdf).
    Clinical study protocol, version 5.2, 19 September 2016.
    ClinicalTrials.gov NCT01824394.
2.  Biosense Webster, Inc. [*reMARQable Statistical Analysis
    Plan*](https://cdn.clinicaltrials.gov/large-docs/94/NCT01824394/SAP_001.pdf).
    Version 1.0, December 2017.
