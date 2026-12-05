# inspIRE: an effectiveness-only example

``` r

library(goldilocks)
source(system.file("examples", "inspire.R", package = "goldilocks"))
design <- inspire_design()
```

The inspIRE trial evaluated pulsed field ablation for drug-refractory,
symptomatic paroxysmal atrial fibrillation \[1\]. Its pivotal Wave II
used Bayesian prediction to select the sample size. This vignette adapts
the effectiveness component to illustrate stopping enrollment while
participants are still completing follow-up.

**This is a simplified teaching example, not a reconstruction of the
complete trial or a validated design.** It considers effectiveness
alone, assumes no dropout, and omits the separate analysis for an early
claim of success. The actual trial required both safety and
effectiveness. Its reported overall power and type I error therefore do
not provide numerical validation targets for this example \[2,3\].

## Scope of the example

| Feature | Treatment in this example |
|:---|:---|
| Endpoints | Effectiveness only; safety and joint trial success are not simulated. |
| Population | One fully evaluable cohort. Wave I, roll-ins, and differences between the actual mITT and per-protocol populations are omitted. |
| Effectiveness failures | A post-blanking time-to-first-failure model; acute procedural failures and individual clinical failure components are not generated separately. |
| Follow-up | A 13-week blanking period followed by 39 weeks of effectiveness observation; no dropout or missing final outcomes. |
| Enrollment decisions | Predictive analyses at 180 and 255 participants, with a maximum of 330. |
| Early claim | Omitted. A promising interim decision stops enrollment; it does not establish effectiveness. |
| Final inference | The completed binary endpoint is analyzed after follow-up, including after enrollment stops for futility. |

The retained numerical settings come from the Wave II SAP, version 1.0,
dated 20 January 2022, especially Appendix I \[2\]. The combined PDF
begins with a different SAP for Wave I; the relevant Wave II appendix is
on PDF pages 42–49.

## Endpoint and final analysis

Let p_E be the probability of remaining free from effectiveness failure
through the 39-week post-blanking evaluation period. The hypothesis is

H_0: p_E \le 0.50, \qquad H_1: p_E \> 0.50.

For s event-free participants among n with complete outcomes, the
Beta(1,1) prior gives

p_E\mid s,n\sim\operatorname{Beta}(1+s,1+n-s).

The final effectiveness criterion is \Pr(p_E\>0.50\mid s,n)\>0.9775. The
package codes failures, so the corresponding settings are
`method = "bayes-bin"`, `alternative = "less"`, `h0 = 0.50`, and
`prior_bin = c(1, 1)`. A Beta distribution function evaluates this
probability directly, without posterior Monte Carlo draws.

``` r

sizes <- c(design$interim_look, design$N_total)
minimum_successes <- vapply(sizes, function(n) {
  failures <- 0:n
  min((n - failures)[inspire_score(failures, n, design) > design$prob_ha])
}, numeric(1))
knitr::kable(data.frame(
  `Complete outcomes` = sizes,
  `Minimum event-free participants` = minimum_successes,
  check.names = FALSE
), caption = "Table 1. Exact final effectiveness thresholds in the simplified design.")
```

| Complete outcomes | Minimum event-free participants |
|------------------:|--------------------------------:|
|               180 |                             104 |
|               255 |                             144 |
|               330 |                             184 |

Table 1. Exact final effectiveness thresholds in the simplified design.
{.table}

## Event times and calendar time

The generating hazards have relative magnitudes 38.06:1.71:1 in
post-blanking intervals (0,2\], (2,8\], and (8,39\] weeks \[2\]. For a
specified true effectiveness probability p_E, the helper calculates

h_3=\frac{-\log(p_E)}{2(38.06)+6(1.71)+31},\qquad h_1=38.06h_3,\qquad
h_2=1.71h_3.

Thus \exp\\-(2h_1+6h_2+31h_3)\\=p_E exactly. Recalculating these rates
avoids using rounded hazards from the SAP’s table.

``` r

hazards <- inspire_hazard(0.65)
knitr::kable(data.frame(
  `Post-blanking interval (weeks)` = c("0-2", "2-8", "8-39"),
  `Weekly hazard` = hazards,
  check.names = FALSE
), digits = 6, caption = "Table 2. Generating hazards at 65% effectiveness.")
```

| Post-blanking interval (weeks) | Weekly hazard |
|:-------------------------------|--------------:|
| 0-2                            |      0.139680 |
| 2-8                            |      0.006276 |
| 8-39                           |      0.003670 |

Table 2. Generating hazards at 65% effectiveness. {.table}

``` r

1 - ppwe(matrix(hazards, nrow = 1), end_of_study = 39,
         cutpoints = c(2, 8))
#> [1] 0.65
```

The primary accrual schedule uses the SAP’s realistic monthly
expectations \[2\]:

``` r

design$accrual
#>  [1]  7.5 10.5 13.5  7.5 15.0 18.0 24.0 30.0 30.0 30.0 30.0 30.0 30.0 30.0 24.0
```

The example assumes a piecewise-constant Poisson enrollment process
using
[`enrollment()`](https://graemeleehickey.github.io/goldilocks/reference/enrollment.md),
with the first participant at week zero. One month is defined as 52/12
weeks. The last monthly rate continues if needed to reach 330
participants. The SAP supplies monthly expectations but does not specify
the mechanism for individual arrival times; these are explicit choices
for this example.

If participant i enrolls at calendar week a_i, the look at n
participants occurs at a_n. Their available post-blanking exposure is

u_i=\min\\39,\max(0,a_n-a_i-13)\\.

The helper uses the minimum of u_i and the generated post-blanking event
time. Participants still within blanking contribute zero events and zero
exposure, but remain in the enrolled cohort and require prediction of
their outcomes. Event-free participants who complete the evaluation
period have known binary outcomes. There are no simulated acute failures
during blanking.

The blanking period cannot be omitted merely by setting a 39-week
endpoint in
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md):
doing so would give recent enrollees effectiveness exposure that is not
yet available. The supplied helper retains both clocks, uses
[`pwe_sim()`](https://graemeleehickey.github.io/goldilocks/reference/pwe_sim.md)
for event times, and stops enrollment according to the calculations
below. Final analysis occurs at a_n+52, when the last enrolled
participant has completed follow-up.

## Predictive enrollment decisions

For interval j, let D_j and Y_j denote observed failures and
post-blanking person-weeks. Independent Gamma priors, in shape-rate
form, yield

h_j\mid D_j,Y_j\sim\operatorname{Gamma}(0.1+D_j,0.1+Y_j).

For each predictive draw, one hazard vector is shared across all
participants. Conditional on that draw, a participant event-free through
q weeks has remaining failure probability 1-\exp\\-\[H(39)-H(q)\]\\. The
helper samples the missing binary outcomes directly. Participants within
blanking and future participants have q=0. This Bernoulli calculation
has the same completed-binary-outcome distribution as simulating
conditional event times; no dropout times are generated.

Let PP_n be the proportion of predictive completed datasets that meet
the final effectiveness criterion with the current cohort. Let PP\_{330}
use that cohort plus the additional participants needed to reach 330. At
each look:

1.  Stop enrollment for a promising result if PP_n\>0.90.
2.  Otherwise, stop enrollment for futility if PP\_{330}\<0.025.
3.  Otherwise, continue enrollment to the next look or the maximum
    sample size.

Equality does not cross a boundary. Both rules are treated as
**enrollment-stopping rules**: the final endpoint is evaluated after
follow-up even following a futile enrollment stop. This interpretation
follows the SAP’s description of stopping enrollment \[2\]. It differs
from
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)’s
binding futility rule, which counts such a stop as final failure. The
helper records the enrollment decision and final result separately.

There is no immediate-success decision. In package terminology `Qn = 1`
disables that option. The actual trial’s separate early-success analysis
used a survival posterior and a follow-up requirement \[2,3\]; it cannot
be represented simply by substituting its posterior threshold for `Qn`.

``` r

set.seed(62)
trial_data <- inspire_generate(effectiveness = 0.60)
interim_data <- inspire_cut(trial_data, n = 180)
set.seed(72)
probabilities <- inspire_predict(interim_data, N_impute = 5000)
probabilities
#> current maximum 
#>  0.8276  0.8718
inspire_decision(probabilities, look = 1)
#> [1] "continue"
```

The helper’s predictions are checked against
[`evaluate_interim()`](https://graemeleehickey.github.io/goldilocks/reference/evaluate_interim.md)
on an equivalent set of observed post-blanking exposures. Numerical
tests also check shared hazard uncertainty against analytical Gamma
integrals, final Beta probabilities against a binomial identity,
interval boundaries, blanking, and final analysis after a futile
enrollment stop.

## Operating characteristics of the simplified design

The saved calculation uses 10,000 trials per scenario and 5,000
predictive draws per analysis. Each scenario specifies its true
effectiveness probability and independent seed. All scenarios use the
same disclosed design, no dropout, and the realistic accrual schedule.
No failed calculation is silently omitted.

| True effectiveness | Rejection probability (95% MC interval) | Mean N | Futility stop |
|---:|:---|---:|---:|
| 0.50 | 0.0218 (0.0190, 0.0249) | 289.3 | 0.3199 |
| 0.60 | 0.9186 (0.9131, 0.9239) | 274.3 | 0.0091 |
| 0.65 | 0.9978 (0.9967, 0.9986) | 235.8 | 0.0009 |
| 0.70 | 1.0000 (0.9996, 1.0000) | 207.2 | 0.0000 |

Table 3. Simulated operating characteristics of the effectiveness-only
example. {.table}

At p_E=0.50, rejection is a false-positive result at the null boundary.
At larger values, it is power for the effectiveness component. These
estimates do not describe the probability that both clinical endpoints
succeed. The exact binomial 95% Monte Carlo intervals describe
uncertainty from the finite number of simulated trials. They do not
establish type I error control throughout the null parameter space or
remove uncertainty from finite predictive simulation and the modeling
assumptions. The inherited final threshold has not been recalibrated for
this simplified design.

| True effectiveness | N = 180 | N = 255 | N = 330 | Futility stop and final success |
|-------------------:|--------:|--------:|--------:|--------------------------------:|
|               0.50 |  0.1749 |  0.1928 |  0.6323 |                          0.0006 |
|               0.60 |  0.2739 |  0.1946 |  0.5315 |                          0.0031 |
|               0.65 |  0.4815 |  0.2927 |  0.2258 |                          0.0008 |
|               0.70 |  0.6906 |  0.2561 |  0.0533 |                          0.0000 |

Table 4. Enrollment probabilities and final success after a futile
enrollment stop. {.table}

![Figure 1. Effectiveness rejection probabilities and mean enrollment
under the simplified design. Vertical intervals show 95% Monte Carlo
uncertainty; the line at 0.025 is a reference level, not a calibrated
guarantee.](inspire_files/figure-html/power-and-enrollment-1.png)

Figure 1. Effectiveness rejection probabilities and mean enrollment
under the simplified design. Vertical intervals show 95% Monte Carlo
uncertainty; the line at 0.025 is a reference level, not a calibrated
guarantee.

## Reproducing the example

The installed helper is available through
`system.file("examples", "inspire.R", package = "goldilocks")`. A short
exploratory run is:

``` r

simulation <- inspire_simulate(
  effectiveness = 0.65, N_trials = 100, N_impute = 1000,
  seed = 20261208, ncores = 1, design = inspire_design()
)
inspire_summary(simulation)
```

The small run illustrates usage; it is not suitable for precise
operating-characteristic assessment. To regenerate the saved results
from the repository root, run:

``` bash
Rscript data-raw/inspire-sims.R 10000 5000 1
```

The script saves `vignettes/inspire-results.rds`, including every trial
result, scenario seeds, design settings, source checksums, and R and
package versions. Independent trial streams and look-specific substreams
preserve reproducibility across worker counts and keep a changed
predictive draw count from altering the generated trial histories.
Rendering reads the saved results without repeating the simulations.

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
    SAP](https://cdn.clinicaltrials.gov/large-docs/64/NCT04524364/SAP_001.pdf).
3.  Biosense Webster, Inc. *inspIRE clinical study protocol*.
    BWI_2019_08. Version 1.0; 13 March 2020. Section 20.4.4. [Public
    protocol](https://cdn.clinicaltrials.gov/large-docs/64/NCT04524364/Prot_000.pdf).
