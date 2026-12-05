# reMARQable

``` r

library(goldilocks)
source(system.file("examples", "remarqable.R", package = "goldilocks"))
design <- remarqable_design()
```

This vignette develops an **efficacy-only, reMARQable-inspired design**.
It illustrates how predictive imputation can support two distinct
decisions: stopping enrollment when the existing cohort is sufficient,
and declaring success at a later review while some outcomes remain
pending. The assumptions and departures from the planned trial are
described below.

reMARQable compared nMARQ with THERMOCOOL catheter ablation in patients
with drug-refractory symptomatic paroxysmal atrial fibrillation. The
planned design required noninferiority on both efficacy and safety
\[1\]. Here, every predictive decision and success criterion concerns
efficacy alone. The later closeout SAP superseded the planned analyses
following study termination \[2\]; the example does not reproduce that
closeout analysis or the observed trial results.

## Analysis and time scales

Let s_T and s_C denote the probabilities of efficacy success in the
treatment and control arms. On the failure scale used by `goldilocks`,
p_a=1-s_a, so the efficacy noninferiority hypothesis is

\begin{aligned} H_0 &: p_T-p_C\ge 0.15, \\ H_1 &: p_T-p_C\<0.15.
\end{aligned}

For complete outcomes, independent uniform priors give

p_a\mid y_a,n_a\sim\operatorname{Beta}(1+y_a,1+n_a-y_a),

where y_a is the number of failures. The example declares completed-data
success when

q(D)=\Pr(p_T-p_C\<0.15\mid D)\>0.980.

The margin, Beta priors, and posterior threshold come from protocol
Section 11.5.2 \[1\]. Its prose and displayed inequality differ on
equality at 0.980; this example consistently uses the package’s strict
comparison. Numerical integration evaluates q, avoiding a second layer
of posterior Monte Carlo sampling.

``` r

analysis_settings <- list(
  method = "bayes-bin", alternative = "less", h0 = 0.15,
  prior_bin = c(1, 1), bin_method = "quadrature", prob_ha = 0.980
)
analysis_settings
#> $method
#> [1] "bayes-bin"
#> 
#> $alternative
#> [1] "less"
#> 
#> $h0
#> [1] 0.15
#> 
#> $prior_bin
#> [1] 1 1
#> 
#> $bin_method
#> [1] "quadrature"
#> 
#> $prob_ha
#> [1] 0.98
```

All times below are in **weeks**. The example assumes enrollment,
randomization, and ablation coincide. A 13-week blanking period is
followed by 39 weeks of efficacy observation, giving 52 weeks from
enrollment to complete follow-up. This explicitly resolves inconsistent
protocol wording: Section 11.5.4 describes weeks 13-52, whereas Section
11.6.3 refers to a 12-week blanking period followed by 39 weeks \[1\].
No efficacy event or exposure is modeled during blanking. Acute
failures, repeat-procedure rules, medication changes, and other clinical
endpoint components are not generated separately.

At calendar time c, patient i enrolled at e_i contributes at most

u_i(c)=\min\\39,\max(0,c-e_i-13)\\

weeks of efficacy follow-up. An observed failure truncates that
exposure. Patients still in blanking contribute zero exposure and
receive a full predictive outcome when the cohort is completed. They are
nevertheless counted toward the enrollment milestone.

## Predictive model

The efficacy model has three intervals after blanking: (0,2\], (2,8\],
and (8,39\]. The same independent Gamma priors are used in each arm \[1,
Section 11.5.4\]. The second Gamma parameter is interpreted as a
**rate**, measured in patient-weeks, consistent with updating by event
counts and exposure.

| Interval after blanking | Shape |   Rate |
|:------------------------|------:|-------:|
| 0-2 weeks               |   5.2 |  32.16 |
| 2-8 weeks               |   0.6 |  83.36 |
| 8-39 weeks              |   1.4 | 330.48 |

Table 1. Predictive Gamma priors, after the protocol’s fivefold
discount. {.table}

With d\_{aj} observed failures and E\_{aj} patient-weeks in arm a and
interval j, the update is

\lambda\_{aj}\mid D\sim
\operatorname{Gamma}(\alpha_j+d\_{aj},\beta_j+E\_{aj}).

For each predictive draw, one hazard vector is sampled per arm and
shared by that arm’s patients. Pending binary outcomes are then sampled
conditional on observed event-free exposure; future patients start at
zero exposure. Each completed dataset is assessed using the
Beta-binomial criterion above. The predictive probability is the
**proportion of completed datasets that pass**, rather than their
average posterior probability.

## Enrollment and success decisions

The maximum cohort is 500, with enrollment looks at 250, 300, 350, 400,
and 450 \[1, Section 11.6\]. At each look, PP_n predicts completed-data
efficacy success in the current cohort and PP\_{500} predicts it after
full enrollment.

| Enrolled | Stop enrollment if PPn \> | Otherwise stop for futility if PP500 \< |
|---------:|--------------------------:|----------------------------------------:|
|      250 |                      0.95 |                                    0.05 |
|      300 |                      0.95 |                                    0.05 |
|      350 |                      0.90 |                                    0.05 |
|      400 |                      0.90 |                                    0.05 |
|      450 |                      0.90 |                                    0.05 |

Table 2. Efficacy-only enrollment rules; the n = 300 boundary is an
explicit assumption. {.table}

The protocol table assigns both 0.95 and 0.90 to the 300-patient look.
The main example selects **0.95 at n=300**; a sensitivity analysis
selects 0.90. Expected success takes priority over futility, and
equality crosses neither boundary.

The modeled sequence is:

1.  At an enrollment look, stop accrual for expected efficacy success if
    PP_n\>S_n; otherwise, stop for futility if PP\_{500}\<0.05;
    otherwise, continue.
2.  If accrual stops for expected success, or reaches 500, assess the
    same cohort **16 weeks later**. Declare early efficacy success if
    its updated predictive probability exceeds 0.99.
3.  If that review does not declare success, retain the selected cohort
    and finish follow-up. Apply the completed-data posterior criterion
    after the last patient reaches 52 weeks from enrollment.

The 16-week delay and 0.99 threshold follow the planned early-success
review \[1\]. Applying them to efficacy alone changes their
interpretation. In particular, `Qn = 0.99` is **not** applied at the
enrollment looks. The helper performs the delayed review explicitly
because
[`sim_trial()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trial.md)
does not insert a review after accrual has stopped.

Futility is binding in this example: it prevents any later success
claim. This is an explicit convention where the protocol does not fully
describe subsequent decision-making. An early success claim remains a
success even if the completed-data posterior later falls below 0.980.
Decision time and completion of follow-up are reported separately.

## Assumptions used to generate trials

The protocol’s simulation Appendix A is absent from the public PDF
\[1\]. The following inputs therefore define this example independently.
In particular, predictive priors do not uniquely specify the true
hazards used to generate trials.

| Component | Example assumption |
|:---|:---|
| Analysis population | Start directly with the randomized efficacy analysis population; no roll-ins or exclusions. |
| Randomization | 1:1 allocation in blocks of two; no balancing by site or sex. |
| Enrollment | First patient at week zero; subsequent arrivals follow a Poisson process at 5 patients/week. |
| Control efficacy | 55% at the endpoint; the equal-efficacy scenario uses 55% in both arms. |
| Event-time pattern | Piecewise hazards proportional to the predictive prior means, rescaled to the chosen endpoint efficacy. |
| Dropout | None. All retained patients have complete outcomes at final follow-up. |
| Clinical time | 13 weeks of blanking plus 39 weeks of modeled efficacy observation. |
| Early-review eligibility | Review expected-success and maximum-size cohorts; exclude binding-futility cohorts. |
| Operational timing | Immediate enrollment decisions, no enrollment overrun, and no data-cleaning delay. |

Table 3. Explicit assumptions and simplifications for this example.
{.table}

The 55% efficacy scenario is reported in the protocol \[1, Section
11.3.1\]. Using it here does not transfer the original joint-endpoint
power or error calibration. For a chosen efficacy probability s, the
generating hazards are

\begin{aligned} \lambda_j(s)&=r_j\frac{-\log s}{\sum_k r_k\Delta_k}, \\
r_j&=\frac{\alpha_j}{\beta_j}, \\
(\Delta_1,\Delta_2,\Delta_3)&=(2,6,31). \end{aligned}

This guarantees survival s through the 39-week efficacy period. The
relative pattern is an assumption informed by the prior means, not a
recovered sponsor generator. A sensitivity analysis uses constant true
hazards while retaining the original predictive priors and cutpoints.

``` r

hazard <- remarqable_hazard(0.55)
hazard
#> [1] 0.194148359 0.008642511 0.005086620
exp(-sum(hazard * c(2, 6, 31)))
#> [1] 0.55
```

![Figure 1. Assumed efficacy survival after blanking. Both generating
patterns have 55% endpoint
efficacy.](remarqable_files/figure-html/generating-curves-1.png)

Figure 1. Assumed efficacy survival after blanking. Both generating
patterns have 55% endpoint efficacy.

## A worked trial

The following example shows a simulated trial with 55% efficacy in both
arms, including post-blanking follow-up and the delayed review.

``` r

RNGkind("L'Ecuyer-CMRG")
set.seed(1824394)
example <- remarqable_trial(
  efficacy_treatment = .55, efficacy_control = .55,
  N_impute = 5000, stream = .Random.seed,
  boundaries = remarqable_boundaries(design), design = design,
  keep_trace = TRUE
)
```

| Stage          |   N | Calendar week | PP current | PP maximum | Decision           |
|:---------------|----:|--------------:|-----------:|-----------:|:-------------------|
| Enrollment     | 250 |        51.397 |      0.388 |      0.625 | continue           |
| Enrollment     | 300 |        60.881 |      0.405 |      0.599 | continue           |
| Enrollment     | 350 |        69.879 |      0.243 |      0.422 | continue           |
| Enrollment     | 400 |        78.962 |      0.907 |      0.918 | promising          |
| Delayed review | 400 |        94.962 |      0.334 |         NA | complete follow-up |

Table 4. A simulated efficacy-only decision path. {.table}

This path enrolls **400 patients**, with accrual ending at week **79**.
Its early-success indicator is **FALSE**. The completed-data posterior
probability is **0.9797**, and the eventual efficacy-success indicator
under the full decision sequence is **FALSE**. Follow-up finishes at
week **131**, regardless of whether a claim was made earlier.

This realization illustrates why stopping accrual for expected success
is not a success declaration. Further follow-up reduced the predictive
probability, the delayed review did not claim success, and the final
posterior criterion was not met. Enrollment was not restarted.

## Illustrative operating characteristics

The simulations use 1000 trials per scenario and 5000 predictive draws
per assessment. The control efficacy is 55% throughout. Treatment
efficacy of **40% is the noninferiority null boundary**: the
corresponding failure risks are 60% and 45%. Equal efficacy at 55% lies
within the alternative, rather than at the null.

| Treatment efficacy | Success (95% MC interval) | Mean N | Early claim | Futility |
|-------------------:|:--------------------------|-------:|------------:|---------:|
|               0.35 | 0.1% (0.0-0.6%)           | 305.45 |       0.000 |    0.956 |
|               0.40 | 2.4% (1.5-3.6%)           | 360.00 |       0.006 |    0.794 |
|               0.55 | 90.4% (88.4-92.2%)        | 378.30 |       0.609 |    0.028 |
|               0.65 | 99.9% (99.4-100.0%)       | 283.45 |       0.945 |    0.000 |

Table 5. Main scenarios. Success includes an early claim or a passing
final analysis, except after binding futility. {.table}

![Figure 2. Reasons for ending enrollment in the main scenarios. An
early efficacy claim occurs at a later review and is not an
enrollment-stopping
category.](remarqable_files/figure-html/stopping-plot-1.png)

Figure 2. Reasons for ending enrollment in the main scenarios. An early
efficacy claim occurs at a later review and is not an
enrollment-stopping category.

The intervals quantify Monte Carlo uncertainty across simulated trials.
They do not cover uncertainty about the generating assumptions or bias
from finite predictive simulation. At the null-boundary scenario,
estimated false-positive probability is **2.4% (1.5-3.6%)**. This
estimate applies to the specified null configuration; error rates can
differ elsewhere on the noninferiority null boundary.

With 5000 predictive draws, the Monte Carlo standard error of a
predictive probability is about 0.0031 near 0.95 and 0.0014 near 0.99.
Individual decisions close to a boundary can therefore change with the
predictive simulation seed.

At equal efficacy, the example has an estimated success probability of
**90.4% (88.4-92.2%)**, a mean sample size of **378.3**, and an
early-claim probability of **60.9%**. The enrollment savings and timing
results apply to the assumed five-patient-per-week process and the
specified failure-time pattern.

### Sensitivity analyses

Each sensitivity changes one main-example setting. Lowering the
ambiguous 300-patient boundary tests the alternative reading of the
protocol table. Faster enrollment uses 10 patients/week. Constant
hazards test the assumed event-time pattern. Disabling the early claim
uses `Qn = 1` at the delayed review; enrollment rules remain unchanged.

| Assumption | Treatment efficacy | Success (95% MC interval) | Mean N | Early claim |
|:---|---:|:---|---:|---:|
| Main | 0.40 | 2.4% (1.5-3.6%) | 360.00 | 0.006 |
| Main | 0.55 | 90.4% (88.4-92.2%) | 378.30 | 0.609 |
| Sn at 300 = 0.90 | 0.40 | 3.1% (2.1-4.4%) | 360.45 | 0.011 |
| Sn at 300 = 0.90 | 0.55 | 89.0% (86.9-90.9%) | 379.05 | 0.618 |
| Constant true hazards | 0.40 | 2.2% (1.4-3.3%) | 381.75 | 0.001 |
| Constant true hazards | 0.55 | 85.2% (82.8-87.3%) | 395.95 | 0.446 |
| 10 patients/week | 0.40 | 2.0% (1.2-3.1%) | 438.05 | 0.002 |
| 10 patients/week | 0.55 | 87.8% (85.6-89.8%) | 431.95 | 0.465 |
| No early claim | 0.40 | 1.7% (1.0-2.7%) | 359.00 | 0.000 |
| No early claim | 0.55 | 88.4% (86.3-90.3%) | 376.50 | 0.000 |

Table 6. Sensitivity results at the null boundary and at equal efficacy.
{.table}

These scenarios use different trial seeds, so differences should be
assessed relative to their Monte Carlo uncertainty. Their role is to
expose dependence on the example’s assumptions, rather than to identify
an optimal rule. Removing safety from the original joint criterion,
specifying a generating model, and changing the decision sequence can
each alter operating characteristics.

### Early claims and follow-up

| Treatment efficacy | Mean decision week | Mean follow-up completion week | Early claim, final criterion not met |
|---:|---:|---:|---:|
| 0.35 | 63.361 | 113.073 | 0.000 |
| 0.40 | 82.396 | 123.900 | 0.000 |
| 0.55 | 104.220 | 127.600 | 0.001 |
| 0.65 | 74.302 | 108.322 | 0.000 |

Table 7. Decision timing and later confirmation; nonconfirmation is an
unconditional probability per simulated trial. {.table}

Decision time includes early futility, early success, and final
decisions. It is not the time required to collect every patient’s
outcome. Earlier efficacy claims do not shorten the modeled follow-up
schedule.

## References

1.  Biosense Webster, Inc. *reMARQable: nMARQ Pulmonary Vein Isolation
    System for the Treatment of Paroxysmal Atrial Fibrillation*.
    Clinical study protocol, version 5.2, 19 September 2016. Sections
    11.3-11.6, pp. 72-81. ClinicalTrials.gov identifier NCT01824394.
    [Public
    protocol](https://cdn.clinicaltrials.gov/large-docs/94/NCT01824394/Prot_000.pdf).
2.  Biosense Webster, Inc. *reMARQable Statistical Analysis Plan*.
    Version 1.0, December 2017; protocol version 5.2 and closeout plan
    dated 18 April 2017. Sections 2-3 and 12.5-12.7. [Public
    SAP](https://cdn.clinicaltrials.gov/large-docs/94/NCT01824394/SAP_001.pdf).
