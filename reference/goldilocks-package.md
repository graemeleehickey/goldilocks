# goldilocks: Adaptive Trial Designs for Survival and Binary Endpoints

Implements Goldilocks adaptive trial designs for time-to-event and
fixed-time binary endpoints. Outcomes are generated with a piecewise
exponential model, with conjugate Gamma priors used for predictive
imputation. Final analyses may use log-rank, Cox, or restricted mean
survival time tests, a single-arm Kaplan-Meier Wald test, Bayesian
piecewise-exponential inference, frequentist risk differences, or
Bayesian beta-binomial inference. The method closely follows Broglio and
colleagues (2014)
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569)
and supports simulation of design operating characteristics. Complete
trial paths can be simulated once and reused to calibrate stopping rules
and final success thresholds without repeating predictive imputation or
model fitting. Prespecified changes in endpoint timing use separate
follow-up data cuts for success and futility prediction, with reusable
simulation paths for schedule calibration.

## See also

Useful links:

- <https://graemeleehickey.github.io/goldilocks/>

- <https://github.com/graemeleehickey/goldilocks>

- <https://CRAN.R-project.org/package=goldilocks>

- Report bugs at <https://github.com/graemeleehickey/goldilocks/issues>

## Author

**Maintainer**: Graeme L. Hickey <graemeleehickey@gmail.com>
([ORCID](https://orcid.org/0000-0002-4989-0054))

Authors:

- Ying Wan <ying.wan@bd.com>

- Thevaa Chandereng <tc3123@cumc.columbia.edu>
  ([ORCID](https://orcid.org/0000-0003-4078-9176)) (bayesDP code as a
  template)

- Donald Musgrove ([ORCID](https://orcid.org/0000-0003-3506-6301))

Other contributors:

- Becton, Dickinson and Company (Original contributions through version
  0.3.0) \[copyright holder\]

- Tim Kacprowski <t.kacprowski@tu-braunschweig.de> (For code from
  fastlogrank R package.) \[contributor\]
