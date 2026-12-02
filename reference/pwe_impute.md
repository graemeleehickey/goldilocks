# Impute piecewise exponential time-to-event outcomes

Draws an event time from a piecewise-exponential distribution
conditional on a subject remaining event-free through the observed
follow-up time, with optional administrative censoring.

## Usage

``` r
pwe_impute(time, hazard, cutpoints = NULL, maxtime = NULL)
```

## Arguments

- time:

  A required numeric vector of finite, non-negative event-free follow-up
  times for subjects who have not had an event. When `maxtime` is
  supplied, no value may exceed it. A zero-length vector returns a
  zero-row data frame. Values are not recycled against other arguments.

- hazard:

  A required numeric vector of finite, non-negative event rates, with
  one value per interval defined by `cutpoints`. If the final rate is
  zero, `maxtime` must be supplied.

- cutpoints:

  `NULL` (the default), or a numeric vector of finite, positive,
  strictly increasing interior times at which the hazard rate changes.
  The number of hazard rates must be one greater than the number of
  cutpoints. Use `NULL` for a constant hazard.

- maxtime:

  `NULL` (the default), or a single finite, positive numeric
  administrative censoring time. When supplied, it must be later than
  every cutpoint.

## Value

A data frame with one row per subject and columns `time`, the imputed
event or censoring time, and `event`, coded `1` for an event and `0` for
administrative censoring.

## Details

Let \\T\\ be the event time, \\S(t) = P(T \> t)\\ the survival function,
and \\F(t) = 1 - S(t)\\ the cumulative distribution function. For a
subject who remains event-free through time \\s\\, the conditional
survival probability at \\t \ge s\\ is

\$\$P(T \> t \mid T \> s) = \frac{P(T \> t, T \> s)}{P(T \> s)} =
\frac{S(t)}{S(s)} = \frac{1 - F(t)}{1 - F(s)}.\$\$

The corresponding conditional event probability is therefore

\$\$P(T \le t \mid T \> s) = 1 - \frac{S(t)}{S(s)} = \frac{F(t) -
F(s)}{1 - F(s)}.\$\$

Setting this probability equal to \\U \sim \operatorname{Uniform}(0,
1)\\ gives the inverse-CDF sampling formula

\$\$T = F^{-1}\\F(s) + U\[1 - F(s)\]\\.\$\$

To evaluate the same distribution without subtracting probabilities
close to one, write \\S(t) = \exp\\-H(t)\\\\, where \\H(t)\\ is
cumulative hazard. Then \\S(T)/S(s) = 1 - U\\ is equivalent to

\$\$H(T) - H(s) = \int_s^T \lambda(v)\\dv = -\log(1 - U).\$\$

The right-hand side has an exponential distribution with rate one. The
function calculates it using `-log1p(-U)`, then accumulates hazard only
over the remaining follow-up after \\s\\. Each interval contributes its
hazard rate multiplied by the remaining time in that interval; zero-rate
intervals contribute nothing. The event occurs when the accumulated
hazard reaches the sampled threshold. Accumulating only future exposure
also avoids subtracting two large cumulative hazards. If no event occurs
by `maxtime`, the subject is censored at that time.

When \\s = 0\\, this is an unconditional draw from the
piecewise-exponential distribution. The distribution is continuous at
each cutpoint, so assigning the hazard at that single time does not
affect sampling. When assigning realized event times to analysis
intervals, `goldilocks` uses the survival counting-process convention,
open on the left and closed on the right; an event exactly at a cutpoint
belongs to the interval ending there.

## Examples

``` r
pwe_impute(time = c(3, 4, 5), hazard = c(0.002, 0.01), cutpoints = 12)
#>        time event
#> 1  37.24678     1
#> 2 247.16279     1
#> 3 181.45567     1
pwe_impute(time = c(3, 4, 5), hazard = c(0.002, 0.01), cutpoints = 12,
           maxtime = 36)
#>       time event
#> 1 36.00000     0
#> 2 35.24618     1
#> 3 36.00000     0
pwe_impute(time = 19.621870008, hazard = c(2.585924e-02, 3.685254e-09),
           cutpoints = 12, maxtime = 36)
#>   time event
#> 1   36     0
```
