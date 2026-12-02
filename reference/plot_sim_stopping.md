# Plot stopping outcomes from trial simulations

Draws a stacked bar chart of stopping outcomes by enrolled sample size,
with colours distinguishing immediate success, stopping accrual for
expected success, futility, and maximum-sample-size outcomes. The `type`
argument controls whether the function draws marginal, conditional, or
cumulative bars, or a flowchart through successive interim looks.
Bar-chart subtitles state the denominator used by the selected view. The
input can be the `sims` element returned by
[`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
or the complete
[`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md)
result.

## Usage

``` r
plot_sim_stopping(
  x,
  type = c("marginal", "conditional", "cumulative", "flowchart")
)
```

## Arguments

- x:

  A required simulation-result data frame, or the complete list returned
  by
  [`sim_trials()`](https://graemeleehickey.github.io/goldilocks/reference/sim_trials.md).

- type:

  A single character string specifying the percentages to plot.
  `"marginal"` (the default) shows the percentage of all simulated
  trials ending at each sample size; its bars sum to 100 percent across
  sample sizes. `"conditional"` shows the percentage stopping at each
  look among trials still active at the start of that look.
  `"cumulative"` shows the status of all simulated trials after each
  look; every bar sums to 100 percent and includes trials continuing to
  the next look. `"flowchart"` starts with all simulated trials and
  branches at each look into futility, continued enrollment,
  expected-success, and immediate-success nodes labelled with trial
  counts.

## Value

For bar-chart types, the simulation result data frame, invisibly. For
`type = "flowchart"`, a `DiagrammeR` `grViz` htmlwidget.

## Details

The marginal view uses terminal sample sizes observed in `N_enrolled`.
When the complete result from `sim_trials(return_trace = TRUE)` is
supplied, the conditional, cumulative, and flowchart views also include
sample sizes recorded in `traces`, so reached looks at which no trial
stopped still appear. The flowchart requires the `N_max` column and is
rendered with
[`DiagrammeR::grViz()`](https://rich-iannone.github.io/DiagrammeR/reference/grViz.html).

Immediate-success categories, nodes, and labels are omitted when the
stored design disables that rule at every look. An enabled rule remains
visible even with zero observed stops. Without threshold metadata,
existing immediate-success columns remain visible; observed immediate
successes are never hidden. The input data and denominators are
unchanged.
