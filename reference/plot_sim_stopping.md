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
  type = c("marginal", "conditional", "cumulative", "flowchart"),
  ylim = c(0, 1.08),
  ylab = NULL,
  legend_position = "outside",
  legend_args = list(),
  yaxis_args = list()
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

- ylim:

  Numeric vector of two increasing, finite y-axis limits. The default is
  `c(0, 1.08)`. Use `NULL` to fit the tallest bar with 8 percent
  headroom. Limits and tick positions are on the proportion scale, even
  when tick labels show percentages.

- ylab:

  Y-axis title. `NULL` retains the title for the selected `type`; use
  `""` to omit it.

- legend_position:

  Legend location: `"outside"` (the default) reserves space to the
  right; a position accepted by
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html), such
  as `"topright"` or `"topleft"`, places it inside the plot; `"none"`
  omits it. A numeric vector `c(x, y)` places the legend at plot
  coordinates. The x coordinates are bar positions, with centres at
  `0.7, 1.9, 3.1, ...`, rather than enrolled sample sizes; y coordinates
  are proportions. Inside or omitted legends do not reserve the large
  right margin.

- legend_args:

  Named list of arguments overriding
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html)
  defaults, such as `cex`, `inset`, `ncol`, `bty`, and `bg`. Set the
  position through `legend_position`, rather than `x` or `y` in this
  list.

- yaxis_args:

  Named list of arguments passed to
  [`graphics::axis()`](https://rdrr.io/r/graphics/axis.html) for the
  y-axis, such as `at`, `labels`, `las`, and `cex.axis`. The axis
  remains on side 2. The default retains automatic ticks and labels;
  `list(labels = FALSE, tick = FALSE)` hides the axis.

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

Legend and y-axis arguments apply only to the three bar-chart types and
are ignored for `type = "flowchart"`. When reducing `ylim`, leave room
for bar labels and any inside legend. Changing axis labels to
percentages does not change the plotted proportions.

## Examples

``` r
sims <- data.frame(
  N_enrolled = rep(c(100, 150, 200, 250, 300), c(2, 19, 25, 24, 30)),
  stop_expected_success = c(rep(FALSE, 2), rep(TRUE, 68), rep(FALSE, 30)),
  stop_futility = c(rep(TRUE, 2), rep(FALSE, 98))
)
plot_sim_stopping(
  sims,
  legend_position = "topright",
  legend_args = list(cex = 0.8, inset = 0.02),
  ylim = c(0, 0.5),
  ylab = "Percentage of all simulated trials",
  yaxis_args = list(at = seq(0, 0.5, 0.1), labels = seq(0, 50, 10), las = 1)
)

```
