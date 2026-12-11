#' @title Create an interim decision trace
#'
#' @description Binds trace rows produced during an adaptive trial and supplies
#'   a stable zero-row data frame when a design has no interim looks.
#'
#' @param rows A list of data frames, with one row for each completed interim
#'   look. `NULL` elements are omitted.
#'
#' @return A data frame with one row per completed interim look.
#'
#' @keywords internal
#' @noRd
new_trial_trace <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) > 0) {
    return(do.call(rbind, rows))
  }

  data.frame(
    look = integer(),
    planned_N = integer(),
    calendar_time = numeric(),
    active_followup = integer(),
    N_enrolled = integer(),
    N_treatment = integer(),
    N_control = integer(),
    events_treatment = integer(),
    events_control = integer(),
    N_pending = integer(),
    N_not_enrolled = integer(),
    ppp_stop_now = numeric(),
    ppp_stop_now_mcse = numeric(),
    ppp_stop_now_lower = numeric(),
    ppp_stop_now_upper = numeric(),
    ppp_stop_now_draws = integer(),
    success_threshold = numeric(),
    immediate_success_threshold = numeric(),
    immediate_success_crossed = logical(),
    expected_success_crossed = logical(),
    ppp_success_at_max = numeric(),
    ppp_success_at_max_mcse = numeric(),
    ppp_success_at_max_lower = numeric(),
    ppp_success_at_max_upper = numeric(),
    ppp_success_at_max_draws = integer(),
    futility_threshold = numeric(),
    futility_crossed = logical(),
    inner_mc_uncertain_stop_now = integer(),
    inner_mc_uncertain_success_at_max = integer(),
    decision = character(),
    decision_reason = character(),
    empty_interval_fallback_count = integer(),
    empty_interval_fallbacks = character(),
    warning_count = integer(),
    warning_messages = character(),
    stringsAsFactors = FALSE
  )
}

#' @title Extract an interim decision trace
#'
#' @description Accepts a `goldilocks_trial` object returned by
#'   [sim_trial()] with `return_trace` enabled, a `goldilocks_interim`
#'   object returned by [evaluate_interim()], or the trace data frame itself.
#'
#' @param x A `goldilocks_trial` result, a `goldilocks_interim` result, or an
#'   interim trace data frame.
#'
#' @return An interim decision trace data frame.
#'
#' @keywords internal
#' @noRd
get_trial_trace <- function(x) {
  if (inherits(x, "goldilocks_trial") || inherits(x, "goldilocks_interim")) {
    return(x$trace)
  }
  if (is.data.frame(x)) {
    return(x)
  }
  stop(
    "'x' must be a goldilocks_trial object, a goldilocks_interim object, ",
    "or an interim trace data frame"
  )
}

#' @title Print a Goldilocks adaptive trial result
#'
#' @description Prints the final trial summary and reports how many interim
#'   looks were completed for a `goldilocks_trial` object returned by
#'   [sim_trial()].
#'   The printed summary omits the immediate-success indicator when that rule is disabled; the returned object retains it.
#'
#' @param x A `goldilocks_trial` result returned by [sim_trial()] when
#'   `return_trace = TRUE`.
#' @param ... Additional arguments passed to [base::print.data.frame()] when
#'   printing the final trial summary.
#'
#' @return The input object, invisibly.
#'
#' @export
print.goldilocks_trial <- function(x, ...) {
  cat("Goldilocks adaptive trial\n")
  summary <- x$summary
  if (!show_immediate_success(x)) summary$stop_immediate_success <- NULL
  print(summary, ...)
  cat("\nInterim looks completed: ", nrow(x$trace), "\n", sep = "")
  invisible(x)
}

#' @title Summarize an interim decision path
#'
#' @description Creates a compact one-row summary of the final interim look and
#'   stopping decision. Pass a `goldilocks_trial` object to include final
#'   analysis information, or pass its `trace` element to summarize the path
#'   only.
#'
#' @param x A required `goldilocks_trial` result from [sim_trial()], a
#'   `goldilocks_interim` result from [evaluate_interim()], or an interim trace
#'   data frame.
#'
#' @return A one-row data frame.
#'
#' @export
summarise_trial_trace <- function(x) {
  trace <- get_trial_trace(x)
  summary <- if (inherits(x, "goldilocks_trial")) x$summary else NULL

  if (nrow(trace) == 0) {
    out <- data.frame(
      interim_looks_completed = 0L,
      last_look = NA_integer_,
      last_decision = "no_interim_looks",
      final_N = if (is.null(summary)) NA_integer_ else summary$N_enrolled,
      final_post_prob_ha = if (is.null(summary)) {
        NA_real_
      } else {
        summary$post_prob_ha
      },
      stringsAsFactors = FALSE
    )
    if (!is.null(summary) && "trial_success" %in% names(summary)) {
      out$trial_success <- summary$trial_success
    }
    return(out)
  }

  last <- trace[nrow(trace), , drop = FALSE]
  out <- data.frame(
    interim_looks_completed = nrow(trace),
    last_look = last$look,
    last_decision = last$decision,
    final_N = if (is.null(summary)) NA_integer_ else summary$N_enrolled,
    final_post_prob_ha = if (is.null(summary)) {
      NA_real_
    } else {
      summary$post_prob_ha
    },
    ppp_stop_now = last$ppp_stop_now,
    ppp_success_at_max = last$ppp_success_at_max,
    warning_count = sum(trace$warning_count),
    stringsAsFactors = FALSE
  )
  if (!is.null(summary) && "trial_success" %in% names(summary)) {
    out$trial_success <- summary$trial_success
  }
  out
}

#' @title Plot predictive probabilities and enrollment at interim looks
#'
#' @description Draws three base-R panels showing the predictive probability of
#'   success if accrual stops now, the predictive probability of success at the
#'   maximum sample size, and enrollment and observed events by treatment arm.
#'   Thresholds and early stopping decisions are marked on the probability
#'   panels.
#'   Immediate-success thresholds and labels are omitted when that rule is disabled throughout the design. An enabled rule remains visible even with zero observed stops. Raw trace fields are unchanged.
#'
#' @param x A required `goldilocks_trial` result from [sim_trial()], a
#'   `goldilocks_interim` result from [evaluate_interim()], or an interim trace
#'   data frame.
#'
#' @return The trace data frame, invisibly.
#'
#' @importFrom graphics plot.new title
#' @export
plot_trial_trace <- function(x) {
  trace <- get_trial_trace(x)
  if (nrow(trace) == 0) {
    plot.new()
    title(main = "No interim looks were planned")
    return(invisible(trace))
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  # Leave room for each panel's x-axis title on compact graphics devices.
  graphics::par(mfrow = c(3, 1), mar = c(5.1, 4, 2.5, 1))

  look <- trace$look
  show_immediate <- show_immediate_success(x)
  immediate_success_threshold <- if (
    "immediate_success_threshold" %in% names(trace)
  ) {
    trace$immediate_success_threshold
  } else {
    rep.int(1, nrow(trace))
  }
  xlim <- if (length(look) == 1) look + c(-0.5, 0.5) else range(look)
  x_ticks <- seq.int(ceiling(xlim[1]), floor(xlim[2]))
  immediate_stop_rows <- trace$decision == "stop_immediate_success"
  expected_stop_rows <- trace$decision == "stop_expected_success"
  other_stop_rows <- trace$decision != "continue" &
    !immediate_stop_rows &
    !expected_stop_rows

  graphics::plot(
    look,
    trace$ppp_stop_now,
    type = "b",
    ylim = c(0, 1),
    xlim = xlim,
    xaxt = "n",
    xlab = "Interim look",
    ylab = "Predictive probability",
    main = "Success if accrual stops now",
    col = "#0072B2",
    pch = 16
  )
  graphics::axis(1, at = x_ticks)
  graphics::lines(
    look,
    trace$success_threshold,
    type = "b",
    col = "#D55E00",
    pch = 1,
    lty = 2
  )
  if (show_immediate) graphics::lines(
    look,
    immediate_success_threshold,
    type = "b",
    col = "#CC79A7",
    pch = 2,
    lty = 3
  )
  graphics::points(
    look[expected_stop_rows],
    trace$ppp_stop_now[expected_stop_rows],
    col = "#009E73",
    pch = 17,
    cex = 1.2
  )
  if (show_immediate) graphics::points(
    look[immediate_stop_rows],
    trace$ppp_stop_now[immediate_stop_rows],
    col = "#CC79A7",
    pch = 8,
    cex = 1.2
  )
  graphics::points(
    look[other_stop_rows],
    trace$ppp_stop_now[other_stop_rows],
    col = "#D55E00",
    pch = 4,
    cex = 1.2
  )
  legend_rows <- c(TRUE, TRUE, show_immediate, TRUE, show_immediate, TRUE)
  graphics::legend(
    "bottomright",
    legend = c(
      "Predictive probability",
      "Expected-success threshold",
      "Immediate-success threshold",
      "Stop accrual for expected success",
      "Declare immediate success",
      "Other stopping look"
    )[legend_rows],
    col = c(
      "#0072B2",
      "#D55E00",
      "#CC79A7",
      "#009E73",
      "#CC79A7",
      "#D55E00"
    )[legend_rows],
    pch = c(16, 1, 2, 17, 8, 4)[legend_rows],
    lty = c(1, 2, 3, NA, NA, NA)[legend_rows],
    bty = "n",
    cex = 0.8
  )

  graphics::plot(
    look,
    trace$ppp_success_at_max,
    type = "n",
    ylim = c(0, 1),
    xlim = xlim,
    xaxt = "n",
    xlab = "Interim look",
    ylab = "Predictive probability",
    main = "Success if accrual continues to maximum sample size"
  )
  graphics::axis(1, at = x_ticks)
  if (any(is.finite(trace$ppp_success_at_max))) {
    graphics::lines(
      look,
      trace$ppp_success_at_max,
      type = "b",
      col = "#0072B2",
      pch = 16
    )
    graphics::lines(
      look,
      trace$futility_threshold,
      type = "b",
      col = "#CC79A7",
      pch = 1,
      lty = 2
    )
    graphics::legend(
      "bottomright",
      legend = c("Predictive probability", "Futility threshold"),
      col = c("#0072B2", "#CC79A7"),
      pch = c(16, 1),
      lty = c(1, 2),
      bty = "n"
    )
  } else {
    graphics::text(
      x = mean(xlim),
      y = 0.5,
      labels = "Futility monitoring disabled"
    )
  }

  y_max <- max(
    trace$N_treatment,
    trace$N_control,
    trace$events_treatment,
    trace$events_control
  )
  graphics::plot(
    look,
    trace$N_treatment,
    type = "b",
    ylim = c(0, y_max),
    xlim = xlim,
    xaxt = "n",
    xlab = "Interim look",
    ylab = "Subjects",
    main = "Enrollment and observed events by arm",
    col = "#0072B2",
    pch = 16
  )
  graphics::axis(1, at = x_ticks)
  graphics::lines(look, trace$N_control, type = "b", col = "#D55E00", pch = 16)
  graphics::lines(
    look,
    trace$events_treatment,
    type = "b",
    col = "#56B4E9",
    pch = 1,
    lty = 2
  )
  graphics::lines(
    look,
    trace$events_control,
    type = "b",
    col = "#E69F00",
    pch = 1,
    lty = 2
  )
  graphics::legend(
    "topleft",
    legend = c(
      "Treatment enrolled",
      "Control enrolled",
      "Treatment events",
      "Control events"
    ),
    col = c("#0072B2", "#D55E00", "#56B4E9", "#E69F00"),
    pch = c(16, 16, 1, 1),
    lty = c(1, 1, 2, 2),
    bty = "n"
  )

  invisible(trace)
}

#' @title Plot stopping outcomes from trial simulations
#'
#' @description Draws a stacked bar chart of stopping outcomes by enrolled
#'   sample size, with colours distinguishing immediate success, stopping
#'   accrual for expected success, futility, and maximum-sample-size outcomes.
#'   The `type` argument controls whether the function draws marginal,
#'   conditional, or cumulative bars, or a flowchart through successive interim
#'   looks. Bar-chart subtitles state the denominator used by the selected view.
#'   The input can be the `sims` element returned by [sim_trials()] or the
#'   complete `sim_trials()` result.
#'
#' @param x A required simulation-result data frame, or the complete list
#'   returned by [sim_trials()].
#' @param type A single character string specifying the percentages to plot.
#'   `"marginal"` (the default) shows the percentage of all simulated trials
#'   ending at each sample size; its bars sum to 100 percent across sample
#'   sizes. `"conditional"` shows the percentage stopping at each look among
#'   trials still active at the start of that look. `"cumulative"` shows the
#'   status of all simulated trials after each look; every bar sums to 100
#'   percent and includes trials continuing to the next look. `"flowchart"`
#'   starts with all simulated trials and branches at each look into futility,
#'   continued enrollment, expected-success, and immediate-success nodes
#'   labelled with trial counts.
#' @param ylim Numeric vector of two increasing, finite y-axis limits. The default is `c(0, 1.08)`. Use `NULL` to fit the tallest bar with 8 percent headroom. Limits and tick positions are on the proportion scale, even when tick labels show percentages.
#' @param ylab Y-axis title. `NULL` retains the title for the selected `type`; use `""` to omit it.
#' @param legend_position Legend location: `"outside"` (the default) reserves space to the right; a position accepted by [graphics::legend()], such as `"topright"` or `"topleft"`, places it inside the plot; `"none"` omits it. A numeric vector `c(x, y)` places the legend at plot coordinates. The x coordinates are bar positions, with centres at `0.7, 1.9, 3.1, ...`, rather than enrolled sample sizes; y coordinates are proportions. Inside or omitted legends do not reserve the large right margin.
#' @param legend_args Named list of arguments overriding [graphics::legend()] defaults, such as `cex`, `inset`, `ncol`, `bty`, and `bg`. Set the position through `legend_position`, rather than `x` or `y` in this list.
#' @param yaxis_args Named list of arguments passed to [graphics::axis()] for the y-axis, such as `at`, `labels`, `las`, and `cex.axis`. The axis remains on side 2. The default retains automatic ticks and labels; `list(labels = FALSE, tick = FALSE)` hides the axis.
#'
#' @details The marginal view uses terminal sample sizes observed in
#'   `N_enrolled`. When the complete result from
#'   `sim_trials(return_trace = TRUE)` is supplied, the conditional, cumulative,
#'   and flowchart views also include sample sizes recorded in `traces`, so
#'   reached looks at which no trial stopped still appear. The flowchart
#'   requires the `N_max` column and is rendered with [DiagrammeR::grViz()].
#'
#'   Immediate-success categories, nodes, and labels are omitted when the stored design disables that rule at every look. An enabled rule remains visible even with zero observed stops. Without threshold metadata, existing immediate-success columns remain visible; observed immediate successes are never hidden. The input data and denominators are unchanged.
#'
#'   Legend and y-axis arguments apply only to the three bar-chart types and are ignored for `type = "flowchart"`. When reducing `ylim`, leave room for bar labels and any inside legend. Changing axis labels to percentages does not change the plotted proportions.
#'
#' @return For bar-chart types, the simulation result data frame, invisibly. For
#'   `type = "flowchart"`, a `DiagrammeR` `grViz` htmlwidget.
#'
#' @examples
#' sims <- data.frame(
#'   N_enrolled = rep(c(100, 150, 200, 250, 300), c(2, 19, 25, 24, 30)),
#'   stop_expected_success = c(rep(FALSE, 2), rep(TRUE, 68), rep(FALSE, 30)),
#'   stop_futility = c(rep(TRUE, 2), rep(FALSE, 98))
#' )
#' plot_sim_stopping(
#'   sims,
#'   legend_position = "topright",
#'   legend_args = list(cex = 0.8, inset = 0.02),
#'   ylim = c(0, 0.5),
#'   ylab = "Percentage of all simulated trials",
#'   yaxis_args = list(at = seq(0, 0.5, 0.1), labels = seq(0, 50, 10), las = 1)
#' )
#'
#' @export
plot_sim_stopping <- function(
  x,
  type = c("marginal", "conditional", "cumulative", "flowchart"),
  ylim = c(0, 1.08),
  ylab = NULL,
  legend_position = "outside",
  legend_args = list(),
  yaxis_args = list()
) {
  type <- match.arg(type)
  sims <- if (is.list(x) && !is.data.frame(x) && "sims" %in% names(x)) {
    x$sims
  } else {
    x
  }
  required <- c("stop_expected_success", "stop_futility", "N_enrolled")
  if (!is.data.frame(sims) || !all(required %in% names(sims))) {
    stop(
      "'x' must be a simulation result with stopping indicators and N_enrolled"
    )
  }
  trace_sizes <- sim_stopping_trace_sizes(x)
  has_immediate_success <- show_immediate_success(x)
  stop_immediate_success <- if (has_immediate_success) {
    !is.na(sims$stop_immediate_success) & sims$stop_immediate_success != 0
  } else {
    rep.int(FALSE, nrow(sims))
  }

  if (type == "flowchart") {
    return(plot_sim_stopping_flowchart(
      sims,
      trace_sizes = trace_sizes,
      include_immediate_success = has_immediate_success
    ))
  }

  if (!is.null(ylim) && (
    !is.numeric(ylim) || length(ylim) != 2L ||
      any(!is.finite(ylim)) || ylim[1] >= ylim[2]
  )) {
    stop("'ylim' must be NULL or two increasing, finite numeric limits")
  }
  if (!is.null(ylab) && (
    !is.character(ylab) || length(ylab) != 1L || is.na(ylab)
  )) {
    stop("'ylab' must be NULL or a single character value")
  }
  legend_positions <- c(
    "outside", "none", "bottomright", "bottom", "bottomleft", "left",
    "topleft", "top", "topright", "right", "center"
  )
  named_position <- is.character(legend_position) &&
    length(legend_position) == 1L && legend_position %in% legend_positions
  coordinate_position <- is.numeric(legend_position) &&
    length(legend_position) == 2L && all(is.finite(legend_position))
  if (!named_position && !coordinate_position) {
    stop("'legend_position' must be 'outside', 'none', a legend position name, or two finite numeric coordinates")
  }
  plot_options <- list(legend_args = legend_args, yaxis_args = yaxis_args)
  for (argument in names(plot_options)) {
    options <- plot_options[[argument]]
    if (!is.list(options) || (length(options) && (
      is.null(names(options)) || anyNA(names(options)) ||
        any(names(options) == "") || anyDuplicated(names(options))
    ))) {
      stop("'", argument, "' must be a list with unique, non-empty names")
    }
  }
  if (any(c("x", "y") %in% names(legend_args))) {
    stop("set legend coordinates with 'legend_position', not 'legend_args'")
  }
  if ("side" %in% names(yaxis_args)) {
    stop("'yaxis_args' must not include 'side'; the y-axis is on side 2")
  }

  outcome <- ifelse(
    stop_immediate_success,
    "Immediate success",
    ifelse(
      sims$stop_expected_success,
      "Stop accrual for expected success",
      ifelse(sims$stop_futility, "Futility", "Maximum sample size")
    )
  )
  outcome_levels <- c(
    if (has_immediate_success) "Immediate success" else character(),
    "Stop accrual for expected success",
    "Futility",
    "Maximum sample size"
  )
  outcome <- factor(
    outcome,
    levels = outcome_levels
  )
  sample_sizes <- if (type == "marginal") {
    sort(unique(sims$N_enrolled))
  } else {
    sort(unique(c(sims$N_enrolled, trace_sizes)))
  }
  sample_size <- factor(sims$N_enrolled, levels = sample_sizes)
  counts <- unclass(table(outcome, sample_size))

  if (type == "marginal") {
    probabilities <- counts / nrow(sims)
    bar_percentages <- colSums(probabilities)
    subtitle <- paste(
      "Marginal percentage of all simulated trials;",
      "bars sum to 100% across sample sizes"
    )
    default_ylab <- "Proportion of all simulated trials"
    xlab <- "Final enrolled sample size"
    main <- "Stopping outcomes by sample size"
  } else if (type == "conditional") {
    risk_set <- vapply(
      sample_sizes,
      function(size) sum(sims$N_enrolled >= size),
      numeric(1)
    )
    probabilities <- sweep(counts, 2, risk_set, "/")
    bar_percentages <- colSums(probabilities)
    subtitle <- paste(
      "Conditional percentage among trials still active",
      "at the start of each look"
    )
    default_ylab <- "Proportion of trials entering the look"
    xlab <- "Enrolled sample size at look"
    main <- "Stopping outcomes by sample size"
  } else {
    cumulative_outcomes <- counts
    for (outcome_row in seq_len(nrow(cumulative_outcomes))) {
      cumulative_outcomes[outcome_row, ] <- cumsum(counts[outcome_row, ])
    }
    cumulative_outcomes <- cumulative_outcomes / nrow(sims)
    continue <- pmax(0, 1 - colSums(cumulative_outcomes))
    probabilities <- rbind(
      cumulative_outcomes,
      "Continue to next look" = continue
    )
    subtitle <- paste(
      "Cumulative status after each look;",
      "every bar sums to 100% of simulated trials"
    )
    default_ylab <- "Cumulative proportion of trials"
    xlab <- "Enrolled sample size at look"
    main <- "Cumulative stopping outcomes by sample size"
  }

  stopping_colours <- c(
    "Immediate success" = "#CC79A7",
    "Stop accrual for expected success" = "#009E73",
    "Futility" = "#D55E00",
    "Maximum sample size" = "#999999",
    "Continue to next look" = "#56B4E9"
  )
  bar_colours <- unname(stopping_colours[rownames(probabilities)])
  if (is.null(ylim)) ylim <- c(0, 1.08 * max(colSums(probabilities)))
  if (is.null(ylab)) ylab <- default_ylab
  percentage_cex <- 0.75
  legend_order <- rev(seq_len(nrow(probabilities)))
  legend_options <- list(
    legend = rownames(probabilities)[legend_order],
    fill = bar_colours[legend_order],
    border = NA,
    bty = "n",
    xjust = 0,
    yjust = 1,
    xpd = if (identical(legend_position, "outside")) NA else FALSE,
    cex = 0.9
  )
  legend_options[names(legend_args)] <- legend_args
  right_margin <- 2
  if (identical(legend_position, "outside")) {
    legend_width <- max(graphics::strwidth(
      legend_options$legend,
      units = "inches",
      cex = legend_options$cex
    ))
    right_margin <- max(6, ceiling(
      (legend_width + 0.5) / graphics::par("csi")
    ))
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(
    mfrow = c(1, 1),
    mar = c(5, 4, 4, right_margin)
  )
  bar_midpoints <- graphics::barplot(
    probabilities,
    ylim = ylim,
    xlab = xlab,
    ylab = ylab,
    main = main,
    col = bar_colours,
    border = NA,
    axes = !length(yaxis_args)
  )
  if (length(yaxis_args)) {
    do.call(graphics::axis, c(list(side = 2), yaxis_args))
  }
  graphics::mtext(
    subtitle,
    side = 3,
    line = 0.2,
    adj = 0,
    cex = 0.85
  )
  if (!identical(legend_position, "none")) {
    if (identical(legend_position, "outside")) {
      plot_region <- graphics::par("usr")
      legend_options$x <- plot_region[2] + 0.04 * diff(plot_region[1:2])
      legend_options$y <- plot_region[4]
    } else if (coordinate_position) {
      legend_options$x <- legend_position[1]
      legend_options$y <- legend_position[2]
    } else {
      legend_options$x <- legend_position
    }
    do.call(graphics::legend, legend_options)
  }
  if (type == "cumulative") {
    segment_midpoints <- apply(probabilities, 2, cumsum) - probabilities / 2
    segment_labels <- ifelse(
      probabilities > 0,
      sprintf("%.1f%%", 100 * probabilities),
      ""
    )
    graphics::text(
      rep(bar_midpoints, each = nrow(probabilities)),
      as.vector(segment_midpoints),
      labels = as.vector(segment_labels),
      cex = percentage_cex
    )
  } else {
    graphics::text(
      bar_midpoints,
      bar_percentages,
      labels = sprintf("%.1f%%", 100 * bar_percentages),
      pos = 3,
      offset = 0.25,
      cex = percentage_cex
    )
  }

  invisible(sims)
}

#' Extract sample sizes from retained simulation traces
#'
#' @param simulation_result A simulation-result data frame or complete
#'   [sim_trials()] result supplied to `plot_sim_stopping()`.
#'
#' @return A numeric vector of trace-recorded enrolled sample sizes.
#'
#' @noRd
sim_stopping_trace_sizes <- function(simulation_result) {
  if (
    is.list(simulation_result) &&
      !is.data.frame(simulation_result) &&
      "traces" %in% names(simulation_result) &&
      is.data.frame(simulation_result$traces) &&
      "N_enrolled" %in% names(simulation_result$traces)
  ) {
    sizes <- simulation_result$traces$N_enrolled
    return(sizes[is.finite(sizes)])
  }

  numeric()
}

#' Draw a stopping flowchart for simulated trials
#'
#' @param sims A simulation-result data frame containing terminal stopping
#'   outcomes.
#' @param trace_sizes A numeric vector of sample sizes observed in retained
#'   interim traces.
#' @param include_immediate_success Whether to include the immediate-success
#'   branch, as determined by the design or available legacy fields.
#'
#' @return A `DiagrammeR` `grViz` htmlwidget.
#'
#' @noRd
plot_sim_stopping_flowchart <- function(
  sims,
  trace_sizes,
  include_immediate_success = show_immediate_success(sims)
) {
  if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
    stop(
      "Package 'DiagrammeR' is required for type = 'flowchart'. ",
      "Install it with install.packages('DiagrammeR')."
    )
  }

  if (!"N_max" %in% names(sims)) {
    stop("type = 'flowchart' requires the N_max simulation column")
  }
  planned_max <- unique(sims$N_max)
  if (length(planned_max) != 1L || !is.finite(planned_max)) {
    stop("flowcharts require simulations from a single maximum sample size")
  }

  sample_sizes <- sort(unique(c(
    sims$N_enrolled,
    trace_sizes,
    planned_max
  )))
  sample_sizes <- sample_sizes[is.finite(sample_sizes)]
  if (length(sample_sizes) == 0L) {
    stop("flowcharts require at least one observed sample size")
  }
  if (any(sample_sizes > planned_max)) {
    stop("interim sample sizes cannot exceed N_max")
  }

  stop_immediate_success <- if (include_immediate_success) {
    !is.na(sims$stop_immediate_success) & sims$stop_immediate_success != 0
  } else {
    rep.int(FALSE, nrow(sims))
  }
  reached_max <- !stop_immediate_success &
    !sims$stop_expected_success &
    !sims$stop_futility
  if (any(sims$N_enrolled[reached_max] != planned_max)) {
    stop("maximum-sample-size outcomes must share the same N_max")
  }
  stopped_early <- stop_immediate_success |
    sims$stop_expected_success |
    sims$stop_futility
  if (any(sims$N_enrolled[stopped_early] >= planned_max)) {
    stop("early-stopping outcomes must occur before N_max")
  }
  interim_sizes <- sample_sizes[sample_sizes < planned_max]

  node_statements <- sprintf(
    paste0(
      "total [label=\"All simulated trials\\nn = %d\", ",
      "fillcolor=\"#F2F2F2\", color=\"#666666\", penwidth=1.4]"
    ),
    nrow(sims)
  )
  edge_statements <- character()
  rank_statements <- character()
  previous_continue <- "total"

  for (look_index in seq_along(interim_sizes)) {
    sample_size <- interim_sizes[look_index]
    size_label <- format(sample_size, trim = TRUE, scientific = FALSE)
    look_label <- paste("Look", look_index)
    stopped_futility <- sum(
      sims$N_enrolled == sample_size & sims$stop_futility
    )
    stopped_success <- sum(
      sims$N_enrolled == sample_size & sims$stop_expected_success
    )
    stopped_immediate_success <- sum(
      sims$N_enrolled == sample_size & stop_immediate_success
    )
    center_count <- sum(sims$N_enrolled > sample_size)

    futility_id <- paste0("futility_", look_index)
    continue_id <- paste0("continue_", look_index)
    success_id <- paste0("success_", look_index)
    immediate_success_id <- paste0("immediate_success_", look_index)
    look_nodes <- c(futility_id, continue_id, success_id)
    node_statements <- c(
      node_statements,
      sprintf(
        paste0(
          "%s [label=\"%s (N = %s)\\nStop for futility\\nn = %d\", ",
          "fillcolor=\"#F6DED4\", color=\"#D55E00\"]"
        ),
        futility_id,
        look_label,
        size_label,
        stopped_futility
      ),
      sprintf(
        paste0(
          "%s [label=\"%s (N = %s)\\n%s\\nn = %d\", ",
          "fillcolor=\"%s\", color=\"%s\"]"
        ),
        continue_id,
        look_label,
        size_label,
        "Continue enrolling",
        center_count,
        "#D8EEF8",
        "#56B4E9"
      ),
      sprintf(
        paste0(
          "%s [label=\"%s (N = %s)\\n",
          "Stop accrual for expected success\\nn = %d\", ",
          "fillcolor=\"#D5F1E7\", color=\"#009E73\"]"
        ),
        success_id,
        look_label,
        size_label,
        stopped_success
      )
    )
    if (include_immediate_success) {
      node_statements <- c(
        node_statements,
        sprintf(
          paste0(
            "%s [label=\"%s (N = %s)\\nDeclare immediate success",
            "\\nn = %d\", fillcolor=\"#EFDEF0\", color=\"#CC79A7\"]"
          ),
          immediate_success_id,
          look_label,
          size_label,
          stopped_immediate_success
        )
      )
      look_nodes <- c(look_nodes, immediate_success_id)
    }
    edge_statements <- c(
      edge_statements,
      sprintf(
        "%s -> {%s}",
        previous_continue,
        paste(look_nodes, collapse = " ")
      ),
      sprintf(
        "%s -> %s [style=invis]",
        look_nodes[-length(look_nodes)],
        look_nodes[-1L]
      )
    )
    rank_statements <- c(
      rank_statements,
      sprintf(
        "{rank=same; %s}",
        paste(look_nodes, collapse = "; ")
      )
    )
    previous_continue <- continue_id
  }

  max_label <- format(planned_max, trim = TRUE, scientific = FALSE)
  node_statements <- c(
    node_statements,
    sprintf(
      paste0(
        "maximum [label=\"Maximum sample size (N = %s)\\n",
        "Reach maximum sample size\\nn = %d\", ",
        "fillcolor=\"#E6E6E6\", color=\"#777777\", penwidth=1.4]"
      ),
      max_label,
      sum(reached_max)
    )
  )
  edge_statements <- c(
    edge_statements,
    sprintf("%s -> maximum", previous_continue)
  )

  dot <- paste(
    "digraph stopping_flow {",
    paste0(
      "graph [rankdir=TB, bgcolor=\"transparent\", ranksep=0.65, ",
      "nodesep=0.35, pad=0.2]"
    ),
    paste0(
      "node [shape=box, style=\"rounded,filled\", fontname=\"Helvetica\", ",
      "fontsize=11, fontcolor=\"#222222\", margin=\"0.15,0.10\"]"
    ),
    paste0(
      "edge [color=\"#777777\", penwidth=1.2, arrowsize=0.7, ",
      "fontname=\"Helvetica\"]"
    ),
    paste(node_statements, collapse = "\n"),
    paste(edge_statements, collapse = "\n"),
    paste(rank_statements, collapse = "\n"),
    "}",
    sep = "\n"
  )

  DiagrammeR::grViz(dot)
}
