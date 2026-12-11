trace_args <- function() {
  list(
    hazard_treatment = -log(0.85) / 24,
    hazard_control = -log(0.7) / 24,
    cutpoints = NULL,
    N_total = 80,
    lambda = 8,
    lambda_time = NULL,
    interim_look = c(40, 60),
    end_of_study = 24,
    prior_surv = c(0.1, 0.1),
    block = 2,
    rand_ratio = c(1, 1),
    prop_loss = 0.05,
    alternative = "less",
    h0 = 0,
    Fn = c(0.05, 0.05),
    Sn = c(0.95, 0.90),
    prob_ha = 0.95,
    N_impute = 2,
    N_mcmc = 2,
    method = "bayes-surv"
  )
}

run_traced_trial <- function(...) {
  set.seed(5701)
  args <- trace_args()
  overrides <- list(...)
  for (name in names(overrides)) {
    args[[name]] <- overrides[[name]]
  }
  args$return_trace <- TRUE
  do.call(sim_trial, args)
}

test_that("sim_trial keeps its default data-frame return value", {
  set.seed(5701)
  out <- do.call(sim_trial, trace_args())

  expect_s3_class(out, "data.frame")
  expect_false(inherits(out, "goldilocks_trial"))
})

test_that("sim_trial retains complete evaluated arguments", {
  supplied <- trace_args()

  set.seed(5701)
  compact <- do.call(sim_trial, supplied)
  compact_arguments <- attr(compact, "arguments", exact = TRUE)

  expect_named(compact_arguments, names(formals(sim_trial)))
  expect_identical(
    compact_arguments$hazard_treatment,
    supplied$hazard_treatment
  )
  expect_identical(compact_arguments$empty_interval, "prior")
  expect_identical(compact_arguments$binary_imputation, "event-time")
  expect_identical(compact_arguments$return_trace, FALSE)
  expect_identical(compact_arguments$generation_cutpoints, supplied$cutpoints)
  expect_identical(
    compact_arguments$rand_ratio,
    c(control = 1, treatment = 1)
  )
  expect_identical(
    compact_arguments$prop_loss,
    c(control = 0.05, treatment = 0.05)
  )
  expect_identical(
    unserialize(serialize(compact_arguments, NULL)),
    compact_arguments
  )

  set.seed(5701)
  replayed <- do.call(sim_trial, compact_arguments)
  expect_identical(replayed, compact)

  traced <- run_traced_trial()
  traced_arguments <- attr(traced, "arguments", exact = TRUE)
  expect_named(traced_arguments, names(formals(sim_trial)))
  expect_identical(traced_arguments$return_trace, TRUE)
})

test_that("sim_trial returns an auditable interim trace on request", {
  out <- run_traced_trial()
  expected_columns <- c(
    "look",
    "planned_N",
    "calendar_time",
    "active_followup",
    "N_enrolled",
    "N_treatment",
    "N_control",
    "events_treatment",
    "events_control",
    "N_pending",
    "N_not_enrolled",
    "ppp_stop_now",
    "ppp_stop_now_mcse",
    "ppp_stop_now_lower",
    "ppp_stop_now_upper",
    "ppp_stop_now_draws",
    "success_threshold",
    "immediate_success_threshold",
    "immediate_success_crossed",
    "expected_success_crossed",
    "ppp_success_at_max",
    "ppp_success_at_max_mcse",
    "ppp_success_at_max_lower",
    "ppp_success_at_max_upper",
    "ppp_success_at_max_draws",
    "futility_threshold",
    "futility_crossed",
    "inner_mc_uncertain_stop_now",
    "inner_mc_uncertain_success_at_max",
    "decision",
    "decision_reason",
    "empty_interval_fallback_count",
    "empty_interval_fallbacks",
    "warning_count",
    "warning_messages"
  )

  expect_s3_class(out, "goldilocks_trial")
  expect_s3_class(out$summary, "data.frame")
  expect_s3_class(out$trace, "data.frame")
  expect_identical(names(out$trace), expected_columns)
  expect_gte(nrow(out$trace), 1)
  expect_lte(nrow(out$trace), 2)
  expect_true(all(
    out$trace$decision %in%
      c(
        "continue",
        "stop_immediate_success",
        "stop_expected_success",
        "stop_futility"
      )
  ))
  expect_equal(
    out$trace$N_treatment + out$trace$N_control,
    out$trace$N_enrolled
  )
  expect_true(all(out$trace$active_followup >= 0))
  expect_true(all(out$trace$active_followup <= out$trace$N_enrolled))
  expect_named(
    out$summary,
    c(
      "prob_threshold",
      "margin",
      "alternative",
      "N_treatment",
      "N_control",
      "N_enrolled",
      "N_max",
      "post_prob_ha",
      "est_final",
      "ppp_success",
      "stop_futility",
      "stop_immediate_success",
      "stop_expected_success",
      "trial_success",
      "stopping_reason",
      "decision_time",
      "accrual_stop_time",
      "analysis_ready_time",
      "planned_completion_time",
      "followup_person_time",
      "peak_active_followup"
    )
  )
  expect_gte(out$summary$analysis_ready_time, out$summary$accrual_stop_time)
  expect_lte(
    out$summary$analysis_ready_time,
    out$summary$planned_completion_time
  )
  expect_lte(out$summary$peak_active_followup, out$summary$N_enrolled)
  expect_equal(
    out$trace$ppp_stop_now_draws,
    rep(trace_args()$N_impute, nrow(out$trace))
  )
  expect_true(all(out$trace$ppp_stop_now_mcse >= 0))
  expect_true(all(
    out$trace$ppp_stop_now_lower <= out$trace$ppp_stop_now &
      out$trace$ppp_stop_now <= out$trace$ppp_stop_now_upper
  ))
  expect_true(all(nzchar(out$trace$decision_reason)))
  immediate_rows <- out$trace$decision == "stop_immediate_success"
  if (any(immediate_rows)) {
    expect_true(all(
      out$trace$ppp_stop_now[immediate_rows] >
        out$trace$immediate_success_threshold[immediate_rows]
    ))
    expect_true(all(
      out$trace$decision_reason[immediate_rows] ==
        "immediate_success_estimate_above_threshold"
    ))
  }
  success_rows <- out$trace$decision == "stop_expected_success"
  if (any(success_rows)) {
    expect_true(all(
      out$trace$ppp_stop_now[success_rows] >
        out$trace$success_threshold[success_rows]
    ))
    expect_true(all(
      out$trace$decision_reason[success_rows] ==
        "expected_success_estimate_above_threshold"
    ))
  }
  futility_rows <- out$trace$decision == "stop_futility"
  if (any(futility_rows)) {
    expect_true(all(
      out$trace$ppp_success_at_max[futility_rows] <
        out$trace$futility_threshold[futility_rows]
    ))
    expect_true(all(
      out$trace$decision_reason[futility_rows] ==
        "futility_estimate_below_threshold"
    ))
  }

  last_decision <- out$trace$decision[nrow(out$trace)]
  if (out$summary$stop_immediate_success == 1) {
    expect_identical(last_decision, "stop_immediate_success")
  } else if (out$summary$stop_expected_success == 1) {
    expect_identical(last_decision, "stop_expected_success")
  } else if (out$summary$stop_futility == 1) {
    expect_identical(last_decision, "stop_futility")
  }
})

test_that("decision metadata contains normalized thresholds", {
  out <- run_traced_trial(Sn = 0.9, Fn = 0.05)
  design <- attr(out, "decision_design", exact = TRUE)

  expect_equal(design$interim_look, c(40, 60))
  expect_equal(design$Sn, c(0.9, 0.9))
  expect_equal(design$Qn, c(1, 1))
  expect_equal(design$Fn, c(0.05, 0.05))
  expect_equal(design$N_impute, trace_args()$N_impute)
  expect_equal(design$N_mcmc, trace_args()$N_mcmc)
  expect_equal(design$mc_conf_level, 0.95)
})

test_that("traced trials are reproducible with a fixed seed", {
  expect_identical(run_traced_trial(), run_traced_trial())
})

test_that("trace marks disabled futility monitoring as unavailable", {
  out <- run_traced_trial(Fn = 0)

  expect_true(all(is.na(out$trace$ppp_success_at_max)))
  expect_true(all(is.na(out$trace$futility_threshold)))
})

test_that("trace captures warnings emitted during interim analysis", {
  args <- trace_args()
  args$cutpoints <- 12
  args$hazard_treatment <- c(-log(0.85) / 12, -log(0.85) / 12)
  args$hazard_control <- c(-log(0.7) / 12, -log(0.7) / 12)
  args$N_impute <- 1
  args$N_mcmc <- 1
  args$empty_interval <- "propagate"

  set.seed(5701)
  out <- suppressWarnings(
    do.call(sim_trial, c(args, list(return_trace = TRUE)))
  )

  expect_true(any(out$trace$warning_count > 0))
  expect_match(
    paste(out$trace$warning_messages, collapse = " "),
    "zero subjects"
  )
  expect_true(any(out$trace$empty_interval_fallback_count > 0))
  expect_match(
    paste(out$trace$empty_interval_fallbacks, collapse = " "),
    "propagate: treatment="
  )
})

test_that("trace records prior-only empty-interval handling without warnings", {
  args <- trace_args()
  args$cutpoints <- 12
  args$hazard_treatment <- c(-log(0.85) / 12, -log(0.85) / 12)
  args$hazard_control <- c(-log(0.7) / 12, -log(0.7) / 12)
  args$N_impute <- 1
  args$N_mcmc <- 1

  set.seed(5701)
  expect_no_warning(
    out <- do.call(sim_trial, c(args, list(return_trace = TRUE)))
  )
  expect_true(any(out$trace$empty_interval_fallback_count > 0))
  expect_match(
    paste(out$trace$empty_interval_fallbacks, collapse = " "),
    "prior: treatment="
  )
})

test_that("traces support no-interim designs", {
  out <- run_traced_trial(interim_look = NULL)
  summary <- summarise_trial_trace(out)

  expect_equal(nrow(out$trace), 0)
  expect_equal(summary$interim_looks_completed, 0)
  expect_identical(summary$last_decision, "no_interim_looks")
  expect_identical(summary$trial_success, out$summary$trial_success)
})

test_that("trace summaries and plots accept trial outputs", {
  out <- run_traced_trial()
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE),
    N_enrolled = c(40, 40, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_s3_class(summarise_trial_trace(out), "data.frame")
  expect_identical(
    summarise_trial_trace(out)$trial_success,
    out$summary$trial_success
  )
  expect_silent(plot_trial_trace(out))
  expect_silent(plot_sim_stopping(sim_data))
})

test_that("legacy trace summaries do not gain an unavailable success field", {
  out <- run_traced_trial()
  out$summary$trial_success <- NULL

  summary <- summarise_trial_trace(out)

  expect_false("trial_success" %in% names(summary))
})

test_that("simulation stopping plot stacks outcomes by sample size", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    N_enrolled = c(40, 40, 80, 80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$height <- height
      seq_len(ncol(height))
    },
    text = function(x, y, labels, ...) {
      captured$text_x <- x
      captured$text_y <- y
      captured$labels <- labels
      captured$text_args <- list(...)
    },
    mtext = function(text, ...) {
      captured$subtitle <- text
      captured$subtitle_args <- list(...)
    },
    legend = function(...) NULL,
    .package = "graphics"
  )

  expect_silent(plot_sim_stopping(sim_data))
  expect_equal(
    unname(captured$height),
    matrix(c(0.2, 0.2, 0, 0.2, 0.2, 0.2), nrow = 3)
  )
  expect_equal(unname(captured$text_y), c(0.4, 0.6))
  expect_identical(captured$labels, c("40.0%", "60.0%"))
  expect_identical(captured$text_args$cex, 0.75)
  expect_match(captured$subtitle, "^Marginal percentage")
  expect_identical(captured$subtitle_args$adj, 0)
})

test_that("simulation stopping plot distinguishes both success outcomes", {
  sim_data <- data.frame(
    stop_immediate_success = c(TRUE, FALSE, FALSE, FALSE),
    stop_expected_success = c(FALSE, TRUE, FALSE, FALSE),
    stop_futility = c(FALSE, FALSE, TRUE, FALSE),
    N_enrolled = c(40, 40, 40, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$height <- height
      seq_len(ncol(height))
    },
    text = function(...) NULL,
    mtext = function(...) NULL,
    legend = function(...) NULL,
    .package = "graphics"
  )

  expect_silent(plot_sim_stopping(sim_data))
  expect_identical(
    rownames(captured$height),
    c(
      "Immediate success",
      "Stop accrual for expected success",
      "Futility",
      "Maximum sample size"
    )
  )
  expect_equal(
    unname(captured$height),
    matrix(c(0.25, 0.25, 0.25, 0, 0, 0, 0, 0.25), nrow = 4)
  )
})

test_that("simulation stopping plot supports conditional percentages", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    N_enrolled = c(40, 40, 80, 80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$height <- height
      captured$args <- list(...)
      seq_len(ncol(height))
    },
    text = function(x, y, labels, ...) {
      captured$text_y <- y
      captured$labels <- labels
    },
    mtext = function(text, ...) {
      captured$subtitle <- text
    },
    legend = function(...) NULL,
    .package = "graphics"
  )

  expect_silent(plot_sim_stopping(sim_data, type = "conditional"))
  expect_equal(
    unname(captured$height),
    matrix(c(0.2, 0.2, 0, 1 / 3, 1 / 3, 1 / 3), nrow = 3)
  )
  expect_equal(unname(captured$text_y), c(0.4, 1))
  expect_identical(captured$labels, c("40.0%", "100.0%"))
  expect_match(captured$subtitle, "still active")
})

test_that("simulation stopping plot supports cumulative percentages", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    N_enrolled = c(40, 40, 80, 80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$height <- height
      captured$args <- list(...)
      seq_len(ncol(height))
    },
    text = function(x, y, labels, ...) {
      captured$labels <- labels
      captured$text_args <- list(...)
    },
    mtext = function(text, ...) {
      captured$subtitle <- text
    },
    legend = function(...) NULL,
    .package = "graphics"
  )

  expect_silent(plot_sim_stopping(sim_data, type = "cumulative"))
  expect_equal(
    unname(captured$height),
    matrix(c(0.2, 0.2, 0, 0.6, 0.4, 0.4, 0.2, 0), nrow = 4)
  )
  expect_identical(
    rownames(captured$height),
    c(
      "Stop accrual for expected success",
      "Futility",
      "Maximum sample size",
      "Continue to next look"
    )
  )
  expect_equal(unname(colSums(captured$height)), c(1, 1))
  expect_true(all(apply(captured$height[1:3, , drop = FALSE], 1, function(x) {
    all(diff(x) >= 0)
  })))
  expect_match(captured$subtitle, "every bar sums to 100%")
  expect_identical(captured$args$ylab, "Cumulative proportion of trials")
  expect_identical(captured$text_args$cex, 0.75)
  expect_true(all(c("20.0%", "40.0%", "60.0%") %in% captured$labels))
})

test_that("simulation stopping plot validates its type", {
  sim_data <- data.frame(
    stop_expected_success = FALSE,
    stop_futility = FALSE,
    N_enrolled = 80
  )

  expect_error(plot_sim_stopping(sim_data, type = "unknown"), "arg")
})

test_that("simulation stopping legend starts beyond the plotting region", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    N_enrolled = c(40, 40, 80, 80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    legend = function(x, ...) {
      captured$x <- x
      captured$plot_right <- graphics::par("usr")[2]
    },
    .package = "graphics"
  )

  expect_silent(plot_sim_stopping(sim_data, type = "cumulative"))
  expect_gt(captured$x, captured$plot_right)
})

test_that("stopping plot legend controls reclaim space and preserve graphics settings", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE),
    N_enrolled = c(40, 60, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file, width = 8, height = 5)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  old_par <- graphics::par(no.readonly = TRUE)
  draw_legend <- graphics::legend
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    legend = function(...) {
      captured$args <- list(...)
      captured$margin <- graphics::par("mar")[4]
      captured$region <- graphics::par("usr")
      captured$legend <- draw_legend(...)
      invisible(captured$legend)
    },
    .package = "graphics"
  )

  expect_identical(plot_sim_stopping(sim_data), sim_data)
  outside_margin <- captured$margin
  expect_gt(captured$legend$rect$left, captured$region[2])
  for (position in c("topright", "topleft")) {
    expect_identical(plot_sim_stopping(
      sim_data,
      legend_position = position,
      legend_args = list(cex = 0.7, inset = 0.02, bty = "o", bg = "white")
    ), sim_data)
    expect_lt(captured$margin, outside_margin)
    expect_gte(captured$legend$rect$left, captured$region[1])
    expect_lte(
      captured$legend$rect$left + captured$legend$rect$w,
      captured$region[2]
    )
    expect_equal(captured$args$cex, 0.7)
    expect_identical(captured$args$bty, "o")
    expect_identical(captured$args$bg, "white")
    expect_identical(graphics::par(no.readonly = TRUE), old_par)
  }

  expect_silent(plot_sim_stopping(sim_data, legend_position = c(0.5, 0.9)))
  expect_equal(captured$legend$rect$left, 0.5)
  expect_equal(captured$legend$rect$top, 0.9)
  captured$args <- NULL
  expect_silent(plot_sim_stopping(sim_data, legend_position = "none"))
  expect_null(captured$args)
  expect_identical(graphics::par(no.readonly = TRUE), old_par)
})

test_that("stopping plot y-axis controls preserve all three sets of proportions", {
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    N_enrolled = c(40, 40, 80, 80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  draw_barplot <- graphics::barplot
  draw_axis <- graphics::axis
  captured <- new.env(parent = emptyenv())
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$height <- height
      captured$args <- list(...)
      draw_barplot(height, ...)
    },
    axis = function(side, ...) {
      if (side == 2) captured$axis <- list(...)
      draw_axis(side, ...)
    },
    .package = "graphics"
  )

  for (type in c("marginal", "conditional", "cumulative")) {
    plot_sim_stopping(sim_data, type)
    default_height <- captured$height
    expect_equal(captured$args$ylim, c(0, 1.08))
    limits <- if (type == "marginal") c(0, 0.8) else c(0, 1.2)
    ticks <- seq(0, limits[2], by = 0.2)
    labels <- paste0(round(100 * ticks), "%")
    returned <- withVisible(plot_sim_stopping(
      sim_data, type,
      ylim = limits,
      ylab = "Percentage of trials",
      legend_position = "none",
      yaxis_args = list(at = ticks, labels = labels, las = 1)
    ))
    expect_false(returned$visible)
    expect_identical(returned$value, sim_data)
    expect_identical(captured$height, default_height)
    expect_equal(captured$args$ylim, limits)
    expect_identical(captured$args$ylab, "Percentage of trials")
    expect_equal(captured$axis$at, ticks)
    expect_identical(captured$axis$labels, labels)
    expect_equal(captured$axis$las, 1)

    expect_silent(plot_sim_stopping(sim_data, type, ylim = NULL))
    expect_equal(captured$args$ylim, c(0, 1.08 * max(colSums(default_height))))
  }
})

test_that("stopping plot rejects ambiguous legend and y-axis arguments", {
  sim_data <- data.frame(
    stop_expected_success = FALSE, stop_futility = FALSE, N_enrolled = 80
  )
  for (limits in list(c(1, 0), c(0, 0), c(0, Inf), c(0, NA), 1, "auto")) {
    expect_error(plot_sim_stopping(sim_data, ylim = limits), "'ylim'")
  }
  for (position in list("unknown", NA, c("top", "right"), 1, c(0, Inf))) {
    expect_error(plot_sim_stopping(sim_data, legend_position = position),
                 "'legend_position'")
  }
  expect_error(plot_sim_stopping(sim_data, ylab = NA), "'ylab'")
  for (argument in c("legend_args", "yaxis_args")) {
    for (options in list(0.8, list(0.8), list(cex = 0.8, cex = 1))) {
      args <- list(x = sim_data)
      args[[argument]] <- options
      expect_error(do.call(plot_sim_stopping, args), "unique, non-empty names")
    }
  }
  expect_error(plot_sim_stopping(sim_data, legend_args = list(x = "top")),
               "set legend coordinates")
  expect_error(plot_sim_stopping(sim_data, yaxis_args = list(side = 4)),
               "must not include 'side'")
})

test_that("conditional and cumulative views include trace-recorded looks", {
  simulation_result <- list(
    sims = data.frame(
      stop_expected_success = c(TRUE, FALSE, FALSE, TRUE, FALSE),
      stop_futility = c(FALSE, TRUE, FALSE, FALSE, TRUE),
      N_enrolled = c(40, 40, 80, 80, 80)
    ),
    traces = data.frame(N_enrolled = c(20, 40, 80))
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)
  captured <- new.env(parent = emptyenv())
  captured$heights <- list()
  local_mocked_bindings(
    barplot = function(height, ...) {
      captured$heights[[length(captured$heights) + 1L]] <- height
      seq_len(ncol(height))
    },
    text = function(...) NULL,
    mtext = function(...) NULL,
    legend = function(...) NULL,
    .package = "graphics"
  )

  graphics::plot.new()
  expect_silent(plot_sim_stopping(simulation_result, type = "conditional"))
  graphics::plot.new()
  expect_silent(plot_sim_stopping(simulation_result, type = "cumulative"))

  conditional <- captured$heights[[1]]
  cumulative <- captured$heights[[2]]
  expect_identical(colnames(conditional), c("20", "40", "80"))
  expect_equal(unname(colSums(conditional)), c(0, 0.4, 1))
  expect_identical(colnames(cumulative), c("20", "40", "80"))
  expect_equal(unname(cumulative[, 1]), c(0, 0, 0, 1))
  expect_equal(unname(colSums(cumulative)), c(1, 1, 1))
})

test_that("simulation stopping plot types handle one observed sample size", {
  sim_data <- data.frame(
    stop_expected_success = c(FALSE, FALSE),
    stop_futility = c(FALSE, FALSE),
    N_enrolled = c(80, 80)
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_silent(plot_sim_stopping(sim_data, type = "marginal"))
  expect_silent(plot_sim_stopping(sim_data, type = "conditional"))
  expect_silent(plot_sim_stopping(sim_data, type = "cumulative"))
})

test_that("simulation stopping flowchart follows counts through every look", {
  skip_if_not_installed("DiagrammeR")
  sim_data <- data.frame(
    stop_expected_success = c(TRUE, FALSE, TRUE, FALSE, FALSE),
    stop_futility = c(FALSE, TRUE, FALSE, TRUE, FALSE),
    N_enrolled = c(40, 40, 80, 80, 100),
    N_max = 100
  )
  simulation_result <- list(
    sims = sim_data,
    traces = data.frame(N_enrolled = c(40, 60, 80))
  )

  flowchart <- plot_sim_stopping(simulation_result, type = "flowchart")
  dot <- flowchart$x$diagram

  expect_s3_class(flowchart, "grViz")
  expect_match(dot, "All simulated trials\\nn = 5", fixed = TRUE)
  expect_match(
    dot,
    "Look 1 (N = 40)\\nContinue enrolling\\nn = 3",
    fixed = TRUE
  )
  expect_match(
    dot,
    "Look 2 (N = 60)\\nContinue enrolling\\nn = 3",
    fixed = TRUE
  )
  expect_match(
    dot,
    "Look 3 (N = 80)\\nContinue enrolling\\nn = 1",
    fixed = TRUE
  )
  expect_match(
    dot,
    "Maximum sample size (N = 100)\\nReach maximum sample size\\nn = 1",
    fixed = TRUE
  )
  expect_match(dot, "Stop for futility\\nn = 1", fixed = TRUE)
  expect_match(
    dot,
    "Stop accrual for expected success\\nn = 1",
    fixed = TRUE
  )
})

test_that("simulation stopping flowchart includes immediate success", {
  skip_if_not_installed("DiagrammeR")
  sim_data <- data.frame(
    stop_immediate_success = c(TRUE, FALSE, FALSE, FALSE),
    stop_expected_success = c(FALSE, TRUE, FALSE, FALSE),
    stop_futility = c(FALSE, FALSE, TRUE, FALSE),
    N_enrolled = c(40, 60, 60, 100),
    N_max = 100
  )

  flowchart <- plot_sim_stopping(sim_data, type = "flowchart")
  dot <- flowchart$x$diagram

  expect_match(dot, "Declare immediate success\\nn = 1", fixed = TRUE)
  expect_match(
    dot,
    "Stop accrual for expected success\\nn = 1",
    fixed = TRUE
  )
  expect_match(dot, "Reach maximum sample size\\nn = 1", fixed = TRUE)
})
