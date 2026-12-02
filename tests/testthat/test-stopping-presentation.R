presentation_args <- function() {
  list(
    hazard_treatment = .04, hazard_control = .07, N_total = 40,
    lambda = 5, interim_look = c(20, 30), end_of_study = 12,
    method = "bayes-bin", bin_method = "quadrature", alternative = "less",
    N_impute = 3, N_trials = 2, seed = 123, backend = "sequential",
    Fn = 0, Sn = .8, prob_ha = 1, return_trace = TRUE
  )
}

test_that("disabled immediate-success rules are omitted across presentations", {
  skip_if_not_installed("DiagrammeR")
  set.seed(41)
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  labels <- character()
  local_mocked_bindings(legend = function(..., legend) {
    labels <<- c(labels, legend)
  }, .package = "graphics")
  cases <- list(
    scalar = list(Qn = 1),
    vector = list(Qn = c(1, 1)),
    no_interims = list(Qn = NULL, interim_look = NULL)
  )
  for (case in cases) {
    args <- modifyList(presentation_args(), case, keep.null = TRUE)
    result <- do.call(sim_trials, args)
    original <- serialize(result, NULL)
    rng <- .Random.seed
    summary <- summarise_sims(result)
    expect_false(any(grepl("^stop_immediate_success|^stop_any_success", names(summary))))
    expect_false(show_immediate_success(result))
    expect_false(show_immediate_success(result$sims))
    expect_true("stop_success" %in% names(summary))
    expect_identical(summary$n_used, 2L)
    expect_identical(summary$n_failed, 0L)
    expect_true("stop_immediate_success" %in% names(result$sims))
    flow <- plot_sim_stopping(result, "flowchart")$x$diagram
    expect_false(grepl("immediate_success|Declare immediate success", flow))
    for (type in c("marginal", "conditional", "cumulative")) {
      labels <- character()
      expect_identical(plot_sim_stopping(result, type), result$sims)
      expect_false("Immediate success" %in% labels)
      expect_true("Stop accrual for expected success" %in% labels)
    }
    labels <- character()
    expect_identical(plot_sim_ocs(summary, effect = 1), summary)
    expect_false("Immediate success" %in% labels)
    labels <- character()
    expect_identical(plot_sim_decisions(result), result$traces)
    expect_false("Immediate success" %in% labels)
    labels <- character()
    expect_identical(plot_trial_trace(result$traces), result$traces)
    expect_false(any(grepl("immediate", labels, ignore.case = TRUE)))
    expect_identical(serialize(result, NULL), original)
    expect_identical(.Random.seed, rng)
  }
})

test_that("active and mixed rules stay visible with zero immediate stops", {
  skip_if_not_installed("DiagrammeR")
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  labels <- character()
  local_mocked_bindings(legend = function(..., legend) {
    labels <<- c(labels, legend)
  }, .package = "graphics")
  for (Qn in list(.9, c(1, .9))) {
    result <- do.call(sim_trials, c(presentation_args(), list(Qn = Qn)))
    expect_equal(sum(result$sims$stop_immediate_success), 0)
    summary <- summarise_sims(result)
    expect_true(all(c("stop_immediate_success", "stop_any_success") %in% names(summary)))
    expect_match(plot_sim_stopping(result, "flowchart")$x$diagram,
                 "Declare immediate success\\nn = 0", fixed = TRUE)
    for (type in c("marginal", "conditional", "cumulative")) {
      labels <- character()
      plot_sim_stopping(result, type)
      expect_true("Immediate success" %in% labels)
    }
    labels <- character()
    plot_sim_ocs(summary, effect = 1)
    expect_true("Immediate success" %in% labels)
    labels <- character()
    plot_sim_decisions(result)
    expect_true("Immediate success" %in% labels)
    labels <- character()
    plot_trial_trace(result$traces)
    expect_true("Immediate-success threshold" %in% labels)
  }
})

test_that("summary presentation retains scenario-specific design information", {
  disabled <- do.call(sim_trials, c(presentation_args(), list(Qn = 1)))
  active <- do.call(sim_trials, c(presentation_args(), list(Qn = .9)))
  for (results in list(list(disabled = disabled, active = active),
                      list(disabled = disabled$sims, active = active$sims))) {
    summary <- summarise_sims(results)
    expect_true(show_immediate_success(summary))
    expect_true("stop_immediate_success" %in% names(summary))
    expect_false(show_immediate_success(summary[summary$scenario == "disabled", ]))
    expect_true(show_immediate_success(summary[summary$scenario == "active", ]))
    expect_identical(attr(summary, "immediate_success_display"),
                     c(active = TRUE, disabled = FALSE))
  }
  summary <- summarise_sims(list(disabled = disabled, active = active))
  # Previously saved summaries have design metadata but no presentation attribute.
  attr(summary, "immediate_success_display") <- NULL
  expect_false(show_immediate_success(summary[summary$scenario == "disabled", ]))
  expect_true(show_immediate_success(summary[summary$scenario == "active", ]))
})

test_that("legacy inputs and observed events are handled conservatively", {
  result <- do.call(sim_trials, c(presentation_args(), list(Qn = 1)))
  known <- summarise_sims(result)
  unknown <- result
  unknown$traces <- NULL
  for (name in c("decision_design", "arguments", "stopping_rules")) {
    attr(unknown, name) <- NULL
  }
  fallback <- summarise_sims(unknown)
  expect_true("stop_immediate_success" %in% names(fallback))
  for (column in names(known)) expect_identical(known[[column]], fallback[[column]])
  # Precision targets still use the same calculation before presentation filtering.
  targeted <- summarise_sims(result, max_mcse = c(stop_immediate_success = .01))
  expect_identical(targeted, known)
  raw <- as.data.frame(lapply(result$sims, identity))
  expect_true(show_immediate_success(raw))
  raw$stop_immediate_success <- NULL
  expect_false(show_immediate_success(raw))
  expect_false("stop_immediate_success" %in% names(summarise_sims(raw)))

  result$sims$stop_immediate_success[1] <- 1
  expect_true(show_immediate_success(result))
  expect_equal(summarise_sims(result)$stop_immediate_success, .5)
})

test_that("saved paths use the applied candidate's immediate-success rule", {
  paths <- do.call(sim_trial_paths, path_test_args(N_trials = 1))
  disabled <- apply_stopping_rules(paths, Fn = 0, Sn = .8, Qn = 1, prob_ha = 1)
  active <- apply_stopping_rules(paths, Fn = 0, Sn = .8, Qn = .9, prob_ha = 1)
  attr(disabled, "arguments")$Qn <- .5 # Applied stopping_rules take precedence.
  expect_false(show_immediate_success(disabled))
  expect_true(show_immediate_success(active))
  expect_false("stop_immediate_success" %in% names(summarise_sims(disabled)))
  expect_true("stop_immediate_success" %in% names(summarise_sims(active)))
})

test_that("hiding redundant summaries preserves nonzero operating characteristics", {
  sims <- data.frame(
    stop_immediate_success = 0,
    stop_expected_success = c(TRUE, FALSE, FALSE, FALSE),
    stop_futility = c(FALSE, FALSE, TRUE, FALSE),
    post_prob_ha = c(.99, .8, .3, .99),
    prob_threshold = .95,
    N_enrolled = c(20, 40, 30, 40)
  )
  visible <- summarise_sims(sims)
  attr(sims, "decision_design") <- list(interim_look = c(20, 30), Qn = c(1, 1))
  hidden <- summarise_sims(sims)
  for (column in names(hidden)) expect_identical(hidden[[column]], visible[[column]])
  expect_equal(hidden$power, .5)
  expect_equal(hidden$stop_success, .25)
  expect_equal(hidden$stop_futility, .25)
  expect_equal(hidden$stop_max_N, .5)
})

test_that("decision maps omit immediate boundaries at disabled looks", {
  args <- presentation_args()
  result <- do.call(sim_trials, c(args, list(Qn = c(1, .9))))
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  boundaries <- list()
  rectangles <- list()
  local_mocked_bindings(
    abline = function(...) boundaries[[length(boundaries) + 1L]] <<- list(...),
    rect = function(...) rectangles[[length(rectangles) + 1L]] <<- list(...),
    .package = "graphics"
  )
  expect_identical(plot_sim_decisions(result), result$traces)
  immediate <- Filter(function(x) identical(x$col, "#CC79A7"), boundaries)
  expect_length(immediate, 1)
  expect_equal(immediate[[1]]$h, .9)
  expect_equal(length(rectangles), 5) # Two regions per look, plus one immediate region.
})

test_that("trial printing hides disabled fields without changing the result", {
  args <- presentation_args()
  args[c("N_trials", "backend", "seed")] <- NULL
  for (Qn in c(1, .9)) {
    set.seed(123)
    result <- do.call(sim_trial, c(args, list(Qn = Qn)))
    original <- serialize(result, NULL)
    output <- capture.output(returned <- print(result))
    expect_equal(any(grepl("stop_immediate_success", output)), Qn < 1)
    expect_true(any(grepl("stop_expected_success", output)))
    expect_identical(returned, result)
    expect_identical(serialize(result, NULL), original)
    expect_true("stop_immediate_success" %in% names(result$summary))
  }
})
