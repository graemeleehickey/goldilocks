km_fixture <- function() {
  data.frame(
    time = c(1, 2, 2, 3, 4, 5),
    event = c(1, 1, 0, 1, 0, 0),
    treatment = 1
  )
}

km_args <- function() {
  list(
    hazard_treatment = prob_to_haz(0.3, endtime = 12),
    hazard_control = NULL,
    N_total = 100,
    lambda = 4,
    end_of_study = 12,
    method = "km-wald",
    h0 = 0.4,
    alternative = "less",
    N_impute = 8,
    N_mcmc = NULL,
    prop_loss = 0.15
  )
}

test_that("Kaplan-Meier and Greenwood agree with independent tied-risk calculations", {
  d <- km_fixture()
  fit <- km_event_risk(d$time, d$event, 5)
  # Risk sets 6, 5, and 3 each have one event; the censor at time 2
  # remains in the risk set for the tied event.
  s <- (5 / 6) * (4 / 5) * (2 / 3)
  v <- s^2 * (1 / (6 * 5) + 1 / (5 * 4) + 1 / (3 * 2))
  expect_equal(fit, list(estimate = 1 - s, survival = s, variance = v))
  z <- (1 - s - 0.4) / sqrt(v)
  for (alternative in c("less", "greater", "two.sided")) {
    p <- switch(
      alternative,
      less = pnorm(z),
      greater = pnorm(z, lower.tail = FALSE),
      two.sided = 2 * pnorm(-abs(z))
    )
    actual <- analyse_km_wald(
      d$time,
      d$event,
      d$treatment,
      5,
      alternative,
      0.4,
      TRUE
    )
    expect_equal(actual, list(success = 1 - p, effect = 1 - s))
    expect_equal(
      qnorm(
        if (alternative == "less") {
          1 - actual$success
        } else if (alternative == "greater") {
          actual$success
        } else {
          (1 + actual$success) / 2
        }
      ),
      z
    )
  }
})

test_that("Kaplan-Meier estimates and survival-scale standard errors match survfit", {
  set.seed(14010)
  for (i in seq_len(30)) {
    # Rounding introduces tied events and tied event/censor times, including zero.
    event_time <- round(rexp(80, 0.4), 1)
    censor_time <- round(rexp(80, 0.15), 1)
    time <- c(pmin(event_time, censor_time, 8), 8)
    event <- c(as.integer(event_time <= censor_time & event_time <= 8), 0)
    for (endpoint in c(1, 3, 5, 8)) {
      observed <- pmin(time, endpoint)
      status <- as.integer(event == 1 & time <= endpoint)
      ref <- survival::survfit(
        survival::Surv(observed, status) ~ 1,
        timefix = FALSE
      )
      ref <- summary(ref, times = endpoint, extend = FALSE)
      actual <- km_event_risk(time, event, endpoint)
      expect_equal(actual$survival, unname(ref$surv), tolerance = 1e-12)
      expect_equal(actual$variance, unname(ref$std.err^2), tolerance = 1e-12)
    }
  }
})

test_that("complete status reduces to the event proportion and unpooled variance", {
  time <- c(0, 1, 3, 5, 5, 5, 9)
  event <- c(1, 1, 1, 1, 0, 0, 1)
  fit <- km_event_risk(time, event, 5)
  expect_equal(fit$estimate, 4 / 7)
  expect_equal(fit$variance, (4 / 7) * (3 / 7) / 7)
  ref <- survival::survfit(
    survival::Surv(pmin(time, 5), event == 1 & time <= 5) ~ 1
  )
  expect_equal(fit$variance, tail(summary(ref)$std.err, 1)^2)
  # Event at T is included, event after T is censored, and input order is irrelevant.
  expect_equal(km_event_risk(rev(time), rev(event), 5), fit)
  expect_equal(km_event_risk(time * 30, event, 150), fit)
  event[4] <- 0
  expect_equal(km_event_risk(time, event, 5)$estimate, 3 / 7)
  time[7] <- 5
  expect_equal(km_event_risk(time, event, 5)$estimate, 4 / 7)
})

test_that("empty, unsupported, and boundary analyses are explicitly non-estimable", {
  expect_error(
    km_event_risk(numeric(), integer(), 5),
    "non-estimable: no observations"
  )
  expect_error(
    km_event_risk(c(1, 2), c(1, 0), 5),
    "non-estimable.*extrapolation"
  )
  expect_error(
    km_event_risk(c(1, 2), c(0, 0), 5),
    "non-estimable.*extrapolation"
  )
  cases <- list(
    list(time = c(5, 5), event = c(0, 0)),
    list(time = c(1, 2), event = c(1, 1)),
    list(time = c(1, 2), event = c(0, 1)),
    list(time = 5, event = 1)
  )
  for (d in cases) {
    expect_equal(km_event_risk(d$time, d$event, 5)$variance, 0)
    for (a in c("less", "greater", "two.sided")) {
      expect_error(
        analyse_km_wald(
          d$time,
          d$event,
          rep(1, length(d$time)),
          5,
          a,
          0.4,
          TRUE
        ),
        "non-estimable.*variance"
      )
    }
  }
})

test_that("invalid KM arguments and two-arm designs are rejected", {
  d <- km_fixture()
  for (bad in list(NA_real_, Inf, -1, "1")) {
    expect_error(km_event_risk(c(bad, 5), c(1, 0), 5), "time")
  }
  expect_error(km_event_risk(d$time, c(2, d$event[-1]), 5), "only 0 and 1")
  expect_error(km_event_risk(d$time, d$event[-1], 5), "equally sized")
  for (bad in list(0, -1, NA_real_, Inf, NULL, c(1, 2), "5")) {
    expect_error(km_event_risk(d$time, d$event, bad), "end_of_study")
  }
  args <- km_args()
  for (bad in list(-0.1, 0, 1, 1.1, NA_real_, Inf, c(0.4, 0.5), "0.4")) {
    args$h0 <- bad
    expect_error(do.call(sim_trial, args), "h0")
  }
  args <- km_args()
  args$hazard_control <- 0.1
  expect_error(do.call(sim_trial, args), "single-arm")
  args <- km_args()
  args$alternative <- "smaller"
  expect_error(do.call(sim_trial, args), "alternative")
  expect_error(
    analyse_km_wald(d$time, d$event, rep(0, 6), 5, "less", 0.4, TRUE),
    "indicators"
  )
})

test_that("both completed-data routes and the observed final retain censored participants", {
  d <- km_fixture()
  args <- list(
    cutpoints = NULL,
    end_of_study = 5,
    prior_surv = c(.1, .1),
    N_mcmc = NULL,
    single_arm = TRUE,
    method = "km-wald",
    alternative = "less",
    h0 = .4,
    empty_interval = "prior"
  )
  expected <- analyse_km_wald(d$time, d$event, d$treatment, 5, "less", .4, TRUE)
  expect_equal(do.call(analyse_comp_data, c(list(data = d), args)), expected)
  expect_equal(
    do.call(
      analyse_comp_survival,
      c(list(outcome = as.list(d), interval_widths = NULL), args)
    ),
    expected
  )
  d$loss_to_fu <- d$event == 0 & d$time < 5
  d$subject_impute_success <- d$loss_to_fu
  final <- list(
    data_in = d,
    cutpoints = NULL,
    prior_surv_final = c(.1, .1),
    N_mcmc = NULL,
    single_arm = TRUE,
    imputed_final = FALSE,
    method = "km-wald",
    N_impute = 1,
    alternative = "less",
    h0 = .4,
    prior_bin = c(1, 1),
    bin_method = "mc",
    binary_imputation = "event-time",
    empty_interval = "prior",
    end_of_study = 5
  )
  expect_equal(
    do.call(analyse_final, final),
    unlist(expected, use.names = FALSE)
  )
  final$imputed_final <- TRUE
  expect_error(do.call(analyse_final, final), "km-wald.*pooling rule")
  final$data_in$time[final$data_in$event == 0] <- 5
  final$data_in$subject_impute_success <- FALSE
  final$data_in$loss_to_fu <- FALSE
  flagged <- do.call(analyse_final, final)
  final$imputed_final <- FALSE
  expect_identical(do.call(analyse_final, final), flagged)
})

test_that("KM trials and repeated trials use the direct censored analysis", {
  args <- km_args()
  generation <- args[intersect(names(args), names(formals(sim_trial_data)))]
  set.seed(14011)
  d <- do.call(sim_trial_data, generation)
  set.seed(14011)
  result <- do.call(sim_trial, args)
  expected <- analyse_km_wald(
    d$time,
    d$event,
    d$treatment,
    12,
    "less",
    .4,
    TRUE
  )
  expect_equal(result$est_final, expected$effect)
  expect_equal(result$post_prob_ha, expected$success)
  out <- do.call(
    sim_trials,
    c(args, list(N_trials = 3, seed = 14012, backend = "sequential"))
  )
  expect_equal(nrow(out$failures), 0L)
  expect_true(all(is.finite(out$sims$post_prob_ha)))
  args$imputed_final <- TRUE
  set.seed(14011)
  expect_error(do.call(sim_trial, args), "km-wald.*pooling rule")
  repeated <- c(args, list(N_trials = 2, seed = 14012, backend = "sequential"))
  expect_error(
    suppressWarnings(do.call(sim_trials, repeated)),
    "km-wald.*pooling rule"
  )
  paths <- suppressWarnings(do.call(sim_trial_paths, repeated))
  expect_equal(nrow(paths$failures), 2L)
  expect_true(all(grepl("km-wald.*pooling rule", paths$failures$message)))
  # Dropout is possible, but these realized outcomes are complete. The flag
  # must therefore still use the same direct analysis, including with N_impute=1.
  args$prop_loss <- 1e-12
  args$N_impute <- 1
  set.seed(14013)
  flagged <- do.call(sim_trial, args)
  args$imputed_final <- FALSE
  set.seed(14013)
  direct <- do.call(sim_trial, args)
  expect_identical(flagged$post_prob_ha, direct$post_prob_ha)
  expect_identical(flagged$est_final, direct$est_final)
})

test_that("supplied interim data retain event-time prediction and all alternatives", {
  d <- data.frame(
    id = 1:20,
    treatment = 1,
    enrollment = 0:19,
    time = c(1, 2, 3, 4, 5, rep(6, 9), 5:0),
    event = c(rep(1, 5), rep(0, 15)),
    status = c(rep("event", 5), rep("censored", 2), rep("pending", 13))
  )
  args <- list(
    data = d,
    data_cut = 19,
    look = 1,
    N_total = 40,
    end_of_study = 12,
    single_arm = TRUE,
    method = "km-wald",
    h0 = .4,
    N_impute = 20,
    seed = 14014
  )
  for (alternative in c("less", "greater", "two.sided")) {
    args$alternative <- alternative
    actual <- do.call(evaluate_interim, args)
    expect_true(all(is.finite(actual$probabilities$probability)))
    expect_identical(
      do.call(
        evaluate_interim,
        c(args, list(binary_imputation = "bernoulli"))
      )$probabilities,
      actual$probabilities
    )
  }
})

test_that("complete KM paths reproduce direct stopping-rule decisions", {
  args <- km_args()
  args$interim_look <- c(50, 75)
  args$N_trials <- 3
  args$seed <- 14015
  args$backend <- "sequential"
  bank <- do.call(sim_trial_paths, args)
  expect_equal(nrow(bank$failures), 0L)
  rules <- list(Fn = c(.05, .05), Sn = c(.9, .9), Qn = c(1, 1), prob_ha = .975)
  replay <- do.call(apply_stopping_rules, c(list(paths = bank), rules))
  config <- attr(bank, "arguments")
  for (i in seq_len(args$N_trials)) {
    direct <- direct_path_reference(config, rules, trial = i)
    expect_equal(replay$sims$N_enrolled[i], direct$N)
    expect_equal(replay$sims$post_prob_ha[i], direct$score)
    expect_equal(replay$sims$est_final[i], direct$effect)
    expect_equal(replay$sims$trial_success[i], direct$success)
  }
  fixed <- apply_stopping_rules(bank, Fn = 0, Sn = 1, Qn = 1, prob_ha = .975)
  expect_true(all(fixed$sims$N_enrolled == 100))
  expect_identical(fixed$sims$trial_success, fixed$sims$post_prob_ha > .975)
})

test_that("endpoint horizons use their own KM performance goals", {
  args <- km_args()
  args$end_of_study <- NULL
  args$endpoint_schedule <- data.frame(N = c(50, 75), horizon = c(6, 12))
  args$final_horizon <- 12
  args$horizon_settings <- data.frame(horizon = c(6, 12), h0 = c(.2, .4))
  args$N_trials <- 3
  args$seed <- 14016
  args$backend <- "sequential"
  paths <- do.call(sim_horizon_paths, args)
  expect_equal(nrow(paths$failures), 0L)
  args$h0 <- NULL
  overridden <- do.call(sim_horizon_paths, args)
  expect_identical(overridden$trials, paths$trials)
  for (rules in list(
    list(Fn = .05, Sn = .9, prob_ha = .975),
    list(Fn = 0, Sn = 0, prob_ha = 0),
    list(Fn = 0, Sn = 1, prob_ha = .975)
  )) {
    direct <- do.call(sim_horizon_trials, c(args, rules))
    replay <- do.call(
      apply_horizon_rules,
      c(list(paths = paths, endpoint_schedule = args$endpoint_schedule), rules)
    )
    expect_identical(direct$sims, replay$sims)
    expect_equal(
      direct$sims$margin,
      args$horizon_settings$h0[match(direct$sims$endpoint_horizon, c(6, 12))]
    )
  }
  args$horizon_settings$h0[1] <- 0
  expect_error(do.call(sim_horizon_paths, args), "h0.*must lie")
})

test_that("failed KM calculations remain visible in ordinary and saved-path workflows", {
  args <- km_args()
  args$hazard_treatment <- 0
  args$prop_loss <- 0
  args$N_trials <- 2
  args$seed <- 14017
  args$backend <- "sequential"
  expect_error(
    do.call(sim_trial, args[names(args) %in% names(formals(sim_trial))]),
    "non-estimable"
  )
  error <- tryCatch(
    suppressWarnings(do.call(sim_trials, args)),
    error = identity
  )
  expect_s3_class(error, "goldilocks_all_trials_failed")
  expect_match(error$failures$message[1], "non-estimable")
  bank <- suppressWarnings(do.call(sim_trial_paths, args))
  expect_equal(nrow(bank$failures), 2)
  expect_true(all(grepl("non-estimable", bank$failures$message)))
  expect_error(
    suppressWarnings(apply_stopping_rules(bank)),
    class = "goldilocks_all_trials_failed"
  )
})
