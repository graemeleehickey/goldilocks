binary_default_args <- function(method) {
  list(
    hazard_treatment = 0.04,
    hazard_control = 0.07,
    N_total = 60,
    interim_look = c(30, 45),
    end_of_study = 12,
    lambda = 8,
    method = method,
    alternative = "less",
    prior_surv = c(5, 100),
    bin_method = "quadrature",
    N_impute = 8,
    N_mcmc = 30,
    prop_loss = 0.1,
    imputed_final = method != "riskdiff-fm"
  )
}

test_that("binary defaults and explicit choices reach prediction and final imputation", {
  original_predictive <- impute_predictive_draws
  original_final <- impute_data
  predictive_choices <- final_choices <- character()
  local_mocked_bindings(
    impute_predictive_draws = function(...) {
      predictive_choices <<- c(predictive_choices, list(...)$binary_imputation)
      original_predictive(...)
    },
    impute_data = function(...) {
      final_choices <<- c(final_choices, list(...)$binary_imputation)
      original_final(...)
    }
  )

  for (method in c("bayes-bin", "riskdiff-wald", "riskdiff-fm")) {
    args <- binary_default_args(method)
    batch <- c(args, list(N_trials = 1, seed = 2841, backend = "sequential"))
    paths <- batch
    horizon <- batch
    horizon$endpoint_schedule <- data.frame(
      N = args$interim_look,
      horizon = c(9, 12)
    )
    horizon$final_horizon <- args$end_of_study
    horizon[c("interim_look", "end_of_study")] <- NULL
    cases <- list(
      single = list(fun = sim_trial, args = args),
      alias = list(fun = survival_adapt, args = args),
      batch = list(fun = sim_trials, args = batch),
      paths = list(fun = sim_trial_paths, args = paths),
      horizon = list(fun = sim_horizon_trials, args = horizon),
      horizon_paths = list(fun = sim_horizon_paths, args = horizon)
    )
    for (name in names(cases)) {
      case <- cases[[name]]
      run <- function(extra = list()) {
        predictive_choices <<- final_choices <<- character()
        set.seed(2841)
        do.call(case$fun, c(case$args, extra))
      }
      values <- function(out) {
        if (is.data.frame(out)) {
          return(lapply(out, identity))
        }
        if (!is.null(out$trials)) {
          return(out$trials)
        }
        out$sims
      }
      info <- paste(method, name)
      default <- run()
      expect_identical(
        attr(default, "arguments")$binary_imputation,
        "bernoulli",
        info = info
      )
      expect_true(length(predictive_choices) > 0, info = info)
      expect_true(all(predictive_choices == "bernoulli"), info = info)
      if (method != "riskdiff-fm") {
        expect_true(length(final_choices) > 0, info = info)
        expect_true(all(final_choices == "bernoulli"), info = info)
      }
      explicit <- run(list(binary_imputation = "bernoulli"))
      expect_identical(values(default), values(explicit), info = info)
      automatic <- run(list(binary_imputation = NULL))
      expect_identical(values(default), values(automatic), info = info)
      event_time <- run(list(binary_imputation = "event-time"))
      expect_identical(
        attr(event_time, "arguments")$binary_imputation,
        "event-time",
        info = info
      )
      expect_true(all(predictive_choices == "event-time"), info = info)
      expect_true(all(final_choices == "event-time"), info = info)
      expect_error(run(list(binary_imputation = "invalid")), "arg.*should be")
    }
  }
})

test_that("observed interims select imputation according to the analysis method", {
  data <- data.frame(
    id = 1:8,
    treatment = rep(c(0, 1), 4),
    enrollment = 0:7,
    time = c(1, 2, 6, 5, 4, 3, 2, 1),
    event = c(1, 1, rep(0, 6)),
    status = c("event", "event", "censored", rep("pending", 5))
  )
  for (method in c(
    "bayes-bin",
    "riskdiff-wald",
    "riskdiff-fm",
    "logrank",
    "cox",
    "rmst",
    "bayes-surv"
  )) {
    args <- list(
      data = data,
      data_cut = 8,
      look = 1,
      N_total = 12,
      end_of_study = 10,
      rmst_tau = 6,
      method = method,
      bin_method = "quadrature",
      N_impute = 30,
      N_mcmc = 30,
      seed = 1404,
      prior_surv = c(10, 200)
    )
    expected <- if (
      method %in% c("bayes-bin", "riskdiff-wald", "riskdiff-fm")
    ) {
      "bernoulli"
    } else {
      "event-time"
    }
    default <- do.call(evaluate_interim, args)
    expect_identical(default$metadata$design$binary_imputation, expected)
    explicit <- do.call(
      evaluate_interim,
      c(args, list(binary_imputation = expected))
    )
    expect_identical(default$probabilities, explicit$probabilities)
    alternate <- do.call(
      evaluate_interim,
      c(args, list(binary_imputation = "event-time"))
    )
    expect_identical(alternate$metadata$design$binary_imputation, "event-time")
    if (expected == "event-time") {
      ignored <- do.call(
        evaluate_interim,
        c(args, list(binary_imputation = "bernoulli"))
      )
      expect_identical(default$probabilities, ignored$probabilities)
      expect_identical(ignored$metadata$design$binary_imputation, "event-time")
    }
  }
})

test_that("the deprecated binary method alias receives the binary default", {
  args <- binary_default_args("riskdiff")
  args$imputed_final <- FALSE
  set.seed(2841)
  expect_warning(out <- do.call(sim_trial, args), "deprecated")
  expect_identical(attr(out, "arguments")$binary_imputation, "bernoulli")
})

test_that("old horizon paths retain their event-time specification", {
  args <- binary_default_args("bayes-bin")
  args$endpoint_schedule <- data.frame(
    N = args$interim_look,
    horizon = c(9, 12)
  )
  args$final_horizon <- args$end_of_study
  args[c("interim_look", "end_of_study")] <- NULL
  paths <- do.call(
    sim_horizon_paths,
    c(
      args,
      list(
        binary_imputation = "event-time",
        N_trials = 1,
        seed = 2841
      )
    )
  )
  expected <- apply_horizon_rules(
    paths,
    args$endpoint_schedule,
    return_trace = TRUE
  )
  attr(paths, "arguments")$binary_imputation <- NULL
  actual <- apply_horizon_rules(
    paths,
    args$endpoint_schedule,
    return_trace = TRUE
  )
  expect_identical(actual$sims, expected$sims)
  expect_identical(actual$traces, expected$traces)
  expect_identical(attr(actual, "arguments")$binary_imputation, "event-time")
})
