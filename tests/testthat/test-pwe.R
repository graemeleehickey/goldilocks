# --- pwe_sim ---

test_that("pwe_sim returns correct number of rows", {
  set.seed(6274)
  out <- pwe_sim(n = 50, hazard = 0.01, cutpoints = NULL)
  expect_equal(nrow(out), 50)
})

test_that("pwe_sim validates its draw count and defines zero draws", {
  invalid_n <- list(
    numeric(),
    c(1, 2),
    -1,
    1.5,
    NA_real_,
    NaN,
    Inf,
    "1"
  )
  for (n in invalid_n) {
    expect_error(
      pwe_sim(n = n, hazard = 0.01),
      "'n' must be a single non-negative integer"
    )
  }

  out <- pwe_sim(n = 0, hazard = 0.01)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("time", "event"))
  expect_equal(nrow(out), 0)
})

test_that("pwe_sim returns data frame with time and event columns", {
  set.seed(3891)
  out <- pwe_sim(n = 10, hazard = 0.05, cutpoints = NULL, maxtime = 36)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("time", "event"))
})

test_that("pwe_sim censors at maxtime", {
  set.seed(8472)
  out <- pwe_sim(n = 200, hazard = 0.001, cutpoints = NULL, maxtime = 10)
  expect_true(all(out$time <= 10))
  # With low hazard, most should be censored
  expect_true(mean(out$event == 0) > 0.5)
})

test_that("pwe_sim works with piecewise hazard", {
  set.seed(5163)
  out <- pwe_sim(
    n = 100,
    hazard = c(0.005, 0.01),
    cutpoints = 12,
    maxtime = 36
  )
  expect_equal(nrow(out), 100)
  expect_true(all(out$time <= 36))
  expect_true(all(out$event %in% c(0, 1)))
})

test_that("pwe_sim without maxtime marks all as events", {
  set.seed(4029)
  out <- pwe_sim(n = 20, hazard = 0.1, cutpoints = NULL)
  expect_true(all(out$event == 1))
})

test_that("pwe_sim follows the specified event-time distribution", {
  set.seed(801)
  n <- 20000L
  hazard <- c(0.04, 0.015, 0.06)
  cutpoints <- c(5, 12)
  evaluation_times <- c(2, 5, 9, 12, 18)

  simulated <- pwe_sim(
    n = n,
    hazard = hazard,
    cutpoints = cutpoints,
    maxtime = max(evaluation_times)
  )

  cumulative_hazard <- function(time) {
    interval_lower <- c(0, cutpoints)
    interval_upper <- c(cutpoints, Inf)
    sum(
      hazard *
        pmax(0, pmin(time, interval_upper) - interval_lower)
    )
  }

  for (time in evaluation_times) {
    target <- -expm1(-cumulative_hazard(time))
    observed_event <- simulated$event == 1 & simulated$time <= time
    expect_mc_rate(
      observed_event,
      target,
      sprintf("piecewise-exponential P(T <= %s)", time)
    )
  }
})

test_that("each cutpoint requires one additional hazard rate", {
  expect_no_error(pwe_sim(n = 2, hazard = 0.01))
  expect_no_error(pwe_sim(n = 2, hazard = c(0.01, 0.02), cutpoints = 5))
  expect_no_error(
    pwe_sim(n = 2, hazard = c(0.01, 0.02, 0.03), cutpoints = c(5, 10))
  )

  expect_error(
    pwe_sim(n = 10, hazard = c(0.01, 0.02), cutpoints = NULL),
    "one greater"
  )
  expect_error(
    pwe_sim(n = 10, hazard = 0.01, cutpoints = 5),
    "one greater"
  )
})

test_that("pwe_sim errors on non-positive cutpoints", {
  expect_error(
    pwe_sim(n = 10, hazard = c(0.01, 0.02), cutpoints = 0),
    "finite positive"
  )
  expect_error(
    pwe_sim(n = 10, hazard = c(0.01, 0.02), cutpoints = -1),
    "finite positive"
  )
})

test_that("pwe_sim errors on unsorted cutpoints", {
  expect_error(
    pwe_sim(n = 10, hazard = c(0.01, 0.02, 0.03), cutpoints = c(10, 5)),
    "strictly increasing"
  )
})

test_that("pwe_sim errors on non-positive maxtime", {
  expect_error(
    pwe_sim(n = 10, hazard = 0.01, cutpoints = NULL, maxtime = -1),
    "positive"
  )
})

test_that("pwe utilities require finite scalar maxtime values", {
  expect_error(
    pwe_sim(n = 10, hazard = 0.01, cutpoints = NULL, maxtime = Inf),
    "single finite positive"
  )
  expect_error(
    pwe_impute(time = 1, hazard = 0.01, cutpoints = NULL, maxtime = c(2, 3)),
    "single finite positive"
  )
  expect_error(
    pwe_sim(n = 2, hazard = c(0.01, 0.02), cutpoints = 5, maxtime = 5),
    "greater than the last cutpoint"
  )
})


# --- pwe_impute ---

test_that("pwe_impute returns data frame with correct dimensions", {
  set.seed(7746)
  out <- pwe_impute(
    time = c(3, 5, 8),
    hazard = c(0.01, 0.02),
    cutpoints = 12
  )
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3)
  expect_named(out, c("time", "event"))
})

test_that("pwe_impute validates observed times and defines empty input", {
  invalid_time <- list(
    -1,
    NA_real_,
    NaN,
    Inf,
    matrix(1, nrow = 1),
    "1"
  )
  for (time in invalid_time) {
    expect_error(
      pwe_impute(time = time, hazard = 0.01),
      "'time'.*numeric vector of finite non-negative values"
    )
  }

  out <- pwe_impute(time = numeric(), hazard = 0.01)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("time", "event"))
  expect_equal(nrow(out), 0)
})

test_that("pwe_impute generates times after observed times", {
  set.seed(2615)
  obs_times <- c(1, 5, 10)
  out <- pwe_impute(
    time = obs_times,
    hazard = c(0.05, 0.10),
    cutpoints = 12
  )
  expect_true(all(out$time >= obs_times))
})

test_that("pwe_impute respects maxtime censoring", {
  set.seed(9381)
  out <- pwe_impute(
    time = c(3, 5),
    hazard = c(0.002, 0.01),
    cutpoints = 12,
    maxtime = 36
  )
  expect_true(all(out$time <= 36))
})

test_that("pwe_impute rejects maxtime before observed time", {
  expect_error(
    pwe_impute(time = 10, hazard = 0.1, cutpoints = NULL, maxtime = 5),
    "greater than or equal"
  )
})

test_that("pwe_impute permits maxtime equal to observed time", {
  out <- pwe_impute(time = 10, hazard = 0.1, cutpoints = NULL, maxtime = 10)

  expect_equal(out$time, 10)
  expect_equal(out$event, 0)
})

test_that("pwe_impute without maxtime marks all as events", {
  set.seed(1847)
  out <- pwe_impute(
    time = c(1, 2, 3),
    hazard = c(0.01, 0.02),
    cutpoints = 12
  )
  expect_true(all(out$event == 1))
})

test_that("pwe_impute follows the conditional event-time distribution", {
  set.seed(802)
  n <- 20000L
  hazard <- c(0.04, 0.015, 0.06)
  cutpoints <- c(5, 12)
  observed_time <- 7
  evaluation_time <- 15
  end_of_study <- 18

  imputed <- pwe_impute(
    time = rep(observed_time, n),
    hazard = hazard,
    cutpoints = cutpoints,
    maxtime = end_of_study
  )

  cumulative_hazard <- function(time) {
    interval_lower <- c(0, cutpoints)
    interval_upper <- c(cutpoints, Inf)
    sum(
      hazard *
        pmax(0, pmin(time, interval_upper) - interval_lower)
    )
  }
  target <- -expm1(
    -(cumulative_hazard(evaluation_time) -
      cumulative_hazard(observed_time))
  )

  expect_mc_rate(
    imputed$event == 1 & imputed$time <= evaluation_time,
    target,
    paste0(
      "conditional piecewise-exponential P(T <= ",
      evaluation_time,
      " | T > ",
      observed_time,
      ")"
    )
  )
})

test_that("pwe_impute retains exponential waiting times far into the tail", {
  n <- 10000L
  set.seed(3417)
  expected_time <- 40 - log1p(-runif(n))
  expected_rng <- .Random.seed

  set.seed(3417)
  censored <- pwe_impute(rep(40, n), hazard = 1, maxtime = 41)
  expect_equal(censored$time, pmin(expected_time, 41), tolerance = 1e-12)
  expect_identical(censored$event, as.numeric(expected_time <= 41))
  expect_identical(.Random.seed, expected_rng)
  expect_mc_rate(censored$event, -expm1(-1), "conditional exponential events")

  set.seed(3417)
  uncensored <- pwe_impute(rep(40, n), hazard = 1)
  expect_equal(uncensored$time, expected_time, tolerance = 1e-12)
  expect_true(all(is.finite(uncensored$time)))
  expect_true(all(uncensored$event == 1))
})

test_that("pwe_impute handles zero-rate intervals after large past hazards", {
  observed <- rep(c(1, 1.5, 2, 2.5, 3, 4), 1000)
  set.seed(3418)
  waiting_time <- -log1p(-runif(length(observed))) / 0.5
  expected_time <- pmax(observed, 2) + waiting_time
  expected_event <- as.numeric(expected_time <= 3)

  set.seed(3418)
  out <- pwe_impute(
    time = observed,
    hazard = c(1e16, 0, 0.5, 0),
    cutpoints = c(1, 2, 3),
    maxtime = 4
  )

  expect_identical(out$event, expected_event)
  expect_equal(
    out$time,
    ifelse(expected_event == 1, expected_time, 4),
    tolerance = 1e-12
  )
  expect_true(all(out$time >= observed & out$time <= 4))
  expect_true(all(out$event[observed == 4] == 0))
})

test_that("pwe_impute agrees with inverse-CDF sampling at ordinary hazards", {
  observed <- rep(c(0, 3, 5, 8, 12, 15, 18, 21, 24), 200)
  hazard <- c(0.02, 0, 0.08, 0.01)
  cutpoints <- c(5, 12, 18)
  Fs <- PWEALL::pwe(observed, hazard, c(0, cutpoints))$dist
  set.seed(3419)
  expected_time <- PWEALL::qpwe(
    Fs + runif(length(observed)) * (1 - Fs),
    hazard,
    c(0, cutpoints)
  )$q

  set.seed(3419)
  out <- pwe_impute(observed, hazard, cutpoints, maxtime = 24)
  expect_equal(out$time, pmin(expected_time, 24), tolerance = 1e-12)
  expect_identical(out$event, as.numeric(expected_time <= 24))
})

test_that("pwe utilities validate finite non-negative hazard rates", {
  expect_error(
    pwe_impute(time = 5, hazard = -0.01, cutpoints = NULL),
    "finite non-negative"
  )
  expect_error(
    pwe_sim(n = 2, hazard = Inf, cutpoints = NULL, maxtime = 5),
    "finite non-negative"
  )
  expect_error(
    pwe_impute(time = 5, hazard = NaN, cutpoints = NULL),
    "finite non-negative"
  )
  expect_error(
    ppwe(matrix(-0.01, ncol = 1), end_of_study = 5, cutpoints = NULL),
    "finite non-negative"
  )
})

test_that("pwe utilities require maxtime for a zero final hazard", {
  expect_error(
    pwe_sim(n = 2, hazard = 0, cutpoints = NULL),
    "final hazard rate is zero"
  )
  expect_error(
    pwe_impute(time = 1, hazard = 0, cutpoints = NULL),
    "final hazard rate is zero"
  )

  out <- pwe_sim(n = 2, hazard = 0, cutpoints = NULL, maxtime = 5)
  expect_equal(out$time, c(5, 5))
  expect_equal(out$event, c(0, 0))

  imp <- pwe_impute(time = c(1, 2), hazard = 0, cutpoints = NULL, maxtime = 5)
  expect_equal(imp$time, c(5, 5))
  expect_equal(imp$event, c(0, 0))

  expect_no_error(
    pwe_sim(n = 2, hazard = c(0, 0.1), cutpoints = 1)
  )
  expect_no_error(
    pwe_sim(n = 2, hazard = c(0.1, 0), cutpoints = 1, maxtime = 5)
  )
})

test_that("pwe_impute errors on negative time", {
  expect_error(
    pwe_impute(time = -1, hazard = 0.01, cutpoints = NULL),
    "finite non-negative"
  )
})

test_that("conditional PWE event probabilities match the survival formula", {
  hazard <- c(0.02, 0.08, 0.01)
  cutpoints <- c(5, 12)
  time <- c(0, 1, 5, 7, 12, 15, 24)
  end_of_study <- 24
  interval_starts <- c(0, cutpoints)

  survival_at_time <- 1 -
    PWEALL::pwe(
      t = time,
      rate = hazard,
      tchange = interval_starts
    )$dist
  survival_at_endpoint <- 1 -
    PWEALL::pwe(
      t = end_of_study,
      rate = hazard,
      tchange = interval_starts
    )$dist
  expected <- (survival_at_time - survival_at_endpoint) / survival_at_time

  expect_equal(
    goldilocks:::pwe_cond_event_prob(
      time = time,
      hazard = hazard,
      end_of_study = end_of_study,
      cutpoints = cutpoints
    ),
    expected,
    tolerance = 1e-12
  )
})

test_that("conditional PWE event probabilities remain stable in the tail", {
  out <- goldilocks:::pwe_cond_event_prob(
    time = 40,
    hazard = 1,
    end_of_study = 41
  )

  expect_equal(out, 1 - exp(-1), tolerance = 1e-12)
})


# --- ppwe ---

test_that("endpoint interval widths span the fixed analysis horizon", {
  expect_identical(endpoint_interval_widths(NULL, 36), 36)
  expect_identical(
    endpoint_interval_widths(c(6, 12), 36),
    c(6, 6, 24)
  )
})

test_that("ppwe returns probabilities in (0, 1)", {
  haz_matrix <- matrix(c(0.01, 0.02, 0.015, 0.025), ncol = 2)
  out <- ppwe(hazard = haz_matrix, end_of_study = 36, cutpoints = 12)
  expect_length(out, nrow(haz_matrix))
  expect_true(all(out > 0 & out < 1))
})

test_that("stable hazard-probability transforms retain boundary precision", {
  cumulative_hazard <- c(0, 1e-20, .Machine$double.eps, 1, 1000, Inf, NA)
  probability <- cum_haz_to_prob(cumulative_hazard)

  expect_identical(probability[1], 0)
  expect_equal(probability[2], 1e-20, tolerance = 1e-35)
  expect_identical(probability[5], 1)
  expect_identical(probability[6], 1)
  expect_true(is.na(probability[7]))

  input_probability <- c(0, 1e-20, .Machine$double.eps, 0.5, 1, NA)
  recovered_hazard <- prob_to_cum_haz(input_probability)
  expect_identical(recovered_hazard[1], 0)
  expect_equal(recovered_hazard[2], 1e-20, tolerance = 1e-35)
  expect_equal(recovered_hazard[4], log(2), tolerance = 1e-15)
  expect_identical(recovered_hazard[5], Inf)
  expect_true(is.na(recovered_hazard[6]))
})

test_that("ppwe handles zero and infinite cumulative-hazard boundaries", {
  expect_identical(ppwe(matrix(0), end_of_study = 1), 0)
  expect_no_warning(
    saturated <- ppwe(matrix(.Machine$double.xmax), end_of_study = 2)
  )
  expect_identical(saturated, 1)
})

test_that("exported conversions are stable and round trip near zero", {
  probability <- 1e-20
  hazard <- prob_to_haz(probability, endtime = 1)
  recovered <- ppwe(matrix(hazard, nrow = 1), end_of_study = 1)

  expect_equal(hazard, probability, tolerance = 1e-35)
  expect_equal(recovered, probability, tolerance = 1e-35)
  expect_gt(recovered, 0)
})

test_that("ppwe matches PWEALL after the final cutpoint", {
  haz_matrix <- matrix(
    c(
      0.01,
      0.02,
      0.03,
      0.02,
      0.03,
      0.04
    ),
    ncol = 3,
    byrow = TRUE
  )
  cutpoints <- c(6, 12)

  for (end_of_study in c(12.5, 24, 36)) {
    expected <- apply(
      haz_matrix,
      1,
      function(hazard) {
        PWEALL::pwe(
          t = end_of_study,
          rate = hazard,
          tchange = c(0, cutpoints)
        )$dist
      }
    )

    expect_equal(
      ppwe(
        hazard = haz_matrix,
        end_of_study = end_of_study,
        cutpoints = cutpoints
      ),
      expected,
      tolerance = 1e-12
    )
  }
})

test_that("ppwe errors on mismatched hazard columns and cutpoints", {
  haz_matrix <- matrix(c(0.01, 0.02), ncol = 1)
  expect_error(
    ppwe(hazard = haz_matrix, end_of_study = 36, cutpoints = 12),
    "one greater"
  )
})

test_that("piecewise helpers validate cutpoints and endpoint time", {
  expect_error(
    pwe_sim(n = 2, hazard = 0.01, cutpoints = NA_real_),
    "finite positive"
  )
  expect_error(
    pwe_sim(n = 2, hazard = c(0.01, 0.02, 0.03), cutpoints = c(6, 6)),
    "strictly increasing"
  )
  expect_error(
    ppwe(matrix(0.01, ncol = 1), end_of_study = Inf, cutpoints = NULL),
    "end_of_study"
  )
  expect_error(
    ppwe(matrix(c(0.01, 0.02), ncol = 2), end_of_study = 0, cutpoints = 12),
    "end_of_study"
  )
  expect_error(
    ppwe(matrix(c(0.01, 0.02), ncol = 2), end_of_study = 12, cutpoints = 12),
    "greater than the last cutpoint"
  )
})

test_that("exported PWE utilities reject empty and malformed vectors", {
  invalid_hazards <- list(
    matrix(numeric(), nrow = 0, ncol = 1),
    matrix(NA_real_, nrow = 1),
    matrix(NaN, nrow = 1),
    matrix(Inf, nrow = 1),
    matrix(-1, nrow = 1)
  )
  for (hazard in invalid_hazards) {
    expect_error(
      ppwe(hazard, end_of_study = 1),
      "'hazard'.*non-empty matrix of finite non-negative hazard rates"
    )
  }

  invalid_probabilities <- list(
    numeric(),
    NA_real_,
    NaN,
    Inf,
    -0.1,
    1,
    matrix(0.1, nrow = 1)
  )
  for (probs in invalid_probabilities) {
    expect_error(prob_to_haz(probs, endtime = 1), "'probs'")
  }
})
