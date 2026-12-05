source(system.file("examples", "inspire.R", package = "goldilocks"), local = TRUE)

test_that("inspIRE hazard calibration recovers every scenario exactly", {
  for (p in c(.50, .60, .65, .70, .99999)) {
    h <- inspire_hazard(p)
    expect_equal(sum(h * c(2, 6, 31)), -log(p))
    expect_equal(1 - ppwe(matrix(h, nrow = 1), 39, c(2, 8)), p)
    expect_equal(h / h[3], c(38.06, 1.71, 1))
  }
})

test_that("inspIRE calendar cuts exclude blanking and unobserved future events", {
  data <- data.frame(id = 1:6, enrollment = c(0, 1, 2, 3, 20, 30),
                     event_time = c(2, 8, 39, 50, 1, .1))
  cut <- inspire_cut(data, 6)
  expect_equal(cut$time, c(2, 8, 15, 14, 0, 0))
  expect_equal(cut$event, c(1L, 1L, 0L, 0L, 0L, 0L))
  changed <- data
  changed$event_time[3:6] <- c(16, 15, 20, 30)
  expect_identical(inspire_cut(changed, 6), cut)
  final <- inspire_cut(data, 6, final = TRUE)
  expect_equal(attr(final, "data_cut"), 82)
  expect_equal(final$time, c(2, 8, 39, 39, 1, .1))
  expect_equal(final$event, c(1L, 1L, 1L, 0L, 1L, 1L))
  # At the instant blanking ends, there is still no post-blanking exposure.
  boundary <- data.frame(id = 1:3, enrollment = c(0, 1, 13),
                         event_time = rep(1, 3))
  expect_equal(inspire_cut(boundary, 3)$time, c(0, 0, 0))
})

test_that("inspIRE posterior uses the correct interval exposure and event boundaries", {
  data <- data.frame(time = c(0, 2, 8, 39, 10), event = c(0, 1, 1, 1, 0))
  post <- inspire_posterior(data)
  expect_equal(unname(post$shape), c(1.1, 1.1, 1.1))
  expect_equal(unname(post$rate), c(8.1, 18.1, 33.1))
})

test_that("inspIRE final Beta probabilities match an independent binomial identity", {
  for (n in c(180, 255, 330)) {
    f <- 0:n
    expect_equal(inspire_score(f, n), pbinom(f, n + 1, .5, lower.tail = FALSE))
    expected <- c(`180` = 104, `255` = 144, `330` = 184)[as.character(n)]
    expect_equal(min((n - f)[inspire_score(f, n) > .9775]), unname(expected))
  }
})

test_that("inspIRE predictions share hazard uncertainty across pending patients", {
  design <- inspire_design()
  design$N_total <- 180L
  # At n=180, at most 76 failures can pass. Both pending patients must survive.
  cut <- data.frame(time = c(rep(1, 76), rep(39, 102), 0, 0),
                    event = c(rep(1L, 76), rep(0L, 104)))
  post <- inspire_posterior(cut, design)
  exact <- prod((post$rate / (post$rate + 2 * c(2, 6, 31)))^post$shape)
  set.seed(512)
  pp <- inspire_predict(cut, 50000, design)
  expect_lt(abs(pp[1] - exact), 5 * sqrt(exact * (1 - exact) / 50000))
  expect_identical(unname(pp[1]), unname(pp[2]))

  # One wholly future patient also integrates over the updated hazard posterior.
  cut <- cut[1:178, ]
  design$N_total <- 179L
  post <- inspire_posterior(cut, design)
  p_event <- 1 - prod((post$rate / (post$rate + c(2, 6, 31)))^post$shape)
  wins <- inspire_score(c(76, 77), 179, design) > design$prob_ha
  exact <- (1 - p_event) * wins[1] + p_event * wins[2]
  set.seed(513)
  pp <- inspire_predict(cut, 50000, design)
  expect_lt(abs(pp[2] - exact), 5 * sqrt(exact * (1 - exact) / 50000) + 1 / 50000)
  expect_equal(unname(pp[1]), as.numeric(inspire_score(76, 178) > .9775))
})

test_that("inspIRE predictions agree with package calculations on the same exposure", {
  set.seed(62)
  data <- inspire_generate(.60)
  design <- inspire_design()
  for (look in 1:2) {
    cut <- inspire_cut(data, design$interim_look[look])
    # A synthetic simultaneous-entry dataset supplies exactly the same observed
    # post-blanking exposure to the general predictor, without altering its clock.
    observed <- transform(cut, treatment = 1L, enrollment = 0,
                          status = ifelse(event == 1L, "event",
                                          ifelse(time == 39, "complete", "pending")))
    reference <- evaluate_interim(
      data = observed, data_cut = 39, look = look, N_total = 330,
      end_of_study = 39, cutpoints = c(2, 8), prior_surv = c(.1, .1),
      prior_bin = c(1, 1), method = "bayes-bin", single_arm = TRUE,
      alternative = "less", h0 = .5, prob_ha = .9775,
      Sn = .9, Fn = .025, Qn = 1, bin_method = "quadrature",
      binary_imputation = "bernoulli", N_impute = 20000, seed = 71 + look
    )$probabilities$probability
    set.seed(81 + look)
    actual <- inspire_predict(cut, 20000)
    se <- sqrt((actual * (1 - actual) + reference * (1 - reference)) / 20000)
    expect_true(all(abs(actual - reference) < 5 * se + 1 / 20000))
  }
})

test_that("inspIRE enrollment stops use strict boundaries and preserve final inference", {
  expect_equal(inspire_decision(c(.90, .025), 1), "continue")
  expect_equal(inspire_decision(c(.901, .01), 1), "promising")
  expect_equal(inspire_decision(c(.90, .024), 2), "futile")
  controlled <- new.env(parent = environment(inspire_trial))
  controlled$inspire_predict <- function(...) c(current = 0, maximum = 0)
  controlled$inspire_trial <- inspire_trial
  environment(controlled$inspire_trial) <- controlled
  simulate <- inspire_simulate
  environment(simulate) <- controlled
  design <- inspire_design()
  design$prob_ha <- 0
  out <- simulate(.65, 2, 10, design = design)$trials
  expect_true(all(out$reason == "futile" & out$n == 180 & out$success))
  expect_true(all(out$analysis_week >= 52))

  # A promising enrollment stop cannot substitute for the final criterion.
  controlled$inspire_predict <- function(...) c(current = 1, maximum = 1)
  design$prob_ha <- 1
  out <- simulate(.65, 2, 10, design = design)$trials
  expect_true(all(out$reason == "promising" & out$n == 180 & !out$success))
  controlled$inspire_predict <- function(...) c(current = .5, maximum = .5)
  out <- simulate(.65, 2, 10, design = design)$trials
  expect_true(all(out$reason == "maximum" & out$n == 330 & !out$success))
})

test_that("inspIRE simulations preserve the RNG and reproduce across worker counts", {
  set.seed(99)
  before <- .Random.seed
  one <- inspire_simulate(.65, 4, 20, seed = 542)
  two <- inspire_simulate(.65, 4, 20, seed = 542, ncores = 2)
  expect_identical(one$trials, two$trials)
  expect_identical(.Random.seed, before)
  expect_true(all(one$trials$n %in% c(180, 255, 330)))
  expect_true(all(one$trials$success == (one$trials$post_prob > .9775)))
})
