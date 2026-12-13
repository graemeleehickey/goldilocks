test_that("reMARQable failure hazards preserve the specified 12-month efficacy", {
  prior_mean <- c(26, 3, 7) / c(160.8, 416.8, 1652.4)
  width <- c(2, 6, 31)
  patterns <- rbind(prior_mean / sum(prior_mean * width), rep(1 / 39, 3))
  for (efficacy in c(0.35, 0.40, 0.55, 0.65)) {
    hazard <- cbind(0, -log(efficacy) * patterns)
    risk <- ppwe(hazard, end_of_study = 52, cutpoints = c(13, 15, 21))
    expect_equal(1 - risk, rep(efficacy, 2), ignore_attr = TRUE)
  }
})

test_that("reMARQable counts patients in blanking without adding efficacy exposure", {
  shape <- c(26, 3, 7) / 5
  rate <- c(160.8, 416.8, 1652.4) / 5
  r <- shape / rate
  hazard <- c(0, -log(0.55) * r / sum(r * c(2, 6, 31)))
  cuts <- c(13, 15, 21)

  # Recreate the patient data for an independent calculation at the first look.
  set.seed(1824396)
  data <- sim_trial_data(
    hazard_treatment = hazard, hazard_control = hazard, generation_cutpoints = cuts,
    N_total = 500, lambda = 5, end_of_study = 52
  )
  expect_true(all(data$time > 13))
  set.seed(1824396)
  trial <- sim_trial(
    hazard_treatment = hazard, hazard_control = hazard, cutpoints = cuts,
    N_total = 500, lambda = 5, end_of_study = 52, interim_look = 250,
    prior_surv = cbind(c(1, 1e12), rbind(shape, rate)),
    method = "bayes-bin", alternative = "less", h0 = 0.15,
    bin_method = "quadrature", prob_ha = 0.980, N_impute = 50,
    Sn = 0.95, Fn = 0.05, Qn = 1, return_trace = TRUE
  )
  enrolled <- data[1:250, ]
  followup <- enrolled$enrollment[250] - enrolled$enrollment
  expect_true(any(followup < 13) && any(followup > 13))
  expect_equal(trial$trace$N_enrolled, 250)
  expect_equal(trial$trace$N_pending, sum(followup < enrolled$time))

  post <- trial$posterior_diagnostics
  blanking <- post$interval == 1
  expect_true(all(post$observed_events[blanking] == 0))
  expect_true(all(post$posterior_mean_hazard[blanking] <= 1e-12))
  exposure <- pmax(0, pmin(followup, enrolled$time) - 13)
  expect_equal(sum(post$observed_exposure[!blanking]), sum(exposure))

  # Integrate over the control failure risk in the selected cohort.
  final <- data[seq_len(trial$summary$N_enrolled), ]
  y <- sum(final$event[final$treatment == 0])
  x <- sum(final$event[final$treatment == 1])
  n <- nrow(final) / 2
  probability <- integrate(function(p) {
    dbeta(p, y + 1, n - y + 1) * pbeta(p + 0.15, x + 1, n - x + 1)
  }, 0, 1, rel.tol = 1e-10)$value
  expect_equal(trial$summary$post_prob_ha, probability, tolerance = 1e-6)
  expect_false(as.logical(trial$summary$stop_immediate_success))
})
