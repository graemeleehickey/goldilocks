test_that("inspIRE hazards recover the specified 12-month effectiveness", {
  effectiveness <- c(0.50, 0.60, 0.65, 0.70)
  relative <- c(38.06, 1.71, 1)
  pattern <- c(0, relative / sum(relative * c(2, 6, 31)))
  hazards <- outer(-log(effectiveness), pattern)
  risk <- ppwe(hazards, end_of_study = 52, cutpoints = c(13, 15, 21))
  expect_equal(1 - risk, effectiveness)
})

test_that("inspIRE predictions account for patients still in blanking", {
  # At 180 patients, 104 must be failure-free. Both pending patients must
  # remain failure-free, and neither has contributed post-blanking exposure.
  expect_lt(pbinom(103, 181, 0.50), 0.9775)
  expect_gt(pbinom(104, 181, 0.50), 0.9775)
  observed <- data.frame(
    id = 1:180, treatment = 1, enrollment = c(rep(0, 178), 39, 42),
    time = c(rep(14, 76), rep(52, 102), 13, 10),
    event = c(rep(1, 76), rep(0, 104)),
    status = rep(c("event", "complete", "pending"), c(76, 102, 2))
  )
  draws <- 20000
  result <- evaluate_interim(
    observed, data_cut = 52, look = 1, N_total = 330, single_arm = TRUE,
    end_of_study = 52, cutpoints = c(13, 15, 21),
    prior_surv = cbind(c(1, 1e12), matrix(0.1, 2, 3)),
    method = "bayes-bin", alternative = "less", h0 = 0.50,
    prior_bin = c(1, 1), bin_method = "quadrature", prob_ha = 0.9775,
    Sn = 0.90, Fn = 0.025, Qn = 1, N_impute = draws, seed = 512
  )

  # Integrate the joint survival probability over the shared Gamma hazards.
  weeks <- c(2, 6, 31)
  shape <- 0.1 + c(76, 0, 0)
  rate <- 0.1 + 102 * weeks + c(76, 0, 0)
  exact <- prod((rate / (rate + 2 * weeks))^shape)
  expect_equal(result$trace$N_pending, 2)
  expect_lt(abs(result$decision$ppp_stop_now - exact),
            5 * sqrt(exact * (1 - exact) / draws))
})

test_that("inspIRE enrollment stops before the final beta-binomial test", {
  monthly <- c(7.5, 10.5, 13.5, 7.5, 15, 18, 24, rep(30, 7), 24)
  month <- 52 / 12
  cuts <- c(13, 15, 21)
  relative <- c(38.06, 1.71, 1)
  hazard <- -log(0.60) * c(0, relative / sum(relative * c(2, 6, 31)))

  set.seed(62, kind = "Mersenne-Twister")
  trial <- sim_trial(
    hazard_treatment = hazard, cutpoints = cuts, end_of_study = 52,
    N_total = 330, interim_look = c(180, 255),
    lambda = monthly / month, lambda_time = (1:14) * month,
    prior_surv = cbind(c(1, 1e12), matrix(0.1, 2, 3)),
    method = "bayes-bin", alternative = "less", h0 = 0.50,
    prior_bin = c(1, 1), bin_method = "quadrature", prob_ha = 0.9775,
    Sn = 0.90, Fn = 0.025, Qn = 1, N_impute = 1000, return_trace = TRUE
  )
  expect_equal(trial$trace$decision, c("continue", "stop_expected_success"))
  expect_equal(trial$summary$N_enrolled, 255)
  expect_gt(trial$summary$decision_time, trial$summary$accrual_stop_time)

  # Reconstruct the selected cohort and check the posterior by the binomial identity.
  set.seed(62, kind = "Mersenne-Twister")
  patients <- sim_trial_data(
    hazard_treatment = hazard, generation_cutpoints = cuts, end_of_study = 52,
    N_total = 330, lambda = monthly / month, lambda_time = (1:14) * month
  )
  expect_true(all(patients$time > 13))
  expect_equal(trial$trace$calendar_time, patients$enrollment[c(180, 255)])
  x <- sum(patients$event[1:255] == 0)
  expect_equal(x, 158)
  expect_equal(trial$summary$post_prob_ha, pbinom(x, 256, 0.50))
  expect_true(trial$summary$trial_success)
})
