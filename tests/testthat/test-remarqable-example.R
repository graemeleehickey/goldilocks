source(system.file("examples", "remarqable.R", package = "goldilocks"), local = TRUE)

test_that("reMARQable event generators have the requested endpoint probabilities", {
  design <- remarqable_design()
  for (shape in c("prior", "constant")) {
    design$hazard_shape <- shape
    for (efficacy in c(.35, .40, .55, .65)) {
      hazard <- remarqable_hazard(efficacy, design)
      expect_equal(exp(-sum(hazard * c(2, 6, 31))), efficacy)
      expect_equal(1 - ppwe(matrix(hazard, nrow = 1), 39, c(2, 8)), efficacy)
    }
  }
})

test_that("reMARQable calendar cuts exclude blanking and preserve later outcomes", {
  data <- data.frame(id = 1:6, treatment = rep(0:1, 3),
    enrollment = c(0, 1, 2, 20, 25, 30), event_time = c(2, 8, 39, 1, 4, 50))
  first <- remarqable_cut(data, 6)
  expect_equal(first$time, c(2, 8, 15, 0, 0, 0))
  expect_equal(first$event, c(1, 1, 0, 0, 0, 0))
  review <- remarqable_cut(data, 6, delay = 16)
  expect_equal(attr(review, "calendar_week"), 46)
  expect_equal(review$time, c(2, 8, 31, 1, 4, 3))
  expect_equal(review$event, c(1, 1, 0, 1, 1, 0))
  final <- remarqable_cut(data, 6, delay = 52)
  expect_equal(final$event, c(1, 1, 1, 1, 1, 0))
  expect_equal(final$time, c(2, 8, 39, 1, 4, 39))
  expect_equal(attr(final, "calendar_week"), 82)
  post <- remarqable_posterior(data.frame(time = c(0, 2, 8, 39), event = c(0, 1, 1, 1)))
  expect_equal(unname(post$shape), c(26, 3, 7) / 5 + 1)
  expect_equal(unname(post$rate), c(160.8, 416.8, 1652.4) / 5 + c(6, 12, 31))
})

test_that("reMARQable binary probabilities agree with package quadrature", {
  for (n in c(20L, 125L, 250L)) {
    for (pair in list(c(0, 0), c(n, n), c(round(.6*n), round(.45*n)),
                     c(round(.45*n), round(.45*n)))) {
      actual <- remarqable_score(pair[1], n, pair[2], n)
      expected <- analyse_bayes_bin_from_counts(pair[2], n, pair[1], n,
        single_arm = FALSE, alternative = "less", h0 = .15,
        prior_bin = c(1, 1), bin_method = "quadrature", N_mcmc = 1)$success
      expect_equal(actual, expected, tolerance = 1e-6)
    }
  }
  design <- remarqable_design()
  design$h0 <- 0
  expect_equal(remarqable_score(10, 20, 10, 20, design), .5)
})

test_that("reMARQable stored count boundaries classify complete data correctly", {
  design <- remarqable_design()
  design$N_total <- 40L
  design$interim_look <- c(10L, 20L, 30L)
  boundaries <- remarqable_boundaries(design)
  for (size in names(boundaries)) {
    n <- as.integer(size) / 2L
    for (y_c in 0:n) {
      limit <- boundaries[[size]][y_c + 1L]
      if (limit >= 0L) expect_gt(remarqable_score(limit, n, y_c, n, design), .980)
      if (limit < n) expect_lte(remarqable_score(limit + 1L, n, y_c, n, design), .980)
    }
  }
})

test_that("reMARQable predictive counts match package calculations", {
  design <- remarqable_design()
  design$blanking <- 0
  design$N_total <- 80L
  design$interim_look <- c(40L, 60L)
  set.seed(534)
  full <- remarqable_generate(.48, .55, design)
  cut <- remarqable_cut(full, 60, design = design)
  external <- cut
  external$enrollment <- full$enrollment[seq_len(60)]
  external$status <- ifelse(cut$event == 1L, "event",
                            ifelse(cut$time == 39, "complete", "pending"))
  B <- 20000L
  set.seed(454)
  actual <- remarqable_predict(cut, B, remarqable_boundaries(design), design)
  reference <- evaluate_interim(external, attr(cut, "calendar_week"), 1,
    N_total = 80, end_of_study = 39, cutpoints = c(2, 8),
    prior_surv = design$prior_surv, prior_bin = c(1, 1),
    method = "bayes-bin", alternative = "less", h0 = .15,
    bin_method = "quadrature", binary_imputation = "bernoulli",
    prob_ha = .980, Sn = .95, Fn = .05, Qn = 1, N_impute = B, seed = 655)
  expected <- reference$probabilities$probability
  se <- sqrt((actual * (1 - actual) + expected * (1 - expected)) / B)
  expect_true(all(abs(actual - expected) < 5 * se + 1 / B))
})

test_that("reMARQable uses strict boundaries, delayed success, and binding futility", {
  expect_equal(remarqable_decision(c(.95, .05), 1), "continue")
  expect_equal(remarqable_decision(c(.96, .01), 1), "promising")
  expect_equal(remarqable_decision(c(.95, .04), 1), "futile")
  design <- remarqable_design()
  controlled <- new.env(parent = environment(remarqable_trial))
  controlled$remarqable_predict <- function(...) c(current = 1, maximum = 1)
  controlled$remarqable_score <- function(...) 0
  trial <- remarqable_trial
  environment(trial) <- controlled
  local({
    old_kind <- RNGkind()
    on.exit(do.call(RNGkind, as.list(old_kind)))
    RNGkind("L'Ecuyer-CMRG")
    set.seed(78)
    out <- trial(.55, .55, 10, .Random.seed, NULL, design, keep_trace = TRUE)
    expect_true(out$result$success)
    expect_true(out$result$early_success)
    expect_false(out$result$final_pass)
    expect_equal(out$result$decision_week - out$result$accrual_week, 16)
    expect_equal(out$result$followup_week - out$result$accrual_week, 52)
    expect_equal(out$trace$stage, c("Enrollment", "Delayed review"))
    controlled$remarqable_predict <- function(...) c(current = .99, maximum = 1)
    out <- trial(.55, .55, 10, .Random.seed, NULL, design)
    expect_false(out$early_success)
    controlled$remarqable_predict <- function(...) c(current = 0, maximum = 0)
    controlled$remarqable_score <- function(...) 1
    out <- trial(.55, .55, 10, .Random.seed, NULL, design)
    expect_false(out$success)
    expect_true(out$final_pass)
    expect_true(is.na(out$early_pp))
    expect_equal(out$decision_week, out$accrual_week)
  })
})

test_that("reMARQable simulation preserves seeds and reproduces across workers", {
  design <- remarqable_design()
  design$N_total <- 40L
  design$interim_look <- c(20L, 30L)
  design$Sn <- c(.95, .90)
  design$Fn <- c(.05, .05)
  set.seed(67)
  before <- .Random.seed
  one <- remarqable_simulate(.55, N_trials = 4, N_impute = 50, seed = 56, design = design)
  expect_identical(.Random.seed, before)
  two <- remarqable_simulate(.55, N_trials = 4, N_impute = 50, seed = 56,
                            ncores = 2, design = design)
  expect_identical(one$trials, two$trials)
  expect_identical(.Random.seed, before)
})
