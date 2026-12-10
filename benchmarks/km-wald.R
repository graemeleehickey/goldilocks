# Run from the package root. Outputs retain settings, seeds, failures, and results.
# Rscript benchmarks/km-wald.R 20000 5000 4 benchmarks/km-wald
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
n_fixed <- if (length(args) >= 1) as.integer(args[1]) else 20000L
n_adaptive <- if (length(args) >= 2) as.integer(args[2]) else 5000L
ncores <- if (length(args) >= 3) as.integer(args[3]) else 4L
prefix <- if (length(args) >= 4) args[4] else "benchmarks/km-wald"
stopifnot(n_fixed > 0, n_adaptive > 0, ncores > 0)

scenarios <- expand.grid(
  event_risk = c(.4, .3, .25),
  prop_loss = c(0, .2),
  design = c("fixed", "adaptive"),
  stringsAsFactors = FALSE
)
# Sparse boundary cases deliberately assess calculation failures as well as size.
scenarios$N_total <- 200L
scenarios$h0 <- .4
scenarios <- rbind(
  scenarios,
  data.frame(
    event_risk = .05,
    prop_loss = c(0, .2),
    design = "fixed_sparse",
    N_total = 20L,
    h0 = .05
  )
)

summary_rows <- results <- settings <- list()
for (i in seq_len(nrow(scenarios))) {
  s <- scenarios[i, ]
  adaptive <- s$design == "adaptive"
  config <- list(
    hazard_control = NULL,
    hazard_treatment = prob_to_haz(s$event_risk, endtime = 12),
    N_total = s$N_total,
    lambda = 8,
    end_of_study = 12,
    cutpoints = NULL,
    generation_cutpoints = NULL,
    interim_look = if (adaptive) c(100, 150) else NULL,
    prop_loss = s$prop_loss,
    method = "km-wald",
    h0 = s$h0,
    alternative = "less",
    prob_ha = .975,
    Fn = .05,
    Sn = .95,
    Qn = 1,
    prior_surv = c(.1, .1),
    prior_surv_final = c(.1, .1),
    imputed_final = FALSE,
    N_impute = 100L,
    N_mcmc = NULL,
    N_trials = if (adaptive) n_adaptive else n_fixed,
    seed = 14100L + i,
    backend = if (ncores == 1L) "sequential" else "psock",
    ncores = ncores
  )
  warnings <- character()
  elapsed <- system.time(
    result <- withCallingHandlers(
      do.call(sim_trials, config),
      warning = function(w) {
        warnings <<- unique(c(warnings, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    )
  )[["elapsed"]]
  success <- result$sims$trial_success
  n <- length(success)
  rate <- mean(success)
  ci <- binom.test(sum(success), n)$conf.int
  failure_ci <- binom.test(nrow(result$failures), config$N_trials)$conf.int

  # Independent exact enumeration checks the finite-sample Wald approximation
  # when there is no censoring. Endpoints x = 0 and x = n are non-estimable.
  exact_rate <- exact_failure <- NA_real_
  if (!adaptive && s$prop_loss == 0) {
    x <- seq_len(s$N_total - 1L)
    p <- x / s$N_total
    reject <- pnorm((p - s$h0) / sqrt(p * (1 - p) / s$N_total)) < .025
    mass <- dbinom(x, s$N_total, s$event_risk)
    exact_rate <- sum(mass[reject]) / sum(mass)
    exact_failure <- sum(dbinom(c(0, s$N_total), s$N_total, s$event_risk))
  }
  summary_rows[[i]] <- cbind(
    s,
    data.frame(
      seed = config$seed,
      requested = config$N_trials,
      evaluable = n,
      failures = nrow(result$failures),
      failure_lower = failure_ci[1],
      failure_upper = failure_ci[2],
      successes = sum(success),
      success_probability = rate,
      mcse = sqrt(rate * (1 - rate) / n),
      lower = ci[1],
      upper = ci[2],
      mean_N = mean(result$sims$N_enrolled),
      mean_N_mcse = sd(result$sims$N_enrolled) / sqrt(n),
      stop_expected_success = mean(result$sims$stop_expected_success),
      stop_futility = mean(result$sims$stop_futility),
      exact_success_probability = exact_rate,
      exact_failure_probability = exact_failure,
      elapsed_seconds = elapsed
    )
  )
  settings[[i]] <- config
  results[[i]] <- list(
    sims = result$sims,
    failures = result$failures,
    warnings = warnings,
    calculation_failures = result$calculation_failures,
    arguments = attr(result, "arguments"),
    rng = attr(result, "rng")
  )
  summary <- do.call(rbind, summary_rows)
  write.csv(summary, paste0(prefix, "-results.csv"), row.names = FALSE)
  saveRDS(
    list(
      summary = summary,
      settings = settings,
      results = results,
      session_info = sessionInfo(),
      package_versions = sapply(
        c("goldilocks", "survival", "pkgload", "Rcpp"),
        function(p) as.character(packageVersion(p))
      ),
      source_md5 = tools::md5sum(c(
        list.files("R", full.names = TRUE),
        "DESCRIPTION"
      )),
      source_commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE)
    ),
    paste0(prefix, "-results.rds")
  )
  cat(sprintf(
    "%s, risk %.2f, dropout %.2f: %d/%d successes; %d failures; %.1f s\n",
    s$design,
    s$event_risk,
    s$prop_loss,
    sum(success),
    n,
    nrow(result$failures),
    elapsed
  ))
}
