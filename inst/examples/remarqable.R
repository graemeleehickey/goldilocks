# reMARQable-inspired design: efficacy only, with complete final follow-up.
# Author: Graeme L. Hickey
# Source: protocol version 5.2, Sections 11.3-11.6. See the vignette for
# assumptions, particularly the generating model and the boundary at n = 300.

remarqable_design <- function() {
  list(
    N_total = 500L, interim_look = seq(250L, 450L, 50L),
    blanking = 13, end_of_study = 39, cutpoints = c(2, 8),
    prior_surv = rbind(shape = c(26, 3, 7) / 5,
                      rate = c(160.8, 416.8, 1652.4) / 5),
    prior_bin = c(1, 1), h0 = 0.15, prob_ha = 0.980,
    Sn = c(0.95, 0.95, 0.90, 0.90, 0.90), Fn = rep(0.05, 5),
    early_delay = 16, Qn = 0.99, enrollment_rate = 5,
    hazard_shape = "prior", block = 2L
  )
}

remarqable_hazard <- function(efficacy, design = remarqable_design()) {
  stopifnot(length(efficacy) == 1L, is.finite(efficacy),
            efficacy > 0, efficacy < 1,
            design$hazard_shape %in% c("prior", "constant"))
  shape <- if (design$hazard_shape == "prior") {
    design$prior_surv[1, ] / design$prior_surv[2, ]
  } else rep(1, length(design$cutpoints) + 1L)
  widths <- diff(c(0, design$cutpoints, design$end_of_study))
  shape * (-log(efficacy) / sum(shape * widths))
}

remarqable_generate <- function(efficacy_treatment, efficacy_control, design) {
  enrollment <- goldilocks::enrollment(design$enrollment_rate, design$N_total)
  treatment <- goldilocks::randomization(design$N_total, design$block)
  event_time <- numeric(design$N_total)
  for (arm in 0:1) {
    efficacy <- if (arm == 1L) efficacy_treatment else efficacy_control
    event_time[treatment == arm] <- goldilocks::pwe_sim(
      sum(treatment == arm), remarqable_hazard(efficacy, design), design$cutpoints
    )$time
  }
  data.frame(id = seq_len(design$N_total), treatment = treatment,
             enrollment = enrollment, event_time = event_time)
}

remarqable_cut <- function(data, n, delay = 0, design = remarqable_design()) {
  stopifnot(n >= 2L, n <= nrow(data), n == as.integer(n), delay >= 0)
  data <- data[seq_len(n), , drop = FALSE]
  calendar <- data$enrollment[n] + delay
  # No efficacy exposure accumulates during the assumed blanking period.
  available <- pmin(design$end_of_study,
                    pmax(0, calendar - data$enrollment - design$blanking))
  out <- data.frame(id = data$id, treatment = data$treatment,
                    time = pmin(data$event_time, available),
                    event = as.integer(data$event_time <= available))
  attr(out, "calendar_week") <- calendar
  out
}

remarqable_posterior <- function(data, design = remarqable_design()) {
  lower <- c(0, design$cutpoints)
  upper <- c(design$cutpoints, design$end_of_study)
  events <- exposure <- numeric(length(lower))
  for (j in seq_along(lower)) {
    exposure[j] <- sum(pmax(0, pmin(data$time, upper[j]) - lower[j]))
    events[j] <- sum(data$event == 1L & data$time <= upper[j] &
                       if (j == 1L) data$time >= 0 else data$time > lower[j])
  }
  list(shape = design$prior_surv[1, ] + events,
       rate = design$prior_surv[2, ] + exposure)
}

# Integrate over the control failure risk. The package integrates over treatment;
# these equivalent expressions provide an independent numerical comparison.
remarqable_score <- function(y_t, n_t, y_c, n_c, design = remarqable_design()) {
  a <- design$prior_bin[1]
  b <- design$prior_bin[2]
  stats::integrate(function(p_c) {
    stats::dbeta(p_c, a + y_c, b + n_c - y_c) *
      stats::pbeta(pmin(1, p_c + design$h0), a + y_t, b + n_t - y_t)
  }, 0, 1, rel.tol = 1e-9, subdivisions = 200L)$value
}

# At fixed arm sizes, posterior success decreases with treatment failures.
# Store the largest passing count for each possible control count. This avoids
# repeating numerical integration for thousands of predictive completions.
remarqable_boundaries <- function(design = remarqable_design()) {
  sizes <- c(design$interim_look, design$N_total)
  out <- lapply(sizes / 2L, function(n) {
    vapply(0:n, function(y_c) {
      lo <- -1L
      hi <- n + 1L
      while (hi - lo > 1L) {
        mid <- as.integer(floor((hi + lo) / 2))
        if (remarqable_score(mid, n, y_c, n, design) > design$prob_ha) {
          lo <- mid
        } else hi <- mid
      }
      lo
    }, integer(1))
  })
  names(out) <- as.character(sizes)
  out
}

remarqable_counts <- function(data, N_impute, n_future, design) {
  post <- remarqable_posterior(data, design)
  hazards <- vapply(seq_along(post$shape), function(j) {
    stats::rgamma(N_impute, post$shape[j], rate = post$rate[j])
  }, numeric(N_impute))
  hazards <- matrix(hazards, nrow = N_impute)
  lower <- c(0, design$cutpoints)
  upper <- c(design$cutpoints, design$end_of_study)
  full_risk <- -expm1(-drop(hazards %*% (upper - lower)))
  pending <- data$event == 0L & data$time < design$end_of_study
  # One hazard vector per arm and predictive draw, shared by its patients.
  counts <- sum(data$event) + stats::rbinom(
    N_impute, sum(pending & data$time == 0), full_risk
  )
  for (q in data$time[pending & data$time > 0]) {
    remaining <- pmax(0, upper - pmax(q, lower))
    risk <- -expm1(-drop(hazards %*% remaining))
    counts <- counts + stats::rbinom(N_impute, 1L, risk)
  }
  list(current = counts,
       maximum = counts + stats::rbinom(N_impute, n_future, full_risk))
}

remarqable_predict <- function(data, N_impute, boundaries, design,
                               maximum = TRUE) {
  stopifnot(N_impute >= 1L, N_impute == as.integer(N_impute))
  n <- nrow(data)
  stopifnot(n %% 2L == 0L, sum(data$treatment == 1L) == n / 2L)
  future <- if (maximum) (design$N_total - n) / 2L else 0L
  treatment <- remarqable_counts(data[data$treatment == 1L, ], N_impute, future, design)
  control <- remarqable_counts(data[data$treatment == 0L, ], N_impute, future, design)
  current <- mean(treatment$current <= boundaries[[as.character(n)]][control$current + 1L])
  largest <- if (maximum) {
    mean(treatment$maximum <=
           boundaries[[as.character(design$N_total)]][control$maximum + 1L])
  } else NA_real_
  c(current = current, maximum = largest)
}

remarqable_decision <- function(pp, look, design = remarqable_design()) {
  if (pp[1] > design$Sn[look]) return("promising")
  if (pp[2] < design$Fn[look]) return("futile")
  "continue"
}

remarqable_trial <- function(efficacy_treatment, efficacy_control, N_impute,
                             stream, boundaries, design, keep_trace = FALSE) {
  assign(".Random.seed", stream, envir = .GlobalEnv)
  data <- remarqable_generate(efficacy_treatment, efficacy_control, design)
  review_stream <- stream
  for (i in seq_len(length(design$interim_look) + 1L))
    review_stream <- parallel::nextRNGSubStream(review_stream)
  n <- design$N_total
  reason <- "maximum"
  trace <- list()
  for (look in seq_along(design$interim_look)) {
    assign(".Random.seed", parallel::nextRNGSubStream(stream), envir = .GlobalEnv)
    stream <- .Random.seed
    cut <- remarqable_cut(data, design$interim_look[look], design = design)
    pp <- remarqable_predict(cut, N_impute, boundaries, design)
    decision <- remarqable_decision(pp, look, design)
    trace[[look]] <- data.frame(stage = "Enrollment", n = nrow(cut),
      calendar_week = attr(cut, "calendar_week"), pp_current = pp[1],
      pp_maximum = pp[2], decision = decision)
    if (decision != "continue") {
      n <- nrow(cut)
      reason <- decision
      break
    }
  }
  early <- FALSE
  early_pp <- NA_real_
  review_week <- NA_real_
  # Binding futility: no later efficacy claim, even if full follow-up is favorable.
  # Use a fixed substream for the delayed review, independent of the stopping look.
  assign(".Random.seed", review_stream, envir = .GlobalEnv)
  if (reason != "futile" && design$Qn < 1) {
    cut <- remarqable_cut(data, n, design$early_delay, design)
    early_pp <- remarqable_predict(cut, N_impute, boundaries, design, maximum = FALSE)[1]
    early <- early_pp > design$Qn
    review_week <- attr(cut, "calendar_week")
    trace[[length(trace) + 1L]] <- data.frame(stage = "Delayed review", n = n,
      calendar_week = review_week, pp_current = early_pp, pp_maximum = NA_real_,
      decision = if (early) "early success" else "complete follow-up")
  }
  final <- remarqable_cut(data, n, design$blanking + design$end_of_study, design)
  y_t <- sum(final$event[final$treatment == 1L])
  y_c <- sum(final$event[final$treatment == 0L])
  score <- remarqable_score(y_t, n / 2L, y_c, n / 2L, design)
  final_pass <- score > design$prob_ha
  success <- reason != "futile" && (early || final_pass)
  decision_week <- if (reason == "futile") data$enrollment[n] else
    if (early) review_week else attr(final, "calendar_week")
  result <- data.frame(n = n, reason = reason, early_pp = early_pp,
    early_success = early, final_probability = score, final_pass = final_pass,
    success = success, accrual_week = data$enrollment[n],
    decision_week = decision_week, followup_week = attr(final, "calendar_week"))
  if (keep_trace) return(list(result = result, trace = do.call(rbind, trace), data = data))
  result
}

remarqable_simulate <- function(efficacy_treatment, efficacy_control = 0.55,
                                N_trials = 1000L, N_impute = 5000L,
                                seed = 1824394L, ncores = 1L,
                                design = remarqable_design()) {
  stopifnot(N_trials >= 2L, N_trials == as.integer(N_trials),
            N_impute >= 1L, N_impute == as.integer(N_impute),
            ncores >= 1L, ncores == as.integer(ncores),
            design$block == 2L, all(c(design$interim_look, design$N_total) %% 2L == 0L))
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  streams <- vector("list", N_trials)
  streams[[1]] <- .Random.seed
  for (i in 2:N_trials) streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
  boundaries <- remarqable_boundaries(design)
  run <- function(i) remarqable_trial(efficacy_treatment, efficacy_control,
                                     N_impute, streams[[i]], boundaries, design)
  trials <- if (ncores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(N_trials), run, mc.cores = ncores, mc.set.seed = FALSE)
  } else lapply(seq_len(N_trials), run)
  if (any(vapply(trials, inherits, logical(1), what = "try-error")))
    stop("reMARQable simulation failed; no failed trials are omitted")
  trials <- do.call(rbind, trials)
  rownames(trials) <- NULL
  trials$trial <- seq_len(N_trials)
  list(trials = trials, settings = list(efficacy_treatment = efficacy_treatment,
    efficacy_control = efficacy_control, N_trials = N_trials, N_impute = N_impute,
    seed = seed, ncores = ncores, rng = "L'Ecuyer-CMRG: trial streams, look substreams",
    design = design))
}

remarqable_summary <- function(simulation) {
  d <- simulation$trials
  p <- mean(d$success)
  ci <- stats::binom.test(sum(d$success), nrow(d))$conf.int
  data.frame(efficacy_treatment = simulation$settings$efficacy_treatment,
    efficacy_control = simulation$settings$efficacy_control, trials = nrow(d),
    success = p, mcse = sqrt(p * (1 - p) / nrow(d)), lower = ci[1], upper = ci[2],
    mean_n = mean(d$n), mean_n_mcse = stats::sd(d$n) / sqrt(nrow(d)),
    promising = mean(d$reason == "promising"), futile = mean(d$reason == "futile"),
    maximum = mean(d$reason == "maximum"), early = mean(d$early_success),
    early_not_confirmed = mean(d$early_success & !d$final_pass),
    mean_decision_week = mean(d$decision_week), mean_followup_week = mean(d$followup_week))
}
