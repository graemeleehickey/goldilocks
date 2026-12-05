# inspIRE: effectiveness only, without dropout or a separate early-success analysis.
# Author: Graeme L. Hickey
# Source: Wave II SAP, version 1.0 (20 January 2022), Appendix I.
# All times are in weeks. See the vignette for assumptions and references.

inspire_design <- function() {
  list(
    N_total = 330L, interim_look = c(180L, 255L),
    blanking = 13, end_of_study = 39, cutpoints = c(2, 8),
    hazard_ratio = c(38.06, 1.71, 1),
    prior_surv = c(shape = 0.1, rate = 0.1), prior_bin = c(1, 1),
    h0 = 0.50, prob_ha = 0.9775, Sn = c(0.90, 0.90), Fn = c(0.025, 0.025),
    weeks_per_month = 52 / 12,
    accrual = c(7.5, 10.5, 13.5, 7.5, 15, 18, 24, rep(30, 7), 24)
  )
}

inspire_hazard <- function(effectiveness, design = inspire_design()) {
  stopifnot(length(effectiveness) == 1L, is.finite(effectiveness),
            effectiveness > 0, effectiveness < 1)
  widths <- diff(c(0, design$cutpoints, design$end_of_study))
  design$hazard_ratio * (-log(effectiveness) / sum(design$hazard_ratio * widths))
}

inspire_generate <- function(effectiveness, design = inspire_design()) {
  enrollment <- goldilocks::enrollment(
    lambda = design$accrual / design$weeks_per_month,
    N_total = design$N_total,
    lambda_time = seq_len(length(design$accrual) - 1L) * design$weeks_per_month
  )
  event_time <- goldilocks::pwe_sim(
    design$N_total, inspire_hazard(effectiveness, design), design$cutpoints
  )$time
  data.frame(id = seq_len(design$N_total), enrollment = enrollment,
             event_time = event_time)
}

inspire_cut <- function(data, n, final = FALSE, design = inspire_design()) {
  stopifnot(n >= 1L, n <= nrow(data), n == as.integer(n))
  data <- data[seq_len(n), , drop = FALSE]
  data_cut <- data$enrollment[n] +
    if (final) design$blanking + design$end_of_study else 0
  # Enrollment triggers the look; only post-blanking time enters the model.
  available <- pmin(design$end_of_study,
                    pmax(0, data_cut - data$enrollment - design$blanking))
  out <- data.frame(id = data$id, time = pmin(data$event_time, available),
                     event = as.integer(data$event_time <= available))
  attr(out, "data_cut") <- data_cut
  out
}

inspire_posterior <- function(data, design = inspire_design()) {
  lower <- c(0, design$cutpoints)
  upper <- c(design$cutpoints, design$end_of_study)
  exposure <- vapply(seq_along(lower), function(j) {
    sum(pmax(0, pmin(data$time, upper[j]) - lower[j]))
  }, numeric(1))
  events <- vapply(seq_along(lower), function(j) {
    sum(data$event == 1L & data$time <= upper[j] &
          if (j == 1L) data$time >= 0 else data$time > lower[j])
  }, numeric(1))
  list(shape = design$prior_surv[1] + events,
       rate = design$prior_surv[2] + exposure)
}

inspire_score <- function(events, n, design = inspire_design()) {
  stats::pbeta(design$h0, design$prior_bin[1] + events,
               design$prior_bin[2] + n - events)
}

inspire_predict <- function(data, N_impute, design = inspire_design()) {
  stopifnot(N_impute >= 1L, N_impute == as.integer(N_impute),
            nrow(data) <= design$N_total)
  posterior <- inspire_posterior(data, design)
  hazards <- vapply(seq_along(posterior$shape), function(j) {
    stats::rgamma(N_impute, posterior$shape[j], rate = posterior$rate[j])
  }, numeric(N_impute))
  hazards <- matrix(hazards, nrow = N_impute)
  lower <- c(0, design$cutpoints)
  upper <- c(design$cutpoints, design$end_of_study)
  full_risk <- -expm1(-drop(hazards %*% (upper - lower)))
  pending <- data$event == 0L & data$time < design$end_of_study
  # Within a completed trial, every patient shares the same hazard draw.
  counts <- sum(data$event) + stats::rbinom(
    N_impute, sum(pending & data$time == 0), full_risk
  )
  for (q in data$time[pending & data$time > 0]) {
    remaining <- pmax(0, upper - pmax(q, lower))
    risk <- -expm1(-drop(hazards %*% remaining))
    counts <- counts + stats::rbinom(N_impute, 1L, risk)
  }
  future <- stats::rbinom(N_impute, design$N_total - nrow(data), full_risk)
  c(current = mean(inspire_score(counts, nrow(data), design) > design$prob_ha),
    maximum = mean(inspire_score(counts + future, design$N_total, design) >
                     design$prob_ha))
}

inspire_decision <- function(probabilities, look, design = inspire_design()) {
  if (probabilities[1] > design$Sn[look]) return("promising")
  if (probabilities[2] < design$Fn[look]) return("futile")
  "continue"
}

inspire_trial <- function(
  effectiveness, N_impute, stream, design = inspire_design(), keep_trace = FALSE
) {
  assign(".Random.seed", stream, envir = .GlobalEnv)
  data <- inspire_generate(effectiveness, design)
  reason <- "maximum"
  n <- design$N_total
  trace <- vector("list", length(design$interim_look))
  for (look in seq_along(design$interim_look)) {
    stream <- parallel::nextRNGSubStream(stream)
    assign(".Random.seed", stream, envir = .GlobalEnv)
    cut <- inspire_cut(data, design$interim_look[look], design = design)
    pp <- inspire_predict(cut, N_impute, design)
    decision <- inspire_decision(pp, look, design)
    trace[[look]] <- data.frame(n = nrow(cut), calendar_week = attr(cut, "data_cut"),
                               pp_current = pp[1], pp_maximum = pp[2],
                               decision = decision)
    if (decision != "continue") {
      reason <- decision
      n <- nrow(cut)
      break
    }
  }
  # Both interim rules stop enrollment. Final inference uses complete follow-up,
  # including after a futile enrollment stop; there is no early-success claim.
  final <- inspire_cut(data, n, final = TRUE, design = design)
  score <- inspire_score(sum(final$event), n, design)
  result <- data.frame(n = n, reason = reason, events = sum(final$event),
                       post_prob = score, success = score > design$prob_ha,
                       analysis_week = attr(final, "data_cut"))
  if (keep_trace) {
    return(list(result = result, trace = do.call(rbind, trace), data = data))
  }
  result
}

inspire_simulate <- function(
  effectiveness, N_trials, N_impute = 5000L, seed = 20261205L,
  ncores = 1L, design = inspire_design()
) {
  stopifnot(N_trials >= 2L, N_trials == as.integer(N_trials),
            N_impute >= 1L, N_impute == as.integer(N_impute),
            ncores >= 1L, ncores == as.integer(ncores))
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
  run <- function(i) inspire_trial(effectiveness, N_impute, streams[[i]], design)
  trials <- if (ncores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(N_trials), run, mc.cores = ncores, mc.set.seed = FALSE)
  } else lapply(seq_len(N_trials), run)
  if (any(vapply(trials, inherits, logical(1), what = "try-error"))) {
    stop("inspIRE simulation failed; no failed trials are omitted")
  }
  trials <- do.call(rbind, trials)
  rownames(trials) <- NULL
  trials$trial <- seq_len(N_trials)
  list(trials = trials,
       settings = list(effectiveness = effectiveness, N_trials = N_trials,
                       N_impute = N_impute, seed = seed, ncores = ncores,
                       rng = "L'Ecuyer-CMRG: trial streams, look substreams",
                       design = design))
}

inspire_summary <- function(simulation) {
  d <- simulation$trials
  p <- mean(d$success)
  ci <- stats::binom.test(sum(d$success), nrow(d))$conf.int
  data.frame(effectiveness = simulation$settings$effectiveness,
             N_trials = nrow(d), rejection = p,
             mcse = sqrt(p * (1 - p) / nrow(d)), lower = ci[1], upper = ci[2],
             mean_n = mean(d$n), mean_n_mcse = stats::sd(d$n) / sqrt(nrow(d)),
             n180 = mean(d$n == 180), n255 = mean(d$n == 255),
             n330 = mean(d$n == 330), stop_futile = mean(d$reason == "futile"),
             futile_then_success = mean(d$reason == "futile" & d$success))
}
