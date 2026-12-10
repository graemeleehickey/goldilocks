#' Estimate single-arm event risk and Greenwood variance at a fixed endpoint
#'
#' @inheritParams sim_trial
#' @param time Observed event or censoring times.
#' @param event Binary event indicators.
#' @return A list with event-risk `estimate`, `survival`, and `variance`.
#' @noRd
km_event_risk <- function(time, event, end_of_study) {
  validate_endpoint_time(end_of_study, NULL, "end_of_study")
  if (!length(time) && !length(event)) {
    stop(
      "Kaplan-Meier analysis is non-estimable: no observations",
      call. = FALSE
    )
  }
  validate_nonnegative_numeric_vector(time, "time")
  validate_binary_vector(event, "event")
  if (length(time) != length(event)) {
    stop(
      "Kaplan-Meier analysis requires equally sized outcome vectors",
      call. = FALSE
    )
  }

  # Events at the endpoint count; later events are administratively censored.
  status <- event == 1 & time <= end_of_study
  observed <- pmin(time, end_of_study)
  n <- length(time)
  if (all(event == 1 | time >= end_of_study)) {
    # With complete endpoint status, the product and Greenwood sum telescope.
    # This also avoids sorting each predictively completed dataset.
    estimate <- mean(status)
    survival <- 1 - estimate
    variance <- estimate * survival / n
  } else {
    ordering <- order(observed)
    groups <- rle(observed[ordering])$lengths
    risk <- n - c(0L, utils::head(cumsum(groups), -1L))
    deaths <- tabulate(
      rep.int(seq_along(groups), groups)[status[ordering]],
      nbins = length(groups)
    )
    survival <- prod(1 - deaths / risk)
    # At zero survival the plug-in variance is taken as zero. The Wald test
    # below rejects this boundary, including when the last risk set all fails.
    variance <- if (survival == 0) {
      0
    } else {
      survival^2 * sum(deaths / (risk * (risk - deaths)))
    }
    estimate <- 1 - survival
  }
  if (max(observed) < end_of_study && survival > 0) {
    stop(
      "Kaplan-Meier analysis is non-estimable: follow-up ends before ",
      "'end_of_study' with positive survival; the endpoint cannot be ",
      "estimated without extrapolation",
      call. = FALSE
    )
  }
  list(estimate = estimate, survival = survival, variance = variance)
}

#' Apply an untransformed single-arm Kaplan-Meier Wald test
#'
#' @inheritParams km_event_risk
#' @param treatment Treatment indicators, all equal to 1.
#' @param single_arm Whether this is a single-arm design.
#' @return The completed-data `success` and `effect` summaries.
#' @noRd
analyse_km_wald <- function(
  time,
  event,
  treatment,
  end_of_study,
  alternative,
  h0,
  single_arm
) {
  validate_analysis_configuration("km-wald", alternative, single_arm, FALSE)
  validate_h0(h0, "km-wald", single_arm)
  if (length(treatment) != length(time)) {
    stop(
      "Kaplan-Meier analysis requires equally sized outcome vectors",
      call. = FALSE
    )
  }
  if (length(treatment)) {
    validate_binary_vector(treatment, "treatment")
    if (any(treatment != 1)) {
      stop(
        "The 'km-wald' method requires all treatment indicators to be 1",
        call. = FALSE
      )
    }
  }
  fit <- km_event_risk(time, event, end_of_study)
  if (!is.finite(fit$variance) || fit$variance <= 0) {
    stop(
      "Kaplan-Meier Wald analysis is non-estimable: estimated variance ",
      "must be positive (no events or zero survival give zero variance)",
      call. = FALSE
    )
  }
  list(
    success = normal_test_score(
      (fit$estimate - h0) / sqrt(fit$variance),
      alternative
    ),
    effect = fit$estimate
  )
}
