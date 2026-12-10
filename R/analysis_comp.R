#' @title Apply the prespecified analysis to completed trial data
#'
#' @description Applies the selected Bayesian or frequentist analysis to an
#'   observed or imputed completed data set and returns its success measure and
#'   treatment-effect estimate.
#'
#' @inheritParams sim_trial
#' @inheritParams sim_trial_data
#' @inheritParams haz_to_prob
#' @param data A data frame with one row per subject and columns `time`,
#'   `event`, and `treatment`. It contains the observed or imputed outcomes to
#'   be analyzed using the prespecified method.
#'
#' @return A list with two elements:
#'
#'   - `success`: Analysis-specific success score:
#'     - if `method = "bayes-surv"`, the posterior probability that the
#'       treatment effect is greater than `h0` when `alternative = "greater"`,
#'       or less than `h0` when `alternative = "less"`;
#'     - if `method = "logrank"`, 1 minus the log-rank test *P*-value, using a
#'       two-sided *P*-value when `alternative = "two.sided"` and a one-sided
#'       *P*-value otherwise;
#'     - if `method = "cox"`, 1 minus the Cox Wald test *P*-value for the
#'       estimated log hazard ratio compared with `h0`, using a two-sided
#'       *P*-value when `alternative = "two.sided"` and a one-sided *P*-value
#'       otherwise;
#'     - if `method = "km-wald"`, 1 minus the untransformed Kaplan-Meier
#'       Wald-test *P*-value for single-arm event risk at `end_of_study`
#'       compared with the fixed event-risk goal `h0`;
#'     - if `method = "rmst"`, 1 minus the Wald-test *P*-value for the
#'       treatment-control RMST difference through `rmst_tau` versus `h0`;
#'     - if `method = "bayes-bin"`, the posterior probability that the binary
#'       event proportion (single-arm) or treatment-control difference in binary
#'       event proportions (two-arm) is greater than `h0` when
#'       `alternative = "greater"`, or less than `h0` when
#'       `alternative = "less"`;
#'     - if `method = "riskdiff-wald"`, 1 minus the Wald-test *P*-value for the
#'       treatment-control difference in binary event proportions compared with
#'       `h0`;
#'     - if `method = "riskdiff-fm"`, 1 minus the Farrington-Manning score-test
#'       *P*-value for the same risk difference.
#'   - `effect`: Posterior mean effect for `method = "bayes-surv"` or
#'     `method = "bayes-bin"`, the estimated log hazard ratio for
#'     `method = "cox"`, the estimated treatment-control RMST difference in time
#'     units for `method = "rmst"`, the estimated treatment-control
#'     event-proportion difference for `method = "riskdiff-wald"` or
#'     `"riskdiff-fm"`, the Kaplan-Meier event-risk estimate for
#'     `method = "km-wald"`, or `NA` for `method = "logrank"`.
#'
#' @importFrom stats dbeta integrate pbeta pnorm rbeta
#' @import Rcpp
#' @import survival
#' @useDynLib goldilocks, .registration = TRUE
#'
#' @noRd
analyse_comp_data <- function(
  data,
  cutpoints,
  end_of_study,
  prior_surv,
  N_mcmc,
  single_arm,
  method,
  alternative,
  h0,
  prior_bin = c(1, 1),
  bin_method = "mc",
  empty_interval = "prior",
  rmst_tau = end_of_study
) {
  validate_h0(h0, method, single_arm)
  if (method == "km-wald") {
    return(analyse_km_wald(
      data$time, data$event, data$treatment, end_of_study,
      alternative, h0, single_arm
    ))
  }
  if (method == "rmst") {
    validate_rmst_args(rmst_tau, end_of_study, h0)
    return(analyse_rmst(
      time = data$time,
      event = data$event,
      treatment = data$treatment,
      rmst_tau = rmst_tau,
      alternative = alternative,
      h0 = h0
    ))
  }

  ####################################################
  ### Bayesian survival estimate test
  ####################################################

  # CIF_trt(T) - CIF_con(T) for two-armed trial

  if (method == "bayes-surv") {
    # The patient-level function computes the sufficient statistics once,
    # then uses the same prepared-data calculation as predictive imputation.
    # Keeping a single implementation prevents the two analysis routes from
    # drifting apart statistically.
    data_summ <- post_sufficient_stats(
      data = data,
      cutpoints = cutpoints,
      single_arm = single_arm
    )
    return(analyse_bayes_surv_sufficient_stats(
      data_summ = data_summ,
      cutpoints = cutpoints,
      end_of_study = end_of_study,
      prior_surv = prior_surv,
      N_mcmc = N_mcmc,
      single_arm = single_arm,
      alternative = alternative,
      h0 = h0,
      empty_interval = empty_interval
    ))
  }

  ####################################################
  ### Bayesian binomial test
  ####################################################

  if (method == "bayes-bin") {
    assert_complete_binary_outcomes(data, end_of_study, "Bayesian binomial")
    bin_res <- analyse_bayes_bin(
      data = data,
      single_arm = single_arm,
      alternative = alternative,
      h0 = h0,
      prior_bin = prior_bin,
      bin_method = bin_method,
      N_mcmc = N_mcmc
    )
    success <- bin_res$success
    effect <- bin_res$effect
  }

  ####################################################
  ### Log-rank test
  ####################################################

  if (method == "logrank") {
    analysis <- analyse_logrank(
      time = data$time,
      event = data$event,
      treatment = data$treatment,
      alternative = alternative
    )
    success <- analysis$success
    effect <- analysis$effect
  }

  ####################################################
  ### Cox regression test
  ####################################################

  if (method == "cox") {
    analysis <- analyse_cox(
      time = data$time,
      event = data$event,
      treatment = data$treatment,
      alternative = alternative,
      h0 = h0
    )
    success <- analysis$success
    effect <- analysis$effect
  }

  ####################################################
  ### Frequentist risk-difference test
  ####################################################

  if (method == "riskdiff-wald") {
    fit_riskdiff <- risk_difference_wald_test_checked(
      data = data,
      end_of_study = end_of_study,
      alternative = alternative,
      h0 = h0
    )
    success <- fit_riskdiff$success
    effect <- fit_riskdiff$estimate
  }

  if (method == "riskdiff-fm") {
    fit_riskdiff <- risk_difference_fm_test_checked(
      data = data,
      end_of_study = end_of_study,
      alternative = alternative,
      h0 = h0
    )
    success <- fit_riskdiff$success
    effect <- fit_riskdiff$estimate
  }

  result <- list(
    "success" = success,
    "effect" = effect
  )
  if (method == "bayes-bin") {
    attr(result, "mc_counts") <- attr(bin_res, "mc_counts", exact = TRUE)
  }
  return(result)
}

#' Analyze completed survival outcomes
#'
#' @description Applies the selected completed-data survival analysis directly
#'   to follow-up, event, and treatment vectors. Predictive calculations use
#'   this function after inserting one imputation into the observed outcomes.
#'
#' @param outcome A list containing `time`, `event`, and `treatment` vectors.
#' @param interval_widths A numeric vector giving the piecewise-interval widths
#'   through `end_of_study` for a Bayesian survival analysis.
#' @inheritParams analyse_comp_data
#'
#' @return A list containing the analysis-specific success score and
#'   treatment-effect estimate.
#'
#' @keywords internal
#' @noRd
analyse_comp_survival <- function(
  outcome,
  cutpoints,
  end_of_study,
  interval_widths,
  prior_surv,
  N_mcmc,
  single_arm,
  method,
  alternative,
  h0,
  empty_interval,
  rmst_tau = end_of_study
) {
  if (method == "km-wald") {
    return(analyse_km_wald(
      outcome$time, outcome$event, outcome$treatment, end_of_study,
      alternative, h0, single_arm
    ))
  }
  if (method == "rmst") {
    validate_rmst_args(rmst_tau, end_of_study, h0)
    return(analyse_rmst(
      time = outcome$time,
      event = outcome$event,
      treatment = outcome$treatment,
      rmst_tau = rmst_tau,
      alternative = alternative,
      h0 = h0
    ))
  }
  if (method == "logrank") {
    return(analyse_logrank(
      time = outcome$time,
      event = outcome$event,
      treatment = outcome$treatment,
      alternative = alternative
    ))
  }
  if (method == "cox") {
    return(analyse_cox(
      time = outcome$time,
      event = outcome$event,
      treatment = outcome$treatment,
      alternative = alternative,
      h0 = h0
    ))
  }
  if (method == "bayes-surv") {
    data_summ <- summarise_survival_outcomes(
      time = outcome$time,
      event = outcome$event,
      treatment = outcome$treatment,
      cutpoints = cutpoints,
      single_arm = single_arm
    )
    return(analyse_prepared_bayes_surv(
      data_summ = data_summ,
      cutpoints = cutpoints,
      end_of_study = end_of_study,
      prior_surv = prior_surv,
      N_mcmc = N_mcmc,
      single_arm = single_arm,
      alternative = alternative,
      h0 = h0,
      empty_interval = empty_interval,
      interval_widths = interval_widths
    ))
  }

  stop(
    "Internal predictive-analysis invariant failed: unsupported survival method",
    call. = FALSE
  )
}

#' Analyze one completed binary endpoint from sufficient statistics
#'
#' @param counts A one-row data frame containing the event counts and sample
#'   sizes for the control and treatment arms.
#' @inheritParams analyse_predictive_binary_counts
#'
#' @return A list containing the completed-data success score and estimated
#'   treatment effect.
#'
#' @keywords internal
#' @noRd
analyse_binary_counts <- function(
  counts,
  single_arm,
  N_mcmc,
  method,
  alternative,
  h0,
  prior_bin,
  bin_method
) {
  if (method == "bayes-bin") {
    return(analyse_bayes_bin_from_counts(
      events_control = counts$events_control,
      n_control = counts$n_control,
      events_treatment = counts$events_treatment,
      n_treatment = counts$n_treatment,
      single_arm = single_arm,
      alternative = alternative,
      h0 = h0,
      prior_bin = prior_bin,
      bin_method = bin_method,
      N_mcmc = N_mcmc
    ))
  }

  risk_difference_analysis <- if (method == "riskdiff-fm") {
    risk_difference_fm_from_counts
  } else {
    risk_difference_wald_from_counts
  }
  fit <- risk_difference_analysis(
    events_control = counts$events_control,
    n_control = counts$n_control,
    events_treatment = counts$events_treatment,
    n_treatment = counts$n_treatment,
    alternative = alternative,
    h0 = h0
  )
  list(success = fit$success, effect = fit$estimate)
}
