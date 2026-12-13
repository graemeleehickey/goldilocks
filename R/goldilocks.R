#' @keywords internal
"_PACKAGE"
#' @name goldilocks
#' @title Goldilocks Bayesian adaptive trial designs
#'
#' @description Implements the Goldilocks Bayesian adaptive design proposed by
#'   Broglio et al. (2014) for single-arm and randomized two-arm trials.
#'   Outcomes are generated with an underlying piecewise-exponential event-time
#'   model. Final analyses may retain the time-to-event outcome
#'   (`method = "logrank"`, `"cox"`, `"rmst"`, `"km-wald"`, or `"bayes-surv"`) or reduce
#'   complete follow-up to event status at a fixed endpoint time
#'   (`method = "riskdiff-wald"`, `"riskdiff-fm"`, or `"bayes-bin"`).
#'
#'   At each interim look, predictive probabilities determine whether to
#'   continue enrollment, stop for futility, stop enrollment for expected
#'   success, or declare immediate success if the design allows it. After
#'   stopping enrollment for expected success, the enrolled cohort completes
#'   planned follow-up before the final analysis. Immediate success and
#'   binding futility settle the trial outcome at the interim look.
#'   Broglio et al. (2014) refer to this as a
#'   Goldilocks trial design, as it is constantly asking the question, “Is the
#'   sample size too big, too small, or just right?”
#'
#' @references Broglio KR, Connor JT, Berry SM. Not too big, not too small: a
#'   Goldilocks approach to sample size selection. *Journal of Biopharmaceutical
#'   Statistics*, 2014; **24(3)**: 685–705.
#'
#' @importFrom utils globalVariables
NULL


# Quiets concerns of R CMD check re: no visible binding
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    "id",
    "subject_impute_futility",
    "subject_impute_success",
    "treatment"
  ))
}
