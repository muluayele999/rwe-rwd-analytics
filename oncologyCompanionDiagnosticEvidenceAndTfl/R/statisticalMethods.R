# statisticalMethods.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Production implementations of the SAP statistical methods.
#     wilsonInterval()        Wilson score interval for agreement and performance
#                             proportions (SAP 8.1, 8.2)
#     cohenKappa()            Cohen's kappa with asymptotic standard error (SAP 8.1)
#     kaplanMeierSummary()    median with Brookmeyer-Crowley interval on the
#                             log-log scale and survival rate at a fixed month (SAP 7)
#     coxSummary()            hazard ratio with Wald interval, Efron ties,
#                             optional strata (SAP 7.1, 7.2)
#     stratifiedLogRankP()    two-sided stratified log-rank p-value (SAP 7.1)
#
# Expected inputs
#   Vectors from the analysis datasets.
#
# Expected outputs
#   Named numeric vectors used by R/tflNumberFunctions.R.
#
# Requires library(survival) to be attached (projectSetup.R does this) so that
# the strata() special resolves inside model formulas.
#
# How to run
#   Not run directly. Sourced by stage 04.

wilsonInterval <- function(successes, trials, confidenceLevel = 0.95) {
  if (trials == 0) return(c(estimate = NA_real_, lower = NA_real_, upper = NA_real_))
  z <- stats::qnorm(1 - (1 - confidenceLevel) / 2)
  proportion <- successes / trials
  denominator <- 1 + z^2 / trials
  centre <- (proportion + z^2 / (2 * trials)) / denominator
  halfWidth <- z * sqrt(proportion * (1 - proportion) / trials + z^2 / (4 * trials^2)) / denominator
  c(estimate = proportion, lower = centre - halfWidth, upper = centre + halfWidth)
}

cohenKappa <- function(bothPositive, firstOnlyPositive, secondOnlyPositive, bothNegative, confidenceLevel = 0.95) {
  total <- bothPositive + firstOnlyPositive + secondOnlyPositive + bothNegative
  observedAgreement <- (bothPositive + bothNegative) / total
  firstPositive <- (bothPositive + firstOnlyPositive) / total
  secondPositive <- (bothPositive + secondOnlyPositive) / total
  expectedAgreement <- firstPositive * secondPositive + (1 - firstPositive) * (1 - secondPositive)
  kappa <- (observedAgreement - expectedAgreement) / (1 - expectedAgreement)
  standardError <- sqrt(observedAgreement * (1 - observedAgreement) / (total * (1 - expectedAgreement)^2))
  z <- stats::qnorm(1 - (1 - confidenceLevel) / 2)
  c(estimate = kappa, lower = kappa - z * standardError, upper = kappa + z * standardError)
}

kaplanMeierSummary <- function(time, event, rateAtMonths, confidenceLevel = 0.95) {
  fit <- survival::survfit(survival::Surv(time, event) ~ 1, conf.type = "log-log", conf.int = confidenceLevel)
  fitTable <- summary(fit)$table
  atTime <- summary(fit, times = rateAtMonths, extend = TRUE)
  c(median = unname(fitTable["median"]),
    medianLower = unname(fitTable[paste0(confidenceLevel, "LCL")]),
    medianUpper = unname(fitTable[paste0(confidenceLevel, "UCL")]),
    rate = atTime$surv, rateLower = atTime$lower, rateUpper = atTime$upper)
}

coxSummary <- function(time, event, treated, stratumValues = NULL, confidenceLevel = 0.95) {
  # strata() must be written bare inside the formula. coxph recognizes it as a
  # special term only by that name; survival::strata() would be fitted as an
  # ordinary covariate and the model would no longer be stratified.
  model <- if (is.null(stratumValues)) {
    survival::coxph(survival::Surv(time, event) ~ treated, ties = "efron")
  } else {
    survival::coxph(survival::Surv(time, event) ~ treated + strata(stratumValues), ties = "efron")
  }
  coefficient <- stats::coef(model)[["treated"]]
  standardError <- sqrt(stats::vcov(model)[1, 1])
  z <- stats::qnorm(1 - (1 - confidenceLevel) / 2)
  c(hazardRatio = exp(coefficient), hazardRatioLower = exp(coefficient - z * standardError),
    hazardRatioUpper = exp(coefficient + z * standardError),
    waldP = 2 * stats::pnorm(-abs(coefficient / standardError)))
}

stratifiedLogRankP <- function(time, event, treated, stratumValues) {
  test <- survival::survdiff(survival::Surv(time, event) ~ treated + strata(stratumValues))
  stats::pchisq(test$chisq, df = 1, lower.tail = FALSE)
}
