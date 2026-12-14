# test_statisticalMethods.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Unit tests for R/statisticalMethods.R, including a regression test for the
#   stratification defect that the independent QC found during development
#   (docs/governance/qcFindingsHistory.md, finding QC-001).
#
# Expected inputs
#   None beyond the functions under test and the survival package's lung data.
#
# Expected outputs
#   testthat results printed to the console.
#
# How to run (from the repository home folder)
#   Rscript tests/runUnitTests.R

test_that("Wilson interval matches the score interval from prop.test without continuity correction", {
  reference <- stats::prop.test(37, 52, correct = FALSE)$conf.int
  interval <- wilsonInterval(37, 52)
  expect_equal(unname(interval[c("lower", "upper")]), as.numeric(reference), tolerance = 1e-10)
})

test_that("Cohen's kappa matches a hand calculation", {
  kappa <- cohenKappa(40, 10, 5, 45)
  observed <- 0.85
  expected <- 0.5 * 0.45 + 0.5 * 0.55
  expect_equal(unname(kappa["estimate"]), (observed - expected) / (1 - expected))
})

test_that("stratified Cox model is truly stratified (regression test for QC-001)", {
  lungData <- survival::lung
  lungData$event <- as.integer(lungData$status == 2)
  lungData$treated <- as.integer(lungData$sex == 2)
  lungData$stratumValues <- ifelse(lungData$ph.ecog %in% c(0, 1), "low", "high")
  lungData <- lungData[!is.na(lungData$ph.ecog), ]
  reference <- survival::coxph(survival::Surv(time, event) ~ treated + strata(stratumValues), data = lungData, ties = "efron")
  result <- coxSummary(lungData$time, lungData$event, lungData$treated, lungData$stratumValues)
  expect_equal(unname(result["hazardRatio"]), unname(exp(stats::coef(reference))), tolerance = 1e-10)
})

test_that("stratified log-rank p-value has one degree of freedom", {
  lungData <- survival::lung
  lungData <- lungData[!is.na(lungData$ph.ecog), ]
  stratumValues <- ifelse(lungData$ph.ecog %in% c(0, 1), "low", "high")
  reference <- survival::survdiff(survival::Surv(time, status == 2) ~ sex + strata(stratumValues), data = lungData)
  expect_equal(stratifiedLogRankP(lungData$time, as.integer(lungData$status == 2), lungData$sex, stratumValues),
               stats::pchisq(reference$chisq, 1, lower.tail = FALSE))
})

test_that("Kaplan-Meier median uses the midpoint when the curve sits at exactly 0.5", {
  summary <- kaplanMeierSummary(c(1, 2, 3, 4), c(1, 1, 1, 1), 2)
  expect_equal(unname(summary["median"]), 2.5)
})
