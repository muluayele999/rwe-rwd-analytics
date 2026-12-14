# test_epidemiologyFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Unit tests for the estimators and person-time rules in R/epidemiologyFunctions.R,
#   checked against values that can be worked out by hand.
#
# Expected inputs
#   None beyond the functions under test.
#
# Expected outputs
#   testthat results printed to the console.
#
# How to run (from the repository home folder)
#   Rscript tests/runUnitTests.R

test_that("exact Poisson interval at zero events has lower limit 0 and upper limit 3.689 per unit person-time", {
  interval <- exactPoissonRateInterval(0, 1, perPersons = 1)
  expect_equal(interval$rateLower, 0)
  expect_equal(round(interval$rateUpper, 3), 3.689)
})

test_that("exact Poisson interval for 10 events in 1 unit matches the published Garwood limits", {
  interval <- exactPoissonRateInterval(10, 1, perPersons = 1)
  expect_equal(round(interval$rateLower, 3), 4.795)
  expect_equal(round(interval$rateUpper, 3), 18.390)
})

test_that("Clopper-Pearson interval for 5 of 10 matches binom.test", {
  interval <- clopperPearsonInterval(5, 10)
  reference <- stats::binom.test(5, 10)$conf.int
  expect_equal(interval$estimateLower, reference[1])
  expect_equal(interval$estimateUpper, reference[2])
})

test_that("incidence excludes a case diagnosed inside the look-back and counts one diagnosed after it", {
  person <- data.table::data.table(personId = c("A", "B", "C"), birthDateImputed = as.Date("1980-07-01"))
  periods <- data.table::data.table(personId = c("A", "B", "C"), source = "test",
                                    periodStart = as.Date("2018-01-01"), periodEnd = as.Date("2021-12-31"))
  cases <- data.table::data.table(personId = c("A", "B"), indexDate = as.Date(c("2018-06-01", "2020-06-30")))
  result <- computeIncidence(periods, person, cases, 2019:2021, 365, 0, 1, 0.95)
  pooled <- result$pooled[source == "test"]
  expect_equal(pooled$events, 1)
  personTimeDays <- as.numeric(as.Date("2020-06-30") - as.Date("2019-01-01") + 1) +
    as.numeric(as.Date("2021-12-31") - as.Date("2019-01-01") + 1)
  expect_equal(pooled$personYears, personTimeDays / 365.25)
})

test_that("prevalence counts a confirmed case only from the year it is confirmed", {
  person <- data.table::data.table(personId = c("A", "B"), birthDateImputed = as.Date("1980-07-01"), deathDate = as.Date(NA))
  periods <- data.table::data.table(personId = c("A", "B"), source = "test",
                                    periodStart = as.Date("2019-01-01"), periodEnd = as.Date("2020-12-31"))
  cases <- data.table::data.table(personId = "A", primaryConfirmationDate = as.Date("2020-03-01"))
  result <- computePrevalence(periods, person, cases, 2019:2020, 0, 1, 0.95)[source == "test"]
  expect_equal(result[calendarYear == 2019, prevalentCases], 0)
  expect_equal(result[calendarYear == 2020, prevalentCases], 1)
})
