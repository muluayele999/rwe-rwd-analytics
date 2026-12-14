# test_cohortAndAdapterFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Unit tests for the source adapters, enrollment merging, case definitions,
#   small-cell suppression and the data freeze check.
#
# Expected inputs
#   None beyond the functions under test.
#
# Expected outputs
#   testthat results printed to the console.
#
# How to run (from the repository home folder)
#   Rscript tests/runUnitTests.R

test_that("ICD-10-CM codes are normalized across dotted and undotted vendor formats", {
  expect_equal(normalizeDiagnosisCode(c("G12.21", "g1221 ", "", NA)), c("G1221", "G1221", NA, NA))
  expect_equal(isValidIcd10cmFormat(c("G1221", "XX9", "12345", "G12_", NA)), c(TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("enrollment spans with a gap within the allowance merge into one observation period", {
  spans <- data.table::data.table(personId = "A", source = "test",
                                  spanStart = as.Date(c("2020-01-01", "2020-07-15", "2021-06-01")),
                                  spanEnd = as.Date(c("2020-06-30", "2020-12-31", "2021-12-31")))
  merged <- mergeEnrollmentSpans(spans, allowedGapDays = 45)
  expect_equal(nrow(merged), 2)
  expect_equal(merged$periodEnd[1], as.Date("2020-12-31"))
})

test_that("monthly enrollment rows collapse to continuous spans", {
  monthly <- data.table::data.table(personId = "A", source = "test",
                                    monthStart = as.Date(c("2020-01-01", "2020-02-01", "2020-04-01")),
                                    monthEnd = as.Date(c("2020-01-31", "2020-02-29", "2020-04-30")))
  spans <- collapseMonthlyEnrollmentToSpans(monthly)
  expect_equal(nrow(spans), 2)
})

test_that("two outpatient codes 30 to 365 days apart confirm a case and two codes 10 days apart do not", {
  codeLists <- data.table::data.table(phenotype = "ALS", role = c("qualifying_diagnosis", "disease_specific_therapy"),
                                      codeSystem = "x", code = c("G1221", "GLUTAMATE_MODULATOR_ORAL"), description = "")
  diagnoses <- data.table::data.table(
    personId = c("A", "A", "B", "B"), source = "test", setting = "outpatient", diagnosisCode = "G1221",
    eventDate = as.Date(c("2020-01-01", "2020-03-01", "2020-01-01", "2020-01-11")))
  therapy <- data.table::data.table(personId = character(0), therapyClass = character(0), eventDate = as.Date(character(0)))
  parameters <- list(outpatientConfirmationMinDays = 30, outpatientConfirmationMaxDays = 365, therapyConfirmationWindowDays = 365)
  result <- findCasesForPhenotype("ALS", diagnoses, therapy, codeLists, parameters)
  expect_true(result[personId == "A", meetsPrimaryDefinition])
  expect_false(result[personId == "B", meetsPrimaryDefinition])
  expect_equal(result[personId == "A", primaryConfirmationDate], as.Date("2020-03-01"))
})

test_that("counts from 1 to 10 are suppressed with their dependent rates, and zero is not", {
  tableData <- data.table::data.table(events = c(0, 5, 25), rate = c(0, 1.5, 7.5))
  suppressed <- suppressSmallCells(tableData, "TEST", "events", "rate", 11)
  expect_equal(suppressed$events, c("0", "<11", "25"))
  expect_equal(suppressed$rate, c("0", "suppressed", "7.5"))
})

test_that("complementary suppression hides a second cell when only one cell in a group is hidden", {
  tableData <- data.table::data.table(group = "g", persons = c("<11", "40", "15"))
  result <- suppressComplementary(tableData, "TEST", "group", "persons", 11)
  expect_equal(sum(grepl("suppressed", result$persons)), 1)
  expect_equal(result$persons[3], "suppressed (complementary)")
})
