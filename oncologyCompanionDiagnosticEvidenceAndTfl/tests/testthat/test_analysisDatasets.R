# test_analysisDatasets.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Unit tests for the DFS derivation rules in R/analysisDatasetFunctions.R on a
#   three-subject example worked out by hand.
#
# Expected inputs
#   None beyond the functions under test.
#
# Expected outputs
#   testthat results printed to the console.
#
# How to run (from the repository home folder)
#   Rscript tests/runUnitTests.R

test_that("DFS takes the earlier of recurrence and death and censors at the last clean scan", {
  adsl <- data.table::data.table(USUBJID = c("A", "B", "C"), COHORT = "RANDOMIZED", ARMCD = "IO", TRT01P = "x", TRT01PN = 1L,
                                 STRATUM = "s", STAGEGR = "Stage II", PDL1GR = "PD-L1 <1%", HISTOL = "SQUAMOUS", ITTFL = "Y",
                                 SURVFL = "N", CLINPFL = "N", INVLAND = "POSITIVE",
                                 STARTDT = as.Date("2021-01-01"), DTHDT = as.Date(c(NA, "2021-03-01", NA)),
                                 LSTALVDT = as.Date(c("2021-12-01", "2021-03-01", "2021-01-01")))
  rs <- data.table::data.table(USUBJID = c("A", "A", "B"), RSDTC = c("2021-04-01", "2021-07-01", "2021-04-01"),
                               RSORRES = c("NO RECURRENCE", "RECURRENCE", "RECURRENCE"))
  adtte <- deriveAdtte(adsl, list(RS = rs), list(monthLengthDays = 30.4375))
  dfs <- adtte[PARAMCD == "DFS"][order(USUBJID)]
  expect_equal(dfs$CNSR, c(0L, 0L, 1L))
  expect_equal(dfs$EVNTDESC, c("RECURRENCE", "DEATH WITHOUT RECURRENCE", NA))
  expect_equal(dfs$ADT, as.Date(c("2021-07-01", "2021-03-01", "2021-01-01")))
  expect_equal(dfs$CNSDTDSC[3], "NO POST-BASELINE ASSESSMENT")
  expect_equal(dfs$AVAL[1], (as.numeric(as.Date("2021-07-01") - as.Date("2021-01-01")) + 1) / 30.4375)
})
