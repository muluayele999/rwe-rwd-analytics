# runUnitTests.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Loads the function libraries in R/ and runs every test file in tests/testthat/.
#   Stops with a non-zero exit status if any test fails, so it can gate a CI job.
#
# Expected inputs
#   R/*.R function files and tests/testthat/test_*.R.
#
# Expected outputs
#   Test summary printed to the console. No files are written.
#
# How to run (from the repository home folder)
#   Rscript tests/runUnitTests.R

source("R/projectSetup.R")
requireRepositoryHome()
loadRequiredPackages()
suppressPackageStartupMessages(library(testthat))
for (libraryFile in c("R/vendorLayoutAdapters.R", "R/cohortConstructionFunctions.R",
                      "R/epidemiologyFunctions.R", "R/reportingFunctions.R")) {
  source(libraryFile)
}
results <- testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
