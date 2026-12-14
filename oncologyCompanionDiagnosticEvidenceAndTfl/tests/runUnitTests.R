# runUnitTests.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Loads the production function libraries and runs every test in tests/testthat/.
#   Stops with a non-zero exit status on any failure.
#
# Expected inputs
#   R/*.R and tests/testthat/test_*.R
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
for (libraryFile in c("R/statisticalMethods.R", "R/analysisDatasetFunctions.R")) source(libraryFile)
results <- testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
