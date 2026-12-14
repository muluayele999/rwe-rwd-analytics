# projectSetup.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Shared setup for the production programs: checks the working folder, loads
#   packages, reads the study parameters and the TFL shell list, and creates the
#   folder tree. The independent QC programs in qc/ do not source this file.
#
# Expected inputs
#   config/studyParameters.json   study design, dates, tolerances, simulation truth
#   config/tflShells.csv          TFL identifiers, titles, populations, SAP sections, CSR bookmarks
#
# Expected outputs
#   No files. Creates data/ and outputs/ folders and returns setup objects.
#
# How to run
#   Not run directly. Sourced by every production stage script.

requiredPackages <- c("data.table", "jsonlite", "digest", "survival", "ggplot2", "officer", "flextable")

requireRepositoryHome <- function() {
  if (!file.exists("config/studyParameters.json")) {
    stop("Run this script from the repository home folder (the folder that holds README.md and config/).", call. = FALSE)
  }
}

loadRequiredPackages <- function() {
  missingPackages <- requiredPackages[!vapply(requiredPackages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missingPackages) > 0) {
    stop("Missing R packages: ", paste(missingPackages, collapse = ", "), ". See the README for the install line.", call. = FALSE)
  }
  suppressPackageStartupMessages({
    library(data.table)
    library(survival)
  })
}

readStudyParameters <- function() {
  parameters <- jsonlite::fromJSON("config/studyParameters.json", simplifyVector = TRUE)
  parameters$enrollmentStartDate <- as.Date(parameters$enrollmentStartDate)
  parameters$dataCutoffDate <- as.Date(parameters$dataCutoffDate)
  parameters
}

projectFolders <- list(
  rawStudyData = "data/rawStudyDomains",
  locked = "data/lockedDatabase",
  analysisDatasets = "data/analysisDatasets",
  productionNumbers = "outputs/production/numbers",
  productionDisplays = "outputs/production/displays",
  productionFigures = "outputs/production/figures",
  csr = "outputs/csr",
  qcR = "outputs/qc/r",
  qcPython = "outputs/qc/python",
  qcComparison = "outputs/qc/comparison",
  logs = "outputs/logs"
)

initializeStage <- function(stageName) {
  requireRepositoryHome()
  loadRequiredPackages()
  for (folderPath in projectFolders) dir.create(folderPath, recursive = TRUE, showWarnings = FALSE)
  message(sprintf("[%s] %s started", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stageName))
  list(parameters = readStudyParameters(),
       tflShells = data.table::fread("config/tflShells.csv"))
}

finishStage <- function(stageName) {
  message(sprintf("[%s] %s finished", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stageName))
}

writeTable <- function(tableData, filePath) {
  dir.create(dirname(filePath), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(tableData, filePath, dateTimeAs = "ISO")
  invisible(filePath)
}

armLabels <- c(IO = "Immunotherapy + chemotherapy", PBO = "Placebo + chemotherapy")
