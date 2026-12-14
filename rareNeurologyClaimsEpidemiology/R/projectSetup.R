# projectSetup.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Shared setup used by every stage script. Confirms the script is being run
#   from the repository home folder, loads the required packages, reads the
#   study parameters and code lists, and creates the output folders.
#
# Expected inputs
#   config/studyParameters.json       study dates, windows, thresholds, source sizes
#   config/phenotypeCodeLists.csv     diagnosis, symptom, therapy and genetic test codes
#   config/therapyCodeCrosswalk.csv   NDC and synthetic HCPCS codes mapped to therapy classes
#
# Expected outputs
#   No files. Returns R objects to the calling stage script and creates the
#   data/ and outputs/ folder tree if it does not exist.
#
# How to run
#   Not run directly. Each stage script calls source("R/projectSetup.R").

requiredPackages <- c("data.table", "jsonlite", "digest", "survival", "ggplot2", "officer", "flextable")

loadRequiredPackages <- function() {
  missingPackages <- requiredPackages[!vapply(requiredPackages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missingPackages) > 0) {
    stop("Missing R packages: ", paste(missingPackages, collapse = ", "),
         ". Install them with install.packages() as listed in the README.", call. = FALSE)
  }
  suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
  })
  invisible(TRUE)
}

requireRepositoryHome <- function() {
  if (!file.exists("config/studyParameters.json")) {
    stop("Run this script from the repository home folder (the folder that holds README.md and config/).",
         call. = FALSE)
  }
  invisible(TRUE)
}

readStudyParameters <- function(path = "config/studyParameters.json") {
  parameters <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  dateFields <- c("dataStartDate", "dataEndDate", "studyStartDate", "studyEndDate")
  for (fieldName in dateFields) parameters[[fieldName]] <- as.Date(parameters[[fieldName]])
  parameters
}

readPhenotypeCodeLists <- function(path = "config/phenotypeCodeLists.csv") {
  data.table::fread(path, colClasses = "character")
}

readTherapyCodeCrosswalk <- function(path = "config/therapyCodeCrosswalk.csv") {
  data.table::fread(path, colClasses = "character")
}

projectFolders <- list(
  rawVendorExtracts = "data/rawVendorExtracts",
  standardized = "data/standardized",
  frozen = "data/frozenAnalysisDataset",
  derived = "data/derived",
  tables = "outputs/tables",
  figures = "outputs/figures",
  listings = "outputs/listings",
  report = "outputs/report",
  logs = "outputs/logs"
)

createProjectFolders <- function() {
  for (folderPath in projectFolders) dir.create(folderPath, recursive = TRUE, showWarnings = FALSE)
  invisible(TRUE)
}

initializeStage <- function(stageName) {
  requireRepositoryHome()
  loadRequiredPackages()
  createProjectFolders()
  message(sprintf("[%s] %s started", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stageName))
  list(
    parameters = readStudyParameters(),
    codeLists = readPhenotypeCodeLists(),
    therapyCrosswalk = readTherapyCodeCrosswalk()
  )
}

finishStage <- function(stageName) {
  message(sprintf("[%s] %s finished", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stageName))
  invisible(TRUE)
}

writeTable <- function(tableData, filePath) {
  dir.create(dirname(filePath), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(tableData, filePath, dateTimeAs = "ISO")
  invisible(filePath)
}

phenotypeLabels <- c(
  SMA = "Spinal muscular atrophy",
  FA = "Friedreich ataxia",
  ALS = "Amyotrophic lateral sclerosis",
  DRAVET = "Dravet syndrome",
  LGS = "Lennox-Gastaut syndrome"
)

sourceLabels <- c(
  marketscanStyle = "MarketScan-style closed claims",
  optumStyle = "Optum-style closed claims with labs",
  komodoStyle = "Komodo-style open claims"
)
