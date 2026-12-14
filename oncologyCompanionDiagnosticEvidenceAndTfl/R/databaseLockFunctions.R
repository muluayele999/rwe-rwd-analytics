# databaseLockFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Database lock for the study domains.
#     runPreLockChecks()      key uniqueness, required variables, dates on or before
#                             the data cutoff, and every subject present in DM
#     lockStudyDatabase()     copies the domains into data/lockedDatabase/<lockLabel>/,
#                             records a SHA-256 hash and row count per file in
#                             lockManifest.json and makes the files read-only.
#                             An existing lock with identical content is accepted;
#                             different content under the same label is refused.
#     verifyLockedDatabase()  recomputes the hashes; any change stops the caller
#     readLockedDomain()      reads one locked domain after verification
#   Production and QC programs both read only the locked domains.
#
# Expected inputs
#   data/rawStudyDomains/*.csv from stage 01 and the lock label in the parameters.
#
# Expected outputs
#   data/lockedDatabase/<lockLabel>/*.csv (read-only) and lockManifest.json.
#
# How to run
#   Not run directly. Called by stage 02 and verified at the start of stages 03 to 05.

fileHash <- function(filePath) digest::digest(file = filePath, algo = "sha256")
lockFolderPath <- function(parameters) file.path(projectFolders$locked, parameters$lockLabel)

runPreLockChecks <- function(domains, parameters) {
  checks <- list()
  addCheck <- function(domainName, checkName, failingCount) {
    checks[[length(checks) + 1]] <<- data.table::data.table(
      domain = domainName, check = checkName, recordsFailing = failingCount,
      status = ifelse(failingCount == 0, "PASS", "FAIL"))
  }
  addCheck("DM", "one record per subject", sum(duplicated(domains$DM$USUBJID)))
  addCheck("SC", "one record per subject and test", sum(duplicated(domains$SC[, .(USUBJID, SCTESTCD)])))
  addCheck("LB", "one record per subject, test and visit", sum(duplicated(domains$LB[, .(USUBJID, LBTESTCD, VISITNUM)])))
  addCheck("RS", "one record per subject and visit", sum(duplicated(domains$RS[, .(USUBJID, VISIT)])))
  for (domainName in c("SC", "DS", "LB", "RS")) {
    addCheck(domainName, "subject present in DM", sum(!domains[[domainName]]$USUBJID %in% domains$DM$USUBJID))
  }
  dateColumns <- list(DS = "DSSTDTC", LB = "LBDTC", RS = "RSDTC", DM = "DTHDTC")
  for (domainName in names(dateColumns)) {
    dates <- as.Date(domains[[domainName]][[dateColumns[[domainName]]]])
    addCheck(domainName, "dates on or before data cutoff", sum(!is.na(dates) & dates > parameters$dataCutoffDate))
  }
  addCheck("LB", "result is POSITIVE, NEGATIVE or NOT EVALUABLE",
           sum(!domains$LB$LBORRES %in% c("POSITIVE", "NEGATIVE", "NOT EVALUABLE")))
  data.table::rbindlist(checks)
}

lockStudyDatabase <- function(parameters) {
  sourceFiles <- list.files(projectFolders$rawStudyData, pattern = "\\.csv$", full.names = TRUE)
  lockFolder <- lockFolderPath(parameters)
  manifestPath <- file.path(lockFolder, "lockManifest.json")
  incomingHashes <- stats::setNames(vapply(sourceFiles, fileHash, character(1)), basename(sourceFiles))
  if (file.exists(manifestPath)) {
    existing <- jsonlite::fromJSON(manifestPath)
    existingHashes <- stats::setNames(existing$files$sha256, existing$files$fileName)
    if (!setequal(names(existingHashes), names(incomingHashes)) || any(existingHashes[names(incomingHashes)] != incomingHashes)) {
      stop(sprintf("Lock '%s' exists and the domains differ from it. Set a new lockLabel to relock.", parameters$lockLabel), call. = FALSE)
    }
    verifyLockedDatabase(parameters)
    message("  Lock ", parameters$lockLabel, " already exists with identical content. Nothing changed.")
    return(invisible(existing))
  }
  dir.create(lockFolder, recursive = TRUE, showWarnings = FALSE)
  records <- list()
  for (sourceFile in sourceFiles) {
    target <- file.path(lockFolder, basename(sourceFile))
    file.copy(sourceFile, target)
    Sys.chmod(target, mode = "0444")
    records[[length(records) + 1]] <- data.frame(fileName = basename(sourceFile),
                                                 rows = nrow(data.table::fread(target, select = 1L)),
                                                 sha256 = fileHash(target), stringsAsFactors = FALSE)
  }
  manifest <- list(lockLabel = parameters$lockLabel, studyId = parameters$studyId,
                   lockedAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                   dataCutoffDate = format(parameters$dataCutoffDate),
                   protocolVersion = parameters$protocolVersion,
                   statisticalAnalysisPlanVersion = parameters$statisticalAnalysisPlanVersion,
                   files = do.call(rbind, records))
  jsonlite::write_json(manifest, manifestPath, pretty = TRUE, auto_unbox = TRUE)
  Sys.chmod(manifestPath, mode = "0444")
  invisible(manifest)
}

verifyLockedDatabase <- function(parameters) {
  manifestPath <- file.path(lockFolderPath(parameters), "lockManifest.json")
  if (!file.exists(manifestPath)) stop("No locked database for '", parameters$lockLabel, "'. Run stage 02 first.", call. = FALSE)
  manifest <- jsonlite::fromJSON(manifestPath)
  for (rowIndex in seq_len(nrow(manifest$files))) {
    lockedFile <- file.path(lockFolderPath(parameters), manifest$files$fileName[rowIndex])
    if (!file.exists(lockedFile) || fileHash(lockedFile) != manifest$files$sha256[rowIndex]) {
      stop("Locked file failed hash verification: ", lockedFile, call. = FALSE)
    }
  }
  invisible(manifest)
}

readLockedDomain <- function(parameters, domainName) {
  data.table::fread(file.path(lockFolderPath(parameters), paste0(domainName, ".csv")), na.strings = c("", "NA"))
}
