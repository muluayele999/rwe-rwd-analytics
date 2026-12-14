# dataFreezeFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Locks the standardized analysis dataset before any analysis runs, in the way
#   a regulated analytics area freezes data at database lock:
#     freezeAnalysisDataset()   copies the standardized tables into a labelled
#                               freeze folder, records a SHA-256 hash and row
#                               count per file in freezeManifest.json, and makes
#                               the frozen files read-only.
#     verifyFrozenDataset()     recomputes every hash and stops the calling stage
#                               if any frozen file has changed since the freeze.
#     readFrozenTable()         reads one frozen table after verification.
#   Re-running the freeze with identical inputs is accepted. Re-running it with
#   different inputs under the same label stops with an error, so a new freeze
#   label has to be set in config/studyParameters.json.
#
# Expected inputs
#   data/standardized/*.csv from stage 02 and freezeLabel from the study parameters.
#
# Expected outputs
#   data/frozenAnalysisDataset/<freezeLabel>/*.csv (read-only)
#   data/frozenAnalysisDataset/<freezeLabel>/freezeManifest.json
#
# How to run
#   Not run directly. freezeAnalysisDataset() is called by stage 03; the other
#   functions are called at the start of stages 04 to 07.

fileHash <- function(filePath) digest::digest(file = filePath, algo = "sha256")

frozenFolderPath <- function(parameters) file.path(projectFolders$frozen, parameters$freezeLabel)

freezeAnalysisDataset <- function(parameters) {
  sourceFiles <- list.files(projectFolders$standardized, pattern = "\\.csv$", full.names = TRUE)
  if (length(sourceFiles) == 0) stop("No standardized tables found. Run stage 02 first.", call. = FALSE)
  freezeFolder <- frozenFolderPath(parameters)
  manifestPath <- file.path(freezeFolder, "freezeManifest.json")

  incomingHashes <- vapply(sourceFiles, fileHash, character(1))
  names(incomingHashes) <- basename(sourceFiles)

  if (file.exists(manifestPath)) {
    existing <- jsonlite::fromJSON(manifestPath)
    existingHashes <- stats::setNames(existing$files$sha256, existing$files$fileName)
    sameContent <- setequal(names(existingHashes), names(incomingHashes)) &&
      all(existingHashes[names(incomingHashes)] == incomingHashes)
    if (!sameContent) {
      stop(sprintf(paste0("Freeze '%s' already exists and the standardized data differ from it. ",
                          "Set a new freezeLabel in config/studyParameters.json to create a new freeze."),
                   parameters$freezeLabel), call. = FALSE)
    }
    verifyFrozenDataset(parameters)
    message("  Freeze ", parameters$freezeLabel, " already exists with identical content. Nothing changed.")
    return(invisible(existing))
  }

  dir.create(freezeFolder, recursive = TRUE, showWarnings = FALSE)
  fileRecords <- list()
  for (sourceFile in sourceFiles) {
    targetFile <- file.path(freezeFolder, basename(sourceFile))
    file.copy(sourceFile, targetFile, overwrite = FALSE)
    Sys.chmod(targetFile, mode = "0444")
    fileRecords[[length(fileRecords) + 1]] <- data.frame(
      fileName = basename(sourceFile),
      rows = nrow(data.table::fread(targetFile, select = 1L)),
      sha256 = fileHash(targetFile),
      stringsAsFactors = FALSE)
  }
  manifest <- list(
    freezeLabel = parameters$freezeLabel,
    frozenAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    protocolVersion = parameters$protocolVersion,
    statisticalAnalysisPlanVersion = parameters$statisticalAnalysisPlanVersion,
    randomSeed = parameters$randomSeed,
    parameterFileSha256 = fileHash("config/studyParameters.json"),
    rVersion = R.version.string,
    files = do.call(rbind, fileRecords)
  )
  jsonlite::write_json(manifest, manifestPath, pretty = TRUE, auto_unbox = TRUE)
  Sys.chmod(manifestPath, mode = "0444")
  invisible(manifest)
}

verifyFrozenDataset <- function(parameters) {
  manifestPath <- file.path(frozenFolderPath(parameters), "freezeManifest.json")
  if (!file.exists(manifestPath)) {
    stop("No frozen dataset found for freeze label '", parameters$freezeLabel, "'. Run stage 03 first.", call. = FALSE)
  }
  manifest <- jsonlite::fromJSON(manifestPath)
  for (rowIndex in seq_len(nrow(manifest$files))) {
    frozenFile <- file.path(frozenFolderPath(parameters), manifest$files$fileName[rowIndex])
    if (!file.exists(frozenFile) || fileHash(frozenFile) != manifest$files$sha256[rowIndex]) {
      stop("Frozen file failed hash verification: ", frozenFile,
           ". The frozen dataset has been altered since ", manifest$frozenAt, ".", call. = FALSE)
    }
  }
  invisible(manifest)
}

readFrozenTable <- function(parameters, tableName) {
  tableData <- data.table::fread(file.path(frozenFolderPath(parameters), paste0(tableName, ".csv")))
  dateColumns <- intersect(names(tableData), c("eventDate", "periodStart", "periodEnd", "birthDateImputed", "deathDate"))
  for (columnName in dateColumns) data.table::set(tableData, j = columnName, value = as.Date(tableData[[columnName]]))
  tableData
}
