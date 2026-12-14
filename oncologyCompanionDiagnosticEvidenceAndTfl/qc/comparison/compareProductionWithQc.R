# compareProductionWithQc.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Cell-by-cell comparison of the production TFL numbers with both independent
#   QC reruns, in the manner of SAS PROC COMPARE, using arsenal::comparedf.
#     Production vs R QC        every key must be present on both sides and every
#                               value must match within qcNumericTolerance
#     Production vs Python QC   every Python key must exist in production and match
#                               within crossLanguageNumericTolerance; production keys
#                               outside the Python scope are counted as not covered
#   Also checks that no QC program sources a production file, records every
#   mismatch in a discrepancy log, and writes a sign-off log per TFL. Exits with
#   an error when any comparison fails, which stops the pipeline before the CSR
#   draft is assembled.
#
# Expected inputs
#   outputs/production/numbers/*.csv   from stage 04
#   outputs/qc/r/*.csv                 from qc/r/renderQcRerun.R
#   outputs/qc/python/*.csv            from qc/python/qcIndependentRerun.py
#   config/tflShells.csv, config/studyParameters.json
#
# Expected outputs
#   outputs/qc/comparison/comparisonSummary.csv
#   outputs/qc/comparison/valueDifferences.csv
#   outputs/qc/comparison/independenceCheck.csv
#   outputs/qc/comparison/discrepancyLog.csv   (rows are appended, never overwritten)
#   outputs/qc/comparison/signOffLog.csv
#
# How to run (from the repository home folder)
#   Rscript qc/comparison/compareProductionWithQc.R

if (!file.exists("config/studyParameters.json")) stop("Run from the repository home folder.", call. = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(arsenal)
})
parameters <- jsonlite::fromJSON("config/studyParameters.json")
shells <- fread("config/tflShells.csv")[type != "figure"]
outputFolder <- "outputs/qc/comparison"
dir.create(outputFolder, recursive = TRUE, showWarnings = FALSE)
keyColumns <- c("tflId", "rowKey", "columnKey")

readNumbers <- function(path) {
  numbers <- fread(path, colClasses = list(character = c("tflId", "rowKey", "columnKey", "valueText"), numeric = "value"),
                   na.strings = c("", "NA"))
  numbers[, value := as.numeric(value)]
  numbers[, valueText := as.character(valueText)]
  setkeyv(numbers, keyColumns)
  numbers[]
}

listToText <- function(values) vapply(values, function(item) {
  if (is.null(item) || length(item) == 0) "" else paste(format(item, digits = 15), collapse = " ")
}, character(1))

compareOne <- function(tflId, label, production, qc, tolerance, requireFullCoverage) {
  merged <- merge(production[, ..keyColumns][, inProduction := TRUE], qc[, ..keyColumns][, inQc := TRUE], by = keyColumns, all = TRUE)
  onlyProduction <- sum(is.na(merged$inQc))
  onlyQc <- sum(is.na(merged$inProduction))
  common <- merged[!is.na(inProduction) & !is.na(inQc), ..keyColumns]
  productionCommon <- production[common, on = keyColumns]
  qcCommon <- qc[common, on = keyColumns]
  comparison <- arsenal::comparedf(as.data.frame(productionCommon), as.data.frame(qcCommon), by = keyColumns,
                                   control = arsenal::comparedf.control(tol.num.val = tolerance, tol.num = "absolute"))
  differences <- as.data.table(summary(comparison)$diffs.table)
  if (nrow(differences) == 0) {
    differences <- NULL
  } else {
    differences <- differences[, .(tflId = tflId, comparison = label, rowKey = as.character(rowKey), columnKey = as.character(columnKey),
                                   variable = var.x, production = listToText(values.x), qc = listToText(values.y))]
  }
  differenceCount <- if (is.null(differences)) 0L else nrow(differences)
  failed <- differenceCount > 0 || onlyQc > 0 || (requireFullCoverage && onlyProduction > 0)
  list(summary = data.table(tflId = tflId, comparison = label, productionKeys = nrow(production), qcKeys = nrow(qc),
                            keysCompared = nrow(common), productionKeysNotInQc = onlyProduction, qcKeysNotInProduction = onlyQc,
                            valueDifferences = differenceCount, tolerance = tolerance, status = ifelse(failed, "FAIL", "PASS")),
       differences = differences)
}

summaries <- list()
differenceRows <- list()
for (rowIndex in seq_len(nrow(shells))) {
  shell <- shells[rowIndex]
  production <- readNumbers(file.path("outputs/production/numbers", paste0(shell$tflId, ".csv")))
  if (shell$qcR == "yes") {
    result <- compareOne(shell$tflId, "production vs R QC", production,
                         readNumbers(file.path("outputs/qc/r", paste0(shell$tflId, ".csv"))), parameters$qcNumericTolerance, TRUE)
    summaries[[length(summaries) + 1]] <- result$summary
    differenceRows[[length(differenceRows) + 1]] <- result$differences
  }
  if (shell$qcPython == "yes") {
    result <- compareOne(shell$tflId, "production vs Python QC", production,
                         readNumbers(file.path("outputs/qc/python", paste0(shell$tflId, ".csv"))),
                         parameters$crossLanguageNumericTolerance, FALSE)
    summaries[[length(summaries) + 1]] <- result$summary
    differenceRows[[length(differenceRows) + 1]] <- result$differences
  }
}
summaryTable <- rbindlist(summaries)
differenceTable <- rbindlist(differenceRows, fill = TRUE)
if (nrow(differenceTable) == 0) differenceTable <- data.table(tflId = character(0), comparison = character(0), rowKey = character(0),
                                                             columnKey = character(0), variable = character(0),
                                                             production = character(0), qc = character(0))

qcFiles <- list.files("qc", pattern = "\\.(R|Rmd|py)$", recursive = TRUE, full.names = TRUE)
qcFiles <- setdiff(qcFiles, "qc/comparison/compareProductionWithQc.R")
independence <- rbindlist(lapply(qcFiles, function(path) {
  text <- readLines(path, warn = FALSE)
  codeLines <- text[!grepl("^\\s*#", text)]
  sourcesProduction <- any(grepl("source\\(\\s*[\"']R/", codeLines)) ||
    any(grepl("analysisDatasets|production/numbers", codeLines))
  data.table(qcProgram = path, readsProductionCodeOrDatasets = sourcesProduction,
             status = ifelse(sourcesProduction, "FAIL", "PASS"))
}))

runTime <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
logPath <- file.path(outputFolder, "discrepancyLog.csv")
newDiscrepancies <- summaryTable[status == "FAIL", .(loggedAt = runTime, tflId, comparison,
                                                     description = sprintf("%d value differences, %d production keys missing from QC, %d QC keys missing from production",
                                                                           valueDifferences, productionKeysNotInQc, qcKeysNotInProduction),
                                                     status = "OPEN", resolution = "", resolvedBy = "", resolvedOn = "")]
if (!file.exists(logPath)) {
  fwrite(data.table(loggedAt = character(0), tflId = character(0), comparison = character(0), description = character(0),
                    status = character(0), resolution = character(0), resolvedBy = character(0), resolvedOn = character(0)), logPath)
}
if (nrow(newDiscrepancies) > 0) fwrite(newDiscrepancies, logPath, append = TRUE)

signOff <- summaryTable[, .(rQc = status[comparison == "production vs R QC"][1],
                            pythonQc = if (any(comparison == "production vs Python QC")) status[comparison == "production vs Python QC"][1] else "NOT IN SCOPE"),
                        by = tflId]
signOff <- merge(shells[, .(tflId, title, productionProgram)], signOff, by = "tflId", all.x = TRUE)
signOff[, `:=`(qcOutcome = ifelse(rQc == "PASS" & pythonQc %in% c("PASS", "NOT IN SCOPE"), "QC PASSED", "QC FAILED"),
               comparedAt = runTime, productionProgrammer = "", qcProgrammer = "", leadStatistician = "", signedOffOn = "")]

fwrite(summaryTable, file.path(outputFolder, "comparisonSummary.csv"))
fwrite(differenceTable, file.path(outputFolder, "valueDifferences.csv"))
fwrite(independence, file.path(outputFolder, "independenceCheck.csv"))
fwrite(signOff, file.path(outputFolder, "signOffLog.csv"))
print(summaryTable[, .(tflId, comparison, keysCompared, productionKeysNotInQc, valueDifferences, status)])
print(independence)
if (any(summaryTable$status == "FAIL") || any(independence$status == "FAIL")) {
  stop("QC comparison failed. See outputs/qc/comparison/. The CSR draft must not be assembled.", call. = FALSE)
}
message("QC comparison passed for every TFL in scope.")
