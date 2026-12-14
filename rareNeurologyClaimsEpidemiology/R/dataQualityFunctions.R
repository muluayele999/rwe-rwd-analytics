# dataQualityFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Runs the data-quality checks named in protocol section 7 (SAP section 3) on
#   the common-model tables and records every check, pass or fail, so the
#   data-quality listing shows what was tested and not only what broke.
#   Check categories follow the conformance / completeness / plausibility
#   framework used by OHDSI's Data Quality Dashboard (Kahn et al., 2016).
#
#   Each check
#     1. flags failing rows with a logical vector,
#     2. compares the failing percentage with the protocol threshold,
#     3. stores up to five example rows for the listing,
#     4. returns the table with failing rows removed when the action is "dropped".
#
# Expected inputs
#   Common-model tables from vendorLayoutAdapters.R and thresholds from
#   config/studyParameters.json.
#
# Expected outputs
#   In-memory findings and example tables, written to outputs/listings/ by stage 02.
#
# How to run
#   Not run directly. Called by stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R.

newDataQualityLog <- function() {
  log <- new.env()
  log$findings <- list()
  log$examples <- list()
  log
}

recordCheck <- function(log, sourceName, tableName, checkCategory, checkName, tableData,
                        failingFlag, thresholdPercent, actionTaken, exampleColumns) {
  failingFlag[is.na(failingFlag)] <- FALSE
  rowsChecked <- nrow(tableData)
  rowsFailing <- sum(failingFlag)
  percentFailing <- if (rowsChecked == 0) 0 else round(100 * rowsFailing / rowsChecked, 3)
  status <- if (is.na(thresholdPercent)) "INFO" else if (percentFailing <= thresholdPercent) "PASS" else "FAIL"
  log$findings[[length(log$findings) + 1]] <- data.table::data.table(
    source = sourceName, tableName = tableName, checkCategory = checkCategory, checkName = checkName,
    rowsChecked = rowsChecked, rowsFailing = rowsFailing, percentFailing = percentFailing,
    thresholdPercent = thresholdPercent, status = status,
    actionTaken = if (rowsFailing == 0) "none" else actionTaken)
  if (rowsFailing > 0) {
    exampleRows <- tableData[which(failingFlag)[seq_len(min(5, rowsFailing))], ..exampleColumns]
    exampleRows <- exampleRows[, lapply(.SD, as.character)]
    exampleRows[, `:=`(source = sourceName, tableName = tableName, checkName = checkName)]
    log$examples[[length(log$examples) + 1]] <- exampleRows
  }
  if (actionTaken == "dropped") tableData[!failingFlag] else tableData
}

eventDateChecks <- function(log, sourceName, tableName, events, person, observationPeriod,
                            parameters, closedClaims, exampleColumns) {
  thresholds <- parameters$dataQualityThresholdsPercent
  events <- person[, .(personId, birthYear, deathDate)][events, on = "personId"]

  events <- recordCheck(log, sourceName, tableName, "plausibility", "orphanEventWithoutPerson", events,
                        is.na(events$birthYear) & !events$personId %in% person$personId,
                        0, "dropped", exampleColumns)
  events <- recordCheck(log, sourceName, tableName, "plausibility", "eventBeforeBirth", events,
                        as.integer(format(events$eventDate, "%Y")) < events$birthYear,
                        thresholds$eventBeforeBirth, "dropped", exampleColumns)
  events <- recordCheck(log, sourceName, tableName, "plausibility", "eventAfterDataEnd", events,
                        events$eventDate > parameters$dataEndDate,
                        thresholds$eventAfterDataEnd, "dropped", exampleColumns)
  events <- recordCheck(log, sourceName, tableName, "plausibility", "eventAfterDeath", events,
                        !is.na(events$deathDate) & events$eventDate > events$deathDate + 16,
                        thresholds$eventAfterDeath, "dropped", exampleColumns)
  if (closedClaims) {
    events[, eventRowId := .I]
    inside <- observationPeriod[events, on = .(personId, periodStart <= eventDate, periodEnd >= eventDate),
                                nomatch = 0L, unique(i.eventRowId)]
    events <- recordCheck(log, sourceName, tableName, "conformance", "eventOutsideEnrollment", events,
                          !events$eventRowId %in% inside,
                          thresholds$eventOutsideEnrollment, "dropped", exampleColumns)
    events[, eventRowId := NULL]
  }
  events[, c("birthYear", "deathDate") := NULL]
  events
}

summarizeDataQualityLog <- function(log) {
  list(
    findings = data.table::rbindlist(log$findings, fill = TRUE),
    examples = data.table::rbindlist(log$examples, fill = TRUE)
  )
}
