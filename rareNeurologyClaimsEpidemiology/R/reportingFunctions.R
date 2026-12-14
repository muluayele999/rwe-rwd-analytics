# reportingFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Turns analyst-only results into releasable tables, figures and listings.
#     suppressSmallCells()       primary suppression: any count from 1 to
#                                threshold minus 1 is shown as "<11", and every
#                                rate, percentage or interval computed from that
#                                count is blanked
#     suppressComplementary()    secondary suppression inside a group whose
#                                total is published: when one cell is hidden, the
#                                next smallest cell is hidden too, so the hidden
#                                value cannot be recovered by subtraction
#     formatNumber(), formatCountPercent(), formatEstimateInterval()
#                                fixed display formats used in every table
#     addTableToReport(), addFigureToReport()
#                                write numbered TFLs with SAP section, source
#                                script and footnotes into the Word report
#
# Expected inputs
#   Result tables from data/derived/results/ and the small-cell threshold from
#   config/studyParameters.json.
#
# Expected outputs
#   In-memory formatted tables and a suppression log, written by stage 07.
#
# How to run
#   Not run directly. Called by stage07_reportingOutputs/produceTablesFiguresListings.R.

suppressionLog <- new.env()
suppressionLog$rows <- list()

isSmallCount <- function(values, threshold) !is.na(values) & values > 0 & values < threshold

suppressSmallCells <- function(tableData, tflId, countColumns, dependentColumns, threshold) {
  tableData <- data.table::copy(tableData)
  rowSuppressed <- rep(FALSE, nrow(tableData))
  for (columnName in countColumns) {
    small <- isSmallCount(tableData[[columnName]], threshold)
    if (any(small)) {
      suppressionLog$rows[[length(suppressionLog$rows) + 1]] <- data.table::data.table(
        tflId = tflId, column = columnName, cellsSuppressed = sum(small), reason = sprintf("count below %d", threshold))
    }
    rowSuppressed <- rowSuppressed | small
  }
  tableData[, (c(countColumns, dependentColumns)) := lapply(.SD, as.character), .SDcols = c(countColumns, dependentColumns)]
  for (columnName in countColumns) {
    originalValues <- suppressWarnings(as.numeric(tableData[[columnName]]))
    tableData[isSmallCount(originalValues, threshold), (columnName) := sprintf("<%d", threshold)]
  }
  if (length(dependentColumns) > 0) {
    tableData[rowSuppressed, (dependentColumns) := "suppressed"]
  }
  tableData
}

suppressComplementary <- function(tableData, tflId, groupColumn, countColumn, threshold) {
  tableData <- data.table::copy(tableData)
  tableData[, numericCount := suppressWarnings(as.numeric(get(countColumn)))]
  tableData[, isHidden := grepl("^<", get(countColumn))]
  tableData[, rowNumber := .I]
  extraRows <- tableData[, {
    if (sum(isHidden) == 1 && .N > 1) {
      visible <- which(!isHidden)
      .(rowNumber = rowNumber[visible[which.min(numericCount[visible])]])
    } else {
      .(rowNumber = integer(0))
    }
  }, by = groupColumn]$rowNumber
  if (length(extraRows) > 0) {
    tableData[rowNumber %in% extraRows, (countColumn) := "suppressed (complementary)"]
    suppressionLog$rows[[length(suppressionLog$rows) + 1]] <- data.table::data.table(
      tflId = tflId, column = countColumn, cellsSuppressed = length(extraRows),
      reason = "complementary suppression to protect a hidden cell")
  }
  tableData[, c("numericCount", "isHidden", "rowNumber") := NULL]
  tableData
}

formatNumber <- function(values, digits) {
  numericValues <- suppressWarnings(as.numeric(values))
  ifelse(is.na(numericValues), ifelse(is.na(values), "", as.character(values)),
         formatC(numericValues, format = "f", digits = digits, big.mark = ","))
}

formatEstimateInterval <- function(estimate, lower, upper, digits) {
  hidden <- as.character(estimate) %in% "suppressed"
  estimateValue <- suppressWarnings(as.numeric(estimate))
  lowerValue <- suppressWarnings(as.numeric(lower))
  upperValue <- suppressWarnings(as.numeric(upper))
  formatted <- sprintf("%s (%s, %s)",
                       ifelse(is.na(estimateValue), "NR", formatNumber(estimateValue, digits)),
                       ifelse(is.na(lowerValue), "NE", formatNumber(lowerValue, digits)),
                       ifelse(is.na(upperValue), "NE", formatNumber(upperValue, digits)))
  formatted[hidden] <- "suppressed"
  formatted
}

formatCountPercent <- function(count, denominator, threshold) {
  numericCount <- suppressWarnings(as.numeric(count))
  numericDenominator <- suppressWarnings(as.numeric(denominator))
  result <- sprintf("%s (%.1f%%)", formatNumber(numericCount, 0), 100 * numericCount / numericDenominator)
  result[isSmallCount(numericCount, threshold)] <- sprintf("<%d", threshold)
  result[is.na(numericDenominator)] <- "suppressed"
  result
}

newReport <- function(parameters, freezeManifest) {
  report <- officer::read_docx()
  landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"),
                                     page_margins = officer::page_mar(top = 0.7, bottom = 0.7, left = 0.7, right = 0.7))
  report <- officer::body_set_default_section(report, landscape)
  report <- addHeading(report, parameters$studyTitle, 16)
  report <- addHeading(report, "Tables, figures and listings", 13)
  report <- officer::body_add_par(report, sprintf(
    "Protocol version %s. Statistical analysis plan version %s. Data freeze %s, frozen %s.",
    parameters$protocolVersion, parameters$statisticalAnalysisPlanVersion,
    freezeManifest$freezeLabel, freezeManifest$frozenAt), style = "Normal")
  report <- officer::body_add_par(report, paste(
    "All data in this report are synthetic and were generated by code. The population was enriched for five rare",
    "neurological conditions so that the methods can be shown with workable counts. No estimate in this report",
    "describes any real population, product or data vendor."), style = "Normal")
  report <- officer::body_add_par(report, sprintf(
    "Cells with counts from 1 to %d are shown as <%d, and rates, percentages and intervals derived from them are suppressed.",
    parameters$smallCellThreshold - 1, parameters$smallCellThreshold), style = "Normal")
  report
}

addHeading <- function(report, text, fontSize) {
  officer::body_add_fpar(report, officer::fpar(officer::ftext(
    text, officer::fp_text(bold = TRUE, font.size = fontSize, font.family = "Calibri"))))
}

addTableToReport <- function(report, tflId, title, sapSection, producingScript, tableData, footnotes = character(0)) {
  report <- officer::body_add_break(report)
  report <- addHeading(report, sprintf("%s. %s", tflId, title), 12)
  report <- officer::body_add_par(report, sprintf("SAP section %s. Produced by %s.", sapSection, producingScript), style = "Normal")
  tableData <- tableData[, lapply(.SD, as.character)]
  table <- flextable::flextable(tableData)
  table <- flextable::fontsize(table, size = 8, part = "all")
  table <- flextable::theme_booktabs(table)
  table <- flextable::set_table_properties(table, width = 1, layout = "autofit")
  report <- flextable::body_add_flextable(report, table)
  for (footnote in footnotes) report <- officer::body_add_par(report, footnote, style = "Normal")
  report
}

addFigureToReport <- function(report, tflId, title, sapSection, producingScript, imagePath, footnotes = character(0)) {
  report <- officer::body_add_break(report)
  report <- addHeading(report, sprintf("%s. %s", tflId, title), 12)
  report <- officer::body_add_par(report, sprintf("SAP section %s. Produced by %s.", sapSection, producingScript), style = "Normal")
  report <- officer::body_add_img(report, src = imagePath, width = 8, height = 5)
  for (footnote in footnotes) report <- officer::body_add_par(report, footnote, style = "Normal")
  report
}
