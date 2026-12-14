# tflNumberFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Production calculation of every number that appears in the TFLs. Each
#   function returns a long table with one row per reported number:
#     tflId, rowKey, columnKey, value (numeric), valueText (listings only)
#   The keys are fixed in docs/tflNumberSpecifications.md, so the independent QC
#   programs can produce the same keys from their own code and the comparison
#   step can match every cell.
#
# Expected inputs
#   ADSL, ADTTE and ADMRD from stage 03 and the study parameters.
#
# Expected outputs
#   In-memory number tables, written to outputs/production/numbers/ by stage 04.
#
# How to run
#   Not run directly. Sourced by stage04_productionTfls/produceTflNumbersAndDisplays.R.

numberRows <- function(tflId, rowKey, columnKey, value) {
  data.table::data.table(tflId = tflId, rowKey = rowKey, columnKey = columnKey,
                         value = as.numeric(value), valueText = NA_character_)
}

namedNumberRows <- function(tflId, rowKey, namedValues) {
  numberRows(tflId, rowKey, names(namedValues), unname(namedValues))
}

numbersDisposition <- function(adsl) {
  enrolled <- adsl[COHORT != "SCREEN FAILURE"]
  columnFor <- function(rows) data.table::fcase(rows$ARMCD == "IO", "IO", rows$ARMCD == "PBO", "PBO", default = "SURV")
  enrolled[, column := columnFor(enrolled)]
  rbindlist(list(
    numberRows("T14.1.1", "screened", "TOTAL", nrow(adsl)),
    numberRows("T14.1.1", "landmarkNotEvaluable", "TOTAL", sum(adsl$COHORT == "SCREEN FAILURE")),
    numberRows("T14.1.1", "landmarkPositive", "TOTAL", sum(adsl$INVLAND == "POSITIVE")),
    numberRows("T14.1.1", "landmarkNegative", "TOTAL", sum(adsl$INVLAND == "NEGATIVE")),
    enrolled[, numberRows("T14.1.1", "enrolled", column, .N), by = column][, column := NULL],
    enrolled[, numberRows("T14.1.1", paste0("status:", EOSSTT), column, .N), by = .(column, EOSSTT)][, c("column", "EOSSTT") := NULL]
  ))
}

numbersDemographics <- function(adsl) {
  itt <- adsl[ITTFL == "Y"]
  itt[, column := ARMCD]
  stacked <- rbind(itt, data.table::copy(itt)[, column := "TOTAL"])
  categorical <- function(variable) {
    stacked[, .(value = .N), by = c("column", variable)][, numberRows("T14.1.2", paste0(variable, ":", get(variable)), column, value)]
  }
  rbindlist(list(
    stacked[, numberRows("T14.1.2", "N", column, .N), by = column][, column := NULL],
    stacked[, numberRows("T14.1.2", "ageMedian", column, stats::median(AGE)), by = column][, column := NULL],
    stacked[, numberRows("T14.1.2", "ageMinimum", column, min(AGE)), by = column][, column := NULL],
    stacked[, numberRows("T14.1.2", "ageMaximum", column, max(AGE)), by = column][, column := NULL],
    categorical("SEX"), categorical("STAGE"), categorical("HISTOL"), categorical("PDL1"), categorical("SMOKSTAT")
  ))
}

numbersSurvivalByArm <- function(adtte, parameterCode, tflId, parameters) {
  data <- adtte[PARAMCD == parameterCode & ITTFL == "Y"]
  data[, treated := as.integer(ARMCD == "IO")]
  byArm <- rbindlist(lapply(c("IO", "PBO"), function(armCode) {
    rows <- data[ARMCD == armCode]
    summary <- kaplanMeierSummary(rows$AVAL, 1 - rows$CNSR, parameters$survivalRateMonths, parameters$confidenceLevel)
    rbindlist(list(
      numberRows(tflId, "N", armCode, nrow(rows)),
      numberRows(tflId, "events", armCode, sum(rows$CNSR == 0)),
      numberRows(tflId, "censored", armCode, sum(rows$CNSR == 1)),
      if (parameterCode == "DFS") numberRows(tflId, "eventsRecurrence", armCode, sum(rows$EVNTDESC %in% "RECURRENCE")),
      if (parameterCode == "DFS") numberRows(tflId, "eventsDeathWithoutRecurrence", armCode,
                                             sum(rows$EVNTDESC %in% "DEATH WITHOUT RECURRENCE")),
      namedNumberRows(tflId, "km", summary)[, columnKey := paste0(columnKey, ":", armCode)]
    ))
  }))
  byArm[rowKey == "km", `:=`(rowKey = sub(":.*", "", columnKey), columnKey = sub(".*:", "", columnKey))]
  cox <- coxSummary(data$AVAL, 1 - data$CNSR, data$treated, data$STRATUM, parameters$confidenceLevel)
  rbindlist(list(byArm,
                 namedNumberRows(tflId, "stratifiedComparison", cox),
                 numberRows(tflId, "stratifiedComparison", "logRankP",
                            stratifiedLogRankP(data$AVAL, 1 - data$CNSR, data$treated, data$STRATUM))))
}

numbersDfsSubgroups <- function(adtte, adsl, parameters) {
  data <- adtte[PARAMCD == "DFS" & ITTFL == "Y"]
  data <- adsl[, .(USUBJID, SEX, AGE)][data, on = "USUBJID"]
  data[, `:=`(treated = as.integer(ARMCD == "IO"), AGEGR = ifelse(AGE < 65, "Age <65", "Age >=65"))]
  subgroupColumns <- c(STAGEGR = "Stage", PDL1GR = "PD-L1", HISTOL = "Histology", SEX = "Sex", AGEGR = "Age")
  rows <- list()
  for (variable in names(subgroupColumns)) {
    for (level in sort(unique(data[[variable]]))) {
      subset <- data[get(variable) == level]
      rowKey <- paste0(variable, ":", level)
      rows[[length(rows) + 1]] <- numberRows("T14.2.2", rowKey, c("nIO", "nPBO", "events"),
                                             c(sum(subset$ARMCD == "IO"), sum(subset$ARMCD == "PBO"), sum(subset$CNSR == 0)))
      estimable <- nrow(subset) >= parameters$minimumSubgroupSize &&
        all(table(factor(subset$treated[subset$CNSR == 0], levels = 0:1)) >= 1)
      if (estimable) {
        cox <- coxSummary(subset$AVAL, 1 - subset$CNSR, subset$treated, NULL, parameters$confidenceLevel)
        rows[[length(rows) + 1]] <- namedNumberRows("T14.2.2", rowKey, cox[c("hazardRatio", "hazardRatioLower", "hazardRatioUpper")])
      }
    }
  }
  rbindlist(rows)
}

landmarkConcordanceCounts <- function(adsl) {
  concordance <- adsl[CONCFL == "Y"]
  c(bothPositive = sum(concordance$INVLAND == "POSITIVE" & concordance$CMPLAND == "POSITIVE"),
    investigationalOnlyPositive = sum(concordance$INVLAND == "POSITIVE" & concordance$CMPLAND == "NEGATIVE"),
    comparatorOnlyPositive = sum(concordance$INVLAND == "NEGATIVE" & concordance$CMPLAND == "POSITIVE"),
    bothNegative = sum(concordance$INVLAND == "NEGATIVE" & concordance$CMPLAND == "NEGATIVE"))
}

numbersConcordance <- function(adsl, parameters) {
  counts <- landmarkConcordanceCounts(adsl)
  total <- sum(counts)
  positiveAgreement <- wilsonInterval(counts[["bothPositive"]], counts[["bothPositive"]] + counts[["comparatorOnlyPositive"]],
                                      parameters$confidenceLevel)
  negativeAgreement <- wilsonInterval(counts[["bothNegative"]], counts[["bothNegative"]] + counts[["investigationalOnlyPositive"]],
                                      parameters$confidenceLevel)
  overallAgreement <- wilsonInterval(counts[["bothPositive"]] + counts[["bothNegative"]], total, parameters$confidenceLevel)
  kappa <- cohenKappa(counts[["bothPositive"]], counts[["investigationalOnlyPositive"]],
                      counts[["comparatorOnlyPositive"]], counts[["bothNegative"]], parameters$confidenceLevel)
  rbindlist(list(
    namedNumberRows("T14.3.1", "counts", c(counts, total = total)),
    namedNumberRows("T14.3.1", "positivePercentAgreement", positiveAgreement),
    namedNumberRows("T14.3.1", "negativePercentAgreement", negativeAgreement),
    namedNumberRows("T14.3.1", "overallPercentAgreement", overallAgreement),
    namedNumberRows("T14.3.1", "kappa", kappa)))
}

clinicalPerformanceData <- function(adtte, parameters) {
  data <- adtte[PARAMCD == "DFS" & CLINPFL == "Y"]
  data[, outcomeStatus := data.table::fcase(
    CNSR == 0 & AVAL <= parameters$landmarkRecurrenceMonths, "event",
    AVAL >= parameters$landmarkRecurrenceMonths, "noEvent",
    default = "notEvaluable")]
  data
}

numbersClinicalPerformance <- function(adtte, parameters) {
  data <- clinicalPerformanceData(adtte, parameters)
  evaluable <- data[outcomeStatus != "notEvaluable"]
  truePositive <- sum(evaluable$INVLAND == "POSITIVE" & evaluable$outcomeStatus == "event")
  falsePositive <- sum(evaluable$INVLAND == "POSITIVE" & evaluable$outcomeStatus == "noEvent")
  falseNegative <- sum(evaluable$INVLAND == "NEGATIVE" & evaluable$outcomeStatus == "event")
  trueNegative <- sum(evaluable$INVLAND == "NEGATIVE" & evaluable$outcomeStatus == "noEvent")
  data[, positive := as.integer(INVLAND == "POSITIVE")]
  cox <- coxSummary(data$AVAL, 1 - data$CNSR, data$positive, NULL, parameters$confidenceLevel)
  kmPositive <- kaplanMeierSummary(data[positive == 1, AVAL], 1 - data[positive == 1, CNSR], parameters$landmarkRecurrenceMonths,
                                   parameters$confidenceLevel)
  kmNegative <- kaplanMeierSummary(data[positive == 0, AVAL], 1 - data[positive == 0, CNSR], parameters$landmarkRecurrenceMonths,
                                   parameters$confidenceLevel)
  rbindlist(list(
    namedNumberRows("T14.3.2", "counts", c(population = nrow(data), notEvaluable = sum(data$outcomeStatus == "notEvaluable"),
                                           truePositive = truePositive, falsePositive = falsePositive,
                                           falseNegative = falseNegative, trueNegative = trueNegative)),
    namedNumberRows("T14.3.2", "clinicalSensitivity", wilsonInterval(truePositive, truePositive + falseNegative, parameters$confidenceLevel)),
    namedNumberRows("T14.3.2", "clinicalSpecificity", wilsonInterval(trueNegative, trueNegative + falsePositive, parameters$confidenceLevel)),
    namedNumberRows("T14.3.2", "positivePredictiveValue", wilsonInterval(truePositive, truePositive + falsePositive, parameters$confidenceLevel)),
    namedNumberRows("T14.3.2", "negativePredictiveValue", wilsonInterval(trueNegative, trueNegative + falseNegative, parameters$confidenceLevel)),
    namedNumberRows("T14.3.2", "dfsHazardRatioPositiveVsNegative", cox[c("hazardRatio", "hazardRatioLower", "hazardRatioUpper")]),
    namedNumberRows("T14.3.2", "dfsRateAt24MonthsPositive", kmPositive[c("rate", "rateLower", "rateUpper")]),
    namedNumberRows("T14.3.2", "dfsRateAt24MonthsNegative", kmNegative[c("rate", "rateLower", "rateUpper")])))
}

numbersLeadTime <- function(adtte, admrd, parameters) {
  recurrences <- adtte[PARAMCD == "DFS" & EVNTDESC %in% "RECURRENCE" & COHORT != "SCREEN FAILURE", .(USUBJID, recurrenceDate = ADT)]
  surveillance <- admrd[PARAMCD == "CTDNAINV" & LANDFL == "N", .(USUBJID, ADT, AVALC)]
  surveillance <- recurrences[surveillance, on = "USUBJID", nomatch = 0L][ADT <= recurrenceDate]
  testedBefore <- unique(surveillance$USUBJID)
  firstPositive <- surveillance[AVALC == "POSITIVE", .(firstPositiveDate = min(ADT)), by = .(USUBJID, recurrenceDate)]
  firstPositive[, leadMonths := as.numeric(recurrenceDate - firstPositiveDate) / parameters$monthLengthDays]
  leadMonths <- firstPositive$leadMonths
  namedNumberRows("T14.3.3", "leadTime", c(
    recurrences = nrow(recurrences), recurrencesWithSurveillanceTest = length(testedBefore),
    molecularBeforeRadiological = nrow(firstPositive),
    median = stats::median(leadMonths), q1 = stats::quantile(leadMonths, 0.25, names = FALSE),
    q3 = stats::quantile(leadMonths, 0.75, names = FALSE), minimum = min(leadMonths), maximum = max(leadMonths)))
}

numbersDiscordantListing <- function(adsl, adtte) {
  discordant <- adsl[CONCFL == "Y" & INVLAND != CMPLAND, .(USUBJID, INVLAND, CMPLAND, MTMLAND, COHORT)]
  dfs <- adtte[PARAMCD == "DFS", .(USUBJID, DFSSTATUS = ifelse(CNSR == 0, EVNTDESC, "CENSORED"))]
  discordant <- dfs[discordant, on = "USUBJID"]
  discordant[, DFSSTATUS := data.table::fifelse(is.na(DFSSTATUS), "NOT ENROLLED", DFSSTATUS)]
  long <- data.table::melt(discordant[, lapply(.SD, as.character)], id.vars = "USUBJID",
                           variable.name = "columnKey", value.name = "valueText", variable.factor = FALSE)
  long[, .(tflId = "L16.2.1", rowKey = USUBJID, columnKey, value = NA_real_, valueText)]
}
