# tflDisplayFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Builds the display layout of each TFL from the production number tables only,
#   so every figure shown in the CSR is a number that the QC comparison has
#   checked. Also draws the two Kaplan-Meier figures.
#
# Expected inputs
#   Number tables from R/tflNumberFunctions.R; ADTTE for the figures.
#
# Expected outputs
#   In-memory display tables and ggplot objects written by stage 04.
#
# How to run
#   Not run directly. Sourced by stage04_productionTfls/produceTflNumbersAndDisplays.R.

valueOf <- function(numbers, wantedRow, wantedColumn) {
  found <- numbers$value[numbers$rowKey == wantedRow & numbers$columnKey == wantedColumn]
  if (length(found) == 0) NA_real_ else found[1]
}

formatFixed <- function(value, digits) ifelse(is.na(value), "NE", formatC(value, format = "f", digits = digits))
formatInterval <- function(estimate, lower, upper, digits, scale = 1) {
  sprintf("%s (%s, %s)", ifelse(is.na(estimate), "NR", formatFixed(scale * estimate, digits)),
          formatFixed(scale * lower, digits), formatFixed(scale * upper, digits))
}
formatPValue <- function(pValue) ifelse(pValue < 0.0001, "<0.0001", formatC(pValue, format = "f", digits = 4))
formatCountPercent <- function(count, denominator) {
  count[is.na(count)] <- 0
  sprintf("%d (%.1f%%)", as.integer(count), 100 * count / denominator)
}

displayDisposition <- function(numbers) {
  columns <- c("IO", "PBO", "SURV")
  statusRows <- unique(numbers[grepl("^status:", rowKey), rowKey])
  enrolledRow <- vapply(columns, function(column) as.character(valueOf(numbers, "enrolled", column)), character(1))
  rows <- list(
    data.table::data.table(Category = "Screened", Total = as.character(valueOf(numbers, "screened", "TOTAL"))),
    data.table::data.table(Category = "Landmark MRD not evaluable (screen failure)", Total = as.character(valueOf(numbers, "landmarkNotEvaluable", "TOTAL"))),
    data.table::data.table(Category = "Landmark MRD positive", Total = as.character(valueOf(numbers, "landmarkPositive", "TOTAL"))),
    data.table::data.table(Category = "Landmark MRD negative", Total = as.character(valueOf(numbers, "landmarkNegative", "TOTAL"))))
  header <- data.table::rbindlist(rows)
  body <- data.table::rbindlist(lapply(c("enrolled", statusRows), function(rowKey) {
    data.table::data.table(Category = ifelse(rowKey == "enrolled", "Randomized or enrolled", sub("status:", "  ", rowKey)),
                           IO = as.character(valueOf(numbers, rowKey, "IO")), PBO = as.character(valueOf(numbers, rowKey, "PBO")),
                           SURV = as.character(valueOf(numbers, rowKey, "SURV")))
  }))
  body[is.na(body) | body == "NA"] <- "0"
  data.table::setnames(body, c("IO", "PBO", "SURV"), c("Immunotherapy + chemotherapy", "Placebo + chemotherapy", "Surveillance (MRD-negative)"))
  data.table::rbindlist(list(header, body), fill = TRUE)[, lapply(.SD, function(x) ifelse(is.na(x), "", x))]
}

displayDemographics <- function(numbers) {
  columns <- c(IO = "Immunotherapy + chemotherapy", PBO = "Placebo + chemotherapy", TOTAL = "Total")
  denominators <- vapply(names(columns), function(column) valueOf(numbers, "N", column), numeric(1))
  makeRow <- function(label, formatter) {
    values <- vapply(names(columns), formatter, character(1))
    data.table::as.data.table(c(list(Characteristic = label), as.list(stats::setNames(values, columns))))
  }
  rows <- list(
    makeRow("Patients, n", function(column) as.character(denominators[[column]])),
    makeRow("Age, median (min, max)", function(column) sprintf("%s (%s, %s)", valueOf(numbers, "ageMedian", column),
                                                               valueOf(numbers, "ageMinimum", column), valueOf(numbers, "ageMaximum", column))))
  categoryKeys <- unique(numbers[grepl(":", rowKey), rowKey])
  for (variable in c("SEX", "STAGE", "HISTOL", "PDL1", "SMOKSTAT")) {
    labels <- c(SEX = "Sex", STAGE = "Pathological stage", HISTOL = "Histology", PDL1 = "PD-L1 tumor proportion score", SMOKSTAT = "Smoking status")
    rows[[length(rows) + 1]] <- makeRow(labels[[variable]], function(column) "")
    for (key in sort(categoryKeys[startsWith(categoryKeys, paste0(variable, ":"))])) {
      rows[[length(rows) + 1]] <- makeRow(paste0("  ", sub(".*:", "", key)),
                                          function(column) formatCountPercent(valueOf(numbers, key, column), denominators[[column]]))
    }
  }
  data.table::rbindlist(rows)
}

displaySurvivalByArm <- function(numbers, endpointLabel, includeEventTypes) {
  arms <- c(IO = "Immunotherapy + chemotherapy", PBO = "Placebo + chemotherapy")
  makeRow <- function(label, formatter) {
    data.table::as.data.table(c(list(Statistic = label), as.list(stats::setNames(vapply(names(arms), formatter, character(1)), arms))))
  }
  rows <- list(
    makeRow("Patients", function(arm) as.character(valueOf(numbers, "N", arm))),
    makeRow(sprintf("%s events, n (%%)", endpointLabel), function(arm) formatCountPercent(valueOf(numbers, "events", arm), valueOf(numbers, "N", arm))))
  if (includeEventTypes) {
    rows[[length(rows) + 1]] <- makeRow("  Recurrence", function(arm) as.character(valueOf(numbers, "eventsRecurrence", arm)))
    rows[[length(rows) + 1]] <- makeRow("  Death without recurrence", function(arm) as.character(valueOf(numbers, "eventsDeathWithoutRecurrence", arm)))
  }
  rows[[length(rows) + 1]] <- makeRow("Censored", function(arm) as.character(valueOf(numbers, "censored", arm)))
  rows[[length(rows) + 1]] <- makeRow("Median, months (95% CI)", function(arm) formatInterval(
    valueOf(numbers, "median", arm), valueOf(numbers, "medianLower", arm), valueOf(numbers, "medianUpper", arm), 1))
  rows[[length(rows) + 1]] <- makeRow("Rate at 24 months, % (95% CI)", function(arm) formatInterval(
    valueOf(numbers, "rate", arm), valueOf(numbers, "rateLower", arm), valueOf(numbers, "rateUpper", arm), 1, 100))
  comparison <- function(key) valueOf(numbers, "stratifiedComparison", key)
  rows[[length(rows) + 1]] <- data.table::data.table(
    Statistic = "Stratified hazard ratio (95% CI)",
    `Immunotherapy + chemotherapy` = formatInterval(comparison("hazardRatio"), comparison("hazardRatioLower"), comparison("hazardRatioUpper"), 2),
    `Placebo + chemotherapy` = "Reference")
  rows[[length(rows) + 1]] <- data.table::data.table(
    Statistic = "Stratified log-rank p-value",
    `Immunotherapy + chemotherapy` = formatPValue(comparison("logRankP")), `Placebo + chemotherapy` = "")
  data.table::rbindlist(rows)
}

displaySubgroups <- function(numbers) {
  keys <- unique(numbers$rowKey)
  data.table::rbindlist(lapply(keys, function(key) data.table::data.table(
    Subgroup = sub(".*:", "", key), Variable = sub(":.*", "", key),
    `n (IO / placebo)` = sprintf("%d / %d", as.integer(valueOf(numbers, key, "nIO")), as.integer(valueOf(numbers, key, "nPBO"))),
    Events = as.character(valueOf(numbers, key, "events")),
    `Hazard ratio (95% CI)` = if (is.na(valueOf(numbers, key, "hazardRatio"))) "NE" else
      formatInterval(valueOf(numbers, key, "hazardRatio"), valueOf(numbers, key, "hazardRatioLower"), valueOf(numbers, key, "hazardRatioUpper"), 2))))
}

displayConcordance <- function(numbers) {
  count <- function(key) as.integer(valueOf(numbers, "counts", key))
  agreement <- function(row) formatInterval(valueOf(numbers, row, "estimate"), valueOf(numbers, row, "lower"), valueOf(numbers, row, "upper"), 1, 100)
  data.table::data.table(
    Measure = c("Investigational + / comparator +", "Investigational + / comparator -", "Investigational - / comparator +",
                "Investigational - / comparator -", "Total evaluable by both assays", "Positive percent agreement, % (95% CI)",
                "Negative percent agreement, % (95% CI)", "Overall percent agreement, % (95% CI)", "Cohen's kappa (95% CI)"),
    Value = c(count("bothPositive"), count("investigationalOnlyPositive"), count("comparatorOnlyPositive"), count("bothNegative"),
              count("total"), agreement("positivePercentAgreement"), agreement("negativePercentAgreement"),
              agreement("overallPercentAgreement"),
              formatInterval(valueOf(numbers, "kappa", "estimate"), valueOf(numbers, "kappa", "lower"), valueOf(numbers, "kappa", "upper"), 3)))
}

displayClinicalPerformance <- function(numbers) {
  count <- function(key) as.character(as.integer(valueOf(numbers, "counts", key)))
  measure <- function(row, scale = 100, digits = 1) formatInterval(valueOf(numbers, row, "estimate"), valueOf(numbers, row, "lower"),
                                                                    valueOf(numbers, row, "upper"), digits, scale)
  data.table::data.table(
    Measure = c("Clinical performance population", "Not evaluable at 24 months (censored earlier)", "True positive", "False positive",
                "False negative", "True negative", "Clinical sensitivity, % (95% CI)", "Clinical specificity, % (95% CI)",
                "Positive predictive value, % (95% CI)", "Negative predictive value, % (95% CI)",
                "DFS hazard ratio, MRD positive vs negative (95% CI)", "24-month DFS rate, MRD positive, % (95% CI)",
                "24-month DFS rate, MRD negative, % (95% CI)"),
    Value = c(count("population"), count("notEvaluable"), count("truePositive"), count("falsePositive"), count("falseNegative"),
              count("trueNegative"), measure("clinicalSensitivity"), measure("clinicalSpecificity"),
              measure("positivePredictiveValue"), measure("negativePredictiveValue"),
              formatInterval(valueOf(numbers, "dfsHazardRatioPositiveVsNegative", "hazardRatio"),
                             valueOf(numbers, "dfsHazardRatioPositiveVsNegative", "hazardRatioLower"),
                             valueOf(numbers, "dfsHazardRatioPositiveVsNegative", "hazardRatioUpper"), 2),
              formatInterval(valueOf(numbers, "dfsRateAt24MonthsPositive", "rate"), valueOf(numbers, "dfsRateAt24MonthsPositive", "rateLower"),
                             valueOf(numbers, "dfsRateAt24MonthsPositive", "rateUpper"), 1, 100),
              formatInterval(valueOf(numbers, "dfsRateAt24MonthsNegative", "rate"), valueOf(numbers, "dfsRateAt24MonthsNegative", "rateLower"),
                             valueOf(numbers, "dfsRateAt24MonthsNegative", "rateUpper"), 1, 100)))
}

displayLeadTime <- function(numbers) {
  lead <- function(key) valueOf(numbers, "leadTime", key)
  data.table::data.table(
    Measure = c("Radiological recurrences", "With at least one surveillance ctDNA test before recurrence",
                "Molecular recurrence before radiological recurrence, n (%)", "Lead time, months, median (Q1, Q3)",
                "Lead time, months, range"),
    Value = c(as.character(lead("recurrences")), as.character(lead("recurrencesWithSurveillanceTest")),
              formatCountPercent(lead("molecularBeforeRadiological"), lead("recurrencesWithSurveillanceTest")),
              sprintf("%s (%s, %s)", formatFixed(lead("median"), 1), formatFixed(lead("q1"), 1), formatFixed(lead("q3"), 1)),
              sprintf("%s to %s", formatFixed(lead("minimum"), 1), formatFixed(lead("maximum"), 1))))
}

displayDiscordantListing <- function(numbers) {
  wide <- data.table::dcast(numbers, rowKey ~ columnKey, value.var = "valueText")
  data.table::setnames(wide, "rowKey", "USUBJID")
  wide[, .(`Subject` = USUBJID, `Investigational` = INVLAND, `Comparator` = CMPLAND, `MTM/mL` = MTMLAND,
           Cohort = COHORT, `DFS status` = DFSSTATUS)]
}

kaplanMeierPlot <- function(data, groupColumn, groupLabels, title) {
  fit <- survival::survfit(survival::Surv(AVAL, 1 - CNSR) ~ group, data = data[, .(AVAL, CNSR, group = get(groupColumn))])
  curve <- data.table::data.table(time = fit$time, survival = fit$surv,
                                  group = rep(sub("group=", "", names(fit$strata)), fit$strata), censored = fit$n.censor > 0)
  starts <- data.table::data.table(time = 0, survival = 1, group = unique(curve$group), censored = FALSE)
  curve <- data.table::rbindlist(list(starts, curve))
  curve[, group := groupLabels[group]]
  ggplot2::ggplot(curve, ggplot2::aes(time, survival, colour = group)) +
    ggplot2::geom_step() +
    ggplot2::geom_point(data = curve[censored == TRUE], shape = 3, size = 1.2) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Months from randomization or enrollment", y = "Disease-free survival probability", colour = NULL, title = title) +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
}
