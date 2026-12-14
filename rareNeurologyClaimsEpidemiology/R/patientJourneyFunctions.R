# patientJourneyFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Patient journey analyses for SAP section 7.
#     describeDiagnosticDelay()       days from the first presenting-symptom code
#                                     (within 1,095 days before index, inside the
#                                     same observation period) to the index date
#     estimateTimeToTreatment()       Kaplan-Meier time from index to first
#                                     disease-specific therapy, censored at the end
#                                     of follow-up or death
#     describeTreatmentPathways()     first and second distinct therapy class
#     describeIntrathecalMaintenance() interval between maintenance administrations
#                                     after the loading doses, against the protocol
#                                     target interval and tolerance
#     estimateSurvivalFromIndex()     Kaplan-Meier time from index to death, run
#                                     only where the source records death
#
# Expected inputs
#   Frozen common-model tables and case-finding results from stage 04.
#
# Expected outputs
#   In-memory result tables and survival curve data written by stage 06.
#
# How to run
#   Not run directly. Called by stage06_patientJourney/describePatientJourneys.R.

describeDiagnosticDelay <- function(incidentCases, diagnosisEvent, codeLists, symptomLookbackDays) {
  symptomCodes <- codeLists[role == "presenting_symptom", .(phenotype, diagnosisCode = code)]
  symptoms <- diagnosisEvent[diagnosisCode %in% symptomCodes$diagnosisCode, .(personId, diagnosisCode, eventDate)]
  symptoms <- symptomCodes[symptoms, on = "diagnosisCode", allow.cartesian = TRUE]
  candidates <- incidentCases[, .(personId, phenotype, indexDate, periodStart)]
  matched <- symptoms[candidates, on = .(personId, phenotype), nomatch = 0L]
  matched <- matched[eventDate < indexDate & eventDate >= pmax(indexDate - symptomLookbackDays, periodStart)]
  firstSymptom <- matched[, .(firstSymptomDate = min(eventDate)), by = .(personId, phenotype, indexDate)]
  firstSymptom[, delayDays := as.numeric(indexDate - firstSymptomDate)]
  summary <- incidentCases[, .(incidentCases = .N), by = phenotype]
  delays <- firstSymptom[, .(
    casesWithSymptomCode = .N,
    medianDelayDays = stats::median(delayDays),
    q1DelayDays = stats::quantile(delayDays, 0.25, names = FALSE),
    q3DelayDays = stats::quantile(delayDays, 0.75, names = FALSE)), by = phenotype]
  delays[summary, on = "phenotype"][order(phenotype)]
}

estimateTimeToTreatment <- function(incidentCases, therapyEvent, codeLists, confidenceLevel) {
  therapyClasses <- codeLists[role == "disease_specific_therapy", .(phenotype, therapyClass = code)]
  therapy <- therapyClasses[therapyEvent[, .(personId, therapyClass, eventDate)], on = "therapyClass",
                            nomatch = 0L, allow.cartesian = TRUE]
  candidates <- incidentCases[, .(personId, phenotype, indexDate, followUpEndDate)]
  firstTherapy <- therapy[candidates, on = .(personId, phenotype), nomatch = 0L][
    eventDate >= indexDate - 30, .(firstTherapyDate = min(eventDate)), by = .(personId, phenotype)]
  analysis <- firstTherapy[candidates, on = .(personId, phenotype)]
  analysis[, treated := !is.na(firstTherapyDate) & firstTherapyDate <= followUpEndDate]
  analysis[, timeDays := data.table::fifelse(treated, pmax(0, as.numeric(firstTherapyDate - indexDate)),
                                             pmax(0, as.numeric(followUpEndDate - indexDate)))]
  fitSurvival(analysis, eventColumn = "treated", horizonDays = 365, confidenceLevel = confidenceLevel,
              horizonLabel = "probabilityTreatedBy12Months", invertProbability = TRUE)
}

fitSurvival <- function(analysis, eventColumn, horizonDays, confidenceLevel, horizonLabel, invertProbability) {
  summaries <- list()
  curves <- list()
  for (phenotypeName in sort(unique(analysis$phenotype))) {
    subset <- analysis[phenotype == phenotypeName]
    fit <- survival::survfit(survival::Surv(timeDays, subset[[eventColumn]]) ~ 1, data = subset,
                             conf.int = confidenceLevel)
    fitTable <- summary(fit)$table
    atHorizon <- summary(fit, times = horizonDays, extend = TRUE)
    probability <- if (invertProbability) 1 - atHorizon$surv else atHorizon$surv
    lower <- if (invertProbability) 1 - atHorizon$upper else atHorizon$lower
    upper <- if (invertProbability) 1 - atHorizon$lower else atHorizon$upper
    summaries[[phenotypeName]] <- data.table::data.table(
      phenotype = phenotypeName, persons = nrow(subset), events = sum(subset[[eventColumn]]),
      medianDays = unname(fitTable["median"]),
      medianLowerDays = unname(fitTable[paste0(confidenceLevel, "LCL")]),
      medianUpperDays = unname(fitTable[paste0(confidenceLevel, "UCL")]),
      horizonEstimate = probability, horizonLower = lower, horizonUpper = upper)
    data.table::setnames(summaries[[phenotypeName]], c("horizonEstimate", "horizonLower", "horizonUpper"),
                         paste0(horizonLabel, c("", "Lower", "Upper")))
    curves[[phenotypeName]] <- data.table::data.table(
      phenotype = phenotypeName, timeDays = c(0, fit$time), survivalProbability = c(1, fit$surv),
      numberAtRisk = c(nrow(subset), fit$n.risk))
  }
  list(summary = data.table::rbindlist(summaries), curve = data.table::rbindlist(curves))
}

describeTreatmentPathways <- function(prevalentCases, therapyEvent, codeLists, concurrentWindowDays = 30) {
  therapyClasses <- codeLists[role == "disease_specific_therapy", .(phenotype, therapyClass = code)]
  therapy <- therapyClasses[therapyEvent[, .(personId, therapyClass, eventDate)], on = "therapyClass",
                            nomatch = 0L, allow.cartesian = TRUE]
  therapy <- therapy[prevalentCases[, .(personId, phenotype)], on = .(personId, phenotype), nomatch = 0L]
  starts <- therapy[, .(startDate = min(eventDate)), by = .(personId, phenotype, therapyClass)]
  data.table::setorder(starts, personId, phenotype, startDate)
  pathways <- starts[, {
    firstClass <- therapyClass[1]
    if (.N == 1) {
      list(pathway = firstClass)
    } else {
      gapDays <- as.numeric(startDate[2] - startDate[1])
      connector <- if (gapDays <= concurrentWindowDays) " + " else " then "
      list(pathway = paste0(firstClass, connector, therapyClass[2]))
    }
  }, by = .(personId, phenotype)]
  treatedCounts <- pathways[, .(persons = .N), by = .(phenotype, pathway)]
  totals <- prevalentCases[, .(prevalentCases = .N), by = phenotype]
  treatedTotals <- pathways[, .(everTreated = .N), by = phenotype]
  untreated <- treatedTotals[totals, on = "phenotype"][, .(phenotype, pathway = "No disease-specific therapy observed",
                                                           persons = prevalentCases - data.table::fcoalesce(everTreated, 0L))]
  result <- rbindlist(list(treatedCounts, untreated))
  result <- totals[result, on = "phenotype"]
  result[, percentOfCases := round(100 * persons / prevalentCases, 1)]
  result[order(phenotype, -persons)]
}

describeIntrathecalMaintenance <- function(therapyEvent, therapyClassName, loadingDoses, targetDays, toleranceDays) {
  administrations <- unique(therapyEvent[therapyClass == therapyClassName, .(personId, eventDate)])
  data.table::setorder(administrations, personId, eventDate)
  administrations[, doseNumber := seq_len(.N), by = personId]
  administrations[, intervalDays := as.numeric(eventDate - data.table::shift(eventDate)), by = personId]
  maintenance <- administrations[doseNumber > loadingDoses & !is.na(intervalDays)]
  maintenance[, withinTarget := abs(intervalDays - targetDays) <= toleranceDays]
  perPerson <- maintenance[, .(intervals = .N, intervalsWithinTarget = sum(withinTarget)), by = personId]
  data.table::data.table(
    therapyClass = therapyClassName,
    personsWithAnyAdministration = uniqueN(administrations$personId),
    personsCompletingLoading = sum(administrations[, max(doseNumber), by = personId]$V1 >= loadingDoses),
    personsWithMaintenanceIntervals = nrow(perPerson),
    maintenanceIntervals = nrow(maintenance),
    medianIntervalDays = stats::median(maintenance$intervalDays),
    q1IntervalDays = stats::quantile(maintenance$intervalDays, 0.25, names = FALSE),
    q3IntervalDays = stats::quantile(maintenance$intervalDays, 0.75, names = FALSE),
    percentIntervalsWithinTarget = round(100 * mean(maintenance$withinTarget), 1),
    percentPersonsAllIntervalsWithinTarget = round(100 * mean(perPerson$intervalsWithinTarget == perPerson$intervals), 1),
    targetDays = targetDays, toleranceDays = toleranceDays)
}

estimateSurvivalFromIndex <- function(incidentCases, confidenceLevel) {
  analysis <- incidentCases[, .(personId, phenotype, indexDate, deathDate, followUpEndDate)]
  analysis[, died := !is.na(deathDate) & deathDate <= followUpEndDate + 16]
  analysis[, timeDays := pmax(0, as.numeric(data.table::fifelse(died, deathDate, followUpEndDate) - indexDate))]
  fitSurvival(analysis, eventColumn = "died", horizonDays = 730, confidenceLevel = confidenceLevel,
              horizonLabel = "survivalAt24Months", invertProbability = FALSE)
}
