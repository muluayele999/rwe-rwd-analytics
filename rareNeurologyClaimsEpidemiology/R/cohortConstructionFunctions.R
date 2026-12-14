# cohortConstructionFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Applies the protocol case definitions (SAP section 4) to the frozen data.
#
#   Primary case definition, met on the earliest of
#     A. one inpatient claim with a qualifying diagnosis, or
#     B. two outpatient claims with a qualifying diagnosis on dates 30 to 365
#        days apart, or
#     C. one qualifying diagnosis plus a disease-specific therapy from 30 days
#        before to 365 days after the first qualifying diagnosis.
#   Sensitivity case definition: one qualifying diagnosis in any setting.
#
#   Index date: first qualifying diagnosis observed.
#   Age at index uses a birth date imputed to 1 July of the birth year, because
#   the claims layouts carry birth year only. Infants diagnosed before 1 July of
#   their birth year would get a negative age, so age is floored at zero.
#   Incident cohort: primary definition met, index date inside the study
#   period, at least 365 days of continuous observation before the index date
#   with no earlier qualifying diagnosis, and adult at index for ALS.
#
# Expected inputs
#   Frozen common-model tables and the phenotype code lists.
#
# Expected outputs
#   In-memory case-finding table (one row per person per phenotype), attrition
#   counts and validation results, written by stage 04.
#
# How to run
#   Not run directly. Called by stage04_cohortConstruction/buildRareNeurologyCohorts.R.

minimumAgeByPhenotype <- function(phenotype, parameters) {
  ifelse(phenotype == "ALS", parameters$minimumAdultAgeYears, 0)
}

earliestOutpatientConfirmation <- function(outpatientDates, minimumDays, maximumDays) {
  earlier <- outpatientDates[, .(personId, earlierDate = eventDate,
                                 windowStart = eventDate + minimumDays, windowEnd = eventDate + maximumDays)]
  later <- outpatientDates[, .(personId, laterDate = eventDate)]
  pairs <- later[earlier, on = .(personId, laterDate >= windowStart, laterDate <= windowEnd), nomatch = 0L,
                 .(personId, confirmationDate = x.laterDate)]
  pairs[, .(outpatientConfirmationDate = min(confirmationDate)), by = personId]
}

findCasesForPhenotype <- function(phenotypeName, diagnosisEvent, therapyEvent, codeLists, parameters) {
  qualifyingCodes <- codeLists[phenotype == phenotypeName & role == "qualifying_diagnosis", code]
  therapyClasses <- codeLists[phenotype == phenotypeName & role == "disease_specific_therapy", code]

  qualifying <- unique(diagnosisEvent[diagnosisCode %in% qualifyingCodes, .(personId, source, eventDate, setting)])
  if (nrow(qualifying) == 0) return(NULL)

  summary <- qualifying[, .(
    indexDate = min(eventDate),
    qualifyingClaimDates = uniqueN(eventDate)
  ), by = .(personId, source)]
  inpatientConfirmation <- qualifying[setting == "inpatient",
                                      .(inpatientConfirmationDate = min(eventDate)), by = .(personId, source)]
  summary <- inpatientConfirmation[summary, on = .(personId, source)]
  data.table::setcolorder(summary, c("personId", "source", "indexDate", "qualifyingClaimDates", "inpatientConfirmationDate"))

  outpatientDates <- unique(qualifying[setting == "outpatient", .(personId, eventDate)])
  outpatientConfirmation <- earliestOutpatientConfirmation(
    outpatientDates, parameters$outpatientConfirmationMinDays, parameters$outpatientConfirmationMaxDays)
  summary <- outpatientConfirmation[summary, on = "personId"]

  therapy <- therapyEvent[therapyClass %in% therapyClasses & personId %in% summary$personId, .(personId, therapyDate = eventDate)]
  therapy <- summary[, .(personId, indexDate)][therapy, on = "personId"]
  therapy <- therapy[therapyDate >= indexDate - 30 & therapyDate <= indexDate + parameters$therapyConfirmationWindowDays]
  therapyConfirmation <- if (nrow(therapy) == 0) {
    data.table::data.table(personId = character(0), therapyConfirmationDate = as.Date(character(0)))
  } else {
    therapy[, .(therapyConfirmationDate = max(min(therapyDate), indexDate[1])), by = personId]
  }
  summary <- therapyConfirmation[summary, on = "personId"]

  summary[, primaryConfirmationDate := pmin(inpatientConfirmationDate, outpatientConfirmationDate,
                                            therapyConfirmationDate, na.rm = TRUE)]
  summary[, confirmationRoute := data.table::fcase(
    is.na(primaryConfirmationDate), "not confirmed",
    !is.na(inpatientConfirmationDate) & inpatientConfirmationDate == primaryConfirmationDate, "A inpatient",
    !is.na(outpatientConfirmationDate) & outpatientConfirmationDate == primaryConfirmationDate, "B two outpatient",
    default = "C diagnosis plus therapy")]
  summary[, `:=`(phenotype = phenotypeName,
                 meetsPrimaryDefinition = !is.na(primaryConfirmationDate),
                 meetsSensitivityDefinition = TRUE)]
  summary[]
}

attachPersonAndObservation <- function(cases, person, observationPeriod, parameters) {
  cases <- person[, .(personId, birthDateImputed, sex, deathDate)][cases, on = "personId"]
  cases[, ageAtIndexYears := pmax(0, as.numeric(indexDate - birthDateImputed) / 365.25)]
  periods <- observationPeriod[, .(personId, periodStart, periodEnd)]
  containing <- periods[cases, on = .(personId, periodStart <= indexDate, periodEnd >= indexDate), nomatch = 0L,
                        .(personId, phenotype = i.phenotype, periodStart = x.periodStart, periodEnd = x.periodEnd)]
  containing <- containing[, .SD[1], by = .(personId, phenotype)]
  cases <- containing[cases, on = .(personId, phenotype)]
  cases[, lookbackDaysObserved := as.numeric(indexDate - periodStart)]
  cases[, followUpEndDate := pmin(periodEnd, deathDate, parameters$studyEndDate, na.rm = TRUE)]
  cases[, minimumAgeYears := minimumAgeByPhenotype(phenotype, parameters)]
  cases[, `:=`(
    indexInStudyPeriod = indexDate >= parameters$studyStartDate & indexDate <= parameters$studyEndDate,
    hasRequiredLookback = !is.na(lookbackDaysObserved) & lookbackDaysObserved >= parameters$lookbackDays,
    meetsAgeCriterion = minimumAgeYears == 0 | ageAtIndexYears >= minimumAgeYears)]
  cases[, incidentCohortMember := meetsPrimaryDefinition & indexInStudyPeriod & hasRequiredLookback & meetsAgeCriterion]
  cases[, prevalentCaseMember := meetsPrimaryDefinition & meetsAgeCriterion]
  cases[]
}

buildAttritionTable <- function(cases, person) {
  personsBySource <- person[, .(personsInSource = .N), by = source]
  steps <- cases[, .(
    step2_anyQualifyingDiagnosis = .N,
    step3_meetsPrimaryDefinition = sum(meetsPrimaryDefinition),
    step4_meetsAgeCriterion = sum(meetsPrimaryDefinition & meetsAgeCriterion),
    step5_indexInStudyPeriod = sum(meetsPrimaryDefinition & meetsAgeCriterion & indexInStudyPeriod),
    step6_lookbackWithoutPriorDiagnosis = sum(incidentCohortMember)
  ), by = .(phenotype, source)]
  attrition <- personsBySource[steps, on = "source"]
  data.table::setnames(attrition, "personsInSource", "step1_personsInSource")
  data.table::setcolorder(attrition, c("phenotype", "source", "step1_personsInSource"))
  data.table::setorder(attrition, phenotype, source)
  attrition
}

validateAgainstGeneticTesting <- function(cases, labResult, codeLists) {
  testByPhenotype <- codeLists[role == "genetic_confirmation", .(phenotype, testName = code)]
  tested <- testByPhenotype[labResult, on = "testName", nomatch = 0L]
  tested <- tested[, .(anyPositive = any(resultText == "POSITIVE")), by = .(personId, phenotype)]
  validation <- tested[cases[source == "optumStyle"], on = .(personId, phenotype), nomatch = 0L]
  rbindlist(list(
    validation[meetsPrimaryDefinition == TRUE, .(caseDefinition = "Primary", tested = .N, testPositive = sum(anyPositive)), by = phenotype],
    validation[meetsSensitivityDefinition == TRUE, .(caseDefinition = "Sensitivity (one code)", tested = .N, testPositive = sum(anyPositive)), by = phenotype]
  ))
}

validateAgainstSimulationTruth <- function(cases, truth) {
  truthCases <- truth[!is.na(truePhenotype) & truePhenotype != "", .(personId, phenotype = truePhenotype, isTrueCase = TRUE)]
  labelled <- truthCases[cases, on = .(personId, phenotype)]
  labelled[is.na(isTrueCase), isTrueCase := FALSE]
  rbindlist(list(
    labelled[, .(caseDefinition = "Primary",
                 algorithmPositive = sum(meetsPrimaryDefinition),
                 truePositive = sum(meetsPrimaryDefinition & isTrueCase),
                 trueCasesWithAnyQualifyingCode = sum(isTrueCase)), by = phenotype],
    labelled[, .(caseDefinition = "Sensitivity (one code)",
                 algorithmPositive = sum(meetsSensitivityDefinition),
                 truePositive = sum(meetsSensitivityDefinition & isTrueCase),
                 trueCasesWithAnyQualifyingCode = sum(isTrueCase)), by = phenotype]
  ))
}
