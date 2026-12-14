# describePatientJourneys.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 06. Patient journey analyses for SAP section 7:
#     7.1 diagnostic delay from first presenting-symptom code to index (incident cohort)
#     7.2 Kaplan-Meier time from index to first disease-specific therapy (incident cohort)
#     7.3 treatment pathways, first and second therapy class (all confirmed cases)
#     7.4 intrathecal maintenance dosing intervals for the SMN2 antisense class,
#         by source, because partial claim capture in open claims makes a
#         missed administration look like a late one
#     7.5 Kaplan-Meier survival from index for ALS, run only in the source that
#         records death (optumStyle), because the other layouts do not capture it
#
# Expected inputs
#   data/frozenAnalysisDataset/<freezeLabel>/diagnosisEvent.csv, therapyEvent.csv
#   data/derived/caseFindingResults.csv from stage 04
#
# Expected outputs (unsuppressed, analyst-only results)
#   data/derived/results/diagnosticDelay.csv
#   data/derived/results/timeToTreatmentSummary.csv, timeToTreatmentCurve.csv
#   data/derived/results/treatmentPathways.csv
#   data/derived/results/intrathecalMaintenance.csv
#   data/derived/results/alsSurvivalSummary.csv, alsSurvivalCurve.csv
#
# How to run (from the repository home folder)
#   Rscript stage06_patientJourney/describePatientJourneys.R

source("R/projectSetup.R")
source("R/dataFreezeFunctions.R")
source("R/patientJourneyFunctions.R")

stageName <- "Stage 06 patient journey"
setup <- initializeStage(stageName)
parameters <- setup$parameters
verifyFrozenDataset(parameters)

diagnosisEvent <- readFrozenTable(parameters, "diagnosisEvent")
therapyEvent <- readFrozenTable(parameters, "therapyEvent")
cases <- fread(file.path(projectFolders$derived, "caseFindingResults.csv"))
dateColumns <- c("indexDate", "periodStart", "periodEnd", "followUpEndDate", "deathDate", "primaryConfirmationDate")
for (columnName in dateColumns) set(cases, j = columnName, value = as.Date(cases[[columnName]]))
resultsFolder <- file.path(projectFolders$derived, "results")

incidentCases <- cases[incidentCohortMember == TRUE]
prevalentCases <- cases[prevalentCaseMember == TRUE]

diagnosticDelay <- describeDiagnosticDelay(incidentCases, diagnosisEvent, setup$codeLists, parameters$symptomLookbackDays)
writeTable(diagnosticDelay, file.path(resultsFolder, "diagnosticDelay.csv"))

timeToTreatment <- estimateTimeToTreatment(incidentCases, therapyEvent, setup$codeLists, parameters$confidenceLevel)
writeTable(timeToTreatment$summary, file.path(resultsFolder, "timeToTreatmentSummary.csv"))
writeTable(timeToTreatment$curve, file.path(resultsFolder, "timeToTreatmentCurve.csv"))

pathways <- describeTreatmentPathways(prevalentCases, therapyEvent, setup$codeLists)
writeTable(pathways, file.path(resultsFolder, "treatmentPathways.csv"))

smaTherapy <- therapyEvent[personId %in% prevalentCases[phenotype == "SMA", personId]]
intrathecal <- rbindlist(lapply(c("allSources", sort(unique(smaTherapy$source))), function(sourceName) {
  sourceRows <- if (sourceName == "allSources") smaTherapy else smaTherapy[source == sourceName]
  describeIntrathecalMaintenance(sourceRows, "ASO_INTRATHECAL_SMN2", parameters$intrathecalLoadingDoses,
                                 parameters$intrathecalMaintenanceTargetDays,
                                 parameters$intrathecalMaintenanceToleranceDays)[, source := sourceName]
}))
setcolorder(intrathecal, "source")
writeTable(intrathecal, file.path(resultsFolder, "intrathecalMaintenance.csv"))

alsSurvival <- estimateSurvivalFromIndex(incidentCases[phenotype == "ALS" & source == "optumStyle"],
                                         parameters$confidenceLevel)
writeTable(alsSurvival$summary, file.path(resultsFolder, "alsSurvivalSummary.csv"))
writeTable(alsSurvival$curve, file.path(resultsFolder, "alsSurvivalCurve.csv"))

print(diagnosticDelay)
print(timeToTreatment$summary)
print(pathways)
print(intrathecal)
print(alsSurvival$summary)
finishStage(stageName)
