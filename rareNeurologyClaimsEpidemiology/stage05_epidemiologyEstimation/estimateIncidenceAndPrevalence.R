# estimateIncidenceAndPrevalence.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 05. Estimates for each phenotype and source:
#     incidence per 100,000 person-years by calendar year and pooled over
#       2019 to 2024, with exact Poisson 95% confidence limits (SAP 5.1);
#     the same pooled incidence with no look-back washout, a sensitivity
#       analysis that shows how far prevalent cases inflate incidence when
#       the washout is dropped (SAP 5.3);
#     period prevalence per 100,000 persons by calendar year, with exact
#       binomial 95% confidence limits (SAP 6.1).
#   Also confirms that the incident events counted here equal the incident
#   cohort size from stage 04, so the two stages cannot drift apart.
#
#   Rates are computed on enriched synthetic data and demonstrate the method.
#   They are not estimates for any real population.
#
# Expected inputs
#   data/frozenAnalysisDataset/<freezeLabel>/person.csv, observationPeriod.csv
#   data/derived/caseFindingResults.csv from stage 04
#
# Expected outputs (unsuppressed, analyst-only results)
#   data/derived/results/incidenceByYear.csv
#   data/derived/results/incidencePooled.csv
#   data/derived/results/prevalenceByYear.csv
#
# How to run (from the repository home folder)
#   Rscript stage05_epidemiologyEstimation/estimateIncidenceAndPrevalence.R

source("R/projectSetup.R")
source("R/dataFreezeFunctions.R")
source("R/cohortConstructionFunctions.R")
source("R/epidemiologyFunctions.R")

stageName <- "Stage 05 incidence and prevalence"
setup <- initializeStage(stageName)
parameters <- setup$parameters
verifyFrozenDataset(parameters)

person <- readFrozenTable(parameters, "person")
observationPeriod <- readFrozenTable(parameters, "observationPeriod")
cases <- fread(file.path(projectFolders$derived, "caseFindingResults.csv"))
for (columnName in c("indexDate", "primaryConfirmationDate")) set(cases, j = columnName, value = as.Date(cases[[columnName]]))
resultsFolder <- file.path(projectFolders$derived, "results")

studyYears <- as.integer(format(parameters$studyStartDate, "%Y")):as.integer(format(parameters$studyEndDate, "%Y"))
incidenceByYear <- list()
incidencePooled <- list()
prevalenceByYear <- list()

for (phenotypeName in sort(unique(cases$phenotype))) {
  minimumAge <- minimumAgeByPhenotype(phenotypeName, parameters)
  confirmedCases <- cases[phenotype == phenotypeName & prevalentCaseMember == TRUE]

  primary <- computeIncidence(observationPeriod, person, confirmedCases, studyYears, parameters$lookbackDays,
                              minimumAge, parameters$ratePerPersons, parameters$confidenceLevel)
  noWashout <- computeIncidence(observationPeriod, person, confirmedCases, studyYears, 0,
                                minimumAge, parameters$ratePerPersons, parameters$confidenceLevel)

  incidenceByYear[[phenotypeName]] <- primary$byYear[, phenotype := phenotypeName]
  incidencePooled[[phenotypeName]] <- rbindlist(list(
    primary$pooled[, analysis := "Primary (365-day washout)"],
    noWashout$pooled[, analysis := "Sensitivity (no washout)"]))[, phenotype := phenotypeName]

  prevalenceByYear[[phenotypeName]] <- computePrevalence(
    observationPeriod, person, confirmedCases, studyYears, minimumAge,
    parameters$ratePerPersons, parameters$confidenceLevel)[, phenotype := phenotypeName]
}

incidenceByYear <- rbindlist(incidenceByYear)
incidencePooled <- rbindlist(incidencePooled)
prevalenceByYear <- rbindlist(prevalenceByYear)
setcolorder(incidenceByYear, "phenotype")
setcolorder(incidencePooled, c("phenotype", "analysis"))
setcolorder(prevalenceByYear, "phenotype")

consistency <- merge(
  incidencePooled[analysis == "Primary (365-day washout)" & source != "allSources", .(phenotype, source, events)],
  cases[incidentCohortMember == TRUE, .(incidentCohort = .N), by = .(phenotype, source)],
  by = c("phenotype", "source"), all = TRUE)
consistency[is.na(events), events := 0L][is.na(incidentCohort), incidentCohort := 0L]
if (any(consistency$events != consistency$incidentCohort)) {
  print(consistency[events != incidentCohort])
  stop("Incident events in stage 05 do not match the stage 04 incident cohort. Check the case and look-back logic.",
       call. = FALSE)
}
message("  Consistency check passed: incident events match the stage 04 incident cohort in every phenotype and source.")

writeTable(incidenceByYear, file.path(resultsFolder, "incidenceByYear.csv"))
writeTable(incidencePooled, file.path(resultsFolder, "incidencePooled.csv"))
writeTable(prevalenceByYear, file.path(resultsFolder, "prevalenceByYear.csv"))
print(incidencePooled[source == "allSources"])
print(prevalenceByYear[source == "allSources" & calendarYear == max(calendarYear)])
finishStage(stageName)
