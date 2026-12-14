# buildRareNeurologyCohorts.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 04. Verifies the frozen dataset, applies the primary and sensitivity
#   case definitions for SMA, Friedreich ataxia, ALS, Dravet syndrome and
#   Lennox-Gastaut syndrome in every source, builds the attrition counts and
#   baseline characteristics, and checks the case definitions two ways:
#     1. positive predictive value against genetic test results in the
#        source that carries lab data (the method available with real data);
#     2. agreement with the simulation truth file (possible only because the
#        data are synthetic; reported separately and labelled as such).
#
# Expected inputs
#   data/frozenAnalysisDataset/<freezeLabel>/  person, observationPeriod,
#                                              diagnosisEvent, therapyEvent, labResult
#   data/rawVendorExtracts/simulationTruth/truePhenotypeStatus.csv
#   config/phenotypeCodeLists.csv
#
# Expected outputs (unsuppressed, analyst-only results)
#   data/derived/caseFindingResults.csv
#   data/derived/results/attrition.csv
#   data/derived/results/baselineCharacteristics.csv
#   data/derived/results/caseDefinitionGeneticValidation.csv
#   data/derived/results/caseDefinitionSimulationCheck.csv
#
# How to run (from the repository home folder)
#   Rscript stage04_cohortConstruction/buildRareNeurologyCohorts.R

source("R/projectSetup.R")
source("R/dataFreezeFunctions.R")
source("R/cohortConstructionFunctions.R")
source("R/epidemiologyFunctions.R")

stageName <- "Stage 04 cohort construction"
setup <- initializeStage(stageName)
parameters <- setup$parameters
verifyFrozenDataset(parameters)

person <- readFrozenTable(parameters, "person")
observationPeriod <- readFrozenTable(parameters, "observationPeriod")
diagnosisEvent <- readFrozenTable(parameters, "diagnosisEvent")
therapyEvent <- readFrozenTable(parameters, "therapyEvent")
labResult <- readFrozenTable(parameters, "labResult")
resultsFolder <- file.path(projectFolders$derived, "results")

phenotypes <- unique(setup$codeLists[role == "qualifying_diagnosis", phenotype])
cases <- rbindlist(lapply(phenotypes, findCasesForPhenotype, diagnosisEvent = diagnosisEvent,
                          therapyEvent = therapyEvent, codeLists = setup$codeLists, parameters = parameters),
                   use.names = TRUE)
cases <- attachPersonAndObservation(cases, person, observationPeriod, parameters)

firstTherapy <- therapyEvent[, .(firstTherapyDate = min(eventDate)), by = .(personId, therapyClass)]
therapyLookup <- setup$codeLists[role == "disease_specific_therapy", .(phenotype, therapyClass = code)]
firstTherapy <- therapyLookup[firstTherapy, on = "therapyClass", nomatch = 0L, allow.cartesian = TRUE][
  , .(firstTherapyDate = min(firstTherapyDate)), by = .(personId, phenotype)]
cases <- firstTherapy[cases, on = .(personId, phenotype)]
cases[, treatedWithin12Months := !is.na(firstTherapyDate) & firstTherapyDate >= indexDate - 30 &
        firstTherapyDate <= indexDate + 365]

inpatientStays <- unique(diagnosisEvent[setting == "inpatient", .(personId, stayDate = eventDate)])
indexWindows <- cases[, .(personId, phenotype, windowStart = indexDate - 7, windowEnd = indexDate + 7)]
inpatientMatches <- unique(inpatientStays[indexWindows, on = .(personId, stayDate >= windowStart, stayDate <= windowEnd),
                                          nomatch = 0L, .(personId = x.personId, phenotype = i.phenotype)])
cases[, inpatientWithin7DaysOfIndex := FALSE]
cases[inpatientMatches, on = .(personId, phenotype), inpatientWithin7DaysOfIndex := TRUE]

writeTable(cases, file.path(projectFolders$derived, "caseFindingResults.csv"))

attrition <- buildAttritionTable(cases, person)
writeTable(attrition, file.path(resultsFolder, "attrition.csv"))

incident <- cases[incidentCohortMember == TRUE]
baseline <- rbindlist(list(
  incident[, .(source = "allSources", persons = .N,
               medianAgeYears = stats::median(ageAtIndexYears),
               q1AgeYears = stats::quantile(ageAtIndexYears, 0.25, names = FALSE),
               q3AgeYears = stats::quantile(ageAtIndexYears, 0.75, names = FALSE),
               female = sum(sex == "F", na.rm = TRUE), sexMissing = sum(is.na(sex)),
               inpatientAtIndex = sum(inpatientWithin7DaysOfIndex),
               treatedWithin12Months = sum(treatedWithin12Months),
               medianLookbackDays = stats::median(lookbackDaysObserved)), by = phenotype],
  incident[, .(persons = .N,
               medianAgeYears = stats::median(ageAtIndexYears),
               q1AgeYears = stats::quantile(ageAtIndexYears, 0.25, names = FALSE),
               q3AgeYears = stats::quantile(ageAtIndexYears, 0.75, names = FALSE),
               female = sum(sex == "F", na.rm = TRUE), sexMissing = sum(is.na(sex)),
               inpatientAtIndex = sum(inpatientWithin7DaysOfIndex),
               treatedWithin12Months = sum(treatedWithin12Months),
               medianLookbackDays = stats::median(lookbackDaysObserved)), by = .(phenotype, source)]
), use.names = TRUE)
writeTable(baseline[order(phenotype, source)], file.path(resultsFolder, "baselineCharacteristics.csv"))

geneticValidation <- validateAgainstGeneticTesting(cases, labResult, setup$codeLists)
geneticValidation <- cbind(geneticValidation,
                           clopperPearsonInterval(geneticValidation$testPositive, geneticValidation$tested,
                                                  100, parameters$confidenceLevel))
setnames(geneticValidation, c("estimate", "estimateLower", "estimateUpper"),
         c("positivePredictiveValuePercent", "ppvLowerPercent", "ppvUpperPercent"))
writeTable(geneticValidation[order(phenotype, caseDefinition)],
           file.path(resultsFolder, "caseDefinitionGeneticValidation.csv"))

truth <- fread(file.path(projectFolders$rawVendorExtracts, "simulationTruth", "truePhenotypeStatus.csv"),
               colClasses = list(character = c("personId", "truePhenotype")))
simulationCheck <- validateAgainstSimulationTruth(cases, truth)
simulationCheck[, `:=`(positivePredictiveValuePercent = round(100 * truePositive / algorithmPositive, 1),
                       sensitivityAmongCodedTrueCasesPercent = round(100 * truePositive / trueCasesWithAnyQualifyingCode, 1))]
writeTable(simulationCheck[order(phenotype, caseDefinition)],
           file.path(resultsFolder, "caseDefinitionSimulationCheck.csv"))

print(attrition)
print(geneticValidation)
print(simulationCheck)
finishStage(stageName)
