# generateSyntheticStudyDomains.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 01. Simulates the synthetic MRD-guided adjuvant study from a fixed seed
#   and writes the SDTM-style domains. Stands in for the clinical database
#   export that a real study would deliver.
#
# Expected inputs
#   config/studyParameters.json
#
# Expected outputs
#   data/rawStudyDomains/DM.csv, SC.csv, DS.csv, LB.csv, RS.csv
#   data/rawStudyDomains/simulationTruth/latentResidualDisease.csv (never read by the analysis)
#   outputs/logs/stage01_domainRowCounts.csv
#
# How to run (from the repository home folder)
#   Rscript stage01_studyDataGeneration/generateSyntheticStudyDomains.R

source("R/projectSetup.R")
source("R/studyDataSimulation.R")

stageName <- "Stage 01 synthetic study domains"
setup <- initializeStage(stageName)
set.seed(setup$parameters$randomSeed)
simulated <- simulateStudy(setup$parameters)

rowCounts <- list()
for (domainName in names(simulated$domains)) {
  writeTable(simulated$domains[[domainName]], file.path(projectFolders$rawStudyData, paste0(domainName, ".csv")))
  rowCounts[[domainName]] <- data.table(domain = domainName, rows = nrow(simulated$domains[[domainName]]))
}
writeTable(simulated$truth, file.path(projectFolders$rawStudyData, "simulationTruth", "latentResidualDisease.csv"))
writeTable(rbindlist(rowCounts), file.path(projectFolders$logs, "stage01_domainRowCounts.csv"))
print(rbindlist(rowCounts))
print(simulated$domains$DM[, .N, by = ARM])
finishStage(stageName)
