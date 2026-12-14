# deriveAnalysisDatasets.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 03, production. Verifies the database lock and derives the ADaM-style
#   analysis datasets ADSL, ADTTE and ADMRD to the specifications in
#   docs/analysisDatasetSpecifications.md.
#
# Expected inputs
#   data/lockedDatabase/<lockLabel>/DM.csv, SC.csv, DS.csv, LB.csv, RS.csv
#
# Expected outputs
#   data/analysisDatasets/ADSL.csv, ADTTE.csv, ADMRD.csv
#   outputs/logs/stage03_analysisDatasetSummary.csv
#
# How to run (from the repository home folder)
#   Rscript stage03_analysisDatasets/deriveAnalysisDatasets.R

source("R/projectSetup.R")
source("R/databaseLockFunctions.R")
source("R/analysisDatasetFunctions.R")

stageName <- "Stage 03 analysis datasets"
setup <- initializeStage(stageName)
parameters <- setup$parameters
verifyLockedDatabase(parameters)

domains <- setNames(lapply(c("DM", "SC", "DS", "LB", "RS"), function(name) readLockedDomain(parameters, name)),
                    c("DM", "SC", "DS", "LB", "RS"))
adsl <- deriveAdsl(domains, parameters)
adtte <- deriveAdtte(adsl, domains, parameters)
admrd <- deriveAdmrd(adsl, domains)

writeTable(adsl, file.path(projectFolders$analysisDatasets, "ADSL.csv"))
writeTable(adtte, file.path(projectFolders$analysisDatasets, "ADTTE.csv"))
writeTable(admrd, file.path(projectFolders$analysisDatasets, "ADMRD.csv"))

summary <- rbindlist(list(
  adsl[, .(dataset = "ADSL", group = COHORT, records = .N), by = COHORT][, COHORT := NULL],
  adtte[, .(dataset = "ADTTE", group = paste(PARAMCD, ifelse(CNSR == 0, "event", "censored")), records = .N), by = .(PARAMCD, CNSR)][, c("PARAMCD", "CNSR") := NULL],
  admrd[, .(dataset = "ADMRD", group = PARAMCD, records = .N), by = PARAMCD][, PARAMCD := NULL]))
writeTable(summary, file.path(projectFolders$logs, "stage03_analysisDatasetSummary.csv"))
print(summary)
finishStage(stageName)
