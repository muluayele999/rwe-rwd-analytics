# lockStudyDatabase.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 02. Runs the pre-lock data checks on the SDTM-style domains and, if all
#   pass, locks the database: read-only copies plus a SHA-256 manifest. From this
#   point production and QC programs read only the locked domains.
#
# Expected inputs
#   data/rawStudyDomains/*.csv from stage 01
#
# Expected outputs
#   data/lockedDatabase/<lockLabel>/*.csv (read-only) and lockManifest.json
#   outputs/logs/stage02_preLockChecks.csv
#   outputs/logs/stage02_lockManifest.csv
#
# How to run (from the repository home folder)
#   Rscript stage02_databaseLock/lockStudyDatabase.R

source("R/projectSetup.R")
source("R/databaseLockFunctions.R")

stageName <- "Stage 02 database lock"
setup <- initializeStage(stageName)
parameters <- setup$parameters

domainNames <- c("DM", "SC", "DS", "LB", "RS")
domains <- setNames(lapply(domainNames, function(domainName) {
  fread(file.path(projectFolders$rawStudyData, paste0(domainName, ".csv")), na.strings = c("", "NA"))
}), domainNames)
checks <- runPreLockChecks(domains, parameters)
writeTable(checks, file.path(projectFolders$logs, "stage02_preLockChecks.csv"))
print(checks)
if (any(checks$status == "FAIL")) stop("Pre-lock checks failed. Resolve before locking.", call. = FALSE)

manifest <- lockStudyDatabase(parameters)
verifyLockedDatabase(parameters)
manifestTable <- as.data.table(manifest$files)[, `:=`(lockLabel = manifest$lockLabel, lockedAt = manifest$lockedAt)]
writeTable(manifestTable, file.path(projectFolders$logs, "stage02_lockManifest.csv"))
print(manifestTable)
finishStage(stageName)
