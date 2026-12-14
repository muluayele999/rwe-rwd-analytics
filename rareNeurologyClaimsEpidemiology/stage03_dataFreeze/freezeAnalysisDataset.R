# freezeAnalysisDataset.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 03. Freezes the standardized analysis dataset. Stops if any protocol
#   data-quality check failed in stage 02, then copies the standardized tables
#   into a read-only freeze folder and writes a SHA-256 manifest. Stages 04 to
#   07 read only from this frozen copy and verify it before every run.
#
# Expected inputs
#   data/standardized/*.csv from stage 02
#   outputs/listings/L01_dataQualityFindings.csv from stage 02
#   freezeLabel in config/studyParameters.json
#
# Expected outputs
#   data/frozenAnalysisDataset/<freezeLabel>/*.csv (read-only)
#   data/frozenAnalysisDataset/<freezeLabel>/freezeManifest.json
#   outputs/logs/stage03_freezeManifest.csv
#
# How to run (from the repository home folder)
#   Rscript stage03_dataFreeze/freezeAnalysisDataset.R

source("R/projectSetup.R")
source("R/dataFreezeFunctions.R")

stageName <- "Stage 03 data freeze"
setup <- initializeStage(stageName)
parameters <- setup$parameters

findings <- fread(file.path(projectFolders$listings, "L01_dataQualityFindings.csv"))
if (any(findings$status == "FAIL")) {
  stop("Data-quality checks failed in stage 02. Resolve them before freezing. See outputs/listings/L01_dataQualityFindings.csv.",
       call. = FALSE)
}

manifest <- freezeAnalysisDataset(parameters)
verifyFrozenDataset(parameters)
manifestFiles <- as.data.table(manifest$files)
manifestFiles[, `:=`(freezeLabel = manifest$freezeLabel, frozenAt = manifest$frozenAt)]
writeTable(manifestFiles, file.path(projectFolders$logs, "stage03_freezeManifest.csv"))
print(manifestFiles)
finishStage(stageName)
