# runFullPipeline.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Runs the unit tests and then stages 01 to 07 in order, each in its own R
#   process so that no stage can depend on objects left in memory by another.
#   Stops at the first failure and records the run time and exit status of every
#   step in outputs/logs/pipelineRunLog.csv.
#
# Expected inputs
#   The repository as delivered. No data files are needed before the run.
#   Optional argument --from=N starts at stage N (for example --from=4 reruns the
#   analysis on the existing frozen dataset without regenerating data).
#
# Expected outputs
#   Everything listed in the README under "Outputs", plus outputs/logs/pipelineRunLog.csv.
#
# How to run (from the repository home folder)
#   Rscript pipelineRunner/runFullPipeline.R
#   Rscript pipelineRunner/runFullPipeline.R --from=4

if (!file.exists("config/studyParameters.json")) {
  stop("Run this script from the repository home folder (the folder that holds README.md and config/).", call. = FALSE)
}

pipelineSteps <- data.frame(
  stageNumber = 0:7,
  script = c(
    "tests/runUnitTests.R",
    "stage01_syntheticDataGeneration/generateSyntheticVendorExtracts.R",
    "stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R",
    "stage03_dataFreeze/freezeAnalysisDataset.R",
    "stage04_cohortConstruction/buildRareNeurologyCohorts.R",
    "stage05_epidemiologyEstimation/estimateIncidenceAndPrevalence.R",
    "stage06_patientJourney/describePatientJourneys.R",
    "stage07_reportingOutputs/produceTablesFiguresListings.R"),
  stringsAsFactors = FALSE)

arguments <- commandArgs(trailingOnly = TRUE)
fromArgument <- grep("^--from=", arguments, value = TRUE)
startStage <- if (length(fromArgument) == 1) as.integer(sub("^--from=", "", fromArgument)) else 0L
if (startStage > 0) pipelineSteps <- pipelineSteps[pipelineSteps$stageNumber == 0 | pipelineSteps$stageNumber >= startStage, ]

dir.create("outputs/logs", recursive = TRUE, showWarnings = FALSE)
runLog <- data.frame()
rscript <- file.path(R.home("bin"), "Rscript")
for (rowIndex in seq_len(nrow(pipelineSteps))) {
  script <- pipelineSteps$script[rowIndex]
  message(sprintf("==> Running %s", script))
  startedAt <- Sys.time()
  exitStatus <- system2(rscript, script)
  elapsedSeconds <- round(as.numeric(difftime(Sys.time(), startedAt, units = "secs")), 1)
  runLog <- rbind(runLog, data.frame(script = script, startedAt = format(startedAt, "%Y-%m-%d %H:%M:%S"),
                                     elapsedSeconds = elapsedSeconds, exitStatus = exitStatus))
  utils::write.csv(runLog, "outputs/logs/pipelineRunLog.csv", row.names = FALSE)
  if (exitStatus != 0) stop(sprintf("Pipeline stopped: %s exited with status %d.", script, exitStatus), call. = FALSE)
}
message(sprintf("Pipeline finished in %.1f seconds. Report: outputs/report/rareNeurologyEpidemiologyTflReport.docx",
                sum(runLog$elapsedSeconds)))
