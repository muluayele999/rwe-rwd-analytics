# runFullPipeline.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Runs the whole regulated chain in order, each step in its own process:
#     unit tests, stage 01 simulation, stage 02 database lock, stage 03 analysis
#     datasets, stage 04 production TFLs, R QC rerun (knitr), Python QC rerun,
#     production-versus-QC comparison, stage 05 CSR assembly.
#   Stops at the first failure, so a failed QC comparison prevents the CSR draft
#   from being built. Records each step in outputs/logs/pipelineRunLog.csv.
#   Set the environment variable PYTHON_EXECUTABLE if Python is not on the path
#   as python3.
#
# Expected inputs
#   The repository as delivered. R packages and Python packages listed in the README.
#
# Expected outputs
#   Everything listed in the README under "Outputs", plus outputs/logs/pipelineRunLog.csv.
#
# How to run (from the repository home folder)
#   Rscript pipelineRunner/runFullPipeline.R

if (!file.exists("config/studyParameters.json")) stop("Run from the repository home folder.", call. = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
python <- Sys.getenv("PYTHON_EXECUTABLE", "python3")
steps <- list(
  c(rscript, "tests/runUnitTests.R"),
  c(rscript, "stage01_studyDataGeneration/generateSyntheticStudyDomains.R"),
  c(rscript, "stage02_databaseLock/lockStudyDatabase.R"),
  c(rscript, "stage03_analysisDatasets/deriveAnalysisDatasets.R"),
  c(rscript, "stage04_productionTfls/produceTflNumbersAndDisplays.R"),
  c(rscript, "qc/r/renderQcRerun.R"),
  c(python, "qc/python/qcIndependentRerun.py"),
  c(rscript, "qc/comparison/compareProductionWithQc.R"),
  c(rscript, "stage05_csrAssembly/insertTflsIntoCsrDraft.R"))
dir.create("outputs/logs", recursive = TRUE, showWarnings = FALSE)
runLog <- data.frame()
for (step in steps) {
  message(sprintf("==> Running %s", step[2]))
  startedAt <- Sys.time()
  exitStatus <- system2(step[1], step[2])
  runLog <- rbind(runLog, data.frame(program = step[2], startedAt = format(startedAt, "%Y-%m-%d %H:%M:%S"),
                                     elapsedSeconds = round(as.numeric(difftime(Sys.time(), startedAt, units = "secs")), 1),
                                     exitStatus = exitStatus))
  utils::write.csv(runLog, "outputs/logs/pipelineRunLog.csv", row.names = FALSE)
  if (exitStatus != 0) stop(sprintf("Pipeline stopped: %s exited with status %d.", step[2], exitStatus), call. = FALSE)
}
message(sprintf("Pipeline finished in %.1f seconds. CSR draft: outputs/csr/csrSection14Draft.docx", sum(runLog$elapsedSeconds)))
