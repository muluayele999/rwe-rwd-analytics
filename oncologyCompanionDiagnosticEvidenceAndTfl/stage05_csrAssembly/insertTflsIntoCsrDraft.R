# insertTflsIntoCsrDraft.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 05. Runs only after the independent QC comparison has passed. Builds
#   the CSR section 14/16 shell with one bookmark per TFL and inserts each
#   production table, figure and listing at its bookmark with the standard
#   footnote, ready for medical writing review.
#
# Expected inputs
#   config/tflShells.csv
#   outputs/production/displays/*.csv and outputs/production/figures/*.png from stage 04
#   data/lockedDatabase/<lockLabel>/lockManifest.json
#   outputs/qc/comparison/signOffLog.csv from qc/comparison/compareProductionWithQc.R
#
# Expected outputs
#   outputs/csr/csrSection14Shell.docx    empty shell with bookmarks
#   outputs/csr/csrSection14Draft.docx    shell with every TFL inserted
#
# How to run (from the repository home folder)
#   Rscript stage05_csrAssembly/insertTflsIntoCsrDraft.R

source("R/projectSetup.R")
source("R/databaseLockFunctions.R")
source("R/csrAssemblyFunctions.R")

stageName <- "Stage 05 CSR assembly"
setup <- initializeStage(stageName)
lockManifest <- verifyLockedDatabase(setup$parameters)
signOffPath <- file.path(projectFolders$qcComparison, "signOffLog.csv")
if (!file.exists(signOffPath)) stop("QC comparison has not been run. Run qc/comparison/compareProductionWithQc.R first.", call. = FALSE)
signOff <- fread(signOffPath)
if (!all(signOff$qcOutcome == "QC PASSED")) {
  stop("QC has not passed for every TFL. The CSR draft is not assembled. See outputs/qc/comparison/.", call. = FALSE)
}
shellPath <- file.path(projectFolders$csr, "csrSection14Shell.docx")
draftPath <- file.path(projectFolders$csr, "csrSection14Draft.docx")
buildCsrShell(setup$tflShells, setup$parameters, shellPath)
insertTflsIntoShell(shellPath, draftPath, setup$tflShells, lockManifest)
message("  CSR draft written: ", draftPath)
finishStage(stageName)
