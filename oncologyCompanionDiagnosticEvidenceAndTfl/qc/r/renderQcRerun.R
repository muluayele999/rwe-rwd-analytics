# renderQcRerun.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Knits qc/r/qcIndependentRerun.Rmd block by block from the repository home
#   folder. Produces an HTML QC log when pandoc is available (it ships with
#   RStudio) and a Markdown QC log otherwise. The QC number files are written
#   by the Rmd itself.
#
# Expected inputs
#   qc/r/qcIndependentRerun.Rmd, the locked database, config/studyParameters.json
#
# Expected outputs
#   outputs/qc/r/<tflId>.csv
#   outputs/qc/r/qcIndependentRerun.html or outputs/qc/r/qcIndependentRerun.md
#
# How to run (from the repository home folder)
#   Rscript qc/r/renderQcRerun.R

if (!file.exists("config/studyParameters.json")) stop("Run from the repository home folder.", call. = FALSE)
for (packageName in c("knitr", "rmarkdown", "survival", "jsonlite")) {
  if (!requireNamespace(packageName, quietly = TRUE)) stop("Missing R package: ", packageName, call. = FALSE)
}
outputFolder <- normalizePath("outputs/qc/r", mustWork = FALSE)
dir.create(outputFolder, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(outputFolder, full.names = TRUE))
if (rmarkdown::pandoc_available()) {
  rmarkdown::render("qc/r/qcIndependentRerun.Rmd", output_dir = outputFolder, knit_root_dir = getwd(), quiet = TRUE)
} else {
  knitr::opts_knit$set(root.dir = getwd())
  knitr::knit("qc/r/qcIndependentRerun.Rmd", output = file.path(outputFolder, "qcIndependentRerun.md"), quiet = TRUE)
}
message("QC rerun (R) complete: ", length(list.files(outputFolder, pattern = "\\.csv$")), " QC number files in ", outputFolder)
