# produceTflNumbersAndDisplays.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 04, production. Computes every TFL number from the analysis datasets,
#   writes one number file per TFL for the QC comparison, builds the display
#   layouts from those numbers, and draws the Kaplan-Meier figures.
#
# Expected inputs
#   data/analysisDatasets/ADSL.csv, ADTTE.csv, ADMRD.csv from stage 03
#   config/tflShells.csv
#
# Expected outputs
#   outputs/production/numbers/<tflId>.csv       one long number table per TFL
#   outputs/production/displays/<tflId>.csv      display layout per table or listing
#   outputs/production/figures/<tflId>.png       Kaplan-Meier figures
#
# How to run (from the repository home folder)
#   Rscript stage04_productionTfls/produceTflNumbersAndDisplays.R

source("R/projectSetup.R")
source("R/databaseLockFunctions.R")
source("R/statisticalMethods.R")
source("R/tflNumberFunctions.R")
source("R/tflDisplayFunctions.R")

stageName <- "Stage 04 production TFLs"
setup <- initializeStage(stageName)
parameters <- setup$parameters
verifyLockedDatabase(parameters)

readAnalysisDataset <- function(name) {
  dataset <- fread(file.path(projectFolders$analysisDatasets, paste0(name, ".csv")), na.strings = c("", "NA"))
  for (column in intersect(names(dataset), c("STARTDT", "ADT", "DTHDT", "LSTALVDT", "EOSDT", "LANDDT", "CUTDT"))) {
    set(dataset, j = column, value = as.Date(dataset[[column]]))
  }
  dataset
}
adsl <- readAnalysisDataset("ADSL")
adtte <- readAnalysisDataset("ADTTE")
admrd <- readAnalysisDataset("ADMRD")

numbers <- list(
  T14.1.1 = numbersDisposition(adsl),
  T14.1.2 = numbersDemographics(adsl),
  T14.2.1 = numbersSurvivalByArm(adtte, "DFS", "T14.2.1", parameters),
  T14.2.2 = numbersDfsSubgroups(adtte, adsl, parameters),
  T14.2.3 = numbersSurvivalByArm(adtte, "OS", "T14.2.3", parameters),
  T14.3.1 = numbersConcordance(adsl, parameters),
  T14.3.2 = numbersClinicalPerformance(adtte, parameters),
  T14.3.3 = numbersLeadTime(adtte, admrd, parameters),
  L16.2.1 = numbersDiscordantListing(adsl, adtte)
)
displays <- list(
  T14.1.1 = displayDisposition(numbers$T14.1.1),
  T14.1.2 = displayDemographics(numbers$T14.1.2),
  T14.2.1 = displaySurvivalByArm(numbers$T14.2.1, "DFS", TRUE),
  T14.2.2 = displaySubgroups(numbers$T14.2.2),
  T14.2.3 = displaySurvivalByArm(numbers$T14.2.3, "Death", FALSE),
  T14.3.1 = displayConcordance(numbers$T14.3.1),
  T14.3.2 = displayClinicalPerformance(numbers$T14.3.2),
  T14.3.3 = displayLeadTime(numbers$T14.3.3),
  L16.2.1 = displayDiscordantListing(numbers$L16.2.1)
)
for (tflId in names(numbers)) {
  writeTable(numbers[[tflId]], file.path(projectFolders$productionNumbers, paste0(tflId, ".csv")))
  writeTable(displays[[tflId]], file.path(projectFolders$productionDisplays, paste0(tflId, ".csv")))
}

ittDfs <- adtte[PARAMCD == "DFS" & ITTFL == "Y"]
ggplot2::ggsave(file.path(projectFolders$productionFigures, "F14.2.1.png"),
                kaplanMeierPlot(ittDfs, "ARMCD", c(IO = "Immunotherapy + chemotherapy", PBO = "Placebo + chemotherapy"), NULL),
                width = 8, height = 5, dpi = 150, bg = "white")
performanceDfs <- adtte[PARAMCD == "DFS" & CLINPFL == "Y"]
ggplot2::ggsave(file.path(projectFolders$productionFigures, "F14.3.1.png"),
                kaplanMeierPlot(performanceDfs, "INVLAND", c(POSITIVE = "Landmark MRD positive", NEGATIVE = "Landmark MRD negative"), NULL),
                width = 8, height = 5, dpi = 150, bg = "white")

print(displays$T14.2.1)
print(displays$T14.3.1)
print(displays$T14.3.2)
print(displays$T14.3.3)
finishStage(stageName)
