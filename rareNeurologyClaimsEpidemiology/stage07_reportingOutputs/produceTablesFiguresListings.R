# produceTablesFiguresListings.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 07. Builds the releasable outputs from the analyst-only results:
#     applies primary small-cell suppression to every table and complementary
#     suppression to the treatment pathway table;
#     formats counts, percentages, rates and intervals the same way in every table;
#     draws figures only for groups that clear the small-cell threshold, so a
#     curve or point cannot reveal a suppressed count;
#     writes each TFL as a CSV, the figures as PNG files, and one Word report
#     with every TFL numbered and traced to its SAP section and producing script;
#     writes a TFL index, a suppression log and the R session information.
#
# Expected inputs
#   data/derived/results/*.csv from stages 04 to 06
#   outputs/listings/L01_dataQualityFindings.csv from stage 02
#   data/frozenAnalysisDataset/<freezeLabel>/freezeManifest.json from stage 03
#
# Expected outputs
#   outputs/tables/T01_attrition.csv to T12_alsSurvival.csv
#   outputs/figures/F01_prevalenceTrend.png to F05_intrathecalIntervalsWithinTarget.png
#     (F04 is drawn only when ALS incident cases and deaths both reach the threshold)
#   outputs/report/rareNeurologyEpidemiologyTflReport.docx
#   outputs/tflIndex.csv
#   outputs/logs/suppressionLog.csv
#   outputs/logs/sessionInfo.txt
#
# How to run (from the repository home folder)
#   Rscript stage07_reportingOutputs/produceTablesFiguresListings.R

source("R/projectSetup.R")
source("R/dataFreezeFunctions.R")
source("R/reportingFunctions.R")
suppressPackageStartupMessages(library(ggplot2))

stageName <- "Stage 07 tables, figures and listings"
setup <- initializeStage(stageName)
parameters <- setup$parameters
freezeManifest <- verifyFrozenDataset(parameters)
for (folderPath in c(projectFolders$tables, projectFolders$figures, projectFolders$report)) {
  unlink(list.files(folderPath, full.names = TRUE))
}
threshold <- parameters$smallCellThreshold
resultsFolder <- file.path(projectFolders$derived, "results")
readResult <- function(fileName) fread(file.path(resultsFolder, fileName))
labelPhenotype <- function(codes) unname(phenotypeLabels[codes])
labelSource <- function(codes) ifelse(codes == "allSources", "All sources", unname(sourceLabels[codes]))

tflIndex <- list()
report <- newReport(parameters, freezeManifest)
registerTable <- function(tflId, fileStem, title, sapSection, script, tableData, footnotes = character(0)) {
  outputPath <- file.path(projectFolders$tables, paste0(tflId, "_", fileStem, ".csv"))
  writeTable(tableData, outputPath)
  report <<- addTableToReport(report, tflId, title, sapSection, script, tableData, footnotes)
  tflIndex[[length(tflIndex) + 1]] <<- data.table(tflId = tflId, type = "table", title = title,
                                                   sapSection = sapSection, producingScript = script, outputFile = outputPath)
}
registerFigure <- function(tflId, fileStem, title, sapSection, script, plot, footnotes = character(0)) {
  outputPath <- file.path(projectFolders$figures, paste0(tflId, "_", fileStem, ".png"))
  ggsave(outputPath, plot, width = 8, height = 5, dpi = 150, bg = "white")
  report <<- addFigureToReport(report, tflId, title, sapSection, script, outputPath, footnotes)
  tflIndex[[length(tflIndex) + 1]] <<- data.table(tflId = tflId, type = "figure", title = title,
                                                   sapSection = sapSection, producingScript = script, outputFile = outputPath)
}
stage04Script <- "stage04_cohortConstruction/buildRareNeurologyCohorts.R"
stage05Script <- "stage05_epidemiologyEstimation/estimateIncidenceAndPrevalence.R"
stage06Script <- "stage06_patientJourney/describePatientJourneys.R"

# T01 attrition
attrition <- readResult("attrition.csv")
stepColumns <- grep("^step", names(attrition), value = TRUE)
attritionTable <- suppressSmallCells(attrition, "T01", stepColumns[-1], character(0), threshold)
attritionTable[, `:=`(phenotype = labelPhenotype(phenotype), source = labelSource(source))]
setnames(attritionTable, c("phenotype", "source"), c("Phenotype", "Source"))
attritionTable[, (stepColumns) := lapply(.SD, formatNumber, digits = 0), .SDcols = stepColumns]
setnames(attritionTable, stepColumns, c("Persons in source", "Any qualifying diagnosis", "Meets primary definition",
                                        "Meets age criterion", "Index in study period", "365-day look-back, no prior diagnosis"))
registerTable("T01", "attrition", "Cohort attrition by phenotype and data source", "4.4", stage04Script, attritionTable,
              c("Primary definition: one inpatient qualifying diagnosis, or two outpatient qualifying diagnoses 30 to 365 days apart, or one qualifying diagnosis plus disease-specific therapy.",
                "The last column is the incident cohort used for incidence, diagnostic delay and time to treatment."))

# T02 baseline characteristics
baseline <- readResult("baselineCharacteristics.csv")
baselineTable <- baseline[, .(
  Phenotype = labelPhenotype(phenotype), Source = labelSource(source),
  Persons = ifelse(persons < threshold, sprintf("<%d", threshold), formatNumber(persons, 0)),
  `Age at index, median (Q1, Q3)` = ifelse(persons < threshold, "suppressed",
                                           sprintf("%.1f (%.1f, %.1f)", medianAgeYears, q1AgeYears, q3AgeYears)),
  `Female, n (%)` = ifelse(persons < threshold, "suppressed", formatCountPercent(female, persons, threshold)),
  `Inpatient within 7 days of index, n (%)` = ifelse(persons < threshold, "suppressed",
                                                     formatCountPercent(inpatientAtIndex, persons, threshold)),
  `Treated within 12 months, n (%)` = ifelse(persons < threshold, "suppressed",
                                             formatCountPercent(treatedWithin12Months, persons, threshold)),
  `Look-back days, median` = ifelse(persons < threshold, "suppressed", formatNumber(medianLookbackDays, 0)))]
registerTable("T02", "baselineCharacteristics", "Characteristics of the incident cohort at index", "4.5", stage04Script, baselineTable,
              c("Age uses a birth date imputed to 1 July of the birth year because the claims layouts carry birth year only."))

# T03 genetic-test validation
geneticValidation <- readResult("caseDefinitionGeneticValidation.csv")
geneticTable <- suppressSmallCells(geneticValidation, "T03", c("tested", "testPositive"),
                                   c("positivePredictiveValuePercent", "ppvLowerPercent", "ppvUpperPercent"), threshold)
geneticTable <- geneticTable[, .(Phenotype = labelPhenotype(phenotype), `Case definition` = caseDefinition,
                                 `Cases with a genetic test` = formatNumber(tested, 0),
                                 `Test positive` = formatNumber(testPositive, 0),
                                 `PPV %, (95% CI)` = formatEstimateInterval(positivePredictiveValuePercent, ppvLowerPercent, ppvUpperPercent, 1))]
registerTable("T03", "caseDefinitionGeneticValidation", "Positive predictive value of the case definitions against genetic testing",
              "4.6", stage04Script, geneticTable,
              c("Closed claims with linked lab results (Optum-style source) only. Exact binomial 95% confidence intervals.",
                "Lennox-Gastaut syndrome has no single confirmatory genetic test and is not included."))

# T04 simulation check
simulationCheck <- readResult("caseDefinitionSimulationCheck.csv")
simulationTable <- simulationCheck[, .(Phenotype = labelPhenotype(phenotype), `Case definition` = caseDefinition,
                                       `Flagged by definition` = formatNumber(algorithmPositive, 0),
                                       `True cases flagged` = formatNumber(truePositive, 0),
                                       `PPV %` = formatNumber(positivePredictiveValuePercent, 1),
                                       `Sensitivity among coded true cases %` = formatNumber(sensitivityAmongCodedTrueCasesPercent, 1))]
registerTable("T04", "caseDefinitionSimulationCheck", "Case definitions checked against the simulation truth (synthetic data only)",
              "4.6", stage04Script, simulationTable,
              c("This check is possible only because the data are simulated and the true disease status is known. It cannot be run on licensed data."))

# T05 pooled incidence
incidencePooled <- readResult("incidencePooled.csv")
incidencePooledTable <- suppressSmallCells(incidencePooled, "T05", "events", c("rate", "rateLower", "rateUpper"), threshold)
incidencePooledTable <- incidencePooledTable[, .(Phenotype = labelPhenotype(phenotype), Analysis = analysis, Source = labelSource(source),
                                                 `New cases` = formatNumber(events, 0), `Person-years` = formatNumber(personYears, 0),
                                                 `Rate per 100,000 PY (95% CI)` = formatEstimateInterval(rate, rateLower, rateUpper, 2))]
registerTable("T05", "incidencePooled", "Incidence 2019 to 2024, with and without the look-back washout", "5.1, 5.3", stage05Script,
              incidencePooledTable,
              c("Exact Poisson 95% confidence intervals. ALS person-time is restricted to ages 18 and over.",
                "Without the washout, persons diagnosed before their observation began are counted as new cases, which inflates incidence."))

# T06 incidence by year
incidenceByYear <- readResult("incidenceByYear.csv")
incidenceYearTable <- suppressSmallCells(incidenceByYear, "T06", "events", c("rate", "rateLower", "rateUpper"), threshold)
incidenceYearTable <- incidenceYearTable[, .(Phenotype = labelPhenotype(phenotype), Source = labelSource(source), Year = calendarYear,
                                             `New cases` = formatNumber(events, 0), `Person-years` = formatNumber(personYears, 0),
                                             `Rate per 100,000 PY (95% CI)` = formatEstimateInterval(rate, rateLower, rateUpper, 2))]
registerTable("T06", "incidenceByYear", "Incidence by calendar year and data source", "5.2", stage05Script, incidenceYearTable,
              c("Open-claims person-time is inferred from claim activity and is an approximation."))

# T07 prevalence by year
prevalenceByYear <- readResult("prevalenceByYear.csv")
prevalenceTable <- suppressSmallCells(prevalenceByYear, "T07", "prevalentCases",
                                      c("prevalence", "prevalenceLower", "prevalenceUpper"), threshold)
prevalenceTable <- prevalenceTable[, .(Phenotype = labelPhenotype(phenotype), Source = labelSource(source), Year = calendarYear,
                                       `Persons observed` = formatNumber(personsObserved, 0), `Prevalent cases` = formatNumber(prevalentCases, 0),
                                       `Per 100,000 persons (95% CI)` = formatEstimateInterval(prevalence, prevalenceLower, prevalenceUpper, 1))]
registerTable("T07", "prevalenceByYear", "Period prevalence by calendar year and data source", "6.1", stage05Script, prevalenceTable,
              c("Exact binomial 95% confidence intervals. Prevalent cases are those meeting the primary definition by 31 December of the year."))

# T08 diagnostic delay
delay <- readResult("diagnosticDelay.csv")
delayTable <- suppressSmallCells(delay, "T08", c("casesWithSymptomCode", "incidentCases"),
                                 c("medianDelayDays", "q1DelayDays", "q3DelayDays"), threshold)
delayTable <- delayTable[, .(Phenotype = labelPhenotype(phenotype), `Incident cases` = formatNumber(incidentCases, 0),
                             `With a presenting-symptom code` = formatNumber(casesWithSymptomCode, 0),
                             `Delay in days, median (Q1, Q3)` = ifelse(medianDelayDays == "suppressed", "suppressed",
                                                                       sprintf("%s (%s, %s)", formatNumber(medianDelayDays, 0),
                                                                               formatNumber(q1DelayDays, 0), formatNumber(q3DelayDays, 0))))]
registerTable("T08", "diagnosticDelay", "Time from first presenting-symptom code to diagnosis", "7.1", stage06Script, delayTable,
              c("Symptom codes are searched up to 1,095 days before index and only inside observed time, so long delays are truncated.",
                "Conditions with slow onset, such as Friedreich ataxia, are the most affected."))

# T09 time to treatment
timeToTreatment <- readResult("timeToTreatmentSummary.csv")
probabilityColumns <- grep("^probabilityTreated", names(timeToTreatment), value = TRUE)
timeToTreatment[, (probabilityColumns) := lapply(.SD, function(values) 100 * values), .SDcols = probabilityColumns]
treatmentTable <- suppressSmallCells(timeToTreatment, "T09", c("persons", "events"),
                                     c("medianDays", "medianLowerDays", "medianUpperDays", "probabilityTreatedBy12Months",
                                       "probabilityTreatedBy12MonthsLower", "probabilityTreatedBy12MonthsUpper"), threshold)
treatmentTable <- treatmentTable[, .(Phenotype = labelPhenotype(phenotype), `Incident cases` = formatNumber(persons, 0),
                                     `Started therapy` = formatNumber(events, 0),
                                     `Median days to therapy (95% CI)` = formatEstimateInterval(medianDays, medianLowerDays, medianUpperDays, 0),
                                     `Treated by 12 months % (95% CI)` = formatEstimateInterval(
                                       probabilityTreatedBy12Months, probabilityTreatedBy12MonthsLower,
                                       probabilityTreatedBy12MonthsUpper, 1))]
registerTable("T09", "timeToTreatment", "Time from diagnosis to first disease-specific therapy", "7.2", stage06Script, treatmentTable,
              c("Kaplan-Meier estimates, censored at end of observation, death or 31 December 2024. NR: not reached. NE: not estimable."))

# T10 treatment pathways
pathways <- readResult("treatmentPathways.csv")
pathwayTable <- suppressSmallCells(pathways, "T10", "persons", "percentOfCases", threshold)
pathwayTable <- suppressComplementary(pathwayTable, "T10", "phenotype", "persons", threshold)
pathwayTable[grepl("suppressed", persons), percentOfCases := "suppressed"]
pathwayTable <- pathwayTable[, .(Phenotype = labelPhenotype(phenotype), `Confirmed cases` = formatNumber(prevalentCases, 0),
                                 Pathway = gsub("_", " ", tolower(pathway)), Persons = formatNumber(persons, 0),
                                 `% of cases` = formatNumber(percentOfCases, 1))]
registerTable("T10", "treatmentPathways", "First and second disease-specific therapy class", "7.3", stage06Script, pathwayTable,
              c("'then' marks a second class started more than 30 days after the first; '+' marks a start within 30 days.",
                "Complementary suppression is applied inside each phenotype so that a hidden count cannot be recovered from the total."))

# T11 intrathecal maintenance
intrathecal <- readResult("intrathecalMaintenance.csv")
intrathecalTable <- suppressSmallCells(intrathecal, "T11", c("personsWithAnyAdministration", "personsWithMaintenanceIntervals"),
                                       c("medianIntervalDays", "percentIntervalsWithinTarget", "percentPersonsAllIntervalsWithinTarget"), threshold)
intrathecalTable <- intrathecalTable[, .(Source = labelSource(source),
                                         `Persons treated` = formatNumber(personsWithAnyAdministration, 0),
                                         `Completed loading` = formatNumber(personsCompletingLoading, 0),
                                         `Maintenance intervals` = formatNumber(maintenanceIntervals, 0),
                                         `Interval days, median (Q1, Q3)` = sprintf("%s (%s, %s)", formatNumber(medianIntervalDays, 0),
                                                                                    formatNumber(q1IntervalDays, 0), formatNumber(q3IntervalDays, 0)),
                                         `Intervals within 120 +/- 30 days %` = formatNumber(percentIntervalsWithinTarget, 1),
                                         `Persons with every interval on target %` = formatNumber(percentPersonsAllIntervalsWithinTarget, 1))]
registerTable("T11", "intrathecalMaintenance", "Maintenance dosing intervals for intrathecal SMN2 antisense therapy", "7.4", stage06Script,
              intrathecalTable,
              c("Intervals after the fourth (loading) administration. Open claims capture only part of the administrations, so a missed claim reads as a long interval."))

# T12 ALS survival
alsSurvival <- readResult("alsSurvivalSummary.csv")
survivalColumns <- grep("^survivalAt24Months", names(alsSurvival), value = TRUE)
alsSurvival[, (survivalColumns) := lapply(.SD, function(values) 100 * values), .SDcols = survivalColumns]
survivalTable <- suppressSmallCells(alsSurvival, "T12", c("persons", "events"),
                                    c("medianDays", "medianLowerDays", "medianUpperDays", "survivalAt24Months",
                                      "survivalAt24MonthsLower", "survivalAt24MonthsUpper"), threshold)
survivalTable <- survivalTable[, .(Phenotype = labelPhenotype(phenotype), `Incident cases` = formatNumber(persons, 0),
                                   Deaths = formatNumber(events, 0),
                                   `Median survival days (95% CI)` = formatEstimateInterval(medianDays, medianLowerDays, medianUpperDays, 0),
                                   `Survival at 24 months % (95% CI)` = formatEstimateInterval(
                                     survivalAt24Months, survivalAt24MonthsLower, survivalAt24MonthsUpper, 1))]
registerTable("T12", "alsSurvival", "Survival from ALS diagnosis in the source that records death", "7.5", stage06Script, survivalTable,
              c("Optum-style source only. Death is reported by month and imputed to day 15. The other layouts do not capture death."))

# L01 data quality
findings <- fread(file.path(projectFolders$listings, "L01_dataQualityFindings.csv"))
findingsTable <- findings[, .(Source = labelSource(source), Table = tableName, Category = checkCategory, Check = checkName,
                              `Rows checked` = formatNumber(rowsChecked, 0), `Rows failing` = formatNumber(rowsFailing, 0),
                              `% failing` = formatNumber(percentFailing, 3), `Threshold %` = formatNumber(thresholdPercent, 1),
                              Status = status, Action = actionTaken)]
report <- addTableToReport(report, "L01", "Data-quality checks run before the data freeze", "3",
                           "stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R", findingsTable,
                           c("Example failing records are in outputs/listings/L02_dataQualityExampleRecords.csv."))
tflIndex[[length(tflIndex) + 1]] <- data.table(tflId = "L01", type = "listing", title = "Data-quality checks run before the data freeze",
                                               sapSection = "3", producingScript = "stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R",
                                               outputFile = file.path(projectFolders$listings, "L01_dataQualityFindings.csv"))

# Figures, drawn from suppressed values only
figureTheme <- theme_minimal(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

prevalencePlotData <- prevalenceByYear[source == "allSources" & prevalentCases >= threshold]
registerFigure("F01", "prevalenceTrend", "Period prevalence per 100,000 persons by year, all sources", "6.1", stage05Script,
               ggplot(prevalencePlotData, aes(calendarYear, prevalence, colour = labelPhenotype(phenotype))) +
                 geom_line() + geom_point() +
                 geom_errorbar(aes(ymin = prevalenceLower, ymax = prevalenceUpper), width = 0.15) +
                 labs(x = "Calendar year", y = "Prevalence per 100,000 persons", colour = NULL) + figureTheme,
               c("Synthetic, enriched data. Years with fewer than 11 prevalent cases are not plotted.",
                 "Part of the rise over time comes from longer observation: a person diagnosed before 2016 is found only once a follow-up claim appears in the data."))

incidencePlotData <- incidencePooled[source == "allSources" & events >= threshold]
registerFigure("F02", "incidenceWashoutComparison", "Pooled incidence 2019 to 2024 with and without the look-back washout", "5.3", stage05Script,
               ggplot(incidencePlotData, aes(x = rate, y = labelPhenotype(phenotype), colour = analysis)) +
                 geom_point(position = position_dodge(width = 0.5)) +
                 geom_errorbar(aes(xmin = rateLower, xmax = rateUpper), width = 0.2, orientation = "y", position = position_dodge(width = 0.5)) +
                 labs(x = "New cases per 100,000 person-years (95% CI)", y = NULL, colour = NULL) + figureTheme,
               c("Dropping the washout counts persons diagnosed before observation began as new cases."))

treatmentCurve <- readResult("timeToTreatmentCurve.csv")
treatmentCurve <- treatmentCurve[phenotype %in% timeToTreatment[persons >= threshold & events >= threshold, phenotype]]
registerFigure("F03", "timeToTreatment", "Cumulative probability of starting disease-specific therapy after diagnosis", "7.2", stage06Script,
               ggplot(treatmentCurve, aes(timeDays / 30.44, 1 - survivalProbability, colour = labelPhenotype(phenotype))) +
                 geom_step() + coord_cartesian(xlim = c(0, 36)) +
                 labs(x = "Months from diagnosis", y = "Cumulative probability treated", colour = NULL) + figureTheme,
               c("Kaplan-Meier, incident cohort. Phenotypes with fewer than 11 incident cases or 11 treatment starts are not plotted."))

survivalCurve <- readResult("alsSurvivalCurve.csv")
if (alsSurvival$persons[1] >= threshold && alsSurvival$events[1] >= threshold) {
  registerFigure("F04", "alsSurvival", "Survival after ALS diagnosis, source that records death", "7.5", stage06Script,
                 ggplot(survivalCurve, aes(timeDays / 30.44, survivalProbability)) + geom_step(colour = "#2b6cb0") +
                   coord_cartesian(ylim = c(0, 1)) + labs(x = "Months from diagnosis", y = "Survival probability") + figureTheme,
                 c("Kaplan-Meier, Optum-style source only."))
}

intrathecalPlotData <- intrathecal[personsWithMaintenanceIntervals >= threshold & source != "allSources"]
registerFigure("F05", "intrathecalIntervalsWithinTarget", "Share of maintenance intervals within 120 +/- 30 days, by source", "7.4", stage06Script,
               ggplot(intrathecalPlotData, aes(x = labelSource(source), y = percentIntervalsWithinTarget)) +
                 geom_col(fill = "#2b6cb0", width = 0.6) + coord_flip() +
                 labs(x = NULL, y = "Intervals within target (%)") + figureTheme,
               c("The lower share in open claims reflects missed claims as well as late doses."))

report <- officer::body_add_par(report, "End of report.", style = "Normal")
reportPath <- file.path(projectFolders$report, "rareNeurologyEpidemiologyTflReport.docx")
print(report, target = reportPath)

writeTable(rbindlist(tflIndex), file.path("outputs", "tflIndex.csv"))
suppressionRows <- rbindlist(suppressionLog$rows)
if (nrow(suppressionRows) == 0) suppressionRows <- data.table(tflId = character(0), column = character(0),
                                                             cellsSuppressed = integer(0), reason = character(0))
writeTable(suppressionRows, file.path(projectFolders$logs, "suppressionLog.csv"))
writeLines(capture.output(sessionInfo()), file.path(projectFolders$logs, "sessionInfo.txt"))
message(sprintf("  %d TFLs written. Report: %s", length(tflIndex), reportPath))
finishStage(stageName)
