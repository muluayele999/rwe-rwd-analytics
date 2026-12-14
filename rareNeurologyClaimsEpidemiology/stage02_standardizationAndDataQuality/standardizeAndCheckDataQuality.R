# standardizeAndCheckDataQuality.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Stage 02. Maps each vendor-style extract to the common analysis model, runs
#   the protocol data-quality checks, removes rows that fail a check whose action
#   is "dropped", and builds observation periods:
#     closed claims  enrollment spans merged when the gap is 45 days or less
#     open claims    periods inferred from claim activity, broken by gaps over 365 days
#   Every check is logged with its threshold and PASS / FAIL / INFO status.
#
# Expected inputs
#   data/rawVendorExtracts/<source>/*.csv from stage 01
#   config/studyParameters.json, config/therapyCodeCrosswalk.csv
#
# Expected outputs
#   data/standardized/person.csv
#   data/standardized/observationPeriod.csv
#   data/standardized/diagnosisEvent.csv
#   data/standardized/therapyEvent.csv
#   data/standardized/labResult.csv
#   outputs/listings/L01_dataQualityFindings.csv
#   outputs/listings/L02_dataQualityExampleRecords.csv
#   outputs/logs/stage02_standardizedRowCounts.csv
#
# How to run (from the repository home folder)
#   Rscript stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R

source("R/projectSetup.R")
source("R/vendorLayoutAdapters.R")
source("R/dataQualityFunctions.R")

stageName <- "Stage 02 standardization and data quality"
setup <- initializeStage(stageName)
parameters <- setup$parameters
thresholds <- parameters$dataQualityThresholdsPercent
dataQualityLog <- newDataQualityLog()

adapterBySource <- list(
  marketscanStyle = adaptMarketscanStyle,
  optumStyle = adaptOptumStyle,
  komodoStyle = adaptKomodoStyle
)

standardizedParts <- list(person = list(), observationPeriod = list(), diagnosisEvent = list(),
                          therapyEvent = list(), labResult = list())

for (sourceName in names(adapterBySource)) {
  message("  Standardizing ", sourceName)
  closedClaims <- isTRUE(parameters$sources[[sourceName]]$closedClaims)
  adapted <- adapterBySource[[sourceName]]()
  person <- adapted$person

  person <- recordCheck(dataQualityLog, sourceName, "person", "completeness", "missingSex", person,
                        is.na(person$sex), thresholds$missingSex, "flagged", c("personId", "birthYear", "sex"))
  person <- recordCheck(dataQualityLog, sourceName, "person", "completeness", "missingBirthYear", person,
                        is.na(person$birthYear), 0, "dropped", c("personId", "birthYear", "sex"))

  medicalClaim <- adapted$medicalClaim
  diagnosisColumns <- c("diagnosisCode1", "diagnosisCode2", "diagnosisCode3")
  medicalClaim[, (diagnosisColumns) := lapply(.SD, normalizeDiagnosisCode), .SDcols = diagnosisColumns]
  claimExampleColumns <- c("personId", "eventDate", "setting", "diagnosisCode1", "procedureCode")

  medicalClaim <- recordCheck(dataQualityLog, sourceName, "medicalClaim", "plausibility", "exactDuplicateClaimRow",
                              medicalClaim, duplicated(medicalClaim), thresholds$duplicateRows, "dropped",
                              claimExampleColumns)
  medicalClaim[, claimRowId := paste0(sourceName, "_", .I)]

  rawPrimary <- adapted$medicalClaim$diagnosisCode1
  invalidAnyPosition <- medicalClaim[, (!is.na(diagnosisCode1) & !isValidIcd10cmFormat(diagnosisCode1)) |
                                       (!is.na(diagnosisCode2) & !isValidIcd10cmFormat(diagnosisCode2)) |
                                       (!is.na(diagnosisCode3) & !isValidIcd10cmFormat(diagnosisCode3)) |
                                       is.na(diagnosisCode1)]
  medicalClaim <- recordCheck(dataQualityLog, sourceName, "medicalClaim", "conformance", "invalidOrMissingDiagnosisCode",
                              medicalClaim, invalidAnyPosition, thresholds$invalidDiagnosisCode,
                              "invalid code set to missing", claimExampleColumns)
  for (columnName in diagnosisColumns) {
    medicalClaim[!isValidIcd10cmFormat(get(columnName)), (columnName) := NA_character_]
  }

  if (closedClaims) {
    observationPeriod <- mergeEnrollmentSpans(adapted$enrollmentSpan[personId %in% person$personId],
                                              parameters$allowedEnrollmentGapDays)
    observationPeriod[, derivation := "enrollment"]
  } else {
    observationPeriod <- NULL
  }

  medicalClaim <- eventDateChecks(dataQualityLog, sourceName, "medicalClaim", medicalClaim, person,
                                  observationPeriod, parameters, closedClaims, claimExampleColumns)
  pharmacyClaim <- eventDateChecks(dataQualityLog, sourceName, "pharmacyClaim", adapted$pharmacyClaim, person,
                                   observationPeriod, parameters, closedClaims,
                                   c("personId", "eventDate", "ndcCode", "daysSupply"))

  if (!closedClaims) {
    activity <- rbindlist(list(medicalClaim[, .(personId, source, eventDate)],
                               pharmacyClaim[, .(personId, source, eventDate)]))
    observationPeriod <- deriveObservationFromActivity(activity, parameters$openClaimsActivityGapDays)
    observationPeriod[, derivation := "claimActivity"]
  }

  diagnosisEvent <- explodeDiagnosisEvents(medicalClaim)
  therapyEvent <- mapTherapyEvents(medicalClaim, pharmacyClaim, setup$therapyCrosswalk)
  therapyEvent <- therapyEvent[!grepl("^BACKGROUND_", therapyClass)]

  standardizedParts$person[[sourceName]] <- person
  standardizedParts$observationPeriod[[sourceName]] <- observationPeriod
  standardizedParts$diagnosisEvent[[sourceName]] <- diagnosisEvent
  standardizedParts$therapyEvent[[sourceName]] <- therapyEvent
  if (!is.null(adapted$labResult)) standardizedParts$labResult[[sourceName]] <- adapted$labResult
}

rowCounts <- list()
for (tableName in names(standardizedParts)) {
  combined <- rbindlist(standardizedParts[[tableName]], use.names = TRUE, fill = TRUE)
  writeTable(combined, file.path(projectFolders$standardized, paste0(tableName, ".csv")))
  rowCounts[[tableName]] <- data.table(table = tableName, rows = nrow(combined))
}

dataQuality <- summarizeDataQualityLog(dataQualityLog)
writeTable(dataQuality$findings, file.path(projectFolders$listings, "L01_dataQualityFindings.csv"))
writeTable(dataQuality$examples, file.path(projectFolders$listings, "L02_dataQualityExampleRecords.csv"))
writeTable(rbindlist(rowCounts), file.path(projectFolders$logs, "stage02_standardizedRowCounts.csv"))

print(dataQuality$findings[, .(source, tableName, checkName, rowsFailing, percentFailing, thresholdPercent, status)])
if (any(dataQuality$findings$status == "FAIL")) {
  warning("At least one data-quality check exceeded its protocol threshold. Review L01_dataQualityFindings.csv before freezing.")
}
finishStage(stageName)
