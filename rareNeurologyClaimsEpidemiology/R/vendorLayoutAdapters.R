# vendorLayoutAdapters.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Reads each vendor-style extract and maps it to one common analysis model, so
#   that every later stage runs the same code on every source. The adapters carry
#   the source-specific rules:
#     marketscanStyle  ICD codes stored without a decimal point; birth year only;
#                      SEX coded 1/2; drugs given in clinic appear as HCPCS codes on
#                      outpatient claims; no death date.
#     optumStyle       POS 21 marks an inpatient stay; death reported as YYYYMM and
#                      imputed to day 15; lab results available.
#     komodoStyle      open claims with no enrollment table; dotted ICD codes in one
#                      pipe-delimited field; observation is inferred from claim
#                      activity, which makes person-time an approximation.
#
# Common model produced (one data.table each, with a source column)
#   person            personId, source, birthYear, birthDateImputed, sex, deathDate
#   enrollmentSpan    personId, source, spanStart, spanEnd (closed claims only, as delivered)
#   medicalClaim      claimRowId, personId, source, eventDate, setting,
#                     diagnosisCode1..3 (normalized), procedureCode
#   pharmacyClaim     personId, source, eventDate, ndcCode, daysSupply
#   labResult         personId, source, eventDate, testName, resultText
#
# Expected inputs
#   data/rawVendorExtracts/<source>/*.csv written by stage 01
#
# Expected outputs
#   In-memory list returned to stage02_standardizationAndDataQuality.
#
# How to run
#   Not run directly. Called by stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R.

normalizeDiagnosisCode <- function(codes) {
  normalized <- toupper(gsub("[.[:space:]]", "", as.character(codes)))
  normalized[is.na(normalized) | normalized == ""] <- NA_character_
  normalized
}

isValidIcd10cmFormat <- function(codes) {
  !is.na(codes) & grepl("^[A-TV-Z][0-9][0-9A-Z]{1,5}$", codes)
}

readExtract <- function(sourceName, tableName) {
  data.table::fread(file.path(projectFolders$rawVendorExtracts, sourceName, paste0(tableName, ".csv")),
                    colClasses = "character", na.strings = c("", "NA"))
}

asDateColumn <- function(values) as.Date(values)

imputedBirthDate <- function(birthYear) as.Date(sprintf("%s-07-01", birthYear))

adaptMarketscanStyle <- function() {
  enrollment <- readExtract("marketscanStyle", "enrollment_detail")
  inpatient <- readExtract("marketscanStyle", "inpatient_admissions")
  outpatient <- readExtract("marketscanStyle", "outpatient_services")
  pharmacy <- readExtract("marketscanStyle", "outpatient_pharmacy_claims")

  person <- unique(enrollment[, .(personId = paste0("MS", ENROLID), birthYear = as.integer(DOBYR),
                                  sex = data.table::fifelse(SEX == "1", "M", data.table::fifelse(SEX == "2", "F", NA_character_)))])
  person[, `:=`(source = "marketscanStyle", birthDateImputed = imputedBirthDate(birthYear), deathDate = as.Date(NA))]

  enrollmentSpan <- enrollment[, .(personId = paste0("MS", ENROLID), source = "marketscanStyle",
                                   spanStart = asDateColumn(DTSTART), spanEnd = asDateColumn(DTEND))]

  medicalClaim <- data.table::rbindlist(list(
    inpatient[, .(personId = paste0("MS", ENROLID), eventDate = asDateColumn(ADMDATE), setting = "inpatient",
                  diagnosisCode1 = DX1, diagnosisCode2 = DX2, diagnosisCode3 = DX3, procedureCode = NA_character_)],
    outpatient[, .(personId = paste0("MS", ENROLID), eventDate = asDateColumn(SVCDATE), setting = "outpatient",
                   diagnosisCode1 = DX1, diagnosisCode2 = DX2, diagnosisCode3 = NA_character_, procedureCode = PROC1)]
  ))
  medicalClaim[, source := "marketscanStyle"]

  pharmacyClaim <- pharmacy[, .(personId = paste0("MS", ENROLID), source = "marketscanStyle",
                                eventDate = asDateColumn(SVCDATE), ndcCode = NDCNUM, daysSupply = as.integer(DAYSUPP))]

  list(person = person, enrollmentSpan = enrollmentSpan, medicalClaim = medicalClaim,
       pharmacyClaim = pharmacyClaim, labResult = NULL)
}

adaptOptumStyle <- function() {
  enrollment <- readExtract("optumStyle", "member_enrollment")
  medical <- readExtract("optumStyle", "medical_claims")
  pharmacy <- readExtract("optumStyle", "pharmacy_claims")
  labs <- readExtract("optumStyle", "lab_results")

  person <- unique(enrollment[, .(personId = paste0("OP", PATID), birthYear = as.integer(YRDOB),
                                  sex = data.table::fifelse(GDR_CD %in% c("M", "F"), GDR_CD, NA_character_),
                                  deathMonth = DOD)])
  person[, `:=`(source = "optumStyle", birthDateImputed = imputedBirthDate(birthYear), deathDate = as.Date(NA))]
  person[!grepl("^[0-9]{6}$", deathMonth), deathMonth := NA_character_]
  person[!is.na(deathMonth),
         deathDate := as.Date(paste0(substr(deathMonth, 1, 4), "-", substr(deathMonth, 5, 6), "-15"))]
  person[, deathMonth := NULL]

  enrollmentSpan <- enrollment[, .(personId = paste0("OP", PATID), source = "optumStyle",
                                   spanStart = asDateColumn(ELIGEFF), spanEnd = asDateColumn(ELIGEND))]

  medicalClaim <- medical[, .(personId = paste0("OP", PATID), source = "optumStyle", eventDate = asDateColumn(FST_DT),
                              setting = data.table::fifelse(POS == "21", "inpatient", "outpatient"),
                              diagnosisCode1 = DIAG1, diagnosisCode2 = DIAG2, diagnosisCode3 = DIAG3,
                              procedureCode = PROC_CD)]
  pharmacyClaim <- pharmacy[, .(personId = paste0("OP", PATID), source = "optumStyle",
                                eventDate = asDateColumn(FILL_DT), ndcCode = NDC, daysSupply = as.integer(DAYS_SUP))]
  labResult <- labs[, .(personId = paste0("OP", PATID), source = "optumStyle",
                        eventDate = asDateColumn(LAB_DT), testName = TEST_NAME, resultText = RSLT_TXT)]

  list(person = person, enrollmentSpan = enrollmentSpan, medicalClaim = medicalClaim,
       pharmacyClaim = pharmacyClaim, labResult = labResult)
}

adaptKomodoStyle <- function() {
  patients <- readExtract("komodoStyle", "patients")
  medical <- readExtract("komodoStyle", "medical_events")
  pharmacy <- readExtract("komodoStyle", "pharmacy_events")

  person <- patients[, .(personId = paste0("KO", patient_id), source = "komodoStyle",
                         birthYear = as.integer(birth_year),
                         sex = data.table::fifelse(gender %in% c("M", "F"), gender, NA_character_))]
  person[, `:=`(birthDateImputed = imputedBirthDate(birthYear), deathDate = as.Date(NA))]

  splitCodes <- data.table::tstrsplit(medical$diagnosis_codes, "|", fixed = TRUE, fill = NA_character_)
  while (length(splitCodes) < 3) splitCodes[[length(splitCodes) + 1]] <- NA_character_
  medicalClaim <- medical[, .(personId = paste0("KO", patient_id), source = "komodoStyle",
                              eventDate = asDateColumn(service_date),
                              setting = data.table::fifelse(claim_type == "INSTITUTIONAL_INPATIENT", "inpatient", "outpatient"),
                              diagnosisCode1 = splitCodes[[1]], diagnosisCode2 = splitCodes[[2]],
                              diagnosisCode3 = splitCodes[[3]], procedureCode = procedure_code)]
  pharmacyClaim <- pharmacy[, .(personId = paste0("KO", patient_id), source = "komodoStyle",
                                eventDate = asDateColumn(fill_date), ndcCode = ndc11, daysSupply = as.integer(days_supply))]

  list(person = person, enrollmentSpan = NULL, medicalClaim = medicalClaim,
       pharmacyClaim = pharmacyClaim, labResult = NULL)
}

mergeEnrollmentSpans <- function(spans, allowedGapDays) {
  if (is.null(spans) || nrow(spans) == 0) return(spans)
  spans <- data.table::copy(spans)
  data.table::setorder(spans, personId, spanStart, spanEnd)
  spans[, runningEnd := as.Date(cummax(as.numeric(spanEnd)), origin = "1970-01-01"), by = personId]
  spans[, previousEnd := data.table::shift(runningEnd), by = personId]
  spans[, startsNewPeriod := is.na(previousEnd) | as.numeric(spanStart - previousEnd) > (allowedGapDays + 1)]
  spans[, periodNumber := cumsum(startsNewPeriod), by = personId]
  spans[, .(periodStart = min(spanStart), periodEnd = max(spanEnd), spansMerged = .N),
        by = .(personId, source, periodNumber)][, periodNumber := NULL][]
}

collapseMonthlyEnrollmentToSpans <- function(monthlyRows, allowedGapDays = 0) {
  spans <- monthlyRows[, .(personId, source, spanStart = as.Date(monthStart), spanEnd = as.Date(monthEnd))]
  mergeEnrollmentSpans(spans, allowedGapDays)
}

deriveObservationFromActivity <- function(eventDates, maximumGapDays) {
  activity <- unique(eventDates[, .(personId, source, eventDate)])
  data.table::setorder(activity, personId, eventDate)
  activity[, previousDate := data.table::shift(eventDate), by = personId]
  activity[, startsNewPeriod := is.na(previousDate) | as.numeric(eventDate - previousDate) > maximumGapDays]
  activity[, periodNumber := cumsum(startsNewPeriod), by = personId]
  activity[, .(periodStart = min(eventDate), periodEnd = max(eventDate), spansMerged = NA_integer_),
           by = .(personId, source, periodNumber)][, periodNumber := NULL][]
}

explodeDiagnosisEvents <- function(medicalClaim) {
  long <- data.table::melt(
    medicalClaim[, .(claimRowId, personId, source, eventDate, setting, diagnosisCode1, diagnosisCode2, diagnosisCode3)],
    id.vars = c("claimRowId", "personId", "source", "eventDate", "setting"),
    measure.vars = c("diagnosisCode1", "diagnosisCode2", "diagnosisCode3"),
    variable.name = "diagnosisPosition", value.name = "diagnosisCode")
  long <- long[!is.na(diagnosisCode)]
  long[, diagnosisPosition := as.integer(sub("diagnosisCode", "", diagnosisPosition))]
  long[]
}

mapTherapyEvents <- function(medicalClaim, pharmacyClaim, therapyCrosswalk) {
  pharmacyMap <- therapyCrosswalk[codeSystem == "NDC", .(ndcCode = code, therapyClass, benefitType)]
  medicalMap <- therapyCrosswalk[codeSystem == "HCPCS_SYNTHETIC", .(procedureCode = code, therapyClass, benefitType)]
  fromPharmacy <- pharmacyMap[pharmacyClaim, on = "ndcCode", nomatch = 0L][
    , .(personId, source, eventDate, therapyClass, benefitType, daysSupply, sourceCode = ndcCode)]
  fromMedical <- medicalMap[medicalClaim, on = "procedureCode", nomatch = 0L][
    , .(personId, source, eventDate, therapyClass, benefitType, daysSupply = NA_integer_, sourceCode = procedureCode)]
  data.table::rbindlist(list(fromPharmacy, fromMedical))
}
