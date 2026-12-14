# analysisDatasetFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Production derivation of the ADaM-style analysis datasets from the locked
#   SDTM-style domains, following the variable specifications in
#   docs/analysisDatasetSpecifications.md.
#     deriveAdsl()   one record per subject: demographics, baseline
#                    characteristics, landmark assay results, cohort, arm, strata,
#                    population flags, death and last-known-alive dates
#     deriveAdtte()  time-to-event parameters DFS and OS in months
#     deriveAdmrd()  one record per ctDNA test with analysis date and study day
#
# Expected inputs
#   Locked domains DM, SC, DS, LB, RS and the study parameters.
#
# Expected outputs
#   In-memory ADSL, ADTTE and ADMRD tables written by stage 03.
#
# How to run
#   Not run directly. Called by stage03_analysisDatasets/deriveAnalysisDatasets.R.

deriveAdsl <- function(domains, parameters) {
  dm <- domains$DM
  characteristics <- data.table::dcast(domains$SC, USUBJID ~ SCTESTCD, value.var = "SCORRES")
  landmark <- domains$LB[VISIT == "POST-SURGERY LANDMARK"]
  landmarkWide <- data.table::dcast(landmark, USUBJID ~ LBTESTCD, value.var = "LBORRES")
  data.table::setnames(landmarkWide, c("CTDNAINV", "CTDNACMP"), c("INVLAND", "CMPLAND"))
  landmarkDetail <- landmark[LBTESTCD == "CTDNAINV", .(USUBJID, LANDDT = as.Date(LBDTC), MTMLAND = LBSTRESN)]

  endOfStudy <- domains$DS[DSDECOD %in% c("DEATH", "LOST TO FOLLOW-UP", "ONGOING AT DATA CUTOFF"),
                           .(USUBJID, EOSSTT = DSDECOD, EOSDT = as.Date(DSSTDTC))]
  contactDates <- data.table::rbindlist(list(
    domains$RS[, .(USUBJID, contactDate = as.Date(RSDTC))],
    domains$LB[, .(USUBJID, contactDate = as.Date(LBDTC))],
    domains$DS[DSDECOD != "DEATH", .(USUBJID, contactDate = as.Date(DSSTDTC))]))
  lastContact <- contactDates[, .(LSTCONDT = max(contactDate)), by = USUBJID]

  adsl <- dm[, .(STUDYID, USUBJID, SITEID, AGE, SEX, ARMCD, ARM, STRATUM,
                 STARTDT = as.Date(RFSTDTC), DTHDT = as.Date(DTHDTC))]
  adsl <- characteristics[, .(USUBJID, STAGE, HISTOL, PDL1, SMOKSTAT)][adsl, on = "USUBJID"]
  adsl <- landmarkWide[adsl, on = "USUBJID"]
  adsl <- landmarkDetail[adsl, on = "USUBJID"]
  adsl <- endOfStudy[adsl, on = "USUBJID"]
  adsl <- lastContact[adsl, on = "USUBJID"]

  adsl[, COHORT := data.table::fcase(ARMCD %in% c("IO", "PBO"), "RANDOMIZED", ARMCD == "SURV", "SURVEILLANCE",
                                     default = "SCREEN FAILURE")]
  adsl[, TRT01P := data.table::fifelse(COHORT == "RANDOMIZED", ARM, NA_character_)]
  adsl[, TRT01PN := data.table::fcase(ARMCD == "IO", 1L, ARMCD == "PBO", 2L, default = NA_integer_)]
  adsl[, STAGEGR := data.table::fifelse(STAGE == "II", "Stage II", "Stage III")]
  adsl[, PDL1GR := data.table::fifelse(PDL1 == "<1%", "PD-L1 <1%", "PD-L1 >=1%")]
  adsl[, `:=`(
    ITTFL = data.table::fifelse(COHORT == "RANDOMIZED", "Y", "N"),
    SURVFL = data.table::fifelse(COHORT == "SURVEILLANCE", "Y", "N"),
    CONCFL = data.table::fifelse(INVLAND %in% c("POSITIVE", "NEGATIVE") & CMPLAND %in% c("POSITIVE", "NEGATIVE"), "Y", "N"),
    CLINPFL = data.table::fifelse(INVLAND %in% c("POSITIVE", "NEGATIVE") & ARMCD %in% c("PBO", "SURV"), "Y", "N"))]
  adsl[, LSTALVDT := data.table::fifelse(!is.na(DTHDT), DTHDT, LSTCONDT)]
  adsl[, CUTDT := parameters$dataCutoffDate]
  data.table::setcolorder(adsl, c("STUDYID", "USUBJID", "SITEID", "AGE", "SEX", "STAGE", "STAGEGR", "HISTOL", "PDL1", "PDL1GR",
                                  "SMOKSTAT", "COHORT", "ARMCD", "ARM", "TRT01P", "TRT01PN", "STRATUM", "ITTFL", "SURVFL",
                                  "CONCFL", "CLINPFL", "LANDDT", "INVLAND", "CMPLAND", "MTMLAND", "STARTDT", "DTHDT",
                                  "LSTALVDT", "EOSSTT", "EOSDT", "CUTDT"))
  adsl[, LSTCONDT := NULL]
  adsl[order(USUBJID)]
}

deriveAdtte <- function(adsl, domains, parameters) {
  monthDays <- parameters$monthLengthDays
  enrolled <- adsl[COHORT != "SCREEN FAILURE", .(USUBJID, STARTDT, DTHDT, LSTALVDT)]
  assessments <- domains$RS[, .(USUBJID, RSDTC = as.Date(RSDTC), RSORRES)]
  firstRecurrence <- assessments[RSORRES == "RECURRENCE", .(RECDT = min(RSDTC)), by = USUBJID]
  lastAssessment <- assessments[RSORRES == "NO RECURRENCE", .(LASTASDT = max(RSDTC)), by = USUBJID]
  dfs <- lastAssessment[firstRecurrence[enrolled, on = "USUBJID"], on = "USUBJID"]
  dfs[, eventDate := pmin(RECDT, DTHDT, na.rm = TRUE)]
  dfs[, `:=`(PARAMCD = "DFS", PARAM = "Disease-free survival (months)")]
  dfs[, CNSR := data.table::fifelse(is.na(eventDate), 1L, 0L)]
  dfs[, ADT := data.table::fifelse(CNSR == 0L, eventDate, data.table::fifelse(is.na(LASTASDT), STARTDT, LASTASDT))]
  dfs[, EVNTDESC := data.table::fcase(
    CNSR == 1L, NA_character_,
    !is.na(RECDT) & RECDT == eventDate, "RECURRENCE",
    default = "DEATH WITHOUT RECURRENCE")]
  dfs[, CNSDTDSC := data.table::fifelse(CNSR == 1L,
                                        data.table::fifelse(is.na(LASTASDT), "NO POST-BASELINE ASSESSMENT", "LAST DISEASE ASSESSMENT"),
                                        NA_character_)]

  os <- enrolled[, .(USUBJID, STARTDT, PARAMCD = "OS", PARAM = "Overall survival (months)",
                     CNSR = data.table::fifelse(is.na(DTHDT), 1L, 0L),
                     ADT = data.table::fifelse(is.na(DTHDT), LSTALVDT, DTHDT),
                     EVNTDESC = data.table::fifelse(is.na(DTHDT), NA_character_, "DEATH"),
                     CNSDTDSC = data.table::fifelse(is.na(DTHDT), "LAST KNOWN ALIVE", NA_character_))]
  adtte <- data.table::rbindlist(list(dfs[, .(USUBJID, PARAMCD, PARAM, STARTDT, ADT, CNSR, EVNTDESC, CNSDTDSC)],
                                      os[, .(USUBJID, PARAMCD, PARAM, STARTDT, ADT, CNSR, EVNTDESC, CNSDTDSC)]))
  adtte[, AVAL := as.numeric(ADT - STARTDT + 1) / monthDays]
  adtte <- adsl[, .(USUBJID, COHORT, ARMCD, TRT01P, TRT01PN, STRATUM, STAGEGR, PDL1GR, HISTOL, ITTFL, SURVFL, CLINPFL, INVLAND)][
    adtte, on = "USUBJID"]
  adtte[order(PARAMCD, USUBJID)]
}

deriveAdmrd <- function(adsl, domains) {
  tests <- domains$LB[, .(USUBJID, PARAMCD = LBTESTCD, PARAM = LBTEST, AVISIT = VISIT, AVISITN = VISITNUM,
                          ADT = as.Date(LBDTC), AVALC = LBORRES, AVAL = LBSTRESN)]
  tests <- adsl[, .(USUBJID, COHORT, ARMCD, STARTDT)][tests, on = "USUBJID"]
  tests[, ADY := data.table::fifelse(is.na(STARTDT), NA_real_,
                                     data.table::fifelse(ADT >= STARTDT, as.numeric(ADT - STARTDT) + 1, as.numeric(ADT - STARTDT)))]
  tests[, LANDFL := data.table::fifelse(AVISIT == "POST-SURGERY LANDMARK", "Y", "N")]
  tests[order(USUBJID, PARAMCD, AVISITN)]
}
