# studyDataSimulation.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Simulates a synthetic MRD-guided adjuvant study in resected stage II to IIIB
#   non-small cell lung cancer and writes it as SDTM-style domains. The design
#   follows the published outline of MRD-selected adjuvant trials: a post-surgery
#   landmark ctDNA test; MRD-positive patients are randomized to immunotherapy plus
#   chemotherapy or placebo plus chemotherapy; MRD-negative patients enter a
#   surveillance cohort. No trial data are used; every value comes from the
#   parameters in config/studyParameters.json.
#
#   Simulation logic
#     Residual disease is a latent state with a stage-dependent probability.
#     Each residual-disease patient has a latent tumor fraction. The tumor-informed
#     investigational assay detects fractions above a lower threshold than the
#     tumor-naive comparator assay, so most discordance is investigational
#     positive with comparator negative.
#     Recurrence is exponential, faster with residual disease and slowed by the
#     true immunotherapy hazard ratio. Recurrence is seen at the next scheduled
#     scan. Death follows recurrence. Loss to follow-up and the data cutoff censor.
#     Surveillance ctDNA turns positive a random lead time before recurrence.
#
#   Domains written
#     DM  demographics, arm, death     SC  stage, histology, PD-L1, smoking
#     DS  disposition milestones       LB  ctDNA results (landmark and surveillance)
#     RS  recurrence assessments by scan
#
# Expected inputs
#   Study parameters passed in from the stage 01 script.
#
# Expected outputs
#   In-memory list of domain tables, written to data/rawStudyDomains/ by stage 01.
#
# How to run
#   Not run directly. Called by stage01_studyDataGeneration/generateSyntheticStudyDomains.R.

assignStratifiedBlocks <- function(stratum, blockSize = 4) {
  arm <- character(length(stratum))
  for (stratumValue in unique(stratum)) {
    rows <- which(stratum == stratumValue)
    blocks <- ceiling(length(rows) / blockSize)
    sequence <- unlist(lapply(seq_len(blocks), function(i) sample(rep(c("IO", "PBO"), blockSize / 2))))
    arm[rows] <- sequence[seq_along(rows)]
  }
  arm
}

scheduledVisitMonths <- function(maximumMonths) {
  early <- seq(3, 24, by = 3)
  late <- seq(30, max(30, maximumMonths), by = 6)
  c(early, late)
}

simulateStudy <- function(parameters) {
  truth <- parameters$truth
  monthDays <- parameters$monthLengthDays
  patientCount <- parameters$patientsScreened
  siteCount <- 20

  patients <- data.table::data.table(
    sequence = seq_len(patientCount),
    siteId = sprintf("%03d", sample(seq_len(siteCount), patientCount, replace = TRUE)),
    age = pmin(85, pmax(35, round(rnorm(patientCount, 64, 9)))),
    sex = sample(c("F", "M"), patientCount, replace = TRUE, prob = c(0.42, 0.58)),
    stage = sample(c("II", "IIIA", "IIIB"), patientCount, replace = TRUE, prob = c(0.45, 0.40, 0.15)),
    histology = sample(c("NON-SQUAMOUS", "SQUAMOUS"), patientCount, replace = TRUE, prob = c(0.65, 0.35)),
    pdl1 = sample(c("<1%", "1-49%", ">=50%"), patientCount, replace = TRUE, prob = c(0.35, 0.35, 0.30)),
    smoking = sample(c("CURRENT", "FORMER", "NEVER"), patientCount, replace = TRUE, prob = c(0.25, 0.60, 0.15))
  )
  patients[, usubjid := sprintf("%s-%s-%04d", parameters$studyId, siteId, sequence)]
  patients[, screeningDate := parameters$enrollmentStartDate +
             floor(runif(.N, 0, parameters$enrollmentMonths * monthDays))]
  patients[, landmarkDate := screeningDate + floor(runif(.N, 0, 15))]

  residualProbability <- unlist(truth$residualDiseaseProbabilityByStage)[patients$stage]
  patients[, residualDisease := runif(.N) < residualProbability]
  medianFraction <- 0.03
  logSd <- 1.5
  investigationalThreshold <- exp(log(medianFraction) + qnorm(1 - truth$investigationalAssaySensitivity) * logSd)
  comparatorThreshold <- exp(log(medianFraction) + qnorm(1 - truth$comparatorAssaySensitivity) * logSd)
  patients[, tumorFraction := data.table::fifelse(residualDisease, exp(rnorm(.N, log(medianFraction), logSd)), 0)]

  patients[, investigationalResult := data.table::fcase(
    runif(.N) < truth$landmarkTestFailureRate, "NOT EVALUABLE",
    residualDisease & tumorFraction > investigationalThreshold, "POSITIVE",
    !residualDisease & runif(.N) < truth$investigationalAssayFalsePositiveRate, "POSITIVE",
    default = "NEGATIVE")]
  patients[, comparatorResult := data.table::fcase(
    investigationalResult == "NOT EVALUABLE" | runif(.N) < 0.03, "NOT EVALUABLE",
    residualDisease & tumorFraction > comparatorThreshold, "POSITIVE",
    !residualDisease & runif(.N) < truth$comparatorAssayFalsePositiveRate, "POSITIVE",
    default = "NEGATIVE")]
  patients[, meanTumorMoleculesPerMl := data.table::fifelse(
    investigationalResult == "POSITIVE",
    round(pmax(0.01, 1000 * data.table::fifelse(tumorFraction > 0, tumorFraction, 0.00002) * exp(rnorm(.N, 0, 0.2))), 3), 0)]

  patients[, cohort := data.table::fcase(
    investigationalResult == "POSITIVE", "RANDOMIZED",
    investigationalResult == "NEGATIVE", "SURVEILLANCE",
    default = "SCREEN FAILURE")]
  patients[, stratum := paste0(ifelse(stage == "II", "STAGE II", "STAGE III"), " / ",
                               ifelse(pdl1 == "<1%", "PD-L1 <1%", "PD-L1 >=1%"))]
  randomizedRows <- which(patients$cohort == "RANDOMIZED")
  patients[, arm := NA_character_]
  patients[randomizedRows, arm := assignStratifiedBlocks(stratum)]
  patients[cohort != "SCREEN FAILURE", startDate := landmarkDate + floor(runif(.N, 7, 22))]

  hazardResidual <- log(2) / truth$medianRecurrenceMonthsWithResidualDiseasePlacebo
  hazardNoResidual <- log(2) / truth$medianRecurrenceMonthsWithoutResidualDisease
  patients[, recurrenceHazard := data.table::fifelse(residualDisease, hazardResidual, hazardNoResidual)]
  patients[!is.na(arm) & arm == "IO", recurrenceHazard := recurrenceHazard * truth$trueHazardRatioImmunotherapy]
  patients[, recurrenceMonths := rexp(.N, recurrenceHazard)]
  patients[, deathMonths := data.table::fifelse(
    runif(.N) < 0.995,
    recurrenceMonths + rexp(.N, log(2) / truth$medianSurvivalAfterRecurrenceMonths),
    runif(.N, 1, 60))]
  monthlyLossRate <- -log(1 - truth$annualLossToFollowUp) / 12
  patients[, lossMonths := rexp(.N, monthlyLossRate)]
  patients[, cutoffMonths := as.numeric(parameters$dataCutoffDate - startDate) / monthDays]
  patients[, leadMonths := rexp(.N, 1 / truth$molecularLeadMonthsMean)]

  domains <- list(DM = list(), SC = list(), DS = list(), LB = list(), RS = list())
  for (rowIndex in seq_len(nrow(patients))) {
    patient <- patients[rowIndex]
    domains$LB[[length(domains$LB) + 1]] <- data.table::data.table(
      USUBJID = patient$usubjid, LBTESTCD = c("CTDNAINV", "CTDNACMP"),
      LBTEST = c("ctDNA MRD, investigational tumor-informed assay", "ctDNA MRD, comparator tumor-naive assay"),
      LBORRES = c(patient$investigationalResult, patient$comparatorResult),
      LBSTRESN = c(patient$meanTumorMoleculesPerMl, NA_real_), LBSTRESU = c("MTM/mL", NA_character_),
      VISIT = "POST-SURGERY LANDMARK", VISITNUM = 1, LBDTC = patient$landmarkDate)
    dispositionRows <- data.table::data.table(USUBJID = patient$usubjid, DSDECOD = "SCREENED", DSSTDTC = patient$screeningDate)
    deathDate <- as.Date(NA)

    if (patient$cohort == "SCREEN FAILURE") {
      dispositionRows <- rbind(dispositionRows, data.table::data.table(
        USUBJID = patient$usubjid, DSDECOD = "SCREEN FAILURE: LANDMARK MRD NOT EVALUABLE", DSSTDTC = patient$landmarkDate))
    } else {
      dispositionRows <- rbind(dispositionRows, data.table::data.table(
        USUBJID = patient$usubjid,
        DSDECOD = ifelse(patient$cohort == "RANDOMIZED", "RANDOMIZED", "ENROLLED: SURVEILLANCE COHORT"),
        DSSTDTC = patient$startDate))
      followUpEndMonths <- min(patient$lossMonths, patient$cutoffMonths, patient$deathMonths)
      visitMonths <- scheduledVisitMonths(patient$cutoffMonths)
      visitMonths <- visitMonths[visitMonths <= followUpEndMonths]
      recurrenceScan <- visitMonths[visitMonths >= patient$recurrenceMonths][1]
      scanMonths <- if (is.na(recurrenceScan)) visitMonths else visitMonths[visitMonths <= recurrenceScan]
      if (length(scanMonths) > 0) {
        scanDates <- patient$startDate + round(scanMonths * monthDays + rnorm(length(scanMonths), 0, 4))
        withinCutoff <- scanDates <= parameters$dataCutoffDate
        scanMonths <- scanMonths[withinCutoff]
        scanDates <- scanDates[withinCutoff]
      }
      if (length(scanMonths) > 0) {
        domains$RS[[length(domains$RS) + 1]] <- data.table::data.table(
          USUBJID = patient$usubjid, RSTESTCD = "RECUR", RSTEST = "Recurrence assessment by imaging",
          RSORRES = ifelse(!is.na(recurrenceScan) & scanMonths == recurrenceScan, "RECURRENCE", "NO RECURRENCE"),
          VISIT = sprintf("MONTH %d", scanMonths), RSDTC = scanDates)
        surveillanceMonths <- scanMonths
        molecularOnset <- patient$recurrenceMonths - patient$leadMonths
        positiveSurveillance <- surveillanceMonths >= molecularOnset &
          runif(length(surveillanceMonths)) < truth$surveillanceAssaySensitivityBeforeRecurrence
        positiveSurveillance <- positiveSurveillance | runif(length(surveillanceMonths)) < 0.005
        domains$LB[[length(domains$LB) + 1]] <- data.table::data.table(
          USUBJID = patient$usubjid, LBTESTCD = "CTDNAINV",
          LBTEST = "ctDNA MRD, investigational tumor-informed assay",
          LBORRES = ifelse(positiveSurveillance, "POSITIVE", "NEGATIVE"),
          LBSTRESN = ifelse(positiveSurveillance, round(exp(rnorm(length(surveillanceMonths), log(1), 1)), 3), 0),
          LBSTRESU = "MTM/mL", VISIT = sprintf("SURVEILLANCE MONTH %d", surveillanceMonths),
          VISITNUM = 1 + seq_along(surveillanceMonths), LBDTC = scanDates - floor(runif(length(scanDates), 0, 7)))
      }
      endDecode <- data.table::fcase(
        patient$deathMonths <= min(patient$lossMonths, patient$cutoffMonths), "DEATH",
        patient$lossMonths <= patient$cutoffMonths, "LOST TO FOLLOW-UP",
        default = "ONGOING AT DATA CUTOFF")
      endDate <- data.table::fcase(
        endDecode == "DEATH", patient$startDate + round(patient$deathMonths * monthDays),
        endDecode == "LOST TO FOLLOW-UP", patient$startDate + round(patient$lossMonths * monthDays),
        default = parameters$dataCutoffDate)
      if (endDecode == "DEATH") deathDate <- endDate
      dispositionRows <- rbind(dispositionRows, data.table::data.table(USUBJID = patient$usubjid, DSDECOD = endDecode, DSSTDTC = endDate))
    }
    domains$DS[[length(domains$DS) + 1]] <- dispositionRows

    domains$DM[[length(domains$DM) + 1]] <- data.table::data.table(
      STUDYID = parameters$studyId, USUBJID = patient$usubjid, SITEID = patient$siteId, AGE = patient$age, AGEU = "YEARS",
      SEX = patient$sex, ARMCD = ifelse(is.na(patient$arm), ifelse(patient$cohort == "SURVEILLANCE", "SURV", "SCRNFAIL"), patient$arm),
      ARM = ifelse(is.na(patient$arm), ifelse(patient$cohort == "SURVEILLANCE", "Surveillance (MRD-negative)", "Screen failure"),
                   unname(armLabels[patient$arm])),
      RFSTDTC = patient$startDate, DTHDTC = deathDate, DTHFL = ifelse(is.na(deathDate), "", "Y"),
      STRATUM = ifelse(patient$cohort == "RANDOMIZED", patient$stratum, ""))
    domains$SC[[length(domains$SC) + 1]] <- data.table::data.table(
      USUBJID = patient$usubjid, SCTESTCD = c("STAGE", "HISTOL", "PDL1", "SMOKSTAT"),
      SCTEST = c("Pathological stage", "Histology", "PD-L1 tumor proportion score", "Smoking status"),
      SCORRES = c(patient$stage, patient$histology, patient$pdl1, patient$smoking))
  }

  list(
    domains = lapply(domains, data.table::rbindlist),
    truth = patients[, .(USUBJID = usubjid, residualDisease, tumorFraction, recurrenceMonths)]
  )
}
