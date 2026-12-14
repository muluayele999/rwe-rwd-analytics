# syntheticDataFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Simulates a population with a known disease history for each synthetic data
#   source, then writes that history out in the table layout of the source it
#   imitates. The simulation is enriched for five rare neurological phenotypes so
#   that the counts are large enough to demonstrate the methods. Rates produced
#   from these data are NOT population estimates.
#
#   Simulation layers
#     1. Persons: birth date, sex, true disease status, diagnosis date, death date.
#     2. Coverage: enrollment spans, some with short and some with long gaps.
#     3. Clinical events: presenting symptoms, diagnosis visits, admissions,
#        disease-specific therapy fills and administrations, genetic tests.
#     4. Coding noise: single rule-out diagnoses, a share of which are followed by
#        a second code and so pass a two-code case definition (false positives).
#     5. Capture: closed claims keep events inside enrollment only; open claims
#        keep a random share of events and carry no enrollment table.
#     6. Data defects: duplicate rows, malformed codes, dates before birth, dates
#        after the data end, events outside enrollment, missing sex, claims after
#        death. Stage 02 has to find and handle these.
#
# Expected inputs
#   Study parameters, phenotype code lists and therapy crosswalk, passed in from
#   the calling stage script.
#
# Expected outputs
#   In-memory data.tables returned to stage01_syntheticDataGeneration, which writes
#   them to data/rawVendorExtracts/<source>/.
#
# How to run
#   Not run directly. Called by stage01_syntheticDataGeneration/generateSyntheticVendorExtracts.R.

diseaseSimulationSettings <- data.table::data.table(
  phenotype = c("SMA", "FA", "ALS", "DRAVET", "LGS"),
  probability = c(0.020, 0.012, 0.012, 0.015, 0.012),
  minimumDiagnosisAgeYears = c(0.1, 5, 35, 0.3, 1),
  maximumDiagnosisAgeYears = c(30, 40, 80, 3, 9),
  symptomDelayMedianDays = c(120, 900, 330, 240, 365),
  inpatientAtDiagnosisProbability = c(0.35, 0.10, 0.25, 0.40, 0.30),
  geneticTestProbability = c(0.6, 0.6, 0.3, 0.6, 0)
)

backgroundDiagnosisCodes <- c("J069", "Z0000", "I10", "E119", "M5450", "K219", "F419", "J45909", "R51", "Z23")
backgroundTherapyNdc <- c("99999900101", "99999900201", "99999900301", "99999900401")
earliestDiagnosisDate <- as.Date("2012-01-01")

simulateDosingDates <- function(startDate, stopDate, intervalMean, jitterRate = 8) {
  if (is.na(startDate) || startDate > stopDate) return(as.Date(character(0)))
  doseDates <- numeric(0)
  currentDate <- as.numeric(startDate)
  repeat {
    doseDates <- c(doseDates, currentDate)
    if (runif(1) < 0.015) break
    currentDate <- currentDate + intervalMean + floor(rexp(1, 1 / jitterRate))
    if (currentDate > as.numeric(stopDate)) break
  }
  as.Date(doseDates, origin = "1970-01-01")
}

simulateIntrathecalDates <- function(startDate, stopDate, loadingOffsets, maintenanceIntervalDays) {
  if (is.na(startDate) || startDate > stopDate) return(as.Date(character(0)))
  doseDates <- as.numeric(startDate) + loadingOffsets
  currentDate <- max(doseDates)
  repeat {
    lateDelay <- if (runif(1) < 0.15) runif(1, 30, 120) else 0
    currentDate <- currentDate + maintenanceIntervalDays + round(rnorm(1, 0, 12)) + round(lateDelay)
    if (currentDate > as.numeric(stopDate)) break
    doseDates <- c(doseDates, currentDate)
  }
  doseDates <- doseDates[doseDates <= as.numeric(stopDate)]
  as.Date(doseDates, origin = "1970-01-01")
}

simulatePersons <- function(personCount, minimumAge, maximumAge, dataEndDate) {
  ageAtDataEnd <- sample(minimumAge:maximumAge, personCount, replace = TRUE)
  birthDate <- dataEndDate - round(ageAtDataEnd * 365.25) - floor(runif(personCount, 0, 365))
  data.table::data.table(
    personKey = seq_len(personCount),
    birthDate = birthDate,
    sex = sample(c("F", "M"), personCount, replace = TRUE),
    phenotype = NA_character_,
    diagnosisDate = as.Date(NA),
    diagnosisAgeYears = NA_real_,
    deathDate = as.Date(NA),
    isFalsePositive = FALSE
  )
}

simulateEnrollmentSpans <- function(persons, dataStartDate, dataEndDate) {
  personCount <- nrow(persons)
  latestStart <- as.Date("2023-06-30")
  spanStart <- dataStartDate + floor(runif(personCount, 0, as.numeric(latestStart - dataStartDate)))
  spanStart <- pmax(spanStart, persons$birthDate)
  spanEnd <- pmin(spanStart + 60 + floor(rexp(personCount, 1 / 1400)), dataEndDate)
  spans <- data.table::data.table(personKey = persons$personKey, spanStart = spanStart, spanEnd = spanEnd)

  splitRows <- which(runif(personCount) < 0.20 & as.numeric(spans$spanEnd - spans$spanStart) > 400)
  if (length(splitRows) > 0) {
    cutDate <- spans$spanStart[splitRows] +
      floor(as.numeric(spans$spanEnd[splitRows] - spans$spanStart[splitRows]) * runif(length(splitRows), 0.2, 0.8))
    gapDays <- 15 + floor(runif(length(splitRows), 0, 185))
    secondSpans <- data.table::data.table(
      personKey = spans$personKey[splitRows],
      spanStart = cutDate + gapDays,
      spanEnd = spans$spanEnd[splitRows]
    )
    spans[splitRows, spanEnd := cutDate]
    spans <- data.table::rbindlist(list(spans, secondSpans[spanStart < spanEnd]))
  }
  data.table::setorder(spans, personKey, spanStart)
  spans
}

assignTrueDiseases <- function(persons, dataEndDate) {
  personCount <- nrow(persons)
  draw <- runif(personCount)
  cumulativeProbability <- cumsum(diseaseSimulationSettings$probability)
  assigned <- findInterval(draw, c(0, cumulativeProbability), left.open = FALSE)
  diseasedRows <- which(assigned >= 1 & assigned <= nrow(diseaseSimulationSettings))
  phenotypeAssigned <- diseaseSimulationSettings$phenotype[assigned[diseasedRows]]
  settings <- diseaseSimulationSettings[match(phenotypeAssigned, phenotype)]

  diagnosisAge <- runif(length(diseasedRows), settings$minimumDiagnosisAgeYears, settings$maximumDiagnosisAgeYears)
  isSma <- phenotypeAssigned == "SMA"
  earlySma <- isSma & runif(length(diseasedRows)) < 0.6
  diagnosisAge[earlySma] <- runif(sum(earlySma), 0.1, 2)
  simulatedDiagnosisDate <- persons$birthDate[diseasedRows] + round(diagnosisAge * 365.25)

  keep <- simulatedDiagnosisDate >= earliestDiagnosisDate & simulatedDiagnosisDate <= (dataEndDate - 60)
  persons[diseasedRows[keep], `:=`(
    phenotype = phenotypeAssigned[keep],
    diagnosisDate = simulatedDiagnosisDate[keep],
    diagnosisAgeYears = diagnosisAge[keep]
  )]

  alsRows <- which(persons$phenotype == "ALS")
  persons[alsRows, deathDate := diagnosisDate + round(rexp(length(alsRows), 1 / (3.5 * 365.25)))]
  infantSmaRows <- which(persons$phenotype == "SMA" & persons$diagnosisAgeYears < 0.5 & runif(nrow(persons)) < 0.2)
  persons[infantSmaRows, deathDate := diagnosisDate + round(runif(length(infantSmaRows), 90, 730))]
  persons[!is.na(deathDate) & deathDate > dataEndDate, deathDate := as.Date(NA)]
  persons
}

primaryDiagnosisCode <- function(phenotype, diagnosisAgeYears) {
  switch(phenotype,
    SMA = if (diagnosisAgeYears < 0.5) "G120" else "G121",
    FA = "G1111",
    ALS = "G1221",
    DRAVET = sample(c("G40833", "G40834"), 1),
    LGS = sample(c("G40812", "G40813", "G40814"), 1)
  )
}

simulateTherapyForPerson <- function(phenotype, diagnosisDate, diagnosisAgeYears, birthDate, lastDate) {
  therapyRows <- list()
  addOral <- function(therapyClass, startDate, stopDate = lastDate) {
    fillDates <- simulateDosingDates(startDate, stopDate, intervalMean = 30)
    if (length(fillDates) > 0) {
      therapyRows[[length(therapyRows) + 1]] <<- data.table::data.table(
        eventDate = fillDates, therapyClass = therapyClass, daysSupply = 30L)
    }
  }
  addAdministered <- function(therapyClass, eventDates) {
    if (length(eventDates) > 0) {
      therapyRows[[length(therapyRows) + 1]] <<- data.table::data.table(
        eventDate = eventDates, therapyClass = therapyClass, daysSupply = NA_integer_)
    }
  }

  if (phenotype == "SMA" && runif(1) < 0.75) {
    startDate <- diagnosisDate + round(rexp(1, 1 / 75))
    ageAtStart <- as.numeric(startDate - birthDate) / 365.25
    if (ageAtStart < 2 && startDate >= as.Date("2019-06-01") && runif(1) < 0.3) {
      addAdministered("GENE_THERAPY_SMN1", startDate)
    } else if (startDate >= as.Date("2020-08-15") && runif(1) < 0.5) {
      addOral("SPLICING_MODIFIER_ORAL_SMN2", startDate)
    } else {
      if (startDate < as.Date("2017-01-01")) startDate <- as.Date("2017-01-15") + round(rexp(1, 1 / 60))
      switchDate <- as.Date(NA)
      if (startDate < as.Date("2021-01-01") && runif(1) < 0.2) {
        switchDate <- as.Date("2021-01-01") + floor(runif(1, 0, 900))
      }
      asoStop <- if (is.na(switchDate)) lastDate else min(switchDate - 1, lastDate)
      addAdministered("ASO_INTRATHECAL_SMN2",
                      simulateIntrathecalDates(startDate, asoStop, c(0, 14, 28, 63), 120))
      if (!is.na(switchDate) && switchDate <= lastDate) addOral("SPLICING_MODIFIER_ORAL_SMN2", switchDate)
    }
  }
  if (phenotype == "FA" && runif(1) < 0.5) {
    addOral("NRF2_ACTIVATOR_ORAL",
            max(diagnosisDate + round(rexp(1, 1 / 120)), as.Date("2023-03-01") + round(rexp(1, 1 / 60))))
  }
  if (phenotype == "ALS") {
    if (runif(1) < 0.75) addOral("GLUTAMATE_MODULATOR_ORAL", diagnosisDate + round(rexp(1, 1 / 45)))
    if (runif(1) < 0.03) {
      sodStart <- max(diagnosisDate + round(rexp(1, 1 / 90)), as.Date("2023-05-01"))
      addAdministered("ASO_INTRATHECAL_SOD1", simulateIntrathecalDates(sodStart, lastDate, c(0, 14, 28), 28))
    }
  }
  if (phenotype == "DRAVET") {
    if (runif(1) < 0.60) addOral("CANNABIDIOL_ORAL",
                                 max(diagnosisDate + round(rexp(1, 1 / 120)), as.Date("2018-11-01")))
    if (runif(1) < 0.35) addOral("SEROTONERGIC_ANTISEIZURE_ORAL",
                                 max(diagnosisDate + round(rexp(1, 1 / 200)), as.Date("2020-07-01")))
  }
  if (phenotype == "LGS") {
    if (runif(1) < 0.55) addOral("CANNABIDIOL_ORAL",
                                 max(diagnosisDate + round(rexp(1, 1 / 150)), as.Date("2018-11-01")))
    if (runif(1) < 0.25) addOral("SEROTONERGIC_ANTISEIZURE_ORAL",
                                 max(diagnosisDate + round(rexp(1, 1 / 300)), as.Date("2022-04-01")))
  }
  if (length(therapyRows) == 0) return(NULL)
  therapyEvents <- data.table::rbindlist(therapyRows)
  therapyEvents[eventDate <= lastDate]
}

simulateDiseaseEvents <- function(persons, codeLists, dataEndDate) {
  diseased <- persons[!is.na(phenotype)]
  diagnosisRows <- list()
  symptomRows <- list()
  therapyRows <- list()
  labRows <- list()

  for (rowIndex in seq_len(nrow(diseased))) {
    person <- diseased[rowIndex]
    settings <- diseaseSimulationSettings[phenotype == person$phenotype]
    lastDate <- if (is.na(person$deathDate)) dataEndDate else min(person$deathDate, dataEndDate)
    mainCode <- primaryDiagnosisCode(person$phenotype, person$diagnosisAgeYears)

    symptomCodes <- codeLists[phenotype == person$phenotype & role == "presenting_symptom", code]
    delayDays <- rgamma(1, shape = 2, scale = settings$symptomDelayMedianDays / 1.68)
    symptomCount <- 1 + rpois(1, 2)
    symptomDates <- person$diagnosisDate - round(delayDays * runif(symptomCount))
    symptomDates <- pmax(symptomDates, person$birthDate)
    symptomRows[[rowIndex]] <- data.table::data.table(
      personKey = person$personKey, eventDate = symptomDates,
      diagnosisCode = sample(symptomCodes, symptomCount, replace = TRUE), setting = "outpatient")

    followUpGaps <- runif(40, 60, 200)
    followUpDates <- person$diagnosisDate + round(cumsum(followUpGaps))
    followUpDates <- followUpDates[followUpDates <= lastDate & runif(length(followUpDates)) < 0.85]
    followUpCodes <- rep(mainCode, length(followUpDates))
    if (person$phenotype == "SMA") {
      unspecified <- runif(length(followUpDates)) < 0.3
      followUpCodes[unspecified] <- "G129"
    }
    visitRows <- data.table::data.table(
      personKey = person$personKey,
      eventDate = c(person$diagnosisDate, followUpDates),
      diagnosisCode = c(mainCode, followUpCodes),
      setting = "outpatient")
    if (runif(1) < settings$inpatientAtDiagnosisProbability) {
      visitRows <- rbind(visitRows, data.table::data.table(
        personKey = person$personKey, eventDate = person$diagnosisDate - floor(runif(1, 0, 4)),
        diagnosisCode = mainCode, setting = "inpatient"))
    }
    diagnosisRows[[rowIndex]] <- visitRows

    therapyEvents <- simulateTherapyForPerson(person$phenotype, person$diagnosisDate,
                                              person$diagnosisAgeYears, person$birthDate, lastDate)
    if (!is.null(therapyEvents)) {
      therapyEvents[, personKey := person$personKey]
      therapyRows[[rowIndex]] <- therapyEvents
    }

    if (runif(1) < settings$geneticTestProbability) {
      testName <- codeLists[phenotype == person$phenotype & role == "genetic_confirmation", code][1]
      labRows[[rowIndex]] <- data.table::data.table(
        personKey = person$personKey,
        eventDate = person$diagnosisDate - floor(runif(1, 0, 90)),
        testName = testName, resultText = "POSITIVE")
    }
  }

  list(
    diagnosisEvents = data.table::rbindlist(c(diagnosisRows, symptomRows), use.names = TRUE),
    therapyEvents = data.table::rbindlist(therapyRows, use.names = TRUE),
    labEvents = data.table::rbindlist(labRows, use.names = TRUE)
  )
}

simulateFalsePositiveCoding <- function(persons, spans, codeLists) {
  candidates <- persons[is.na(phenotype) & runif(.N) < 0.003, personKey]
  if (length(candidates) == 0) return(list(diagnosisEvents = NULL, labEvents = NULL))
  personSpans <- spans[personKey %in% candidates, .(spanStart = min(spanStart), spanEnd = max(spanEnd)), by = personKey]
  personSpans[, phenotype := sample(diseaseSimulationSettings$phenotype, .N, replace = TRUE)]
  personSpans[, firstDate := spanStart + floor(runif(.N) * as.numeric(spanEnd - spanStart))]
  qualifyingCodes <- codeLists[role == "qualifying_diagnosis"]
  personSpans[, diagnosisCode := vapply(phenotype, function(p) {
    sample(qualifyingCodes[phenotype == p, code], 1)
  }, character(1))]

  firstCodes <- personSpans[, .(personKey, eventDate = firstDate, diagnosisCode, setting = "outpatient")]
  repeatWithinEpisode <- personSpans[runif(.N) < 0.30,
    .(personKey, eventDate = firstDate + 1 + floor(runif(.N, 0, 20)), diagnosisCode, setting = "outpatient")]
  confirmingRepeat <- personSpans[runif(.N) < 0.15,
    .(personKey, eventDate = firstDate + 30 + floor(runif(.N, 0, 270)), diagnosisCode, setting = "outpatient")]

  labCandidates <- personSpans[phenotype != "LGS" & runif(.N) < 0.4]
  labEvents <- labCandidates[, .(
    personKey,
    eventDate = firstDate + floor(runif(.N, 0, 60)),
    testName = vapply(phenotype, function(p) {
      codeLists[phenotype == p & role == "genetic_confirmation", code][1]
    }, character(1)),
    resultText = "NEGATIVE")]

  persons[personKey %in% personSpans$personKey, isFalsePositive := TRUE]
  list(
    diagnosisEvents = data.table::rbindlist(list(firstCodes, repeatWithinEpisode, confirmingRepeat)),
    labEvents = labEvents
  )
}

simulateBackgroundEvents <- function(spans) {
  spanYears <- as.numeric(spans$spanEnd - spans$spanStart + 1) / 365.25
  expandRandomDates <- function(ratePerYear) {
    eventCount <- rpois(nrow(spans), ratePerYear * spanYears)
    spanIndex <- rep(seq_len(nrow(spans)), eventCount)
    spanLength <- as.numeric(spans$spanEnd[spanIndex] - spans$spanStart[spanIndex])
    data.table::data.table(
      personKey = spans$personKey[spanIndex],
      eventDate = spans$spanStart[spanIndex] + floor(runif(length(spanIndex)) * (spanLength + 1)))
  }
  outpatient <- expandRandomDates(1.5)
  outpatient[, `:=`(diagnosisCode = sample(backgroundDiagnosisCodes, .N, replace = TRUE), setting = "outpatient")]
  inpatient <- expandRandomDates(0.05)
  inpatient[, `:=`(diagnosisCode = sample(backgroundDiagnosisCodes, .N, replace = TRUE), setting = "inpatient")]
  pharmacy <- expandRandomDates(2)
  pharmacy[, `:=`(ndcCode = sample(backgroundTherapyNdc, .N, replace = TRUE), daysSupply = 30L)]
  list(diagnosisEvents = data.table::rbindlist(list(outpatient, inpatient)), pharmacyEvents = pharmacy)
}

keepEventsInsideSpans <- function(events, spans) {
  if (is.null(events) || nrow(events) == 0) return(events)
  events <- data.table::copy(events)
  events[, eventRowId := .I]
  matched <- spans[events, on = .(personKey, spanStart <= eventDate, spanEnd >= eventDate),
                   nomatch = 0L, .(eventRowId = i.eventRowId)]
  kept <- events[eventRowId %in% unique(matched$eventRowId)]
  kept[, eventRowId := NULL]
  kept
}

applyCapture <- function(events, persons, spans, sourceSettings, dataStartDate, dataEndDate) {
  if (is.null(events) || nrow(events) == 0) return(events)
  events <- events[eventDate >= dataStartDate & eventDate <= dataEndDate]
  deathLookup <- persons[!is.na(deathDate), .(personKey, deathDate)]
  events <- deathLookup[events, on = "personKey"]
  events <- events[is.na(deathDate) | eventDate <= deathDate]
  events[, deathDate := NULL]
  if (isTRUE(sourceSettings$closedClaims)) {
    events <- keepEventsInsideSpans(events, spans)
  } else {
    events <- events[runif(.N) < sourceSettings$claimCaptureProbability]
  }
  events
}

simulateSourceTruth <- function(sourceName, sourceSettings, parameters, codeLists, therapyCrosswalk) {
  persons <- simulatePersons(sourceSettings$persons, sourceSettings$minimumAge,
                             sourceSettings$maximumAge, parameters$dataEndDate)
  persons <- assignTrueDiseases(persons, parameters$dataEndDate)
  spans <- simulateEnrollmentSpans(persons, parameters$dataStartDate, parameters$dataEndDate)

  diseaseEvents <- simulateDiseaseEvents(persons, codeLists, parameters$dataEndDate)
  falsePositiveEvents <- simulateFalsePositiveCoding(persons, spans, codeLists)
  backgroundEvents <- simulateBackgroundEvents(spans)

  therapyEvents <- diseaseEvents$therapyEvents
  classToCode <- therapyCrosswalk[!grepl("^BACKGROUND_", therapyClass), .(therapyClass, code, benefitType)]
  therapyEvents <- classToCode[therapyEvents, on = "therapyClass"]

  pharmacyEvents <- data.table::rbindlist(list(
    therapyEvents[benefitType == "pharmacy", .(personKey, eventDate, ndcCode = code, daysSupply)],
    backgroundEvents$pharmacyEvents), use.names = TRUE)

  administrationEvents <- therapyEvents[benefitType == "medical", .(personKey, eventDate, procedureCode = code)]
  phenotypeByPerson <- persons[!is.na(phenotype), .(personKey, phenotype, diagnosisAgeYears)]
  administrationEvents <- phenotypeByPerson[administrationEvents, on = "personKey"]
  administrationEvents[, diagnosisCode := mapply(primaryDiagnosisCode, phenotype, diagnosisAgeYears)]
  administrationEvents[, `:=`(setting = "outpatient", phenotype = NULL, diagnosisAgeYears = NULL)]

  medicalEvents <- data.table::rbindlist(list(
    diseaseEvents$diagnosisEvents[, .(personKey, eventDate, diagnosisCode, setting, procedureCode = NA_character_)],
    falsePositiveEvents$diagnosisEvents[, .(personKey, eventDate, diagnosisCode, setting, procedureCode = NA_character_)],
    backgroundEvents$diagnosisEvents[, .(personKey, eventDate, diagnosisCode, setting, procedureCode = NA_character_)],
    administrationEvents[, .(personKey, eventDate, diagnosisCode, setting, procedureCode)]
  ), use.names = TRUE)

  labEvents <- data.table::rbindlist(list(diseaseEvents$labEvents, falsePositiveEvents$labEvents), use.names = TRUE)

  medicalEvents <- applyCapture(medicalEvents, persons, spans, sourceSettings, parameters$dataStartDate, parameters$dataEndDate)
  pharmacyEvents <- applyCapture(pharmacyEvents, persons, spans, sourceSettings, parameters$dataStartDate, parameters$dataEndDate)
  labEvents <- applyCapture(labEvents, persons, spans, sourceSettings, parameters$dataStartDate, parameters$dataEndDate)

  list(persons = persons, spans = spans, medicalEvents = medicalEvents,
       pharmacyEvents = pharmacyEvents, labEvents = labEvents)
}

injectDataDefects <- function(truth, parameters, sourceSettings) {
  medical <- data.table::copy(truth$medicalEvents)
  persons <- data.table::copy(truth$persons)
  rowCount <- nrow(medical)

  invalidRows <- sample(rowCount, ceiling(0.001 * rowCount))
  medical[invalidRows, diagnosisCode := sample(c("XX9", "12345", "G12_", ""), length(invalidRows), replace = TRUE)]

  beforeBirthRows <- sample(rowCount, ceiling(0.001 * rowCount))
  birthLookup <- persons$birthDate[match(medical$personKey[beforeBirthRows], persons$personKey)]
  medical[beforeBirthRows, eventDate := birthLookup - floor(runif(length(beforeBirthRows), 30, 400))]

  afterEndRows <- sample(rowCount, ceiling(0.0005 * rowCount))
  medical[afterEndRows, eventDate := parameters$dataEndDate + floor(runif(length(afterEndRows), 1, 400))]

  if (isTRUE(sourceSettings$closedClaims)) {
    outsideRows <- sample(rowCount, ceiling(0.002 * rowCount))
    lastSpanEnd <- truth$spans[, .(lastEnd = max(spanEnd)), by = personKey]
    shiftedEnd <- lastSpanEnd$lastEnd[match(medical$personKey[outsideRows], lastSpanEnd$personKey)]
    medical[outsideRows, eventDate := shiftedEnd + floor(runif(length(outsideRows), 30, 200))]
  }

  decedents <- persons[!is.na(deathDate)]
  if (nrow(decedents) > 0) {
    lagged <- decedents[runif(.N) < 0.2, .(personKey, eventDate = deathDate + floor(runif(.N, 10, 60)),
                                           diagnosisCode = sample(backgroundDiagnosisCodes, .N, replace = TRUE),
                                           setting = "outpatient", procedureCode = NA_character_)]
    medical <- data.table::rbindlist(list(medical, lagged), use.names = TRUE)
  }

  duplicateRows <- medical[sample(.N, ceiling(0.003 * .N))]
  medical <- data.table::rbindlist(list(medical, duplicateRows), use.names = TRUE)

  missingSexRows <- sample(nrow(persons), ceiling(0.005 * nrow(persons)))
  persons[missingSexRows, sex := NA_character_]

  data.table::setorder(medical, personKey, eventDate)
  truth$medicalEvents <- medical
  truth$persons <- persons
  truth
}

rawVendorPersonId <- function(sourceName, personKeys) {
  switch(sourceName,
    marketscanStyle = sprintf("%09d", 100000000L + personKeys),
    optumStyle = sprintf("%011.0f", 33000000000 + personKeys),
    komodoStyle = sprintf("KH%08X", 0x10000000L + personKeys))
}

commonModelPersonId <- function(sourceName, personKeys) {
  prefix <- c(marketscanStyle = "MS", optumStyle = "OP", komodoStyle = "KO")[[sourceName]]
  paste0(prefix, rawVendorPersonId(sourceName, personKeys))
}

addDecimalToIcd <- function(codes) {
  ifelse(nchar(codes) > 3 & grepl("^[A-Z][0-9]", codes),
         paste0(substr(codes, 1, 3), ".", substr(codes, 4, nchar(codes))), codes)
}

secondaryBackgroundCode <- function(rowCount) {
  ifelse(runif(rowCount) < 0.3, sample(backgroundDiagnosisCodes, rowCount, replace = TRUE), "")
}

renderMarketscanStyle <- function(truth) {
  persons <- truth$persons
  enrollmentId <- function(keys) rawVendorPersonId("marketscanStyle", keys)
  enrollment <- truth$spans[persons, on = "personKey", nomatch = 0L][, .(
    ENROLID = enrollmentId(personKey), DTSTART = spanStart, DTEND = spanEnd,
    DOBYR = as.integer(format(birthDate, "%Y")),
    SEX = data.table::fifelse(sex == "M", "1", data.table::fifelse(sex == "F", "2", NA_character_)))]

  medical <- truth$medicalEvents
  inpatient <- medical[setting == "inpatient", .(
    ENROLID = enrollmentId(personKey), ADMDATE = eventDate,
    DISDATE = eventDate + 1 + floor(runif(.N, 0, 6)), DX1 = diagnosisCode,
    DX2 = secondaryBackgroundCode(.N), DX3 = "")]
  outpatient <- medical[setting == "outpatient", .(
    ENROLID = enrollmentId(personKey), SVCDATE = eventDate, DX1 = diagnosisCode,
    DX2 = secondaryBackgroundCode(.N),
    PROC1 = data.table::fifelse(is.na(procedureCode), "99213", procedureCode),
    STDPLAC = sample(c("11", "22"), .N, replace = TRUE, prob = c(0.8, 0.2)))]
  pharmacy <- truth$pharmacyEvents[, .(
    ENROLID = enrollmentId(personKey), SVCDATE = eventDate, NDCNUM = ndcCode, DAYSUPP = daysSupply)]

  list(enrollment_detail = enrollment, inpatient_admissions = inpatient,
       outpatient_services = outpatient, outpatient_pharmacy_claims = pharmacy)
}

renderOptumStyle <- function(truth) {
  persons <- truth$persons
  patientId <- function(keys) rawVendorPersonId("optumStyle", keys)
  enrollment <- truth$spans[persons, on = "personKey", nomatch = 0L][, .(
    PATID = patientId(personKey), ELIGEFF = spanStart, ELIGEND = spanEnd,
    YRDOB = as.integer(format(birthDate, "%Y")),
    GDR_CD = data.table::fifelse(is.na(sex), "U", sex),
    DOD = data.table::fifelse(is.na(deathDate), NA_character_, format(deathDate, "%Y%m")))]

  medical <- truth$medicalEvents[, .(
    PATID = patientId(personKey), FST_DT = eventDate,
    LST_DT = data.table::fifelse(setting == "inpatient", eventDate + 1 + floor(runif(.N, 0, 6)), eventDate),
    POS = data.table::fifelse(setting == "inpatient", "21", sample(c("11", "22"), .N, replace = TRUE, prob = c(0.8, 0.2))),
    DIAG1 = diagnosisCode, DIAG2 = secondaryBackgroundCode(.N), DIAG3 = "",
    PROC_CD = data.table::fifelse(is.na(procedureCode), "99213", procedureCode))]
  pharmacy <- truth$pharmacyEvents[, .(
    PATID = patientId(personKey), FILL_DT = eventDate, NDC = ndcCode, DAYS_SUP = daysSupply)]
  labs <- truth$labEvents[, .(
    PATID = patientId(personKey), LAB_DT = eventDate, TEST_NAME = testName, RSLT_TXT = resultText)]

  list(member_enrollment = enrollment, medical_claims = medical, pharmacy_claims = pharmacy, lab_results = labs)
}

renderKomodoStyle <- function(truth) {
  patientId <- function(keys) rawVendorPersonId("komodoStyle", keys)
  medical <- truth$medicalEvents
  medicalEvents <- medical[, .(
    patient_id = patientId(personKey), service_date = eventDate,
    claim_type = data.table::fifelse(setting == "inpatient", "INSTITUTIONAL_INPATIENT", "PROFESSIONAL"),
    diagnosis_codes = {
      primary <- addDecimalToIcd(diagnosisCode)
      secondary <- addDecimalToIcd(secondaryBackgroundCode(.N))
      data.table::fifelse(secondary == "", primary, paste(primary, secondary, sep = "|"))
    },
    procedure_code = data.table::fifelse(is.na(procedureCode), "99213", procedureCode))]
  pharmacyEvents <- truth$pharmacyEvents[, .(
    patient_id = patientId(personKey), fill_date = eventDate, ndc11 = ndcCode, days_supply = daysSupply)]

  activePersons <- unique(c(medical$personKey, truth$pharmacyEvents$personKey))
  patients <- truth$persons[personKey %in% activePersons, .(
    patient_id = patientId(personKey), birth_year = as.integer(format(birthDate, "%Y")),
    gender = data.table::fifelse(is.na(sex), "U", sex))]

  list(patients = patients, medical_events = medicalEvents, pharmacy_events = pharmacyEvents)
}
