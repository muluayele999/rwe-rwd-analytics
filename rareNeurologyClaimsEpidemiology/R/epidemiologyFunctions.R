# epidemiologyFunctions.R
#
# Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
#
# What it does
#   Incidence and prevalence estimation for SAP sections 5 and 6.
#     exactPoissonRateInterval()   rate per N person-years with exact (Garwood)
#                                  chi-square limits; valid at zero events
#     clopperPearsonInterval()     exact binomial limits for a proportion
#     computeIncidence()           new cases over person-time at risk, split by
#                                  calendar year. Person-time starts after the
#                                  required look-back inside each observation
#                                  period and stops at the index date. Persons
#                                  whose index falls before their look-back is
#                                  complete are treated as prevalent and excluded.
#     computePrevalence()          period prevalence per calendar year: confirmed
#                                  cases known by 31 December among persons
#                                  observed and alive during the year
#
# Expected inputs
#   Observation periods, person table and case-finding results from stage 04.
#
# Expected outputs
#   In-memory result tables written by stage 05.
#
# How to run
#   Not run directly. Called by stage05_epidemiologyEstimation/estimateIncidenceAndPrevalence.R.

exactPoissonRateInterval <- function(events, personYears, perPersons = 100000, confidenceLevel = 0.95) {
  alpha <- 1 - confidenceLevel
  lower <- ifelse(events == 0, 0, stats::qchisq(alpha / 2, 2 * events) / 2)
  upper <- stats::qchisq(1 - alpha / 2, 2 * events + 2) / 2
  data.table::data.table(
    rate = perPersons * events / personYears,
    rateLower = perPersons * lower / personYears,
    rateUpper = perPersons * upper / personYears)
}

clopperPearsonInterval <- function(successes, trials, perPersons = 1, confidenceLevel = 0.95) {
  alpha <- 1 - confidenceLevel
  lower <- ifelse(successes == 0, 0, stats::qbeta(alpha / 2, successes, trials - successes + 1))
  upper <- ifelse(successes == trials, 1, stats::qbeta(1 - alpha / 2, successes + 1, trials - successes))
  data.table::data.table(
    estimate = perPersons * successes / trials,
    estimateLower = perPersons * lower,
    estimateUpper = perPersons * upper)
}

splitWindowsByYear <- function(windows, years) {
  pieces <- lapply(years, function(year) {
    yearStart <- as.Date(sprintf("%d-01-01", year))
    yearEnd <- as.Date(sprintf("%d-12-31", year))
    overlap <- windows[, .(personId, source, calendarYear = year,
                           days = pmax(0, as.numeric(pmin(windowEnd, yearEnd) - pmax(windowStart, yearStart)) + 1),
                           event = event & eventDate >= yearStart & eventDate <= yearEnd)]
    overlap[days > 0 | event]
  })
  data.table::rbindlist(pieces)
}

computeIncidence <- function(observationPeriod, person, phenotypeCases, years, lookbackDays,
                             minimumAgeYears, perPersons, confidenceLevel) {
  periods <- person[, .(personId, birthDateImputed)][observationPeriod, on = "personId"]
  periods <- phenotypeCases[, .(personId, indexDate)][periods, on = "personId"]
  periods[, eligibleStart := pmax(periodStart + lookbackDays,
                                  birthDateImputed + round(minimumAgeYears * 365.25))]
  periods <- periods[eligibleStart <= periodEnd]
  periods[, `:=`(windowStart = eligibleStart, windowEnd = periodEnd, event = FALSE, eventDate = as.Date(NA))]
  periods[!is.na(indexDate) & indexDate < eligibleStart, windowEnd := eligibleStart - 1]
  periods[!is.na(indexDate) & indexDate >= eligibleStart & indexDate <= periodEnd,
          `:=`(windowEnd = indexDate, event = TRUE, eventDate = indexDate)]
  periods <- periods[windowEnd >= windowStart]

  byYear <- splitWindowsByYear(periods[, .(personId, source, windowStart, windowEnd, event, eventDate)], years)
  summarizeRates <- function(groupedRows) {
    rates <- exactPoissonRateInterval(groupedRows$events, groupedRows$personYears, perPersons, confidenceLevel)
    cbind(groupedRows, rates)
  }
  yearly <- rbindlist(list(
    byYear[, .(events = sum(event), personYears = sum(days) / 365.25), by = .(source, calendarYear)],
    byYear[, .(source = "allSources", events = sum(event), personYears = sum(days) / 365.25), by = calendarYear]
  ), use.names = TRUE)
  pooled <- byYear[, .(events = sum(event), personYears = sum(days) / 365.25), by = source]
  pooledAllSources <- byYear[, .(source = "allSources", events = sum(event), personYears = sum(days) / 365.25)]
  list(
    byYear = summarizeRates(yearly[order(source, calendarYear)]),
    pooled = summarizeRates(rbindlist(list(pooled, pooledAllSources), use.names = TRUE))
  )
}

computePrevalence <- function(observationPeriod, person, phenotypeCases, years, minimumAgeYears,
                              perPersons, confidenceLevel) {
  rows <- lapply(years, function(year) {
    yearStart <- as.Date(sprintf("%d-01-01", year))
    yearEnd <- as.Date(sprintf("%d-12-31", year))
    midYear <- as.Date(sprintf("%d-07-01", year))
    observed <- unique(observationPeriod[periodStart <= yearEnd & periodEnd >= yearStart, .(personId, source)])
    observed <- person[, .(personId, birthDateImputed, deathDate)][observed, on = "personId"]
    observed <- observed[(is.na(deathDate) | deathDate >= yearStart) &
                           as.numeric(midYear - birthDateImputed) / 365.25 >= minimumAgeYears]
    knownCases <- phenotypeCases[primaryConfirmationDate <= yearEnd, personId]
    observed[, .(calendarYear = year, personsObserved = .N, prevalentCases = sum(personId %in% knownCases)), by = source]
  })
  prevalence <- rbindlist(rows)
  prevalence <- rbindlist(list(
    prevalence,
    prevalence[, .(source = "allSources", personsObserved = sum(personsObserved), prevalentCases = sum(prevalentCases)),
               by = calendarYear]), use.names = TRUE)
  intervals <- clopperPearsonInterval(prevalence$prevalentCases, prevalence$personsObserved, perPersons, confidenceLevel)
  data.table::setnames(intervals, c("prevalence", "prevalenceLower", "prevalenceUpper"))
  cbind(prevalence, intervals)[order(source, calendarYear)]
}
