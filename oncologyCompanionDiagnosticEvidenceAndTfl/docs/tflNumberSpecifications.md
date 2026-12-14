# TFL Number Specifications

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

Every number shown in a TFL is held in a long table with the columns `tflId, rowKey, columnKey, value, valueText`. Production and both QC programs must produce exactly these keys, so the comparison can match every cell. Values are unrounded; rounding happens only in the display layer.

| TFL | rowKey | columnKey |
|---|---|---|
| T14.1.1 | screened, landmarkNotEvaluable, landmarkPositive, landmarkNegative | TOTAL |
| T14.1.1 | enrolled; status:DEATH, status:LOST TO FOLLOW-UP, status:ONGOING AT DATA CUTOFF | IO, PBO, SURV (statuses with zero count are omitted) |
| T14.1.2 | N, ageMedian, ageMinimum, ageMaximum; SEX:level, STAGE:level, HISTOL:level, PDL1:level, SMOKSTAT:level (levels observed in the group) | IO, PBO, TOTAL |
| T14.2.1 | N, events, censored, eventsRecurrence, eventsDeathWithoutRecurrence, median, medianLower, medianUpper, rate, rateLower, rateUpper | IO, PBO |
| T14.2.1 | stratifiedComparison | hazardRatio, hazardRatioLower, hazardRatioUpper, waldP, logRankP |
| T14.2.2 | VARIABLE:level for STAGEGR, PDL1GR, HISTOL, SEX, AGEGR | nIO, nPBO, events; hazardRatio, hazardRatioLower, hazardRatioUpper when estimable |
| T14.2.3 | as T14.2.1 without the two event-type rows | as T14.2.1 |
| T14.3.1 | counts | bothPositive, investigationalOnlyPositive, comparatorOnlyPositive, bothNegative, total |
| T14.3.1 | positivePercentAgreement, negativePercentAgreement, overallPercentAgreement, kappa | estimate, lower, upper |
| T14.3.2 | counts | population, notEvaluable, truePositive, falsePositive, falseNegative, trueNegative |
| T14.3.2 | clinicalSensitivity, clinicalSpecificity, positivePredictiveValue, negativePredictiveValue | estimate, lower, upper |
| T14.3.2 | dfsHazardRatioPositiveVsNegative | hazardRatio, hazardRatioLower, hazardRatioUpper |
| T14.3.2 | dfsRateAt24MonthsPositive, dfsRateAt24MonthsNegative | rate, rateLower, rateUpper |
| T14.3.3 | leadTime | recurrences, recurrencesWithSurveillanceTest, molecularBeforeRadiological, median, q1, q3, minimum, maximum |
| L16.2.1 | USUBJID of each discordant patient | INVLAND, CMPLAND, MTMLAND, COHORT, DFSSTATUS (in valueText) |

Proportions, rates and survival probabilities are stored as fractions between 0 and 1. Months use 30.4375 days.
