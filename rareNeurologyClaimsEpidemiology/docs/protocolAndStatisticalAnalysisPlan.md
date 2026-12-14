# Protocol and Statistical Analysis Plan

**Study:** Incidence, prevalence and patient journeys of rare neurological conditions in US claims and EHR data
**Protocol version:** 1.0  **SAP version:** 1.0
**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

Section numbers below are the ones cited in every TFL and in `outputs/tflIndex.csv`.

## 1. Objectives

1. Estimate the incidence of SMA, Friedreich ataxia, ALS, Dravet syndrome and Lennox-Gastaut syndrome per 100,000 person-years, 2019 to 2024, overall and by calendar year and data source.
2. Estimate annual period prevalence per 100,000 persons, 2019 to 2024.
3. Describe the patient journey: time from first presenting symptom to diagnosis, time from diagnosis to first disease-specific therapy, treatment pathways, adherence to intrathecal maintenance dosing, and survival after ALS diagnosis where death is recorded.
4. Assess how the case definitions perform against genetic testing.

## 2. Design and data

Retrospective cohort study in three US-style data sources:

| Source | Type | Observation | Death | Labs |
|---|---|---|---|---|
| MarketScan-style | Commercial closed claims, ages 0 to 64 | Enrollment spans | Not captured | Not available |
| Optum-style | Closed claims, ages 0 to 89 | Enrollment spans | Month and year | Available |
| Komodo-style | Open claims, ages 0 to 89 | Inferred from claim activity | Not captured | Not available |

Data period 1 January 2016 to 31 December 2024. Study period 1 January 2019 to 31 December 2024. Source limitations are set out in `dataSourceProfiles.md`.

## 3. Data preparation and quality

Each source is mapped to a common model (person, observation period, diagnosis event, therapy event, lab result). ICD-10-CM codes are upper-cased and stripped of decimal points and spaces. Closed-claims enrollment spans are merged when the gap is 45 days or less. Open-claims observation runs from first to last claim and is broken by gaps over 365 days.

Checks, thresholds and actions:

| Check | Category | Threshold | Action |
|---|---|---|---|
| Missing sex | Completeness | 2.0% | Flagged |
| Missing birth year | Completeness | 0% | Dropped |
| Exact duplicate claim row | Plausibility | 1.0% | Dropped |
| Invalid or missing diagnosis code | Conformance | 0.5% | Invalid code set to missing |
| Event without a person record | Plausibility | 0% | Dropped |
| Event before birth year | Plausibility | 0.5% | Dropped |
| Event after data end | Plausibility | 0.5% | Dropped |
| Event more than 16 days after the imputed death date | Plausibility | 0.5% | Dropped |
| Event outside enrollment (closed claims) | Conformance | 1.0% | Dropped |

Every check is logged with rows checked, rows failing, threshold and status (L01). The data are frozen only if no check fails. The frozen tables are read-only and carry a SHA-256 manifest. Every analysis stage verifies the manifest before it reads any data.

## 4. Case definitions and cohorts

### 4.1 Qualifying diagnoses

Listed in `config/phenotypeCodeLists.csv`. The ICD-10-CM codes are illustrative for the synthetic data and must be confirmed against the current code release before use on licensed data.

### 4.2 Primary case definition

A person is a case on the earliest date that any of these is met:

- A. one inpatient claim with a qualifying diagnosis;
- B. two outpatient claims with a qualifying diagnosis on dates 30 to 365 days apart;
- C. one qualifying diagnosis plus a disease-specific therapy from 30 days before to 365 days after the first qualifying diagnosis.

The index date is the first qualifying diagnosis observed. ALS cases must be 18 or older at index.

### 4.3 Sensitivity case definition

One qualifying diagnosis in any setting.

### 4.4 Incident cohort and attrition

Primary definition met, index in the study period, at least 365 days of continuous observation before the index date inside the same observation period, and the age criterion met. Attrition is reported at each step (T01).

### 4.5 Baseline characteristics

For the incident cohort, by phenotype and source: age at index (median, quartiles), sex, inpatient stay within 7 days of index, therapy started within 12 months, and observed look-back (T02). Age uses a birth date imputed to 1 July of the birth year.

### 4.6 Case-definition validation

Positive predictive value of the primary and sensitivity definitions against genetic test results in the source with lab data, with exact binomial 95% confidence intervals (T03). Lennox-Gastaut syndrome has no single confirmatory genetic test and is excluded. Because the data are simulated, the definitions are also compared with the true simulated status (T04). That comparison is not possible on licensed data.

## 5. Incidence

### 5.1 Primary estimate

Incidence rate = incident cases / person-years at risk x 100,000. Person-time starts after the 365-day look-back inside each observation period (and at age 18 for ALS) and ends at the earlier of the index date or the end of the period. A person whose index date falls before their look-back is complete is prevalent and contributes no person-time. Exact Poisson (Garwood) 95% confidence intervals.

### 5.2 By calendar year

Person-time and events are split by calendar year, 2019 to 2024, by source and for all sources combined (T06).

### 5.3 Sensitivity analysis: no washout

The same estimate with a look-back of zero days. The difference from 5.1 shows how many prevalent cases would be counted as incident without the washout (T05, F02).

### 5.4 Consistency check

Stage 05 stops if the incident events it counts differ from the incident cohort built in stage 04 for any phenotype and source.

## 6. Prevalence

### 6.1 Annual period prevalence

Numerator: persons meeting the primary definition by 31 December of the year. Denominator: persons with any observation in the year and not known to have died before 1 January. ALS denominators are restricted to ages 18 and over at mid-year. Exact binomial 95% confidence intervals per 100,000 persons (T07, F01).

## 7. Patient journey

### 7.1 Diagnostic delay

Incident cohort. Days from the first presenting-symptom code within 1,095 days before index, and inside the same observation period, to the index date. Median and quartiles (T08). Long delays are truncated by the observed look-back.

### 7.2 Time to treatment

Incident cohort. Kaplan-Meier time from index to the first disease-specific therapy (therapy from 30 days before index is counted at day 0), censored at the end of observation, death or 31 December 2024. Median with 95% confidence interval and cumulative probability treated by 12 months (T09, F03).

### 7.3 Treatment pathways

All confirmed cases. First disease-specific therapy class and the next distinct class, marked "+" when started within 30 days of the first and "then" otherwise (T10).

### 7.4 Intrathecal maintenance dosing

Persons with SMA treated with the intrathecal SMN2 antisense class. Intervals between administrations after the fourth loading dose, compared with a target of 120 days and a tolerance of 30 days, by source (T11, F05).

### 7.5 Survival after ALS diagnosis

Incident ALS cases in the source that records death. Kaplan-Meier survival from index with the median and survival at 24 months (T12, F04).

## 8. Disclosure control and reporting

Counts from 1 to 10 are shown as "<11" and every rate, percentage or interval computed from them is suppressed. Where a group total is published and only one cell in the group is hidden, the next smallest cell is also hidden. Figures are drawn only for groups that meet the threshold. Every suppression is logged. Every TFL carries its SAP section and the script that produced it.

## 9. Quality control and governance

- Unit tests cover the estimators, person-time rules, case confirmation, code normalization, enrollment merging and suppression. They run before every full pipeline run.
- Each stage runs in a separate R process and reads only files written by earlier stages.
- The frozen dataset is hash-verified at the start of every analysis stage.
- Parameters, code lists and the freeze label live in `config/`, so a change to any of them is visible in version control.
- Session information and stage run times are written to `outputs/logs/`.
