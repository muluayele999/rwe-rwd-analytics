# Statistical Analysis Plan

**Study:** SYN-MRD-ADJ-001, synthetic MRD-guided adjuvant immunotherapy study in resected NSCLC with a tumor-informed ctDNA companion diagnostic
**SAP version:** 1.0
**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

Section numbers are the ones cited in `config/tflShells.csv`, every TFL footnote and the CSR draft.

## 1. Objectives

- Primary: compare disease-free survival (DFS) between immunotherapy plus chemotherapy and placebo plus chemotherapy in patients who are MRD positive at the post-surgery landmark.
- Secondary: overall survival; DFS by subgroup.
- Diagnostic: concordance of the investigational assay with a comparator assay at landmark; clinical performance of the landmark result for recurrence within 24 months; lead time of surveillance ctDNA over radiological recurrence.

## 2. Design

Patients with resected stage II to IIIB NSCLC have a landmark ctDNA test after surgery. Investigational-assay positive patients are randomized 1:1 in permuted blocks of four within strata defined by stage (II, III) and PD-L1 (<1%, >=1%). Investigational-assay negative patients enter a surveillance cohort. Patients with a non-evaluable landmark result are screen failures. Imaging every 3 months to month 24 and every 6 months after; surveillance ctDNA at the same visits.

## 3. Data cutoff and lock

Data cutoff 30 June 2025. Pre-lock checks: one record per key in each domain, every subject present in DM, no dates after the cutoff, valid ctDNA result values. The database is locked only when every check passes.

## 4. Analysis populations

| Population | Definition | Flag |
|---|---|---|
| All screened | Every subject in DM | none |
| Intention to treat (ITT) | Randomized MRD-positive patients, analysed as randomized | ITTFL = Y |
| Surveillance | MRD-negative enrolled patients | SURVFL = Y |
| Concordance | Investigational and comparator results both POSITIVE or NEGATIVE at landmark | CONCFL = Y |
| Clinical performance | Evaluable landmark investigational result and no exposure to immunotherapy (placebo arm and surveillance cohort) | CLINPFL = Y |

Immunotherapy-arm patients are excluded from the clinical performance population because the treatment changes the outcome the test is meant to predict.

## 5. Endpoints

- **DFS:** months from randomization or enrollment to the first of radiological recurrence (date of the first scan reading RECURRENCE) or death. Censored at the last scan reading NO RECURRENCE, or at the start date when no post-baseline scan exists.
- **OS:** months from randomization or enrollment to death. Censored at the last known alive date.
- Months = (event or censoring date minus start date plus 1) / 30.4375.

## 6. Disposition and baseline

6.1 Disposition counts by arm and cohort, with end-of-study status. 6.2 Demographics and baseline characteristics by arm in the ITT: age median and range, counts and percentages for categorical variables.

## 7. Efficacy

**7.1 DFS.** Kaplan-Meier estimates by arm. The median is the first time the curve falls below 0.5; when the curve equals 0.5 exactly over an interval, the median is the midpoint of that interval. Median 95% CI by Brookmeyer-Crowley on the log-log scale. 24-month DFS rate with a log-log 95% CI. Hazard ratio from a Cox model with arm as the only covariate, stratified by the randomization strata, Efron ties, Wald 95% CI and p-value. Stratified log-rank test, two-sided.

**7.2 Subgroups.** Unstratified Cox hazard ratio within each level of stage, PD-L1, histology, sex and age (<65, >=65), reported when the subgroup has at least 20 patients and at least one event in each arm.

**7.3 OS.** As 7.1.

## 8. Companion diagnostic performance

**8.1 Concordance.** 2x2 table of investigational against comparator results. Positive percent agreement = both positive / comparator positive. Negative percent agreement = both negative / comparator negative. Overall percent agreement. Wilson score 95% CIs. Cohen's kappa with an asymptotic 95% CI. Discordant patients are listed (L16.2.1).

**8.2 Clinical performance.** Outcome: DFS event within 24 months. Patients censored before 24 months without an event are not evaluable and excluded. Clinical sensitivity, specificity, PPV and NPV with Wilson score 95% CIs. Unstratified Cox hazard ratio for DFS, MRD positive against negative, and 24-month DFS rates by landmark status.

**8.3 Lead time.** Among enrolled patients with a radiological recurrence: the number with a surveillance test on or before the recurrence date, the number whose first positive surveillance test precedes the recurrence, and lead time (recurrence date minus first positive surveillance test date, in months), reported as median, quartiles and range. Quartiles use the R type 7 definition.

## 9. Quality control

Every number in every table and listing is programmed independently by a QC programmer from this SAP and the specifications, without access to the production code, and compared cell by cell. R QC must match production within 1e-8 on every number. Python QC must match within 1e-4 on every number it covers. Brookmeyer-Crowley median intervals and the stratified log-rank test are outside the Python scope. Discrepancies are logged and resolved before the CSR draft is assembled.
