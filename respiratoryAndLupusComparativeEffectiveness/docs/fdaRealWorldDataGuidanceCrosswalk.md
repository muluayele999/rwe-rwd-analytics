# FDA Real-World Data Guidance Crosswalk

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

This page checks the repository against the FDA guidance for industry *Real-World Data: Assessing Electronic Health Records and Medical Claims Data To Support Regulatory Decision-Making for Drug and Biological Products* (final, July 2024, docket FDA-2020-D-2307). Each row gives a section of the guidance, what FDA expects, the file or table where this repository responds, a status, and the gap that remains.

## Scope

The guidance addresses studies that use claims or EHR data to support a decision on effectiveness or safety. This repository runs two comparative cohort studies of that kind: single-inhaler triple therapy against LAMA/LABA in COPD, and an anti-BLyS biologic against conventional immunosuppressants in lupus. Most sections apply directly, including those on comparators, confounders and unstructured data.

All records are synthetic. A gap caused only by the use of generated data is labelled "synthetic data". Every other gap is a limit of the repository as it stands.

Status codes: **Met**, **Partly met**, **Not met**, **Not applicable**.

## Section III. General considerations

| FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|
| Protocol and SAP finalized before the study, with every design element and its ascertainment specified | `docs/protocolAndStatisticalAnalysisPlan.md`, version 1.0, with versions held in `config/studyParameters.json`; the NLP method that becomes primary is chosen by a rule written into SAP section 3 before the outcome analysis runs | Partly met | Not registered or submitted before data access |
| Final report describing how each element was ascertained and validated | `outputs/report/comparativeEffectivenessReport.docx`, with every table and figure tied to its SAP section | Partly met | No written discussion, limitations section or log of protocol deviations |

## Section IV. Data sources

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| IV and IV.A Relevance | Identify each source and its limits; justify the source and time frame | SAP section 2 names one closed-claims source with lab results and linked notes, 2016 to 2024. Claims alone record smoking for 24% of COPD patients (T05), which is the stated reason for adding notes | Partly met | No comparison of the cohort with the US COPD or lupus population |
| IV.B.1 Enrollment and capture | Define continuous coverage; show exposures and outcomes are captured; describe follow-up | 365 days of continuous enrollment before index; follow-up to 365 days, disenrollment, death or data end (SAP section 4) | Partly met | The enrollment step removes no one in T01 because the simulation enrolls everyone for the full baseline (synthetic data). The distribution of follow-up time is not tabulated |
| IV.B.2 Linkage | Describe linked sources, the linkage method and its accuracy | Notes and labs join to claims on a shared person identifier | Not met | Real claims-to-EHR linkage goes through privacy-preserving tokens, and the match rate and the characteristics of unmatched patients have to be reported. Patients without a linked note fall into the "unknown" smoking group, so the linkage rate feeds straight into confounder capture |
| IV.B.3 Common data models | Confirm required elements exist in the data model | Code lists in `config/codeLists.csv`; tables described in `docs/architecture.md` | Partly met | The layout is the repository's own and is not mapped to OMOP or Sentinel |
| IV.B.4 Computable phenotypes | Provide phenotype definitions in machine-readable form with rationale and validation | Diagnosis, exposure and outcome codes in `config/codeLists.csv`; rules in SAP section 4 | Partly met | Only smoking status is validated. The COPD and SLE diagnosis algorithms and the exacerbation algorithm are not |
| IV.B.5 Unstructured data and AI | Specify the algorithm, its inputs, whether it is supervised, and its validation metrics; explain the effect on data quality | Stage 02: a rule set with negation and third-party handling, and a supervised TF-IDF plus logistic regression classifier trained on 60% of a 1,500-note chart-review sample and tested on the other 40%. T04 reports precision, recall and F1 by class (macro F1 0.953 against 0.806 for the rules). The method is chosen by held-out macro F1, and the other method is run as a sensitivity analysis, which moves the primary hazard ratio by less than 0.01 (T07) | Partly met | The reference labels come from one simulated reviewer with a 2% abstraction error. There is no second reviewer or agreement statistic, no test on notes from a different site or period, and no plan to monitor the model over time |
| IV.C Missing data | Explain why data are missing; describe and test the effect | Missing eosinophil results form their own category; smoking stays "unknown" for 28.7% of patients after NLP (T05) | Partly met | No multiple imputation or other sensitivity analysis for missing eosinophils or smoking |
| IV.D Validation | Pre-specify which variables to validate, the reference standard and the metrics; consider quantitative bias analysis | Smoking validated against chart review (T04); E-values for the primary hazard ratios (T12) | Partly met | Exposure and outcome are not validated. E-values are the only quantitative bias analysis |

## Section V. Study design elements

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| V | Set the question first, then choose the source and design | SAP section 1 states the comparisons before the design is chosen in section 2 | Met | |
| V.A Time periods | Define baseline, washout, exposure and follow-up windows | 365-day baseline and new-user washout; 365-day follow-up; persistence grace of 60 days; steroid window days 181 to 365 against the 90 days before index (SAP sections 4 and 7) | Met | |
| V.B Study population | Operational inclusion and exclusion criteria, with key ones validated | T01 attrition for both cohorts; new-user and active-comparator rules in SAP section 4 | Partly met | The diagnosis criteria are not validated |
| V.C.1 to V.C.2 Exposure and its source | Define product, route and timing; show the source identifies the product by NDC or HCPCS | Oral and inhaled products from pharmacy fills; the intravenous biologic from a medical-benefit procedure code; the subcutaneous biologic from pharmacy fills; exposure taken as initiated | Met | Drug codes are placeholders (synthetic data) |
| V.C.3 to V.C.4 Duration and dose | Describe duration, gaps and stockpiling; derive dose | Discontinuation is a gap longer than days supplied (or the 28-day infusion interval) plus 60 days (T09). Steroid dose is derived as strength times quantity over days supplied (T08) | Partly met | Stockpiling from early refills is not handled. Doses of the study drugs themselves are not derived |
| V.C.5 Exposure validation | Compare exposure against a reference source and quantify misclassification | None | Not met | Samples, free goods and fills paid in cash do not appear in claims |
| V.C.7 Comparator | Define the comparator and show the groups are comparable | Active comparators with a new-user design; T06 reports the largest standardized mean difference, covariates above 0.1, effective sample size and c-statistic for every propensity model; F01 shows covariate balance before and after weighting | Met | |
| V.D Outcomes | Confirm capture independent of exposure; give conceptual and operational definitions; validate | Moderate exacerbation needs a claim plus a steroid or antibiotic fill within 7 days; severe exacerbation and severe lupus flare are inpatient claims (SAP section 4) | Partly met | No outcome validation. Moderate exacerbations that are treated by phone, or with drugs already at home, are missed |
| V.D.4 Mortality | Ascertain death through vital statistics | Death is used only to end follow-up | Partly met | Death comes from the source alone, with no vital-statistics linkage |
| V.E.1 Confounders | Judge which confounders are captured; disclose unmeasured ones; justify proxies | SAP section 5.1 lists the covariates; smoking from notes replaces the poorly recorded claims codes; high-dimensional propensity score adds 100 empirical covariates; a negative control outcome (appendicitis) moves from 1.33 unadjusted to 1.07 with the primary model and 1.03 with the high-dimensional model (T07) | Partly met | Spirometry is recorded as performed, not as results, so lung-function severity is unmeasured. The simulation check in T06 still shows a standardized mean difference of 0.21 on the hidden severity variable after primary weighting (synthetic data makes this visible) |
| V.E.2 Effect modifiers | Examine likely modifiers and confirm they are in the data | Eosinophils at or above 300 cells/uL against below 300: hazard ratio 0.75 against 1.02 for triple therapy (T07) | Met | Age and sex subgroups are not reported |
| V.E.3 Covariate validation | Justify covariate definitions; pre-specify bias analysis indices | Smoking validated; other covariates defined by code lists | Partly met | No validation for the other covariates |

## Section VI. Data quality during accrual, curation and transformation

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| VI.A Characterizing data | Automated reports on completeness, accuracy, plausibility, duplicates and coding changes | Row counts by stage in `outputs/logs/`; duplicate exacerbation records collapsed to one per person-day | Not met | No automated data-quality report with thresholds. Repository 1 shows that step |
| VI.B QA/QC plan | Describe QA and QC in the protocol; make QC reproducible; include clinical input | Unit tests in `tests/test_methods.py` run before every full pipeline run; each stage runs in its own process; fixed random seed | Partly met | The QA/QC plan is not written into the protocol. No double programming (repository 3 shows that process) and no clinical review |
| VI.C Data management | Document every retrieval and transformation; check for duplicated patients; describe NLP handling; annotate programs | Every script states its purpose, inputs, outputs and run command; NLP handling is in SAP section 3 and stage 02 | Partly met | No frozen, hash-verified analysis dataset (repository 1 shows that control) and no run audit trail beyond version control |

## What a submission-grade version would add

1. Registration of the protocol and SAP before data access, with the QA/QC plan written in.
2. Chart validation of the COPD and SLE diagnoses and of the exacerbation and flare outcomes, with quantitative bias analysis.
3. Two independent reviewers for the NLP reference labels, with an agreement statistic, and a test on notes from another site or period.
4. Token-based claims-to-EHR linkage with a reported match rate, and a sensitivity analysis restricted to linked patients.
5. Multiple imputation or bounding analyses for missing eosinophils and smoking.
6. An automated data-quality report and a frozen, hash-verified analysis dataset.
7. Double programming of the primary hazard ratios and costs, and a full study report.

## Source

US Food and Drug Administration. *Real-World Data: Assessing Electronic Health Records and Medical Claims Data To Support Regulatory Decision-Making for Drug and Biological Products. Guidance for Industry.* July 2024. Available from the FDA guidance documents search page.
