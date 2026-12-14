# Protocol and Statistical Analysis Plan

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track
**Protocol version:** 1.0  **SAP version:** 1.0

## 1. Objectives

1. COPD: compare the time to the first moderate or severe exacerbation within one year after starting single-inhaler triple therapy against LAMA/LABA (primary), and ICS/LABA against LAMA/LABA (secondary); assess modification by blood eosinophils.
2. Lupus: compare an anti-BLyS biologic with a conventional immunosuppressant for severe flare, steroid sparing and persistence.
3. Both: annual healthcare resource use and cost.

## 2. Design and data

New-user, active-comparator cohort design in a closed-claims source with lab results and linked clinical notes, 2016 to 2024. Exposure is analysed as initiated (intention-to-treat analogue) with one year of follow-up.

## 3. Smoking status from clinical notes

Notes in the 365 days before index are classified as current, former, never or unknown by (a) a rule set with negation and third-party handling and (b) a TF-IDF and logistic regression classifier trained on 60% of a 1,500-note chart-review sample. Both are evaluated on the remaining 40%. The method with the higher held-out macro F1 is primary; the other is a sensitivity analysis. A patient's status is that of the most recent note with a known status before index.

## 4. Cohorts

| Criterion | COPD | Lupus |
|---|---|---|
| Index | First fill of LAMA/LABA, ICS/LABA or single-inhaler triple | First anti-BLyS exposure (subcutaneous fill or intravenous HCPCS) or first mycophenolate, azathioprine or methotrexate fill |
| New user | No long-acting bronchodilator or inhaled steroid, alone or combined, in 365 days before index; one class on the index date | First exposure in the data |
| Enrollment | 365 days continuous before index | same |
| Diagnosis | COPD: one inpatient or two outpatient claims on different dates in baseline | SLE: same rule |
| Age | 40 or over | 18 or over |
| Follow-up | Day after index to 365 days, disenrollment, death or data end | same |

Outcomes: moderate exacerbation = outpatient or emergency claim with J44.1 or J44.0 followed within 7 days by an oral steroid or respiratory antibiotic fill; severe exacerbation = inpatient claim with J44.1 or J44.0. Severe lupus flare = inpatient claim with an SLE diagnosis. Negative control outcome = inpatient appendicitis.

## 5. Confounding control

5.1 Covariates (COPD): age, sex, baseline moderate and severe exacerbations, heart failure, diabetes, depression, asthma, eosinophil group (high, low, missing), smoking, home oxygen, spirometry, pulmonology visits, rescue inhaler fills, log baseline medical cost. Lupus: age, sex, nephritis, baseline steroid dose, hydroxychloroquine, prior severe flares, emergency visits, log baseline cost.

5.2 Propensity models: logistic regression (primary); gradient boosting; high-dimensional propensity score adding up to 100 empirical covariates selected from the 200 most prevalent codes per dimension (diagnoses, procedures, drugs) by the Bross bias multiplier. For COPD, the logistic model is also fitted with smoking from claims codes only.

5.3 Weights: stabilized IPTW for the average treatment effect, truncated at the 1st and 99th percentiles (primary); overlap weights (sensitivity). Balance: standardized mean differences, target below 0.1.

## 6. COPD outcome analysis

Weighted Cox model with treatment as the only covariate and a robust variance. Subgroups by eosinophils at or above 300 cells/uL against below 300, using the overall weights. Weighted Kaplan-Meier cumulative incidence.

## 7. Bias diagnostics and lupus outcomes

7.1 Immortal time: the naive "ever received triple during follow-up" analysis and a time-varying exposure analysis that switches dual-therapy patients to triple at escalation are reported next to the as-initiated estimate.
7.2 Lupus steroid sparing: weighted difference in the change of mean daily prednisone-equivalent dose (days 181 to 365 minus the 90 days before index) among patients with a full year of follow-up; robust standard errors.
7.3 Persistence: discontinuation is a gap longer than the days supplied (or the 28-day infusion interval) plus 60 days. Kaplan-Meier persistence by route; unadjusted Cox model for subcutaneous against intravenous.
7.4 E-values for the primary hazard ratios, using the common-outcome conversion from hazard ratio to risk ratio.
7.5 Negative control outcome analysed with each adjustment strategy; an estimate away from 1 signals residual confounding.

## 8. Healthcare resource use and cost

8.1 Annual exacerbation rates: negative binomial model with a log follow-up offset, weighted.
8.2 Annual costs: two-part model (logistic for any cost; gamma GLM with log link and log follow-up offset for positive cost), weighted, with recycled predictions at one year. Percentile bootstrap 95% intervals, 200 replicates, propensity weights fixed.
