# Regulatory Guidance Crosswalk

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

This repository produces two kinds of evidence from one simulated study: drug efficacy for a clinical study report, and the performance of the companion diagnostic that selects the patients. Three documents govern that work, and this page checks the repository against each one:

1. FDA, *Statistical Guidance on Reporting Results from Studies Evaluating Diagnostic Tests* (final, March 2007), for the companion diagnostic tables T14.3.1 to T14.3.3.
2. ICH E3, *Structure and Content of Clinical Study Reports*, for the layout of the CSR draft and the TFL numbering.
3. ICH E9, *Statistical Principles for Clinical Trials*, and its E9(R1) addendum on estimands, for the efficacy analysis.

Each row gives what the document expects, where the repository responds, a status, and the gap that remains. The study is simulated. A gap that exists only because the data are generated is labelled "synthetic data".

Status codes: **Met**, **Partly met**, **Not met**, **Not applicable**.

## 1. FDA statistical guidance for diagnostic test studies

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| 4.1 Benchmark | Use sensitivity and specificity only against a reference standard; against any other comparator, report positive and negative percent agreement | The comparator assay is not a reference standard, so T14.3.1 reports positive, negative and overall percent agreement (87.9%, 93.2%, 92.4%). Sensitivity and specificity appear only in T14.3.2, where the reference is the clinical outcome (recurrence within 24 months) | Met | |
| 4.1 Partial verification | When the reference cannot be applied to everyone, adjust for verification bias | In T14.3.2, 74 of 863 patients are censored before 24 months and dropped as not evaluable | Partly met | No adjustment for the patients dropped. Those censored early may differ in risk, and a time-dependent analysis or inverse-probability weighting would address it |
| 4.2 Study population | Cover the full spectrum of disease and the intended-use population | All screened patients with an evaluable landmark test enter the concordance analysis. Patients given immunotherapy are excluded from the clinical performance population because treatment changes the outcome the test predicts (SAP section 4) | Met | |
| 5 Reporting | Give the full 2x2 table with fractions and percentages | T14.3.1 gives all four cells and the total (931); T14.3.2 gives true and false positives and negatives | Met | |
| 5 Reporting | Two-sided 95% confidence intervals | Wilson score intervals for every agreement and accuracy measure (SAP section 8), the interval the guidance shows in its worked example | Met | |
| 5 Reporting | Account for every subject; report results by site and relevant subgroup | T14.1.1 accounts for all 1,000 screened patients, including 45 with a non-evaluable landmark result | Partly met | Concordance and clinical performance are not reported by site, although every patient carries a site identifier, and not by stage or PD-L1 subgroup |
| 6 Inappropriate practices | Do not discard equivocal results; report them counted as positive and as negative | Patients non-evaluable on either assay are left out of the concordance table, including 24 whose investigational result was evaluable but whose comparator result was not | Not met | The two bounding tables, with non-evaluable results counted first as positive and then as negative, are not produced |
| 6 Inappropriate practices | Do not revise the 2x2 table by resolving only the discordant results | The original table stands. Discordant patients are listed in L16.2.1 for review and the table is not changed | Met | |
| 7.2 Agreement | Kappa is not a substitute for the two percent agreements | Kappa (0.731) is reported beside positive and negative percent agreement, not in place of them | Met | |
| Out of scope | Analytical validation: limit of detection, precision, interference | Not covered | Not applicable | A device submission also needs analytical validation studies, which follow their own CLSI protocols |

## 2. ICH E3 structure of the clinical study report

| E3 element | E3 expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| Section 14.1 | Demographic data tables | T14.1.1 disposition; T14.1.2 demographics and baseline by arm | Met | |
| Section 14.2 | Efficacy data tables and figures | T14.2.1 to T14.2.3 and F14.2.1 for DFS, subgroups and OS | Met | |
| Section 14.3 | Safety data: adverse event displays, deaths and serious events, abnormal laboratory values | T14.3.x holds the companion diagnostic tables | Not met | The study simulates no adverse events or laboratory safety data, so there are no safety tables. Numbering the diagnostic tables 14.3.x departs from E3, where 14.3 is reserved for safety; a submission would place them in the efficacy or diagnostic section as the sponsor's TFL plan defines |
| Appendix 16.2 | Patient data listings, beginning with discontinued patients | L16.2.1 lists discordant assay results | Partly met | The other appendix 16.2 listings (discontinuations, protocol deviations, exclusions from analysis, individual efficacy data) are not produced |
| Section 9.6 | Data quality assurance described | Pre-lock checks, database lock with SHA-256 manifest, independent R and Python double programming, cell-by-cell comparison (`docs/governance/`) | Met | |
| Section 9.7 and 9.8 | Statistical methods planned in the protocol, and changes to planned analyses | `docs/statisticalAnalysisPlan.md`; the KM median midpoint rule was added to the SAP after QC finding QC-002 and is recorded in `docs/governance/qcFindingsHistory.md` | Partly met | The SAP change is logged in the QC history but there is no formal SAP amendment with a version number and date |
| Sections 1 to 13 | The narrative body of the report | Section 14 and 16 shells with bookmarks; the draft inserts every TFL at its bookmark (`outputs/csr/`) | Partly met | The narrative sections are written by medical writing and are not part of this repository |

## 3. ICH E9 and the E9(R1) estimand addendum

| E9 section | E9 expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| 2 Design | Randomization, stratification and blinding described | 1:1 permuted blocks of four within stage and PD-L1 strata (SAP section 2) | Partly met | Blinding is implied by the placebo arm but its procedures are not described |
| 5.1 Prespecification | Analysis fixed in the protocol or SAP before unblinding | SAP version 1.0 defines every analysis, population and rule; the data are locked before analysis datasets are built | Met | |
| 5.2 Analysis sets | Full analysis set close to intention to treat, with other sets justified | ITT analysed as randomized; surveillance, concordance and clinical performance populations defined with flags (SAP section 4) | Met | No per-protocol sensitivity analysis |
| 5.3 Missing values | Handling of missing data prespecified, with sensitivity analyses | Censoring rules for DFS and OS (SAP section 5) | Partly met | No sensitivity analysis for informative censoring. DFS events are found at scheduled scans, and an interval-censored analysis would show whether the scan schedule shifts the estimate |
| 5.6 Multiplicity | Control of error across endpoints and tests | Not addressed | Not met | No testing hierarchy for DFS then OS, and subgroup analyses are not labelled exploratory in the SAP |
| 5.7 Subgroups | Subgroup analyses prespecified and interpreted with caution | Prespecified subgroups with minimum sizes (SAP section 7.2) | Partly met | No treatment-by-subgroup interaction tests |
| E9(R1) Estimands | State the population, variable, intercurrent events and their handling, and the summary measure | Population, endpoint and hazard ratio are defined | Partly met | Intercurrent events (treatment discontinuation, new anticancer therapy before recurrence) and the strategy for each are not stated |
| 5.8 Integrity of data and software | Validated software and reproducible computation | Unit tests, fixed seed, session information in the QC log, two independent QC implementations | Partly met | The repository is not a validated system. `docs/governance/regulatedAnalyticsAreaControls.md` explains what a validated environment adds |

## Data standards

FDA expects drug submissions in CDISC standards. The domains here follow SDTM names (DM, DS, LB, RS) and the analysis datasets follow ADaM names (ADSL, ADTTE), but they are not conformant submission datasets: there is no define.xml, no controlled terminology and no conformance validation. The README already records this.

## What a submission-grade version would add

1. Bounding concordance tables with non-evaluable results counted as positive and as negative, and results by site and by stage and PD-L1.
2. Adjustment for patients censored before the 24-month clinical performance window.
3. Safety tables and the full set of appendix 16.2 listings, with the diagnostic tables numbered under the sponsor's TFL plan.
4. A written estimand with intercurrent events, a multiplicity strategy, and sensitivity analyses for censoring.
5. Formal, versioned SAP amendments for any change after QC.
6. CDISC-conformant SDTM and ADaM with define.xml, and runs inside a validated environment.
7. Analytical validation studies for the assay.

## Sources

- US Food and Drug Administration. *Statistical Guidance on Reporting Results from Studies Evaluating Diagnostic Tests. Guidance for Industry and FDA Staff.* March 2007.
- International Council for Harmonisation. *E3 Structure and Content of Clinical Study Reports.* 1995.
- International Council for Harmonisation. *E9 Statistical Principles for Clinical Trials.* 1998; and *E9(R1) Addendum on Estimands and Sensitivity Analysis in Clinical Trials.* 2019.
