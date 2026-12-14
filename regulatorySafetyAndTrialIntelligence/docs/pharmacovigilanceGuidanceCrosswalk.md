# Pharmacovigilance Guidance Crosswalk

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

The safety-signal part of this repository (stages 02 and 03) is checked here against the FDA guidance for industry *Good Pharmacovigilance Practices and Pharmacoepidemiologic Assessment* (final, March 2005, docket FDA-2004-D-0041). The guidance covers how sponsors identify safety signals from spontaneous reports, how they use data mining, and how they interpret a signal.

The approval-timeline and trial-landscape analyses (stages 04 and 05) are business intelligence built from public records. No FDA guidance governs that kind of analysis, so they are not part of this crosswalk.

The reports are synthetic, written in the FAERS file format. A gap that exists only because the data are generated is labelled "synthetic data".

Status codes: **Met**, **Partly met**, **Not met**, **Not applicable**.

## Section IV. Identifying and describing safety signals

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| IV.A Good reporting practice | Complete information on each case, with follow-up directed at serious reports | Follow-up versions of a case are kept as the reporting system issues them, and only the latest version is analyzed | Not applicable | Follow-up with reporters is the job of the market authorization holder's safety team. A public-data analysis can only use what was reported |
| IV.B Characteristics of a good case report | Event and timing, product and concomitant drugs, patient details, outcome, dechallenge and rechallenge | The loaders read demographics, drugs with their role codes, reactions and outcomes | Partly met | Concomitant drugs, time to onset, dechallenge and rechallenge are not used. Narratives are not part of the public extract |
| IV.C Developing a case series: duplicates | Remove duplicate reports before counting | Each case keeps its latest version, then its latest FDA receipt date; T01 shows 127,876 reports reduced to 96,000 cases | Met | Only follow-up versions are removed. Duplicates entered as separate cases, by different reporters for the same patient, are not detected. FDA also publishes lists of deleted cases, which are not applied |
| IV.C Developing a case series: coding | Search with standard terminology (MedDRA) | Signals are computed at the MedDRA preferred-term level | Partly met | No grouping to higher MedDRA levels or standardized queries, so a signal spread over related terms (for example several liver-test terms) can be diluted |
| IV.C Developing a case series: causality | Case-level review for timing, dechallenge and plausibility; do not routinely exclude confounded cases | None | Not met | No case review. Every flag in T02 is a statistical association and is labelled as a hypothesis for clinical review in the brief |
| IV.D Descriptive analysis of a case series | Describe demographics, time to onset, dose, route, concomitant drugs, and reporting trends over time | Reporting trends over time: cumulative measures by quarter for every pair (T03, F01) | Partly met | No descriptive case series for flagged pairs. Seriousness is derived for every case in stage 02 but is not reported by signal |
| IV.E Data mining | Compare a product's share of reports for an event with the share across all products, against stated thresholds; consider stratification; treat results as exploratory; describe the database, tool and method | PRR, ROR with 95% intervals, chi-square and the information component with its lower 95% bound (IC025), compared against stated thresholds (Evans: at least 3 cases, PRR at least 2, chi-square at least 4; IC025 above 0). Measures are worked by hand in unit tests. The data source and loaders are described in `docs/dataSourceGuide.md` | Partly met | No stratification by age, sex or report year, and no adjustment for masking by products that dominate an event. The empirical Bayes method (MGPS) that FDA uses internally is not implemented |
| IV.E Known limitations | Account for reporting bias, confounding, underreporting, and effects of publicity or litigation | The simulation includes a publicity-driven surge in hepatic reports for one product from 2023, which the information component flags from 2024Q1 (T03). T04 shows that every seeded pair is found and lists the extra flags, which include this stimulated-reporting artifact | Met | |
| IV.F Signals warranting investigation | Prioritize new serious unlabeled events, rare serious events and new at-risk groups | Flags are reported for every focus product, with the quarter from which each one was sustained (T02, T03) | Partly met | No comparison with product labeling, so labeled and unlabeled events are not separated, and no ranking by seriousness |
| IV.G Reporting rates and incidence rates | Reporting rates as cases over estimated exposure, kept separate from incidence | None | Not met | No exposure denominator (prescriptions or patient-years) is brought in. The brief states that disproportionality does not measure incidence |

## Sections V and VI. Investigating and interpreting a signal

| Guidance section | FDA expects | Response in this repository | Status | Gap |
|---|---|---|---|---|
| V.A Pharmacoepidemiologic studies | Follow a signal with a protocol-driven observational study with a control group | Outside the scope of this repository | Not applicable | Repositories 1 and 2 show the claims-based cohort methods such a study would use |
| VI Interpreting signals | Bring together case reports, background rates, risk measures, trial data and class effects; judge strength, timing, consistency, dose response and plausibility | The evidence brief reports signals with their measures and timing and calls them hypotheses for review | Partly met | No background rates, trial data or class comparison are brought in |

## What a full signal-management process would add

1. Removal of deleted cases and probabilistic detection of duplicates entered as separate cases.
2. MedDRA hierarchy and standardized-query groupings, alongside preferred terms.
3. Stratified disproportionality by age, sex and report year, masking checks, and an empirical Bayes method.
4. Comparison against current labeling to separate labeled from unlabeled events, and ranking by seriousness.
5. Case series review of each flagged pair: time to onset, dechallenge, concomitant drugs and narratives.
6. Reporting rates using exposure estimates, with background incidence from the literature or claims data.
7. A documented signal-management log recording the clinical assessment and decision for every flag.

## Source

US Food and Drug Administration. *Good Pharmacovigilance Practices and Pharmacoepidemiologic Assessment. Guidance for Industry.* March 2005.
