# Talk Track

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

About ten minutes, then questions. Numbers are from the delivered seed and are synthetic.

## Opening

This repository runs the chain behind a companion diagnostic submission and the CSR that goes with it: lock the database, derive the analysis datasets, produce the TFLs, have them independently double programmed, compare every cell, and drop the tables into the CSR template at fixed bookmarks. The study is a synthetic MRD-guided adjuvant design in resected lung cancer: a post-surgery ctDNA test, MRD-positive patients randomized to immunotherapy or placebo on top of chemotherapy, and MRD-negative patients followed in surveillance.

## Walkthrough

**Lock (stage 02).** Pre-lock checks on keys, subject presence and dates. Then read-only files and a SHA-256 manifest. Every later program verifies the hashes first.

**Analysis datasets (stage 03).** ADSL, ADTTE and ADMRD to the written specifications. DFS takes the earlier of recurrence and death and censors at the last clean scan; that rule is in the spec, and both production and QC follow the spec.

**Production TFLs (stage 04).** Every number goes into a long table with fixed keys before any formatting. Displays are built only from those numbers. DFS hazard ratio 0.56 (0.40 to 0.79); medians 23.6 against 13.6 months.

**Independent QC.** The R QC is an R Markdown program knitted block by block, written in base R from the locked domains and the SAP, never from production code or datasets. The Python QC does the same with pandas and lifelines. A comparison step matches 584 numbers against R within 1e-8 and 219 against Python within 1e-4, checks that no QC program reads production artifacts, and blocks the CSR if anything fails.

**What QC caught.** Two real findings during development. First, the production Cox model was not stratified, because `survival::strata()` is not recognized as the strata special; the hazard ratio was off in the third decimal and the log-rank p-value by two orders of magnitude. Second, the placebo DFS curve sits at exactly 0.5 for two and a half months; R gives the midpoint, lifelines the start. The SAP now states the rule. Both are written up in `docs/governance/qcFindingsHistory.md`.

**Assay evidence.** Positive percent agreement 87.9% and negative 93.2% against the comparator, with discordance mostly investigational positive, which fits a more sensitive tumor-informed assay. A single landmark test is highly specific (94.9%) but catches only about a third of 24-month recurrences, while serial surveillance turned positive before 94.9% of recurrences with a median lead of 3.1 months.

**CSR (stage 05).** officer opens the template, moves to each bookmark and replaces the placeholder with the flextable or figure, followed by population, SAP section, program and lock in the footnote.

## Questions and answers

**Why compare numbers and not formatted tables?** Rounding hides differences. A hazard ratio of 0.5642 against 0.5623 prints as 0.56 both ways. QC-001 would have passed a formatted comparison.

**Why two QC languages?** Same-library QC checks derivations and logic but shares the library's conventions. A second language checks conventions too; that is how QC-002 surfaced.

**Why exclude the immunotherapy arm from clinical performance?** Effective treatment of MRD-positive patients prevents some of the recurrences the test is meant to predict, which would understate PPV and sensitivity.

**Why Wilson score intervals?** They keep good coverage near 0 and 100%, where agreement statistics usually sit, and avoid intervals outside the unit range.

**How do you keep programmers independent?** Organizationally: no reporting line between production and QC programmer for the same deliverable. Technically: QC starts from the locked domains, uses a different code path, and the comparison step checks that QC programs never read production code or outputs.

**What would change for a real submission?** CDISC-conformant SDTM and ADaM with define.xml and Pinnacle 21 checks, controlled terminology, a validated execution environment, and electronic signatures in the validated system rather than a CSV sign-off log.
