# Oncology Companion Diagnostic Evidence and TFL Production

A regulated analysis chain for a synthetic MRD-guided adjuvant study in resected non-small cell lung cancer with a tumor-informed ctDNA companion diagnostic. It goes from SDTM-style domains through database lock, ADaM-style analysis datasets and production TFLs, then independent double programming in R and Python, a cell-by-cell comparison, and a CSR section 14/16 draft with every TFL inserted at its bookmark.

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

| | |
|---|---|
| Study design | Post-surgery landmark ctDNA test. MRD-positive patients randomized 1:1 to immunotherapy plus chemotherapy or placebo plus chemotherapy, stratified by stage and PD-L1. MRD-negative patients followed in a surveillance cohort. Serial surveillance ctDNA testing. |
| Evidence produced | Efficacy (DFS, OS, subgroups), analytical concordance with a comparator assay, clinical performance of the landmark test, molecular lead time |
| Production | R: data.table, survival, ggplot2, officer, flextable |
| Independent QC | R Markdown knitted block by block (base R), and Python (pandas, lifelines, statsmodels) |
| Comparison | arsenal::comparedf, the R counterpart of SAS PROC COMPARE |
| Run time | About 25 seconds for the full chain |

## Synthetic data statement

Every record is simulated from `config/studyParameters.json` with a fixed seed. The design follows the published outline of MRD-selected adjuvant trials, but no trial data, sponsor data or assay data are used, and no result here describes any real study, product or assay. Drug names are replaced by "immunotherapy" and "placebo", and the assays by "investigational" and "comparator".

## The problem this repository works through

A companion diagnostic submission and the clinical study report it supports depend on numbers that have to be right the first time and traceable afterwards:

1. **Data must be fixed before analysis.** Programs run against a locked database, and any change after lock has to be detectable.
2. **Every number needs an independent check.** Double programming only counts if the QC programmer works from the SAP and specifications, not from the production code.
3. **Definitions hide in software defaults.** The median of a Kaplan-Meier curve that sits exactly at 0.5, or the way a stratification term is written in a model formula, can change a reported number.
4. **Outputs have to land in the CSR without manual copying.** Tables and figures go into the CSR template at fixed bookmarks, with the population, SAP section, program and data lock printed under each.
5. **The assay story and the efficacy story come from one dataset.** Concordance, clinical sensitivity and specificity, and lead time are reported from the same locked data as DFS and OS.

## Regulated chain

```
stage01  simulate SDTM-style domains (DM, SC, DS, LB, RS)
stage02  pre-lock checks, database lock: read-only files + SHA-256 manifest
stage03  production ADaM-style datasets: ADSL, ADTTE, ADMRD
stage04  production TFL numbers (one file per TFL), displays, figures
qc/r          independent R QC, knitted block by block, from SDTM + specifications only
qc/python     independent Python QC, from SDTM + specifications only
qc/comparison production vs both QC reruns, cell by cell; independence check;
              discrepancy log; sign-off log. Stops the pipeline on any failure.
stage05  CSR section 14/16 draft: TFLs inserted at bookmarks (runs only after QC passes)
```

## What the QC found during development

The independent QC caught two real problems while this repository was being built. Both are written up in `docs/governance/qcFindingsHistory.md`.

- **QC-001, production defect.** The production Cox model wrote the stratification term as `survival::strata()`. `coxph` recognizes the strata special only by its bare name, so the model adjusted for stratum as a covariate instead of stratifying. The log-rank test had the same defect: it compared every arm-by-stratum group, while the p-value was computed on one degree of freedom. The DFS hazard ratio was 0.564 against 0.562 in both QC reruns, and the log-rank p-value was 0.00001 against 0.0009. The production code was fixed and a regression test added.
- **QC-002, definition gap.** The placebo DFS curve sits at exactly 0.5 between 12.3 and 14.9 months. R reports the midpoint, 13.6 months. lifelines reports the start of the flat segment, 12.3 months. The SAP now states the midpoint rule, and the Python QC implements it explicitly.

## Repository structure

```
README.md
requirements.txt                       Python packages for the QC rerun
config/
  studyParameters.json                 design, dates, tolerances, simulation truth
  tflShells.csv                        TFL list: titles, populations, SAP sections, bookmarks, programs, QC scope
R/                                     production function libraries
  projectSetup.R  studyDataSimulation.R  databaseLockFunctions.R  analysisDatasetFunctions.R
  statisticalMethods.R  tflNumberFunctions.R  tflDisplayFunctions.R  csrAssemblyFunctions.R
stage01_studyDataGeneration/generateSyntheticStudyDomains.R
stage02_databaseLock/lockStudyDatabase.R
stage03_analysisDatasets/deriveAnalysisDatasets.R
stage04_productionTfls/produceTflNumbersAndDisplays.R
stage05_csrAssembly/insertTflsIntoCsrDraft.R
qc/r/qcIndependentRerun.Rmd            independent R QC program
qc/r/renderQcRerun.R                   knits the R QC program
qc/python/qcIndependentRerun.py        independent Python QC program
qc/comparison/compareProductionWithQc.R
pipelineRunner/runFullPipeline.R
tests/runUnitTests.R, tests/testthat/
docs/
  statisticalAnalysisPlan.md
  analysisDatasetSpecifications.md
  tflNumberSpecifications.md
  architecture.md
  runAndDeployGuide.md
  talkTrack.md
  governance/roleSeparationAndIndependence.md
  governance/regulatedAnalyticsAreaControls.md
  governance/qcFindingsHistory.md
  regulatoryGuidanceCrosswalk.md
outputs/                               outputs from the delivered seed
```

## Requirements

- R 4.1 or later with data.table, jsonlite, digest, survival, ggplot2, officer, flextable, knitr, rmarkdown, arsenal, testthat
- Python 3.10 or later with the packages in `requirements.txt`
- Pandoc is optional. With it the R QC log is HTML; without it the log is Markdown.

Install the R packages once from an R console:

```r
install.packages(c("data.table", "jsonlite", "digest", "survival", "ggplot2", "officer", "flextable",
                   "knitr", "rmarkdown", "arsenal", "testthat"))
```

Install the Python packages once:

```bash
python3 -m pip install -r requirements.txt
```

## How to run

Open a terminal in the repository home folder. All commands assume you are there.

Run the full chain:

```bash
Rscript pipelineRunner/runFullPipeline.R
```

If Python is not available as `python3`, point the runner at it first:

```bash
export PYTHON_EXECUTABLE=/path/to/python
```

Run the unit tests only:

```bash
Rscript tests/runUnitTests.R
```

Run one step at a time:

```bash
Rscript stage01_studyDataGeneration/generateSyntheticStudyDomains.R
Rscript stage02_databaseLock/lockStudyDatabase.R
Rscript stage03_analysisDatasets/deriveAnalysisDatasets.R
Rscript stage04_productionTfls/produceTflNumbersAndDisplays.R
Rscript qc/r/renderQcRerun.R
python3 qc/python/qcIndependentRerun.py
Rscript qc/comparison/compareProductionWithQc.R
Rscript stage05_csrAssembly/insertTflsIntoCsrDraft.R
```

Start again from nothing by deleting the `data/` and `outputs/` folders. Locked files are read-only by design; a changed database under an existing lock label is refused until `lockLabel` in `config/studyParameters.json` is changed.

## Outputs

| ID | Output | Population | SAP |
|---|---|---|---|
| T14.1.1 | Patient disposition | All screened | 6.1 |
| T14.1.2 | Demographics and baseline characteristics by arm | ITT | 6.2 |
| T14.2.1 | Disease-free survival by arm | ITT | 7.1 |
| T14.2.2 | DFS hazard ratio by subgroup | ITT | 7.2 |
| T14.2.3 | Overall survival by arm | ITT | 7.3 |
| T14.3.1 | Landmark concordance with the comparator assay | Both assays evaluable | 8.1 |
| T14.3.2 | Clinical performance of landmark MRD for 24-month recurrence | Clinical performance | 8.2 |
| T14.3.3 | Molecular lead time before radiological recurrence | Recurrences with surveillance testing | 8.3 |
| F14.2.1 | Kaplan-Meier DFS by arm | ITT | 7.1 |
| F14.3.1 | Kaplan-Meier DFS by landmark MRD status | Clinical performance | 8.2 |
| L16.2.1 | Patients with discordant landmark results | Both assays evaluable | 8.1 |

Key files:

- `outputs/csr/csrSection14Draft.docx`: CSR draft with every TFL inserted, and `csrSection14Shell.docx`, the bookmarked shell
- `outputs/production/numbers/`: one number file per TFL, the unit of QC
- `outputs/qc/r/qcIndependentRerun.html`: the knitted R QC log
- `outputs/qc/comparison/comparisonSummary.csv`, `valueDifferences.csv`, `independenceCheck.csv`, `discrepancyLog.csv`, `signOffLog.csv`
- `outputs/logs/`: pre-lock checks, lock manifest, run log

## Results from the delivered seed

Synthetic data; the figures show what the chain reports, not a real effect.

- DFS: stratified hazard ratio 0.56 (95% CI 0.40 to 0.79), median 23.6 months with immunotherapy against 13.6 months with placebo (T14.2.1).
- Concordance with the comparator assay: positive percent agreement 87.9%, negative percent agreement 93.2%, kappa 0.73. Most discordance is investigational positive with comparator negative, as expected for a more sensitive tumor-informed assay (T14.3.1, L16.2.1).
- Landmark clinical performance for recurrence within 24 months: specificity 94.9%, sensitivity 35.6%, and a DFS hazard ratio of 7.46 for MRD positive against MRD negative. A single landmark test misses most later recurrences, which is the case for serial testing (T14.3.2).
- Surveillance testing turned positive before radiological recurrence in 94.9% of recurrences, with a median lead of 3.1 months (T14.3.3).
- QC coverage: 584 production numbers, all matched by the R QC within 1e-8; 219 matched by the Python QC within 1e-4.

## Regulatory guidance crosswalk

`docs/regulatoryGuidanceCrosswalk.md` checks the repository against the FDA statistical guidance for diagnostic test studies, ICH E3 and ICH E9 with its estimand addendum. Each row gives a status and the gap that remains.

## Limitations

- The study is simulated; enrollment, recurrence and assay behavior follow simple parametric models.
- The domains and analysis datasets follow SDTM and ADaM naming conventions but are not CDISC-conformant submission datasets: there is no define.xml, controlled terminology or Pinnacle 21 validation.
- Independence between production and QC programmers is shown through process and program design. One author wrote both sides in this repository, and the governance documents say so.

## License

Copyright (c) 2026 Mulu Ayele, HealthMed Precision AI LLC. All rights reserved. The code is published for viewing and evaluation only; any other use needs written permission. See `LICENSE`.
