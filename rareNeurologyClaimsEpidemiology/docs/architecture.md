# Architecture

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

## Data flow

```mermaid
flowchart LR
  A[config: parameters, code lists, crosswalk] --> S1
  S1[Stage 01 synthetic vendor extracts] --> R[(rawVendorExtracts)]
  R --> S2[Stage 02 adapters + data quality]
  S2 --> STD[(standardized common model)]
  S2 --> L[L01, L02 data-quality listings]
  STD --> S3[Stage 03 freeze + SHA-256 manifest]
  S3 --> F[(frozenAnalysisDataset read-only)]
  F --> S4[Stage 04 case finding + cohorts]
  F --> S5[Stage 05 incidence + prevalence]
  F --> S6[Stage 06 patient journey]
  S4 --> D[(derived results, analyst only)]
  S5 --> D
  S6 --> D
  D --> S7[Stage 07 suppression + TFLs]
  S7 --> O[outputs: tables, figures, listings, Word report, TFL index]
```

## Layers

| Layer | Folder | Rule |
|---|---|---|
| Configuration | `config/` | Every date, window, threshold and code list used by the analysis lives here, never inside code |
| Function libraries | `R/` | Pure functions grouped by purpose. No file reads or writes except in `projectSetup.R` and `dataFreezeFunctions.R` |
| Stage scripts | `stage0N_*/` | One script per stage. Each reads only what earlier stages wrote and runs in its own R process |
| Raw extracts | `data/rawVendorExtracts/` | Vendor layouts, as delivered by stage 01 |
| Standardized data | `data/standardized/` | Common model after data-quality handling |
| Frozen data | `data/frozenAnalysisDataset/<label>/` | Read-only copy with hash manifest. The only input to stages 04 to 07 |
| Derived results | `data/derived/` | Unsuppressed results. Stay in the analysis environment |
| Releasable outputs | `outputs/` | Suppressed and formatted. The only folder meant to leave the environment |

## Common data model

| Table | Columns |
|---|---|
| person | personId, source, birthYear, birthDateImputed, sex, deathDate |
| observationPeriod | personId, source, periodStart, periodEnd, spansMerged, derivation |
| diagnosisEvent | claimRowId, personId, source, eventDate, setting, diagnosisPosition, diagnosisCode |
| therapyEvent | personId, source, eventDate, therapyClass, benefitType, daysSupply, sourceCode |
| labResult | personId, source, eventDate, testName, resultText |

Person identifiers carry a source prefix (MS, OP, KO), so records from different sources can never be joined by accident.

## Controls

| Control | Where | Effect |
|---|---|---|
| Data-quality gate | Stage 03 | No freeze while any protocol check fails |
| Freeze immutability | `dataFreezeFunctions.R` | Read-only files. A changed input under an existing label stops the run |
| Hash verification | Start of stages 04 to 07 | Any edit to frozen data stops the analysis |
| Cross-stage consistency | Stage 05 | Incident events must equal the stage 04 incident cohort |
| Disclosure control | Stage 07 | Primary and complementary suppression, figures restricted to groups that meet the threshold, suppression log |
| Traceability | `outputs/tflIndex.csv` and every TFL heading | Each output names its SAP section and producing script |
| Unit tests | `tests/` | Run first in every full pipeline run |
| Reproducibility | Fixed seed, parameter hash in the freeze manifest, `sessionInfo.txt` | Same inputs give the same outputs and the run records its environment |

## Design decisions

- **data.table over dplyr.** The diagnosis table has about 1.5 million rows and the case logic relies on non-equi joins (enrollment containment, look-back windows, code pairs 30 to 365 days apart). data.table does these in memory without a database.
- **One process per stage.** Prevents a stage from silently depending on objects left in memory by another, which is a common source of irreproducible results in long R sessions.
- **Analyst-only and releasable outputs kept apart.** Unsuppressed numbers never sit in `outputs/`, so nothing in that folder can breach disclosure rules.
- **Adapters isolate vendor quirks.** Adding a new source means writing one adapter. The cohort, epidemiology and reporting code stay unchanged.
