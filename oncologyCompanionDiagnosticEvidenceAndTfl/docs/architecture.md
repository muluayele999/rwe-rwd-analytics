# Architecture

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

```mermaid
flowchart TB
  P[config: study parameters, TFL shells] --> S1[Stage 01 SDTM-style domains]
  S1 --> S2[Stage 02 pre-lock checks + database lock]
  S2 --> L[(Locked domains, read-only, SHA-256)]
  L --> S3[Stage 03 production ADSL, ADTTE, ADMRD]
  S3 --> S4[Stage 04 production numbers, displays, figures]
  L --> QR[QC R: knitted Rmd, base R]
  L --> QP[QC Python: pandas, lifelines]
  S4 --> C[Comparison: arsenal comparedf, independence check]
  QR --> C
  QP --> C
  C -->|all PASS| S5[Stage 05 CSR shell + bookmarks, TFLs inserted]
  C -->|any FAIL| D[Discrepancy log, pipeline stops]
```

## Design decisions

- **Numbers are the unit of QC.** Each TFL is first a long table of unrounded numbers with fixed keys. Displays are built from those numbers only, so everything that reaches the CSR has been compared. Comparing formatted tables would hide differences behind rounding.
- **QC starts at the locked domains.** Two separate derivations of the analysis datasets catch derivation errors that a QC rerun from production datasets would inherit.
- **Two QC languages, two tolerances.** The R QC uses the same numerical libraries and must match within 1e-8. The Python QC uses different libraries and must match within 1e-4 on the statistics it covers. QC-001 was caught by both; QC-002 only by Python, because it exposed a convention difference that a same-library QC cannot see.
- **Bookmarks decouple writing from programming.** Medical writers own the CSR template; programmers own bookmark names in `config/tflShells.csv`. Rerunning after a data change replaces the content at each bookmark without touching the narrative.
- **The pipeline is the release gate.** QC failure stops the run before stage 05, so no unchecked CSR draft can exist.
