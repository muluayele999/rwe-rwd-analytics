# Role Separation and QC Independence

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

## Roles

| Role | Responsibility | Works from | Must not |
|---|---|---|---|
| Lead statistician | Writes the SAP and specifications, resolves discrepancies, signs off the TFLs | Protocol | Program both production and QC for the same TFL |
| Production programmer | Writes `R/`, `stage03` and `stage04` | SAP, specifications | See or run the QC programs before the first comparison |
| QC programmer | Writes `qc/r` and `qc/python` | SAP, specifications, locked domains | Read production code, production analysis datasets or production numbers |
| Data manager | Runs pre-lock checks and the database lock | Data management plan | Edit locked data |

## Independence rules

1. The QC programmer does not report to the production programmer and is not assessed on the production programmer's delivery, so there is no incentive to agree rather than check.
2. QC starts from the locked SDTM-style domains, never from the production ADaM-style datasets, so a derivation error in production cannot pass silently into QC.
3. QC uses a different code path: base R in the knitted R program and pandas with lifelines in Python, against data.table and production helpers in production.
4. `qc/comparison/compareProductionWithQc.R` scans every QC program and fails if one sources a production file or reads production datasets or numbers (`outputs/qc/comparison/independenceCheck.csv`).
5. A discrepancy is resolved by the lead statistician against the SAP, never by changing QC to match production. If the SAP was unclear, the SAP is amended first and both programs follow it (see `qcFindingsHistory.md`).

## How this repository shows the process

One author wrote both production and QC here, so programmer independence itself cannot be demonstrated. What the repository does demonstrate is the process design that enforces it: separate folders and code paths, a machine check that QC never touches production artifacts, a comparison that blocks the CSR draft, and an append-only discrepancy log with a sign-off log awaiting named signatories.
