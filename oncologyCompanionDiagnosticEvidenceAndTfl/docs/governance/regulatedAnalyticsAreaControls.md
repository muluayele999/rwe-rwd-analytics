# Regulated Analytics Area Controls

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

Controls an administrator of a regulated analytics area applies, and where each one appears in this repository.

| Control | In a production environment | In this repository |
|---|---|---|
| Database lock | Lock after data review sign-off; locked area read-only to all programmers | `stage02`: read-only files, SHA-256 manifest, relock under the same label refused |
| Tamper evidence | Checksums or a validated repository; audit of every change | Every later stage recomputes the hashes and stops on any change |
| Folder structure | Separate areas for raw, locked, analysis datasets, production outputs and QC outputs, each with its own permissions | `data/rawStudyDomains`, `data/lockedDatabase`, `data/analysisDatasets`, `outputs/production`, `outputs/qc` |
| Access | Production and QC programmers have write access only to their own areas | Enforced by convention and by the independence check |
| Version control | Every program under version control; production runs only from tagged versions | Git; parameters, code lists and TFL shells live in `config/` so changes are visible |
| Audit trail (21 CFR Part 11) | Who changed what and when, with reasons, for any electronic record used in a submission | Discrepancy log is append-only; run log records every step, time and exit status; lock manifest records lock time and versions |
| Electronic signatures | Validated system with unique credentials | `signOffLog.csv` has empty signatory fields; signatures belong in the validated system, not in a CSV |
| Environment | Validated, documented R and Python versions | `sessionInfo()` in the knitted QC log; package lists in the README and `requirements.txt` |
| Release gate | Outputs go to medical writing only after QC sign-off | `stage05` refuses to build the CSR draft unless every TFL has QC PASSED |

Part 11 compliance is a property of the validated system and procedures in which programs run. This repository shows the program-level controls that support it; it is not itself a validated system.
