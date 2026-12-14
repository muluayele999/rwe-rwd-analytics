# Data Source Guide

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

The loaders in `regulatoryIntelligence/publicFileLoaders.py` read the public file formats. The synthetic files follow the same formats, so moving to real data only means pointing the configuration at downloaded files.

## FAERS quarterly data extracts

- **Where:** the FDA Adverse Event Reporting System quarterly data extract page (ASCII format).
- **What to download:** one zip per quarter. Each contains `DEMOyyQq.txt`, `DRUGyyQq.txt`, `REACyyQq.txt`, `OUTCyyQq.txt` and other tables, dollar-sign delimited with a header row.
- **Setup:** unzip each quarter into one folder (subfolders are fine; the loader searches recursively) and set `faersSourceFolder` in `config/studyParameters.json` to that folder. Set `faersQuarters` to the quarters you downloaded.
- **Columns used:** DEMO: primaryid, caseid, caseversion, fda_dt, event_dt, age, age_cod, sex, occr_country. DRUG: primaryid, caseid, drug_seq, role_cod, drugname, prod_ai. REAC: primaryid, caseid, pt. OUTC: primaryid, caseid, outc_cod.
- **Before analysis:** update `config/productCatalog.csv` with the active ingredients you want to profile, in the standardized form produced by `standardize_drug_name()`. Real data also benefit from deleted-case files and a fuller drug name dictionary; both are outside this repository's scope.

## AACT (ClinicalTrials.gov database)

- **Where:** the AACT database site of the Clinical Trials Transformation Initiative, which publishes daily flat-file exports of ClinicalTrials.gov.
- **What to download:** the pipe-delimited flat files export.
- **Setup:** place `studies.txt`, `conditions.txt`, `interventions.txt`, `sponsors.txt` and `facilities.txt` in one folder and set `aactSourceFolder`. Filter conditions to your therapeutic area in `describeTrialLandscape.py` or upstream.
- **Notes:** phase labels appear as `PHASE2` in current exports and `Phase 2` in older ones; both are normalized.

## Approval records

There is no single public file with submission dates, actions and designations together. Assemble one CSV with these columns from public approval announcements, approval letters and review documents:

| Column | Content |
|---|---|
| applicationNumber | Application identifier |
| therapeuticArea | neurology, oncology or other |
| sponsorClass | large pharma, mid-size biotech or small biotech |
| submissionReceivedDate | Date the application was received (YYYY-MM-DD) |
| approvalDate | Approval date, blank if pending |
| priorityReview, orphanDesignation, breakthroughTherapy, acceleratedApproval | 1 or 0 |
| reviewCycles, completeResponseLetters | Integers, blank if pending |

Set `approvalsSourceFile` to its path and set `approvalDataCutoff` to the date the table was last updated.
