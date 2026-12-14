# Data Source Profiles

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

This repository runs on three synthetic sources built in the layouts of widely used US claims products. This page records what each synthetic source imitates, how the adapter handles it, and the limitations of the real data type that an analyst has to plan for. Vendor products change their contents and terms. Confirm details against the current data dictionary and license before any study.

## Synthetic sources in this repository

### MarketScan-style commercial closed claims

| Feature | In the synthetic layout | Adapter handling |
|---|---|---|
| Population | Ages 0 to 64, employer-sponsored | None needed |
| Enrollment | `enrollment_detail` spans | Merged when gaps are 45 days or less. A monthly enrollment table would be collapsed first with `collapseMonthlyEnrollmentToSpans()` |
| Birth date | Birth year only (`DOBYR`) | Imputed to 1 July |
| Sex | 1 or 2 | Mapped to M and F |
| Diagnoses | Undotted ICD-10-CM in `DX1` to `DX3` | Normalized and validated |
| Clinic-administered drugs | HCPCS on outpatient claims (`PROC1`) | Mapped to therapy class through the crosswalk |
| Death | Not present | Survival not estimated here |
| Labs | Not present | Not used for validation |

### Optum-style closed claims with labs

| Feature | In the synthetic layout | Adapter handling |
|---|---|---|
| Population | Ages 0 to 89 | None needed |
| Enrollment | `ELIGEFF` and `ELIGEND` spans | Merged as above |
| Death | `DOD` as YYYYMM | Imputed to day 15. Claims up to 16 days after that date are kept |
| Setting | Place of service; 21 is inpatient | Mapped to inpatient or outpatient |
| Labs | `lab_results` with genetic test results | Used for case-definition PPV |

### Komodo-style open claims

| Feature | In the synthetic layout | Adapter handling |
|---|---|---|
| Enrollment | None | Observation inferred from first to last claim, broken by gaps over 365 days |
| Capture | About 70% of a person's claims reach the data | Missed claims look like gaps in care. Rates and adherence are biased in known directions |
| Diagnoses | Dotted ICD-10-CM, pipe-delimited in one field | Split, normalized and validated |
| Persons | Only persons with at least one claim appear | Denominators come from active persons only |

## What each real-world data type brings and lacks

### Employer-sponsored commercial claims (for example MarketScan Commercial)

- Strong for utilization, cost and treatment patterns in the under-65 insured population and their dependents.
- Persons leave the data when they change employer or plan, so long follow-up is uncommon.
- Death is not reliably captured, so survival needs linkage or another source.
- Lab results are limited to a subset, if available at all.
- Birth year rather than full birth date.

### Claims with linked labs or EHR (for example Optum Clinformatics or Optum claims linked to EHR)

- Lab results for part of the population allow validation of case definitions and biomarker-defined cohorts.
- Death information may be available at month level, with known gaps.
- Covers commercial and Medicare Advantage members of one insurer, so the population reflects that insurer's markets.

### Open claims networks (for example Komodo)

- Very broad reach, built from clearinghouse and payer claims, useful for rare diseases where every case counts.
- No enrollment for most persons, so person-time and denominators must be inferred, and absence of a claim does not mean absence of care.
- Capture varies by provider and over time, so trends can reflect data flow as well as disease.

### Medicare claims (CMS)

- Fee-for-service claims for people aged 65 and over and for younger people entitled through disability or end-stage renal disease, with Part D drug claims and death from the beneficiary summary file.
- Medicare Advantage encounters are handled separately from fee-for-service claims.
- CMS data use agreements prohibit publishing cells of 1 to 10. The suppression threshold of 11 in this repository follows that rule.

### EHR networks (for example Optum EHR, Truveta, TriNetX)

- Clinical detail claims do not carry: lab values, vital signs, problem lists and, in some networks, clinical notes.
- Care delivered outside the participating health systems is invisible, so there is no true enrollment denominator.
- Medication orders are not proof that a drug was dispensed.
- Federated networks may return aggregate results only, with patient-level extracts available under separate agreements.

## Choosing a source

| Question | Better choice | Reason |
|---|---|---|
| Incidence with defensible person-time | Closed claims | Enrollment gives person-time |
| Case-definition validation | Claims with labs, or EHR | Genetic or lab confirmation |
| Survival after diagnosis | Source with death capture, or a linked death file | Outcome must be observed |
| Counting every patient with an ultra-rare condition | Open claims | Reach, accepting denominator bias |
| Clinical severity, disease scales, notes | EHR or registry | Not in claims |
