# Analysis Dataset Specifications

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

ADaM-style datasets derived by `stage03_analysisDatasets/deriveAnalysisDatasets.R`. Production and QC programmers both work from this page.

## Source domains (locked)

| Domain | Key | Content |
|---|---|---|
| DM | USUBJID | STUDYID, SITEID, AGE, SEX, ARMCD (IO, PBO, SURV, SCRNFAIL), ARM, RFSTDTC (randomization or enrollment), DTHDTC, DTHFL, STRATUM |
| SC | USUBJID, SCTESTCD | STAGE, HISTOL, PDL1, SMOKSTAT |
| DS | USUBJID, DSDECOD | SCREENED, SCREEN FAILURE, RANDOMIZED, ENROLLED: SURVEILLANCE COHORT, DEATH, LOST TO FOLLOW-UP, ONGOING AT DATA CUTOFF |
| LB | USUBJID, LBTESTCD, VISITNUM | CTDNAINV and CTDNACMP at POST-SURGERY LANDMARK; CTDNAINV at SURVEILLANCE MONTH n. LBORRES POSITIVE, NEGATIVE or NOT EVALUABLE; LBSTRESN mean tumor molecules per mL |
| RS | USUBJID, VISIT | RSORRES RECURRENCE or NO RECURRENCE at each scan |

## ADSL (one record per subject)

| Variable | Derivation |
|---|---|
| STAGE, HISTOL, PDL1, SMOKSTAT | SC.SCORRES transposed by SCTESTCD |
| STAGEGR | "Stage II" if STAGE = II, else "Stage III" |
| PDL1GR | "PD-L1 <1%" if PDL1 = <1%, else "PD-L1 >=1%" |
| INVLAND, CMPLAND | LB.LBORRES at POST-SURGERY LANDMARK for CTDNAINV and CTDNACMP |
| MTMLAND | LB.LBSTRESN for CTDNAINV at landmark |
| LANDDT | LB.LBDTC for CTDNAINV at landmark |
| COHORT | RANDOMIZED if ARMCD in (IO, PBO); SURVEILLANCE if ARMCD = SURV; else SCREEN FAILURE |
| TRT01P, TRT01PN | ARM and 1 (IO) or 2 (PBO) for randomized patients |
| STARTDT | DM.RFSTDTC |
| DTHDT | DM.DTHDTC |
| EOSSTT, EOSDT | DS record with DSDECOD in DEATH, LOST TO FOLLOW-UP, ONGOING AT DATA CUTOFF |
| LSTALVDT | DTHDT if present; otherwise the latest of all RS dates, LB dates and non-death DS dates |
| ITTFL, SURVFL, CONCFL, CLINPFL | See SAP section 4 |
| CUTDT | Data cutoff from the study parameters |

## ADTTE (one record per subject per parameter; enrolled subjects only)

| Variable | DFS | OS |
|---|---|---|
| STARTDT | ADSL.STARTDT | ADSL.STARTDT |
| Event date | Earlier of first RS RECURRENCE date and DTHDT | DTHDT |
| CNSR | 0 if event date present, else 1 | 0 if DTHDT present, else 1 |
| ADT | Event date; if censored, the last RS NO RECURRENCE date; if none, STARTDT | DTHDT; if censored, LSTALVDT |
| EVNTDESC | RECURRENCE when the recurrence date equals the event date, else DEATH WITHOUT RECURRENCE | DEATH |
| CNSDTDSC | LAST DISEASE ASSESSMENT or NO POST-BASELINE ASSESSMENT | LAST KNOWN ALIVE |
| AVAL | (ADT minus STARTDT plus 1) / 30.4375 | same |

ADSL variables carried: COHORT, ARMCD, TRT01P, TRT01PN, STRATUM, STAGEGR, PDL1GR, HISTOL, ITTFL, SURVFL, CLINPFL, INVLAND.

## ADMRD (one record per ctDNA test)

| Variable | Derivation |
|---|---|
| PARAMCD | LB.LBTESTCD |
| AVISIT, AVISITN | LB.VISIT, LB.VISITNUM |
| ADT | LB.LBDTC |
| AVALC, AVAL | LB.LBORRES, LB.LBSTRESN |
| ADY | ADT minus STARTDT plus 1 when on or after STARTDT; ADT minus STARTDT before it |
| LANDFL | Y for the POST-SURGERY LANDMARK visit |
