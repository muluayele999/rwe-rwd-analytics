"""buildNewUserActiveComparatorCohorts.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 03. Builds the COPD and lupus new-user, active-comparator cohorts with
    baseline covariates and one-year outcomes, the attrition table, and the
    baseline code table used by the high-dimensional propensity score.

Expected inputs
    data/rawClaimsAndNotes/persons.csv, enrollment.csv, medicalClaims.csv,
        pharmacyClaims.csv, labResults.csv
    data/nlpDerived/noteLevelSmokingStatus.csv from stage 02
    config/codeLists.csv

Expected outputs
    data/analysisCohorts/copdCohort.csv
    data/analysisCohorts/lupusCohort.csv
    data/analysisCohorts/copdHighDimensionalCandidates.csv
    data/analysisResults/attrition.csv

How to run (from the repository home folder)
    python stage03_cohortConstruction/buildNewUserActiveComparatorCohorts.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import pandas as pd

from comparativeEffectiveness.cohortConstruction import build_copd_cohort, build_lupus_cohort, high_dimensional_candidates
from comparativeEffectiveness.projectSetup import codes_for, finish_stage, initialize_stage, read_table, write_table

STAGE = "Stage 03 cohort construction"
parameters, code_lists = initialize_stage(STAGE)
tables = {
    "persons": read_table("raw", "persons.csv", ["deathDate"]),
    "enrollment": read_table("raw", "enrollment.csv", ["enrollmentStart", "enrollmentEnd"]),
    "medical": read_table("raw", "medicalClaims.csv", ["serviceDate"]),
    "pharmacy": read_table("raw", "pharmacyClaims.csv", ["fillDate"]),
    "labs": read_table("raw", "labResults.csv", ["resultDate"]),
}
for column in ["diagnosisCode1", "diagnosisCode2", "procedureCode"]:
    tables["medical"][column] = tables["medical"][column].fillna("").astype(str)
notes = read_table("nlp", "noteLevelSmokingStatus.csv", ["noteDate"])


def lookup(concept):
    return codes_for(code_lists, concept)


copd, copd_attrition = build_copd_cohort(tables, notes, lookup, parameters)
lupus, lupus_attrition = build_lupus_cohort(tables, lookup, parameters)
candidates = high_dimensional_candidates(tables["medical"], tables["pharmacy"], copd, parameters)

write_table(copd, "cohorts", "copdCohort.csv")
write_table(lupus, "cohorts", "lupusCohort.csv")
write_table(candidates, "cohorts", "copdHighDimensionalCandidates.csv")
attrition = pd.concat([copd_attrition, lupus_attrition])
write_table(attrition, "results", "attrition.csv")
print(attrition.to_string(index=False))
print(copd.groupby("treatment")[["exacerbationEvent", "negativeControlEvent"]].agg(["count", "sum"]).to_string())
print(pd.crosstab(copd["smokingClaims"], copd["smokingNlp"]).to_string())
print(lupus.groupby(["treatment", "route"])[["severeFlareEvent", "discontinued"]].agg(["count", "sum"]).to_string())
finish_stage(STAGE)
