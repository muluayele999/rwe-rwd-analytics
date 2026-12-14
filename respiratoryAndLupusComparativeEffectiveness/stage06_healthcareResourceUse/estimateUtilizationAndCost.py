"""estimateUtilizationAndCost.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 06. Healthcare resource use and cost (SAP section 8), unadjusted and
    with the primary IPTW weights:
        COPD triple against LAMA/LABA   annual exacerbation rate (negative binomial),
                                        exacerbation-related cost and all-cause
                                        medical cost per patient-year (two-part model)
        Lupus biologic against conventional   inpatient cost and all-cause medical
                                        cost per patient-year (two-part model),
                                        excluding the biologic infusion claims
    Cost differences carry percentile bootstrap 95% intervals.

Expected inputs
    data/analysisCohorts/copdTripleVsLamaLaba.csv, lupusBiologicVsConventional.csv from stage 04

Expected outputs
    data/analysisResults/eventRates.csv
    data/analysisResults/annualCosts.csv

How to run (from the repository home folder)
    python stage06_healthcareResourceUse/estimateUtilizationAndCost.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import pandas as pd

from comparativeEffectiveness.costModels import bootstrap_cost_difference, two_part_annual_cost, weighted_rate_ratio
from comparativeEffectiveness.projectSetup import finish_stage, initialize_stage, read_table, write_table

STAGE = "Stage 06 healthcare resource use and cost"
parameters, _ = initialize_stage(STAGE)
replicates = parameters["bootstrapReplicates"]
copd = read_table("cohorts", "copdTripleVsLamaLaba.csv")
lupus = read_table("cohorts", "lupusBiologicVsConventional.csv")

rate_rows = []
for weight_column, label in [(None, "Unadjusted"), ("iptw_logisticNotesSmoking", "IPTW (primary)")]:
    for count_column, outcome in [("exacerbationCount", "Moderate or severe exacerbations"),
                                  ("severeExacerbationCount", "Severe exacerbations")]:
        rate_rows.append({"comparison": "copdTripleVsLamaLaba", "outcome": outcome, "analysis": label,
                          **weighted_rate_ratio(copd, count_column, weight_column)})

cost_rows = []
for frame, comparison, weight_primary, costs in [
        (copd, "copdTripleVsLamaLaba", "iptw_logisticNotesSmoking",
         [("exacerbationRelatedCost", "Exacerbation-related cost"), ("allCauseMedicalCost", "All-cause medical cost")]),
        (lupus, "lupusBiologicVsConventional", "iptw_logistic",
         [("inpatientCost", "Inpatient cost"), ("allCauseMedicalCost", "All-cause medical cost, excluding biologic infusions")])]:
    for weight_column, label in [(None, "Unadjusted"), (weight_primary, "IPTW (primary)")]:
        for cost_column, outcome in costs:
            treated, comparator = two_part_annual_cost(frame, cost_column, weight_column)
            lower, upper = bootstrap_cost_difference(frame, cost_column, weight_column, replicates, parameters["randomSeed"])
            cost_rows.append({"comparison": comparison, "outcome": outcome, "analysis": label,
                              "annualCostTreated": treated, "annualCostComparator": comparator,
                              "difference": treated - comparator, "differenceLower": lower, "differenceUpper": upper})

write_table(pd.DataFrame(rate_rows), "results", "eventRates.csv")
write_table(pd.DataFrame(cost_rows), "results", "annualCosts.csv")
pd.set_option("display.width", 220)
print(pd.DataFrame(rate_rows).round(3).to_string(index=False))
print(pd.DataFrame(cost_rows).round(0).to_string(index=False))
finish_stage(STAGE)
