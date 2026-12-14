"""analyzeApprovalTimelines.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 04. Benchmarks time from submission to approval by review pathway,
    expedited designation, orphan status and therapeutic area, with pending
    applications censored at the data cutoff, and fits a Cox model for the
    approval rate.

Expected inputs
    approvalsSourceFile in config/studyParameters.json

Expected outputs
    data/analysisResults/approvalBenchmarks.csv
    data/analysisResults/approvalRateModel.csv
    data/analysisResults/approvalCurves.csv

How to run (from the repository home folder)
    python stage04_approvalTimelines/analyzeApprovalTimelines.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import pandas as pd
from lifelines import KaplanMeierFitter

from regulatoryIntelligence.approvalAndTrialAnalysis import approval_hazard_model, approval_summary_by, approval_time_data
from regulatoryIntelligence.projectSetup import finish_stage, initialize_stage, write_table
from regulatoryIntelligence.publicFileLoaders import load_approval_records

STAGE = "Stage 04 approval timelines"
parameters = initialize_stage(STAGE)
data = approval_time_data(load_approval_records(parameters["approvalsSourceFile"]), parameters["approvalDataCutoff"])
rows = (approval_summary_by(data, "priorityReview", {1: "Priority review", 0: "Standard review"})
        + approval_summary_by(data, "breakthroughTherapy", {1: "Breakthrough therapy", 0: "No breakthrough designation"})
        + approval_summary_by(data, "orphanDesignation", {1: "Orphan designation", 0: "No orphan designation"})
        + approval_summary_by(data, "therapeuticArea", {"neurology": "Neurology", "oncology": "Oncology", "other": "Other areas"}))
curves = []
for pathway, subset in data.groupby("pathway"):
    curve = KaplanMeierFitter().fit(subset["monthsToApproval"], subset["approved"]).survival_function_.reset_index()
    curve.columns = ["months", "notYetApproved"]
    curves.append(curve.assign(pathway=pathway))

write_table(pd.DataFrame(rows), "results", "approvalBenchmarks.csv")
write_table(approval_hazard_model(data), "results", "approvalRateModel.csv")
write_table(pd.concat(curves), "results", "approvalCurves.csv")
print(pd.DataFrame(rows).round(2).to_string(index=False))
print(approval_hazard_model(data).round(3).to_string(index=False))
finish_stage(STAGE)
