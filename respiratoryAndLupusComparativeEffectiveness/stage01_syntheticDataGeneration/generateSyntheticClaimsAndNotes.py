"""generateSyntheticClaimsAndNotes.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 01. Simulates the closed-claims source with linked clinical notes for
    the COPD and lupus populations from a fixed seed, and draws the chart-review
    sample of notes whose smoking status was abstracted by a reviewer.

Expected inputs
    config/studyParameters.json

Expected outputs
    data/rawClaimsAndNotes/persons.csv, enrollment.csv, medicalClaims.csv,
        pharmacyClaims.csv, labResults.csv, clinicalNotes.csv
    data/rawClaimsAndNotes/chartReviewAbstraction.csv   reviewer smoking status for a random note sample
    data/rawClaimsAndNotes/simulationTruth.csv          latent variables, kept apart from the analysis
    outputs/logs/stage01_rowCounts.csv

How to run (from the repository home folder)
    python stage01_syntheticDataGeneration/generateSyntheticClaimsAndNotes.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import numpy as np
import pandas as pd

from comparativeEffectiveness.projectSetup import finish_stage, initialize_stage, write_table
from comparativeEffectiveness.syntheticDataSimulation import simulate_source

STAGE = "Stage 01 synthetic claims and notes"
parameters, _ = initialize_stage(STAGE)
rng = np.random.default_rng(parameters["randomSeed"])
tables = simulate_source(parameters, rng)

notes = tables["clinicalNotes"]
sample = notes.sample(n=min(parameters["chartReviewSampleNotes"], len(notes)), random_state=parameters["randomSeed"])
chart_review = sample[["noteId", "documentedSmokingStatus"]].rename(columns={"documentedSmokingStatus": "reviewerSmokingStatus"})
abstraction_errors = rng.random(len(chart_review)) < 0.02
chart_review.loc[abstraction_errors, "reviewerSmokingStatus"] = rng.choice(
    ["current", "former", "never", "unknown"], size=int(abstraction_errors.sum()))
tables["clinicalNotes"] = notes.drop(columns="documentedSmokingStatus")

row_counts = []
for name, frame in tables.items():
    write_table(frame, "raw", f"{name}.csv")
    row_counts.append({"table": name, "rows": len(frame)})
write_table(chart_review, "raw", "chartReviewAbstraction.csv")
row_counts.append({"table": "chartReviewAbstraction", "rows": len(chart_review)})
write_table(pd.DataFrame(row_counts), "logs", "stage01_rowCounts.csv")
print(pd.DataFrame(row_counts).to_string(index=False))
finish_stage(STAGE)
