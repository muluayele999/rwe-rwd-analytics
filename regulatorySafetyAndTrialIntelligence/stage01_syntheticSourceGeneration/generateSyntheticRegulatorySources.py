"""generateSyntheticRegulatorySources.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 01. Writes synthetic FAERS-style quarterly extracts, AACT-style trial
    registry files and approval records in their public file formats. Skip this
    stage when running on downloaded public files (see docs/dataSourceGuide.md).

Expected inputs
    config/studyParameters.json, config/productCatalog.csv, config/seededSignals.csv

Expected outputs
    data/rawPublicStyle/faers/DEMOyyQq.txt, DRUGyyQq.txt, REACyyQq.txt, OUTCyyQq.txt for each quarter
    data/rawPublicStyle/aact/studies.txt, conditions.txt, interventions.txt, sponsors.txt, facilities.txt
    data/rawPublicStyle/approvals/approvalRecords.csv
    outputs/logs/stage01_rowCounts.csv

How to run (from the repository home folder)
    python stage01_syntheticSourceGeneration/generateSyntheticRegulatorySources.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import numpy as np
import pandas as pd

from regulatoryIntelligence.projectSetup import finish_stage, initialize_stage, read_product_catalog, read_seeded_signals, write_table
from regulatoryIntelligence.syntheticSourceSimulation import simulate_approvals, simulate_faers, simulate_trials

STAGE = "Stage 01 synthetic public-style sources"
parameters = initialize_stage(STAGE)
rng = np.random.default_rng(parameters["randomSeed"])
catalog = read_product_catalog()
counts = []

faers_folder = parameters["faersSourceFolder"]
os.makedirs(faers_folder, exist_ok=True)
for quarter, tables in simulate_faers(parameters, catalog, read_seeded_signals(), rng).items():
    suffix = quarter[2:4] + quarter[4:]
    for name, frame in tables.items():
        frame.to_csv(os.path.join(faers_folder, f"{name}{suffix}.txt"), sep="$", index=False)
        counts.append({"source": "FAERS-style", "table": f"{name}{suffix}", "rows": len(frame)})

aact_folder = parameters["aactSourceFolder"]
os.makedirs(aact_folder, exist_ok=True)
for name, frame in simulate_trials(parameters, rng).items():
    frame.to_csv(os.path.join(aact_folder, f"{name}.txt"), sep="|", index=False)
    counts.append({"source": "AACT-style", "table": name, "rows": len(frame)})

approvals = simulate_approvals(parameters, catalog, rng)
os.makedirs(os.path.dirname(parameters["approvalsSourceFile"]), exist_ok=True)
approvals.to_csv(parameters["approvalsSourceFile"], index=False)
counts.append({"source": "Approval records", "table": "approvalRecords", "rows": len(approvals)})

counts = pd.DataFrame(counts)
write_table(counts, "logs", "stage01_rowCounts.csv")
print(counts.groupby("source")["rows"].sum().to_string())
finish_stage(STAGE)
