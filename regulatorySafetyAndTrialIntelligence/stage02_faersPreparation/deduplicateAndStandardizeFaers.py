"""deduplicateAndStandardizeFaers.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 02. Loads every FAERS-style quarterly extract in the configured folder
    (synthetic or downloaded public files), keeps the latest version of each
    case, standardizes drug names and builds the analysis tables.

Expected inputs
    DEMOyyQq.txt, DRUGyyQq.txt, REACyyQq.txt, OUTCyyQq.txt under faersSourceFolder
    in config/studyParameters.json

Expected outputs
    data/prepared/faersCases.csv, faersPrimarySuspects.csv, faersReactions.csv
    data/analysisResults/faersPreparationSummary.csv

How to run (from the repository home folder)
    python stage02_faersPreparation/deduplicateAndStandardizeFaers.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

from regulatoryIntelligence.faersPreparation import build_analysis_tables
from regulatoryIntelligence.projectSetup import finish_stage, initialize_stage, write_table
from regulatoryIntelligence.publicFileLoaders import load_faers_quarters

STAGE = "Stage 02 FAERS preparation"
parameters = initialize_stage(STAGE)
cases, suspects, reactions, summary = build_analysis_tables(load_faers_quarters(parameters["faersSourceFolder"]))
write_table(cases, "prepared", "faersCases.csv")
write_table(suspects, "prepared", "faersPrimarySuspects.csv")
write_table(reactions, "prepared", "faersReactions.csv")
write_table(summary, "results", "faersPreparationSummary.csv")
print(summary.to_string(index=False))
print(suspects["product"].value_counts().head(10).to_string())
finish_stage(STAGE)
