"""describeTrialLandscape.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 05. Describes the registered neurology and oncology trial landscape:
    counts by condition, phase and sponsor class; competitive density of
    recruiting industry phase 2 and 3 trials; termination share; and, for
    completed trials, sites, duration and enrollment per site per month.

Expected inputs
    AACT-style files under aactSourceFolder in config/studyParameters.json

Expected outputs
    data/analysisResults/trialCounts.csv
    data/analysisResults/trialCompetitiveDensity.csv
    data/analysisResults/trialPerformance.csv
    data/analysisResults/completedTrials.csv

How to run (from the repository home folder)
    python stage05_trialLandscape/describeTrialLandscape.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

from regulatoryIntelligence.approvalAndTrialAnalysis import trial_landscape
from regulatoryIntelligence.projectSetup import finish_stage, initialize_stage, write_table
from regulatoryIntelligence.publicFileLoaders import load_aact_tables

STAGE = "Stage 05 trial landscape"
parameters = initialize_stage(STAGE)
counts, density, performance, completed = trial_landscape(load_aact_tables(parameters["aactSourceFolder"]),
                                                          parameters["trialLandscapeStartYear"])
write_table(counts, "results", "trialCounts.csv")
write_table(density, "results", "trialCompetitiveDensity.csv")
write_table(performance, "results", "trialPerformance.csv")
write_table(completed[["nct_id", "condition", "phase", "agency_class", "sites", "durationMonths", "enrollment",
                       "enrollmentPerSitePerMonth"]], "results", "completedTrials.csv")
print(density.round(3).to_string(index=False))
print(performance[performance["phase"] == "PHASE3"].round(2).to_string(index=False))
finish_stage(STAGE)
