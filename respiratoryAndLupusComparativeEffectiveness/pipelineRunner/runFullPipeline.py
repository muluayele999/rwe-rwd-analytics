"""runFullPipeline.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Runs the unit tests and stages 01 to 07 in order, each in its own Python
    process, stops at the first failure, and records each step in
    outputs/logs/pipelineRunLog.csv.

Expected inputs
    The repository as delivered and the packages in requirements.txt.

Expected outputs
    Everything listed in the README under "Outputs", plus outputs/logs/pipelineRunLog.csv.

How to run (from the repository home folder)
    python pipelineRunner/runFullPipeline.py
"""

import csv
import os
import subprocess
import sys
import time
from datetime import datetime

if not os.path.exists("config/studyParameters.json"):
    sys.exit("Run from the repository home folder (the folder that holds README.md and config/).")

STEPS = [
    [sys.executable, "-m", "pytest", "-q", "tests"],
    [sys.executable, "stage01_syntheticDataGeneration/generateSyntheticClaimsAndNotes.py"],
    [sys.executable, "stage02_nlpPhenotyping/extractSmokingStatusFromNotes.py"],
    [sys.executable, "stage03_cohortConstruction/buildNewUserActiveComparatorCohorts.py"],
    [sys.executable, "stage04_propensityScores/estimatePropensityScoresAndBalance.py"],
    [sys.executable, "stage05_outcomeAnalysis/estimateComparativeEffectiveness.py"],
    [sys.executable, "stage06_healthcareResourceUse/estimateUtilizationAndCost.py"],
    [sys.executable, "stage07_reportingOutputs/produceTablesFiguresAndReport.py"],
]
os.makedirs("outputs/logs", exist_ok=True)
log = []
for step in STEPS:
    label = " ".join(step[1:]) if step[1] != "-m" else "pytest tests"
    print(f"==> Running {label}", flush=True)
    started = time.time()
    status = subprocess.call(step, env={**os.environ, "PYTHONPATH": os.getcwd()})
    log.append({"step": label, "startedAt": datetime.fromtimestamp(started).strftime("%Y-%m-%d %H:%M:%S"),
                "elapsedSeconds": round(time.time() - started, 1), "exitStatus": status})
    with open("outputs/logs/pipelineRunLog.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(log[0].keys()))
        writer.writeheader()
        writer.writerows(log)
    if status != 0:
        sys.exit(f"Pipeline stopped: {label} exited with status {status}.")
print(f"Pipeline finished in {sum(entry['elapsedSeconds'] for entry in log):.1f} seconds. "
      "Report: outputs/report/comparativeEffectivenessReport.docx")
