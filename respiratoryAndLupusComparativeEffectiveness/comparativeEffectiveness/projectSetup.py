"""projectSetup.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Shared setup for every stage script: checks that the script runs from the
    repository home folder, reads the study parameters and code lists, defines
    the folder layout, and provides small helpers for reading and writing tables
    and logging stage start and finish.

Expected inputs
    config/studyParameters.json   dates, windows, thresholds, simulation settings
    config/codeLists.csv          diagnosis, procedure and drug-class code lists

Expected outputs
    No files. Creates the data/ and outputs/ folders on first use.

How to run
    Not run directly. Imported by the stage scripts.
"""

import json
import os
import sys
from datetime import datetime

import pandas as pd

FOLDERS = {
    "raw": "data/rawClaimsAndNotes",
    "nlp": "data/nlpDerived",
    "cohorts": "data/analysisCohorts",
    "results": "data/analysisResults",
    "tables": "outputs/tables",
    "figures": "outputs/figures",
    "report": "outputs/report",
    "logs": "outputs/logs",
}


def require_repository_home():
    if not os.path.exists("config/studyParameters.json"):
        sys.exit("Run this script from the repository home folder (the folder that holds README.md and config/).")


def read_parameters():
    with open("config/studyParameters.json") as handle:
        parameters = json.load(handle)
    for key in ["dataStartDate", "dataEndDate"]:
        parameters[key] = pd.Timestamp(parameters[key])
    return parameters


def read_code_lists():
    return pd.read_csv("config/codeLists.csv", dtype=str)


def codes_for(code_lists, concept):
    return set(code_lists.loc[code_lists["concept"] == concept, "code"])


def initialize_stage(stage_name):
    require_repository_home()
    for folder in FOLDERS.values():
        os.makedirs(folder, exist_ok=True)
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {stage_name} started", flush=True)
    return read_parameters(), read_code_lists()


def finish_stage(stage_name):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {stage_name} finished", flush=True)


def write_table(frame, folder_key, file_name):
    path = os.path.join(FOLDERS[folder_key], file_name)
    frame.to_csv(path, index=False)
    return path


def read_table(folder_key, file_name, date_columns=()):
    frame = pd.read_csv(os.path.join(FOLDERS[folder_key], file_name), low_memory=False)
    for column in date_columns:
        if column in frame.columns:
            frame[column] = pd.to_datetime(frame[column])
    return frame


TREATMENT_LABELS = {
    "TRIPLE_SINGLE_INHALER": "Single-inhaler triple therapy",
    "ICS_LABA": "ICS/LABA",
    "LAMA_LABA": "LAMA/LABA",
    "BIOLOGIC": "Anti-BLyS biologic",
    "CONVENTIONAL": "Conventional immunosuppressant",
}
