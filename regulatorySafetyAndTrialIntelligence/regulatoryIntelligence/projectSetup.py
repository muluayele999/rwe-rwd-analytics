"""projectSetup.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Shared setup for every stage: checks the working folder, reads parameters
    and the product catalog, defines folders, and logs stage start and finish.

Expected inputs
    config/studyParameters.json, config/productCatalog.csv, config/seededSignals.csv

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
    "prepared": "data/prepared",
    "results": "data/analysisResults",
    "tables": "outputs/tables",
    "figures": "outputs/figures",
    "brief": "outputs/brief",
    "logs": "outputs/logs",
}


def initialize_stage(stage_name):
    if not os.path.exists("config/studyParameters.json"):
        sys.exit("Run this script from the repository home folder (the folder that holds README.md and config/).")
    for folder in FOLDERS.values():
        os.makedirs(folder, exist_ok=True)
    with open("config/studyParameters.json") as handle:
        parameters = json.load(handle)
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {stage_name} started", flush=True)
    return parameters


def finish_stage(stage_name):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {stage_name} finished", flush=True)


def read_product_catalog():
    return pd.read_csv("config/productCatalog.csv")


def read_seeded_signals():
    return pd.read_csv("config/seededSignals.csv")


def write_table(frame, folder_key, file_name):
    path = os.path.join(FOLDERS[folder_key], file_name)
    frame.to_csv(path, index=False)
    return path


def read_table(folder_key, file_name, date_columns=()):
    frame = pd.read_csv(os.path.join(FOLDERS[folder_key], file_name), low_memory=False)
    for column in date_columns:
        frame[column] = pd.to_datetime(frame[column])
    return frame
