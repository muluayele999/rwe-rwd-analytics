"""publicFileLoaders.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Reads the public file formats, so the pipeline runs unchanged on the
    synthetic files in data/rawPublicStyle/ or on files downloaded from the
    public sites.
        load_faers_quarters()   FAERS quarterly ASCII extracts: DEMOyyQq.txt,
                                DRUGyyQq.txt, REACyyQq.txt, OUTCyyQq.txt,
                                dollar-sign delimited with a header row.
                                Columns are matched by name, case-insensitive,
                                so extra columns in the full public files are
                                ignored.
        load_aact_tables()      AACT pipe-delimited flat files: studies.txt,
                                conditions.txt, interventions.txt, sponsors.txt,
                                facilities.txt. Phase labels in either the
                                current (PHASE2) or the older (Phase 2) style
                                are normalized.
        load_approval_records() CSV of approval records with the columns listed
                                in docs/dataSourceGuide.md.

Expected inputs
    Folder paths from config/studyParameters.json.

Expected outputs
    DataFrames returned to stages 02, 04 and 05.

How to run
    Not run directly.
"""

import glob
import os
import re

import pandas as pd

FAERS_COLUMNS = {
    "DEMO": ["primaryid", "caseid", "caseversion", "fda_dt", "event_dt", "age", "age_cod", "sex", "occr_country"],
    "DRUG": ["primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai"],
    "REAC": ["primaryid", "caseid", "pt"],
    "OUTC": ["primaryid", "caseid", "outc_cod"],
}


def _read_dollar_file(path, wanted):
    frame = pd.read_csv(path, sep="$", dtype=str, encoding="latin-1", quoting=3, on_bad_lines="skip")
    frame.columns = [column.strip().lower() for column in frame.columns]
    missing = [column for column in wanted if column not in frame.columns]
    if missing:
        raise ValueError(f"{path} is missing columns {missing}")
    return frame[wanted]


def load_faers_quarters(folder):
    tables = {name: [] for name in FAERS_COLUMNS}
    for name, wanted in FAERS_COLUMNS.items():
        paths = sorted(p for p in glob.glob(os.path.join(folder, "**", "*.txt"), recursive=True)
                       if re.match(rf"{name}\d{{2}}Q[1-4]\.txt$", os.path.basename(p), re.I))
        if not paths:
            raise FileNotFoundError(f"No {name}yyQq.txt files found under {folder}")
        for path in paths:
            frame = _read_dollar_file(path, wanted)
            frame["sourceQuarter"] = "20" + re.search(r"(\d{2}Q[1-4])", os.path.basename(path), re.I).group(1).upper()
            tables[name].append(frame)
    return {name: pd.concat(frames, ignore_index=True) for name, frames in tables.items()}


def normalize_phase(value):
    if not isinstance(value, str) or not value.strip():
        return "NA"
    text = value.upper().replace(" ", "").replace("EARLY_PHASE1", "PHASE1")
    return text.replace("PHASE1|PHASE2", "PHASE1/PHASE2").replace("PHASE2|PHASE3", "PHASE2/PHASE3")


def load_aact_tables(folder):
    tables = {}
    for name in ["studies", "conditions", "interventions", "sponsors", "facilities"]:
        tables[name] = pd.read_csv(os.path.join(folder, f"{name}.txt"), sep="|", dtype=str, keep_default_na=False, na_values=[""])
    tables["studies"]["phase"] = tables["studies"]["phase"].map(normalize_phase)
    for column in ["start_date", "primary_completion_date"]:
        tables["studies"][column] = pd.to_datetime(tables["studies"][column], errors="coerce")
    tables["studies"]["enrollment"] = pd.to_numeric(tables["studies"]["enrollment"], errors="coerce")
    return tables


def load_approval_records(path):
    return pd.read_csv(path, parse_dates=["submissionReceivedDate", "approvalDate"])
