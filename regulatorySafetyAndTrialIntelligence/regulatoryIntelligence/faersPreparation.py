"""faersPreparation.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Prepares spontaneous adverse event reports for disproportionality analysis.
        deduplicate_cases()      keeps one report per case: the highest
                                 caseversion, and the latest FDA receipt date
                                 among equal versions. Follow-up reports
                                 otherwise count the same case two or more times.
        standardize_drug_name()  upper-cases, strips strength and formulation
                                 text and punctuation, and prefers the active
                                 ingredient field when it is filled.
        build_analysis_tables()  case table, primary-suspect product per case,
                                 and preferred terms per case.

Expected inputs
    FAERS-style tables from publicFileLoaders.load_faers_quarters().

Expected outputs
    DataFrames returned to stage 02.

How to run
    Not run directly.
"""

import re

import numpy as np
import pandas as pd

STRENGTH_PATTERN = re.compile(r"\(.*?\)|\b\d+(\.\d+)?\s*(MG|MCG|G|ML|UNITS?)\b|[^A-Z0-9 ]")


def standardize_drug_name(name):
    if not isinstance(name, str):
        return ""
    cleaned = STRENGTH_PATTERN.sub(" ", name.upper())
    return re.sub(r"\s+", " ", cleaned).strip()


def deduplicate_cases(demo):
    demo = demo.copy()
    demo["caseversion"] = pd.to_numeric(demo["caseversion"], errors="coerce").fillna(1)
    demo["fda_dt"] = pd.to_datetime(demo["fda_dt"], format="%Y%m%d", errors="coerce")
    demo = demo.sort_values(["caseid", "caseversion", "fda_dt", "primaryid"])
    return demo.drop_duplicates("caseid", keep="last")


def build_analysis_tables(faers):
    raw_reports = len(faers["DEMO"])
    cases = deduplicate_cases(faers["DEMO"])
    kept = set(cases["primaryid"])
    drugs = faers["DRUG"][faers["DRUG"]["primaryid"].isin(kept)].copy()
    drugs["product"] = np.where(drugs["prod_ai"].fillna("").str.strip() != "", drugs["prod_ai"].map(standardize_drug_name),
                                drugs["drugname"].map(standardize_drug_name))
    suspects = drugs[drugs["role_cod"] == "PS"][["primaryid", "product"]].drop_duplicates()
    reactions = faers["REAC"][faers["REAC"]["primaryid"].isin(kept)][["primaryid", "pt"]].drop_duplicates()
    serious = faers["OUTC"][faers["OUTC"]["primaryid"].isin(kept) & faers["OUTC"]["outc_cod"].isin(["DE", "LT", "HO", "DS", "CA", "RI"])]
    cases = cases.assign(serious=cases["primaryid"].isin(serious["primaryid"]).astype(int))
    cases["quarter"] = cases["fda_dt"].dt.year.astype(str) + "Q" + cases["fda_dt"].dt.quarter.astype(str)
    summary = pd.DataFrame([{"step": "Reports in source files", "count": raw_reports},
                            {"step": "Unique cases after keeping the latest version", "count": len(cases)},
                            {"step": "Follow-up versions removed", "count": raw_reports - len(cases)},
                            {"step": "Cases with a primary suspect drug", "count": suspects["primaryid"].nunique()}])
    return cases[["primaryid", "caseid", "caseversion", "fda_dt", "quarter", "age", "sex", "serious"]], suspects, reactions, summary
