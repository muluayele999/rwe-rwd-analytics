"""qcIndependentRerun.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Cross-language independent QC of the TFL numbers. Written in Python from the
    SAP and the specifications in docs/, reading only the locked SDTM-style
    domains and config/studyParameters.json. Shares no code with the R
    production programs or the R QC rerun.

    Statistics covered: all counts, medians and ranges, Kaplan-Meier survival rates
    and their log-log intervals, Kaplan-Meier medians, Cox hazard ratios with Wald
    intervals and p-values (Efron ties, stratified where the SAP stratifies),
    Wilson score intervals, Cohen's kappa and lead-time quantiles.
    Not covered, and left to the R QC rerun: Brookmeyer-Crowley intervals for the
    median and the stratified log-rank p-value, which lifelines does not provide
    with the same definitions; and listing L16.2.1, a text listing.

Expected inputs
    data/lockedDatabase/<lockLabel>/DM.csv, SC.csv, DS.csv, LB.csv, RS.csv
    config/studyParameters.json

Expected outputs
    outputs/qc/python/<tflId>.csv   same columns and keys as the production number files

How to run (from the repository home folder)
    python qc/python/qcIndependentRerun.py
"""

import json
import os
import sys

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from scipy.stats import norm
from statsmodels.stats.proportion import proportion_confint

if not os.path.exists("config/studyParameters.json"):
    sys.exit("Run from the repository home folder (the folder that holds README.md and config/).")

with open("config/studyParameters.json") as handle:
    settings = json.load(handle)
MONTH_DAYS = settings["monthLengthDays"]
LEVEL = settings["confidenceLevel"]
LOCK_FOLDER = os.path.join("data", "lockedDatabase", settings["lockLabel"])
OUTPUT_FOLDER = os.path.join("outputs", "qc", "python")
os.makedirs(OUTPUT_FOLDER, exist_ok=True)
for existing in os.listdir(OUTPUT_FOLDER):
    os.remove(os.path.join(OUTPUT_FOLDER, existing))


def read_domain(name):
    return pd.read_csv(os.path.join(LOCK_FOLDER, f"{name}.csv"), keep_default_na=False, na_values=[""])


def rows(tfl_id, row_key, column_keys, values):
    if isinstance(column_keys, str):
        column_keys = [column_keys] * len(values) if isinstance(values, list) else [column_keys]
    if not isinstance(values, (list, tuple, np.ndarray)):
        values = [values]
    if isinstance(row_key, str):
        row_key = [row_key] * len(values)
    return pd.DataFrame({"tflId": tfl_id, "rowKey": row_key, "columnKey": column_keys,
                         "value": [float(v) for v in values], "valueText": None})


def write(tfl_id, frames):
    pd.concat(frames, ignore_index=True).to_csv(os.path.join(OUTPUT_FOLDER, f"{tfl_id}.csv"), index=False)


def wilson(successes, trials):
    lower, upper = proportion_confint(successes, trials, alpha=1 - LEVEL, method="wilson")
    return [successes / trials, lower, upper]


dm, sc, ds, lb, rs = (read_domain(n) for n in ["DM", "SC", "DS", "LB", "RS"])
subjects = dm[["USUBJID", "AGE", "SEX", "ARMCD", "STRATUM", "RFSTDTC", "DTHDTC"]].copy()
subjects["start"] = pd.to_datetime(subjects["RFSTDTC"])
subjects["death"] = pd.to_datetime(subjects["DTHDTC"])
characteristics = sc.pivot(index="USUBJID", columns="SCTESTCD", values="SCORRES").reset_index()
subjects = subjects.merge(characteristics, on="USUBJID", how="left")
landmark = lb[lb["VISIT"] == "POST-SURGERY LANDMARK"]
inv = landmark[landmark["LBTESTCD"] == "CTDNAINV"][["USUBJID", "LBORRES"]].rename(columns={"LBORRES": "INVLAND"})
cmp_ = landmark[landmark["LBTESTCD"] == "CTDNACMP"][["USUBJID", "LBORRES"]].rename(columns={"LBORRES": "CMPLAND"})
subjects = subjects.merge(inv, on="USUBJID", how="left").merge(cmp_, on="USUBJID", how="left")
end_status = ds[ds["DSDECOD"].isin(["DEATH", "LOST TO FOLLOW-UP", "ONGOING AT DATA CUTOFF"])][["USUBJID", "DSDECOD"]]
subjects = subjects.merge(end_status.rename(columns={"DSDECOD": "EOSSTT"}), on="USUBJID", how="left")
contacts = pd.concat([
    pd.DataFrame({"USUBJID": rs["USUBJID"], "d": pd.to_datetime(rs["RSDTC"])}),
    pd.DataFrame({"USUBJID": lb["USUBJID"], "d": pd.to_datetime(lb["LBDTC"])}),
    pd.DataFrame({"USUBJID": ds.loc[ds["DSDECOD"] != "DEATH", "USUBJID"],
                  "d": pd.to_datetime(ds.loc[ds["DSDECOD"] != "DEATH", "DSSTDTC"])})])
subjects = subjects.merge(contacts.groupby("USUBJID")["d"].max().rename("lastContact").reset_index(), on="USUBJID", how="left")
subjects["lastAlive"] = subjects["death"].fillna(subjects["lastContact"])
subjects["cohort"] = np.where(subjects["ARMCD"].isin(["IO", "PBO"]), "RANDOMIZED",
                              np.where(subjects["ARMCD"] == "SURV", "SURVEILLANCE", "SCREEN FAILURE"))
evaluable_results = ["POSITIVE", "NEGATIVE"]
subjects["concordance"] = subjects["INVLAND"].isin(evaluable_results) & subjects["CMPLAND"].isin(evaluable_results)
subjects["performance"] = subjects["INVLAND"].isin(evaluable_results) & subjects["ARMCD"].isin(["PBO", "SURV"])

enrolled = subjects[subjects["cohort"] != "SCREEN FAILURE"].copy()
scans = rs.assign(date=pd.to_datetime(rs["RSDTC"]))
first_recurrence = scans[scans["RSORRES"] == "RECURRENCE"].groupby("USUBJID")["date"].min().rename("recurrence")
last_clean = scans[scans["RSORRES"] == "NO RECURRENCE"].groupby("USUBJID")["date"].max().rename("lastClean")
tte = enrolled.merge(first_recurrence.reset_index(), on="USUBJID", how="left").merge(last_clean.reset_index(), on="USUBJID", how="left")
first_event = tte[["recurrence", "death"]].min(axis=1)
tte["dfsEvent"] = first_event.notna().astype(int)
dfs_date = first_event.where(tte["dfsEvent"] == 1, tte["lastClean"].fillna(tte["start"]))
tte["dfsMonths"] = ((dfs_date - tte["start"]).dt.days + 1) / MONTH_DAYS
tte["dfsType"] = np.where(tte["dfsEvent"] == 0, "CENSORED",
                          np.where(tte["recurrence"].notna() & (tte["recurrence"] == first_event), "RECURRENCE",
                                   "DEATH WITHOUT RECURRENCE"))
tte["osEvent"] = tte["death"].notna().astype(int)
tte["osMonths"] = ((tte["death"].fillna(tte["lastAlive"]) - tte["start"]).dt.days + 1) / MONTH_DAYS

# T14.1.1
column_of = {"IO": "IO", "PBO": "PBO"}
enrolled["column"] = enrolled["ARMCD"].map(column_of).fillna("SURV")
frames = [rows("T14.1.1", "screened", "TOTAL", len(subjects)),
          rows("T14.1.1", "landmarkNotEvaluable", "TOTAL", int((subjects["cohort"] == "SCREEN FAILURE").sum())),
          rows("T14.1.1", "landmarkPositive", "TOTAL", int((subjects["INVLAND"] == "POSITIVE").sum())),
          rows("T14.1.1", "landmarkNegative", "TOTAL", int((subjects["INVLAND"] == "NEGATIVE").sum()))]
counts = enrolled.groupby("column").size()
frames.append(rows("T14.1.1", "enrolled", list(counts.index), list(counts.values)))
status = enrolled.groupby(["column", "EOSSTT"]).size().reset_index(name="n")
frames.append(rows("T14.1.1", ["status:" + s for s in status["EOSSTT"]], list(status["column"]), list(status["n"])))
write("T14.1.1", frames)

# T14.1.2
itt = subjects[subjects["cohort"] == "RANDOMIZED"]
frames = []
for column, group in [("IO", itt[itt["ARMCD"] == "IO"]), ("PBO", itt[itt["ARMCD"] == "PBO"]), ("TOTAL", itt)]:
    frames.append(rows("T14.1.2", ["N", "ageMedian", "ageMinimum", "ageMaximum"], [column] * 4,
                       [len(group), group["AGE"].median(), group["AGE"].min(), group["AGE"].max()]))
    for variable in ["SEX", "STAGE", "HISTOL", "PDL1", "SMOKSTAT"]:
        level_counts = group[variable].value_counts()
        frames.append(rows("T14.1.2", [f"{variable}:{k}" for k in level_counts.index], [column] * len(level_counts),
                           list(level_counts.values)))
write("T14.1.2", frames)


def sap_median(fitter):
    """Median as defined in SAP section 7: the first time the Kaplan-Meier curve
    falls below 0.5; when the curve sits exactly at 0.5 over an interval, the
    midpoint of that interval. lifelines' median_survival_time_ returns the start
    of the interval instead, so it is not used."""
    curve = fitter.survival_function_.iloc[:, 0]
    event_times = fitter.event_table.index[fitter.event_table["observed"] > 0]
    curve = curve.loc[curve.index.isin(event_times)]
    below = curve[curve < 0.5 - 1e-12]
    if below.empty:
        return np.nan
    first_below = below.index[0]
    exactly_half = curve[(curve - 0.5).abs() <= 1e-12]
    if not exactly_half.empty and exactly_half.index[-1] < first_below:
        return (exactly_half.index[0] + first_below) / 2
    return first_below


def km_numbers(months, events, horizon):
    fitter = KaplanMeierFitter(alpha=1 - LEVEL).fit(months, events)
    survival = fitter.survival_function_at_times(horizon).iloc[0]
    interval = fitter.confidence_interval_survival_function_
    at_or_before = interval[interval.index <= horizon].iloc[-1]
    return sap_median(fitter), survival, at_or_before.iloc[0], at_or_before.iloc[1]


def cox_numbers(frame, duration, event, covariate, strata=None):
    model = CoxPHFitter(alpha=1 - LEVEL)
    columns = [duration, event, covariate] + ([strata] if strata else [])
    model.fit(frame[columns], duration_col=duration, event_col=event, strata=[strata] if strata else None)
    summary = model.summary.loc[covariate]
    return [summary["exp(coef)"], summary["exp(coef) lower 95%"], summary["exp(coef) upper 95%"], summary["p"]]


def survival_by_arm(tfl_id, months_column, event_column, event_types):
    data = tte[tte["cohort"] == "RANDOMIZED"].copy()
    frames = []
    for arm in ["IO", "PBO"]:
        arm_data = data[data["ARMCD"] == arm]
        frames.append(rows(tfl_id, ["N", "events", "censored"], [arm] * 3,
                           [len(arm_data), arm_data[event_column].sum(), (arm_data[event_column] == 0).sum()]))
        if event_types:
            frames.append(rows(tfl_id, ["eventsRecurrence", "eventsDeathWithoutRecurrence"], [arm] * 2,
                               [(arm_data["dfsType"] == "RECURRENCE").sum(), (arm_data["dfsType"] == "DEATH WITHOUT RECURRENCE").sum()]))
        median, rate, lower, upper = km_numbers(arm_data[months_column], arm_data[event_column], settings["survivalRateMonths"])
        frames.append(rows(tfl_id, ["median", "rate", "rateLower", "rateUpper"], [arm] * 4, [median, rate, lower, upper]))
    data["ioIndicator"] = (data["ARMCD"] == "IO").astype(int)
    frames.append(rows(tfl_id, "stratifiedComparison", ["hazardRatio", "hazardRatioLower", "hazardRatioUpper", "waldP"],
                       cox_numbers(data, months_column, event_column, "ioIndicator", "STRATUM")))
    write(tfl_id, frames)


survival_by_arm("T14.2.1", "dfsMonths", "dfsEvent", True)
survival_by_arm("T14.2.3", "osMonths", "osEvent", False)

# T14.2.2
itt_tte = tte[tte["cohort"] == "RANDOMIZED"].copy()
itt_tte["STAGEGR"] = np.where(itt_tte["STAGE"] == "II", "Stage II", "Stage III")
itt_tte["PDL1GR"] = np.where(itt_tte["PDL1"] == "<1%", "PD-L1 <1%", "PD-L1 >=1%")
itt_tte["AGEGR"] = np.where(itt_tte["AGE"] < 65, "Age <65", "Age >=65")
itt_tte["ioIndicator"] = (itt_tte["ARMCD"] == "IO").astype(int)
frames = []
for variable in ["STAGEGR", "PDL1GR", "HISTOL", "SEX", "AGEGR"]:
    for level in sorted(itt_tte[variable].unique()):
        subset = itt_tte[itt_tte[variable] == level]
        key = f"{variable}:{level}"
        frames.append(rows("T14.2.2", [key] * 3, ["nIO", "nPBO", "events"],
                           [(subset["ARMCD"] == "IO").sum(), (subset["ARMCD"] == "PBO").sum(), subset["dfsEvent"].sum()]))
        events_by_arm = subset.groupby("ARMCD")["dfsEvent"].sum().reindex(["IO", "PBO"], fill_value=0)
        if len(subset) >= settings["minimumSubgroupSize"] and (events_by_arm >= 1).all():
            hr = cox_numbers(subset, "dfsMonths", "dfsEvent", "ioIndicator")[:3]
            frames.append(rows("T14.2.2", [key] * 3, ["hazardRatio", "hazardRatioLower", "hazardRatioUpper"], hr))
write("T14.2.2", frames)

# T14.3.1
both = subjects[subjects["concordance"]]
a = int(((both["INVLAND"] == "POSITIVE") & (both["CMPLAND"] == "POSITIVE")).sum())
b = int(((both["INVLAND"] == "POSITIVE") & (both["CMPLAND"] == "NEGATIVE")).sum())
c = int(((both["INVLAND"] == "NEGATIVE") & (both["CMPLAND"] == "POSITIVE")).sum())
d = int(((both["INVLAND"] == "NEGATIVE") & (both["CMPLAND"] == "NEGATIVE")).sum())
n = a + b + c + d
observed = (a + d) / n
expected = ((a + b) * (a + c) + (c + d) * (b + d)) / n ** 2
kappa = (observed - expected) / (1 - expected)
kappa_se = np.sqrt(observed * (1 - observed) / (n * (1 - expected) ** 2))
z = norm.ppf(1 - (1 - LEVEL) / 2)
write("T14.3.1", [
    rows("T14.3.1", "counts", ["bothPositive", "investigationalOnlyPositive", "comparatorOnlyPositive", "bothNegative", "total"], [a, b, c, d, n]),
    rows("T14.3.1", "positivePercentAgreement", ["estimate", "lower", "upper"], wilson(a, a + c)),
    rows("T14.3.1", "negativePercentAgreement", ["estimate", "lower", "upper"], wilson(d, d + b)),
    rows("T14.3.1", "overallPercentAgreement", ["estimate", "lower", "upper"], wilson(a + d, n)),
    rows("T14.3.1", "kappa", ["estimate", "lower", "upper"], [kappa, kappa - z * kappa_se, kappa + z * kappa_se])])

# T14.3.2
performance = tte[tte["performance"]].copy()
horizon = settings["landmarkRecurrenceMonths"]
performance["status"] = np.where((performance["dfsEvent"] == 1) & (performance["dfsMonths"] <= horizon), "event",
                                 np.where(performance["dfsMonths"] >= horizon, "noEvent", "notEvaluable"))
positive = performance["INVLAND"] == "POSITIVE"
tp = int((positive & (performance["status"] == "event")).sum())
fp = int((positive & (performance["status"] == "noEvent")).sum())
fn = int((~positive & (performance["status"] == "event")).sum())
tn = int((~positive & (performance["status"] == "noEvent")).sum())
performance["positive"] = positive.astype(int)
_, rate_pos, lower_pos, upper_pos = km_numbers(performance.loc[positive, "dfsMonths"], performance.loc[positive, "dfsEvent"], horizon)
_, rate_neg, lower_neg, upper_neg = km_numbers(performance.loc[~positive, "dfsMonths"], performance.loc[~positive, "dfsEvent"], horizon)
write("T14.3.2", [
    rows("T14.3.2", "counts", ["population", "notEvaluable", "truePositive", "falsePositive", "falseNegative", "trueNegative"],
         [len(performance), (performance["status"] == "notEvaluable").sum(), tp, fp, fn, tn]),
    rows("T14.3.2", "clinicalSensitivity", ["estimate", "lower", "upper"], wilson(tp, tp + fn)),
    rows("T14.3.2", "clinicalSpecificity", ["estimate", "lower", "upper"], wilson(tn, tn + fp)),
    rows("T14.3.2", "positivePredictiveValue", ["estimate", "lower", "upper"], wilson(tp, tp + fp)),
    rows("T14.3.2", "negativePredictiveValue", ["estimate", "lower", "upper"], wilson(tn, tn + fn)),
    rows("T14.3.2", "dfsHazardRatioPositiveVsNegative", ["hazardRatio", "hazardRatioLower", "hazardRatioUpper"],
         cox_numbers(performance, "dfsMonths", "dfsEvent", "positive")[:3]),
    rows("T14.3.2", "dfsRateAt24MonthsPositive", ["rate", "rateLower", "rateUpper"], [rate_pos, lower_pos, upper_pos]),
    rows("T14.3.2", "dfsRateAt24MonthsNegative", ["rate", "rateLower", "rateUpper"], [rate_neg, lower_neg, upper_neg])])

# T14.3.3
recurred = tte.loc[tte["dfsType"] == "RECURRENCE", ["USUBJID", "recurrence"]]
tests = lb[(lb["LBTESTCD"] == "CTDNAINV") & (lb["VISIT"] != "POST-SURGERY LANDMARK")].copy()
tests["testDate"] = pd.to_datetime(tests["LBDTC"])
joined = recurred.merge(tests, on="USUBJID")
joined = joined[joined["testDate"] <= joined["recurrence"]]
first_positive = joined[joined["LBORRES"] == "POSITIVE"].groupby(["USUBJID", "recurrence"])["testDate"].min().reset_index()
lead = (first_positive["recurrence"] - first_positive["testDate"]).dt.days / MONTH_DAYS
write("T14.3.3", [rows("T14.3.3", "leadTime",
                       ["recurrences", "recurrencesWithSurveillanceTest", "molecularBeforeRadiological", "median", "q1", "q3", "minimum", "maximum"],
                       [len(recurred), joined["USUBJID"].nunique(), len(first_positive), lead.median(), lead.quantile(0.25),
                        lead.quantile(0.75), lead.min(), lead.max()])])

print(f"QC rerun (Python) complete: {len(os.listdir(OUTPUT_FOLDER))} QC number files in {OUTPUT_FOLDER}")
