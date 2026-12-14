"""outcomeModels.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Outcome models and sensitivity analyses for SAP sections 6 and 7.
        weighted_cox()             Cox proportional hazards with propensity weights
                                   and a robust (sandwich) variance
        weighted_kaplan_meier()    weighted cumulative incidence curves by arm
        ever_treated_cox()         the naive "ever exposed during follow-up"
                                   analysis that creates immortal time, kept to
                                   show the size of the bias
        time_varying_cox()         exposure switched on at escalation, which
                                   assigns pre-escalation time to the comparator
        e_value()                  E-value for a hazard ratio with a common
                                   outcome (VanderWeele and Ding, 2017)
        weighted_mean_difference() weighted difference in means with a robust
                                   standard error, for steroid dose change

Expected inputs
    Comparison cohorts with weights from stage 04.

Expected outputs
    Dictionaries and DataFrames returned to stage 05.

How to run
    Not run directly. Called by stage05_outcomeAnalysis/estimateComparativeEffectiveness.py.
"""

import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter, CoxTimeVaryingFitter, KaplanMeierFitter
from scipy.stats import norm

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", message=".*weights are not integers.*")


def hazard_ratio_row(model, covariate, label):
    summary = model.summary.loc[covariate]
    return {"analysis": label, "hazardRatio": summary["exp(coef)"], "lower": summary["exp(coef) lower 95%"],
            "upper": summary["exp(coef) upper 95%"], "pValue": summary["p"]}


def weighted_cox(frame, time_column, event_column, weight_column, label):
    data = pd.DataFrame({"time": np.maximum(frame[time_column].to_numpy(dtype=float), 0.5), "event": frame[event_column].to_numpy(),
                         "treated": frame["treated"].to_numpy(),
                         "weight": np.ones(len(frame)) if weight_column is None else frame[weight_column].to_numpy()})
    model = CoxPHFitter()
    model.fit(data, duration_col="time", event_col="event", weights_col="weight", robust=True)
    row = hazard_ratio_row(model, "treated", label)
    row.update({"persons": len(frame), "eventsTreated": int(data.loc[data["treated"] == 1, "event"].sum()),
                "eventsComparator": int(data.loc[data["treated"] == 0, "event"].sum())})
    return row


def weighted_kaplan_meier(frame, time_column, event_column, weight_column, arm_labels):
    curves = []
    for arm, label in arm_labels.items():
        subset = frame[frame["treated"] == arm]
        fitter = KaplanMeierFitter().fit(np.maximum(subset[time_column], 0.5), subset[event_column],
                                         weights=None if weight_column is None else subset[weight_column])
        curve = fitter.survival_function_.reset_index()
        curve.columns = ["days", "survival"]
        curve["arm"] = label
        curves.append(curve)
    return pd.concat(curves)


def ever_treated_cox(frame, label):
    data = pd.DataFrame({"time": np.maximum(frame["timeToExacerbationDays"].to_numpy(dtype=float), 0.5),
                         "event": frame["exacerbationEvent"].to_numpy(),
                         "treated": ((frame["treated"] == 1) | frame["escalationToTripleDay"].notna()).astype(int).to_numpy()})
    model = CoxPHFitter().fit(data, duration_col="time", event_col="event")
    return hazard_ratio_row(model, "treated", label)


def time_varying_cox(frame, label, weight_column=None):
    rows = []
    for record in frame.itertuples(index=False):
        end = max(float(record.timeToExacerbationDays), 0.5)
        weight = 1.0 if weight_column is None else getattr(record, weight_column)
        switch = record.escalationToTripleDay
        if record.treated == 0 and not np.isnan(switch) and 0 < switch < end:
            rows.append((record.personId, 0.0, float(switch), 0, 0, weight))
            rows.append((record.personId, float(switch), end, 1, record.exacerbationEvent, weight))
        else:
            rows.append((record.personId, 0.0, end, int(record.treated), record.exacerbationEvent, weight))
    data = pd.DataFrame(rows, columns=["personId", "start", "stop", "treated", "event", "weight"])
    model = CoxTimeVaryingFitter()
    model.fit(data, id_col="personId", start_col="start", stop_col="stop", event_col="event", weights_col="weight")
    return hazard_ratio_row(model, "treated", label)


def e_value(hazard_ratio, lower, upper):
    def convert(value):
        risk_ratio = (1 - 0.5 ** np.sqrt(value)) / (1 - 0.5 ** np.sqrt(1 / value))
        return risk_ratio if risk_ratio >= 1 else 1 / risk_ratio

    def from_risk_ratio(risk_ratio):
        return risk_ratio + np.sqrt(risk_ratio * (risk_ratio - 1))

    point = from_risk_ratio(convert(hazard_ratio))
    crosses_one = lower <= 1 <= upper
    limit = 1.0 if crosses_one else from_risk_ratio(convert(upper if hazard_ratio < 1 else lower))
    return point, limit


def weighted_mean_difference(frame, value_column, weight_column, label):
    design = sm.add_constant(frame[["treated"]].astype(float))
    model = sm.WLS(frame[value_column].astype(float), design, weights=frame[weight_column]).fit(cov_type="HC1")
    estimate = model.params["treated"]
    error = model.bse["treated"]
    z = norm.ppf(0.975)
    return {"analysis": label, "difference": estimate, "lower": estimate - z * error, "upper": estimate + z * error,
            "pValue": model.pvalues["treated"], "persons": len(frame)}
