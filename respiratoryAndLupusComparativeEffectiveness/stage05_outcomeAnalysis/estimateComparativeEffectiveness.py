"""estimateComparativeEffectiveness.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 05. Outcome analyses from SAP sections 6 and 7.

    COPD, time to first moderate or severe exacerbation within one year
        unadjusted; IPTW with each propensity model; overlap weights;
        effect modification by blood eosinophils (>=300 against <300 cells/uL);
        immortal-time demonstration (naive ever-treated, time-varying exposure);
        negative control outcome (appendicitis) under each adjustment;
        E-value for the primary estimate.
    Lupus
        time to first severe flare (hospitalization with an SLE diagnosis);
        change in daily oral steroid dose, days 181 to 365 against baseline;
        persistence by route, with a 60-day grace period.

Expected inputs
    data/analysisCohorts/copdTripleVsLamaLaba.csv, copdIcsLabaVsLamaLaba.csv,
        lupusBiologicVsConventional.csv from stage 04

Expected outputs
    data/analysisResults/hazardRatios.csv
    data/analysisResults/meanDifferences.csv
    data/analysisResults/eValues.csv
    data/analysisResults/persistence.csv
    data/analysisResults/kaplanMeierCurves.csv

How to run (from the repository home folder)
    python stage05_outcomeAnalysis/estimateComparativeEffectiveness.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter

from comparativeEffectiveness.outcomeModels import (e_value, ever_treated_cox, time_varying_cox, weighted_cox,
                                                    weighted_kaplan_meier, weighted_mean_difference)
from comparativeEffectiveness.projectSetup import finish_stage, initialize_stage, read_table, write_table

STAGE = "Stage 05 comparative effectiveness"
parameters, _ = initialize_stage(STAGE)
rows, curves = [], []


def add(comparison, outcome, result):
    rows.append({"comparison": comparison, "outcome": outcome, **result})


for comparison in ["copdTripleVsLamaLaba", "copdIcsLabaVsLamaLaba"]:
    frame = read_table("cohorts", f"{comparison}.csv")
    outcome = "First moderate or severe exacerbation"
    add(comparison, outcome, weighted_cox(frame, "timeToExacerbationDays", "exacerbationEvent", None, "Unadjusted"))
    for model, label in [("logisticClaimsSmoking", "IPTW, smoking from claims codes"),
                         ("logisticNotesSmoking", "IPTW, smoking from clinical notes (primary)"),
                         ("logisticAlternateNotesMethod", "IPTW, smoking from notes, alternate NLP method"),
                         ("gradientBoosting", "IPTW, gradient boosting propensity score"),
                         ("highDimensional", "IPTW, high-dimensional propensity score")]:
        add(comparison, outcome, weighted_cox(frame, "timeToExacerbationDays", "exacerbationEvent", f"iptw_{model}", label))
    add(comparison, outcome, weighted_cox(frame, "timeToExacerbationDays", "exacerbationEvent", "overlap_logisticNotesSmoking",
                                          "Overlap weights"))
    for group, label in [("high", "Eosinophils >=300 cells/uL"), ("low", "Eosinophils <300 cells/uL")]:
        subgroup = frame[frame["eosinophilGroup"] == group]
        add(comparison, outcome, weighted_cox(subgroup, "timeToExacerbationDays", "exacerbationEvent", "iptw_logisticNotesSmoking",
                                              f"IPTW, {label}"))
    negative = "Negative control: appendicitis"
    add(comparison, negative, weighted_cox(frame, "timeToNegativeControlDays", "negativeControlEvent", None, "Unadjusted"))
    for model, label in [("logisticClaimsSmoking", "IPTW, smoking from claims codes"),
                         ("logisticNotesSmoking", "IPTW, smoking from clinical notes (primary)"),
                         ("highDimensional", "IPTW, high-dimensional propensity score")]:
        add(comparison, negative, weighted_cox(frame, "timeToNegativeControlDays", "negativeControlEvent", f"iptw_{model}", label))
    if comparison == "copdTripleVsLamaLaba":
        add(comparison, outcome, ever_treated_cox(frame, "Immortal time: ever received triple during follow-up (naive)"))
        add(comparison, outcome, time_varying_cox(frame, "Time-varying exposure at escalation (unweighted)"))
        km = weighted_kaplan_meier(frame, "timeToExacerbationDays", "exacerbationEvent", "iptw_logisticNotesSmoking",
                                   {1: "Single-inhaler triple", 0: "LAMA/LABA"})
        curves.append(km.assign(comparison=comparison))

lupus = read_table("cohorts", "lupusBiologicVsConventional.csv")
flare = "First severe lupus flare"
add("lupusBiologicVsConventional", flare, weighted_cox(lupus, "timeToSevereFlareDays", "severeFlareEvent", None, "Unadjusted"))
add("lupusBiologicVsConventional", flare, weighted_cox(lupus, "timeToSevereFlareDays", "severeFlareEvent", "iptw_logistic",
                                                       "IPTW, logistic propensity score (primary)"))
add("lupusBiologicVsConventional", flare, weighted_cox(lupus, "timeToSevereFlareDays", "severeFlareEvent", "iptw_gradientBoosting",
                                                       "IPTW, gradient boosting propensity score"))
add("lupusBiologicVsConventional", flare, weighted_cox(lupus, "timeToSevereFlareDays", "severeFlareEvent", "overlap_logistic",
                                                       "Overlap weights"))
curves.append(weighted_kaplan_meier(lupus, "timeToSevereFlareDays", "severeFlareEvent", "iptw_logistic",
                                    {1: "Anti-BLyS biologic", 0: "Conventional immunosuppressant"}).assign(
    comparison="lupusBiologicVsConventional"))

evaluable = lupus[lupus["steroidSparingEvaluable"] == 1].assign(unit=1.0)
differences = pd.DataFrame([
    weighted_mean_difference(evaluable, "steroidChangeMgPerDay", "unit", "Unadjusted"),
    weighted_mean_difference(evaluable, "steroidChangeMgPerDay", "iptw_logistic", "IPTW, logistic propensity score (primary)"),
    weighted_mean_difference(evaluable, "steroidChangeMgPerDay", "overlap_logistic", "Overlap weights")])
differences.insert(0, "outcome", "Change in oral steroid dose, mg/day prednisone equivalent (days 181 to 365 minus baseline)")
differences.insert(0, "comparison", "lupusBiologicVsConventional")

persistence_rows = []
lupus["group"] = np.where(lupus["treatment"] == "BIOLOGIC", "Anti-BLyS " + lupus["route"].str.lower(), "Conventional immunosuppressant")
for group, subset in lupus.groupby("group"):
    fitter = KaplanMeierFitter().fit(np.maximum(subset["persistenceDays"], 0.5), subset["discontinued"])
    persistence_rows.append({"group": group, "persons": len(subset), "discontinued": int(subset["discontinued"].sum()),
                             "persistentAt180Days": float(fitter.survival_function_at_times(180).iloc[0]),
                             "persistentAt365Days": float(fitter.survival_function_at_times(364).iloc[0])})
biologic = lupus[lupus["treatment"] == "BIOLOGIC"]
route_model = CoxPHFitter().fit(pd.DataFrame({"time": np.maximum(biologic["persistenceDays"], 0.5), "event": biologic["discontinued"],
                                              "subcutaneous": (biologic["route"] == "SUBCUTANEOUS").astype(int)}),
                                duration_col="time", event_col="event")
summary = route_model.summary.loc["subcutaneous"]
persistence_rows.append({"group": "Hazard ratio for discontinuation, subcutaneous vs intravenous (unadjusted)",
                         "persons": len(biologic), "discontinued": int(biologic["discontinued"].sum()),
                         "hazardRatio": summary["exp(coef)"], "lower": summary["exp(coef) lower 95%"],
                         "upper": summary["exp(coef) upper 95%"]})

hazard_ratios = pd.DataFrame(rows)
primary = hazard_ratios[(hazard_ratios["comparison"] == "copdTripleVsLamaLaba") &
                        (hazard_ratios["analysis"] == "IPTW, smoking from clinical notes (primary)") &
                        (hazard_ratios["outcome"] == "First moderate or severe exacerbation")].iloc[0]
lupus_primary = hazard_ratios[(hazard_ratios["comparison"] == "lupusBiologicVsConventional") &
                              (hazard_ratios["analysis"] == "IPTW, logistic propensity score (primary)")].iloc[0]
e_values = pd.DataFrame([
    {"comparison": "copdTripleVsLamaLaba", "hazardRatio": primary["hazardRatio"],
     **dict(zip(["eValuePoint", "eValueConfidenceLimit"], e_value(primary["hazardRatio"], primary["lower"], primary["upper"])))},
    {"comparison": "lupusBiologicVsConventional", "hazardRatio": lupus_primary["hazardRatio"],
     **dict(zip(["eValuePoint", "eValueConfidenceLimit"], e_value(lupus_primary["hazardRatio"], lupus_primary["lower"],
                                                                  lupus_primary["upper"])))}])

write_table(hazard_ratios, "results", "hazardRatios.csv")
write_table(differences, "results", "meanDifferences.csv")
write_table(e_values, "results", "eValues.csv")
write_table(pd.DataFrame(persistence_rows), "results", "persistence.csv")
write_table(pd.concat(curves), "results", "kaplanMeierCurves.csv")
pd.set_option("display.width", 220)
print(hazard_ratios[["comparison", "outcome", "analysis", "hazardRatio", "lower", "upper"]].round(3).to_string(index=False))
print(differences.round(3).to_string(index=False))
print(e_values.round(3).to_string(index=False))
print(pd.DataFrame(persistence_rows).round(3).to_string(index=False))
finish_stage(STAGE)
