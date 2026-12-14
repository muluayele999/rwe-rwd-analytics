"""approvalAndTrialAnalysis.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Approval timelines (stage 04) and trial landscape (stage 05).
        approval_time_data()      months from submission to approval; applications
                                  still pending at the data cutoff are censored
        approval_summary_by()     Kaplan-Meier median months to approval and
                                  first-cycle approval share for each group
        approval_hazard_model()   Cox model for the rate of approval by
                                  designation, therapeutic area and sponsor class
                                  (hazard ratio above 1 means faster approval)
        trial_landscape()         trial counts by condition, phase and sponsor
                                  class; recruiting industry phase 2 and 3 trials
                                  per condition (competitive density); for
                                  completed trials, sites, duration and
                                  enrollment per site per month

Expected inputs
    Approval records and AACT-style tables from publicFileLoaders.

Expected outputs
    DataFrames returned to stages 04 and 05.

How to run
    Not run directly.
"""

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter

MONTH_DAYS = 30.4375


def approval_time_data(approvals, cutoff):
    data = approvals.copy()
    end = data["approvalDate"].fillna(pd.Timestamp(cutoff))
    data["monthsToApproval"] = (end - data["submissionReceivedDate"]).dt.days / MONTH_DAYS
    data["approved"] = data["approvalDate"].notna().astype(int)
    data["pathway"] = np.where(data["priorityReview"] == 1, "Priority review", "Standard review")
    return data[data["monthsToApproval"] > 0]


def approval_summary_by(data, column, labels):
    rows = []
    for value, label in labels.items():
        subset = data[data[column] == value]
        fitter = KaplanMeierFitter().fit(subset["monthsToApproval"], subset["approved"])
        approved = subset[subset["approved"] == 1]
        rows.append({"grouping": column, "group": label, "applications": len(subset), "approved": int(subset["approved"].sum()),
                     "medianMonthsToApproval": fitter.median_survival_time_,
                     "approvedWithin12Months": float(1 - fitter.survival_function_at_times(12).iloc[0]),
                     "firstCycleApprovalShare": float((approved["reviewCycles"] == 1).mean()) if len(approved) else np.nan})
    return rows


def approval_hazard_model(data):
    design = pd.DataFrame({
        "monthsToApproval": data["monthsToApproval"], "approved": data["approved"],
        "priorityReview": data["priorityReview"], "breakthroughTherapy": data["breakthroughTherapy"],
        "orphanDesignation": data["orphanDesignation"],
        "neurology": (data["therapeuticArea"] == "neurology").astype(int), "oncology": (data["therapeuticArea"] == "oncology").astype(int),
        "smallBiotech": (data["sponsorClass"] == "small biotech").astype(int)})
    model = CoxPHFitter().fit(design, duration_col="monthsToApproval", event_col="approved")
    summary = model.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].reset_index()
    summary.columns = ["covariate", "approvalRateRatio", "lower", "upper", "pValue"]
    return summary


def trial_landscape(tables, start_year):
    studies = tables["studies"].merge(tables["conditions"][["nct_id", "name"]].rename(columns={"name": "condition"}), on="nct_id")
    studies = studies.merge(tables["sponsors"].query("lead_or_collaborator == 'lead'")[["nct_id", "agency_class"]], on="nct_id", how="left")
    sites = tables["facilities"].groupby("nct_id").size().rename("sites")
    us_share = tables["facilities"].assign(us=tables["facilities"]["country"] == "United States").groupby("nct_id")["us"].mean()
    studies = studies.join(sites, on="nct_id").join(us_share.rename("usSiteShare"), on="nct_id")
    studies = studies[studies["start_date"].dt.year >= start_year]

    counts = studies.groupby(["condition", "phase", "agency_class"]).size().rename("trials").reset_index()
    density = (studies[(studies["agency_class"] == "INDUSTRY") & studies["phase"].isin(["PHASE2", "PHASE2/PHASE3", "PHASE3"]) &
                       (studies["overall_status"] == "RECRUITING")]
               .groupby("condition").size().rename("recruitingIndustryPhase2or3Trials").reset_index())
    completed = studies[(studies["overall_status"] == "COMPLETED") & studies["primary_completion_date"].notna()].copy()
    completed["durationMonths"] = (completed["primary_completion_date"] - completed["start_date"]).dt.days / MONTH_DAYS
    completed["enrollmentPerSitePerMonth"] = completed["enrollment"] / (completed["sites"] * completed["durationMonths"])
    performance = completed.groupby(["condition", "phase"]).agg(
        completedTrials=("nct_id", "count"), medianEnrollment=("enrollment", "median"), medianSites=("sites", "median"),
        medianDurationMonths=("durationMonths", "median"), medianEnrollmentPerSitePerMonth=("enrollmentPerSitePerMonth", "median"),
        medianUsSiteShare=("usSiteShare", "median")).reset_index()
    terminated = studies.groupby("condition")["overall_status"].apply(lambda s: (s == "TERMINATED").sum() / max(1, s.isin(["COMPLETED", "TERMINATED"]).sum()))
    density = density.merge(terminated.rename("terminatedShareOfClosedTrials").reset_index(), on="condition", how="right").fillna(0)
    return counts, density, performance, completed
