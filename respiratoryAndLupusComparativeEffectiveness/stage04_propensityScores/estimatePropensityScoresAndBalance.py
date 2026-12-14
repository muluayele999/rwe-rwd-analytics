"""estimatePropensityScoresAndBalance.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 04. For each comparison, fits the propensity score models in SAP
    section 5, builds stabilized IPTW and overlap weights, and checks covariate
    balance with standardized mean differences.

    Comparisons
        copdTripleVsLamaLaba     single-inhaler triple against LAMA/LABA (primary)
        copdIcsLabaVsLamaLaba    ICS/LABA against LAMA/LABA
        lupusBiologicVsConventional
    COPD propensity models
        logisticClaimsSmoking    smoking from claims codes only
        logisticNotesSmoking     smoking from clinical notes (primary)
        gradientBoosting         same covariates as the primary model
        highDimensional          primary covariates plus empirically selected claims covariates
    Because the data are simulated, balance on the latent disease severity is
    also reported as a simulation check; that variable does not exist in real data.

Expected inputs
    data/analysisCohorts/copdCohort.csv, lupusCohort.csv, copdHighDimensionalCandidates.csv
    data/rawClaimsAndNotes/simulationTruth.csv (simulation check only)

Expected outputs
    data/analysisCohorts/<comparison>.csv           cohort with propensity scores and weights
    data/analysisResults/balance.csv                SMD per covariate, model and weighting
    data/analysisResults/balanceSummary.csv         maximum SMD, covariates above 0.1, effective sample sizes, c-statistic
    data/analysisResults/highDimensionalSelected.csv

How to run (from the repository home folder)
    python stage04_propensityScores/estimatePropensityScoresAndBalance.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from comparativeEffectiveness.projectSetup import finish_stage, initialize_stage, read_table, write_table
from comparativeEffectiveness.propensityScoreMethods import (COPD_COVARIATES, LUPUS_COVARIATES, effective_sample_size,
                                                              fit_gradient_boosting, fit_logistic, iptw_weights, overlap_weights,
                                                              prepare_copd_design, prepare_lupus_design,
                                                              select_high_dimensional_covariates, standardize,
                                                              standardized_mean_differences)

STAGE = "Stage 04 propensity scores and balance"
parameters, _ = initialize_stage(STAGE)
truncation = parameters["propensityTruncationPercentiles"]
truth = read_table("raw", "simulationTruth.csv")
copd = prepare_copd_design(read_table("cohorts", "copdCohort.csv"))
lupus = prepare_lupus_design(read_table("cohorts", "lupusCohort.csv"))
candidates = read_table("cohorts", "copdHighDimensionalCandidates.csv")

NOTES_SMOKING = ["smokingNotesCurrent", "smokingNotesFormer", "smokingNotesUnknown"]
CLAIMS_SMOKING = ["smokingClaimsCurrent", "smokingClaimsFormer", "smokingClaimsUnknown"]
balance_rows, summary_rows, selected_rows = [], [], []


def record_balance(comparison, model, weighting, features, treated, weights, propensity, frame):
    smd = standardized_mean_differences(features, treated, weights)
    smd.insert(0, "weighting", weighting)
    smd.insert(0, "propensityModel", model)
    smd.insert(0, "comparison", comparison)
    balance_rows.append(smd)
    latent_column = "latentSeverity" if "latentSeverity" in frame else "latentActivity"
    latent = standardized_mean_differences(frame[[latent_column]], treated, weights)["standardizedMeanDifference"].iloc[0]
    weights_array = np.ones(len(treated)) if weights is None else np.asarray(weights)
    summary_rows.append({
        "comparison": comparison, "propensityModel": model, "weighting": weighting,
        "maximumAbsoluteSmd": smd["standardizedMeanDifference"].abs().max(),
        "covariatesAbove0.1": int((smd["standardizedMeanDifference"].abs() > 0.1).sum()),
        "effectiveSampleSizeTreated": effective_sample_size(weights_array[treated == 1]),
        "effectiveSampleSizeComparator": effective_sample_size(weights_array[treated == 0]),
        "cStatistic": roc_auc_score(treated, propensity) if propensity is not None else np.nan,
        "simulationCheckLatentSmd": latent})


def copd_comparison(name, treated_class, comparator_class):
    frame = copd[copd["treatment"].isin([treated_class, comparator_class])].reset_index(drop=True)
    frame = frame.merge(truth[["personId", "latentSeverity"]], on="personId", how="left")
    treated = (frame["treatment"] == treated_class).astype(int).to_numpy()
    balance_features = frame[COPD_COVARIATES + NOTES_SMOKING]
    record_balance(name, "none", "unweighted", balance_features, treated, None, None, frame)

    claims_features = frame[COPD_COVARIATES + CLAIMS_SMOKING]
    notes_features = frame[COPD_COVARIATES + NOTES_SMOKING]
    alternate_features = frame[COPD_COVARIATES + ["smokingNotesAlternateCurrent", "smokingNotesAlternateFormer",
                                                  "smokingNotesAlternateUnknown"]]
    hd_selected, ranking = select_high_dimensional_covariates(
        candidates, frame, treated, frame["exacerbationEvent"].to_numpy(),
        parameters["highDimensionalCandidatesPerDimension"], parameters["highDimensionalSelectedCovariates"])
    ranking.insert(0, "comparison", name)
    selected_rows.append(ranking)
    hd_features = pd.concat([notes_features, hd_selected], axis=1)

    models = {
        "logisticClaimsSmoking": fit_logistic(standardize(claims_features), treated),
        "logisticNotesSmoking": fit_logistic(standardize(notes_features), treated),
        "logisticAlternateNotesMethod": fit_logistic(standardize(alternate_features), treated),
        "gradientBoosting": fit_gradient_boosting(notes_features, treated, parameters["randomSeed"]),
        "highDimensional": fit_logistic(standardize(hd_features), treated, penalty_strength=1.0),
    }
    for model, propensity in models.items():
        frame[f"ps_{model}"] = propensity
        frame[f"iptw_{model}"] = iptw_weights(treated, propensity, truncation)
        record_balance(name, model, "iptw", balance_features, treated, frame[f"iptw_{model}"].to_numpy(), propensity, frame)
    frame["overlap_logisticNotesSmoking"] = overlap_weights(treated, models["logisticNotesSmoking"])
    record_balance(name, "logisticNotesSmoking", "overlap", balance_features, treated,
                   frame["overlap_logisticNotesSmoking"].to_numpy(), models["logisticNotesSmoking"], frame)
    frame["treated"] = treated
    write_table(frame, "cohorts", f"{name}.csv")


def lupus_comparison(name):
    frame = lupus.merge(truth[["personId", "latentActivity"]], on="personId", how="left").reset_index(drop=True)
    treated = (frame["treatment"] == "BIOLOGIC").astype(int).to_numpy()
    features = frame[LUPUS_COVARIATES]
    record_balance(name, "none", "unweighted", features, treated, None, None, frame)
    models = {"logistic": fit_logistic(standardize(features), treated),
              "gradientBoosting": fit_gradient_boosting(features, treated, parameters["randomSeed"])}
    for model, propensity in models.items():
        frame[f"ps_{model}"] = propensity
        frame[f"iptw_{model}"] = iptw_weights(treated, propensity, truncation)
        record_balance(name, model, "iptw", features, treated, frame[f"iptw_{model}"].to_numpy(), propensity, frame)
    frame["overlap_logistic"] = overlap_weights(treated, models["logistic"])
    record_balance(name, "logistic", "overlap", features, treated, frame["overlap_logistic"].to_numpy(), models["logistic"], frame)
    frame["treated"] = treated
    write_table(frame, "cohorts", f"{name}.csv")


copd_comparison("copdTripleVsLamaLaba", "TRIPLE_SINGLE_INHALER", "LAMA_LABA")
copd_comparison("copdIcsLabaVsLamaLaba", "ICS_LABA", "LAMA_LABA")
lupus_comparison("lupusBiologicVsConventional")

write_table(pd.concat(balance_rows), "results", "balance.csv")
summary = pd.DataFrame(summary_rows)
write_table(summary, "results", "balanceSummary.csv")
write_table(pd.concat(selected_rows), "results", "highDimensionalSelected.csv")
print(summary.round(3).to_string(index=False))
finish_stage(STAGE)
