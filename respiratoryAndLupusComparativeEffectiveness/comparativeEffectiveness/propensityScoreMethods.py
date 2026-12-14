"""propensityScoreMethods.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Propensity score estimation, weighting and balance diagnostics (SAP section 5).

    Models
        logistic             investigator-specified covariates, unpenalized
        gradientBoosting     histogram gradient boosting on the same covariates
        highDimensional      investigator covariates plus empirically selected
                             claims covariates (Schneeweiss et al., 2009):
                             the most prevalent codes per data dimension are
                             expanded into once / sporadic / frequent indicators
                             and ranked by the Bross bias multiplier; the top
                             ranked are added to a lightly penalized logistic model
    Weights
        iptw                 stabilized inverse probability of treatment weights
                             for the average treatment effect, truncated at the
                             1st and 99th percentiles
        overlap              overlap weights (treated 1 - ps, comparator ps),
                             which target the population in clinical equipoise
    Balance
        Standardized mean difference for every covariate, unweighted and weighted.

Expected inputs
    A cohort DataFrame with a binary treatment column and covariate columns, and
    for the high-dimensional model the baseline code table from stage 03.

Expected outputs
    Arrays of propensity scores and weights, and balance tables, returned to stage 04.

How to run
    Not run directly. Called by stage04_propensityScores/estimatePropensityScoresAndBalance.py.
"""

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

COPD_COVARIATES = ["age", "female", "baselineModerateExacerbations", "baselineSevereExacerbations", "heartFailure", "diabetes",
                   "depression", "asthma", "eosinophilHigh", "eosinophilMissing", "homeOxygen", "spirometry",
                   "pulmonologyVisits", "rescueInhalerFills", "logBaselineMedicalCost"]
LUPUS_COVARIATES = ["age", "female", "nephritis", "baselineSteroidMgPerDay", "hydroxychloroquine", "baselineSevereFlares",
                    "baselineEmergencyVisits", "logBaselineMedicalCost"]


def smoking_indicators(frame, column, prefix):
    return pd.DataFrame({f"{prefix}Current": (frame[column] == "current").astype(int),
                         f"{prefix}Former": (frame[column] == "former").astype(int),
                         f"{prefix}Unknown": (frame[column] == "unknown").astype(int)}, index=frame.index)


def prepare_copd_design(cohort):
    design = cohort.copy()
    design["eosinophilHigh"] = (design["eosinophilGroup"] == "high").astype(int)
    design["eosinophilMissing"] = (design["eosinophilGroup"] == "missing").astype(int)
    design["logBaselineMedicalCost"] = np.log1p(design["baselineMedicalCost"])
    design = pd.concat([design, smoking_indicators(design, "smokingNlp", "smokingNotes"),
                        smoking_indicators(design, "smokingClaims", "smokingClaims"),
                        smoking_indicators(design, "smokingNlpSensitivity", "smokingNotesAlternate")], axis=1)
    return design


def prepare_lupus_design(cohort):
    design = cohort.copy()
    design["logBaselineMedicalCost"] = np.log1p(design["baselineMedicalCost"])
    return design


def fit_logistic(features, treated, penalty_strength=None):
    model = LogisticRegression(C=penalty_strength if penalty_strength else 1e6, max_iter=5000)
    model.fit(features, treated)
    return model.predict_proba(features)[:, 1]


def fit_gradient_boosting(features, treated, seed):
    model = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=40,
                                           random_state=seed)
    model.fit(features, treated)
    return model.predict_proba(features)[:, 1]


def standardize(features):
    scaled = features.astype(float).copy()
    for column in scaled.columns:
        deviation = scaled[column].std()
        scaled[column] = (scaled[column] - scaled[column].mean()) / (deviation if deviation > 0 else 1.0)
    return scaled


def select_high_dimensional_covariates(candidates, cohort, treated, outcome, candidates_per_dimension, selected_total):
    persons = cohort["personId"].to_numpy()
    person_index = pd.Index(persons)
    exposure = pd.Series(treated, index=person_index)
    outcome_series = pd.Series(outcome, index=person_index)
    candidates = candidates[candidates["personId"].isin(person_index)]
    prevalence = candidates.groupby(["dimension", "code"])["personId"].nunique().rename("persons").reset_index()
    prevalence = prevalence[prevalence["persons"] >= 20]
    top = prevalence.sort_values("persons", ascending=False).groupby("dimension").head(candidates_per_dimension)
    candidates = candidates.merge(top[["dimension", "code"]], on=["dimension", "code"])
    built = {}
    for (dimension, code), rows in candidates.groupby(["dimension", "code"]):
        counts = pd.Series(rows["count"].to_numpy(), index=rows["personId"]).reindex(person_index, fill_value=0)
        median_count = rows["count"].median()
        upper_count = rows["count"].quantile(0.75)
        for label, threshold in [("once", 1), ("sporadic", median_count), ("frequent", upper_count)]:
            name = f"{dimension}:{code}:{label}"
            indicator = (counts >= max(1, threshold)).astype(int)
            if indicator.sum() >= 20 and not any(np.array_equal(indicator.to_numpy(), other) for other in
                                                  [b.to_numpy() for k, b in built.items() if k.startswith(f"{dimension}:{code}:")]):
                built[name] = indicator
    scores = []
    for name, indicator in built.items():
        has = indicator == 1
        prevalence_treated = indicator[exposure == 1].mean()
        prevalence_comparator = indicator[exposure == 0].mean()
        risk_with = (outcome_series[has].sum() + 0.5) / (has.sum() + 1)
        risk_without = (outcome_series[~has].sum() + 0.5) / ((~has).sum() + 1)
        relative_risk = risk_with / risk_without
        if relative_risk < 1:
            relative_risk = 1 / relative_risk
        multiplier = (prevalence_treated * (relative_risk - 1) + 1) / (prevalence_comparator * (relative_risk - 1) + 1)
        scores.append((name, abs(np.log(multiplier))))
    ranked = sorted(scores, key=lambda item: item[1], reverse=True)[:selected_total]
    selected = pd.DataFrame({name: built[name].to_numpy() for name, _ in ranked}, index=cohort.index)
    ranking = pd.DataFrame(ranked, columns=["covariate", "absoluteLogBiasMultiplier"])
    return selected, ranking


def iptw_weights(treated, propensity, truncation_percentiles):
    treated = np.asarray(treated)
    marginal = treated.mean()
    weights = np.where(treated == 1, marginal / propensity, (1 - marginal) / (1 - propensity))
    lower, upper = np.percentile(weights, truncation_percentiles)
    return np.clip(weights, lower, upper)


def overlap_weights(treated, propensity):
    treated = np.asarray(treated)
    return np.where(treated == 1, 1 - propensity, propensity)


def standardized_mean_differences(features, treated, weights=None):
    treated = np.asarray(treated)
    weights = np.ones(len(treated)) if weights is None else np.asarray(weights)
    rows = []
    for column in features.columns:
        values = features[column].to_numpy(dtype=float)
        means, variances = [], []
        for group in (1, 0):
            mask = treated == group
            w = weights[mask]
            mean = np.average(values[mask], weights=w)
            means.append(mean)
            variances.append(np.average((values[mask] - mean) ** 2, weights=w))
        pooled = np.sqrt((variances[0] + variances[1]) / 2)
        rows.append({"covariate": column, "meanTreated": means[0], "meanComparator": means[1],
                     "standardizedMeanDifference": (means[0] - means[1]) / pooled if pooled > 0 else 0.0})
    return pd.DataFrame(rows)


def effective_sample_size(weights):
    weights = np.asarray(weights)
    return weights.sum() ** 2 / (weights ** 2).sum()
