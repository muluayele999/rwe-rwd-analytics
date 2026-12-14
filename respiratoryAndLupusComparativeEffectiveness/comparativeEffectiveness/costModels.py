"""costModels.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Healthcare resource use and cost models for SAP section 8.
        two_part_annual_cost()   part 1: weighted logistic model for any cost;
                                 part 2: weighted gamma GLM with log link on
                                 positive costs, with log follow-up years as an
                                 offset. Annual cost per arm is the recycled
                                 prediction (every person predicted as treated,
                                 then as comparator, at one year of follow-up).
        bootstrap_cost_difference()  percentile bootstrap interval for the
                                 annual cost difference, resampling persons.
                                 Propensity weights are held fixed across
                                 replicates, so the interval ignores propensity
                                 estimation uncertainty.
        weighted_rate_ratio()    negative binomial GLM for event counts with a
                                 log follow-up offset; dispersion estimated from
                                 the unweighted model.

Expected inputs
    Comparison cohorts with weights from stage 04.

Expected outputs
    Dictionaries returned to stage 06.

How to run
    Not run directly. Called by stage06_healthcareResourceUse/estimateUtilizationAndCost.py.
"""

import warnings

import numpy as np
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import DomainWarning

warnings.filterwarnings("ignore", category=DomainWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)


def _design(frame):
    return sm.add_constant(frame[["treated"]].astype(float), has_constant="add")


def two_part_annual_cost(frame, cost_column, weight_column):
    years = np.maximum(frame["followUpDays"].to_numpy(dtype=float), 1.0) / 365.0
    weights = np.ones(len(frame)) if weight_column is None else frame[weight_column].to_numpy()
    any_cost = (frame[cost_column] > 0).astype(float)
    part_one_design = _design(frame).assign(logYears=np.log(years))
    part_one = sm.GLM(any_cost, part_one_design, family=sm.families.Binomial(), var_weights=weights).fit()
    positive = frame[cost_column] > 0
    part_two = sm.GLM(frame.loc[positive, cost_column].astype(float), _design(frame[positive]),
                      family=sm.families.Gamma(sm.families.links.Log()), offset=np.log(years[positive.to_numpy()]),
                      var_weights=weights[positive.to_numpy()]).fit()
    predictions = {}
    for arm in (1, 0):
        counterfactual = frame.assign(treated=arm)
        probability = part_one.predict(_design(counterfactual).assign(logYears=0.0))
        magnitude = part_two.predict(_design(counterfactual), offset=np.zeros(len(frame)))
        predictions[arm] = float(np.average(probability * magnitude, weights=weights))
    return predictions[1], predictions[0]


def bootstrap_cost_difference(frame, cost_column, weight_column, replicates, seed):
    generator = np.random.default_rng(seed)
    differences = []
    for _ in range(replicates):
        sample = frame.iloc[generator.integers(0, len(frame), len(frame))].reset_index(drop=True)
        treated, comparator = two_part_annual_cost(sample, cost_column, weight_column)
        differences.append(treated - comparator)
    return np.percentile(differences, [2.5, 97.5])


def weighted_rate_ratio(frame, count_column, weight_column):
    years = np.maximum(frame["followUpDays"].to_numpy(dtype=float), 1.0) / 365.0
    weights = np.ones(len(frame)) if weight_column is None else frame[weight_column].to_numpy()
    dispersion = sm.NegativeBinomial(frame[count_column], _design(frame), offset=np.log(years)).fit(disp=0).params["alpha"]
    model = sm.GLM(frame[count_column], _design(frame), family=sm.families.NegativeBinomial(alpha=dispersion),
                   offset=np.log(years), var_weights=weights).fit(cov_type="HC0")
    coefficient = model.params["treated"]
    error = model.bse["treated"]
    rates = {arm: float(np.average(model.predict(_design(frame.assign(treated=arm)), offset=np.zeros(len(frame))), weights=weights))
             for arm in (1, 0)}
    return {"rateRatio": np.exp(coefficient), "lower": np.exp(coefficient - 1.96 * error), "upper": np.exp(coefficient + 1.96 * error),
            "annualRateTreated": rates[1], "annualRateComparator": rates[0]}
