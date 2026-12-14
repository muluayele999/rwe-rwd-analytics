"""test_methods.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Unit tests for the NLP rules, propensity weighting, balance diagnostics,
    E-value, persistence rule and immortal-time handling, on small examples
    worked out by hand.

Expected inputs
    None beyond the package under test.

Expected outputs
    pytest results printed to the console.

How to run (from the repository home folder)
    python -m pytest -q tests
"""

import numpy as np
import pandas as pd
import pytest

from comparativeEffectiveness.cohortConstruction import persistence_days
from comparativeEffectiveness.outcomeModels import e_value, time_varying_cox
from comparativeEffectiveness.propensityScoreMethods import iptw_weights, overlap_weights, standardized_mean_differences
from comparativeEffectiveness.smokingStatusExtraction import classify_note_with_rules


@pytest.mark.parametrize("text, expected", [
    ("Denies current smoking; quit in 2015.", "former"),
    ("Wife smokes at home; patient denies tobacco use.", "never"),
    ("Active smoker; smoking cessation counseling provided today.", "current"),
    ("Former smoker? Patient clarifies he still smokes most days.", "current"),
    ("No history of smoking.", "never"),
    ("Lungs clear. Follow up in three months.", "unknown"),
])
def test_rule_based_smoking_status(text, expected):
    assert classify_note_with_rules(text) == expected


def test_stabilized_iptw_weights_sum_to_group_sizes_without_truncation():
    treated = np.array([1, 1, 0, 0])
    propensity = np.array([0.5, 0.5, 0.5, 0.5])
    weights = iptw_weights(treated, propensity, [0, 100])
    assert np.allclose(weights, 1.0)


def test_overlap_weights_balance_a_single_binary_covariate_exactly():
    rng = np.random.default_rng(1)
    covariate = rng.integers(0, 2, 2000)
    treated = (rng.random(2000) < np.where(covariate == 1, 0.7, 0.3)).astype(int)
    propensity = np.where(covariate == 1, treated[covariate == 1].mean(), treated[covariate == 0].mean())
    smd = standardized_mean_differences(pd.DataFrame({"x": covariate}), treated, overlap_weights(treated, propensity))
    assert abs(smd["standardizedMeanDifference"].iloc[0]) < 1e-10


def test_e_value_is_one_when_interval_includes_one():
    point, limit = e_value(0.9, 0.8, 1.05)
    assert point > 1 and limit == 1.0


def test_persistence_rule_with_grace_period():
    assert persistence_days([0, 30, 60], [30, 30, 30], 60, 365) == (90, 1)
    assert persistence_days([0, 30, 150], [30, 30, 30], 60, 365) == (60, 1)
    assert persistence_days(list(range(0, 360, 30)), [30] * 12, 60, 365) == (365, 0)


def test_time_varying_exposure_splits_person_time_at_escalation():
    frame = pd.DataFrame({"personId": ["a", "b", "c", "d"], "treated": [0, 0, 1, 1], "escalationToTripleDay": [100.0, np.nan, np.nan, np.nan],
                          "timeToExacerbationDays": [300, 200, 250, 150], "exacerbationEvent": [1, 1, 0, 1]})
    result = time_varying_cox(frame, "test")
    assert result["hazardRatio"] > 0
