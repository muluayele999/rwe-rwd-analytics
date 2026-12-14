"""test_methods.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Unit tests for case deduplication, drug name standardization, the
    disproportionality measures, phase normalization and approval-time
    censoring, on examples worked out by hand.

Expected inputs
    None beyond the package under test.

Expected outputs
    pytest results printed to the console.

How to run (from the repository home folder)
    python -m pytest -q tests
"""

import numpy as np
import pandas as pd

from regulatoryIntelligence.approvalAndTrialAnalysis import approval_time_data
from regulatoryIntelligence.disproportionality import disproportionality_measures
from regulatoryIntelligence.faersPreparation import deduplicate_cases, standardize_drug_name
from regulatoryIntelligence.publicFileLoaders import normalize_phase


def test_deduplication_keeps_latest_case_version():
    demo = pd.DataFrame({"primaryid": ["11", "12", "21"], "caseid": ["1", "1", "2"], "caseversion": ["1", "2", "1"],
                         "fda_dt": ["20210105", "20210610", "20210201"]})
    kept = deduplicate_cases(demo)
    assert sorted(kept["primaryid"]) == ["12", "21"]


def test_drug_name_standardization_removes_strength_and_punctuation():
    assert standardize_drug_name("Neurofenide 100 MG") == "NEUROFENIDE"
    assert standardize_drug_name("neurofenide.") == "NEUROFENIDE"
    assert standardize_drug_name("NEUROFENIDE (UNKNOWN STRENGTH)") == "NEUROFENIDE"


def test_prr_ror_and_information_component_match_hand_calculation():
    counts = pd.DataFrame({"product": ["X"], "pt": ["Y"], "a": [20], "b": [80], "c": [100], "d": [9800]})
    result = disproportionality_measures(counts, 3, 2.0, 4.0).iloc[0]
    assert np.isclose(result["prr"], (20 / 100) / (100 / 9900))
    assert np.isclose(result["ror"], (20 * 9800) / (80 * 100))
    expected = 100 * 120 / 10000
    assert np.isclose(result["informationComponent"], np.log2(20.5 / (expected + 0.5)))
    assert result["evansSignal"] == 1 and result["icSignal"] == 1


def test_phase_labels_in_old_and_new_styles_are_normalized():
    assert normalize_phase("Phase 2") == "PHASE2"
    assert normalize_phase("PHASE1|PHASE2") == "PHASE1/PHASE2"
    assert normalize_phase("") == "NA"


def test_pending_applications_are_censored_at_cutoff():
    approvals = pd.DataFrame({"submissionReceivedDate": pd.to_datetime(["2024-01-01", "2024-01-01"]),
                              "approvalDate": pd.to_datetime(["2024-09-01", None]), "priorityReview": [1, 0]})
    data = approval_time_data(approvals, "2024-12-31")
    assert list(data["approved"]) == [1, 0]
    assert np.isclose(data["monthsToApproval"].iloc[1], (pd.Timestamp("2024-12-31") - pd.Timestamp("2024-01-01")).days / 30.4375)
