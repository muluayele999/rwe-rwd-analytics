"""disproportionality.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Disproportionality statistics for product and preferred-term pairs, from
    the 2x2 table of deduplicated cases with the product as primary suspect:
        a  product and event      b  product, other events
        c  other products, event  d  other products, other events
    Measures
        PRR with 95% CI           (a/(a+b)) / (c/(c+d)), log-normal interval
        ROR with 95% CI           (a d) / (b c), log-normal interval
        Chi-square with Yates correction
        Information component     log2((a + 0.5) / (E + 0.5)), E = (a+b)(a+c)/N,
                                  lower credibility bound IC025 by the
                                  approximation of Noren et al. (2013)
    Signal criteria
        Evans:  a >= 3, PRR >= 2 and chi-square >= 4
        IC:     IC025 > 0
    cumulative_signal_detection() repeats the calculation on the cases received
    up to the end of each quarter, to show when each pair first met the criteria.

Expected inputs
    Prepared case, suspect and reaction tables from stage 02.

Expected outputs
    DataFrames returned to stage 03.

How to run
    Not run directly.
"""

import numpy as np
import pandas as pd


def pair_counts(suspects, reactions):
    joined = suspects.merge(reactions, on="primaryid")
    a = joined.groupby(["product", "pt"])["primaryid"].nunique().rename("a").reset_index()
    product_cases = suspects.groupby("product")["primaryid"].nunique().rename("productCases")
    event_cases = joined.groupby("pt")["primaryid"].nunique().rename("eventCases")
    total = suspects["primaryid"].nunique()
    a = a.join(product_cases, on="product").join(event_cases, on="pt")
    a["b"] = a["productCases"] - a["a"]
    a["c"] = a["eventCases"] - a["a"]
    a["d"] = total - a["a"] - a["b"] - a["c"]
    a["totalCases"] = total
    return a


def disproportionality_measures(counts, minimum_cases, minimum_prr, minimum_chi_square):
    frame = counts.copy()
    a, b, c, d = (frame[column].astype(float) for column in ["a", "b", "c", "d"])
    with np.errstate(divide="ignore", invalid="ignore"):
        prr = (a / (a + b)) / (c / (c + d))
        prr_se = np.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
        ror = (a * d) / (b * c)
        ror_se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        n = a + b + c + d
        chi_square = n * (np.abs(a * d - b * c) - n / 2) ** 2 / ((a + b) * (c + d) * (a + c) * (b + d))
        expected = (a + b) * (a + c) / n
        information = np.log2((a + 0.5) / (expected + 0.5))
        information_lower = information - 3.3 * (a + 0.5) ** -0.5 - 2 * (a + 0.5) ** -1.5
    frame["prr"], frame["prrLower"], frame["prrUpper"] = prr, np.exp(np.log(prr) - 1.96 * prr_se), np.exp(np.log(prr) + 1.96 * prr_se)
    frame["ror"], frame["rorLower"], frame["rorUpper"] = ror, np.exp(np.log(ror) - 1.96 * ror_se), np.exp(np.log(ror) + 1.96 * ror_se)
    frame["chiSquareYates"] = chi_square
    frame["expectedCases"] = expected
    frame["informationComponent"], frame["ic025"] = information, information_lower
    frame["evansSignal"] = ((frame["a"] >= minimum_cases) & (frame["prr"] >= minimum_prr) &
                            (frame["chiSquareYates"] >= minimum_chi_square)).astype(int)
    frame["icSignal"] = (frame["ic025"] > 0).astype(int)
    return frame


def cumulative_signal_detection(cases, suspects, reactions, quarters, pairs, parameters):
    rows = []
    for quarter in quarters:
        received = set(cases.loc[cases["quarter"] <= quarter, "primaryid"])
        measures = disproportionality_measures(
            pair_counts(suspects[suspects["primaryid"].isin(received)], reactions[reactions["primaryid"].isin(received)]),
            parameters["signalMinimumCases"], parameters["signalMinimumPrr"], parameters["signalMinimumChiSquare"])
        selected = measures.merge(pairs, on=["product", "pt"])
        rows.append(selected.assign(throughQuarter=quarter))
    return pd.concat(rows, ignore_index=True)
