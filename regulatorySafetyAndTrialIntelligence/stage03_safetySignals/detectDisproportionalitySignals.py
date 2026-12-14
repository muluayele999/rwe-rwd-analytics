"""detectDisproportionalitySignals.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 03. Computes PRR, ROR, chi-square and the information component for
    every product and preferred-term pair, flags signals by the Evans criteria
    and by IC025, follows the focus products quarter by quarter to show when
    each pair first met the criteria, and, because the data are simulated,
    checks the flags against the seeded product-event pairs.

Expected inputs
    data/prepared/faersCases.csv, faersPrimarySuspects.csv, faersReactions.csv
    config/productCatalog.csv, config/seededSignals.csv

Expected outputs
    data/analysisResults/disproportionalityAllPairs.csv
    data/analysisResults/focusProductSignals.csv
    data/analysisResults/cumulativeSignalDetection.csv
    data/analysisResults/signalSimulationCheck.csv

How to run (from the repository home folder)
    python stage03_safetySignals/detectDisproportionalitySignals.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import pandas as pd

from regulatoryIntelligence.disproportionality import cumulative_signal_detection, disproportionality_measures, pair_counts
from regulatoryIntelligence.projectSetup import (finish_stage, initialize_stage, read_product_catalog, read_seeded_signals, read_table,
                                                 write_table)

STAGE = "Stage 03 disproportionality signals"
parameters = initialize_stage(STAGE)
cases = read_table("prepared", "faersCases.csv")
suspects = read_table("prepared", "faersPrimarySuspects.csv")
reactions = read_table("prepared", "faersReactions.csv")
catalog = read_product_catalog()
seeded = read_seeded_signals().rename(columns={"productName": "product", "preferredTerm": "pt"})

measures = disproportionality_measures(pair_counts(suspects, reactions), parameters["signalMinimumCases"],
                                       parameters["signalMinimumPrr"], parameters["signalMinimumChiSquare"])
focus = measures[measures["product"].isin(catalog["productName"])].merge(
    catalog.rename(columns={"productName": "product"})[["product", "therapeuticArea", "activeIngredientClass"]], on="product")
focus = focus.merge(seeded[["product", "pt"]].assign(seededInSimulation=1), on=["product", "pt"], how="left")
focus["seededInSimulation"] = focus["seededInSimulation"].fillna(0).astype(int)

flagged = focus[(focus["evansSignal"] == 1) | (focus["icSignal"] == 1)][["product", "pt"]]
tracked = pd.concat([seeded[["product", "pt"]], flagged]).drop_duplicates()
cumulative = cumulative_signal_detection(cases, suspects, reactions, parameters["faersQuarters"], tracked, parameters)

check_rows = []
for criterion in ["evansSignal", "icSignal"]:
    seeded_flags = focus.loc[focus["seededInSimulation"] == 1, criterion]
    other_flags = focus.loc[focus["seededInSimulation"] == 0, criterion]
    check_rows.append({"criterion": criterion, "seededPairs": len(seeded), "seededPairsFlagged": int(seeded_flags.sum()),
                       "otherFocusPairsTested": len(other_flags), "otherFocusPairsFlagged": int(other_flags.sum()),
                       "otherFlaggedPairs": "; ".join(focus.loc[(focus["seededInSimulation"] == 0) & (focus[criterion] == 1),
                                                                ["product", "pt"]].astype(str).agg(" / ".join, axis=1))})

write_table(measures, "results", "disproportionalityAllPairs.csv")
write_table(focus.sort_values(["product", "ic025"], ascending=[True, False]), "results", "focusProductSignals.csv")
write_table(cumulative, "results", "cumulativeSignalDetection.csv")
write_table(pd.DataFrame(check_rows), "results", "signalSimulationCheck.csv")
pd.set_option("display.width", 220)
print(focus[(focus["evansSignal"] == 1) | (focus["icSignal"] == 1)][["product", "pt", "a", "prr", "ror", "ic025", "evansSignal",
                                                                      "icSignal", "seededInSimulation"]].round(2).to_string(index=False))
print(pd.DataFrame(check_rows).to_string(index=False))
finish_stage(STAGE)
