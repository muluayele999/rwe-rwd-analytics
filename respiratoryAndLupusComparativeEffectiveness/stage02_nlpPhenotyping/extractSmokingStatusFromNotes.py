"""extractSmokingStatusFromNotes.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Stage 02. Classifies the smoking status documented in every clinical note
    with the rule-based extractor, trains the TF-IDF plus logistic regression
    benchmark on the training part of the chart-review sample, and evaluates
    both on the held-out part against the reviewer's labels.

Expected inputs
    data/rawClaimsAndNotes/clinicalNotes.csv
    data/rawClaimsAndNotes/chartReviewAbstraction.csv

Expected outputs
    data/nlpDerived/noteLevelSmokingStatus.csv   noteId, personId, noteDate, ruleStatus, classifierStatus,
                                                 primaryStatus (method with the higher held-out macro F1), sensitivityStatus
    data/analysisResults/nlpMethodSelection.csv
    data/analysisResults/nlpPerformance.csv       precision, recall, F1 by status, method and evaluation set
    data/analysisResults/nlpConfusionMatrices.csv

How to run (from the repository home folder)
    python stage02_nlpPhenotyping/extractSmokingStatusFromNotes.py
"""

import os
import sys

sys.path.insert(0, os.getcwd())

import numpy as np
import pandas as pd

from comparativeEffectiveness.projectSetup import finish_stage, initialize_stage, read_table, write_table
from comparativeEffectiveness.smokingStatusExtraction import (classify_note_with_rules, confusion_table, evaluate_labels,
                                                              train_note_classifier)

STAGE = "Stage 02 NLP smoking status"
parameters, _ = initialize_stage(STAGE)
notes = read_table("raw", "clinicalNotes.csv")
review = read_table("raw", "chartReviewAbstraction.csv")

notes["ruleStatus"] = notes["noteText"].map(classify_note_with_rules)
labelled = review.merge(notes[["noteId", "noteText", "ruleStatus"]], on="noteId")
rng = np.random.default_rng(parameters["randomSeed"])
labelled["split"] = np.where(rng.random(len(labelled)) < parameters["chartReviewTrainingFraction"], "training", "held-out test")
training = labelled[labelled["split"] == "training"]
test = labelled[labelled["split"] == "held-out test"]

classifier = train_note_classifier(training["noteText"], training["reviewerSmokingStatus"], parameters["randomSeed"])
notes["classifierStatus"] = classifier.predict(notes["noteText"])
test = test.assign(classifierStatus=classifier.predict(test["noteText"]))

performance = pd.concat([
    evaluate_labels("rule-based", "held-out test", test["reviewerSmokingStatus"], test["ruleStatus"]),
    evaluate_labels("TF-IDF logistic regression", "held-out test", test["reviewerSmokingStatus"], test["classifierStatus"]),
    evaluate_labels("rule-based", "all reviewed notes", labelled["reviewerSmokingStatus"], labelled["ruleStatus"]),
])
confusion = pd.concat([confusion_table("rule-based", test["reviewerSmokingStatus"], test["ruleStatus"]),
                       confusion_table("TF-IDF logistic regression", test["reviewerSmokingStatus"], test["classifierStatus"])])

macro = performance[(performance["evaluationSet"] == "held-out test") & (performance["status"] == "macro average")]
macro_f1 = dict(zip(macro["method"], macro["f1"]))
primary_method = "classifier" if macro_f1["TF-IDF logistic regression"] > macro_f1["rule-based"] else "rules"
notes["primaryStatus"] = notes["classifierStatus"] if primary_method == "classifier" else notes["ruleStatus"]
notes["sensitivityStatus"] = notes["ruleStatus"] if primary_method == "classifier" else notes["classifierStatus"]
write_table(pd.DataFrame([{"primaryMethod": primary_method, **{f"heldOutMacroF1 {k}": v for k, v in macro_f1.items()}}]),
            "results", "nlpMethodSelection.csv")
write_table(notes[["noteId", "personId", "noteDate", "ruleStatus", "classifierStatus", "primaryStatus", "sensitivityStatus"]],
            "nlp", "noteLevelSmokingStatus.csv")
write_table(performance, "results", "nlpPerformance.csv")
write_table(confusion, "results", "nlpConfusionMatrices.csv")
print(performance[performance["status"].isin(["macro average", "accuracy"])].to_string(index=False))
print(confusion.to_string(index=False))
finish_stage(STAGE)
