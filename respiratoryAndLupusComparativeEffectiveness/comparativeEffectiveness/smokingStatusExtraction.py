"""smokingStatusExtraction.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Extracts smoking status (current, former, never, unknown) from clinical note
    text in two ways, so they can be compared against chart review:

    Rule-based (deterministic, auditable)
        Splits the note into clauses at sentence and semicolon boundaries,
        drops clauses about another person (wife, husband, parent and so on),
        then applies three ordered pattern groups. Current-use evidence wins
        over former-use evidence, which wins over never-use evidence. Negated
        mentions ("denies current smoking", "no history of smoking") are not
        counted as use. This follows the logic of NegEx-style negation handling
        with a short, fixed trigger list.

    Machine learning (supervised)
        TF-IDF on word one- to three-grams and a multinomial logistic regression
        trained on the training part of the chart-review sample.

    The rule set is version 2: version 1 was revised once after error analysis
    on the training notes only (relapse, "trying to quit", "cigarettes a day",
    "smoked ... until"). Patterns it still misses, such as "Tobacco: none" or
    cigar use, are left in place so the held-out evaluation stays honest.

    The analysis uses the classifier's status when its held-out macro F1 is
    higher, and the rule-based status otherwise; stage 03 also carries the
    other method's status for a sensitivity analysis. Rules are auditable
    pattern by pattern; the classifier adapts to wording the rules did not
    anticipate but needs labelled notes to train on.

Expected inputs
    Note text strings; for training and evaluation, the chart-review labels.

Expected outputs
    Status labels and evaluation tables returned to stage 02.

How to run
    Not run directly. Called by stage02_nlpPhenotyping/extractSmokingStatusFromNotes.py.
"""

import re

import numpy as np
import pandas as pd
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, precision_recall_fscore_support
from sklearn.pipeline import make_pipeline

STATUSES = ["current", "former", "never", "unknown"]
OTHER_PERSON = re.compile(r"\b(wife|husband|partner|mother|father|son|daughter|spouse|roommate)\b", re.I)
SMOKING_MENTION = re.compile(r"smok|tobacco|cigarette|pack", re.I)
NEGATION_BEFORE = re.compile(r"\b(denies|denied|no|not|never|without)\b[^.;]{0,25}$", re.I)

CURRENT_PATTERNS = [r"\bcurrent(ly)?\b[^.;]{0,20}\bsmok", r"\bsmokes\b", r"\bactive smoker", r"\bpacks? per day",
                    r"\bcigarettes (daily|a day)", r"\bcontinues to smoke", r"\bcessation counsel", r"\bstill smokes",
                    r"\brelapsed\b", r"\btrying to quit"]
FORMER_PATTERNS = [r"\bformer smoker", r"\bex-?smoker", r"\bquit\b", r"\bstopped\b", r"\bhistory of smoking",
                   r"\bsmoked\b[^.;]{0,30}\buntil\b"]
NEVER_PATTERNS = [r"\bnever smoker", r"\bnon-?smoker", r"\bdenies\b[^.;]{0,30}\b(tobacco|smok)",
                  r"\bno history of (smoking|tobacco)"]


def split_clauses(text):
    return [clause.strip() for clause in re.split(r"[.;]", text) if clause.strip()]


def matches_affirmed(clause, patterns):
    for pattern in patterns:
        for match in re.finditer(pattern, clause, re.I):
            if not NEGATION_BEFORE.search(clause[:match.start()]):
                return True
    return False


def matches_any(clause, patterns):
    return any(re.search(pattern, clause, re.I) for pattern in patterns)


def classify_note_with_rules(text):
    clauses = [c for c in split_clauses(text) if SMOKING_MENTION.search(c) or re.search(r"\bquit\b|\bstopped\b", c, re.I)]
    clauses = [c for c in clauses if not OTHER_PERSON.search(c)]
    if not clauses:
        return "unknown"
    if any(matches_affirmed(c, CURRENT_PATTERNS) for c in clauses):
        return "current"
    if any(matches_affirmed(c, FORMER_PATTERNS) for c in clauses):
        return "former"
    if any(matches_any(c, NEVER_PATTERNS) for c in clauses):
        return "never"
    return "unknown"


def train_note_classifier(texts, labels, seed):
    model = make_pipeline(TfidfVectorizer(ngram_range=(1, 3), min_df=2, sublinear_tf=True),
                          LogisticRegression(max_iter=2000, C=5.0, random_state=seed))
    model.fit(texts, labels)
    return model


def evaluate_labels(method, split, truth, predicted):
    precision, recall, f1, support = precision_recall_fscore_support(truth, predicted, labels=STATUSES, zero_division=0)
    rows = [{"method": method, "evaluationSet": split, "status": status, "precision": p, "recall": r, "f1": f, "notes": int(s)}
            for status, p, r, f, s in zip(STATUSES, precision, recall, f1, support)]
    rows.append({"method": method, "evaluationSet": split, "status": "macro average", "precision": float(np.mean(precision)),
                 "recall": float(np.mean(recall)), "f1": float(np.mean(f1)), "notes": int(np.sum(support))})
    rows.append({"method": method, "evaluationSet": split, "status": "accuracy", "precision": np.nan, "recall": np.nan,
                 "f1": float(np.mean(np.array(truth) == np.array(predicted))), "notes": len(truth)})
    return pd.DataFrame(rows)


def confusion_table(method, truth, predicted):
    labels = STATUSES
    matrix = confusion_matrix(truth, predicted, labels=labels)
    frame = pd.DataFrame(matrix, index=[f"reviewer {s}" for s in labels], columns=[f"predicted {s}" for s in labels])
    frame.insert(0, "method", method)
    return frame.reset_index().rename(columns={"index": "reviewerStatus"})
