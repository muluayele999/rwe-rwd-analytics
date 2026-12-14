"""clinicalNotesSimulation.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Writes synthetic clinical note text that documents a patient's smoking
    status, mixed with unrelated clinical content. The phrasing varies the way
    real notes do and includes the cases that break simple keyword searches:
    negation ("denies tobacco use"), past tense ("quit in 2015"), cessation
    counselling for a current smoker, a family member who smokes, a hedged
    entry later corrected in the same note, relapse after quitting, and terse
    or unusual wording that a fixed rule set does not anticipate. Some notes do
    not document smoking at all.

Expected inputs
    A numpy random generator and the documented status (current, former, never).

Expected outputs
    One note text string per call.

How to run
    Not run directly. Called by comparativeEffectiveness/syntheticDataSimulation.py.
"""

CURRENT_PHRASES = [
    "Patient is a current smoker, smoking {cigarettes} cigarettes daily.",
    "Tobacco use: smokes about {packs} pack per day.",
    "Active smoker; smoking cessation counseling provided today.",
    "He continues to smoke despite repeated advice.",
    "Former smoker? Patient clarifies he still smokes most days.",
    "Smoking status: current every day smoker.",
    "Trying to quit, down to {cigarettes} cigarettes a day.",
    "Quit smoking last month but relapsed after two weeks.",
    "Uses cigars on weekends.",
]
FORMER_PHRASES = [
    "Former smoker, quit in {year}.",
    "Ex-smoker with a {packyears} pack-year history, quit {years} years ago.",
    "Tobacco: quit smoking in {year}.",
    "History of smoking, stopped {years} years ago.",
    "Denies current smoking; quit in {year}.",
    "Smoking status: former smoker.",
    "Smoked for {packyears} years until {year}.",
    "Remote tobacco use, none since {year}.",
]
NEVER_PHRASES = [
    "Never smoker.",
    "Denies any history of tobacco use.",
    "No history of smoking.",
    "Lifelong nonsmoker.",
    "Wife smokes at home; patient denies tobacco use.",
    "Smoking status: never smoker.",
    "Tobacco: none.",
    "Has never used cigarettes or other tobacco.",
]
FILLER_SENTENCES = [
    "Reports increased dyspnea on exertion over the past month.",
    "Lungs with scattered expiratory wheezes, no crackles.",
    "Continue current inhaler regimen and review technique.",
    "Blood pressure controlled on current medication.",
    "Follow up in three months or sooner if symptoms worsen.",
    "Influenza vaccine given today.",
    "Discussed pulmonary rehabilitation referral.",
    "No chest pain, fever or hemoptysis.",
]


def write_smoking_note(rng, documented_status):
    if documented_status == "unknown":
        fillers = list(rng.choice(FILLER_SENTENCES, size=rng.integers(3, 6), replace=False))
        return " ".join(fillers)
    phrases = {"current": CURRENT_PHRASES, "former": FORMER_PHRASES, "never": NEVER_PHRASES}[documented_status]
    smoking_sentence = rng.choice(phrases).format(
        cigarettes=rng.integers(5, 30), packs=rng.choice(["one half", "one", "two"]),
        year=rng.integers(1995, 2021), packyears=rng.integers(10, 60), years=rng.integers(2, 25))
    fillers = list(rng.choice(FILLER_SENTENCES, size=rng.integers(2, 5), replace=False))
    position = rng.integers(0, len(fillers) + 1)
    sentences = fillers[:position] + [smoking_sentence] + fillers[position:]
    return " ".join(sentences)
