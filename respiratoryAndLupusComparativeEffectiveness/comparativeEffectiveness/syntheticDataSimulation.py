"""syntheticDataSimulation.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Simulates a closed-claims source with linked clinical notes for two study
    populations and writes it in a claims layout (persons, enrollment, medical
    claims, pharmacy claims, lab results, clinical notes). The simulation builds
    in the problems the analysis has to solve:

    COPD (inhaled maintenance therapy)
        A latent disease severity drives treatment choice, exacerbation risk,
        and claims proxies (home oxygen, spirometry, pulmonology visits, rescue
        inhaler fills, dyspnea codes). Smoking drives treatment and outcome, but
        is coded in claims for under a third of smokers; it is written in
        clinical notes for most patients. The true effect of triple therapy
        against LAMA/LABA depends on blood eosinophils. Dual-therapy patients
        who stay exacerbation-free can escalate to triple, which creates
        immortal time for an "ever-treated" analysis. A negative control outcome
        (appendicitis) shares the confounders and has no treatment effect.

    Lupus (anti-BLyS biologic against a conventional immunosuppressant)
        Latent disease activity drives biologic initiation, flare risk and
        steroid dose. The biologic lowers severe-flare risk and steroid dose.
        Intravenous administration appears on medical claims as a HCPCS code;
        subcutaneous fills appear on pharmacy claims.

    Drug classes stand in for products, and every code that is not a public
    ICD-10-CM, CPT or HCPCS code is marked synthetic.

Expected inputs
    Study parameters and a numpy random generator from the stage 01 script.

Expected outputs
    In-memory dictionary of DataFrames, written to data/rawClaimsAndNotes/ by stage 01.

How to run
    Not run directly. Called by stage01_syntheticDataGeneration/generateSyntheticClaimsAndNotes.py.
"""

import numpy as np
import pandas as pd

from comparativeEffectiveness.clinicalNotesSimulation import write_smoking_note

NOISE_CODES = ["I10", "M5450", "Z23", "J069", "K219", "E785", "R05", "Z0000", "M1990", "N390", "H6590", "L309", "R51",
               "G4700", "F419", "K5900", "M7918", "R109", "Z1211", "B349"]
SEVERITY_LINKED_CODES = ["R0602", "R0600", "J9611", "R0902", "J9600", "R0603"]


class ClaimsWriter:
    """Collects rows for every claims table during the simulation."""

    def __init__(self):
        self.persons, self.enrollment, self.medical, self.pharmacy = [], [], [], []
        self.labs, self.notes, self.truth = [], [], []
        self.claim_counter = 0
        self.note_counter = 0

    def medical_claim(self, person_id, date, setting, dx1, dx2="", procedure="", specialty="GENERAL", amount=150.0):
        self.claim_counter += 1
        self.medical.append((f"C{self.claim_counter:09d}", person_id, date, setting, dx1, dx2, procedure, specialty, round(amount, 2)))

    def pharmacy_claim(self, person_id, date, drug_class, days_supply=30, quantity=1, strength_mg=np.nan, amount=50.0):
        self.pharmacy.append((person_id, date, drug_class, days_supply, quantity, strength_mg, round(amount, 2)))

    def note(self, person_id, date, note_type, text, documented_status):
        self.note_counter += 1
        self.notes.append((f"N{self.note_counter:08d}", person_id, date, note_type, text, documented_status))

    def frames(self):
        medical = pd.DataFrame(self.medical, columns=["claimId", "personId", "serviceDate", "setting", "diagnosisCode1",
                                                      "diagnosisCode2", "procedureCode", "providerSpecialty", "allowedAmount"])
        pharmacy = pd.DataFrame(self.pharmacy, columns=["personId", "fillDate", "drugClass", "daysSupply", "quantity",
                                                        "strengthMg", "allowedAmount"])
        notes = pd.DataFrame(self.notes, columns=["noteId", "personId", "noteDate", "noteType", "noteText", "documentedSmokingStatus"])
        return {
            "persons": pd.DataFrame(self.persons, columns=["personId", "birthYear", "sex", "deathDate"]),
            "enrollment": pd.DataFrame(self.enrollment, columns=["personId", "enrollmentStart", "enrollmentEnd"]),
            "medicalClaims": medical.sort_values(["personId", "serviceDate"]).reset_index(drop=True),
            "pharmacyClaims": pharmacy.sort_values(["personId", "fillDate"]).reset_index(drop=True),
            "labResults": pd.DataFrame(self.labs, columns=["personId", "resultDate", "testName", "resultValue", "unit"]),
            "clinicalNotes": notes,
            "simulationTruth": pd.DataFrame(self.truth),
        }


def day(base, offset_days):
    return base + pd.Timedelta(days=int(offset_days))


def sigmoid(value):
    return 1 / (1 + np.exp(-value))


def enrollment_window(rng, parameters):
    start = day(parameters["dataStartDate"], rng.uniform(0, 6 * 365))
    end = min(day(start, 400 + rng.exponential(1500)), parameters["dataEndDate"])
    return start, end


def write_notes(writer, rng, person_id, true_status, window_start, window_end, settings):
    if rng.random() >= settings["notesCoverageProbability"]:
        return
    statuses = ["current", "former", "never"]
    for _ in range(rng.integers(1, 4)):
        documented = true_status
        if rng.random() < settings["noteDocumentationErrorRate"]:
            documented = rng.choice([s for s in statuses if s != true_status])
        if rng.random() < 0.12:
            documented = "unknown"
        note_date = day(window_start, rng.uniform(0, max(1, (window_end - window_start).days)))
        note_type = rng.choice(["Progress note", "Pulmonology consult", "Annual visit"])
        writer.note(person_id, note_date, note_type, write_smoking_note(rng, documented), documented)


def simulate_copd_person(writer, rng, person_id, parameters):
    settings = parameters["simulation"]
    start, end = enrollment_window(rng, parameters)
    writer.enrollment.append((person_id, start, end))
    span = (end - start).days
    if span < 400:
        writer.persons.append((person_id, int(start.year - rng.integers(45, 85)), rng.choice(["F", "M"]), pd.NaT))
        return
    index = day(start, 365 + rng.uniform(0, span - 395))
    age = int(np.clip(rng.normal(68, 9), 40, 89))
    sex = rng.choice(["F", "M"], p=[0.48, 0.52])
    severity = rng.normal()
    smoking_probabilities = np.array([0.38 + 0.05 * severity, 0.52, 0.10])
    smoking_probabilities = np.clip(smoking_probabilities, 0.05, None)
    smoking = rng.choice(["current", "former", "never"], p=smoking_probabilities / smoking_probabilities.sum())
    current = int(smoking == "current")
    eosinophils = float(np.exp(rng.normal(np.log(200) + 0.15 * severity, 0.6)))
    high_eosinophils = int(eosinophils >= parameters["eosinophilThreshold"])
    heart_failure = int(rng.random() < sigmoid(-2 + 0.5 * severity + 0.03 * (age - 65)))
    diabetes = int(rng.random() < 0.25)
    depression = int(rng.random() < 0.20)
    asthma = int(rng.random() < 0.15)
    baseline_exacerbations = rng.poisson(np.exp(-0.7 + 0.7 * severity + 0.3 * current))
    prevalent_user = rng.random() < 0.15

    logits = np.array([
        0.0,
        -0.6 + 0.2 * severity + 0.2 * min(baseline_exacerbations, 3) + 0.5 * high_eosinophils + 0.6 * asthma,
        -1.0 + 0.5 * severity + 0.4 * min(baseline_exacerbations, 3) + 0.6 * high_eosinophils + 0.6 * current + 0.2 * heart_failure])
    probabilities = np.exp(logits) / np.exp(logits).sum()
    treatment = rng.choice(["LAMA_LABA", "ICS_LABA", "TRIPLE_SINGLE_INHALER"], p=probabilities)

    baseline_start = day(index, -365)

    def baseline_date():
        return day(baseline_start, rng.uniform(0, 364))

    for _ in range(rng.integers(1, 5)):
        writer.medical_claim(person_id, baseline_date(), "outpatient", "J449", amount=rng.gamma(4, 40))
    for flag, code in [(heart_failure, "I509"), (diabetes, "E119"), (depression, "F329"), (asthma, "J45909")]:
        if flag:
            writer.medical_claim(person_id, baseline_date(), "outpatient", code, amount=rng.gamma(4, 40))
    if smoking == "current" and rng.random() < settings["structuredSmokingCodeProbabilityCurrent"]:
        writer.medical_claim(person_id, baseline_date(), "outpatient", "F17210", amount=90)
    if smoking == "former" and rng.random() < settings["structuredSmokingCodeProbabilityFormer"]:
        writer.medical_claim(person_id, baseline_date(), "outpatient", "Z87891", amount=90)
    for _ in range(baseline_exacerbations):
        event_date = baseline_date()
        if rng.random() < sigmoid(-1.2 + 0.5 * severity):
            writer.medical_claim(person_id, event_date, "inpatient", "J441", "J9601", amount=rng.gamma(6, 2300))
        else:
            writer.medical_claim(person_id, event_date, rng.choice(["outpatient", "emergency"], p=[0.7, 0.3]), "J441",
                                 amount=rng.gamma(4, 150))
            writer.pharmacy_claim(person_id, event_date, "ORAL_CORTICOSTEROID", 5, 10, 20, rng.gamma(2, 8))
    if rng.random() < sigmoid(-2.5 + 1.8 * severity):
        writer.medical_claim(person_id, baseline_date(), "outpatient", "J449", procedure="E1390", amount=rng.gamma(3, 90))
    if rng.random() < 0.5:
        writer.medical_claim(person_id, baseline_date(), "outpatient", "J449", procedure="94010", amount=rng.gamma(3, 40))
    for _ in range(rng.poisson(np.exp(0.2 + 0.8 * severity))):
        writer.medical_claim(person_id, baseline_date(), "outpatient", "J449", specialty="PULMONOLOGY", amount=rng.gamma(4, 55))
    for _ in range(rng.poisson(np.exp(0.8 + 0.7 * severity))):
        writer.pharmacy_claim(person_id, baseline_date(), "SABA", 30, 1, np.nan, rng.gamma(3, 12))
    for _ in range(rng.integers(2, 8)):
        writer.medical_claim(person_id, baseline_date(), "outpatient", rng.choice(NOISE_CODES), amount=rng.gamma(4, 35))
    for code in SEVERITY_LINKED_CODES:
        if rng.random() < sigmoid(-1.0 + 1.5 * severity):
            writer.medical_claim(person_id, baseline_date(), "outpatient", code, amount=rng.gamma(4, 35))
    if rng.random() < 0.55:
        writer.labs.append((person_id, baseline_date(), "EOSINOPHILS_ABSOLUTE", round(eosinophils), "cells/uL"))
    if prevalent_user:
        writer.pharmacy_claim(person_id, day(index, -rng.uniform(30, 200)), rng.choice(["LAMA", "LABA", "ICS"]), 30, 1, np.nan, 300)
    write_notes(writer, rng, person_id, smoking, baseline_start, day(index, -1), settings)

    death_days = min(rng.exponential(365 / (0.04 * np.exp(0.4 * severity + 0.04 * (age - 65)))), 365 * 40)
    follow_up_end = min(day(index, parameters["followUpDays"]), end, parameters["dataEndDate"], day(index, death_days))
    death_date = day(index, death_days) if day(index, death_days) <= min(end, parameters["dataEndDate"]) else pd.NaT
    follow_up_days = (follow_up_end - index).days
    writer.persons.append((person_id, int(index.year - age), sex, death_date))

    high = high_eosinophils == 1
    hazard_ratio = {"LAMA_LABA": 1.0,
                    "ICS_LABA": settings["trueHazardRatioIcsLabaVsLamaLabaHighEosinophils" if high else "trueHazardRatioIcsLabaVsLamaLabaLowEosinophils"],
                    "TRIPLE_SINGLE_INHALER": settings["trueHazardRatioTripleVsLamaLabaHighEosinophils" if high else "trueHazardRatioTripleVsLamaLabaLowEosinophils"]}[treatment]
    yearly_rate = 0.45 * np.exp(0.4 * severity + 0.25 * min(baseline_exacerbations, 4) + 0.5 * current
                                + 0.2 * heart_failure + 0.15 * (age > 75)) * hazard_ratio
    event_days, elapsed = [], 0.0
    while True:
        elapsed += rng.exponential(365 / yearly_rate)
        if elapsed >= follow_up_days:
            break
        event_days.append(max(1, int(elapsed)))
    first_event_day = event_days[0] if event_days else np.inf

    fills_end = follow_up_days
    if treatment != "TRIPLE_SINGLE_INHALER":
        escalation_day = min(rng.exponential(365 / (0.25 * np.exp(0.4 * severity))), 365 * 40)
        if escalation_day < min(first_event_day, follow_up_days):
            fills_end = int(escalation_day)
            fill_day = int(escalation_day)
            while fill_day < follow_up_days:
                writer.pharmacy_claim(person_id, day(index, fill_day), "TRIPLE_SINGLE_INHALER", 30, 1, np.nan, 520)
                fill_day += 30 + int(rng.exponential(5))
    fill_day = 0
    while fill_day < max(1, fills_end):
        writer.pharmacy_claim(person_id, day(index, fill_day), treatment, 30, 1, np.nan,
                              {"LAMA_LABA": 410, "ICS_LABA": 330, "TRIPLE_SINGLE_INHALER": 520}[treatment])
        if rng.random() < 0.04:
            break
        fill_day += 30 + int(rng.exponential(6))

    for event_day in event_days:
        event_date = day(index, event_day)
        if rng.random() < sigmoid(-1.2 + 0.5 * severity):
            writer.medical_claim(person_id, event_date, "inpatient", "J441", "J9601", amount=rng.gamma(6, 2300))
        else:
            writer.medical_claim(person_id, event_date, rng.choice(["outpatient", "emergency"], p=[0.7, 0.3]), "J441",
                                 amount=rng.gamma(4, 150))
            writer.pharmacy_claim(person_id, event_date, "ORAL_CORTICOSTEROID", 5, 10, 20, rng.gamma(2, 8))
            if rng.random() < 0.5:
                writer.pharmacy_claim(person_id, event_date, "RESPIRATORY_ANTIBIOTIC", 7, 14, np.nan, rng.gamma(2, 10))
    appendicitis_day = min(rng.exponential(365 / (0.025 * np.exp(0.3 * severity + 0.9 * current))), 365 * 40)
    if appendicitis_day < follow_up_days:
        writer.medical_claim(person_id, day(index, appendicitis_day), "inpatient", "K3580", amount=rng.gamma(6, 2000))
    for _ in range(rng.poisson(4 * follow_up_days / 365)):
        writer.medical_claim(person_id, day(index, rng.uniform(1, max(2, follow_up_days))), "outpatient", "J449",
                             amount=rng.gamma(4, 40))

    writer.truth.append({"personId": person_id, "population": "COPD", "trueSmokingStatus": smoking, "latentSeverity": severity,
                         "trueEosinophils": eosinophils, "assignedTreatment": treatment, "prevalentUser": prevalent_user,
                         "trueHazardRatioVsLamaLaba": hazard_ratio})


def simulate_lupus_person(writer, rng, person_id, parameters):
    settings = parameters["simulation"]
    start, end = enrollment_window(rng, parameters)
    writer.enrollment.append((person_id, start, end))
    span = (end - start).days
    if span < 400:
        writer.persons.append((person_id, int(start.year - rng.integers(20, 60)), "F", pd.NaT))
        return
    index = day(start, 365 + rng.uniform(0, span - 395))
    age = int(np.clip(rng.normal(42, 12), 18, 75))
    sex = rng.choice(["F", "M"], p=[0.9, 0.1])
    activity = rng.normal()
    nephritis = int(rng.random() < 0.25)
    baseline_steroid = float(np.clip(5 + 3 * activity + rng.normal(0, 1), 0, 40))
    hydroxychloroquine = rng.random() < 0.85
    prior_flares = rng.poisson(np.exp(-1.2 + 0.7 * activity))
    biologic = rng.random() < sigmoid(-0.3 + 0.4 * activity + 0.08 * (baseline_steroid - 5) - 0.6 * nephritis)
    route = rng.choice(["INTRAVENOUS", "SUBCUTANEOUS"], p=[0.45, 0.55]) if biologic else None
    conventional = None if biologic else rng.choice(["MYCOPHENOLATE", "AZATHIOPRINE", "METHOTREXATE"],
                                                    p=[0.6 if nephritis else 0.35, 0.3, 0.1 if nephritis else 0.35])
    writer.persons.append((person_id, int(index.year - age), sex, pd.NaT))
    baseline_start = day(index, -365)

    def baseline_date():
        return day(baseline_start, rng.uniform(0, 364))

    for _ in range(rng.integers(2, 6)):
        writer.medical_claim(person_id, baseline_date(), "outpatient", "M3214" if nephritis else rng.choice(["M329", "M3210"]),
                             specialty="RHEUMATOLOGY", amount=rng.gamma(4, 60))
    for _ in range(prior_flares):
        writer.medical_claim(person_id, baseline_date(), "inpatient", "M3210", amount=rng.gamma(6, 2800))
    for _ in range(rng.poisson(np.exp(-0.5 + 0.5 * activity))):
        writer.medical_claim(person_id, baseline_date(), "emergency", "M329", amount=rng.gamma(4, 300))
    if hydroxychloroquine:
        for month in range(12):
            writer.pharmacy_claim(person_id, day(baseline_start, 30 * month + rng.uniform(0, 5)), "HYDROXYCHLOROQUINE", 30, 60, 200, 25)
    for month in range(12):
        dose = max(0.0, baseline_steroid + rng.normal(0, 1))
        if dose > 0:
            writer.pharmacy_claim(person_id, day(baseline_start, 30 * month + rng.uniform(0, 5)), "ORAL_CORTICOSTEROID", 30,
                                  30, round(dose, 1), 12)
    for _ in range(rng.integers(2, 6)):
        writer.medical_claim(person_id, baseline_date(), "outpatient", rng.choice(NOISE_CODES), amount=rng.gamma(4, 35))

    follow_up_end = min(day(index, parameters["followUpDays"]), end, parameters["dataEndDate"])
    follow_up_days = (follow_up_end - index).days
    flare_rate = 0.35 * np.exp(0.7 * activity + 0.6 * nephritis + 0.03 * (baseline_steroid - 5))
    if biologic:
        flare_rate *= settings["trueHazardRatioBiologicSevereFlare"]
    elapsed = 0.0
    while True:
        elapsed += rng.exponential(365 / flare_rate)
        if elapsed >= follow_up_days:
            break
        writer.medical_claim(person_id, day(index, max(1, elapsed)), "inpatient", "M3214" if nephritis else "M3210",
                             amount=rng.gamma(6, 2800))
    for _ in range(rng.poisson(np.exp(-0.5 + 0.5 * activity) * follow_up_days / 365)):
        writer.medical_claim(person_id, day(index, rng.uniform(1, max(2, follow_up_days))), "emergency", "M329", amount=rng.gamma(4, 300))
    for _ in range(rng.poisson(6 * follow_up_days / 365)):
        writer.medical_claim(person_id, day(index, rng.uniform(1, max(2, follow_up_days))), "outpatient", "M329",
                             specialty="RHEUMATOLOGY", amount=rng.gamma(4, 60))

    discontinuation_rate = {"INTRAVENOUS": 0.30, "SUBCUTANEOUS": 0.45}.get(route, 0.50)
    discontinuation_day = min(rng.exponential(365 / discontinuation_rate), 365 * 40)
    therapy_end = min(follow_up_days, discontinuation_day)
    if biologic and route == "INTRAVENOUS":
        infusion_days = [0, 14, 28] + list(range(56, int(therapy_end) + 1, 28))
        for infusion_day in [d for d in infusion_days if d < max(1, therapy_end)]:
            writer.medical_claim(person_id, day(index, infusion_day + rng.integers(0, 4)), "outpatient", "M329",
                                 procedure="SYNJ2001", specialty="INFUSION", amount=rng.gamma(20, 200))
    else:
        drug_class = "ANTI_BLYS_SUBCUTANEOUS" if biologic else conventional
        fill_day = 0.0
        while fill_day < max(1, therapy_end):
            writer.pharmacy_claim(person_id, day(index, fill_day), drug_class, 28 if biologic else 30, 4 if biologic else 60, np.nan,
                                  4100 if biologic else 180)
            fill_day += (28 if biologic else 30) + rng.exponential(5)
    reduction = 1.0 + (settings["trueSteroidReductionBiologicMgPerDay"] if biologic else 0.0)
    for month in range(int(follow_up_days // 30)):
        dose = max(0.0, baseline_steroid - reduction * min(1, month / 6) + 0.5 * activity * min(1, month / 6) + rng.normal(0, 1))
        if dose > 0:
            writer.pharmacy_claim(person_id, day(index, 30 * month + rng.uniform(0, 5)), "ORAL_CORTICOSTEROID", 30, 30, round(dose, 1), 12)

    writer.truth.append({"personId": person_id, "population": "LUPUS", "latentActivity": activity,
                         "assignedTreatment": "BIOLOGIC" if biologic else "CONVENTIONAL", "biologicRoute": route})


def simulate_source(parameters, rng):
    writer = ClaimsWriter()
    settings = parameters["simulation"]
    for number in range(settings["copdPersons"]):
        simulate_copd_person(writer, rng, f"P{number + 1:07d}", parameters)
    offset = settings["copdPersons"]
    for number in range(settings["lupusPersons"]):
        simulate_lupus_person(writer, rng, f"P{offset + number + 1:07d}", parameters)
    return writer.frames()
