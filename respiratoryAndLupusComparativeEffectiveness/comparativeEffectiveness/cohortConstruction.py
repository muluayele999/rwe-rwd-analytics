"""cohortConstruction.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Builds the two new-user, active-comparator cohorts from the claims tables
    (SAP section 4) and attaches baseline covariates and follow-up outcomes.

    COPD
        Index: first fill of LAMA/LABA, ICS/LABA or single-inhaler triple therapy.
        New user: no fill of any long-acting bronchodilator or inhaled steroid
        (alone or combined) in the 365 days before index. Same-day initiation of
        two classes is excluded. Requires 365 days of continuous enrollment, a
        COPD diagnosis in baseline (one inpatient or two outpatient claims on
        different dates) and age 40 or over.
    Lupus
        Index: first anti-BLyS exposure (subcutaneous pharmacy fill or the
        intravenous HCPCS code on a medical claim) or first conventional
        immunosuppressant fill (mycophenolate, azathioprine, methotrexate).
        Requires 365 days of continuous enrollment, an SLE diagnosis in baseline
        and age 18 or over.

    Baseline covariates come from the 365 days before index. Follow-up starts the
    day after index and ends at 365 days, disenrollment, death or the data end,
    whichever comes first. Exposure is analysed as initiated.

Expected inputs
    Raw claims tables and note-level smoking status from stages 01 and 02.

Expected outputs
    In-memory cohort tables, attrition counts and the high-dimensional
    candidate code table, written by stage 03.

How to run
    Not run directly. Called by stage03_cohortConstruction/buildNewUserActiveComparatorCohorts.py.
"""

import numpy as np
import pandas as pd

COPD_INDEX_CLASSES = ["LAMA_LABA", "ICS_LABA", "TRIPLE_SINGLE_INHALER"]
COPD_ANY_MAINTENANCE = COPD_INDEX_CLASSES + ["LAMA", "LABA", "ICS"]
CONVENTIONAL_CLASSES = ["MYCOPHENOLATE", "AZATHIOPRINE", "METHOTREXATE"]


def within(frame, date_column, start, end):
    return frame[(frame[date_column] >= start) & (frame[date_column] <= end)]


def attach_window(events, cohort, date_column, start_offset, end_column=None, end_offset=None):
    joined = events.merge(cohort[["personId", "indexDate", "followUpEnd"]], on="personId")
    start = joined["indexDate"] + pd.to_timedelta(start_offset, unit="D")
    end = joined[end_column] if end_column else joined["indexDate"] + pd.to_timedelta(end_offset, unit="D")
    return joined[(joined[date_column] >= start) & (joined[date_column] <= end)].copy()


def apply_enrollment_and_age(candidates, persons, enrollment, parameters, minimum_age):
    spans = enrollment.merge(candidates[["personId", "indexDate"]], on="personId")
    lookback_start = spans["indexDate"] - pd.Timedelta(days=parameters["baselineDays"])
    covered = spans[(spans["enrollmentStart"] <= lookback_start) & (spans["enrollmentEnd"] >= spans["indexDate"])]
    candidates = candidates.merge(covered[["personId", "enrollmentEnd"]], on="personId", how="left")
    candidates["continuousEnrollment"] = candidates["enrollmentEnd"].notna()
    candidates = candidates.merge(persons, on="personId", how="left")
    candidates["age"] = candidates["indexDate"].dt.year - candidates["birthYear"]
    candidates["meetsAge"] = candidates["age"] >= minimum_age
    candidates["followUpEnd"] = pd.concat([
        candidates["indexDate"] + pd.Timedelta(days=parameters["followUpDays"]),
        candidates["enrollmentEnd"], candidates["deathDate"].fillna(parameters["dataEndDate"]),
        pd.Series(parameters["dataEndDate"], index=candidates.index)], axis=1).min(axis=1)
    return candidates


def diagnosis_in_baseline(medical, cohort, codes, parameters):
    claims = medical[medical["diagnosisCode1"].isin(codes) | medical["diagnosisCode2"].isin(codes)]
    claims = attach_window(claims, cohort, "serviceDate", -parameters["baselineDays"], end_offset=-1)
    inpatient = claims[claims["setting"] == "inpatient"].groupby("personId").size()
    outpatient_days = claims[claims["setting"] != "inpatient"].groupby("personId")["serviceDate"].nunique()
    qualified = set(inpatient[inpatient >= 1].index) | set(outpatient_days[outpatient_days >= 2].index)
    return cohort["personId"].isin(qualified)


def count_in_window(events, cohort, date_column, start_offset, end_offset, name):
    windowed = attach_window(events, cohort, date_column, start_offset, end_offset=end_offset)
    return cohort["personId"].map(windowed.groupby("personId").size()).fillna(0).astype(int).rename(name)


def flag_code(medical, cohort, codes, parameters, name):
    claims = medical[medical["diagnosisCode1"].isin(codes) | medical["diagnosisCode2"].isin(codes)]
    return (count_in_window(claims, cohort, "serviceDate", -parameters["baselineDays"], -1, name) > 0).astype(int)


def exacerbation_events(medical, pharmacy, exacerbation_codes, window_days):
    claims = medical[medical["diagnosisCode1"].isin(exacerbation_codes)]
    severe = claims[claims["setting"] == "inpatient"][["personId", "serviceDate"]].assign(severity="severe")
    ambulatory = claims[claims["setting"] != "inpatient"][["personId", "serviceDate"]]
    treated = pharmacy[pharmacy["drugClass"].isin(["ORAL_CORTICOSTEROID", "RESPIRATORY_ANTIBIOTIC"])][["personId", "fillDate"]]
    paired = ambulatory.merge(treated, on="personId")
    gap = (paired["fillDate"] - paired["serviceDate"]).dt.days
    moderate = paired[(gap >= 0) & (gap <= window_days)][["personId", "serviceDate"]].drop_duplicates().assign(severity="moderate")
    events = pd.concat([severe, moderate]).sort_values(["personId", "serviceDate", "severity"])
    return events.drop_duplicates(["personId", "serviceDate"], keep="last").rename(columns={"serviceDate": "eventDate"})


def latest_note_status(notes, cohort, parameters, status_column):
    windowed = attach_window(notes, cohort, "noteDate", -parameters["baselineDays"], end_offset=-1)
    windowed = windowed[windowed[status_column] != "unknown"].sort_values(["personId", "noteDate"])
    latest = windowed.groupby("personId")[status_column].last()
    return cohort["personId"].map(latest).fillna("unknown")


def first_event_after_index(events, cohort, date_column):
    windowed = attach_window(events, cohort, date_column, 1, end_column="followUpEnd")
    return cohort["personId"].map(windowed.groupby("personId")[date_column].min())


def follow_up_cost(medical, pharmacy, cohort, medical_filter=None, pharmacy_classes=None):
    claims = medical if medical_filter is None else medical[medical_filter(medical)]
    medical_cost = attach_window(claims, cohort, "serviceDate", 1, end_column="followUpEnd").groupby("personId")["allowedAmount"].sum()
    total = cohort["personId"].map(medical_cost).fillna(0.0)
    if pharmacy_classes is not None:
        fills = pharmacy[pharmacy["drugClass"].isin(pharmacy_classes)]
        pharmacy_cost = attach_window(fills, cohort, "fillDate", 1, end_column="followUpEnd").groupby("personId")["allowedAmount"].sum()
        total = total + cohort["personId"].map(pharmacy_cost).fillna(0.0)
    return total


def build_copd_cohort(tables, notes, code_lists_lookup, parameters):
    medical, pharmacy, persons, enrollment = tables["medical"], tables["pharmacy"], tables["persons"], tables["enrollment"]
    attrition = [("Persons with any COPD maintenance fill", None)]
    maintenance = pharmacy[pharmacy["drugClass"].isin(COPD_INDEX_CLASSES)]
    first_fill = maintenance.groupby("personId")["fillDate"].min().rename("indexDate").reset_index()
    same_day = maintenance.merge(first_fill, on="personId")
    same_day = same_day[same_day["fillDate"] == same_day["indexDate"]].groupby("personId")["drugClass"].agg(lambda x: sorted(set(x)))
    cohort = first_fill.assign(treatment=first_fill["personId"].map(same_day))
    attrition[0] = (attrition[0][0], len(cohort))

    steps = []
    cohort["singleClassAtIndex"] = cohort["treatment"].map(len) == 1
    cohort["treatment"] = cohort["treatment"].map(lambda classes: classes[0])
    prior = pharmacy[pharmacy["drugClass"].isin(COPD_ANY_MAINTENANCE)]
    prior = attach_window(prior, cohort.assign(followUpEnd=cohort["indexDate"]), "fillDate", -parameters["baselineDays"], end_offset=-1)
    cohort["newUser"] = ~cohort["personId"].isin(prior["personId"])
    cohort = apply_enrollment_and_age(cohort, persons, enrollment, parameters, parameters["copdMinimumAge"])
    cohort["copdDiagnosis"] = diagnosis_in_baseline(medical, cohort, code_lists_lookup("copdDiagnosis"), parameters)
    for label, column in [("One maintenance class on the index date", "singleClassAtIndex"),
                          ("No long-acting maintenance fill in prior 365 days (new user)", "newUser"),
                          ("365 days continuous enrollment before index", "continuousEnrollment"),
                          ("COPD diagnosis in baseline", "copdDiagnosis"), ("Age 40 or over", "meetsAge")]:
        cohort = cohort[cohort[column]].copy()
        steps.append((label, len(cohort)))
    attrition += steps
    cohort = cohort.reset_index(drop=True)

    baseline = -parameters["baselineDays"]
    exacerbations = exacerbation_events(medical, pharmacy, code_lists_lookup("copdExacerbation"),
                                        parameters["exacerbationTreatmentWindowDays"])
    cohort["female"] = (cohort["sex"] == "F").astype(int)
    cohort["baselineModerateExacerbations"] = count_in_window(exacerbations[exacerbations["severity"] == "moderate"], cohort,
                                                               "eventDate", baseline, -1, "m")
    cohort["baselineSevereExacerbations"] = count_in_window(exacerbations[exacerbations["severity"] == "severe"], cohort,
                                                             "eventDate", baseline, -1, "s")
    for concept, name in [("heartFailure", "heartFailure"), ("diabetes", "diabetes"), ("depression", "depression"), ("asthma", "asthma")]:
        cohort[name] = flag_code(medical, cohort, code_lists_lookup(concept), parameters, name)
    labs = attach_window(tables["labs"], cohort, "resultDate", baseline, end_offset=-1).sort_values("resultDate")
    latest_eosinophils = cohort["personId"].map(labs.groupby("personId")["resultValue"].last())
    cohort["eosinophilGroup"] = np.where(latest_eosinophils.isna(), "missing",
                                         np.where(latest_eosinophils >= parameters["eosinophilThreshold"], "high", "low"))
    current_code = flag_code(medical, cohort, code_lists_lookup("smokingCurrentCode"), parameters, "c")
    former_code = flag_code(medical, cohort, code_lists_lookup("smokingFormerCode"), parameters, "f")
    cohort["smokingClaims"] = np.where(current_code == 1, "current", np.where(former_code == 1, "former", "unknown"))
    cohort["smokingNlp"] = latest_note_status(notes, cohort, parameters, "primaryStatus")
    cohort["smokingNlpSensitivity"] = latest_note_status(notes, cohort, parameters, "sensitivityStatus")
    oxygen = medical[medical["procedureCode"] == "E1390"]
    cohort["homeOxygen"] = (count_in_window(oxygen, cohort, "serviceDate", baseline, -1, "o") > 0).astype(int)
    spirometry = medical[medical["procedureCode"] == "94010"]
    cohort["spirometry"] = (count_in_window(spirometry, cohort, "serviceDate", baseline, -1, "p") > 0).astype(int)
    cohort["pulmonologyVisits"] = count_in_window(medical[medical["providerSpecialty"] == "PULMONOLOGY"], cohort, "serviceDate",
                                                  baseline, -1, "v")
    cohort["rescueInhalerFills"] = count_in_window(pharmacy[pharmacy["drugClass"] == "SABA"], cohort, "fillDate", baseline, -1, "r")
    baseline_cost = attach_window(medical, cohort, "serviceDate", baseline, end_offset=-1).groupby("personId")["allowedAmount"].sum()
    cohort["baselineMedicalCost"] = cohort["personId"].map(baseline_cost).fillna(0.0)

    cohort["followUpDays"] = (cohort["followUpEnd"] - cohort["indexDate"]).dt.days
    first_exacerbation = first_event_after_index(exacerbations, cohort, "eventDate")
    cohort["exacerbationEvent"] = first_exacerbation.notna().astype(int)
    cohort["timeToExacerbationDays"] = np.where(cohort["exacerbationEvent"] == 1,
                                                (first_exacerbation - cohort["indexDate"]).dt.days, cohort["followUpDays"])
    follow_up_exacerbations = attach_window(exacerbations, cohort, "eventDate", 1, end_column="followUpEnd")
    cohort["exacerbationCount"] = cohort["personId"].map(follow_up_exacerbations.groupby("personId").size()).fillna(0).astype(int)
    cohort["severeExacerbationCount"] = cohort["personId"].map(
        follow_up_exacerbations[follow_up_exacerbations["severity"] == "severe"].groupby("personId").size()).fillna(0).astype(int)
    appendicitis = medical[medical["diagnosisCode1"].isin(code_lists_lookup("negativeControlOutcome"))]
    first_appendicitis = first_event_after_index(appendicitis, cohort, "serviceDate")
    cohort["negativeControlEvent"] = first_appendicitis.notna().astype(int)
    cohort["timeToNegativeControlDays"] = np.where(cohort["negativeControlEvent"] == 1,
                                                   (first_appendicitis - cohort["indexDate"]).dt.days, cohort["followUpDays"])
    escalations = pharmacy[pharmacy["drugClass"] == "TRIPLE_SINGLE_INHALER"]
    first_triple = first_event_after_index(escalations, cohort, "fillDate")
    cohort["escalationToTripleDay"] = np.where((cohort["treatment"] != "TRIPLE_SINGLE_INHALER") & first_triple.notna(),
                                               (first_triple - cohort["indexDate"]).dt.days, np.nan)
    exacerbation_codes = code_lists_lookup("copdExacerbation")
    cohort["exacerbationRelatedCost"] = follow_up_cost(medical, pharmacy, cohort,
                                                       lambda m: m["diagnosisCode1"].isin(exacerbation_codes),
                                                       ["ORAL_CORTICOSTEROID", "RESPIRATORY_ANTIBIOTIC"])
    cohort["allCauseMedicalCost"] = follow_up_cost(medical, pharmacy, cohort)
    return cohort, pd.DataFrame(attrition, columns=["step", "persons"]).assign(cohort="COPD")


def high_dimensional_candidates(medical, pharmacy, cohort, parameters):
    """Baseline diagnosis codes and drug classes per person, for the high-dimensional propensity score."""
    windowed_medical = attach_window(medical, cohort, "serviceDate", -parameters["baselineDays"], end_offset=-1)
    diagnoses = pd.concat([windowed_medical[["personId", "diagnosisCode1"]].rename(columns={"diagnosisCode1": "code"}),
                           windowed_medical[["personId", "diagnosisCode2"]].rename(columns={"diagnosisCode2": "code"})]).dropna()
    diagnoses = diagnoses.assign(dimension="diagnosis")
    procedures = windowed_medical[["personId", "procedureCode"]].dropna().rename(columns={"procedureCode": "code"}).assign(dimension="procedure")
    windowed_pharmacy = attach_window(pharmacy, cohort, "fillDate", -parameters["baselineDays"], end_offset=-1)
    drugs = windowed_pharmacy[["personId", "drugClass"]].rename(columns={"drugClass": "code"}).assign(dimension="drug")
    combined = pd.concat([diagnoses, procedures, drugs])
    combined = combined[combined["code"].astype(str).str.len() > 0]
    return combined.groupby(["personId", "dimension", "code"]).size().rename("count").reset_index()


def persistence_days(exposure_dates, days_supply, grace_days, follow_up_days):
    """Days from index to discontinuation, defined as a gap longer than the days supplied plus the grace period."""
    covered_until = 0
    for offset, supply in zip(exposure_dates, days_supply):
        if offset > covered_until + grace_days:
            return covered_until, 1
        covered_until = max(covered_until, offset + supply)
    if covered_until + grace_days < follow_up_days:
        return covered_until, 1
    return follow_up_days, 0


def build_lupus_cohort(tables, code_lists_lookup, parameters):
    medical, pharmacy, persons, enrollment = tables["medical"], tables["pharmacy"], tables["persons"], tables["enrollment"]
    biologic_fills = pharmacy[pharmacy["drugClass"] == "ANTI_BLYS_SUBCUTANEOUS"][["personId", "fillDate"]].assign(
        route="SUBCUTANEOUS", daysSupply=28).rename(columns={"fillDate": "exposureDate"})
    biologic_infusions = medical[medical["procedureCode"] == "SYNJ2001"][["personId", "serviceDate"]].assign(
        route="INTRAVENOUS", daysSupply=28).rename(columns={"serviceDate": "exposureDate"})
    conventional = pharmacy[pharmacy["drugClass"].isin(CONVENTIONAL_CLASSES)][["personId", "fillDate", "daysSupply"]].assign(
        route="ORAL").rename(columns={"fillDate": "exposureDate"})
    exposures = pd.concat([biologic_fills.assign(group="BIOLOGIC"), biologic_infusions.assign(group="BIOLOGIC"),
                           conventional.assign(group="CONVENTIONAL")]).sort_values(["personId", "exposureDate"])
    first = exposures.groupby("personId").first().reset_index().rename(columns={"exposureDate": "indexDate", "group": "treatment"})
    attrition = [("Persons with any anti-BLyS or conventional immunosuppressant exposure", len(first))]
    cohort = apply_enrollment_and_age(first[["personId", "indexDate", "treatment", "route"]], persons, enrollment, parameters,
                                      parameters["lupusMinimumAge"])
    cohort["lupusDiagnosis"] = diagnosis_in_baseline(medical, cohort, code_lists_lookup("lupusDiagnosis"), parameters)
    for label, column in [("365 days continuous enrollment before index", "continuousEnrollment"),
                          ("SLE diagnosis in baseline", "lupusDiagnosis"), ("Age 18 or over", "meetsAge")]:
        cohort = cohort[cohort[column]].copy()
        attrition.append((label, len(cohort)))
    cohort = cohort.reset_index(drop=True)

    baseline = -parameters["baselineDays"]
    cohort["female"] = (cohort["sex"] == "F").astype(int)
    cohort["nephritis"] = flag_code(medical, cohort, code_lists_lookup("lupusNephritis"), parameters, "n")
    steroid = pharmacy[pharmacy["drugClass"] == "ORAL_CORTICOSTEROID"].copy()
    steroid["mgPerDay"] = steroid["strengthMg"] * steroid["quantity"] / steroid["daysSupply"]
    baseline_steroid = attach_window(steroid, cohort, "fillDate", -90, end_offset=-1).groupby("personId")["mgPerDay"].mean()
    cohort["baselineSteroidMgPerDay"] = cohort["personId"].map(baseline_steroid).fillna(0.0)
    cohort["hydroxychloroquine"] = (count_in_window(pharmacy[pharmacy["drugClass"] == "HYDROXYCHLOROQUINE"], cohort, "fillDate",
                                                    baseline, -1, "h") > 0).astype(int)
    lupus_codes = code_lists_lookup("lupusDiagnosis")
    flares = medical[(medical["setting"] == "inpatient") & medical["diagnosisCode1"].isin(lupus_codes)]
    cohort["baselineSevereFlares"] = count_in_window(flares, cohort, "serviceDate", baseline, -1, "f")
    cohort["baselineEmergencyVisits"] = count_in_window(medical[medical["setting"] == "emergency"], cohort, "serviceDate",
                                                        baseline, -1, "e")
    baseline_cost = attach_window(medical, cohort, "serviceDate", baseline, end_offset=-1).groupby("personId")["allowedAmount"].sum()
    cohort["baselineMedicalCost"] = cohort["personId"].map(baseline_cost).fillna(0.0)

    cohort["followUpDays"] = (cohort["followUpEnd"] - cohort["indexDate"]).dt.days
    first_flare = first_event_after_index(flares, cohort, "serviceDate")
    cohort["severeFlareEvent"] = first_flare.notna().astype(int)
    cohort["timeToSevereFlareDays"] = np.where(cohort["severeFlareEvent"] == 1, (first_flare - cohort["indexDate"]).dt.days,
                                               cohort["followUpDays"])
    late = attach_window(steroid, cohort, "fillDate", parameters["steroidSparingWindowStartDay"], end_column="followUpEnd")
    cohort["followUpSteroidMgPerDay"] = cohort["personId"].map(late.groupby("personId")["mgPerDay"].mean()).fillna(0.0)
    cohort["steroidSparingEvaluable"] = (cohort["followUpDays"] >= parameters["followUpDays"]).astype(int)
    cohort["steroidChangeMgPerDay"] = cohort["followUpSteroidMgPerDay"] - cohort["baselineSteroidMgPerDay"]

    on_drug = exposures.merge(cohort[["personId", "indexDate", "treatment", "followUpDays"]], on=["personId"], suffixes=("", "Index"))
    on_drug = on_drug[on_drug["group"] == on_drug["treatment"]]
    on_drug["offset"] = (on_drug["exposureDate"] - on_drug["indexDate"]).dt.days
    on_drug = on_drug[(on_drug["offset"] >= 0) & (on_drug["offset"] <= on_drug["followUpDays"])]
    persistence = on_drug.sort_values(["personId", "offset"]).groupby("personId").apply(
        lambda rows: persistence_days(rows["offset"].tolist(), rows["daysSupply"].tolist(), parameters["persistenceGraceDays"],
                                      int(rows["followUpDays"].iloc[0])), include_groups=False)
    cohort["persistenceDays"] = cohort["personId"].map(persistence.map(lambda value: value[0]))
    cohort["discontinued"] = cohort["personId"].map(persistence.map(lambda value: value[1]))
    inpatient = medical["setting"] == "inpatient"
    cohort["inpatientCost"] = follow_up_cost(medical[inpatient], pharmacy, cohort)
    cohort["allCauseMedicalCost"] = follow_up_cost(medical[medical["procedureCode"] != "SYNJ2001"], pharmacy, cohort)
    return cohort, pd.DataFrame(attrition, columns=["step", "persons"]).assign(cohort="Lupus")
