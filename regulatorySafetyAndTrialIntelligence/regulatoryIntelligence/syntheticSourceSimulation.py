"""syntheticSourceSimulation.py

Author: Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

What it does
    Simulates three public-style regulatory sources in the file formats of the
    real public releases, so the same loaders read either the synthetic files or
    files downloaded from the public sites.

    FAERS-style quarterly extracts
        DEMO, DRUG, REAC and OUTC tables per quarter, dollar-sign delimited, with
        primaryid, caseid and caseversion. A share of cases receive follow-up
        versions in later quarters, so deduplication is required. Drug names are
        entered with the inconsistent spelling and strength suffixes seen in
        spontaneous reports. Product-event pairs listed in config/seededSignals.csv
        are reported more often than background from their start quarter.
    AACT-style trial registry
        studies, conditions, interventions, sponsors and facilities, pipe
        delimited, for neurology and oncology trials.
    Approval records
        one row per application with submission and action dates, review
        designations and review cycles, as compiled from public approval
        announcements.

    Product names are invented. Preferred terms are standard adverse event term
    names used only as labels.

Expected inputs
    Parameters, product catalog, seeded signals and a numpy random generator.

Expected outputs
    In-memory DataFrames, written by stage 01.

How to run
    Not run directly. Called by stage01_syntheticSourceGeneration/generateSyntheticRegulatorySources.py.
"""

import numpy as np
import pandas as pd

BACKGROUND_TERMS = ["Nausea", "Headache", "Fatigue", "Diarrhoea", "Dizziness", "Vomiting", "Rash", "Pyrexia", "Arthralgia",
                    "Dyspnoea", "Pain", "Insomnia", "Pruritus", "Asthenia", "Back pain", "Cough", "Anxiety", "Constipation",
                    "Decreased appetite", "Malaise", "Fall", "Pneumonia", "Urinary tract infection", "Drug ineffective",
                    "Off label use", "Weight decreased", "Abdominal pain", "Myalgia", "Oedema peripheral", "Anaemia",
                    "Thrombocytopenia", "Hypertension", "Somnolence", "Peripheral sensory neuropathy", "Colitis",
                    "Pneumonitis", "Hypothyroidism", "Transaminases increased", "Hepatic enzyme increased", "Myelitis",
                    "Papilloedema", "Post lumbar puncture syndrome", "Echocardiogram abnormal",
                    "Palmar-plantar erythrodysaesthesia syndrome"]
OUTCOME_CODES = ["DE", "LT", "HO", "DS", "CA", "RI", "OT"]


def quarter_start(quarter):
    year, number = int(quarter[:4]), int(quarter[-1])
    return pd.Timestamp(year=year, month=3 * (number - 1) + 1, day=1)


def misspell_names(names, rng):
    names = np.asarray(names, dtype=object)
    style = rng.choice(6, size=len(names), p=[0.55, 0.15, 0.15, 0.07, 0.04, 0.04])
    result = names.copy()
    result[style == 1] = [n.lower() for n in names[style == 1]]
    result[style == 2] = [n.title() for n in names[style == 2]]
    result[style == 3] = [f"{n} 100 MG" for n in names[style == 3]]
    result[style == 4] = [f"{n}." for n in names[style == 4]]
    result[style == 5] = [f"{n} (UNKNOWN STRENGTH)" for n in names[style == 5]]
    return result


def simulate_faers(parameters, catalog, seeded, rng):
    quarters = parameters["faersQuarters"]
    per_quarter = parameters["simulation"]["reportsPerQuarter"]
    background_drugs = [f"BACKGROUNDDRUG{number:03d}" for number in range(1, 301)]
    focus = catalog["productName"].tolist()
    all_drugs = np.array(focus + background_drugs, dtype=object)
    drug_weights = np.concatenate([np.full(len(focus), 3.0), rng.gamma(1.0, 1.0, len(background_drugs))])
    drug_weights = drug_weights / drug_weights.sum()
    term_weights = rng.gamma(1.5, 1.0, len(BACKGROUND_TERMS))
    term_weights = term_weights / term_weights.sum()
    seeded = seeded.assign(startIndex=seeded["startQuarter"].map(quarters.index),
                           termIndex=seeded["preferredTerm"].map(BACKGROUND_TERMS.index))
    seeded_by_product = {product: rows for product, rows in seeded.groupby("productName")}

    output = {}
    case_counter = 10_000_000
    open_cases = {}
    for quarter_index, quarter in enumerate(quarters):
        start = quarter_start(quarter)
        caseids = np.arange(case_counter + 1, case_counter + per_quarter + 1)
        case_counter += per_quarter
        suspects = rng.choice(all_drugs, size=per_quarter, p=drug_weights)
        term_draws = rng.choice(len(BACKGROUND_TERMS), size=(per_quarter, 3), p=term_weights)
        term_counts = rng.integers(1, 4, per_quarter)
        concomitant_draws = rng.integers(0, len(background_drugs), (per_quarter, 2))
        concomitant_counts = rng.integers(0, 3, per_quarter)
        ages = np.clip(rng.normal(55, 20, per_quarter), 0, 99).astype(int)
        sexes = rng.choice(["F", "M", "UNK"], size=per_quarter, p=[0.55, 0.42, 0.03])
        outcomes = rng.choice(OUTCOME_CODES, size=per_quarter, p=[0.05, 0.05, 0.30, 0.05, 0.01, 0.04, 0.50])
        lags = rng.integers(10, 200, per_quarter)
        seeded_draws = rng.random((per_quarter, 4))
        stimulated_draws = rng.random(per_quarter)
        new_cases = {}
        for k in range(per_quarter):
            terms = {BACKGROUND_TERMS[t] for t in term_draws[k, :term_counts[k]]}
            rows = seeded_by_product.get(suspects[k])
            if rows is not None:
                for position, row in enumerate(rows.itertuples()):
                    if row.startIndex <= quarter_index:
                        probability = min(0.5, 2.0 * term_weights[row.termIndex] * (row.relativeReportingRate - 1.0))
                        if seeded_draws[k, position % 4] < probability:
                            terms.add(row.preferredTerm)
            if suspects[k] == "CANABIDEX" and quarter_index >= quarters.index("2023Q1") and stimulated_draws[k] < 0.12:
                terms.add("Hepatic enzyme increased")
            new_cases[int(caseids[k])] = {
                "suspect": suspects[k], "concomitant": [background_drugs[d] for d in concomitant_draws[k, :concomitant_counts[k]]],
                "terms": sorted(terms), "age": int(ages[k]), "sex": sexes[k], "outcome": outcomes[k], "version": 1,
                "event": start - pd.Timedelta(days=int(lags[k]))}
        follow_ids = [caseid for caseid in open_cases if rng.random() < parameters["simulation"]["followUpVersionProbability"]]
        for caseid in follow_ids:
            case = open_cases[caseid]
            case["version"] += 1
            if rng.random() < 0.3:
                case["terms"] = sorted(set(case["terms"]) | {BACKGROUND_TERMS[rng.choice(len(BACKGROUND_TERMS), p=term_weights)]})
        reported = list(new_cases.items()) + [(caseid, open_cases[caseid]) for caseid in follow_ids]
        demo, drug, reac, outc = [], [], [], []
        fda_offsets = rng.integers(0, 89, len(reported))
        report_types = rng.choice(["EXP", "PER", "DIR"], size=len(reported), p=[0.7, 0.2, 0.1])
        report_countries = rng.choice(["US", "GB", "DE", "JP", "FR"], size=len(reported))
        for position, (caseid, case) in enumerate(reported):
            primary_id = int(f"{caseid}{case['version']}")
            demo.append((primary_id, caseid, case["version"], "I" if case["version"] == 1 else "F", case["event"].strftime("%Y%m%d"),
                         (start + pd.Timedelta(days=int(fda_offsets[position]))).strftime("%Y%m%d"), report_types[position],
                         case["age"], "YR", case["sex"], report_countries[position]))
            for sequence, (name, role) in enumerate([(case["suspect"], "PS")] + [(n, "C") for n in case["concomitant"]], start=1):
                drug.append((primary_id, caseid, sequence, role, name))
            for term in case["terms"]:
                reac.append((primary_id, caseid, term))
            outc.append((primary_id, caseid, case["outcome"]))
        drug_frame = pd.DataFrame(drug, columns=["primaryid", "caseid", "drug_seq", "role_cod", "prod_ai"])
        drug_frame.insert(4, "drugname", misspell_names(drug_frame["prod_ai"].to_numpy(), rng))
        drug_frame.loc[rng.random(len(drug_frame)) < 0.3, "prod_ai"] = ""
        output[quarter] = {
            "DEMO": pd.DataFrame(demo, columns=["primaryid", "caseid", "caseversion", "i_f_code", "event_dt", "fda_dt", "rept_cod",
                                                "age", "age_cod", "sex", "occr_country"]),
            "DRUG": drug_frame,
            "REAC": pd.DataFrame(reac, columns=["primaryid", "caseid", "pt"]),
            "OUTC": pd.DataFrame(outc, columns=["primaryid", "caseid", "outc_cod"])}
        keep = rng.random(len(open_cases) + len(new_cases)) < 0.7
        merged = list(open_cases.items()) + list(new_cases.items())
        open_cases = dict(item for item, kept in zip(merged, keep) if kept)
        if len(open_cases) > 20000:
            open_cases = dict(list(open_cases.items())[-20000:])
    return output


def simulate_approvals(parameters, catalog, rng):
    count = parameters["simulation"]["approvalApplications"]
    cutoff = pd.Timestamp(parameters["approvalDataCutoff"])
    rows = []
    for number in range(count):
        area = rng.choice(["neurology", "oncology", "other"], p=[0.25, 0.35, 0.40])
        priority = rng.random() < {"neurology": 0.45, "oncology": 0.70, "other": 0.35}[area]
        orphan = rng.random() < {"neurology": 0.55, "oncology": 0.50, "other": 0.20}[area]
        breakthrough = priority and rng.random() < 0.45
        accelerated = area == "oncology" and rng.random() < 0.35
        submitted = pd.Timestamp("2012-01-01") + pd.Timedelta(days=int(rng.uniform(0, 12.5 * 365)))
        goal_months = 8 if priority else 12
        first_cycle = rng.random() < (0.80 if breakthrough else 0.68)
        months = goal_months + rng.normal(-0.2 if breakthrough else 0.0, 0.6)
        cycles = 1
        if not first_cycle:
            cycles = 2 if rng.random() < 0.8 else 3
            months += sum(rng.uniform(8, 20) for _ in range(cycles - 1))
        if rng.random() < 0.05:
            months = np.inf
        action = submitted + pd.Timedelta(days=int(months * 30.44)) if np.isfinite(months) else pd.NaT
        approved = pd.notna(action) and action <= cutoff
        rows.append({"applicationNumber": f"SYN{700000 + number}", "therapeuticArea": area,
                     "sponsorClass": rng.choice(["large pharma", "mid-size biotech", "small biotech"], p=[0.4, 0.35, 0.25]),
                     "submissionReceivedDate": submitted.date().isoformat(),
                     "approvalDate": action.date().isoformat() if approved else "",
                     "priorityReview": int(priority), "orphanDesignation": int(orphan), "breakthroughTherapy": int(breakthrough),
                     "acceleratedApproval": int(accelerated and approved), "reviewCycles": cycles if approved else np.nan,
                     "completeResponseLetters": cycles - 1 if approved else np.nan})
    return pd.DataFrame(rows)


def simulate_trials(parameters, rng):
    count = parameters["simulation"]["registeredTrials"]
    conditions = {"neurology": ["Spinal Muscular Atrophy", "Amyotrophic Lateral Sclerosis", "Friedreich Ataxia", "Dravet Syndrome",
                                "Lennox-Gastaut Syndrome", "Narcolepsy", "Multiple Sclerosis"],
                  "oncology": ["Non-Small Cell Lung Cancer", "Breast Cancer", "Melanoma", "Acute Myeloid Leukemia",
                               "Small Cell Lung Cancer", "Colorectal Cancer"]}
    countries = ["United States", "Canada", "United Kingdom", "Germany", "France", "Spain", "Italy", "Japan", "China", "Australia"]
    studies, condition_rows, interventions, sponsors, facilities = [], [], [], [], []
    for number in range(count):
        nct = f"NCT9{number:07d}"
        area = rng.choice(["neurology", "oncology"], p=[0.4, 0.6])
        condition = rng.choice(conditions[area])
        rare = condition in conditions["neurology"][:5]
        phase = rng.choice(["PHASE1", "PHASE1/PHASE2", "PHASE2", "PHASE3", "PHASE4"], p=[0.2, 0.1, 0.35, 0.25, 0.1])
        agency = rng.choice(["INDUSTRY", "OTHER", "NIH"], p=[0.6, 0.35, 0.05])
        start = pd.Timestamp(f"{parameters['trialLandscapeStartYear']}-01-01") + pd.Timedelta(days=int(rng.uniform(0, 9.5 * 365)))
        sites = max(1, int(rng.lognormal(np.log({"PHASE1": 3, "PHASE1/PHASE2": 6, "PHASE2": 12, "PHASE3": 45, "PHASE4": 15}[phase]), 0.7)))
        if rare:
            sites = max(1, int(sites * 0.6))
        enrolment_rate = rng.lognormal(np.log(0.25 if rare else 0.6), 0.5)
        target = int({"PHASE1": 40, "PHASE1/PHASE2": 60, "PHASE2": 120, "PHASE3": 450, "PHASE4": 300}[phase] * (0.4 if rare else 1.0)
                     * rng.lognormal(0, 0.4))
        months = max(3.0, target / (enrolment_rate * sites))
        primary_completion = start + pd.Timedelta(days=int(months * 30.44))
        today = pd.Timestamp("2024-12-31")
        status = "COMPLETED" if primary_completion < today - pd.Timedelta(days=90) else "RECRUITING"
        if status == "COMPLETED" and rng.random() < 0.08:
            status = "TERMINATED"
        enrollment = target if status != "TERMINATED" else int(target * rng.uniform(0.1, 0.6))
        studies.append({"nct_id": nct, "study_type": "INTERVENTIONAL", "phase": phase, "overall_status": status,
                        "start_date": start.date().isoformat(),
                        "primary_completion_date": primary_completion.date().isoformat() if status != "RECRUITING" else "",
                        "enrollment": enrollment, "enrollment_type": "ACTUAL" if status != "RECRUITING" else "ESTIMATED"})
        condition_rows.append({"id": number + 1, "nct_id": nct, "name": condition, "downcase_name": condition.lower()})
        interventions.append({"id": number + 1, "nct_id": nct, "intervention_type": rng.choice(["DRUG", "BIOLOGICAL", "GENETIC"],
                                                                                               p=[0.7, 0.25, 0.05]),
                              "name": f"Investigational product {number % 500:03d}"})
        sponsors.append({"id": number + 1, "nct_id": nct, "agency_class": agency, "lead_or_collaborator": "lead",
                         "name": f"{'Pharma' if agency == 'INDUSTRY' else 'Academic'} sponsor {number % 150:03d}"})
        for site in range(sites):
            facilities.append({"id": len(facilities) + 1, "nct_id": nct, "status": "", "name": f"Site {site + 1}",
                               "city": "", "state": "", "country": rng.choice(countries, p=[0.4] + [0.6 / 9] * 9)})
    return {"studies": pd.DataFrame(studies), "conditions": pd.DataFrame(condition_rows), "interventions": pd.DataFrame(interventions),
            "sponsors": pd.DataFrame(sponsors), "facilities": pd.DataFrame(facilities)}
