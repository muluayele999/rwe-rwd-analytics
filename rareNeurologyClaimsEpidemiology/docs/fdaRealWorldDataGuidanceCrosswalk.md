# FDA Real-World Data Guidance Crosswalk

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

This page maps the repository against the FDA guidance for industry *Real-World Data: Assessing Electronic Health Records and Medical Claims Data To Support Regulatory Decision-Making for Drug and Biological Products* (final, July 2024, docket FDA-2020-D-2307). For each section of the guidance it records what FDA asks a sponsor to do or document, where this repository does it, and what is missing.

## How to read this page

The guidance is written for clinical studies that support a decision on effectiveness or safety. This repository is a descriptive epidemiology and patient-journey study: it estimates how many patients there are, how they are diagnosed and how they are treated. It makes no comparison between treatments. Sections on comparators, confounding and effect modification therefore apply only in part, and the table says so.

The data are synthetic. Every gap that comes from using generated data in place of licensed data is marked "synthetic data". Every other gap is a real limit of the repository as built.

Status codes: **Met** (done and documented), **Partly met**, **Not met**, **Not applicable**.

## Section III. General considerations

| FDA asks | Where it is done | Status | Gap |
|---|---|---|---|
| A protocol and statistical analysis plan written before the study starts, with design elements and their ascertainment defined in advance | `docs/protocolAndStatisticalAnalysisPlan.md`, version 1.0; versions and the freeze label are recorded in `config/studyParameters.json` and printed on the report title page | Partly met | The protocol is not registered or time-stamped before data access. A real study would register it in a public observational study registry and submit it to FDA before the data are analyzed |
| A final report that states how each design element was ascertained, including validation | `outputs/report/rareNeurologyEpidemiologyTflReport.docx`: every TFL names its SAP section and producing script, and the footnotes state the method and its caveats | Partly met | The report holds TFLs only. There is no written study report with a discussion of results, limitations and deviations from the protocol |

## Section IV. Data sources

| Guidance section | FDA asks | Where it is done | Status | Gap |
|---|---|---|---|---|
| IV | List every proposed source and its limitations, since the records were not built for research | `docs/dataSourceProfiles.md` covers each synthetic source, the real data type it imitates, and what that type lacks | Met | |
| IV.A Relevance | Justify the choice of source and time frame; describe the care setting; discuss generalizability | `docs/dataSourceProfiles.md`, "Choosing a source"; SAP section 2 sets data from 2016 and a study period of 2019 to 2024 | Partly met | No comparison of the study population with the US population. The commercial-style source stops at age 64, which leaves out most of the Medicare population and matters for ALS |
| IV.B.1 Enrollment and capture of care | Define continuity of coverage and of care; show exposures and outcomes are captured; report the distribution of follow-up | Enrollment spans merged with a 45-day gap allowance (`allowedEnrollmentGapDays`); open-claims observation inferred from claim activity (`openClaimsActivityGapDays`); events outside enrollment checked in L01; median look-back days in T02 | Partly met | The full distribution of follow-up time is not reported as its own table |
| IV.B.2 Linkage | Describe each linked source, the linkage method and its accuracy; handle duplicate or fragmented records | Each source is analyzed separately. Duplicate claim rows are detected and removed in stage 02 (L01) | Partly met | The "All sources" rows pool three sources on the assumption that no patient appears in more than one. With licensed data, a person can sit in two vendors' files, and pooling without privacy-preserving token linkage double counts them |
| IV.B.3 Common data models | Check that needed elements exist in the data model and whether they are required; handle gaps | Three vendor layouts are mapped by `R/vendorLayoutAdapters.R` to one five-table model described in `docs/architecture.md`. Missing elements, such as death in two layouts, are recorded per source | Partly met | The model is the repository's own, not OMOP or Sentinel. Mapping accuracy is shown only through row counts by stage in `outputs/logs/` |
| IV.B.4 Computable phenotypes | Give the phenotype with its metadata, clinical rationale and validation, in a format a computer can process | `config/phenotypeCodeLists.csv` lists every code with its role (qualifying diagnosis, presenting symptom, therapy, genetic confirmation); rationale in SAP sections 4.1 to 4.3; validation in T03 and T04 | Met | Code lists carry no clinical reviewer sign-off and no release version of their own |
| IV.B.5 Unstructured data and AI | Specify any algorithm, its source data, whether it is supervised, and its validation metrics | No unstructured data are used | Not applicable | Severity measures such as SMA type or ALS functional scores live in clinical notes. A study that needs them would add an NLP step and validate it as this section asks |
| IV.C Missing data | Explain why data are missing; describe missingness; run sensitivity analyses; justify proxies | Missing sex and birth year checked in L01; birth date imputed to 1 July of the birth year; death day imputed to the 15th of the month; the sources that do not record death are named in T12 | Partly met | No sensitivity analysis for the imputations and no description of missingness over time |
| IV.D Validation | Define study variables conceptually and operationally; choose which to validate; pre-specify the reference standard, sampling and metrics; consider quantitative bias analysis | Conceptual and code-based definitions in SAP section 4. T03: positive predictive value against genetic test results with exact binomial intervals. T04: positive predictive value and sensitivity against the simulated truth | Partly met | The genetic reference standard exists only for patients who were tested, which favors clearer cases (verification bias). There is no chart review, no validation for Lennox-Gastaut syndrome, which has no single confirmatory test, and no quantitative bias analysis. T04 is possible only with synthetic data |

## Section V. Study design elements

| Guidance section | FDA asks | Where it is done | Status | Gap |
|---|---|---|---|---|
| V | Set the study question first, then choose the source and design | SAP section 1 states the objectives before the design in section 2 | Met | |
| V.A Time periods | Define every period, including washout and follow-up, and show that data are available for each | Data period 2016 to 2024; study period 2019 to 2024; 365-day look-back washout; 1,095-day symptom look-back; follow-up ends at the end of observation, death or 31 December 2024 (SAP sections 2, 4.4, 7) | Met | T08 notes that symptom look-back is cut short when observation starts late, which shortens the longest delays |
| V.B Study population | Give operational inclusion and exclusion criteria and validate the key ones | T01 shows the count after each criterion, by condition and source; ALS restricted to ages 18 and over | Met | |
| V.C Exposure | Define product, route, timing and duration; show the source can identify the product by NDC or HCPCS; handle gaps and dose; validate exposure | `config/therapyCodeCrosswalk.csv` maps NDC codes (pharmacy benefit) and HCPCS-type codes (medical benefit, for intrathecal and intravenous products) to therapy classes. T11 measures intrathecal maintenance intervals against the 120 ± 30 day schedule after four loading doses | Partly met | Drug codes are placeholders (synthetic data). Days supply, gaps and persistence on oral therapy are not analyzed, and no dose is derived. Exposure is not checked against a reference source. Newly approved products are often billed under unclassified codes before a product-specific code exists, and a real study would need to search for those |
| V.C.7 Comparator | Define the comparator and show the groups are comparable | No comparison between treatments | Not applicable | |
| V.D Outcomes | Confirm the source captures each outcome independently of exposure; define it conceptually and in code; validate it | Outcomes are diagnosis (for incidence), first therapy and death. Diagnosis is validated as above | Partly met | Treatment start is taken as recorded, with no validation |
| V.D.4 Mortality | Ascertain death through linkage to vital statistics, since routine data often miss it | Death comes from the one source that records it (Optum-style, month only), and survival in T12 is restricted to that source | Partly met | No linkage to the National Death Index or another vital-statistics source. In sources without death, a patient who dies simply leaves the data, which is why ALS prevalence rises in the MarketScan-style source in T07 |
| V.E Covariates | Assess how well confounders and effect modifiers are captured; validate key covariates | Age and sex are described in T02; results are shown by source and by condition | Not applicable (descriptive study) | Claims carry no race or ethnicity in these layouts, so differences by those factors cannot be examined. Repository 2 covers confounding control for a comparative study |

## Section VI. Data quality during accrual, curation and transformation

| Guidance section | FDA asks | Where it is done | Status | Gap |
|---|---|---|---|---|
| VI.A Characterizing data | Report completeness, accuracy and plausibility, with automated data-quality reports covering retrieval, duplicates, coding changes, mapping and the final dataset | L01 lists 40 automated checks with protocol thresholds; L02 holds example failing records; row counts at each stage are in `outputs/logs/`; the freeze is blocked if a check fails | Partly met | No check for changes in code sets over the study period (annual ICD-10-CM updates) and no trend of missingness by year |
| VI.B QA/QC plan | Describe the QA/QC plan in the protocol; make QC reproducible; include clinical input | SAP sections 3 and 9; unit tests run before every pipeline run; each stage runs in its own R process and reads only the files earlier stages wrote | Partly met | No independent double programming in this repository (repository 3 shows that process) and no recorded clinical review |
| VI.C Data management | Document every retrieval and transformation step through to the final report; check for duplicated patients; annotate programs for review | Every script opens with what it does, its inputs and outputs, and how to run it. The frozen dataset is read-only, fingerprinted with SHA-256 in `freezeManifest.json`, and checked at the start of every analysis stage. Session information and run times are logged | Partly met | Disclosure control is applied to the outputs but not to console output. Stage 06 prints intermediate rows before suppression. Version control records who changed code, but there is no audit trail of who ran which analysis |

## What a submission-grade version would add

1. Licensed data from a source chosen for the question, with a documented feasibility count before the protocol is final.
2. A protocol and SAP registered before data access and shared with FDA.
3. Chart review on a sampled set of cases, blinded and with agreement statistics, as the reference standard for each case definition, followed by quantitative bias analysis.
4. Linkage to a vital-statistics source for death, and token-based linkage before any pooling across vendors.
5. Independent double programming of the key TFLs, with discrepancies logged and resolved.
6. Disclosure control on every artifact that leaves the secure environment, including logs.
7. A full study report with results, limitations and protocol deviations, together with the data-quality reports from section VI.

## Source

US Food and Drug Administration. *Real-World Data: Assessing Electronic Health Records and Medical Claims Data To Support Regulatory Decision-Making for Drug and Biological Products. Guidance for Industry.* July 2024. Available from the FDA guidance documents search page.
