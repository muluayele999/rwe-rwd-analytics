# Talk Track

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

About eight minutes. Synthetic data in public formats.

## Opening

This is the kind of brief a sponsor or a CRO asks for when a product is in late development or just launched. What is showing up in spontaneous safety reports for our product and its class? How long do approvals take under each pathway? How crowded is the trial landscape, and how fast do trials in this disease actually enroll? Everything reads the public file formats, so the same code runs on the real FAERS and AACT downloads.

## Walkthrough

**Cleaning comes first.** A quarter of the rows are follow-up versions of cases already reported. Keeping the latest version per case takes 127,876 reports down to 96,000 cases. Drug names are free text, so strength and punctuation are stripped before anything is counted.

**Two criteria, one table.** PRR, ROR and chi-square for the Evans criteria, and the information component with its lower bound IC025, which shrinks small counts. All 14 seeded signals are found. The extra flags are the useful part of the discussion: chance findings from testing 336 pairs, and one stimulated-reporting signal, where publicity drove reports with no change in risk.

**Timing.** For a new intrathecal product, myelitis reports start in 2023Q2 and the signal holds from 2023Q3. For an oral product's liver signal, IC025 holds from 2023Q2 and the Evans criteria only from 2024Q1. An early flag in 2021 faded, which is why timing is reported from a sustained crossing.

**Approvals.** Priority review: median 8.2 months against 12.3. Pending applications are censored, not dropped.

**Trials.** Rare neurology phase 3 trials enroll about 0.3 patients per site per month against about 0.6 in oncology. That gap, not the number of trials, drives feasibility and timelines.

## Questions and answers

**Does a high PRR mean the drug causes the event?** No. Spontaneous reports have no denominator and are shaped by reporting behavior, publicity, indication and co-medication. A flag starts a clinical review: case series, biological plausibility, and where possible a pharmacoepidemiologic study in claims or EHR data.

**Why the information component as well as PRR?** It shrinks toward no signal when counts are small, which reduces false alarms from a handful of reports, and it often detects real signals earlier because it is less volatile.

**What would you add for production use?** Stratification by age, sex and report year; masking checks for products that dominate an event; MedDRA hierarchy roll-ups; deleted-case removal; and a review workflow that records the clinical assessment of each flag.
