# QC Findings History

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

Findings raised by the independent QC while this repository was developed, with their resolution. Runtime discrepancies are logged automatically in `outputs/qc/comparison/discrepancyLog.csv`.

## QC-001: stratified Cox model and log-rank test not stratified (production defect)

- **Found by:** R QC and Python QC on T14.2.1 and T14.2.3. Both QC programs agreed with each other and disagreed with production.
- **Observed:** DFS stratified hazard ratio 0.5642 in production against 0.5623 in both QC programs; stratified log-rank p-value 0.00001 in production against 0.0009 in R QC.
- **Cause:** production wrote the stratification term as `survival::strata(strata)`. `coxph` and `survdiff` recognize the strata special only by its bare name, so production adjusted for stratum as a covariate, and the log-rank test compared every arm-by-stratum group while the p-value used one degree of freedom.
- **Resolution:** production changed to a bare `strata()` term with the stratum vector renamed to avoid shadowing; regression test added in `tests/testthat/test_statisticalMethods.R`. Rerun: all values match.

## QC-002: Kaplan-Meier median when the curve sits at exactly 0.5 (definition gap)

- **Found by:** Python QC on T14.2.1, placebo arm median DFS.
- **Observed:** 13.6 months in production and R QC; 12.3 months in Python QC.
- **Cause:** the placebo curve equals 0.5 between 12.3 and 14.9 months. R reports the midpoint of that interval; lifelines reports its start. The SAP did not state which rule applied.
- **Resolution:** SAP section 7.1 amended to state the midpoint rule, the convention SAS PROC LIFETEST also follows. The Python QC now implements the SAP rule explicitly. Rerun: all values match.
