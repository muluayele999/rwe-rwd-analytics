# Architecture

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

```mermaid
flowchart LR
  S1[Stage 01 claims, labs, notes, chart-review sample] --> S2[Stage 02 NLP smoking status]
  S1 --> S3[Stage 03 cohorts and covariates]
  S2 --> S3
  S3 --> S4[Stage 04 propensity scores, weights, balance]
  S4 --> S5[Stage 05 outcomes and bias diagnostics]
  S4 --> S6[Stage 06 resource use and cost]
  S5 --> S7[Stage 07 tables, figures, report]
  S6 --> S7
```

## Where AI, machine learning and deterministic rules sit

| Task | Approach | Reason |
|---|---|---|
| Cohort entry, washout, outcome definitions | Deterministic rules | Must be reproducible and auditable line by line; specified in the SAP |
| Smoking status from notes | Rules and a supervised classifier, chosen on held-out chart review | Language varies; the choice is made on measured performance, and the alternative is kept as a sensitivity analysis |
| Propensity scores | Logistic regression (primary), gradient boosting and hdPS as sensitivity | Flexible models can improve discrimination without improving balance; balance is the criterion |
| Effect estimation | Weighted Cox, GLMs | Standard, interpretable estimands |
| Bias assessment | Negative control, E-values, immortal-time comparison | Quantifies what adjustment did not remove |

## Design decisions

- **Balance over discrimination.** Gradient boosting gives the highest c-statistic but worse balance than logistic regression (T06). A propensity model is judged by the balance it achieves, not by how well it predicts treatment.
- **One process per stage.** Each stage reads files written by earlier stages only.
- **Truth kept apart.** Latent variables from the simulation are read only for labelled simulation checks, never by the analysis.
