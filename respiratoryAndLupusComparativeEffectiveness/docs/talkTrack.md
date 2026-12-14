# Talk Track

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

About ten minutes. Synthetic data; numbers from the delivered seed.

## Opening

Two comparative-effectiveness questions of the kind medical affairs and HEOR teams ask after launch. In COPD: does single-inhaler triple therapy reduce exacerbations against LAMA/LABA, and for whom? In lupus: does an anti-BLyS biologic reduce severe flares and steroid use against a conventional immunosuppressant, and what does that do to cost? The data are claims linked to clinical notes, and the repository is built around the biases that break this kind of study.

## Walkthrough

**Confounding by indication.** Unadjusted, triple therapy looks harmful: HR 1.35. That is channeling, because sicker patients get triple. After weighting it is 0.95, and 0.91 with overlap weights.

**Smoking from notes.** Claims give a smoking status for under a quarter of patients. The notes give it for over 70%. Rules handle negation ("denies tobacco"), past tense ("quit in 2015") and family members ("wife smokes"). The classifier, trained on chart review, reaches macro F1 0.95 on notes it never saw. Adding notes smoking brings every covariate under an SMD of 0.1.

**Proxies for severity.** The high-dimensional propensity score picks oxygen, dyspnea codes and rescue inhaler fills out of all baseline codes. In the simulation I can check what it removes: standardized difference on the latent severity falls from 0.72 to 0.15.

**Who benefits.** HR 0.75 with eosinophils at or above 300, 1.02 below. That subgroup is where the evidence story is.

**Proving the adjustment worked.** Appendicitis has no relation to inhaler choice. Its HR goes 1.33, 1.11, 1.07, 1.03 as adjustment improves. That pattern is the argument for the primary model. The E-value says how strong an unmeasured confounder would have to be to explain the rest away.

**Immortal time.** If dual-therapy patients who escalate later are counted as triple from day 0, triple looks better (1.11 against 1.35 on the same unadjusted basis), because they had to stay exacerbation-free to escalate.

**Lupus and cost.** Flare HR 0.83 after weighting against 1.08 unadjusted; a further 1.9 mg/day steroid reduction; intravenous dosing is more persistent than subcutaneous; inpatient cost about USD 2,400 lower per patient-year with a bootstrap interval excluding zero.

## Questions and answers

**Why logistic regression as primary when gradient boosting has a higher c-statistic?** The propensity score's job is balance, not prediction. Gradient boosting balanced worse.

**Why IPTW and overlap weights?** IPTW targets the whole population and can be driven by extreme weights, so I truncate. Overlap weights target patients who could plausibly get either drug, give exact balance on the modelled covariates, and need no truncation.

**How did you validate the NLP?** A held-out chart-review set that neither the classifier nor the rule revisions saw, with precision, recall and F1 per class and the confusion matrix. The rules were revised once, on training notes only.

**What would you do with real data?** Confirm code lists against current releases, review the NLP on the sponsor's own notes with a fresh chart-review sample, pre-register the negative controls, and add an on-treatment analysis with censoring at switch and inverse probability of censoring weights.
