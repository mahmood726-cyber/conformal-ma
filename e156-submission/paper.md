Mahmood Ahmad
Tahir Heart Institute
mahmood.ahmad2@nhs.net

Conformal Prediction Intervals for Meta-Analysis: Out-of-Sample Coverage Across 365 Cochrane Review Files

Does a leave-one-out conformal prediction interval cover the effect in a new study better than the standard random-effects prediction interval out of sample? We used Cochrane-derived Pairwise70 data, 365 review files with at least five studies and 6,595 held-out studies, comparing standard, HKSJ and conformal intervals. Each study was held out and predicted from the others at its own standard error; independent R code (metafor) recomputed every real-data fit and interval. Under leave-one-out, micro coverage was 0.9407 for conformal against 0.9565 for standard, a difference of -0.0158 (95% CI -0.0252 to -0.0072). Conformal under-covered at k 5 to 9 (macro 0.846 against 0.985) and over-covered at k 20 or more (0.966 against 0.950). The in-sample advantage reported earlier came mostly from the original interval definitions, and out of sample conformal offered no coverage gain. This is one corpus graded against observed study estimates, not known true effects, and the result depends on the number of studies.

Outside Notes

Type: methods
Primary estimand: Prediction interval coverage probability
App: ConformalMA Pipeline v1.0
Data: 365 Cochrane review files (Pairwise70 dataset)
Code: https://github.com/mahmood726-cyber/conformal-ma
Version: 1.0
Validation: DRAFT
Correction (4 Dec 2026): earlier versions stated in-sample coverage of 92.1% (conformal) against 70.5% (standard) across 307 reviews; the P40 validation found that this in-sample advantage came mostly from the original interval definitions. Validation: P40 out-of-sample re-evaluation (validation archive conformal-ma-reproducible v1.0.0, DOI to be added); the corrected leave-one-out evaluation is commit 266718b (https://github.com/mahmood726-cyber/conformal-ma/commit/266718b833744132754e83874eb73853abef1db4).

References

1. Borenstein M, Hedges LV, Higgins JPT, Rothstein HR. Introduction to Meta-Analysis. 2nd ed. Wiley; 2021.
2. Higgins JPT, Thompson SG, Deeks JJ, Altman DG. Measuring inconsistency in meta-analyses. BMJ. 2003;327(7414):557-560.
3. Cochrane Handbook for Systematic Reviews of Interventions. Version 6.4. Cochrane; 2023.
