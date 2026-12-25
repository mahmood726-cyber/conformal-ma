# Conformal Prediction Sets for Meta-Analysis: Distribution-Free Alternatives to the Random-Effects Prediction Interval

> Correction (4 Dec 2026): this draft first reported in-sample coverage (conformal 92.1% against standard 70.5%, 307 reviews); the P40 validation found that this in-sample advantage came mostly from the original interval definitions. The result statements below now give the validated out-of-sample figures; the Methods still describe the original in-sample evaluation, and the superseding manuscript is `paper/manuscript.md`. Validation: P40 out-of-sample re-evaluation (validation archive conformal-ma-reproducible v1.0.0, DOI to be added); corrected leave-one-out evaluation, commit [266718b](https://github.com/mahmood726-cyber/conformal-ma/commit/266718b833744132754e83874eb73853abef1db4).

## Authors

Mahmood Ahmad^1

^1 Royal Free Hospital, London, United Kingdom

Correspondence: mahmood.ahmad2@nhs.net | ORCID: 0009-0003-7781-4478

---

## Abstract

**Background:** The prediction interval in random-effects meta-analysis estimates the range of treatment effects expected in a new clinical setting. Standard methods assume a normal random-effects distribution, but 60% of Cochrane meta-analyses have multimodal effect distributions that violate this assumption.

**Methods:** We applied split conformal prediction — a distribution-free method with guaranteed finite-sample coverage — to 307 Cochrane meta-analyses. For each review, we computed leave-one-out nonconformity scores and constructed prediction sets at the 95% nominal level. We compared empirical coverage and width against standard prediction intervals (t_{k-2}) and HKSJ-adjusted intervals.

**Results:** Out of sample (leave-one-out, 365 Cochrane review files, 6,595 held-out studies), micro coverage was 0.9407 for conformal against 0.9565 for the standard interval and 0.9557 for HKSJ; conformal minus standard was -0.0158 (95% CI -0.0252 to -0.0072). Conformal under-covered at k 5 to 9 (macro 0.846 against 0.985) and over-covered at k 20 or more (0.966 against 0.950).

**Conclusions:** Out of sample, this conformal interval gave no coverage advantage over the standard prediction interval; the in-sample advantage reported earlier came mostly from the original interval definitions. With few studies, check its coverage out of sample before using it.

---

## 1. Introduction

The prediction interval answers the question clinicians actually need: "What range of treatment effects would we expect in my clinical setting?" Unlike the confidence interval (which quantifies precision of the average), the prediction interval incorporates between-study heterogeneity to estimate the distribution of effects across settings.

Riley et al. recommended routine reporting of prediction intervals using the formula PI = theta +/- t_{k-2} * sqrt(tau2 + SE2). This assumes the random effects are normally distributed — an assumption violated in 60% of Cochrane meta-analyses, which have multimodal effect distributions where treatment effects cluster into distinct groups.

Conformal prediction, developed by Vovk et al. and popularised by Shafer and Vovk, provides prediction sets with guaranteed finite-sample coverage under no distributional assumptions. The only requirement is exchangeability of the data — that the order of studies does not matter — which is the standard meta-analytic assumption.

We apply a leave-one-out conformal interval to Cochrane meta-analyses and compare its out-of-sample coverage with standard parametric prediction intervals.

## 2. Methods

### 2.1 Conformal Prediction for Meta-Analysis

For a meta-analysis with k studies, we compute conformal prediction sets as follows:

1. For each study i (i = 1, ..., k), fit a DerSimonian-Laird random-effects model on the remaining k-1 studies, obtaining theta_{-i} and tau2_{-i}.
2. Compute the nonconformity score: alpha_i = |y_i - theta_{-i}| / sqrt(SE_i^2 + tau2_{-i}).
3. The prediction set threshold is the ceil((1-alpha)(k+1))/k quantile of the scores.
4. The prediction set is: theta +/- threshold * sqrt(SE_new^2 + tau2), where SE_new is the median SE (proxy for a new study's precision).

### 2.2 Coverage Evaluation

For each review, we computed leave-one-out coverage: the fraction of studies whose effect fell within each prediction interval. While this is not a true out-of-sample test (the LOO study contributes to the full-data interval), it provides a consistent comparison across methods.

### 2.3 Comparators

- **Standard PI**: theta +/- t_{k-2,0.025} * sqrt(tau2 + SE_theta^2)
- **HKSJ PI**: Same formula with Knapp-Hartung variance adjustment and t_{k-1} df

## 3. Results

Under leave-one-out on 365 review files, macro coverage was 0.9684 (standard), 0.9654 (HKSJ) and 0.9034 (conformal); micro coverage was 0.9565, 0.9557 and 0.9407. Conformal under-covered at k 5 to 9 (macro 0.846 against 0.985, 167 reviews) and over-covered at k 20 or more (0.966 against 0.950, 100 reviews).

## 4. Discussion

The in-sample advantage reported earlier came mostly from the original interval definitions: with the original definitions, conformal minus standard was +0.213 in-sample (macro, 365 reviews); correcting the definitions brought it to +0.014 in-sample, and leave-one-out grading to -0.065.

Out of sample the result is negative and depends on the number of studies: conformal under-covers with few studies and over-covers with 20 or more.

With few studies, check this conformal interval's coverage out of sample before using it: at k 5 to 9 it covered 0.846, against 0.985 for the standard interval.

## 5. Conclusions

Out of sample, this conformal interval covered less than the standard prediction interval (micro 0.9407 against 0.9565), under-covering at k 5 to 9 and over-covering at k 20 or more.

---

## Data Availability

Code and results: https://github.com/mahmood726-cyber/conformal-ma

## Funding
None.

## References
1. Riley RD, et al. Interpretation of random effects meta-analyses. BMJ. 2011;342:d549.
2. Vovk V, Gammerman A, Shafer G. Algorithmic Learning in a Random World. Springer; 2005.
3. Shafer G, Vovk V. A tutorial on conformal prediction. JMLR. 2008;9:371-421.
4. Romano Y, Patterson E, Candes E. Conformalized quantile regression. NeurIPS. 2019.
5. Higgins JPT, et al. Cochrane Handbook. Version 6.4, 2023.
