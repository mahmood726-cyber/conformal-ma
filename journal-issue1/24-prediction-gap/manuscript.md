# How often does a significant Cochrane meta-analysis have a prediction interval that includes the null, and do prediction intervals hold up on the next study? A corrected-corpus meta-research study

**Article type:** Research (meta-research; empirical evaluation of statistical methods).

**Author:** [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Prediction intervals in Cochrane meta-analyses

**Keywords:** Meta-Analysis as Topic; Prediction Interval; Heterogeneity; Reproducibility of Results; Conformal Prediction; Systematic Reviews as Topic

## Abstract

**Background:** A 95% prediction interval (PI) describes where the effect of a new study is expected to lie. If the PI of a statistically significant random-effects meta-analysis includes the null, the average effect is "significant" but a new study could show no effect or harm. We estimated how often this happens in Cochrane reviews, how much it depends on the PI convention, and whether PIs, including a conformal variant, cover the next study. An earlier project of the author had claimed that a conformal PI covers 92% against 70% for the standard PI; we state why that was an artefact.

**Methods:** We used 595 review files of the Pairwise70 collection read with a corrected loader (21,288 analyses). Study effects and standard errors came from Cochrane's stored study estimates, after checking the effect measure against them. We analysed random-effects meta-analyses of at least three studies with a single overall estimate (5,049 analyses from 444 reviews), with restricted maximum likelihood (REML) between-study variance, a Wald confidence interval, and PIs with t on k-1 degrees of freedom (Cochrane Handbook) and k-2 (Higgins and colleagues); the Python code agreed with metafor to 2e-10 on 443 analyses. Uncertainty came from resampling reviews. For out-of-sample coverage we predicted the last-published study of each analysis (by year) from the earlier ones, with six interval methods, and also did leave-one-out over all studies. The plan was written down before the analysis runs (file time 16:33, 9 December 2026), without outside registration.

**Results:** Of 2,065 significant analyses, 72.3% (95% interval from resampling reviews 68.6 to 76.1) had a PI including the null with t(k-1) and 78.3% (75.1 to 81.4) with t(k-2). The share was 48.7% at I2 below 25% and 94.9% above 75%; with Hartung-Knapp-Sidik-Jonkman intervals the significant set shrank to 1,591 analyses and 51.7% of them had a PI including the null. For the last-published study (1,948 analyses, 256 reviews), coverage was 96.7% (95.3 to 97.9) for REML t(k-1), 97.3% for t(k-2) and 89.4% (86.9 to 91.6) for the conformal interval, which was 7.3 points lower (5.7 to 9.2) than the standard one and under-covered most with few earlier studies and low heterogeneity; this is close to what the construction of that interval implies (about 87% expected, because with fewer than 19 earlier studies a finite 95% distribution-free interval does not exist and the implementation uses the largest score). The earlier in-sample "92% against 70%" came from grading intervals on the studies they were built from and from scoring a PI for the true effect against observed effects; re-enacted here it gave 92.4% against 77.0%, and with a matched target and the same studies 92.0% against 94.7%.

**Conclusions:** About three in four significant Cochrane meta-analyses with a median of five studies have a PI that includes the null; the figure rests on the convention, the heterogeneity and the number of studies. An earlier study of the first analysis of each Cochrane review (2009 to 2013) reported 72.4% [3], so the question and the order of magnitude are not new; our contribution is a larger corrected corpus, both conventions, clustering and a time-ordered coverage test. Standard PIs were conservative for the next study; the particular conformal variant tested, which cannot reach 95% with fewer than 19 studies, was not better. All results are conditional on a data licence and provenance that the owner must confirm.

## Introduction

A random-effects meta-analysis reports an average effect with a confidence interval. A prediction interval (PI) answers a different question: where the true effect of a new study, in a new setting, is expected to lie [1,2]. When between-study variance is non-negligible the PI is much wider than the confidence interval, and a significant average effect can sit beside a PI that includes no effect [3,4]. The routine reporting of PIs has been urged for more than a decade [3-5], and their performance has been studied by simulation [6-8]. Tutorials and methods reviews on heterogeneity and on intervals for the overall effect exist [5,7]. The question of how often a significant Cochrane meta-analysis has a PI that includes the null has been asked before: IntHout and colleagues took the first meta-analysis of each intervention review in Cochrane Database issues 2009 to 2013 and found that in 72.4% of 479 statistically significant random-effects meta-analyses with I2 above 0 the 95% PI suggested that the effect could be null or in the opposite direction [3]. We do not claim novelty for that question. What we add is a different, corrected corpus, all analyses and not only the first per review, both degrees-of-freedom conventions, review-level resampling, and a time-ordered test of coverage of the next study; the literature search was brief (see Methods).

Two conventions exist for the degrees of freedom of the t distribution in the PI. Higgins, Thompson and Spiegelhalter proposed k-2 [2], and IntHout and colleagues' later work used it [3]; the Cochrane Handbook text (section 10.10.4.3; the online text, version 6.5.1, was read on 9 December 2026 during independent review and gives t on k-1 degrees of freedom) uses k-1 [10]. For three studies k-2 is one degree of freedom and the PI is almost always uninformative. We report both and say which we call primary.

This article has two aims. The first (question A) is descriptive: in a corpus of Cochrane meta-analyses read correctly, what share of significant random-effects meta-analyses with at least three studies has a 95% PI including the null, by number of studies and heterogeneity, and for each convention? The second (question B) is an evaluation of method: if a PI is built from the earlier studies of an analysis, how often does it cover the effect of the study published last, and does a conformal PI [11] do better than the standard ones?

Question B has a history that the author must state. An earlier project (conformal-ma, local copy) reported that a conformal PI covers about 92% of studies against about 70% for the standard PI, with intervals about three times as wide. That figure was an artefact of the evaluation, and a later version of the same project reversed it. This article repeats the comparison on a corrected corpus, with a time-ordered test, and explains the artefact. The corpus is the one read by a loader that the author found to be faulty in December 2026 [12; OWNER TO CONFIRM: citation of the correction article, drafted as paper 21 of this series]; the first project's loader was affected in part (all-positive-mean continuous analyses were treated as ratios), so its published numbers are not used here.

## Methods

### Design, plan and reporting

This is a secondary analysis of aggregate data from existing Cochrane reviews. The questions, definitions, sets of analyses, methods and sensitivity analyses were written in a plan (`code/PLAN.txt`). The plan text gives 16:35 on 9 December 2026 as its writing time, but the file's last-modified time is 16:33:18 (clock of the computer used; UTC offset 0), and the data-preparation run (script 01, which builds the table of analyses and studies but computes no prevalence or coverage) finished at 16:34:23; we therefore give the file time (16:33) as the plan time and note that the 16:35 in the text is inconsistent with the file system. No prevalence or coverage figure for the corrected corpus had been computed when the plan was last saved. Before the plan the author's agent had seen the structure of the data (column names, a few rows, the structure of the subgroup field), the earlier project's code and summary numbers, and the earlier project's figure of 71.9% of significant analyses in 473 reviews, which came from a different design (first analysis per review, DerSimonian-Laird, t on k-2). The plan was not registered anywhere outside this folder, so its time stamp is only the file's own, and the same agent wrote the plan and the code. Deviations from the plan are listed at the end of the Methods. We followed the topics for meta-epidemiological research of Murad and Wang [13] and the STROBE items [14] that apply to analyses of existing data (Appendix 1).

### Corpus and corrected reading

We used the 595 review files (.rda) of the Pairwise70 collection on the author's computer [OWNER TO CONFIRM: how and when the files were obtained, the licence and terms of use of the underlying Cochrane content, and whether the collection may be shared]. The unit is a true analysis: one combination of review file, Analysis.group and Analysis.number, as in the corrected loader (21,288 analyses). The effect measure of each analysis (risk ratio, odds ratio, Peto odds ratio, risk difference, mean difference, standardised mean difference, or generic inverse variance effect on the log or natural scale) was taken from the validation of paper 21: the measure that reproduces Cochrane's stored study estimate from the raw columns. We kept an analysis only if every row with a stored estimate was reproduced by that measure (20,237 of 21,288 analyses). The scale was logarithmic for ratio measures and natural for the others. The study effect and its standard error came from the stored estimate and its confidence limits: log(estimate) or estimate, and (upper - lower)/(2 x 1.96) on the same scale. We checked this against standard errors recomputed from the raw counts for odds and risk ratios in 428 analyses from 60 randomly chosen reviews (3,277 study rows): the median relative difference was 4e-7 and 98.0% of rows were within 1%. Rows with a missing estimate or limit, a non-positive limit on a ratio scale or a non-positive standard error were dropped.

The primary set (primary rule) had at least three usable studies, at most one distinct Subgroup.number, and no repeated study label: 5,049 analyses from 444 reviews. A secondary set pooled all rows of every analysis with at least three studies whatever the subgroups (8,955 analyses from 527 reviews), the convention of paper 21.

### Question A: random-effects analysis and prediction intervals

The between-study variance (tau squared) was estimated by restricted maximum likelihood (REML), taking the global maximum of the restricted likelihood. The pooled effect had a Wald (normal) 95% confidence interval. An analysis was called significant when this interval excluded zero (the null on the analysis scale). The 95% prediction interval was the pooled effect plus and minus t times the square root of tau squared plus the squared standard error of the pooled effect. We call t on k-1 degrees of freedom the Handbook convention (primary here, because it is the convention of the current Handbook, and for comparability with RevMan) and t on k-2 degrees of freedom the Higgins convention; both are always reported. Heterogeneity was I squared, tau squared divided by tau squared plus the typical within-study variance, in per cent. The 95% interval for tau squared was by the Q-profile method [15]. As an exploratory bound we also computed the PI with tau squared at the upper limit of that interval.

Sensitivity analyses: DerSimonian-Laird tau squared with a Wald interval and t on k-2 (the method of the earlier project and of the scout's figure) and on k-1; REML with Hartung-Knapp-Sidik-Jonkman adjustment [9,16,17] (as in metafor's "knha", without a floor) and with the variance scale floored at 1, both with the PI built from the adjusted variance and t on k-1; all rows pooled; only the latest version of each Cochrane review; only the first eligible analysis of each review (lowest group and number); at least ten studies.

### Question B: out-of-sample coverage

For each analysis of the primary set with at least five studies, every study had a year (the year in the Cochrane study label), and the latest year was held by exactly one study, we predicted that study from the others (m = k - 1 at least four). The target was the observed effect of the last study, with its own standard error. Six intervals were built from the earlier studies, each with variance tau squared + variance of the pooled effect + the squared standard error of the last study: M1, REML with Wald variance and t on m-1; M2, REML with t on m-2; M3, REML with Hartung-Knapp variance and t on m-1; M4, DerSimonian-Laird with t on m-2 (the "standard" interval of the earlier project); M5, DerSimonian-Laird with the floored Hartung-Knapp variance and t on m-1; M6, the conformal leave-one-out interval of the earlier project. M4 to M6 used the project's `src/conformal_core.py` from the GitHub copy (commit 266718b), copied unchanged (SHA-256 recorded in `results/conformal_core_provenance.txt`). The conformal interval is the pooled effect plus and minus the m-th smallest of the leave-one-out standardised residuals, m = ceil(0.95 (n+1)) for n earlier studies, taken as the largest when m exceeds n (this happens for fewer than 19 earlier studies, so 95% coverage is not guaranteed in finite samples; the project discloses this).

Outcomes: the proportion of analyses whose last study was inside the interval, with 95% intervals from resampling reviews; the mean of review-level proportions; the median ratio of interval width to M1; the paired difference in coverage to M1; strata by number of earlier studies (4, 5 to 9, 10 or more), by I squared of the earlier studies, scale and data type. Secondary analysis B-LOO: the same methods, leaving out each study of every primary analysis with at least five studies in turn (the design of the project's honest re-evaluation), without ordering. Demonstration B5: one interval built from all k studies of each analysis, and the share of those same studies it contains (the in-sample design), for M4 and M6 with the median standard error as the new-study standard error; and a faithful re-implementation of the superseded project's in-sample code, in which the standard interval is the PI for the true effect (no sampling error of the new study) and the conformal interval uses the median standard error.

### Uncertainty and clustering

Analyses within a review are not independent. All intervals for proportions are 95% percentile intervals from 2,000 resamples of whole reviews (seed 20261209); we also report review-level means. Unclustered Wilson intervals are not used.

### Validation against metafor

We compared the Python code with metafor (R 4.6.0) on 443 analyses: 80 random analyses in each of five strata of k (3, 4, 5 to 9, 10 to 19, 20 or more), 20 with a REML tau squared of 0, 20 with k = 3, and the five largest. Quantities: pooled effect, standard error, REML and DerSimonian-Laird tau squared, Q-profile limits, Hartung-Knapp limits, I squared, the PI from `predict()` with the Hartung-Knapp test (t on k-1), and the Handbook and Higgins PIs built from metafor's own pooled effect, standard error and tau squared (metafor's default PI uses the normal distribution, so these two are checked by arithmetic on its estimates). Tolerance: absolute difference at most 1e-6 on estimates and limits, 1e-4 percentage points on I squared; the metafor confidence interval for tau squared was run with a tightened tolerance, because with its default (about 1e-4) it differs from an exact root by about 1e-5.

### Prior work

We searched PubMed (9 December 2026) with several short queries on prediction intervals in meta-analysis and Cochrane reviews, and checked references by CrossRef. The search was not systematic and the first version of this article missed the closest prior study (IntHout and colleagues [3], whose abstract reports the same quantity); the reviewer found it by searching for its title.

### Software and deviations from the plan

Python 3.13 (numpy, scipy, pandas, pyreadr, matplotlib, python-docx) and R 4.6.0 with metafor [18]. The independent re-computation described under Validation (scripts in `code/review/`) used metafor 5.0.1. Scripts are numbered in `code/`; `CHECKS.md` maps each number to a file. The corpus and the source repositories were only read. Deviations, all recorded on 9 December 2026: (1) the plan said Fisher scoring for REML; validation found one analysis (identifier 6173) whose restricted likelihood has two maxima, and a score root started at zero returned 0 where metafor and the likelihood say 0.0688, so the code now takes the global maximum (the fits had been run but not summarised); (2) after summarising the year field we found impossible years (as low as 198 and as high as 42,017; 41 rows below 1900 and 30 above 2026) and excluded 12 analyses with any year outside 1900 to 2026 from B1 to B3, and report the unfiltered result; this was done after the first time-ordered results had been seen, which were nearly identical; (3) the metafor confidence-interval tolerance was tightened for validation, as stated; (4) the faithful re-enactment of the superseded in-sample code (script 05b), the validation sample of 443 analyses (the plan said 400 plus edge cases; it was drawn from all 8,955 analyses with at least three studies, not only the primary set, which is why k reaches 269), and the sensitivity analyses of script 11 (analyses with tau squared above zero, distinct study sets, the coverage expected from the construction of the conformal interval, and the like-for-like comparison with IntHout and colleagues) were not in the plan; the last group was added after the independent review of 9 December 2026 and is post hoc.

## Results

### The corpus and the analyses analysed

Of 21,288 analyses in 595 files, 20,237 had a measure that reproduced every stored study estimate; 8,955 of them had at least three usable studies (527 reviews), and 5,049 (444 reviews) also met the primary rule. In the primary set the median number of studies was 5 (range 3 to 131); 3,081 analyses were on a ratio scale and 1,968 on a difference scale; 2,865 were binary, 1,734 continuous and 450 generic inverse variance; the median I squared was 27.4%; the REML tau squared was zero in 1,892 (37.5%), and the lower Q-profile limit of tau squared was above zero in 31.6%. The PI was a median of 2.36 times as wide as the confidence interval. Of the 5,049 analyses, 2,065 (40.9%) were significant by the REML Wald interval, in 330 reviews.

### Question A: significant analyses whose PI includes the null

With the Handbook convention (t on k-1), 1,492 of 2,065 significant analyses (72.3%; 95% interval from resampling reviews 68.6 to 76.1) had a PI that included the null; with the Higgins convention (t on k-2), 1,616 (78.3%; 75.1 to 81.4). Averaged over the 330 reviews with at least one significant analysis, the within-review share was 75.3% (t on k-1) and 82.0% (t on k-2). Table 1 gives sensitivity analyses and Table 2 the strata (Figure 1).

**Table 1.** Significant analyses whose 95% PI includes the null: primary result and sensitivity analyses. Intervals are 95% intervals from resampling reviews.

| Analysis | Analyses | Reviews | Significant | PI includes null | % (95% interval) |
|---|---|---|---|---|---|
| Primary: REML, Wald, t(k-1) | 5,049 | 444 | 2,065 | 1,492 | 72.3 (68.6 to 76.1) |
| REML, Wald, t(k-2) | 5,049 | 444 | 2,065 | 1,616 | 78.3 (75.1 to 81.4) |
| DerSimonian-Laird, Wald, t(k-2) (earlier method) | 5,049 | 444 | 2,100 | 1,631 | 77.7 (74.2 to 81.4) |
| DerSimonian-Laird, Wald, t(k-1) | 5,049 | 444 | 2,100 | 1,511 | 72.0 (68.1 to 76.1) |
| REML, Hartung-Knapp-Sidik-Jonkman (metafor knha), t(k-1) | 5,049 | 444 | 1,591 | 822 | 51.7 (46.4 to 56.9) |
| REML, Hartung-Knapp-Sidik-Jonkman floored at 1, t(k-1) | 5,049 | 444 | 1,330 | 771 | 58.0 (52.4 to 63.8) |
| All rows pooled, REML, Wald, t(k-1) | 8,955 | 527 | 3,862 | 2,685 | 69.5 (66.2 to 72.8) |
| All rows pooled, REML, Wald, t(k-2) | 8,955 | 527 | 3,862 | 2,896 | 75.0 (71.9 to 77.8) |
| Latest version of each review only, t(k-1) | 5,033 | 441 | 2,060 | 1,489 | 72.3 (68.5 to 76.2) |
| First eligible analysis per review, t(k-1) | 444 | 444 | 187 | 123 | 65.8 (58.8 to 72.4) |
| First eligible analysis per review, t(k-2) | 444 | 444 | 187 | 141 | 75.4 (69.1 to 81.4) |
| At least 10 studies, t(k-1) | 1,212 | 144 | 743 | 540 | 72.7 (66.0 to 79.5) |
| Exploratory: tau squared at upper Q-profile limit, t(k-1) | 5,049 | 444 | 2,065 | 2,028 | 98.2 (97.3 to 99.0) |

The earlier figure of 71.9% (156 of 217 significant analyses, 473 reviews, first analysis of each review, DerSimonian-Laird, t on k-2) is not comparable: it used one analysis per review and a loader we have not audited. The nearest rows here are 65.8% for the first analysis of each review with t on k-1 and 75.4% with t on k-2 (wide intervals, 187 significant analyses). The convention matters by 6 points (72.3% against 78.3%) in the primary set, and by much more at k = 3 (79.3% against 98.3%, where t on one degree of freedom is 12.7). The Hartung-Knapp method changes the question: its confidence interval is wider, so fewer analyses are significant (1,591) and those that remain have more evidence; among them 51.7% have a PI including the null.

Three further descriptive points (script 11, `results/review/review_checks.json`). First, the share is partly produced by the t multiplier at small k, not only by heterogeneity: of the 630 significant analyses with a REML tau squared of zero, 267 (42.4%) had a PI including the null with t on k-1 and 367 (58.3%) with t on k-2. Second, the analyses are not distinct evidence: the 5,049 analyses contain 4,238 distinct study sets (same effects, standard errors and number of studies), and among 1,682 significant analyses with distinct study sets 72.7% (69.2 to 76.1) had a PI including the null with t on k-1, so duplication does not explain the headline. Third, comparison with the closest earlier study [3], which used the first meta-analysis of each review, random-effects significance, I2 above 0 and 479 analyses, is only approximate because the corpus, the selection of analyses and the estimators differ. With a similar restriction in our corpus (first eligible analysis per review, REML tau squared above zero, t on k-2) 95 of 115 significant analyses (82.6%; 75.5 to 89.0) had a PI including the null, and with t on k-1 92 of 115 (80.0%; 72.5 to 86.7). The agreement of our unrestricted 72.3% with their 72.4% is therefore partly a coincidence of denominators and should not be read as replication.

**Table 2.** Strata of the primary set (significant analyses whose PI includes the null, %, 95% interval from resampling reviews).

| Stratum | Significant analyses | t(k-1) | t(k-2) |
|---|---|---|---|
| k = 3 | 347 | 79.3 (73.2 to 86.3) | 98.3 (96.4 to 99.7) |
| k = 4 | 262 | 70.6 (61.7 to 80.2) | 83.6 (77.2 to 90.2) |
| k = 5 to 9 | 713 | 69.0 (64.5 to 73.6) | 72.4 (68.2 to 76.9) |
| k = 10 to 19 | 488 | 65.8 (57.3 to 74.5) | 65.8 (57.0 to 74.4) |
| k = 20 or more | 255 | 85.9 (77.6 to 93.4) | 85.9 (77.9 to 93.4) |
| I squared below 25% | 852 | 48.7 (43.5 to 53.9) | 61.0 (56.1 to 65.6) |
| I squared 25 to 75% | 640 | 83.3 (77.2 to 89.5) | 85.8 (80.8 to 91.0) |
| I squared above 75% | 573 | 94.9 (91.6 to 97.8) | 95.5 (92.5 to 98.2) |
| Ratio scale | 1,140 | 66.8 (61.6 to 72.2) | 73.5 (69.0 to 78.1) |
| Difference scale | 925 | 79.0 (74.5 to 83.3) | 84.1 (80.4 to 87.7) |
| Binary | 1,049 | 67.3 (61.8 to 73.2) | 73.8 (69.2 to 78.2) |
| Continuous | 833 | 79.2 (74.4 to 83.8) | 84.6 (80.9 to 88.2) |
| Generic inverse variance | 183 | 68.9 (58.2 to 80.1) | 74.9 (64.3 to 85.2) |

The share is driven by heterogeneity (Figure 1B), and by k at the extremes. The non-monotone pattern with k (65.8% at 10 to 19 studies, 85.9% at 20 or more) reflects heterogeneity in the larger analyses; we did not investigate it further and do not interpret it. Under the exploratory upper-limit bound, 98.2% of significant analyses have a PI that includes the null; this bound mixes the uncertainty of tau squared (which is large at small k) with the quantity of interest and we do not recommend it as an estimate.

![Two bar charts. A: share of significant analyses whose prediction interval includes the null, by number of studies. With t on k-1: k=3 79.3, k=4 70.6, k=5 to 9 69.0, k=10 to 19 65.8, k=20 or more 85.9 per cent. With t on k-2: 98.3, 83.6, 72.4, 65.8, 85.9. B: by I squared, with t on k-1: below 25, 48.7; 25 to 75, 83.3; above 75, 94.9 per cent; with t on k-2: 61.0, 85.8, 95.5. Error bars are 95 per cent intervals from resampling reviews.](figures/figure1_pi_includes_null.png)

**Figure 1.** Significant random-effects analyses whose 95% prediction interval includes the null, by number of studies (A) and heterogeneity (B), for the two conventions for degrees of freedom.

### Question B: coverage of the last-published study

Of 2,922 primary analyses with at least five studies, 377 had missing years and 585 a tie for the last year; 1,960 were eligible and 1,948 (256 reviews; median 7 earlier studies) remained after dropping 12 with impossible years. Coverage of the last-published study is in Table 3 and Figure 2.

**Table 3.** Coverage of the last-published study by six 95% intervals (1,948 analyses, 256 reviews). Intervals are 95% intervals from resampling reviews; the difference is to M1.

| Method | Coverage % (95% interval) | Review-level mean % | Median width ratio to M1 | Difference to M1, points (95% interval) |
|---|---|---|---|---|
| M1 REML, t(m-1) | 96.7 (95.3 to 97.9) | 97.3 | 1.00 | |
| M2 REML, t(m-2) | 97.3 (96.2 to 98.4) | 97.7 | 1.05 | 0.6 (0.2 to 1.2) |
| M3 REML, Hartung-Knapp, t(m-1) | 96.6 (95.3 to 97.9) | 96.8 | 1.00 | -0.1 (-0.4 to 0.1) |
| M4 DL, t(m-2) | 97.1 (95.8 to 98.4) | 97.9 | 1.05 | 0.4 (-0.2 to 1.0) |
| M5 DL, Hartung-Knapp floored, t(m-1) | 96.6 (95.2 to 97.9) | 97.2 | 1.00 | -0.1 (-0.6 to 0.4) |
| M6 conformal leave-one-out | 89.4 (86.9 to 91.6) | 89.4 | 0.80 | -7.3 (-9.2 to -5.7) |

The four parametric REML or DerSimonian-Laird intervals covered between 96.6% and 97.3% of last-published studies, above the nominal 95%, and differed from each other by less than a point. The conformal interval covered 89.4% and was about a fifth narrower. This is close to what its construction implies. With n earlier studies the multiplier is the largest of n leave-one-out scores whenever n is below 19, and if the held-out score is exchangeable with those n scores it exceeds the largest with probability 1/(n+1); the expected coverage is therefore n/(n+1) (80% for n = 4, 86% for 5 to 9), and averaged over the analyses the expectation is 87.3% against 89.4% observed (4 earlier studies 80.0% expected, 84.8% observed; 5 to 9, 86.2% and 86.2%; 10 to 18, 92.5% and 95.9%; 19 or more, 96.0% and 99.5%; `results/review/review_checks.json`). The under-coverage is thus mainly a consequence of using the largest score as the multiplier when a 95% quantile is unattainable, not an empirical discovery about conformal prediction; a conformal method that returned an unbounded interval for n below 19 would cover but be useless, and one that fell back to the t multiplier would be the standard interval. Without the year filter the figures were 96.7%, 97.3%, 96.6%, 97.1%, 96.6% and 89.3% (1,960 analyses). Conformal coverage was lowest with 4 earlier studies (84.8%, 80.7 to 88.6) and 5 to 9 (86.2%, 82.7 to 89.4), reached 97.0% (93.7 to 99.0) with 10 or more, and was lowest at I squared below 25% (80.8%, 75.2 to 85.7), where its width relative to M1 was 0.6. Parametric intervals over-covered at four earlier studies (M1 98.2%, M2 99.7%, at 1.4 times the width) and were closest to nominal for difference-scale analyses (M1 93.9%, 91.1 to 96.4; ratio scale 98.6%) and continuous data (93.2%, 89.8 to 96.1).

![Two bar charts. A: coverage of the last-published study for six methods: REML t(m-1) 96.7, REML t(m-2) 97.3, REML Hartung-Knapp 96.6, DerSimonian-Laird t(m-2) 97.1, DerSimonian-Laird Hartung-Knapp floored 96.6, conformal 89.4 per cent, with a dashed line at 95 per cent. B: coverage by number of earlier studies (4, 5 to 9, 10 or more): REML t(m-1) 98.2, 95.3, 97.8; REML t(m-2) 99.7, 95.8, 98.1; conformal 84.8, 86.2, 97.0.](figures/figure2_time_ordered_coverage.png)

**Figure 2.** Coverage of the effect of the last-published study (A) and by number of earlier studies (B). Error bars are 95% intervals from resampling reviews.

In the leave-one-out analysis (2,922 analyses, 307 reviews, 32,754 held-out studies, order ignored) pooled coverage was 95.4% (94.7 to 96.0) for M1, 95.8% for M2, 95.4% for M3, 95.5% for M4, 95.1% for M5 and 91.7% (90.8 to 92.4) for the conformal interval; the mean of per-analysis coverages was 96.1%, 96.8%, 96.0%, 96.7%, 96.0% and 88.6%. By k (5 to 9, 10 to 19, 20 or more; pooled coverage) the conformal interval covered 85.5%, 93.2% and 96.6%, against 96.7%, 95.3% and 94.1% for M1. The project's own summary for 365 reviews (6,595 held-out studies; standard 96.8%, conformal 90.3%, macro means) was produced with the unrepaired loader and was not re-run by us; the corrected-corpus figures agree with it in direction and size.

### What the earlier in-sample figure measured

The superseded project graded an interval on the same studies from which it was built: one interval from all k studies, and the share of those k studies inside it. The conformal interval is calibrated on exactly those studies' leave-one-out residuals, so it covers most of them by construction. In addition, the standard interval was the PI for the true effect of a new study, which excludes the sampling error that the observed study effects contain, and was therefore scored against a target it does not claim to cover. Re-enacted on the 2,922 analyses with at least five studies (Figure 3), that design gave a conformal coverage of 92.4% against 77.0% for the standard interval, with the conformal interval a median of 1.67 times as wide (mean ratio 2.44), the pattern of the earlier claim (91.9% against 70.6%, three times as wide). With a standard interval that includes the new study's sampling error and the same in-sample grading, the figures were 92.0% (conformal) and 94.7% (standard); in leave-one-out, held-out grading, 88.6% and 96.7%; and for the last-published study, 89.4% and 97.1%. The ranking reverses when the interval is graded on studies it did not see.

![Bar chart of mean coverage for standard and conformal prediction intervals in four designs. Superseded design: standard 77.0, conformal 92.4 per cent. Same studies with matched target: standard 94.7, conformal 92.0. Leave-one-out: standard 96.7, conformal 88.6. Last-published study: standard 97.1, conformal 89.4. A dashed line marks 95 per cent.](figures/figure3_circular_vs_honest.png)

**Figure 3.** The same intervals graded four ways. Left to right: the superseded in-sample design re-enacted, the same studies with the interval targeting the observed effect, leave-one-out, and the last-published study. Means of per-analysis coverage.

### Agreement with metafor

Across the 443 analyses (k from 3 to 269; 149 with a REML tau squared of zero) the largest absolute differences were 4.8e-12 for the pooled effect, 7.7e-12 for its standard error, 1.8e-11 for tau squared, 2.1e-10 for the Q-profile limits, 1.8e-11 for the Hartung-Knapp limits, 1.2e-10 for the prediction limits and 2.8e-8 percentage points for I squared, all far inside the tolerance; the significance verdict and the PI-includes-null verdict agreed in 443 of 443. This is a check of arithmetic on the same inputs, not of the data. A second, independent re-computation was done at review (code in `code/review/`, outputs in `results/review/`): for 60 randomly chosen primary analyses (seed 777) the study effects and standard errors were rebuilt from the raw .rda files, REML fits and Handbook and Higgins PIs recomputed with metafor 5.0.1, and the largest differences from `results/fits.csv` were 3.2e-12 for the pooled effect, 2.5e-12 for tau squared and 4.0e-11 for the PI limits; the number of studies, the single-estimate rule, and the significance and PI-includes-null verdicts (28 significant, 19 with a PI including the null with t on k-1) agreed in 60 of 60. For part B, 80 randomly chosen time-ordered analyses (seed 4242) were re-derived from the raw files with metafor for M1 to M3 and separate code for M4 to M6; all six coverage indicators agreed in 80 of 80 and interval widths differed by at most 8e-11. This is a check of the code, not of the choice of analyses, the stored estimates or the effect measures taken from paper 21; the reviewer also confirmed on the sample that the confidence limits are symmetric on the assumed scale (largest median relative asymmetry 5.5e-6).

## Discussion

### Principal findings

Among significant random-effects analyses in a corrected corpus of Cochrane meta-analyses, a little under three in four have a 95% prediction interval that includes the null with the Handbook convention (72.3%), and about four in five with the Higgins convention (78.3%). The share is lowest when heterogeneity is low (48.7% below 25%) and above 90% when it is high; this follows from the algebra of the interval, and the result is largely a statement about how heterogeneous Cochrane analyses are and how few studies they hold (median 5). The result was stable to the choice of the DerSimonian-Laird or REML estimator, to pooling all rows, and to the removal of older review versions, and fell to about half under the Hartung-Knapp adjustment because the significant set is smaller.

For prediction of the next study, the standard intervals were conservative: 96.6% to 97.3% covered the last-published study against a nominal 95%, and 95.1% to 95.8% in leave-one-out. Simulation studies examine how the coverage of confidence and prediction intervals depends on the estimator, the heterogeneity and the number of studies [6,8]; our data cannot test their findings, and we do not compare ours with theirs. Part of the over-coverage may arise because the held-out target includes the sampling error of the last study with its standard error taken as known, and because the last study by label year is not a random draw from the true-effect distribution. The conformal interval was no better and under-covered (89.4% for the last-published study, 91.7% pooled in leave-one-out), mainly with few earlier studies and low heterogeneity. Its coverage is close to the n/(n+1) that follows from using the largest of n scores as the multiplier, which is what the implementation does when a 95% empirical quantile of fewer than 19 scores cannot be reached; so the comparison shows that a distribution-free interval calibrated on a handful of studies cannot reach 95%, and it does not show that conformal methods predict worse than parametric ones when the calibration set is large (19 or more earlier studies: 99.5% observed in 191 analyses, not a fair test either, since the t multiplier is also conservative there). It also says nothing about conformal methods with a different design (split conformal on many analyses, or calibration across reviews). We chose the variant of the earlier project so that the old claim could be tested on its own terms; it is not a best-case conformal method, and we do not claim to have shown that conformal prediction does not help in meta-analysis. The standard intervals were also not exactly calibrated: they over-covered, which is acceptable for a cautious interval but means that a coverage close to 95% was not achieved by any method in these data.

### The conformal artefact

The earlier "92% against 70%" was the product of two errors, and the second is more instructive. Grading an interval on its own calibration data cannot test it. And an interval for the true effect of a new study should not be scored against the observed effect of an existing study. Both are visible in the re-enactment. A reader who meets a surprising coverage claim for a prediction method should ask which studies the interval was built from, which it was graded on, and what the interval's target is.

### Relation to earlier work

The importance of PIs has been argued by Graham and Moran [4], Riley and colleagues [1], IntHout and colleagues [3] and Borenstein [5], who argue for reporting PIs because a significant average effect can sit beside a PI that includes no effect. We know these papers from their bibliographic records and abstracts and have not read them in full, so we describe only what the abstracts state. The closest is IntHout and colleagues [3], who reported 72.4% of 479 significant random-effects meta-analyses (the first analysis of each Cochrane review, 2009 to 2013, with I2 above 0) as having a PI that suggested the effect could be null or opposite; our unrestricted 72.3% is numerically near this, but, as shown under Question A, the figure in a comparable restriction of our corpus is higher (80 to 83%) and the agreement should not be taken as a replication. Our contribution is therefore not the question but a count in a different, larger corpus read with a corrected loader, with both conventions, with heterogeneity and number of studies, with review-level clustering, and a time-ordered test of coverage. A statement attributed to a 2022 paper by Siemens on this question, noted by the scout of this project, could not be found in PubMed and is not cited. PIs have also been developed with confidence-distribution methods [8]; we did not evaluate those.

### What this study does not show

It does not show that a PI is the right interval to use, or that a PI including the null means a new study would find no effect: the PI assumes a normal distribution of true effects, which we did not test, and it is wide because k is small. It does not show that Cochrane meta-analyses are unreliable: the average effect is a different estimand. It does not show how often a significant analysis would be called non-robust by other criteria. It does not show anything about analyses with fewer than three studies, which cannot have a PI, or about those excluded by the primary rule.

## Limitations

- **Data licence and provenance.** Pairwise70 is a derived collection of Cochrane review data. Its provenance, the terms under which the underlying Cochrane content may be reused and shared, and the maintainer [OWNER TO CONFIRM] are not settled here.
- **Review versions.** Three reviews are present in more than one version (16 analyses from older versions); the primary set keeps all (5,049 analyses), and the analysis restricted to the latest versions (5,033 analyses) gave the same share (72.3%). The corpus is a collection of reviews as they were at some date, not a sample of Cochrane reviews, and not representative of all.
- **Effect scales.** Effects are on the scale of the stored Cochrane estimate: log ratio or natural difference, and a standardised mean difference is analysed as such. Ratio and difference analyses behave differently (66.8% against 79.0%); the estimand of the PI differs by scale. The scale rests on a match to the stored estimate that fails for 1,051 analyses, which were excluded.
- **Non-independence within reviews.** Analyses within a review share studies and outcomes. Intervals come from resampling reviews, and the review-level and first-analysis variants are shown, but the 5,049 analyses are not 5,049 independent observations; no weighting by review was applied to the headline.
- **Selection.** The analyses are not a random sample of meta-analyses: those with one overall estimate, at least three studies and an identified measure (5,049 of 21,288) and, for part B, a year for every study and a unique latest year (1,948).
- **Years.** Study.year is the year in the study label, not necessarily the year of the primary report; some values were impossible and 12 analyses were excluded for it. "Last-published" is therefore approximate, and the order within a year is unknown (585 analyses were dropped for a tie).
- **Target of part B.** Coverage is of the observed effect of the last study including its sampling error, with its true standard error known; this is not the coverage of a PI for a true effect, which cannot be observed. Each analysis contributes one held-out study to B1 to B3, so a proportion has sampling error of about 1 to 2 points even before clustering.
- **Heavy tails and tau squared.** Tau squared from four to nine studies is imprecise; its REML estimate is zero in 37.5% of analyses. The PI does not allow for this beyond the t distribution.
- **Conformal variant.** One leave-one-out implementation with the largest score used when 95% is unreachable. Other conformal methods (split, weighted, Bayesian) were not tested. The earlier project's simulation sweep was not re-run by us.
- **Prior work.** The literature search was short and not systematic; cited papers were checked for existence by CrossRef, not read in full for this article.
- **Plan not registered.** The plan has an internal time stamp only (and its stated time, 16:35, disagrees with the file time, 16:33), and its author also wrote the code and had seen the earlier results; four groups of deviations are listed.
- **Selection in part B.** Part B uses 1,948 of 2,922 eligible analyses because 377 lack years and 585 tie for the last year; whether those are systematically different (for example reviews of older topics, or trials in the same year) is unknown, and the order within a year is unobserved.
- **Conformal comparison.** See the Discussion: the conformal under-coverage is largely implied by the construction when fewer than 19 studies are available.
- **One machine, one run.** The Python code was checked against metafor; the data reading was not independently reproduced by a person. No outside person has checked the work.

## Conclusions

In a corrected Cochrane corpus, 72% (Handbook convention) to 78% (Higgins convention) of significant random-effects meta-analyses with at least three studies have a 95% prediction interval that includes the null, with the share close to half at low heterogeneity and above nine in ten at high heterogeneity. Standard prediction intervals over-covered the next study slightly; the leave-one-out conformal interval tested, which cannot reach 95% with fewer than 19 earlier studies, under-covered it in line with its construction and was not better. The first question was asked before [3], with a similar answer. An earlier claim that conformal intervals cover far better rested on grading intervals on their own calibration data and on scoring the wrong target.

## Abbreviations

CI, confidence interval; DL, DerSimonian-Laird; HKSJ, Hartung-Knapp-Sidik-Jonkman; I2, proportion of variability due to heterogeneity; k, number of studies; m, number of earlier studies; PI, prediction interval; REML, restricted maximum likelihood; tau2, between-study variance.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles actually performed by each named author; the AI system is not an author]. Suggested for the owner to accept or change: Mahmood Ahmad: conceptualization, supervision, writing (review and editing).

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author wrote the loader whose correction this article uses, is the author of the superseded conformal-ma project evaluated here, and is the maintainer of the Pairwise70 package [OWNER TO CONFIRM]. The author is an editor of the journal to which this paper is submitted [OWNER TO CONFIRM]; the paper must be handled by an independent editor with outside peer review, and the author must take no part in editorial decisions about it. [OWNER TO CONFIRM: any other interests.]

**Ethics approval and consent:** The study used aggregate data from published reviews. No individual participant data were used and ethics committee approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** Per-analysis results (identifiers, effect scale, fits, intervals, coverage indicators) are in `results/`. Study-level data come from Cochrane reviews and are not redistributed here; each review can be found through its identifier in the Cochrane Library. [OWNER TO CONFIRM: repository, DOI and licence for the supplementary files, and whether Pairwise70 may be cited or shared.]

**Code availability:** All code is in `code/` (scripts 01 to 09, `pi_core.py`, the unchanged `conformal_core_cma.py`, and `PLAN.txt`). [OWNER TO CONFIRM: public repository and archived DOI.]

**Use of AI:** An AI agent (Claude, through Claude Code) wrote the plan, the scripts, ran the analyses and drafted this article under the author's direction, including the literature search and reference checks. The metafor comparison is a software check written by the same AI system, not independent human verification. [OWNER TO CONFIRM: wording, and that the author has read and takes responsibility for the content.] Independent review: one statistical review by a second AI agent on 9 December 2026 (REVIEW.md in this folder), which re-ran parts of the analysis, checked references and corrected the text; no human independent review yet.

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## Supplementary material

- CHECKS.md: every number in this article, with the file and command that produced it.
- CHECKLIST.md: reporting checklist and its honest fit.
- results/: all output files named in CHECKS.md.
- code/: scripts 01 to 11, code/review/ (independent R re-computation), PLAN.txt.

## References

1. Riley RD, Higgins JPT, Deeks JJ. Interpretation of random effects meta-analyses. BMJ. 2011;342:d549. doi:10.1136/bmj.d549.
2. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. J R Stat Soc Ser A Stat Soc. 2009;172:137-159. doi:10.1111/j.1467-985X.2008.00552.x.
3. IntHout J, Ioannidis JPA, Rovers MM, Goeman JJ. Plea for routinely presenting prediction intervals in meta-analysis. BMJ Open. 2016;6:e010247. doi:10.1136/bmjopen-2015-010247.
4. Graham PL, Moran JL. Robust meta-analytic conclusions mandate the provision of prediction intervals in meta-analysis summaries. J Clin Epidemiol. 2012;65:503-510. doi:10.1016/j.jclinepi.2011.09.012.
5. Borenstein M. Avoiding common mistakes in meta-analysis: understanding the distinct roles of Q, I-squared, tau-squared, and the prediction interval in reporting heterogeneity. Res Synth Methods. 2024;15:354-368. doi:10.1002/jrsm.1678.
6. Partlett C, Riley RD. Random effects meta-analysis: coverage performance of 95% confidence and prediction intervals following REML estimation. Stat Med. 2017;36:301-317. doi:10.1002/sim.7140.
7. Veroniki AA, Jackson D, Bender R, Kuss O, Langan D, Higgins JPT, et al. Methods to calculate uncertainty in the estimated overall effect size from a random-effects meta-analysis. Res Synth Methods. 2019;10:23-43. doi:10.1002/jrsm.1319.
8. Nagashima K, Noma H, Furukawa TA. Prediction intervals for random-effects meta-analysis: a confidence distribution approach. Stat Methods Med Res. 2019;28:1689-1702. doi:10.1177/0962280218773520.
9. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. BMC Med Res Methodol. 2014;14:25. doi:10.1186/1471-2288-14-25.
10. Deeks JJ, Higgins JPT, Altman DG, editors. Analysing data and undertaking meta-analyses. In: Higgins JPT, Thomas J, Chandler J, et al., editors. Cochrane Handbook for Systematic Reviews of Interventions. Chichester: Wiley; 2019. doi:10.1002/9781119536604.ch10. [The citation is to the printed edition; the version 6.5 online text was not re-read.]
11. Vovk V, Gammerman A, Shafer G. Algorithmic Learning in a Random World. New York: Springer; 2005. doi:10.1007/b106715.
12. [OWNER TO CONFIRM: citation of the correction and re-analysis article on the Pairwise70 loader (paper 21 of this series), once it has a venue.]
13. Murad MH, Wang Z. Guidelines for reporting meta-epidemiological methodology research. Evid Based Med. 2017;22:139-142. doi:10.1136/ebmed-2017-110713.
14. von Elm E, Altman DG, Egger M, Pocock SJ, Gotzsche PC, Vandenbroucke JP. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. Lancet. 2007;370:1453-1457. doi:10.1016/S0140-6736(07)61602-X.
15. Viechtbauer W. Confidence intervals for the amount of heterogeneity in meta-analysis. Stat Med. 2007;26:37-52. doi:10.1002/sim.2514.
16. Hartung J, Knapp G. On tests of the overall treatment effect in meta-analysis with normally distributed responses. Stat Med. 2001;20:1771-1782. doi:10.1002/sim.791.
17. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. Stat Med. 2002;21:3153-3159. doi:10.1002/sim.1262.
18. Viechtbauer W. Conducting meta-analyses in R with the metafor package. J Stat Softw. 2010;36(3):1-48. doi:10.18637/jss.v036.i03.

## Appendix 1. Reporting topics and their fit

No reporting guideline fits a meta-research study of statistical methods exactly. The topics follow Murad and Wang [13] and the STROBE items [14] that apply to analyses of existing data; the wording is ours.

| Topic | Reported in |
|---|---|
| Title and abstract identify design | Title; Abstract |
| Rationale and objectives | Introduction |
| Plan, timing, deviations | Methods: Design, plan and reporting; Software and deviations |
| Data source, provenance, licence | Methods: Corpus; Limitations (owner to confirm) |
| Eligibility and selection, flow of analyses | Methods: Corpus; Results: first and second sections |
| Effect measures and data handling | Methods: Corpus and corrected reading |
| Statistical methods, definitions of outcomes | Methods: Questions A and B |
| Non-independence within reviews | Methods: Uncertainty and clustering |
| Sensitivity analyses | Table 1; Results question B |
| Checks of calculations | Methods and Results: Validation against metafor |
| Bias and selection | Limitations |
| Results with uncertainty | Tables 1 to 3; Figures 1 to 3 |
| Limitations | Limitations |
| Funding, interests, data and code | Declarations |
| Risk of bias in individual studies | Not applicable (arithmetic on stored estimates) |
