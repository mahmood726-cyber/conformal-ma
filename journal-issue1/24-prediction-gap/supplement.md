# Supplement: Prediction intervals in Cochrane meta-analyses: how often they include no effect depends on how they are calculated

## S1. The planned conformal interval

### S1.1 Why it was planned

The plan included a conformal interval [S1] as a sixth method for predicting the last-published study and in a leave-one-out analysis. An earlier unpublished analysis by the author had already found it below the nominal level (mean leave-one-out coverage over 365 reviews, 90.3%), and the plan recorded the expectation that this would recur.

### S1.2 The interval tested

For n earlier studies the implementation computes each study's standardised leave-one-out residual and takes as multiplier the residual of rank ceil(0.95 (n+1)). When that rank exceeds n, which happens for n below 19, it takes the largest residual. A finite distribution-free 95% interval does not exist at such sample sizes, so this variant cannot guarantee 95% coverage. Under exchangeability the expected coverage is then n/(n+1).

### S1.3 Result: the conformal interval under-covered

For the last-published study (1,948 analyses, 256 reviews) the conformal interval covered 89.4% (95% interval from resampling reviews 86.9 to 91.6), with a median width 0.80 times that of the REML interval with t(m-1), 7.3 points lower in coverage (5.7 to 9.2). Weighting reviews equally gave 89.4% (87.0 to 91.7). Reweighted to all 2,922 candidate analyses (post hoc) it was 90.1%. It covered 84.8% (80.7 to 88.6) with 4 earlier studies, 86.2% (82.7 to 89.4) with 5 to 9 and 97.0% (93.7 to 99.0) with 10 or more. At I2 below 25% it covered 80.8% (75.2 to 85.7). In leave-one-out it covered 91.7% (90.8 to 92.4) of 32,754 held-out studies; the mean of per-analysis coverage was 88.6%.

| Earlier studies | Analyses | Expected from construction (%) | Observed (%) |
|---|---|---|---|
| 4 | 394 | 80.0 | 84.8 |
| 5 to 9 | 923 | 86.2 | 86.2 |
| 10 to 18 | 440 | 92.5 | 95.9 |
| 19 or more | 191 | 96.0 | 99.5 |
| All | 1,948 | 87.3 | 89.4 |

The shortfall is largely what the construction implies. It is not evidence about conformal methods in general: split conformal methods calibrated across analyses, or weighted or Bayesian variants, were not tested.

![Coverage of the last-published study including the conformal interval. A, six methods: REML t on m-1 96.7, REML t on m-2 97.3, REML Hartung-Knapp 96.6, DerSimonian-Laird 97.1, DerSimonian-Laird floored Hartung-Knapp 96.6, conformal 89.4 per cent. B, by number of earlier studies (4, 5 to 9, 10 or more): conformal 84.8, 86.2, 97.0 per cent, below the REML intervals except at 10 or more.](figures/figure2_time_ordered_coverage.png)

**Figure S1.** Coverage of the last-published study including the conformal interval (A) and by number of earlier studies (B). The dashed line marks 95%.

## S2. Coverage of the last-published study by stratum (standard intervals)

Coverage, % (95% interval from resampling reviews).

| Stratum | Analyses | REML t(m-1) | REML t(m-2) | REML Hartung-Knapp |
|---|---|---|---|---|
| 4 earlier studies | 394 | 98.2 (96.8 to 99.5) | 99.7 (99.2 to 100.0) | 97.7 (96.0 to 99.2) |
| 5 to 9 | 923 | 95.3 (93.3 to 97.1) | 95.8 (93.7 to 97.4) | 95.3 (93.3 to 97.0) |
| 10 or more | 631 | 97.8 (95.8 to 99.3) | 98.1 (96.4 to 99.3) | 97.8 (95.7 to 99.2) |
| I2 below 25% | 869 | 95.6 (93.2 to 97.4) | 96.5 (94.3 to 98.2) | 95.4 (92.9 to 97.5) |
| I2 25 to 75% | 648 | 97.5 (95.8 to 98.8) | 97.7 (96.2 to 98.9) | 97.5 (95.8 to 98.8) |
| I2 above 75% | 431 | 97.7 (95.0 to 99.8) | 98.4 (96.7 to 99.8) | 97.7 (94.9 to 99.8) |
| Ratio measures | 1,177 | 98.6 (97.6 to 99.4) | 99.0 (98.2 to 99.6) | 98.6 (97.7 to 99.5) |
| Difference measures | 771 | 93.9 (91.1 to 96.4) | 94.8 (92.2 to 97.0) | 93.5 (90.6 to 96.2) |
| Binary data | 1,105 | 98.5 (97.4 to 99.4) | 98.8 (98.0 to 99.5) | 98.6 (97.6 to 99.4) |
| Continuous data | 646 | 93.2 (89.8 to 96.1) | 94.3 (91.2 to 96.7) | 92.7 (89.3 to 95.8) |
| Generic inverse variance | 197 | 98.5 (96.2 to 100.0) | 99.0 (97.2 to 100.0) | 98.5 (96.2 to 100.0) |

Without the exclusion of impossible years (1,960 analyses) coverage was 96.7%, 97.3% and 96.6% for these three methods, 97.1% and 96.6% for the two DerSimonian-Laird methods, and 89.3% for the conformal interval.

Leave-one-out pooled coverage was 95.4% for REML t(m-1), 95.8% for REML t(m-2), 95.4% for REML Hartung-Knapp, 95.5% for DerSimonian-Laird and 95.1% for DerSimonian-Laird with floored Hartung-Knapp.

## S3. Selection of the coverage sample (post hoc)

| Group | Analyses | Reviews | Median studies | Median I2 (%) | Significant (%) | Leave-one-out coverage, t(m-1) (%) |
|---|---|---|---|---|---|---|
| Included | 1,948 | 256 | 8 | 37.7 | 47.7 | 96.3 |
| Excluded, all | 974 | 174 | 9 | 43.4 | 54.1 | 95.7 |
| Year missing | 377 | 62 | 10 | 46.8 | 54.1 | 95.4 |
| Tie for latest year | 585 | 134 | 9 | 42.2 | 54.9 | 95.8 |
| Impossible year | 12 | 4 | 6 | 5.4 | 16.7 | 98.3 |

Coverage in this table is the mean of per-analysis leave-one-out coverage. The included minus excluded difference for the conformal interval was -1.6 points (-2.8 to -0.4).

Reweighting used cells of number of studies (5 to 6, 7 to 9, 10 to 19, 20 or more), I2 (zero, up to 50%, above 50%) and effect scale (24 cells; weights 1.21 to 3.86). The reweighted coverage was 96.8% (REML t(m-1)), 97.4% (t(m-2)) and 96.7% (Hartung-Knapp). Adding the 582 tied analyses with plausible years (each tied study held out in turn) gave 96.3%, 96.9% and 96.3%. Filling the remaining 392 analyses with their leave-one-out coverage, which assumes an exchangeable order, gave 96.2%, 96.8% and 96.2% for all 2,922.

One randomly drawn analysis per review gave a mean coverage of 97.4% for REML t(m-1) (central 95% of draws 95.7 to 98.8). In the coverage sample the median review contributed 4 analyses, the largest 128, and the top tenth of reviews 45.3%.

## S4. Checks of the calculations

In 443 analyses (3 to 269 studies; 184 with tau squared zero to within 1e-12) the estimation code and metafor differed by at most 4.8e-12 in the pooled effect, 1.8e-11 in tau squared and 2.0e-10 in any limit; verdicts on significance and on whether the PI included the null agreed in all 443. A second re-computation from the raw review files, also written by an AI system, agreed for 60 randomly chosen analyses of the significance question and 80 of the coverage question. Re-running the preparation, fitting, summary, coverage and post hoc scripts from the review files in a separate copy reproduced the saved result files. These checks test arithmetic, not the choice of analyses or the accuracy of the source data.

Post hoc checks added on 23 December 2026 (code/18_simulated_coverage.py, code/19_scale_pooled_checks.py; results/simulated_coverage.json, results/scale_pooled_checks.json). Standard errors: all 4,924 standardised-mean-difference rows agreed within 1% with the Hedges g variance; 154 of 154 risk-difference rows without a zero cell agreed and 0 of 275 with a zero cell did (228 of these have a computed standard error of zero against a stored value above zero). Simulated coverage by data type (REML, t on m-1): binary 97.4% expected against 98.5% observed, continuous 95.9% expected against 93.2% observed; the simulation draws 200 replicates per analysis with seed 20261223 and treats study variances as fixed. Subgroup labels: of the 5,049 primary analyses, 1,534 have more than one raw subgroup label and none was flagged by the subgroup-number column used in the preparation script, because that column is absent from the files of 285 of the 444 reviews in the primary set. Intervals for the same share differ slightly between scripts because each used its own random draws (matched normal share, all 5,049 analyses: 46.7 to 56.3 in Table 1 and 46.8 to 56.1 in the published-model analysis).

## S5. Plan and deviations

The plan was dated 9 December 2026. It was not registered and is not under version control, so its timing cannot be verified. The plan states that it was written at 16:35 (UTC) on that day, before any analysis run. File time stamps do not agree with that time: an earlier saved copy of the plan is stamped 16:33, the summary of the first data-preparation step (counts of analyses, with no shares or coverage) 16:34, and the output of the first model fits 16:36. File time stamps can change when files are copied or edited, so they do not settle the order either way.

Related results seen before the plan was written. Two related results had been computed before the plan was written. An analysis of the same review files, with a different grouping of rows and different methods, had given a share of 71.9%. An earlier unpublished analysis by the author, of an overlapping version of the collection, had found leave-one-out coverage (mean over 365 reviews) of 96.8% for standard intervals and 90.3% for the conformal interval, below the nominal 95%. Local folder names were later removed from the plan file.

Companion manuscript. The companion manuscript, not yet published, is "Does a floor on the Hartung-Knapp variance change conclusions? Evidence from 9,363 meta-analyses in 534 Cochrane reviews and simulations"; it uses the same 595 files. Its set differs: 9,363 analyses with at least two studies, one overall pooled estimate shown by the review, and the later review version only. Of the 5,049 analyses here, 4,610 are also in that set. The floored Hartung-Knapp row of Table 2 (1,330 significant, against 1,591 unfloored in Table 1) touches that question.

Earlier article. The earlier article on this collection (reference [21] of the main article) used a data loader later found to misread some analyses. It carried no correction when its page was checked on 17 December 2026. A correction and re-analysis manuscript ("Two faults in a data-reading program and their effect on two published meta-research articles") has been written but not published; the present analysis groups analyses by comparison and outcome number, as that correction does.

Deviations from the plan:

1. REML estimation by score iteration was replaced by a search for the global maximum after one analysis with two maxima was found.
2. Twelve analyses with study years outside 1900 to 2026 were excluded from the coverage test after the first results had been seen.
3. The tolerance of metafor's confidence interval for tau squared was tightened for the comparison.
4. The validation sample was 443 analyses drawn from all analyses with at least three studies, rather than 400 plus edge cases.
5. A planned in-sample demonstration is not reported because it concerns an unpublished analysis.
6. Added on 9 December 2026: counts with tau squared zero, distinct study sets, and coverage expected from the conformal construction.
7. Added on 12 December 2026: matched-multiplier definitions, the approximations of earlier studies, weighting, selection, tie and normal-multiplier analyses, and the back-test of all later studies.
8. The plan stated that IntHout and colleagues used t(k-2); their worked example uses k-1.
9. Added on 12 December 2026, all post hoc: the fixed set of analyses significant under every CI definition, the variance shares in the coverage test, and the standard-error check for mean differences.
10. Added on 17 December 2026 after review, all post hoc: the comparator interval that ignores heterogeneity, the shares by what each review had pooled, and the count of analyses shared with the companion Hartung-Knapp floor analysis.
11. Added on 22 December 2026 after a further review, post hoc: coverage and the held-out variance share for binary-outcome analyses with and without a zero cell in any study (code/17_sparse_check.py; results/sparse_check.json).
12. Added on 23 December 2026 after a further review, post hoc: the simulated benchmark for last-published-study coverage, standard-error checks for standardised mean differences and risk differences, the zero-event exclusion sensitivity run for the comparison with Al Amer and Lin, and the cross-check of analyses with no overall estimate or no stored pooled weight (code/18_simulated_coverage.py, code/19_scale_pooled_checks.py).
13. Found on 23 December 2026: the planned exclusion of analyses with more than one subgroup did not take effect for files without a subgroup-number column, so 1,534 of the 5,049 primary analyses were pooled across subgroup labels. The primary set was not changed; the shares without them are in the main article (Results).

## S6. Reporting items

No reporting guideline fits a methodological study of this kind exactly. Two sets of items are listed. The first follows the topics for meta-epidemiological methodology research of Murad and Wang (reference [19] of the main article), adapted from PRISMA; the wording is ours.

| Topic | Where reported |
|---|---|
| Title and abstract identify a methodological secondary analysis | Title; Abstract (Methods) |
| Rationale and existing evidence | Introduction |
| Objective | Introduction, last paragraph |
| Protocol or plan, and its timing | Methods: Design and plan; Supplement section S5 |
| Source of data (no literature search for reviews was run) | Methods: Data |
| Eligibility of analyses | Methods: Data; coverage eligibility |
| Selection flow (in text; no diagram) | Results, first paragraph and coverage section |
| Data handling and effect measures | Methods: Data |
| Statistical methods and outcomes | Methods: Significance and prediction intervals; coverage |
| Non-independence within reviews | Methods: Clustering, weighting and selection; Results: Weighting and clustering |
| Sensitivity and subgroup analyses, planned or not | Tables 1 to 3; Supplement sections S2, S3, S5 |
| Checks of calculations | Methods: Checks and deviations; Supplement section S4 |
| Risk of bias of reviews or studies | Not assessed; the comparison is of calculations on the same data |
| Characteristics of included material | Results, first paragraph; Supplement section S3 |
| Results with uncertainty | Results; Tables 1 to 4 |
| Limitations and interpretation | Discussion |
| Funding, interests, data and code | Declarations |

Second, the items of the STROBE statement for observational studies are listed below, applied to reviews and analyses rather than people; the short labels are ours.

| Item | Topic | Where reported |
|---|---|---|
| 1 | Title and abstract | Title; structured abstract (the design is a secondary analysis of published reviews) |
| 2 | Background and rationale | Introduction |
| 3 | Objectives | Introduction, last paragraph; Methods: Design and plan |
| 4 | Study design | Methods: Design and plan |
| 5 | Setting and dates | Methods: Data (source and retrieval date to be supplied) |
| 6 | Participants (here: reviews and analyses) | Methods: Data; coverage eligibility |
| 7 | Variables | Methods: Data; Significance and prediction intervals |
| 8 | Data sources and measurement | Methods: Data, including standard-error checks |
| 9 | Bias | Methods: Clustering, weighting and selection; Results: Selection |
| 10 | Study size | All eligible analyses were used; no sample size calculation (Results, first paragraph) |
| 11 | Quantitative variables | Methods; strata in Table 3 and S2 |
| 12 | Statistical methods | Methods; missing years and ties: coverage section; sensitivity analyses: Tables 1 and 2 |
| 13 | Participant flow | Results, first paragraph and coverage section (no diagram) |
| 14 | Descriptive data | Results, first paragraph; S3 |
| 15 | Outcome data | Tables 1 to 4 |
| 16 | Main results | Results, with 95% intervals; relative and absolute risk not applicable |
| 17 | Other analyses | Results: weighting, selection, back-test; S1 to S3 |
| 18 | Key results | Discussion: Main findings |
| 19 | Limitations | Discussion: Limitations |
| 20 | Interpretation | Discussion; Conclusions |
| 21 | Generalisability | Discussion: Limitations |
| 22 | Funding | Declarations (to be supplied) |

## Supplementary references

S1. Vovk V, Gammerman A, Shafer G. Algorithmic Learning in a Random World. 2nd ed. Cham: Springer; 2022. doi:10.1007/978-3-031-06649-8.
