# Supplement: Prediction intervals that include no effect in significant Cochrane meta-analyses: dependence on how intervals are calculated, and a test against the last-published study

## S1. The planned conformal interval and the in-sample comparison

### S1.1 Why they were planned

An earlier unpublished analysis by the author reported that a conformal interval [S1] covered 91.9% of studies against 70.6% for a standard prediction interval (PI), with intervals about three times as wide. A later version of the same project did not confirm this advantage. The plan for the present study therefore included the conformal interval as a sixth method for predicting the last-published study, a leave-one-out analysis, and a demonstration of what the in-sample figure had measured. [OWNER TO CONFIRM: public location of the earlier project, or that it is unpublished.]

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

### S1.4 What the earlier in-sample figure measured

The earlier design built one interval from all k studies and counted how many of those same studies fell inside it. The conformal multiplier is calibrated on those studies' residuals. The standard comparator was the PI for a true effect, which omits the sampling error that observed study effects contain. Re-enacted on the 2,922 analyses with at least five studies, that design gave mean coverage of 92.4% for the conformal and 77.0% for the standard interval, with the conformal interval a median 1.67 times as wide (mean ratio 2.44). With a standard interval for an observed effect, still graded in-sample, the figures were 92.0% and 94.7%. With held-out studies they were 88.6% and 96.7% (leave-one-out; DerSimonian-Laird standard interval) and 89.4% and 97.1% (last-published study). The earlier advantage did not survive an appropriate target and held-out assessment.

![Mean coverage of standard and conformal intervals in four designs. Earlier design: standard 77.0, conformal 92.4 per cent. Same studies with matched target: 94.7 and 92.0. Leave-one-out: 96.7 and 88.6. Last-published study: 97.1 and 89.4. A dashed line marks 95 per cent.](figures/figure3_circular_vs_honest.png)

**Figure S2.** The standard and conformal intervals assessed in four ways.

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

## S5. Plan and deviations

The plan file is dated 9 December 2026. The writing time stated inside it (16:35) is later than the file's own modification time (16:33), so the time cannot be relied on; there is no registration or version-control record.

Deviations from the plan:

1. REML estimation by score iteration was replaced by a search for the global maximum after one analysis with two maxima was found.
2. Twelve analyses with study years outside 1900 to 2026 were excluded from the coverage test after the first results had been seen.
3. The tolerance of metafor's confidence interval for tau squared was tightened for the comparison.
4. The validation sample was 443 analyses drawn from all analyses with at least three studies, rather than 400 plus edge cases.
5. The re-enactment of the earlier in-sample design was added.
6. Added on 9 December 2026, after a first review: counts with tau squared zero, distinct study sets, and coverage expected from the conformal construction.
7. Added on 12 December 2026: matched-multiplier definitions, the approximations of earlier studies, weighting, selection, tie and normal-multiplier analyses, and the back-test of all later studies.
8. The plan stated that IntHout and colleagues used t(k-2); their worked example uses k-1.
9. Added on 12 December 2026 after a further review, all post hoc: the fixed set of analyses significant under every CI definition, the variance shares in the coverage test, and the standard-error check for mean differences.

## S6. Reporting items

No reporting guideline fits a methodological study of this kind exactly. The items of the STROBE statement for observational studies are listed below, applied to reviews and analyses rather than people; the short labels are ours.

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
