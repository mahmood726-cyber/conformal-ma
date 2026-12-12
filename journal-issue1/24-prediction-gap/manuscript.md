# Prediction intervals in Cochrane meta-analyses: how often they include no effect depends on how they are calculated

**Article type:** Research (meta-research).

**Author:** [OWNER TO CONFIRM: full author list and order; as a journal editor the author should not be sole or senior author]

**Affiliations:** [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Prediction intervals in Cochrane meta-analyses

**Keywords:** Meta-Analysis as Topic; Prediction Interval; Heterogeneity; Confidence Interval; Systematic Reviews as Topic

## Abstract

**Background:** A meta-analysis combines studies into an average effect. A 95% prediction interval (PI) shows where the effect in a new, similar study may lie. Earlier research found that many statistically significant meta-analyses have a PI that includes no effect. We asked how much that share depends on how the intervals are calculated, and how often intervals built from earlier studies contain the result of the last-published study.

**Methods:** This secondary analysis used 595 Cochrane review data files; the main set had 5,049 meta-analyses (444 reviews) with at least three studies. A result was significant when the 95% confidence interval for the average excluded no effect. The planned calculation used a smaller multiplier for the confidence interval than for the PI. After seeing the results, we also used the same multiplier for both, as Cochrane's Review Manager software does. To test prediction, an interval built from the earlier studies, allowing for chance error in the new one, was compared with the last-published result.

**Results:** Of 2,065 significant meta-analyses, 72.3% (95% interval 68.6 to 76.1) had a PI including no effect with the planned calculation, and 51.5% (46.7 to 56.3) with a normal multiplier for both intervals. The choice Review Manager prompts gave 49.5%. Across seven calculations the range was 49.5% to 78.3%. Among 1,168 meta-analyses significant under all five confidence-interval definitions, changing only the PI multiplier gave 53.2% to 62.0% (post hoc). In the prediction test (1,948 meta-analyses), the main interval contained the last result in 96.7% (95.3 to 97.9) of cases: 98.5% for yes/no outcomes and 93.2% for outcomes measured on a scale. For yes/no outcomes, chance error in the single new study made up most of the predicted spread (median 80.7%). A planned alternative (conformal) method, which cannot reach 95% with few studies, contained 89.4%.

**Conclusions:** How often significant results have a PI including no effect depends substantially on the calculation, so reports should state the method used for both intervals. The prediction test does not show that PIs reported in reviews are accurate.

## Introduction

A random-effects meta-analysis reports an average effect with a confidence interval (CI). A prediction interval (PI) describes instead where the true effect of a similar new study may lie [1,2]. When between-study variance is not negligible the PI is wider than the CI, so a statistically significant average can sit beside a PI that includes no effect. Higgins and colleagues proposed a t multiplier with k-2 degrees of freedom, where k is the number of studies [2]; the current Cochrane Handbook gives k-1 [3].

How often this happens has already been studied. IntHout and colleagues took the first meta-analysis of each Cochrane intervention review published in 2009 to 2013 and reported that 72.4% of 479 statistically significant meta-analyses with I2 above zero had a 95% PI including the null or effects in the opposite direction [4]. They used the Hartung-Knapp method and also described differences by heterogeneity and number of studies. In critical care meta-analyses, Graham and Moran found that PIs often included the null [5]. Al Amer and Lin analysed 65,931 Cochrane meta-analyses with at least three studies, using a t-based CI and a PI with k-2; their counts imply that 45.6% of significant results (8,452 of 18,549) had a PI including the null [6]. Siemens and colleagues reported 74.7% of 261 significant meta-analyses in advanced cancer [7].

Prediction of later studies has also been examined. Al Amer and Lin used the first m studies of 27,692 Cochrane meta-analyses of binary outcomes to predict all later ones [8]; a correction to that article was published in 2026 [9]. Simulation studies show that PI coverage depends on the heterogeneity, the number and size of studies, and the construction method [10-12].

We therefore do not claim that either question is new. We add three things. First, on one set of analyses we show how much the share moves with the definition of the two intervals. Second, we account for several analyses coming from the same review. Third, we measure coverage for one held-out study per analysis, the last published, for binary and continuous outcomes and five interval methods, and examine which analyses that test leaves out.

## Methods

### Design and plan

This is a secondary analysis of aggregate data from published Cochrane reviews. The questions, eligibility rules, primary definition, interval methods and main sensitivity analyses were written down before any result for this set of analyses had been computed. The plan was not registered and carries no independent time stamp. Before the plan was written, a result of 71.9% from an analysis of the same review files with a different grouping of rows and different methods was known, and coverage of about 96% to 97% was expected for standard intervals. Analyses labelled post hoc were added after the planned results were known. Reporting follows the meta-epidemiology guidance of Murad and Wang [18] and relevant STROBE items [19] (Supplement, section S6).

### Data

We used 595 Cochrane review data files from the Pairwise70 collection [OWNER TO CONFIRM: source, retrieval date and version of the collection]. [OWNER TO CONFIRM: statement of Cochrane permission to use the data, with grantor, date and scope.] An analysis was one comparison and outcome within a review file (21,288 analyses), identified by both the comparison and the outcome number [OWNER TO CONFIRM: cite or declare any related manuscript on the reading of these files]. Its effect measure (risk, odds or Peto odds ratio; risk, mean or standardised mean difference; or generic inverse variance) was accepted only if it reproduced every stored study estimate from the raw data. Study effects were taken from the stored estimates, on the log scale for ratios, and standard errors from the stored confidence limits. In a check on 3,277 study rows with odds or risk ratios, 98.0% of these standard errors were within 1% of values computed from the counts. For mean differences (post hoc), all 9,935 study rows agreed within 1% with values computed from the group standard deviations and sizes. Other scales were not checked in this way.

The primary set had at least three usable studies, no more than one subgroup and no repeated study label. A wider set pooled all rows of each analysis with at least three studies.

### Significance and prediction intervals

Between-study variance (tau squared) was estimated by REML, taking the global maximum of the restricted likelihood. In the planned primary definition an analysis was significant when the Wald 95% CI (normal multiplier) excluded the null, and the PI was the estimate plus or minus t(k-1) times the square root of tau squared plus the squared standard error of the estimate. The planned alternative used t(k-2). Planned sensitivity analyses used the DerSimonian-Laird estimator, Hartung-Knapp-Sidik-Jonkman intervals [13-15] with and without a floor on the variance correction, all rows, the latest version of each review, the first eligible analysis per review, analyses with ten or more studies, and tau squared at the upper limit of its Q-profile interval [16]. I2 was calculated as the REML tau squared divided by the sum of tau squared and the typical within-study variance.

The planned definition uses a normal multiplier for the CI and a t multiplier for the PI, so the PI can include the null even when the estimated tau squared is zero. Review Manager instead uses the same multiplier for both: normal with a Wald CI, and t(k-1) with a Hartung-Knapp CI, which it prompts users to choose when tau squared is above zero and there are more than two studies [3]. Post hoc, we therefore applied definitions with matched multipliers (normal; t(k-1); t(k-2); and this Review Manager choice). We also approximated the design of IntHout and colleagues [4]: first binary or continuous analysis per review, at least two studies, Paule-Mandel tau squared, Hartung-Knapp intervals, t(k-1) as in their worked example, and tau squared above zero. Also post hoc, we compared PI multipliers on the fixed set of analyses that were significant under all five definitions of the CI.

### Coverage of the last-published study

Eligible analyses in the primary set had at least five studies, a year for every study and a single latest year. The latest study was predicted from the m = k-1 earlier ones. The target was its observed effect, so each interval also included the squared standard error of that study; this is wider than the PI for a true effect that reviews report. The five planned methods were REML with t(m-1), REML with t(m-2), REML with Hartung-Knapp variance and t(m-1), DerSimonian-Laird with t(m-2), and DerSimonian-Laird with floored Hartung-Knapp variance and t(m-1). We also planned a leave-one-out analysis, ignoring order. A conformal interval was planned too; it is reported in the Supplement (section S1), including its unfavourable result.

Post hoc, we added the REML interval with a normal multiplier, and a back-test closer to reference [8]: in binary-outcome analyses, the first 4, 5 or 10 studies predicted every later study.

### Clustering, weighting and selection

All intervals for proportions are 95% percentile intervals from 2,000 resamples of whole reviews. Post hoc, we gave each review equal weight, drew one analysis per review at random 2,000 times, removed the ten reviews with most significant analyses, calculated the design effect, and counted analyses with identical sets of study results once. We also counted how many results with zero estimated tau squared met the primary definition. For the coverage sample, also post hoc, we compared included and excluded analyses, using leave-one-out coverage as an order-free measure available for both; reweighted the included analyses to the distribution of number of studies, I2 and effect scale in all 2,922 analyses with at least five studies; and, where several studies shared the latest year, held out each in turn and averaged. We also calculated, post hoc, how much of each predictive variance came from the squared standard error of the held-out study.

### Checks and deviations

The estimation code was compared with metafor [17] on 443 analyses. During this check the planned REML algorithm was replaced by a search for the global maximum, because one likelihood had two maxima. We also excluded 12 analyses with impossible study years after first seeing the coverage results; unfiltered results are in the Supplement, which lists all deviations (section S5).

### Use of artificial intelligence

An AI system (Claude, Anthropic, used through Claude Code) [OWNER TO CONFIRM: model and version] wrote the analysis plan and code, ran the analyses, searched the literature, checked references and drafted the article, under the author's direction. Checks by other AI agents, including a re-computation from the raw review files, are not independent human verification. No person has independently repeated the analysis. The author is responsible for the content.

## Results

Of 21,288 analyses, 20,237 had a verified effect measure, 8,955 of these had at least three usable studies (527 reviews) and 5,049 (444 reviews) formed the primary set. The median number of studies was 5 (range 3 to 131), median I2 was 27.4%, and the estimated tau squared was zero in 1,892 analyses (37.5%). Under the Wald CI, 2,065 analyses (40.9%), from 330 reviews, were significant.

### Significant analyses whose PI includes the null

Under the planned primary definition 1,492 of 2,065 significant analyses (72.3%; 68.6 to 76.1) had a PI including the null. With t(k-2) the share was 78.3% (75.1 to 81.4). Of 630 significant analyses with zero estimated tau squared, 267 had a PI including the null under the primary definition only because the PI used a larger multiplier than the CI. When the multipliers were matched, shares were between 49.5% and 62.9% (Table 1). The significant set also changes with the CI multiplier, so the rows of Table 1 are not comparisons on identical analyses. Among the 1,168 analyses (204 reviews) that were significant under all five CI definitions, the share including the null was 53.2% with a normal PI multiplier, 60.6% with t(k-1) and 62.0% with t(k-2) (post hoc). These are analyses with stronger evidence, so the figures do not apply to all significant results. In 31.6% of the primary set, the lower limit of the 95% interval for tau squared was above zero.

**Table 1.** Significant analyses with a 95% PI including the null, by definition of the two intervals (primary set; intervals from resampling reviews). Matched definitions and the Review Manager choice were post hoc, except Hartung-Knapp.

| CI multiplier or method | PI multiplier | Significant | PI includes null | % (95% interval) |
|---|---|---|---|---|
| Normal (planned primary) | t(k-1) | 2,065 | 1,492 | 72.3 (68.6 to 76.1) |
| Normal (planned) | t(k-2) | 2,065 | 1,616 | 78.3 (75.1 to 81.4) |
| Normal | Normal | 2,065 | 1,063 | 51.5 (46.7 to 56.3) |
| t(k-1) | t(k-1) | 1,389 | 816 | 58.7 (52.6 to 64.5) |
| t(k-2) | t(k-2) | 1,210 | 761 | 62.9 (57.5 to 68.3) |
| Hartung-Knapp, t(k-1) (planned) | t(k-1) | 1,591 | 822 | 51.7 (46.4 to 56.9) |
| Review Manager prompted choice | matched | 1,662 | 822 | 49.5 (44.2 to 54.8) |

The approximation of the design of IntHout and colleagues gave 71.8% (51 of 71 analyses; 60.6 to 81.7), close to their 72.4% [4]. Following Al Amer and Lin [6] on all rows, with a t-based CI and a PI with t(k-2), gave 60.7% of significant analyses (1,492 of 2,458), higher than their 45.6%. We took k-2 for their CI because they report that PIs equalled CIs when tau squared was zero. Their selection of reviews and analyses differs, and they excluded studies with no events in either group; we could not attribute the gap.

Other planned choices changed the primary figure less (Table 2). Within the primary definition the share rose steeply with heterogeneity (Table 3; Figure 1). The pattern by number of studies depends on the multipliers. With a normal multiplier for both intervals (post hoc), the share rose from 21.3% at three studies to 82.7% at 20 or more. The high share at three studies under the planned definition therefore mainly reflects the difference between the two multipliers. The rise with heterogeneity was present under both. Under the exploratory upper limit of tau squared it was 98.2%; this mixes uncertainty about tau squared with the quantity of interest and is not an estimate we recommend.

**Table 2.** Planned sensitivity analyses of estimator and analysis set (normal CI unless stated).

| Analysis | Analyses | Reviews | Significant | % with PI including null (95% interval) |
|---|---|---|---|---|
| DerSimonian-Laird, t(k-1) | 5,049 | 444 | 2,100 | 72.0 (68.1 to 76.1) |
| DerSimonian-Laird, t(k-2) | 5,049 | 444 | 2,100 | 77.7 (74.2 to 81.4) |
| Floored Hartung-Knapp CI and PI, t(k-1) | 5,049 | 444 | 1,330 | 58.0 (52.4 to 63.8) |
| All rows, t(k-1) | 8,955 | 527 | 3,862 | 69.5 (66.2 to 72.8) |
| All rows, t(k-2) | 8,955 | 527 | 3,862 | 75.0 (71.9 to 77.8) |
| Latest review versions, t(k-1) | 5,033 | 441 | 2,060 | 72.3 (68.5 to 76.2) |
| First analysis per review, t(k-1) | 444 | 444 | 187 | 65.8 (58.8 to 72.4) |
| First analysis per review, t(k-2) | 444 | 444 | 187 | 75.4 (69.1 to 81.4) |
| Ten or more studies, t(k-1) | 1,212 | 144 | 743 | 72.7 (66.0 to 79.5) |

**Table 3.** Primary-set strata (share of significant analyses with a PI including the null, %, 95% interval).

| Stratum | Significant | Planned: t(k-1) | Planned: t(k-2) | Normal CI and PI (post hoc) |
|---|---|---|---|---|
| 3 studies | 347 | 79.3 (73.2 to 86.3) | 98.3 (96.4 to 99.7) | 21.3 (16.6 to 27.0) |
| 4 studies | 262 | 70.6 (61.7 to 80.2) | 83.6 (77.2 to 90.2) | 35.1 (26.7 to 44.2) |
| 5 to 9 studies | 713 | 69.0 (64.5 to 73.6) | 72.4 (68.2 to 76.9) | 55.5 (49.7 to 61.2) |
| 10 to 19 studies | 488 | 65.8 (57.3 to 74.5) | 65.8 (57.0 to 74.4) | 59.4 (50.9 to 67.8) |
| 20 or more studies | 255 | 85.9 (77.6 to 93.4) | 85.9 (77.9 to 93.4) | 82.7 (74.1 to 90.6) |
| I2 below 25% | 852 | 48.7 (43.5 to 53.9) | 61.0 (56.1 to 65.6) | 11.6 (7.3 to 17.4) |
| I2 25 to 75% | 640 | 83.3 (77.2 to 89.5) | 85.8 (80.8 to 91.0) | 71.9 (65.7 to 78.9) |
| I2 above 75% | 573 | 94.9 (91.6 to 97.8) | 95.5 (92.5 to 98.2) | 88.0 (83.3 to 92.1) |
| Ratio measures | 1,140 | 66.8 (61.6 to 72.2) | 73.5 (69.0 to 78.1) | 43.1 (37.4 to 49.6) |
| Difference measures | 925 | 79.0 (74.5 to 83.3) | 84.1 (80.4 to 87.7) | 61.8 (55.2 to 68.3) |
| Binary data | 1,049 | 67.3 (61.8 to 73.2) | 73.8 (69.2 to 78.2) | 43.3 (36.5 to 50.2) |
| Continuous data | 833 | 79.2 (74.4 to 83.8) | 84.6 (80.9 to 88.2) | 61.5 (54.0 to 68.4) |
| Generic inverse variance | 183 | 68.9 (58.2 to 80.1) | 74.9 (64.3 to 85.2) | 53.0 (40.0 to 66.4) |

![Two bar charts of the share of significant analyses whose prediction interval includes the null under three definitions. A, by number of studies: with t on k-1, 3 studies 79.3, 4 studies 70.6, 5 to 9 studies 69.0, 10 to 19 studies 65.8, 20 or more 85.9 per cent; with t on k-2, 98.3, 83.6, 72.4, 65.8, 85.9; with normal multipliers for both intervals, 21.3, 35.1, 55.5, 59.4, 82.7. B, by I squared: with t on k-1, below 25 per cent 48.7, 25 to 75 per cent 83.3, above 75 per cent 94.9; with t on k-2, 61.0, 85.8, 95.5; with normal multipliers, 11.6, 71.9, 88.0. Bars show 95 per cent intervals.](figures/figure1_pi_includes_null.png)

**Figure 1.** Significant analyses whose 95% PI includes the null, by number of studies (A) and I2 (B): Wald CI with two t multipliers for the PI (planned), and normal multipliers for both intervals (post hoc).

### Weighting and clustering

Significant analyses were concentrated: the median review contributed 3, the largest 122, and the top tenth of reviews (33) contributed 43.5%. The design effect of clustering was 4.0, so the 2,065 analyses carried about as much information as 516 independent ones. Weighting reviews equally gave 75.3% (72.0 to 78.9) with t(k-1) and 82.0% (78.9 to 84.8) with t(k-2). One random significant analysis per review gave a mean of 75.3% (central 95% of draws 72.1 to 78.5), and removing the ten largest contributors gave 75.1%. Among 1,682 significant analyses with distinct sets of study results the share was 72.7%. The analysis-weighted headline is thus slightly lower than the figure for a typical review.

### Coverage of the last-published study

Of 2,922 analyses with at least five studies, 377 lacked a year for some study, 585 had a tie for the latest year and 12 of the remainder had impossible years. This left 1,948 analyses from 256 reviews (median 7 earlier studies). All five planned t-based intervals covered more than 95% of last-published studies (Table 4; Figure 2). The post hoc normal-multiplier interval covered 93.5% (91.5 to 95.4). The planned conformal interval covered 89.4% (86.9 to 91.6), below the nominal level and the other intervals; with fewer than 19 earlier studies the version tested cannot reach 95% (Supplement, section S1). Median widths relative to REML with t(m-1) were 1.05 for REML with t(m-2), 1.00 for REML with Hartung-Knapp, 1.05 for DerSimonian-Laird with t(m-2) and 1.00 for DerSimonian-Laird with floored Hartung-Knapp.

**Table 4.** Coverage of the last-published study (1,948 analyses, 256 reviews), %.

| Interval for the observed effect | All analyses (95% interval) | Reviews weighted equally (95% interval) |
|---|---|---|
| REML, t(m-1) | 96.7 (95.3 to 97.9) | 97.3 (96.0 to 98.4) |
| REML, t(m-2) | 97.3 (96.2 to 98.4) | 97.7 (96.5 to 98.7) |
| REML, Hartung-Knapp, t(m-1) | 96.6 (95.3 to 97.9) | 96.8 (95.2 to 98.0) |
| DerSimonian-Laird, t(m-2) | 97.1 (95.8 to 98.4) | 97.9 (96.7 to 98.9) |
| DerSimonian-Laird, floored Hartung-Knapp, t(m-1) | 96.6 (95.2 to 97.9) | 97.2 (95.9 to 98.4) |

![Coverage of the last-published study. A, all 1,948 analyses: REML with t on m-1 96.7, REML with t on m-2 97.3, REML with Hartung-Knapp 96.6, DerSimonian-Laird 97.1, DerSimonian-Laird with floored Hartung-Knapp 96.6 per cent. B, by number of earlier studies, for REML t on m-1, REML t on m-2 and REML Hartung-Knapp: 4 studies 98.2, 99.7, 97.7; 5 to 9 studies 95.3, 95.8, 95.3; 10 or more 97.8, 98.1, 97.8. A dashed line marks 95 per cent.](figures/figure2_standard_coverage.png)

**Figure 2.** Coverage of the last-published study (A) and by number of earlier studies (B). Bars show 95% intervals from resampling reviews; the vertical axis starts at 90%.

Coverage with t(m-1) differed by scale: 98.6% for ratio and 93.9% (91.1 to 96.4) for difference measures. For continuous outcomes it was 93.2% (89.8 to 96.1), and for binary outcomes 98.5% (97.4 to 99.4). In the leave-one-out analysis (32,754 held-out studies) the five planned intervals covered 95.1% to 95.8%.

The two data types also differed in what the test examined. The held-out study's own squared standard error made up a median 80.7% of the predictive variance for binary outcomes and 31.5% for continuous outcomes; tau squared made up 5.3% and 56.5% (post hoc). High coverage for binary outcomes therefore says little about the heterogeneity part of the interval.

### Selection of the coverage sample

The 974 excluded analyses were similar to the 1,948 included in median number of studies (9 and 8) but had somewhat higher median I2 (43.4% and 37.7%) and were more often significant (54.1% and 47.7%). Mean leave-one-out coverage with t(m-1) was 96.3% in included and 95.7% in excluded analyses (difference 0.6 points; -0.1 to 1.3). Reweighting the included analyses to all 2,922 gave 96.8% (95.5 to 98.1). For 582 tied analyses with plausible years, mean coverage over the tied studies was 95.1% (93.2 to 96.9), and adding them to the sample gave 96.3% (2,530 analyses). These checks give no indication that selection explains coverage above 95%, but they cannot recover publication order where it is unknown.

### Predicting all later studies

In binary-outcome analyses, REML intervals with t(m-2) from the first 4, 5 and 10 studies covered 99.5%, 98.9% and 97.6% of later studies (1,010, 705 and 301 analyses). All later studies were covered in 98.1%, 94.9% and 89.7% of analyses. Al Amer and Lin reported 99.2%, 96.4% and 83.3% for the same values of m [8]. The counts in their Table 2 show that these are the shares of meta-analyses in which every later study was predicted, a stricter quantity than coverage of one new study. [OWNER TO CONFIRM: check these figures and this reading against the correction [9].]

## Discussion

### Main findings

A significant average effect frequently came with a PI that included no effect, but how frequently depended on construction. Across seven definitions the share ran from 49.5% to 78.3%. Part of that spread arises because the CI method decides which results count as significant; on a fixed set of analyses the PI multiplier alone moved the share by less, from 53.2% to 62.0%. The multiplier still matters: among all results significant with the Wald CI, it moved the share from 51.5% to 78.3%. The planned primary definition is at the high end. It follows the Handbook formula for the PI [3] but not Review Manager's matched multipliers, so it should not be read as the share that Cochrane forest plots would display. The closeness of our primary figure to that of IntHout and colleagues [4] is not by itself a replication, since the definitions differ; the closer approximation of their design gave a similar value, on only 71 analyses.

For the last-published study, the t-based intervals covered more than 95% overall but not for every data type: point estimates were below 95% for continuous outcomes. For binary outcomes most of the predictive variance was the sampling error of the single new study. With sparse data, that error rests on a normal approximation and zero-cell corrections, which may make intervals wide; we did not test this. These intervals are for an observed effect, so the result does not validate the narrower PI for a true effect. Simulations show under-coverage of conventional PIs in some settings with small heterogeneity and unequal study sizes [10]; averages over many analyses cannot exclude this for particular meta-analyses.

### Implications

A statement that a given share of significant meta-analyses has a PI crossing the null is incomplete without the CI method, the PI multiplier and the weighting. Review authors should report these with the PI.

### Limitations

The review files are a collection of uncertain representativeness, and results may not apply to other reviews. Only analyses with a verified effect measure were used, and the primary set excluded analyses with several subgroups or repeated study labels. We pooled every eligible analysis with a random-effects model, whatever model the review authors used and whether or not they reported a pooled estimate, so these are not all meta-analyses that were published as such. Resampling reviews and equal weighting address dependence within a review, but not studies or reviews that overlap across reviews. A PI assumes normally distributed true effects, which we did not test, and tau squared is imprecise with few studies. Normal approximations and zero-cell corrections for sparse binary data were taken as stored and not varied. The coverage test cannot separate the calibration of the heterogeneity part of an interval from that of the held-out study's own error. "Last published" rests on the year in the study label. Analyses without years or with ties are handled only by indirect checks. The matched definitions, fixed set, weighting, selection, variance-share and back-test analyses were post hoc. The plan was not registered, its author had seen related earlier results, and no person independent of the work has repeated the analysis. The literature search was targeted, not systematic.

## Conclusions

In 5,049 Cochrane meta-analyses, the share of significant results with a PI that included no effect ranged from 49.5% to 78.3% according to how the CI and PI were built. t-based intervals for an observed effect covered 96.6% to 97.3% of last-published studies overall, a figure that differed by data type and is weak evidence about the PI for a true effect. Both questions had been studied before; the contribution here is to show how definition, weighting and sample selection affect the answers.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles performed by each named author]

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author is an editor of the journal to which this article is submitted [OWNER TO CONFIRM]; an independent editor must handle it with external peer review, and the author must take no part in decisions about it. The author wrote the software that read the review files, wrote the earlier unpublished conformal analysis whose interval is tested in the Supplement, and maintains the Pairwise70 package [OWNER TO CONFIRM]. [OWNER TO CONFIRM: any other interests.]

**Ethics approval and consent:** Only aggregate data from published reviews were used; no ethics approval was sought [OWNER TO CONFIRM]. Consent for publication is not applicable.

**Data availability:** Aggregate and per-analysis results are in the supplementary files. Study-level Cochrane data are not redistributed; reviews can be found by their identifiers in the Cochrane Library. [OWNER TO CONFIRM: whether the Cochrane permission covers sharing of derived per-analysis results.]

**Code availability:** The analysis code is supplied with the supplementary files [OWNER TO CONFIRM: public repository, licence and archived DOI].

**Use of AI:** An AI system (Claude, Anthropic, used through Claude Code) wrote the analysis plan and code, ran the analyses, searched the literature, checked references, and drafted and revised this article under the author's direction. Other AI agents reviewed earlier versions; one of these reviews re-ran the main analysis scripts from the review files and led to further post hoc analyses. No independent human review or re-analysis has taken place. The AI system is not an author. [OWNER TO CONFIRM: wording, and that the author has checked the content and takes responsibility for it.]

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## References

1. Riley RD, Higgins JPT, Deeks JJ. Interpretation of random effects meta-analyses. BMJ. 2011;342:d549. doi:10.1136/bmj.d549. PMID: 21310794.
2. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. J R Stat Soc Ser A Stat Soc. 2009;172:137-159. doi:10.1111/j.1467-985X.2008.00552.x. PMID: 19381330.
3. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, editors. Chapter 10: Analysing data and undertaking meta-analyses (last updated November 2026). In: Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1. Cochrane; 2026. https://cochrane.org/handbook (accessed 12 December 2026).
4. IntHout J, Ioannidis JPA, Rovers MM, Goeman JJ. Plea for routinely presenting prediction intervals in meta-analysis. BMJ Open. 2016;6:e010247. doi:10.1136/bmjopen-2015-010247. PMID: 27406637.
5. Graham PL, Moran JL. Robust meta-analytic conclusions mandate the provision of prediction intervals in meta-analysis summaries. J Clin Epidemiol. 2012;65:503-510. doi:10.1016/j.jclinepi.2011.09.012. PMID: 22265586.
6. Al Amer FM, Lin L. Empirical assessment of prediction intervals in Cochrane meta-analyses. Eur J Clin Invest. 2021;51:e13524. doi:10.1111/eci.13524. PMID: 33595098.
7. Siemens W, Meerpohl JJ, Rohe MS, Buroh S, Schwarzer G, Becker G. Reevaluation of statistically significant meta-analyses in advanced cancer patients using the Hartung-Knapp method and prediction intervals: a methodological study. Res Synth Methods. 2022;13:330-341. doi:10.1002/jrsm.1543. PMID: 34932271.
8. Al Amer FM, Lin L. Prediction performance of earlier studies for later studies in Cochrane reviews. J Eval Clin Pract. 2025;31:e70172. doi:10.1111/jep.70172. PMID: 40569092.
9. Correction to "Prediction performance of earlier studies for later studies in Cochrane reviews". J Eval Clin Pract. 2026;32:e70443. doi:10.1111/jep.70443. PMID: 42030039.
10. Partlett C, Riley RD. Random effects meta-analysis: coverage performance of 95% confidence and prediction intervals following REML estimation. Stat Med. 2017;36:301-317. doi:10.1002/sim.7140. PMID: 27714841.
11. Nagashima K, Noma H, Furukawa TA. Prediction intervals for random-effects meta-analysis: a confidence distribution approach. Stat Methods Med Res. 2019;28:1689-1702. doi:10.1177/0962280218773520. PMID: 29745296.
12. Mátrai P, Kói T, Sipos Z, Farkas N. Assessing the properties of the prediction interval in random-effects meta-analysis. Res Synth Methods. 2026;17:517-537. doi:10.1017/rsm.2025.10055. PMID: 41992906.
13. Hartung J, Knapp G. On tests of the overall treatment effect in meta-analysis with normally distributed responses. Stat Med. 2001;20:1771-1782. doi:10.1002/sim.791. PMID: 11406840.
14. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. Stat Med. 2002;21:3153-3159. doi:10.1002/sim.1262. PMID: 12375296.
15. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. BMC Med Res Methodol. 2014;14:25. doi:10.1186/1471-2288-14-25. PMID: 24548571.
16. Viechtbauer W. Confidence intervals for the amount of heterogeneity in meta-analysis. Stat Med. 2007;26:37-52. doi:10.1002/sim.2514. PMID: 16463355.
17. Viechtbauer W. Conducting meta-analyses in R with the metafor package. J Stat Softw. 2010;36(3):1-48. doi:10.18637/jss.v036.i03.
18. Murad MH, Wang Z. Guidelines for reporting meta-epidemiological methodology research. Evid Based Med. 2017;22:139-142. doi:10.1136/ebmed-2017-110713. PMID: 28701372.
19. von Elm E, Altman DG, Egger M, Pocock SJ, Gotzsche PC, Vandenbroucke JP. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. Lancet. 2007;370:1453-1457. doi:10.1016/S0140-6736(07)61602-X. PMID: 18064739.
