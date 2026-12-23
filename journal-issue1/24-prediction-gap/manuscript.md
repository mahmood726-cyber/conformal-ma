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

**Methods:** This secondary analysis used 595 Cochrane review data files; the main set had 5,049 meta-analyses (444 reviews) with at least three studies, each of which we pooled ourselves with a random-effects model. A result was significant when the 95% confidence interval (CI) for the average excluded no effect. The planned calculation used a smaller multiplier for the CI than for the PI. Cochrane's Review Manager software uses the same multiplier for both; we added such matched calculations after seeing the results. To test prediction, our main interval (built from the earlier studies with a t multiplier, and allowing for chance error in the new study) was compared with the last-published result.

**Results:** About half of 1,662 significant meta-analyses (49.5%; 95% interval 44.2 to 54.8) had a PI including no effect when calculated as Review Manager prompts users to (post hoc), against 72.3% (68.6 to 76.1) of 2,065 significant meta-analyses under the planned definition, which Review Manager does not produce. With a normal multiplier for both intervals it was 51.5% (95% interval 46.7 to 56.3; post hoc). A planned exclusion of analyses with several subgroups was not applied to every file; without the 1,534 analyses affected (post hoc), the matched shares were 47.1% and 44.2%. In the prediction test (1,948 meta-analyses), the main interval contained the last-published result in 96.7% (95.3 to 97.9) of cases, close to the 96.8% expected if the fitted model were true (post hoc simulation).

**Conclusions:** How often significant results have a PI including no effect depends substantially on the calculation, so reports should state the method used for both intervals. The prediction test does not show that PIs reported in reviews are accurate.

## Introduction

A random-effects meta-analysis reports an average effect with a confidence interval (CI). A prediction interval (PI) describes instead where the true effect of a similar new study may lie [1,2]. When between-study variance is not negligible the PI is wider than the CI, so a statistically significant average can sit beside a PI that includes no effect. Higgins and colleagues proposed a t multiplier with k-2 degrees of freedom, where k is the number of studies [2]; section 10.10.4.3 of the current Cochrane Handbook prints a formula with k-1 [3]. Cochrane's Review Manager software does not always use it: the Technical Supplement to the same chapter [4], and section 10.10.4.4, give a normal multiplier for the PI when the CI is a Wald interval, and t with k-1 when the CI uses the Hartung-Knapp method.

How often this happens has already been studied. IntHout and colleagues took the first meta-analysis of each Cochrane intervention review published in 2009 to 2013 and reported that 72.4% of 479 statistically significant meta-analyses with I2 above zero had a 95% PI including the null or effects in the opposite direction [5]. They used the Hartung-Knapp method and also described differences by heterogeneity and number of studies. In critical care meta-analyses, Graham and Moran found that PIs often included the null [6]. Al Amer and Lin analysed 65,931 Cochrane meta-analyses with at least three studies, using a t-based CI and a PI with k-2; their counts imply that 45.6% of significant results (8,452 of 18,549) had a PI including the null [7]. Siemens and colleagues reported 74.7% of 261 significant meta-analyses in advanced cancer [8].

Prediction of later studies has also been examined. Al Amer and Lin used the first m studies of 27,692 Cochrane meta-analyses of binary outcomes to predict all later ones [9]; a correction to that article was published in 2026 [10]. Simulation studies show that PI coverage depends on the heterogeneity, the number and size of studies, and the construction method [11-13].

We therefore do not claim that either question is new. We add three things. First, on one set of analyses we show how much the share moves with the definition of the two intervals. Second, we account for several analyses coming from the same review. Third, we measure coverage for one held-out study per analysis, the last published, for binary and continuous outcomes and five interval methods, and examine which analyses that test leaves out. The coverage statistic itself is not ours: it is the one Al Amer and Lin used (their equation 1, which adds the new study's variance) [9], following Higgins and colleagues [2].

## Methods

### Design and plan

This is a secondary analysis of aggregate data from published Cochrane reviews. The questions, eligibility rules, primary definition, interval methods and main sensitivity analyses were written down before any share or coverage figure for this set of analyses had been computed. The plan was not registered, carries no independent time stamp and was not under version control, so no record independent of the author shows that it came before the results. The timing evidence and two related results the author had already seen are given in Supplement section S5. Analyses labelled post hoc were added after the planned results were known. Reporting follows the meta-epidemiology guidance of Murad and Wang [19] and relevant STROBE items [20]; both are listed in the Supplement (section S6).

### Data

The study-level data are the 595 review data files (591 distinct Cochrane review numbers) of Pairwise70, an R data package (version 2.0.0, public commit c9115b3, https://github.com/mahmood726-cyber/Pairwise70). The same collection was used in an earlier article by the author [21]. The data were used with Cochrane's permission. The files were downloaded with an automated (Selenium) web browser using the author's access as a Cochrane review author. The package's public README instead describes extraction through the Cochrane Library's "official API and data export functionality"; it counts 501 unique datasets and notes that the data folder holds 595 files. All 595 files were read here.

An analysis was one comparison and outcome within a review file (21,288 analyses), identified by both the comparison and the outcome number. Its effect measure (risk, odds or Peto odds ratio; risk, mean or standardised mean difference; or generic inverse variance) was accepted only if it reproduced every stored study estimate from the raw data. Study effects were taken from the stored estimates, on the log scale for ratios, and standard errors from the stored confidence limits. In a check on 3,277 study rows with odds or risk ratios, 98.0% of these standard errors were within 1% of values computed from the counts. For mean differences (post hoc), all 9,935 study rows agreed within 1% with values computed from the group standard deviations and sizes. Post hoc, for standardised mean differences all 4,924 study rows agreed within 1% with the standard error computed from the group sizes. For risk differences, all 154 study rows without a zero cell agreed; the 275 rows with a zero cell did not, because the stored standard errors differ from the unadjusted formula there (the reason was not checked). Generic inverse variance analyses (450 of the 5,049, of which 183 of the 2,065 significant analyses) have no counts to check against, so their stored standard errors were taken as given.

The primary set had at least three usable studies and no repeated study label. Analyses with more than one subgroup were meant to be excluded, but the rule used a subgroup-number column that is absent from the files of 285 of the 444 reviews in the set, so 1,534 of the 5,049 analyses carry more than one subgroup label in the raw files and were pooled across their subgroups (found post hoc; see Results). We pooled each of these ourselves; for 424 of the 5,049 the review showed no overall estimate. A wider set pooled all rows of each analysis with at least three studies.

A companion manuscript, not yet published, uses the same 595 files to ask how often flooring the Hartung-Knapp variance changes whether a CI includes the null; its analysis set overlaps with this one (Supplement section S5), and neither manuscript reports the other's primary outcome.

### Significance and prediction intervals

Between-study variance (tau squared) was estimated by REML, taking the global maximum of the restricted likelihood. In the planned primary definition an analysis was significant when the Wald 95% CI (normal multiplier) excluded the null, and the PI was the estimate plus or minus t(k-1) times the square root of tau squared plus the squared standard error of the estimate. The planned alternative used t(k-2). Planned sensitivity analyses used the DerSimonian-Laird estimator, Hartung-Knapp-Sidik-Jonkman intervals [14-16] with and without a floor on the variance correction, all rows, the latest version of each review, the first eligible analysis per review, analyses with ten or more studies, and tau squared at the upper limit of its Q-profile interval [17]. I2 was calculated as the REML tau squared divided by the sum of tau squared and the typical within-study variance.

The planned definition uses a normal multiplier for the CI and a t multiplier for the PI, so the PI can include the null even when the estimated tau squared is zero. Review Manager instead uses the same multiplier for both: normal with a Wald CI, and t(k-1) with a Hartung-Knapp CI [4], which it prompts users to choose when tau squared is above zero and there are more than two studies [3]. Post hoc, we therefore applied definitions with matched multipliers (normal; t(k-1); t(k-2); and this Review Manager choice). We also approximated the design of IntHout and colleagues [5]: first binary or continuous analysis per review, at least two studies, Paule-Mandel tau squared, Hartung-Knapp intervals, t(k-1) as in their worked example, and tau squared above zero. Also post hoc, we compared PI multipliers on the fixed set of analyses that were significant under all five definitions of the CI.

### Coverage of the last-published study

Eligible analyses in the primary set had at least five studies, a year for every study and a single latest year. The latest study was predicted from the m = k-1 earlier ones. The target was its observed effect, so each interval also included the squared standard error of that study; this is wider than the PI for a true effect that reviews report. The five planned methods were REML with t(m-1), REML with t(m-2), REML with Hartung-Knapp variance and t(m-1), DerSimonian-Laird with t(m-2), and DerSimonian-Laird with floored Hartung-Knapp variance and t(m-1). We also planned a leave-one-out analysis, ignoring order. A conformal interval was planned too; it is reported in the Supplement (section S1), including its unfavourable result.

Post hoc, we added the REML interval with a normal multiplier, an interval that ignores heterogeneity (common-effect mean of the earlier studies, normal multiplier, plus the squared standard error of the held-out study) as a comparator, and a back-test closer to reference [9]: in binary-outcome analyses, the first 4, 5 or 10 studies predicted every later study.

### Published model

Post hoc, we repeated the main shares by what each review had pooled, using per-analysis flags from the companion analysis: whether the review showed an overall estimate (study weights summing to 99% to 101%), and which standard model reproduced those weights.

### Clustering, weighting and selection

All intervals for proportions are 95% percentile intervals from 2,000 resamples of whole reviews. Post hoc, we gave each review equal weight, drew one analysis per review at random 2,000 times, removed the ten reviews with most significant analyses, calculated the design effect, and counted analyses with identical sets of study results once. We also counted how many results with zero estimated tau squared met the primary definition. For the coverage sample, also post hoc, we compared included and excluded analyses, using leave-one-out coverage as an order-free measure available for both; reweighted the included analyses to the distribution of number of studies, I2 and effect scale in all 2,922 analyses with at least five studies; and, where several studies shared the latest year, held out each in turn and averaged. We also calculated, post hoc, how much of each predictive variance came from the squared standard error of the held-out study, and repeated the coverage and this share for binary-outcome analyses in which no study had a zero cell (no events, or events in every participant, in either arm). Separate scripts used separate random draws, so the same share can carry slightly different intervals: for the matched normal share in all 5,049 analyses, Table 1 gives 46.7 to 56.3 and the repeat in the published-model analysis gave 46.8 to 56.1 (the planned share, 68.6 to 76.1 in Table 1, gave 68.4 to 76.0). Table 1 intervals are the ones reported in the text.

### Simulated benchmark for coverage

Post hoc, to read the coverage against what a true model would give, we simulated each of the 1,948 analyses from its own fitted model: the REML average effect and tau squared from all its studies, with the stored study variances treated as known. In each of 200 replicates we drew every study effect from the normal distribution with that mean and variance (tau squared plus the study variance), built the five planned intervals from the earlier studies, and checked whether they contained the draw for the last-published study. Observed minus simulated coverage has a 95% interval from resampling reviews. For binary outcomes this treats the study variance as independent of the study effect, which real data do not.

### Checks and deviations

The estimation code was compared with metafor [18] on 443 analyses. During this check the planned REML algorithm was replaced by a search for the global maximum, because one likelihood had two maxima. We also excluded 12 analyses with impossible study years after first seeing the coverage results; unfiltered results are in the Supplement, which lists all deviations (section S5).

### Use of artificial intelligence

An AI system (Claude, Anthropic, used through Claude Code) wrote the analysis plan and code, ran the analyses, searched the literature, checked references and drafted the article, under the author's direction. No person has independently repeated the analysis. The author is responsible for the content.

## Results

Of 21,288 analyses, 20,237 had a verified effect measure, 8,955 of these had at least three usable studies (527 reviews) and 5,049 (444 reviews) formed the primary set. The median number of studies was 5 (range 3 to 131), median I2 was 27.4%, and the estimated tau squared was zero in 1,892 analyses (37.5%). Under the Wald CI, 2,065 analyses (40.9%), from 330 reviews, were significant.

### Significant analyses whose PI includes the null

The share depended on the definition: under the matched definitions that Review Manager uses it was about half (post hoc; Table 1), and under the planned primary definition 1,492 of 2,065 significant analyses (72.3%; 68.6 to 76.1) had a PI including the null. With t(k-2) the share was 78.3% (75.1 to 81.4). Of 630 significant analyses with zero estimated tau squared, 267 had a PI including the null under the primary definition only because the PI used a larger multiplier than the CI. When the multipliers were matched, shares were between 49.5% and 62.9% (Table 1). No Review Manager setting gives the planned combination of a normal CI and a t PI. The significant set also changes with the CI multiplier, so the rows of Table 1 are not comparisons on identical analyses. Among the 1,168 analyses (204 reviews) that were significant under all five CI definitions, the share including the null was 53.2% with a normal PI multiplier, 60.6% with t(k-1) and 62.0% with t(k-2) (post hoc). These are analyses with stronger evidence, so the figures do not apply to all significant results. In 31.6% of the primary set, the lower limit of the 95% interval for tau squared was above zero.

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

The approximation of the design of IntHout and colleagues gave 71.8% (51 of 71 analyses; 60.6 to 81.7), close to their 72.4% [5]. Following Al Amer and Lin [7] on all rows, with a t-based CI and a PI with t(k-2), gave 60.7% of significant analyses (1,492 of 2,458), higher than their 45.6%. We took k-2 for their CI because they report that PIs equalled CIs when tau squared was zero. Their selection of reviews and analyses differs, and they excluded studies with no events in either group. Dropping such studies and refitting (post hoc) changed no result: no risk ratio or odds ratio analysis contained one, because the ratio is undefined, and only 52 of the 8,955 analyses did (48 risk difference and 4 Peto odds ratio), leaving 1,492 of 2,458 (60.7%) unchanged. That exclusion therefore does not explain the gap, which we could not attribute.

The main shares changed little with what the review had pooled (post hoc). A cross-check of the 424 analyses with no overall estimate and the 57 with no stored pooled weight (post hoc) showed a fault in the primary set. In the raw files each study carries a subgroup label. All 367 analyses with no overall estimate whose weights add to a multiple of 100, and 22 of the 57 without weights, have more than one label, which suggests that the review pooled each subgroup separately and showed no overall estimate, while we pooled across subgroups. More generally, 1,534 of the 5,049 primary analyses (30.4%) have more than one subgroup label, because the exclusion rule did not apply to every file. Without them (3,515 analyses) the share of significant analyses with a PI including the null was 71.3% (67.0 to 75.7) under the planned definition, 47.1% (42.5 to 51.5) with matched normal multipliers and 44.2% (39.9 to 49.0) with the Review Manager choice; in the 1,534 it was 74.2%, 60.4% and 59.2%. The ordering of the definitions is unchanged but the matched shares are about 4 to 5 points lower. The 57 analyses without weights held 22 significant analyses, 15 of them with a PI including the null under normal multipliers. These checks were not used to change the primary set or Table 1.

Among the 4,625 primary analyses for which the review showed an overall estimate, they were 72.2% under the planned definition, 50.9% with matched normal multipliers and 48.7% with the Review Manager choice. Among analyses whose stored weights matched only a random-effects model, the matched normal share was 70.3%, but that group is selected towards tau squared above zero; where the weights matched a random-effects model, alone or together with a common-effect one, it was 51.8%.

Other planned choices changed the primary figure less (Table 2). Within the primary definition the share rose steeply with heterogeneity (Table 3; Figure 1). The pattern by number of studies depends on the multipliers. With a normal multiplier for both intervals (post hoc), the share rose from 21.3% at three studies to 82.7% at 20 or more. The high share at three studies under the planned definition therefore mainly reflects the difference between the two multipliers. In particular, the t(k-2) share of 98.3% at three studies uses a t multiplier with one degree of freedom (12.7), so that row mainly reflects the multiplier and is not a substantive finding. The rise with heterogeneity was present under both. Under the exploratory upper limit of tau squared it was 98.2%; this mixes uncertainty about tau squared with the quantity of interest and is not an estimate we recommend.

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

Of 2,922 analyses with at least five studies, 377 lacked a year for some study, 585 had a tie for the latest year and 12 of the remainder had impossible years. This left 1,948 analyses from 256 reviews (median 7 earlier studies). All five planned t-based intervals covered more than 95% of last-published studies (Table 4; Figure 2). The post hoc normal-multiplier interval covered 93.5% (91.5 to 95.4). The planned conformal interval covered 89.4% (86.9 to 91.6), below the nominal level and the other intervals; with fewer than 19 earlier studies the version tested cannot reach 95% (Supplement, section S1). The interval that ignores heterogeneity (post hoc) covered 82.2% (78.5 to 85.3) of last-published studies: 89.4% (86.1 to 92.7) for binary and 71.2% (64.9 to 77.2) for continuous outcomes. The test can therefore tell intervals apart, mainly for continuous outcomes, although it barely separates the five planned methods, which differ by less than 1 point. Median widths relative to REML with t(m-1) were 1.05 for REML with t(m-2), 1.00 for REML with Hartung-Knapp, 1.05 for DerSimonian-Laird with t(m-2) and 1.00 for DerSimonian-Laird with floored Hartung-Knapp.

**Table 4.** Coverage of the last-published study (1,948 analyses, 256 reviews), %.

| Interval for the observed effect | All analyses (95% interval) | Reviews weighted equally (95% interval) |
|---|---|---|
| REML, t(m-1) | 96.7 (95.3 to 97.9) | 97.3 (96.0 to 98.4) |
| REML, t(m-2) | 97.3 (96.2 to 98.4) | 97.7 (96.5 to 98.7) |
| REML, Hartung-Knapp, t(m-1) | 96.6 (95.3 to 97.9) | 96.8 (95.2 to 98.0) |
| DerSimonian-Laird, t(m-2) | 97.1 (95.8 to 98.4) | 97.9 (96.7 to 98.9) |
| DerSimonian-Laird, floored Hartung-Knapp, t(m-1) | 96.6 (95.2 to 97.9) | 97.2 (95.9 to 98.4) |

![Coverage of the last-published study. A, all 1,948 analyses: REML with t on m-1 96.7, REML with t on m-2 97.3, REML with Hartung-Knapp 96.6, DerSimonian-Laird 97.1, DerSimonian-Laird with floored Hartung-Knapp 96.6 per cent. B, by number of earlier studies, for REML t on m-1, REML t on m-2 and REML Hartung-Knapp: 4 studies 98.2, 99.7, 97.7; 5 to 9 studies 95.3, 95.8, 95.3; 10 or more 97.8, 98.1, 97.8. A dashed line marks 95 per cent.](figures/figure2_standard_coverage.png)

If the fitted random-effects model were true, the five planned intervals would be expected to cover 96.6% to 97.4% of last-published studies (post hoc). For REML with t(m-1) the expected coverage was 96.8% (96.6 to 97.0) against 96.7% observed, a difference of -0.1 points (-1.3 to 1.2), and the observed minus expected difference for the other four intervals lay between -0.2 and 0.0 points, all with intervals including zero. Coverage above 95% is therefore what these intervals give for an observed new effect when the model holds, not a sign of conservatism. By data type the picture differed: for binary outcomes coverage was 98.5% against 97.4% expected (difference 1.1 points; 0.1 to 1.9), and for continuous outcomes 93.2% against 95.9% expected (difference -2.8 points; -5.9 to 0.1), so the shortfall for continuous outcomes is at the edge of resampling uncertainty rather than clearly established.

**Figure 2.** Coverage of the last-published study (A) and by number of earlier studies (B). Bars show 95% intervals from resampling reviews; the vertical axis starts at 90%.

Coverage with t(m-1) differed by scale: 98.6% for ratio and 93.9% (91.1 to 96.4) for difference measures. For continuous outcomes it was 93.2% (89.8 to 96.1), and for binary outcomes 98.5% (97.4 to 99.4). In the leave-one-out analysis (32,754 held-out studies) the five planned intervals covered 95.1% to 95.8%.

The two data types also differed in what the test examined. The held-out study's own squared standard error made up a median 80.7% of the predictive variance for binary outcomes and 31.5% for continuous outcomes; tau squared made up 5.3% and 56.5% (post hoc). To see whether sparse data explain this, we restricted the 1,105 binary analyses to the 431 in which no study had a zero cell (post hoc). Coverage with t(m-1) was 97.9% (96.5 to 99.2) and the held-out study's squared standard error made up a median 71.7% of the predictive variance, against 98.5% and 80.7% in all binary analyses; in the 674 analyses with a zero cell they were 98.8% (97.7 to 99.7) and 86.8%. Zero cells therefore do not account for the high coverage, which remains driven largely by the held-out study's own variance. High coverage for binary outcomes therefore says little about the heterogeneity part of the interval.

### Selection of the coverage sample

The 974 excluded analyses were similar to the 1,948 included in median number of studies (9 and 8) but had somewhat higher median I2 (43.4% and 37.7%) and were more often significant (54.1% and 47.7%). Mean leave-one-out coverage with t(m-1) was 96.3% in included and 95.7% in excluded analyses (difference 0.6 points; -0.1 to 1.3). Reweighting the included analyses to all 2,922 gave 96.8% (95.5 to 98.1). For 582 tied analyses with plausible years, mean coverage over the tied studies was 95.1% (93.2 to 96.9), and adding them to the sample gave 96.3% (2,530 analyses). These checks give no indication that selection explains coverage above 95%, but they cannot recover publication order where it is unknown.

### Predicting all later studies

In binary-outcome analyses, REML intervals with t(m-2) from the first 4, 5 and 10 studies covered 99.5%, 98.9% and 97.6% of later studies (1,010, 705 and 301 analyses). All later studies were covered in 98.1%, 94.9% and 89.7% of analyses. Al Amer and Lin reported 99.2%, 96.4% and 83.3% for the same values of m [9]. The counts in their Table 2 show that these are the shares of meta-analyses in which every later study was predicted, a stricter quantity than coverage of one new study. We have not been able to read the published correction to that article [10], so this comparison is provisional.

## Discussion

### Main findings

A significant average effect frequently came with a PI that included no effect, but how frequently depended on construction. With the matched definitions that Review Manager uses, about half did: 49.5% with its prompted choice and 51.5% with normal multipliers for both intervals (both post hoc). The planned primary definition gave 72.3%. Across seven definitions the share ran from 49.5% to 78.3%. Part of that spread arises because the CI method decides which results count as significant; on a fixed set of analyses the PI multiplier alone moved the share by less, from 53.2% to 62.0%. The multiplier still matters: among all results significant with the Wald CI, it moved the share from 51.5% to 78.3%. The planned primary definition is at the high end. It follows the formula printed in section 10.10.4.3 of the Handbook for the PI [3], with a Wald CI, but not the calculation in Review Manager [4], so it should not be read as the share that Cochrane forest plots would display. The closeness of our primary figure to that of IntHout and colleagues [5] is not by itself a replication, since the definitions differ; the closer approximation of their design gave a similar value, on only 71 analyses.

For the last-published study, using the statistic of Al Amer and Lin [9], the t-based intervals covered more than 95% overall but not for every data type: point estimates were below 95% for continuous outcomes. An interval that ignored heterogeneity covered far less for continuous outcomes, so the test does carry information there. The excess over 95% is what a true model would give for an observed new effect (simulated 96.8% for REML with t(m-1)), and the continuous shortfall against 95.9% expected was -2.8 points (-5.9 to 0.1). For binary outcomes most of the predictive variance was the sampling error of the single new study. Restricting to analyses without zero cells left coverage and this variance share high, so sparse data are not the explanation. These intervals are for an observed effect, so the result does not validate the narrower PI for a true effect. Simulations show under-coverage of conventional PIs in some settings with small heterogeneity and unequal study sizes [11]; averages over many analyses cannot exclude this for particular meta-analyses.

### Implications

A statement that a given share of significant meta-analyses has a PI crossing the null is incomplete without the CI method, the PI multiplier and the weighting. Review authors should report these with the PI. For a single meta-analysis this means the number of studies, the estimator and estimate of the between-study variance, the CI method, and the PI formula with its multiplier.

A hypothetical example shows why. Take a log risk ratio of -0.35 with standard error 0.10, tau squared of 0.02 and six studies. The Wald 95% CI is -0.55 to -0.15. With a normal multiplier the PI is -0.69 to -0.01 and excludes no effect; with t(k-1) it is -0.80 to 0.10 and includes it. Review Manager would use the normal multiplier with this Wald interval. A report could read: "six studies; REML tau squared 0.02; Wald 95% CI -0.55 to -0.15; 95% PI -0.80 to 0.10, t multiplier with k-1 degrees of freedom".

### Limitations

The review files are a collection of uncertain representativeness, and results may not apply to other reviews. Only analyses with a verified effect measure were used, and the primary set excluded analyses with repeated study labels; the planned exclusion of analyses with several subgroups was not applied to every file (1,534 of 5,049 remain; Results). We pooled every eligible analysis with a random-effects model, whatever model the review authors used and whether or not they reported a pooled estimate, so these are not all meta-analyses that were published as such. Resampling reviews and equal weighting address dependence within a review, but not studies or reviews that overlap across reviews. A PI assumes normally distributed true effects, which we did not test, and tau squared is imprecise with few studies. Normal approximations and zero-cell corrections for sparse binary data were taken as stored and not varied. The coverage test cannot separate the calibration of the heterogeneity part of an interval from that of the held-out study's own error. Its target is an observed effect that includes the new study's own sampling error, so even 96.7% coverage, which the simulation reproduces if the model is true, is compatible with a wide range of behaviour of the PI for a true effect, which is the interval reviews report. "Last published" means only the study with the latest year in its label, not true publication order. Review Manager's calculations are taken from its documentation [3,4]; we did not run the software. Analyses without years or with ties are handled only by indirect checks. The matched definitions, fixed set, published-model, comparator, weighting, selection, variance-share and back-test analyses were post hoc. The plan was not registered or under version control, its author had seen related earlier results (including the conformal shortfall), and no person independent of the work has repeated the analysis. The literature search was targeted, not systematic. Open points that cannot be closed by further analysis (class X): the plan has no independent time stamp and its author had seen related results; "last published" is the latest year label, and 33.3% of the 2,922 eligible analyses were dropped for missing years, ties or impossible years, so true publication order is unrecoverable; the held-out target is an observed effect, so the test is weak evidence about the PI for a true effect, especially for binary outcomes; and the 595 files are of uncertain representativeness with overlapping reviews. Open points that need a person (class H): an independent repeat of the analysis, the provenance of the data files and the scope of Cochrane's permission, reading the published correction [10], the publication status of the companion manuscript and of the correction to reference [21], the decision whether to re-run the primary set without the analyses with several subgroups, the independent handling editor and the JATS checks, and the owner facts marked in the Declarations.

## Conclusions

In 5,049 Cochrane meta-analyses, about half of significant results had a PI including no effect under the matched definitions Review Manager uses (49.5% and 51.5%, post hoc), against 72.3% under the planned definition; across seven definitions the share ranged from 49.5% to 78.3%. t-based intervals for an observed effect covered 96.6% to 97.3% of last-published studies overall, a figure that differed by data type and is weak evidence about the PI for a true effect. Both questions had been studied before; the contribution here is to show how definition, weighting and sample selection affect the answers.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles performed by each named author]

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author works for Cochrane [OWNER TO CONFIRM: role title]. This study uses Cochrane review data, with Cochrane's permission, and examines calculations described in Cochrane's Handbook and used in its software. The author is an editor of the journal to which this article is submitted [OWNER TO CONFIRM]; an independent editor must handle it with external peer review, and the author must take no part in decisions about it. The author wrote the software that read the review files, wrote the earlier unpublished conformal analysis whose interval is tested in the Supplement, and maintains the Pairwise70 package [OWNER TO CONFIRM]. [OWNER TO CONFIRM: any other interests.]

**Still to be confirmed:** [OWNER TO CONFIRM: retrieval dates of the data files; who assembled them; how they were selected; which description of the download is correct; that Cochrane's permission covers automated download, processing by artificial intelligence tools, publication of derived results and the public copy of the data files; and the figures under "Predicting all later studies" against correction [10].]

**Related work:** The companion Hartung-Knapp floor manuscript is described in Methods. The earlier article on this collection [21] used a data loader later found to misread some analyses; a correction is in preparation (Supplement section S5). [OWNER TO CONFIRM: publish the correction first and cite it.]

**Ethics approval and consent:** Only aggregate data from published reviews were used; no ethics approval was sought [OWNER TO CONFIRM]. Consent for publication is not applicable.

**Data availability:** Aggregate and per-analysis results are in the supplementary files. The study-level data are Cochrane content. The 595 review data files that hold them are in the public Pairwise70 repository (https://github.com/mahmood726-cyber/Pairwise70, commit c9115b3). The package description gives its licence as MIT; its README applies that licence to the code and says that the data are derived from Cochrane reviews published under various Cochrane licences. The reviews can also be obtained from the Cochrane Library through their identifiers. No study-level rows are distributed with this article. [OWNER TO CONFIRM: whether the Cochrane permission covers sharing of the derived per-analysis results.]

**Code availability:** The analysis code is supplied with the supplementary files, with the two per-analysis input tables it reads (effect measure by analysis; what each review pooled). The working folder of study-level data is not part of the deposit. [OWNER TO CONFIRM: public repository, licence and archived DOI.]

**Use of AI:** An AI system (Claude, Anthropic, used through Claude Code) wrote the analysis plan and code, ran the analyses, searched the literature, checked references, and drafted and revised this article under the author's direction. No independent human review or re-analysis has taken place. The AI system is not an author. [OWNER TO CONFIRM: model and version; wording, and that the author has checked the content and takes responsibility for it.]

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## References

1. Riley RD, Higgins JPT, Deeks JJ. Interpretation of random effects meta-analyses. BMJ. 2011;342:d549. doi:10.1136/bmj.d549. PMID: 21310794.
2. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. J R Stat Soc Ser A Stat Soc. 2009;172:137-159. doi:10.1111/j.1467-985X.2008.00552.x. PMID: 19381330.
3. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, editors. Chapter 10: Analysing data and undertaking meta-analyses (last updated November 2026). In: Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1. Cochrane; 2026. https://cochrane.org/handbook (accessed 12 December 2026).
4. McKenzie JE, Veroniki AA, van Valkenhoef G, Higgins JPT, Deeks JJ. Technical Supplement to Chapter 10: Statistical algorithms in Review Manager [last updated October 2026]. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA, editors. Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1. Cochrane; 2026. https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/technical-supplement-chapter-10-statistical-algorithms (accessed 17 December 2026).
5. IntHout J, Ioannidis JPA, Rovers MM, Goeman JJ. Plea for routinely presenting prediction intervals in meta-analysis. BMJ Open. 2016;6:e010247. doi:10.1136/bmjopen-2015-010247. PMID: 27406637.
6. Graham PL, Moran JL. Robust meta-analytic conclusions mandate the provision of prediction intervals in meta-analysis summaries. J Clin Epidemiol. 2012;65:503-510. doi:10.1016/j.jclinepi.2011.09.012. PMID: 22265586.
7. Al Amer FM, Lin L. Empirical assessment of prediction intervals in Cochrane meta-analyses. Eur J Clin Invest. 2021;51:e13524. doi:10.1111/eci.13524. PMID: 33595098.
8. Siemens W, Meerpohl JJ, Rohe MS, Buroh S, Schwarzer G, Becker G. Reevaluation of statistically significant meta-analyses in advanced cancer patients using the Hartung-Knapp method and prediction intervals: a methodological study. Res Synth Methods. 2022;13:330-341. doi:10.1002/jrsm.1543. PMID: 34932271.
9. Al Amer FM, Lin L. Prediction performance of earlier studies for later studies in Cochrane reviews. J Eval Clin Pract. 2025;31:e70172. doi:10.1111/jep.70172. PMID: 40569092.
10. Correction to "Prediction performance of earlier studies for later studies in Cochrane reviews". J Eval Clin Pract. 2026;32:e70443. doi:10.1111/jep.70443. PMID: 42030039.
11. Partlett C, Riley RD. Random effects meta-analysis: coverage performance of 95% confidence and prediction intervals following REML estimation. Stat Med. 2017;36:301-317. doi:10.1002/sim.7140. PMID: 27714841.
12. Nagashima K, Noma H, Furukawa TA. Prediction intervals for random-effects meta-analysis: a confidence distribution approach. Stat Methods Med Res. 2019;28:1689-1702. doi:10.1177/0962280218773520. PMID: 29745296.
13. Mátrai P, Kói T, Sipos Z, Farkas N. Assessing the properties of the prediction interval in random-effects meta-analysis. Res Synth Methods. 2026;17:517-537. doi:10.1017/rsm.2025.10055. PMID: 41992906.
14. Hartung J, Knapp G. On tests of the overall treatment effect in meta-analysis with normally distributed responses. Stat Med. 2001;20:1771-1782. doi:10.1002/sim.791. PMID: 11406840.
15. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. Stat Med. 2002;21:3153-3159. doi:10.1002/sim.1262. PMID: 12375296.
16. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. BMC Med Res Methodol. 2014;14:25. doi:10.1186/1471-2288-14-25. PMID: 24548571.
17. Viechtbauer W. Confidence intervals for the amount of heterogeneity in meta-analysis. Stat Med. 2007;26:37-52. doi:10.1002/sim.2514. PMID: 16463355.
18. Viechtbauer W. Conducting meta-analyses in R with the metafor package. J Stat Softw. 2010;36(3):1-48. doi:10.18637/jss.v036.i03.
19. Murad MH, Wang Z. Guidelines for reporting meta-epidemiological methodology research. Evid Based Med. 2017;22:139-142. doi:10.1136/ebmed-2017-110713. PMID: 28701372.
20. von Elm E, Altman DG, Egger M, Pocock SJ, Gotzsche PC, Vandenbroucke JP. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. Lancet. 2007;370:1453-1457. doi:10.1016/S0140-6736(07)61602-X. PMID: 18064739.
21. Ahmad M. Modern random-effects methods change the significance judgement of Cochrane pairwise meta-analyses in 8.2% of cases. Synthēsis. 2026;2(6). https://synthesis-medicine.org/index.php/journal/article/view/cochrane-modern-re (accessed 17 December 2026).
