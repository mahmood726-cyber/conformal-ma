# DEVIATIONS: real departures from the written plan (code/PLAN.txt)

Only changes to what was planned are listed here. Analyses added after seeing results (post hoc) are listed in Supplement S5, items 6 to 13, and are labelled post hoc in the text. The plan itself was not registered and has no independent time stamp (class X).

1. **Subgroup exclusion not applied to every file (found 23 December 2026).** The plan restricted the primary set to analyses with no more than one subgroup. The script used the column `Subgroup.number`, which is absent from the files of 285 of the 444 reviews in the primary set, so 1,534 of 5,049 primary analyses (30.4%) have more than one raw `Subgroup` label and were pooled across subgroups. Effect: the shares of significant analyses with a PI including the null are 71.3 / 47.1 / 44.2% without them (planned / matched normal / Review Manager choice) against 72.3 / 51.5 / 49.5% in the primary set. Primary set and Table 1 unchanged; disclosed in the paper; decision to re-run is class H (CHECKS.md, N1). Evidence: results/scale_pooled_checks.json, code/19_scale_pooled_checks.py.
2. REML estimation by score iteration was replaced by a search for the global maximum after one analysis with two maxima was found (Supplement S5, item 1).
3. Twelve analyses with study years outside 1900 to 2026 were excluded from the coverage test after the first results had been seen (S5, item 2).
4. The tolerance of metafor's confidence interval for tau squared was tightened for the comparison (S5, item 3).
5. The validation sample was 443 analyses from all analyses with at least three studies, instead of 400 plus edge cases (S5, item 4).
6. A planned in-sample demonstration is not reported in the main article because it concerns an unpublished analysis (S5, item 5).
7. The plan stated that IntHout and colleagues used t(k-2); their worked example uses k-1 (S5, item 8). The plan also stated 16:35 as writing time; file stamps read 16:33 (plan), 16:34 (first summary), 16:36 (first fits) and cannot settle the order (S5).
