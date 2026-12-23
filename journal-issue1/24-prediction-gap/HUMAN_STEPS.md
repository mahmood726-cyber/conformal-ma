# Human steps before submission (paper 24), about 4.5 hours

| # | Who | Task | Time |
|---|---|---|---|
| 1 | Owner | Paste the exact Cochrane permission (wording, grantor, date, scope). Check it covers use and sharing of per-analysis derived values (results/*.csv). If it does not, remove those files from the submission. | 20 min |
| 2 | Owner | Fill every [OWNER TO CONFIRM] in manuscript.md and supplement.md: authors (not sole or senior author, given the editor role), affiliations, ORCID, contact, roles, funding, ethics, interests, Pairwise70 source and version, the related loader correction, repository and DOI. Then rebuild both docx files and run code/verify_numbers.py. | 45 min |
| 3 | Human | Open the correction doi:10.1111/jep.70443 (the publisher refused automated access) and compare it with the paragraph "Predicting all later studies" (99.2/96.4/83.3 and the reading of Table 2). Change or remove that reading if the correction affects it. | 20 min |
| 4 | Human | Read the quoted numbers against their sources: IntHout 2016 (72.4% of 479; t with k-1 in the worked example), Al Amer and Lin 2021 (8,452 of 18,549), Siemens 2022, Handbook 6.5.1 section 10.10.4 (same multiplier for CI and PI in Review Manager). | 30 min |
| 5 | Owner | Decide the primary definition. The planned one (normal CI, t PI) is kept as planned and labelled; an editor may ask to lead with the matched Review Manager definition. Do not change it without saying it was changed after results. | 15 min |
| 6 | Independent statistician | Re-run code/02, 04, 05, 06, 12 and check Tables 1 and 4 and results/referee_checks.json (code/15); spot-check five analyses in Review Manager or metafor. | 60 min |
| 7 | Editor-in-chief | Name the independent handling editor. | 5 min |
| 8 | Owner | Package code and results for release without work/ (study-level data), __pycache__, *_pre_* and *_v1* files and internal notes. Check that no local paths remain (they were removed from the code and from code/PLAN.txt on 12 December 2026) and decide whether to release the plan file. | 30 min |
| 9 | Human | Check the S6 item labels against the published STROBE statement. | 15 min |
| 10 | Independent reviewer | Read the revised version: the fixes made on 12 December 2026 have had no independent re-review. | 45 min |

Not possible in this time: registering the analysis in advance, or an independent re-reading of all raw review files.

Added 17 December 2026: confirm the Cochrane role title in Competing interests; confirm the permission covers the public copy of the data files in the Pairwise70 repository (or take them down); publish the corrected repository documentation.
