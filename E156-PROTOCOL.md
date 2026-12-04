# E156 Protocol — `conformal-ma`

This repository is the source code and dashboard backing an E156 micro-paper on the [E156 Student Board](https://mahmood726-cyber.github.io/e156/students.html).

---

## `[26]` Conformal Prediction Intervals for Meta-Analysis: Out-of-Sample Coverage Across 365 Cochrane Review Files

**Type:** methods  |  ESTIMAND: Prediction interval coverage probability  
**Data:** 365 Cochrane review files (Pairwise70 dataset)

### 156-word body

Does a leave-one-out conformal prediction interval cover the effect in a new study better than the standard random-effects prediction interval out of sample? We used Cochrane-derived Pairwise70 data, 365 review files with at least five studies and 6,595 held-out studies, comparing standard, HKSJ and conformal intervals. Each study was held out and predicted from the others at its own standard error; independent R code (metafor) recomputed every real-data fit and interval. Under leave-one-out, micro coverage was 0.9407 for conformal against 0.9565 for standard, a difference of -0.0158 (95% CI -0.0252 to -0.0072). Conformal under-covered at k 5 to 9 (macro 0.846 against 0.985) and over-covered at k 20 or more (0.966 against 0.950). The in-sample advantage reported earlier came mostly from the original interval definitions, and out of sample conformal offered no coverage gain. This is one corpus graded against observed study estimates, not known true effects, and the result depends on the number of studies.

Correction (4 Dec 2026): earlier versions stated in-sample coverage of 92.1% (conformal) against 70.5% (standard) across 307 reviews; the P40 validation found that this in-sample advantage came mostly from the original interval definitions. Validation: P40 out-of-sample re-evaluation (validation archive conformal-ma-reproducible v1.0.0, DOI to be added); the corrected leave-one-out evaluation is commit 266718b (https://github.com/mahmood726-cyber/conformal-ma/commit/266718b833744132754e83874eb73853abef1db4). The E156 workbook entry was not changed by this correction; regenerating this file from the workbook would restore the in-sample text, and tests/test_no_insample_claim.py fails if it does.

### Submission metadata

```
Corresponding author: Mahmood Ahmad <mahmood.ahmad2@nhs.net>
ORCID: 0000-0001-9107-3704
Affiliation: Tahir Heart Institute, Rabwah, Pakistan

Links:
  Code:      https://github.com/mahmood726-cyber/conformal-ma
  Protocol:  https://github.com/mahmood726-cyber/conformal-ma/blob/main/E156-PROTOCOL.md
  Dashboard: https://mahmood726-cyber.github.io/conformal-ma/

References (topic pack: heterogeneity / prediction interval):
  1. Higgins JPT, Thompson SG. 2002. Quantifying heterogeneity in a meta-analysis. Stat Med. 21(11):1539-1558. doi:10.1002/sim.1186
  2. IntHout J, Ioannidis JP, Rovers MM, Goeman JJ. 2016. Plea for routinely presenting prediction intervals in meta-analysis. BMJ Open. 6(7):e010247. doi:10.1136/bmjopen-2015-010247

Data availability: No patient-level data used. Analysis derived exclusively
  from publicly available aggregate records. All source identifiers are in
  the protocol document linked above.

Ethics: Not required. Study uses only publicly available aggregate data; no
  human participants; no patient-identifiable information; no individual-
  participant data. No institutional review board approval sought or required
  under standard research-ethics guidelines for secondary methodological
  research on published literature.

Funding: None.

Competing interests: MA serves on the editorial board of Synthēsis (the
  target journal); MA had no role in editorial decisions on this
  manuscript, which was handled by an independent editor of the journal.

Author contributions (CRediT):
  [STUDENT REWRITER, first author] — Writing – original draft, Writing –
    review & editing, Validation.
  [SUPERVISING FACULTY, last/senior author] — Supervision, Validation,
    Writing – review & editing.
  Mahmood Ahmad (middle author, NOT first or last) — Conceptualization,
    Methodology, Software, Data curation, Formal analysis, Resources.

AI disclosure: Computational tooling (including AI-assisted coding via
  Claude Code [Anthropic]) was used to develop analysis scripts and assist
  with data extraction. The final manuscript was human-written, reviewed,
  and approved by the author; the submitted text is not AI-generated. All
  quantitative claims were verified against source data; cross-validation
  was performed where applicable. The author retains full responsibility for
  the final content.

Preprint: Not preprinted.

Reporting checklist: PRISMA 2020 (methods-paper variant — reports on review corpus).

Target journal: ◆ Synthēsis (https://www.synthesis-medicine.org/index.php/journal)
  Section: Methods Note — submit the 156-word E156 body verbatim as the main text.
  The journal caps main text at ≤400 words; E156's 156-word, 7-sentence
  contract sits well inside that ceiling. Do NOT pad to 400 — the
  micro-paper length is the point of the format.

Manuscript license: CC-BY-4.0.
Code license: MIT.

SUBMITTED: [ ]
```


---

_Auto-generated from the workbook by `C:/E156/scripts/create_missing_protocols.py`. If something is wrong, edit `rewrite-workbook.txt` and re-run the script — it will overwrite this file via the GitHub API._