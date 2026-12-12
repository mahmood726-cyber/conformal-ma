# E156 Protocol — `conformal-ma`

This repository is the source code and dashboard backing an E156 micro-paper on the [E156 Student Board](https://mahmood726-cyber.github.io/e156/students.html).

---

## `[26]` Conformal Prediction Intervals for Meta-Analysis: Distribution-Free Coverage Across 307 Cochrane Reviews

**Type:** methods  |  ESTIMAND: Prediction interval coverage probability  
**Data:** 307 Cochrane systematic reviews (Pairwise70 dataset)

### 156-word body

> **Correction (12 December 2026).** The result below (conformal about 92% coverage against about 70% for the standard interval) is wrong: it graded each interval on the same studies used to build it. Evaluated out-of-sample on 365 reviews, mean coverage was 96.8% for the standard interval and 90.3% for conformal, so conformal shows no advantage. The text below is kept as first written. See `README.md`.

Can distribution-free prediction intervals provide guaranteed coverage for the next study effect in meta-analysis without assuming normality? Conformal prediction was adapted for random-effects meta-analysis using leave-one-out nonconformity scores from DerSimonian-Laird estimates, then applied to 307 Cochrane reviews with at least four studies each, comparing coverage against standard and HKSJ prediction intervals. The method computes standardized residuals for each left-out study, takes the calibrated quantile, and projects the interval using median standard error as proxy for next-study variance. Conformal prediction intervals achieved 92.1% mean empirical coverage compared with 70.5% for standard and 67.0% for HKSJ intervals across 307 reviews. Standard intervals exhibited undercoverage in 76.5% of reviews, while conformal intervals were wider by a factor of 3.06 but maintained finite-sample guarantees. These findings suggest conventional prediction intervals systematically understate uncertainty about future study effects in heterogeneous meta-analyses. However, the limitation of wider intervals means conformal sets may be too conservative for clinical decisions requiring precise effect boundaries.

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