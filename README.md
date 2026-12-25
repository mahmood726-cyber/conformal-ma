# conformal-ma

**Honest out-of-sample evaluation of conformal vs standard prediction intervals in meta-analysis.**

**Validated result (P40 out-of-sample re-evaluation).** Out of sample (leave-one-out,
365 Cochrane review files, 6,595 held-out studies), conformal prediction intervals
covered 0.9407 of held-out studies against 0.9565 for the standard interval (micro;
conformal minus standard -0.0158, 95% CI -0.0252 to -0.0072).

| Leave-one-out coverage | standard | HKSJ | conformal |
|---|---|---|---|
| macro (365 review files) | 0.9684 | 0.9654 | 0.9034 |
| micro (6,595 held-out studies) | 0.9565 | 0.9557 | 0.9407 |

The result depends on the number of studies: conformal under-covered at *k* 5 to 9
(macro 0.846 against 0.985 for the standard interval) and over-covered at *k* 20 or
more (0.966 against 0.950). In the known-truth simulation (normal heterogeneity,
τ²=0.05, pooled over five selection scenarios and two true means) conformal covered 0.829 at *k* 5 and 0.965 at *k* 25, against 0.984 and
0.936 for the standard interval. With few studies, check this conformal interval's
coverage out of sample before using it. The DerSimonian–Laird core is validated
against R `metafor` 5.0.1 to machine precision (≤ 3×10⁻¹⁶).

Correction (4 Dec 2026): earlier versions of this README attributed the original in-sample result (92.1% conformal against 70.5% standard, 307 reviews) to circular in-sample grading and said that in simulation conformal "never overtakes" standard; the P40 validation found that the in-sample advantage came mostly from the original interval definitions, and less from in-sample grading, and the simulation above shows conformal above standard at *k* 25.

Validation: P40 out-of-sample re-evaluation (validation archive
conformal-ma-reproducible v1.0.0, DOI to be added). The corrected leave-one-out
evaluation is commit
[266718b](https://github.com/mahmood726-cyber/conformal-ma/commit/266718b833744132754e83874eb73853abef1db4),
with its failing test committed first
([7a201aa](https://github.com/mahmood726-cyber/conformal-ma/commit/7a201aa024bcd6958422c1b6c22cfbb042230d55),
`tests/test_pipeline_contract.py`). See also `paper/manuscript.md` and `VALIDATION.md`.

## Layout
- `src/conformal_core.py` — DL pooling + standard/HKSJ/conformal PIs (one shared predictive scale). metafor-validated.
- `src/dgp.py` — known-truth DGP (vendored from the truth-recovery bench) + non-normal random-effects laws + held-out new-study draw.
- `honest_coverage.py` — known-truth out-of-sample coverage harness.
- `pipeline.py` — honest leave-one-out coverage on the Pairwise70 Cochrane corpus (parametrised paths; no hardcoded data location).
- `tools/metafor_check.R` — R `metafor` cross-validation.
- `tests/` — unit tests (`pytest`).

## Reproduce
```bash
python -m pytest tests/ -q
python pipeline.py --data /path/to/Pairwise70/data --out data/output
python honest_coverage.py --reps 2000
Rscript tools/metafor_check.R
```
Data path can also be set via `CONFORMAL_DATA_DIR`.

## Phase 2 — can any method beat the field? (`LEADERBOARD.md`)

A second, harder question: can a pooled-mean estimator genuinely beat DL / REML /
HKSJ / Henmi–Copas / GRMA v10 / TGEP out-of-sample, without circularity? A fair
known-truth leaderboard (`leaderboard.py`, `src/methods.py`, scored against R
`metafor`/`hc`/GRMA/TGEP on identical datasets) says **no method dominates** — the
frontier is regime-specific: **HKSJ** for clean data, **Henmi–Copas** under
publication selection. A new adaptive candidate (**AdaptShrink**, a soft Egger-gated
REML↔PEESE blend) is competitive at the selection frontier (coverage closest to
nominal most often) but does **not** beat Henmi–Copas (it over-widens). Reported
honestly, with the truth-gate that caught a missing-baseline bug, in `LEADERBOARD.md`.

_Status: Phase 1 methods-correction complete (honest negative); Phase 2 leaderboard
complete (no method beats the established frontier; honest, well-characterised)._

<!-- journal-issue1:start -->
## Journal paper(s) from this project

This project has journal paper work in [journal-issue1/](journal-issue1/README.md). Read it before starting new analysis or writing. Nothing is peer reviewed or accepted. Status on 16 December 2026:

- `24-prediction-gap`: REVISED 12 Dec; AI review: minor revision, integrity accept; fresh independent AI review 22 Dec: minor revision (fixes applied, not re-reviewed; AI review is not peer review)

Portfolio target: 40 papers at PMC flagship quality.
<!-- journal-issue1:end -->
