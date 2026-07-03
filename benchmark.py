"""benchmark.py -- fast, reproducible empirical-coverage benchmark for the three
meta-analytic prediction intervals (standard / HKSJ / conformal).

Why a separate benchmark?
-------------------------
``honest_coverage.py`` runs the full known-truth grid (all selection mechanisms x
all random-effects laws x several k x several mu) and dumps a large JSON report;
it is the definitive harness but is slow. This script is the *fast, glanceable*
companion the README points at: a small seeded grid that runs in a few seconds,
prints a coverage-vs-nominal table you can read at a glance, and writes a tidy
markdown + JSON artifact. It changes NO algorithm -- it only measures the
existing ``conformal_core`` PIs on the existing ``dgp`` draws.

What it measures
----------------
For each cell (random-effects law x k) it draws ``reps`` meta-analyses from a
known (mu, tau2), builds the three 95% PIs, draws a genuinely held-out new study
from the SAME model, and records whether each PI covers the new study's observed
effect ``y_new``. This is the honest out-of-sample coverage estimand (never
grading a method on a point it was fit to).

Monte Carlo tolerance (relaxed, per the project's statistics rules)
-------------------------------------------------------------------
Empirical coverage p_hat is a Monte Carlo estimate; do NOT compare it to nominal
with a tight tolerance. We report a 3-sigma band around p_hat using the binomial
standard error se = sqrt(p_hat (1 - p_hat) / n). A method is flagged:

    PASS    nominal (1 - alpha) lies within p_hat +/- 3 se           (calibrated)
    UNDER   the whole 3-sigma band is below nominal                  (under-covers)
    OVER    the whole 3-sigma band is above nominal                  (conservative)

3-sigma (not 2) keeps the flag conservative against Monte Carlo noise, matching
the atol~0.05 / 3-sigma guidance for stochastic checks.

Reproduce
---------
    python benchmark.py                 # default fast grid, prints table
    python benchmark.py --reps 3000      # tighter estimates
    python benchmark.py --out sim_output/benchmark   # write .md + .json

Every number is produced here from a fixed seed; nothing is hand-entered.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import dgp  # noqa: E402
import conformal_core as C  # noqa: E402

BASE_SEED = 20260619
METHODS = ("standard", "hksj", "conformal")


def coverage_cell(mu, tau2, k, re_dist, reps, alpha, rng):
    """Empirical out-of-sample y_new coverage for one (re_dist, k) cell.

    Returns dict: {method: {"cov", "se", "n"}, "n": n, "nominal": 1-alpha}.
    """
    hits = {m: 0 for m in METHODS}
    widths = {m: [] for m in METHODS}
    n = 0
    for _ in range(reps):
        y, v, _info = dgp.generate(mu, tau2, k, "none", rng, re_dist=re_dist)
        if not (np.all(np.isfinite(y)) and np.all(v > 0)):
            continue
        pis = C.all_pis(y, v, alpha=alpha)
        if any(pis[m] is None for m in METHODS):
            continue
        se_new = pis["se_new"]
        _theta_new, y_new, _ = dgp.draw_new_study(
            rng, mu, tau2, re_dist=re_dist, se_new=se_new)
        n += 1
        for m in METHODS:
            pi = pis[m]
            hits[m] += int(pi["lo"] <= y_new <= pi["hi"])
            widths[m].append(pi["width"])
    out = {"n": n, "nominal": 1 - alpha}
    for m in METHODS:
        p = hits[m] / n if n else float("nan")
        se = math.sqrt(p * (1 - p) / n) if n else float("nan")
        out[m] = {"cov": round(p, 4), "se": round(se, 4),
                  "mean_width": round(float(np.mean(widths[m])), 4) if widths[m] else None}
    return out


def verdict(cov, se, nominal, sigma=3.0):
    """PASS / UNDER / OVER using a `sigma`-SE Monte Carlo band (relaxed)."""
    lo, hi = cov - sigma * se, cov + sigma * se
    if lo <= nominal <= hi:
        return "PASS"
    return "UNDER" if hi < nominal else "OVER"


def run(mu, tau2, ks, re_dists, reps, alpha):
    rng = np.random.default_rng(BASE_SEED)
    cells = {}
    for re_dist in re_dists:
        for k in ks:
            cells[(re_dist, k)] = coverage_cell(
                mu, tau2, k, re_dist, reps, alpha, rng)
    return cells


def format_table(cells, alpha):
    nominal = 1 - alpha
    lines = []
    header = (f"| law | k | n | standard | HKSJ | conformal |"
              f" verdict (std/hksj/conf) |")
    sep = "|---|---|---|---|---|---|---|"
    lines.append(header)
    lines.append(sep)
    for (re_dist, k), cell in cells.items():
        vs = []
        cols = {}
        for m in METHODS:
            c = cell[m]
            v = verdict(c["cov"], c["se"], nominal)
            vs.append(v)
            cols[m] = f"{c['cov']:.3f}+/-{3 * c['se']:.3f}"
        lines.append(
            f"| {re_dist} | {k} | {cell['n']} | {cols['standard']} | "
            f"{cols['hksj']} | {cols['conformal']} | "
            f"{'/'.join(vs)} |")
    return "\n".join(lines)


def summarise(cells):
    """Count PASS/UNDER/OVER per method across all cells (the honest headline)."""
    summary = {m: {"PASS": 0, "UNDER": 0, "OVER": 0} for m in METHODS}
    nominal = None
    for cell in cells.values():
        nominal = cell["nominal"]
        for m in METHODS:
            summary[m][verdict(cell[m]["cov"], cell[m]["se"], nominal)] += 1
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reps", type=int, default=1500,
                    help="meta-analyses per cell (default 1500)")
    ap.add_argument("--ks", type=int, nargs="+", default=[6, 10, 20],
                    help="numbers of published studies to sweep")
    ap.add_argument("--re-dists", nargs="+", default=dgp.RE_DISTS,
                    help=f"random-effects laws (default {dgp.RE_DISTS})")
    ap.add_argument("--mu", type=float, default=0.2)
    ap.add_argument("--tau2", type=float, default=0.05)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--out", default=None,
                    help="path stem for .md + .json artifacts (optional)")
    args = ap.parse_args()

    if not (0.0 < args.alpha < 1.0):
        ap.error("--alpha must be in (0, 1)")
    if args.reps < 1:
        ap.error("--reps must be >= 1")

    t0 = time.time()
    print(f"[benchmark] reps={args.reps} ks={args.ks} re_dists={args.re_dists} "
          f"mu={args.mu} tau2={args.tau2} alpha={args.alpha} seed={BASE_SEED}",
          flush=True)
    cells = run(args.mu, args.tau2, args.ks, args.re_dists, args.reps, args.alpha)
    table = format_table(cells, args.alpha)
    summary = summarise(cells)
    secs = round(time.time() - t0, 1)

    print()
    print(table)
    print()
    print(f"Verdict counts across {len(cells)} cells "
          f"(nominal {1 - args.alpha:.2f}, 3-sigma Monte Carlo band):")
    for m in METHODS:
        s = summary[m]
        print(f"  {m:10s} PASS={s['PASS']}  UNDER={s['UNDER']}  OVER={s['OVER']}")
    print(f"[benchmark] done in {secs}s")

    if args.out:
        stem = Path(args.out)
        stem.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "meta": {"reps": args.reps, "ks": args.ks,
                     "re_dists": args.re_dists, "mu": args.mu,
                     "tau2": args.tau2, "alpha": args.alpha,
                     "seed": BASE_SEED, "seconds": secs},
            "cells": {f"{d}|k{k}": v for (d, k), v in cells.items()},
            "summary": summary,
        }
        stem.with_suffix(".json").write_text(
            json.dumps(payload, indent=2), encoding="utf-8")
        md = ["# conformal-ma coverage benchmark",
              "",
              f"Nominal coverage {1 - args.alpha:.2f}; {args.reps} reps/cell; "
              f"seed {BASE_SEED}; band = +/- 3 Monte Carlo SE.",
              "",
              table,
              "",
              "## Verdict counts",
              ""]
        for m in METHODS:
            s = summary[m]
            md.append(f"- **{m}**: PASS={s['PASS']} UNDER={s['UNDER']} "
                      f"OVER={s['OVER']}")
        stem.with_suffix(".md").write_text("\n".join(md) + "\n",
                                           encoding="utf-8")
        print(f"[benchmark] wrote {stem.with_suffix('.json')} and "
              f"{stem.with_suffix('.md')}")

    return cells


if __name__ == "__main__":
    main()
