"""Conformal Meta-Analysis: Held-Out Prediction Calibration for Evidence Synthesis.

Standard prediction intervals assume:
  - Normal random-effects distribution
  - Known variance components
  - Asymptotic approximation (t_{k-2})

Conformal-style prediction sets provide:
  - Held-out empirical calibration without assuming normal random effects
  - Fewer parametric assumptions than standard prediction intervals
  - Diagnostics for multimodal, skewed, heavy-tailed effect distributions
  - Held-out checks for reviews with at least k=5 studies

Method: Split conformal prediction adapted for meta-analysis.
For each review, compute leave-one-out nonconformity scores,
then construct the prediction set from the (1-alpha) quantile.

Applied to eligible Pairwise70 Cochrane reviews. Compare coverage of:
  1. Standard PI (t_{k-2}, assumes normality)
  2. Conformal-style PI (calibrated held-out coverage)
  3. HKSJ PI (Knapp-Hartung adjusted)

Key question: How often does the standard PI FAIL to cover
the effect that a new study would find?
"""

import csv
import json
import math
import os
import time
import numpy as np
import pyreadr
from pathlib import Path
from scipy import stats as sp_stats

ROOT = Path(__file__).resolve().parent
OUTPUT_DIR = ROOT / 'data' / 'output'


def resolve_pairwise_dir() -> Path:
    """Resolve the Pairwise70 data directory without machine-specific paths."""
    candidates = []
    env_dir = os.environ.get('PAIRWISE70_DATA')
    if env_dir:
        candidates.append(Path(env_dir))
    candidates.extend([
        ROOT.parent / 'Pairwise70' / 'data',
        ROOT.parent / 'pairwise70' / 'data',
        ROOT.parent / 'Pairwise70' / 'inst' / 'extdata',
    ])

    for candidate in candidates:
        if candidate.exists() and any(candidate.glob('*.rda')):
            return candidate

    searched = ', '.join(str(path) for path in candidates)
    raise FileNotFoundError(
        'Pairwise70 .rda files were not found. Set PAIRWISE70_DATA or '
        f'place Pairwise70 next to this repo. Searched: {searched}'
    )


# ═══════════════════════════════════════════════════
# CONFORMAL PREDICTION FOR META-ANALYSIS
# ═══════════════════════════════════════════════════

def conformal_prediction_set(yi, sei, alpha=0.05):
    """Compute conformal prediction set for the next study's effect.

    Uses full conformal (leave-one-out) approach:
    1. For each study i, fit DL on the remaining k-1 studies
    2. Compute nonconformity score: |yi - theta_{-i}| / sqrt(sei^2 + tau2_{-i})
    3. The (1-alpha) quantile of scores defines the prediction set radius

    Returns: prediction set [lo, hi] for held-out calibration checks.
    """
    k = len(yi)
    if k < 4:
        return None

    scores = np.zeros(k)

    for i in range(k):
        # Leave-one-out
        yi_loo = np.delete(yi, i)
        sei_loo = np.delete(sei, i)

        # DL on k-1 studies
        wi = 1.0 / sei_loo**2
        sw = np.sum(wi)
        theta_fe = np.sum(wi * yi_loo) / sw
        Q = float(np.sum(wi * (yi_loo - theta_fe)**2))
        C = float(sw - np.sum(wi**2) / sw)
        tau2 = max(0, (Q - (k - 2)) / C) if C > 0 else 0

        ws = 1.0 / (sei_loo**2 + tau2)
        sws = np.sum(ws)
        theta_loo = float(np.sum(ws * yi_loo) / sws)

        # Nonconformity score: standardized residual
        sigma_pred = math.sqrt(sei[i]**2 + tau2)
        scores[i] = abs(yi[i] - theta_loo) / sigma_pred

    # Quantile for prediction set
    # For conformal, use ceil((1-alpha)*(k+1))/k quantile
    q_level = math.ceil((1 - alpha) * (k + 1)) / k
    q_level = min(q_level, 1.0)
    threshold = np.quantile(scores, q_level)

    # Full-data DL for center
    wi = 1.0 / sei**2
    sw = np.sum(wi)
    theta_fe = np.sum(wi * yi) / sw
    Q = float(np.sum(wi * (yi - theta_fe)**2))
    C = float(sw - np.sum(wi**2) / sw)
    tau2 = max(0, (Q - (k - 1)) / C) if C > 0 else 0
    ws = 1.0 / (sei**2 + tau2)
    sws = np.sum(ws)
    theta = float(np.sum(ws * yi) / sws)
    se_theta = float(1.0 / math.sqrt(sws))

    # Prediction set: theta +/- threshold * sigma_pred_new
    # Use median SE as proxy for new study's SE
    se_new = float(np.median(sei))
    sigma_pred_new = math.sqrt(se_new**2 + tau2)
    conformal_lo = theta - threshold * sigma_pred_new
    conformal_hi = theta + threshold * sigma_pred_new

    return {
        'theta': theta,
        'se_theta': se_theta,
        'tau2': tau2,
        'conformal_lo': conformal_lo,
        'conformal_hi': conformal_hi,
        'conformal_width': conformal_hi - conformal_lo,
        'threshold': float(threshold),
        'scores': scores.tolist(),
    }


def standard_prediction_interval(theta, se_theta, tau2, k, alpha=0.05):
    """Standard PI: theta +/- t_{k-2} * sqrt(tau2 + se^2). Assumes normality."""
    if k < 3:
        return None
    t_crit = sp_stats.t.ppf(1 - alpha / 2, k - 2)
    pi_se = math.sqrt(tau2 + se_theta**2)
    return {
        'standard_lo': theta - t_crit * pi_se,
        'standard_hi': theta + t_crit * pi_se,
        'standard_width': 2 * t_crit * pi_se,
    }


def hksj_prediction_interval(yi, sei, theta, tau2, k, alpha=0.05):
    """HKSJ-adjusted PI with the Cochrane/RevMan variance floor."""
    if k < 3:
        return None
    ws = 1.0 / (sei**2 + tau2)
    sws = np.sum(ws)
    q_hksj_raw = float(np.sum(ws * (yi - theta)**2) / (k - 1))
    q_hksj = max(1.0, q_hksj_raw)
    se_hksj = math.sqrt(q_hksj / sws)

    t_crit = sp_stats.t.ppf(1 - alpha / 2, k - 1)
    pi_se = math.sqrt(tau2 + se_hksj**2)
    return {
        'hksj_lo': theta - t_crit * pi_se,
        'hksj_hi': theta + t_crit * pi_se,
        'hksj_width': 2 * t_crit * pi_se,
        'hksj_scale_raw': q_hksj_raw,
        'hksj_scale': q_hksj,
    }


def heldout_interval_coverage(yi, sei):
    """Empirical coverage from intervals fit without the held-out study."""
    k = len(yi)
    covered = {'conformal': 0, 'standard': 0, 'hksj': 0}
    scorable = {'conformal': 0, 'standard': 0, 'hksj': 0}

    for i in range(k):
        yi_train = np.delete(yi, i)
        sei_train = np.delete(sei, i)
        k_train = len(yi_train)

        conf = conformal_prediction_set(yi_train, sei_train, alpha=0.05)
        if conf is not None:
            scorable['conformal'] += 1
            if conf['conformal_lo'] <= yi[i] <= conf['conformal_hi']:
                covered['conformal'] += 1

            std = standard_prediction_interval(
                conf['theta'], conf['se_theta'], conf['tau2'], k_train, 0.05
            )
            if std is not None:
                scorable['standard'] += 1
                if std['standard_lo'] <= yi[i] <= std['standard_hi']:
                    covered['standard'] += 1

            hksj = hksj_prediction_interval(
                yi_train, sei_train, conf['theta'], conf['tau2'], k_train, 0.05
            )
            if hksj is not None:
                scorable['hksj'] += 1
                if hksj['hksj_lo'] <= yi[i] <= hksj['hksj_hi']:
                    covered['hksj'] += 1

    return {
        name: (covered[name] / scorable[name] if scorable[name] else np.nan)
        for name in covered
    }


# ═══════════════════════════════════════════════════
# DATA LOADING
# ═══════════════════════════════════════════════════

def load_review(rda_path):
    result = pyreadr.read_r(str(rda_path))
    df = list(result.values())[0].copy()
    df.columns = df.columns.str.replace(' ', '.', regex=False)
    review_id = rda_path.stem.split('_')[0]

    import pandas as pd
    groups = []
    for (grp, num), sub in df.groupby(['Analysis.group', 'Analysis.number']):
        has_binary = (sub['Experimental.cases'].notna() & (sub['Experimental.cases'] > 0)).any()
        groups.append({'grp': grp, 'num': num, 'k': len(sub), 'binary': has_binary})
    if not groups: return None
    gdf = pd.DataFrame(groups)
    binary = gdf[gdf['binary']]
    best = binary.loc[binary['k'].idxmax()] if len(binary) > 0 else gdf.loc[gdf['k'].idxmax()]
    primary = df[(df['Analysis.group'] == best['grp']) & (df['Analysis.number'] == best['num'])]

    has_binary = (primary['Experimental.cases'].notna() & (primary['Experimental.cases'] > 0)).any()
    scale = 'ratio' if has_binary else ('ratio' if (primary['Mean'].dropna() > 0).all() else 'difference')

    if scale == 'ratio':
        v = (primary['Mean'].notna() & (primary['Mean'] > 0) & primary['CI.start'].notna() & (primary['CI.start'] > 0) & primary['CI.end'].notna() & (primary['CI.end'] > 0))
        sub = primary[v]
        if len(sub) < 4: return None
        yi = np.log(sub['Mean'].values.astype(float))
        sei = (np.log(sub['CI.end'].values.astype(float)) - np.log(sub['CI.start'].values.astype(float))) / (2 * 1.96)
    else:
        v = primary['Mean'].notna() & primary['CI.start'].notna() & primary['CI.end'].notna()
        sub = primary[v]
        if len(sub) < 4: return None
        yi = sub['Mean'].values.astype(float)
        sei = (sub['CI.end'].values.astype(float) - sub['CI.start'].values.astype(float)) / (2 * 1.96)

    ok = (sei > 0) & np.isfinite(yi) & np.isfinite(sei)
    yi, sei = yi[ok], sei[ok]
    if len(yi) < 4: return None
    return {'review_id': review_id, 'yi': yi, 'sei': sei, 'k': len(yi), 'scale': scale}


# ═══════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════

# The evaluation reported in the manuscript and in data/output/conformal_loo_summary.json: honest
# leave-one-out prediction coverage with the shared-scale intervals of src/conformal_core.py. Each held-out
# study i is predicted from the OTHER k-1 studies at its own standard error and graded on its observed y_i.
# (heldout_interval_coverage above keeps the original interval definitions, whose standard/HKSJ intervals omit
# the held-out study's sampling variance; it is retained for its pinned tests and is not the reported analysis.)

import argparse  # noqa: E402
import sys  # noqa: E402

sys.path.insert(0, str(ROOT / 'src'))
import conformal_core as C  # noqa: E402

METHODS = ('standard', 'hksj', 'conformal')


def loo_coverage(yi, sei, alpha=0.05):
    """Per-method honest LOO coverage for one review (k >= 5 so every fold keeps >= 4 studies)."""
    yi = np.asarray(yi, float)
    vi = np.asarray(sei, float) ** 2
    k = len(yi)
    if k < 5:
        return None
    hits = {m: 0 for m in METHODS}
    folds = {m: 0 for m in METHODS}
    for i in range(k):
        pis = C.all_pis(np.delete(yi, i), np.delete(vi, i), alpha=alpha, se_new=float(np.sqrt(vi[i])))
        for m in METHODS:
            if pis[m] is None:
                continue
            folds[m] += 1
            hits[m] += int(pis[m]['lo'] <= yi[i] <= pis[m]['hi'])
    cov = {m: (hits[m] / folds[m] if folds[m] else float('nan')) for m in METHODS}
    full = C.all_pis(yi, vi, alpha=alpha)
    wr = (full['conformal']['width'] / full['standard']['width']
          if full['standard']['width'] > 0 else float('nan'))
    return {'cov': cov, 'hits': hits, 'folds': folds, 'tau2': full['fit']['tau2'],
            'I2': C.i_squared(full['fit']['Q'], k), 'width_ratio_conf_std': wr}


def _wilson(h, n, z=1.96):
    if n == 0:
        return (float('nan'), float('nan'))
    p = h / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    hw = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5)
    return ((c - hw) / d, (c + hw) / d)


def main(argv=None):
    ap = argparse.ArgumentParser(description='Honest leave-one-out PI coverage on Pairwise70')
    ap.add_argument('--data', type=Path, default=None,
                    help='folder of Pairwise70 .rda files (else CONFORMAL_DATA_DIR / PAIRWISE70_DATA / sibling clone)')
    ap.add_argument('--out', type=Path, default=Path(os.environ.get('CONFORMAL_OUT_DIR', str(OUTPUT_DIR))))
    ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--min-k', type=int, default=5)
    args = ap.parse_args(argv)
    data = args.data or (Path(os.environ['CONFORMAL_DATA_DIR']) if os.environ.get('CONFORMAL_DATA_DIR')
                         else resolve_pairwise_dir())
    if not data.is_dir():
        sys.exit(f'data dir not found: {data}')
    args.out.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    results = []
    micro = {m: [0, 0] for m in METHODS}
    for rda in sorted(data.glob('*.rda')):
        review = load_review(rda)
        if review is None or review['k'] < args.min_k:
            continue
        r = loo_coverage(review['yi'], review['sei'], alpha=args.alpha)
        if r is None:
            continue
        for m in METHODS:
            micro[m][0] += r['hits'][m]
            micro[m][1] += r['folds'][m]
        results.append({'review_id': review['review_id'], 'k': review['k'], 'scale': review['scale'],
                        'tau2': round(r['tau2'], 4), 'I2': round(r['I2'], 1),
                        'cov_standard': round(r['cov']['standard'], 4),
                        'cov_hksj': round(r['cov']['hksj'], 4),
                        'cov_conformal': round(r['cov']['conformal'], 4),
                        'width_ratio_conf_std': round(r['width_ratio_conf_std'], 3)})
    n = len(results)
    elapsed = time.time() - t0
    if n == 0:
        sys.exit('no reviews passed filtering')

    def col(name):
        return np.array([row[name] for row in results], float)
    means = {m: float(np.nanmean(col(f'cov_{m}'))) for m in METHODS}
    meds = {m: float(np.nanmedian(col(f'cov_{m}'))) for m in METHODS}
    wr = col('width_ratio_conf_std')
    micro_cov = {m: (micro[m][0] / micro[m][1] if micro[m][1] else float('nan')) for m in METHODS}
    micro_ci = {m: _wilson(micro[m][0], micro[m][1]) for m in METHODS}
    I2 = col('I2')
    strata = {'low (<25)': I2 < 25, 'mod (25-75)': (I2 >= 25) & (I2 <= 75), 'high (>75)': I2 > 75}
    strat_out = {}
    for label, mask in strata.items():
        if mask.sum() == 0:
            continue
        row = {m: round(float(np.nanmean(col(f'cov_{m}')[mask])), 4) for m in METHODS}
        row['n'] = int(mask.sum())
        strat_out[label] = row

    print(f'reviews: {n}   held-out studies: {micro["standard"][1]}')
    for m in METHODS:
        print(f'  {m:10s} macro {means[m]:.4f}  micro {micro_cov[m]:.4f}  '
              f'[{micro_ci[m][0]:.4f}, {micro_ci[m][1]:.4f}]')

    fields = list(results[0].keys())
    with open(args.out / 'conformal_loo_results.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(results)
    summary = {'n_reviews': n, 'n_heldout_studies': micro['standard'][1], 'alpha': args.alpha,
               'loo_coverage_macro_mean': {m: round(means[m], 4) for m in METHODS},
               'loo_coverage_macro_median': {m: round(meds[m], 4) for m in METHODS},
               'loo_coverage_micro': {m: round(micro_cov[m], 4) for m in METHODS},
               'loo_coverage_micro_95CI': {m: [round(micro_ci[m][0], 4), round(micro_ci[m][1], 4)]
                                           for m in METHODS},
               'median_width_ratio_conf_std': round(float(np.nanmedian(wr)), 3),
               'by_heterogeneity': strat_out,
               'elapsed_seconds': round(elapsed, 1),
               'note': 'Honest out-of-sample LOO: each held-out study predicted from the other k-1 at its own '
                       'SE; no method sees its test point. macro = mean of per-review coverages; micro = pooled '
                       'over all held-out studies.'}
    with open(args.out / 'conformal_loo_summary.json', 'w', encoding='utf-8') as f:
        json.dump(summary, f, indent=2)
    print(f'saved -> {args.out}/')


if __name__ == '__main__':
    main()
