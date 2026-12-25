"""Random-effects estimation and prediction intervals (own code; validated against metafor in 03_validate_metafor.py).

Conventions
-----------
yi, vi : study effects (analysis scale) and sampling variances.
REML tau2: root of the restricted-likelihood score (brentq), 0 if the score at 0 is <= 0.
Q-profile CI for tau2 (Viechtbauer 2007): generalised Q(tau2) = sum w (y - mu_w)^2, w = 1/(v + tau2).
Prediction interval for the true effect of a new study (Handbook 6.5 / Higgins 2009 form):
    mu +/- t_{df} * sqrt(tau2 + se_mu^2),  df = k-1 (Handbook) or k-2 (Higgins, IntHout).
Prediction interval for the OBSERVED effect of a new study with sampling variance v_new (used in part B):
    mu +/- t_{df} * sqrt(tau2 + se_mu^2 + v_new).
"""
from __future__ import annotations
import math
import numpy as np
from scipy import stats, optimize

Z975 = 1.959963984540054


def dl_tau2(yi, vi):
    wi = 1.0 / vi
    sw = wi.sum()
    mu = (wi * yi).sum() / sw
    Q = float((wi * (yi - mu) ** 2).sum())
    C = float(sw - (wi ** 2).sum() / sw)
    k = len(yi)
    return (max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0), Q


def _reml_score(t2, yi, vi):
    w = 1.0 / (vi + t2)
    sw = w.sum()
    mu = (w * yi).sum() / sw
    return 0.5 * ((w ** 2 * (yi - mu) ** 2).sum() - sw + (w ** 2).sum() / sw)


def _reml_ll(t2, yi, vi):
    """Restricted log-likelihood (up to a constant) at tau2 = t2."""
    w = 1.0 / (vi + t2)
    sw = w.sum()
    mu = (w * yi).sum() / sw
    return -0.5 * (np.log(vi + t2).sum() + math.log(sw) + (w * (yi - mu) ** 2).sum())


def reml_tau2(yi, vi):
    """REML estimate of tau2 (>= 0): GLOBAL maximiser of the restricted likelihood.

    The restricted likelihood can have more than one local maximum when sampling variances differ by orders of
    magnitude (found while validating against metafor, analysis id 6173), so a score root started at 0 is not
    enough. We evaluate a log grid plus 0, then refine around the best point (bounded scalar optimisation)."""
    yi = np.asarray(yi, float); vi = np.asarray(vi, float)
    k = len(yi)
    if k < 2:
        return 0.0
    top = (float(np.var(yi)) + float(vi.max())) * 1e3 + 1e-12
    bot = float(vi.min()) * 1e-6 + 1e-300
    grid = np.concatenate([[0.0], np.geomspace(bot, top, 400)])
    W = 1.0 / (vi[None, :] + grid[:, None])
    sw = W.sum(1)
    mu = (W * yi[None, :]).sum(1) / sw
    ll = -0.5 * (np.log(vi[None, :] + grid[:, None]).sum(1) + np.log(sw) + (W * (yi[None, :] - mu[:, None]) ** 2).sum(1))
    i = int(np.argmax(ll))
    if i == 0:
        # maximum at 0 if no refinement just above 0 beats it
        r = optimize.minimize_scalar(lambda t: -_reml_ll(t, yi, vi), bounds=(0.0, grid[1]), method="bounded", options=dict(xatol=1e-14))
        return float(r.x) if -r.fun > ll[0] + 1e-12 else 0.0
    lo, hi = grid[i - 1], grid[min(i + 1, len(grid) - 1)]
    r = optimize.minimize_scalar(lambda t: -_reml_ll(t, yi, vi), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-15 * max(1.0, hi)))
    t = float(r.x)
    # polish with the score root inside the bracket when the sign changes
    try:
        if _reml_score(lo, yi, vi) > 0 > _reml_score(hi, yi, vi):
            t = float(optimize.brentq(lambda u: _reml_score(u, yi, vi), lo, hi, xtol=1e-15, rtol=1e-14, maxiter=500))
    except Exception:
        pass
    return t if _reml_ll(t, yi, vi) >= ll[i] - 1e-12 else float(grid[i])


def pooled(yi, vi, tau2):
    w = 1.0 / (vi + tau2)
    sw = w.sum()
    mu = float((w * yi).sum() / sw)
    return mu, float(math.sqrt(1.0 / sw)), w, sw


def i2_typical(vi, tau2):
    """I2 = tau2 / (tau2 + typical within-study variance) (Higgins-Thompson), in %."""
    k = len(vi)
    wf = 1.0 / vi
    s2 = (k - 1) * wf.sum() / (wf.sum() ** 2 - (wf ** 2).sum())
    return 100.0 * tau2 / (tau2 + s2)


def qprofile_ci(yi, vi, alpha=0.05):
    """Q-profile CI for tau2 (lower, upper). Returns (lb, ub); 0 where Q(0) is below the chi-square quantile."""
    k = len(yi)
    def Q(t2):
        w = 1.0 / (vi + t2)
        mu = (w * yi).sum() / w.sum()
        return float((w * (yi - mu) ** 2).sum())
    q_hi = stats.chi2.ppf(1 - alpha / 2, k - 1)   # lower limit of tau2 solves Q = q_hi
    q_lo = stats.chi2.ppf(alpha / 2, k - 1)       # upper limit solves Q = q_lo
    q0 = Q(0.0)
    def solve(target):
        hi = max(1.0, float(np.var(yi))) * 2
        for _ in range(300):
            if Q(hi) < target:
                break
            hi *= 2
        else:
            return float("inf")
        return float(optimize.brentq(lambda t: Q(t) - target, 0.0, hi, xtol=1e-14, rtol=1e-13, maxiter=500))
    lb = 0.0 if q0 <= q_hi else solve(q_hi)
    ub = 0.0 if q0 <= q_lo else solve(q_lo)
    return lb, ub


def analyse(yi, vi, tau2_method="REML"):
    """Full set of quantities for one analysis (k >= 3)."""
    yi = np.asarray(yi, float); vi = np.asarray(vi, float)
    k = len(yi)
    t2_dl, Q = dl_tau2(yi, vi)
    t2 = reml_tau2(yi, vi) if tau2_method == "REML" else t2_dl
    mu, se, w, sw = pooled(yi, vi, t2)
    out = dict(k=k, Q=Q, tau2=t2, tau2_dl=t2_dl, mu=mu, se=se, I2=i2_typical(vi, t2))
    # Wald CI (z)
    out.update(ci_lo=mu - Z975 * se, ci_hi=mu + Z975 * se)
    # HKSJ (metafor knha, no floor) and floored variant
    q = float((w * (yi - mu) ** 2).sum() / (k - 1))
    for tag, qq in (("knha", q), ("knhaf", max(1.0, q))):
        se_k = math.sqrt(qq / sw)
        tc = stats.t.ppf(0.975, k - 1)
        out[f"se_{tag}"] = se_k
        out[f"ci_lo_{tag}"] = mu - tc * se_k
        out[f"ci_hi_{tag}"] = mu + tc * se_k
    out["q_hk"] = q
    # Prediction intervals for the true effect of a new study
    t1 = stats.t.ppf(0.975, k - 1)
    t2c = stats.t.ppf(0.975, k - 2) if k > 2 else float("nan")
    ps = math.sqrt(t2 + se ** 2)
    out.update(pi1_lo=mu - t1 * ps, pi1_hi=mu + t1 * ps, pi2_lo=mu - t2c * ps, pi2_hi=mu + t2c * ps)
    for tag in ("knha", "knhaf"):
        ps_k = math.sqrt(t2 + out[f"se_{tag}"] ** 2)
        out[f"pi1_lo_{tag}"] = mu - t1 * ps_k
        out[f"pi1_hi_{tag}"] = mu + t1 * ps_k
    # DL variant (the earlier prediction-gap method): DL tau2, Wald CI, t_{k-2}
    mu_d, se_d, _, _ = pooled(yi, vi, t2_dl)
    ps_d = math.sqrt(t2_dl + se_d ** 2)
    out.update(mu_dl=mu_d, se_dl=se_d, ci_lo_dl=mu_d - Z975 * se_d, ci_hi_dl=mu_d + Z975 * se_d,
               pi2_lo_dl=mu_d - t2c * ps_d, pi2_hi_dl=mu_d + t2c * ps_d,
               pi1_lo_dl=mu_d - t1 * ps_d, pi1_hi_dl=mu_d + t1 * ps_d)
    # exploratory: PI with tau2 at its Q-profile upper limit (REML mu, se refitted at that tau2)
    lb, ub = qprofile_ci(yi, vi)
    out.update(tau2_lb=lb, tau2_ub=ub)
    if math.isfinite(ub):
        mu_u, se_u, _, _ = pooled(yi, vi, ub)
        ps_u = math.sqrt(ub + se_u ** 2)
        out.update(pi1_lo_ub=mu_u - t1 * ps_u, pi1_hi_ub=mu_u + t1 * ps_u)
    else:
        out.update(pi1_lo_ub=float("nan"), pi1_hi_ub=float("nan"))
    return out


# ---------------------------------------------------------------- part B: PIs for an observed new study
def reml_fit(yi, vi):
    t2 = reml_tau2(yi, vi)
    mu, se, w, sw = pooled(yi, vi, t2)
    q = float((w * (yi - mu) ** 2).sum() / (len(yi) - 1))
    return dict(mu=mu, se=se, tau2=t2, k=len(yi), q=q, sw=sw)


def obs_pi(mu, var_mu, tau2, v_new, df):
    t = stats.t.ppf(0.975, df)
    h = t * math.sqrt(tau2 + var_mu + v_new)
    return mu - h, mu + h
