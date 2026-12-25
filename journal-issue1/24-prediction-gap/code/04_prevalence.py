"""Step 4 (question A): among significant random-effects analyses with k>=3, the share whose 95% PI includes the null.
Cluster-aware: bootstrap over reviews (2000, seed 20261209). Writes results/prevalence.json, prevalence_strata.csv."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from pi_core import Z975
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv")
D = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a"))
assert len(D) == len(F) == int(A.use_A_all.sum())
D["k"] = D["k"].astype(int)
D["kbin"] = pd.cut(D.k, [2, 3, 4, 9, 19, 10**6], labels=["3", "4", "5-9", "10-19", ">=20"])
D["i2bin"] = pd.cut(D.I2, [-1, 25, 75, 101], labels=["<25", "25-75", ">75"], right=False)
rng = np.random.default_rng(20261209); B = 2000

def excl0(lo, hi): return (lo > 0) | (hi < 0)
def incl0(lo, hi): return (lo <= 0) & (hi >= 0)

def summarise(df, sig, inc, boot=True):
    """sig, inc: boolean Series aligned to df. Returns counts, share, cluster-bootstrap CI, review-level macro."""
    s = sig.to_numpy(); n_sig = int(s.sum()); n_inc = int((s & inc.to_numpy()).sum())
    out = dict(n=int(len(df)), reviews=int(df.review.nunique()), n_sig=n_sig, n_sig_pi_incl_null=n_inc,
               pct=100 * n_inc / n_sig if n_sig else None, pct_sig=100 * n_sig / len(df) if len(df) else None)
    if boot and n_sig:
        g = df.assign(_s=s, _i=s & inc.to_numpy()).groupby("review")[["_s", "_i"]].sum()
        S, I = g._s.to_numpy(float), g._i.to_numpy(float); m = len(g)
        idx = rng.integers(0, m, size=(B, m))
        ss, ii = S[idx].sum(1), I[idx].sum(1)
        ok = ss > 0
        p = 100 * ii[ok] / ss[ok]
        out["ci95_cluster"] = [float(np.percentile(p, 2.5)), float(np.percentile(p, 97.5))]
        has = S > 0
        out["review_level_mean_pct"] = float(100 * np.mean(I[has] / S[has]))
        out["reviews_with_sig"] = int(has.sum())
    return out

P = D[D.use_A_primary]; ALL = D
def variant(df, ci, pi):
    lo, hi = ci; plo, phi = pi
    return summarise(df, excl0(df[lo], df[hi]), incl0(df[plo], df[phi]))
R_ = {}
R_["V1_primary_REML_Wald_t(k-1)"] = variant(P, ("ci_lo", "ci_hi"), ("pi1_lo", "pi1_hi"))
R_["V2_REML_Wald_t(k-2)"] = variant(P, ("ci_lo", "ci_hi"), ("pi2_lo", "pi2_hi"))
R_["V3_DL_Wald_t(k-2)_earlier_method"] = variant(P, ("ci_lo_dl", "ci_hi_dl"), ("pi2_lo_dl", "pi2_hi_dl"))
R_["V3b_DL_Wald_t(k-1)"] = variant(P, ("ci_lo_dl", "ci_hi_dl"), ("pi1_lo_dl", "pi1_hi_dl"))
R_["V4_REML_HKSJ_knha_t(k-1)"] = variant(P, ("ci_lo_knha", "ci_hi_knha"), ("pi1_lo_knha", "pi1_hi_knha"))
R_["V5_REML_HKSJ_floored_t(k-1)"] = variant(P, ("ci_lo_knhaf", "ci_hi_knhaf"), ("pi1_lo_knhaf", "pi1_hi_knhaf"))
R_["V6_all_rows_REML_Wald_t(k-1)"] = variant(ALL, ("ci_lo", "ci_hi"), ("pi1_lo", "pi1_hi"))
R_["V7_all_rows_REML_Wald_t(k-2)"] = variant(ALL, ("ci_lo", "ci_hi"), ("pi2_lo", "pi2_hi"))
R_["V8_latest_version_only_t(k-1)"] = variant(P[P.latest_version], ("ci_lo", "ci_hi"), ("pi1_lo", "pi1_hi"))
first = P.sort_values(["review", "group", "number"]).groupby("review").head(1)
R_["V9_first_analysis_per_review_t(k-1)"] = variant(first, ("ci_lo", "ci_hi"), ("pi1_lo", "pi1_hi"))
R_["V9b_first_analysis_per_review_t(k-2)"] = variant(first, ("ci_lo", "ci_hi"), ("pi2_lo", "pi2_hi"))
R_["V10_k>=10_t(k-1)"] = variant(P[P.k >= 10], ("ci_lo", "ci_hi"), ("pi1_lo", "pi1_hi"))
Pu = P[np.isfinite(P.pi1_lo_ub)]
R_["V11_exploratory_PI_with_tau2_upper_QP_limit"] = variant(Pu, ("ci_lo", "ci_hi"), ("pi1_lo_ub", "pi1_hi_ub"))
# descriptive extras on the primary set
sigP = excl0(P.ci_lo, P.ci_hi)
extra = dict(n_primary=int(len(P)), n_reviews=int(P.review.nunique()), n_sig=int(sigP.sum()),
             n_tau2_zero=int((P.tau2 == 0).sum()), pct_tau2_zero=float(100 * (P.tau2 == 0).mean()),
             median_k=float(P.k.median()), k_min=int(P.k.min()), k_max=int(P.k.max()),
             pct_tau2_ci_lb_pos=float(100 * (P.tau2_lb > 0).mean()),
             median_I2=float(P.I2.median()),
             pct_sig_pi1_excludes=float(100 * (sigP & ~incl0(P.pi1_lo, P.pi1_hi)).sum() / sigP.sum()),
             n_not_sig_pi_excl_null=int((~sigP & ~incl0(P.pi1_lo, P.pi1_hi)).sum()),
             sig_by_scale=P.assign(s=sigP).groupby("scale").s.agg(["sum", "count"]).to_dict("index"),
             n_pi_wider_than_ci_ratio_median=float(((P.pi1_hi - P.pi1_lo) / (P.ci_hi - P.ci_lo)).median()),
             n_all_eligible_measure_k_ge3=int(len(ALL)), n_analyses=int(len(A)),
             n_with_k_ge3_not_primary=int(len(ALL) - len(P)))
# the 4 flagged: sig analyses' PI-includes-null share vs the scout's 71.9% (different design: stated in paper)
strata = []
for col in ["kbin", "i2bin", "scale", "dtype"]:
    for lev, g in P.groupby(col, observed=True):
        for tag, (plo, phi) in {"t(k-1)": ("pi1_lo", "pi1_hi"), "t(k-2)": ("pi2_lo", "pi2_hi")}.items():
            if tag == "t(k-2)" and lev == "3":  # t_{1}: df = 1 is allowed (k=3) and reported
                pass
            r = summarise(g, excl0(g.ci_lo, g.ci_hi), incl0(g[plo], g[phi]))
            strata.append(dict(stratum=col, level=str(lev), convention=tag, **{k: v for k, v in r.items() if k != "ci95_cluster"},
                               ci_lo=r.get("ci95_cluster", [None, None])[0], ci_hi=r.get("ci95_cluster", [None, None])[1]))
# post hoc (panel review, 12 December 2026): normal multiplier for both the CI and the PI. A separate generator with
# the planned seed, so that the planned intervals above are unchanged.
rng = np.random.default_rng(20261209)
half = Z975 * np.sqrt(P.tau2 + P.se ** 2)
Pz = P.assign(piz_lo=P.mu - half, piz_hi=P.mu + half)
for col in ["kbin", "i2bin", "scale", "dtype"]:
    for lev, g in Pz.groupby(col, observed=True):
        r = summarise(g, excl0(g.ci_lo, g.ci_hi), incl0(g.piz_lo, g.piz_hi))
        strata.append(dict(stratum=col, level=str(lev), convention="normal", **{k: v for k, v in r.items() if k != "ci95_cluster"},
                           ci_lo=r.get("ci95_cluster", [None, None])[0], ci_hi=r.get("ci95_cluster", [None, None])[1]))
pd.DataFrame(strata).to_csv(R / "prevalence_strata.csv", index=False)
json.dump(dict(variants=R_, extra=extra), open(R / "prevalence.json", "w"), indent=1, default=float)
for k, v in R_.items():
    print(f"{k:50s} n={v['n']:5d} rev={v['reviews']:4d} sig={v['n_sig']:5d} incl={v['n_sig_pi_incl_null']:5d} pct={v['pct']:.1f} ci={v.get('ci95_cluster')}")
print(extra)
