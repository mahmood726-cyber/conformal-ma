"""Step 6: summarise part B with review-cluster bootstrap (2000, seed 20261209). Writes results/oos_summary.json and oos_strata.csv."""
import json
from pathlib import Path
import numpy as np, pandas as pd
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
METHODS = ["M1_REML_t(m-1)", "M2_REML_t(m-2)", "M3_REML_HKSJ_t(m-1)", "M4_DL_t(m-2)", "M5_DL_HKSJfloor_t(m-1)", "M6_conformal_LOO"]
rng = np.random.default_rng(20261209); B = 2000

def cluster_boot(df, num, den):
    """num, den: arrays; ratio sum(num)/sum(den) with reviews resampled. Returns point, lo, hi."""
    g = df.assign(_n=num, _d=den).groupby("review")[["_n", "_d"]].sum()
    N, D = g._n.to_numpy(float), g._d.to_numpy(float); m = len(g)
    idx = rng.integers(0, m, size=(B, m))
    r = N[idx].sum(1) / D[idx].sum(1)
    return float(N.sum() / D.sum()), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))

T_all = pd.read_csv(R / "oos_time.csv")
T = T_all[~T_all.bad_year].copy()   # DEVIATION (post hoc, see manuscript): drop analyses with any Study.year outside 1900-2026
T["mbin"] = pd.cut(T.m, [3, 4, 9, 10**6], labels=["4", "5-9", ">=10"])
T["i2bin"] = pd.cut(T.I2, [-1, 25, 75, 101], labels=["<25", "25-75", ">75"], right=False)
nf = {n: 100 * float(T_all[n + "|cov"].mean()) for n in METHODS}
out = dict(time_ordered_no_year_filter=dict(n=int(len(T_all)), cov_pct=nf), time_ordered=dict(n=int(len(T)), reviews=int(T.review.nunique()), m_median=float(T.m.median())))
rows = []
def block(df, tag, level):
    for n in METHODS:
        c = df[n + "|cov"].to_numpy(float)
        p, lo, hi = cluster_boot(df, c, np.ones(len(df)))
        rl = df.assign(c=c).groupby("review").c.mean().mean()
        wr = float(np.nanmedian(df[n + "|w"] / df[METHODS[0] + "|w"]))
        d = {}
        if n != METHODS[0]:
            dd = c - df[METHODS[0] + "|cov"].to_numpy(float)
            dp, dlo, dhi = cluster_boot(df, dd, np.ones(len(df))); d = dict(diff_vs_M1=dp * 100, diff_lo=dlo * 100, diff_hi=dhi * 100)
        rows.append(dict(stratum=tag, level=str(level), method=n, n=len(df), reviews=int(df.review.nunique()), cov_pct=100 * p, ci_lo=100 * lo, ci_hi=100 * hi,
                         review_level_mean_pct=100 * rl, median_width_ratio_to_M1=wr, **d))
block(T, "all", "all")
for col in ["mbin", "i2bin", "scale", "dtype"]:
    for lev, g in T.groupby(col, observed=True): block(g, col, lev)
pd.DataFrame(rows).to_csv(R / "oos_strata.csv", index=False)
# LOO
L = pd.read_csv(R / "oos_loo.csv"); lo_ = {}
for n in METHODS:
    p, lo, hi = cluster_boot(L, L[n + "|cov"].to_numpy(float), L[n + "|n"].to_numpy(float))
    macro_an = float((L[n + "|cov"] / L[n + "|n"]).mean()); macro_rev = float((L.assign(c=L[n + "|cov"] / L[n + "|n"]).groupby("review").c.mean()).mean())
    lo_[n] = dict(micro_pct=100 * p, ci_lo=100 * lo, ci_hi=100 * hi, macro_analysis_pct=100 * macro_an, macro_review_pct=100 * macro_rev,
                  held_out=int(L[n + "|n"].sum()), median_width_ratio_to_M1=float(np.nanmedian(L[n + "|w"] / L[METHODS[0] + "|w"])))
out["loo"] = dict(analyses=int(len(L)), reviews=int(L.review.nunique()), held_out=int(L[METHODS[0] + "|n"].sum()), methods=lo_)
# LOO by k
L["kbin"] = pd.cut(L.k, [4, 9, 19, 10**6], labels=["5-9", "10-19", ">=20"]); kb = {}
for lev, g in L.groupby("kbin", observed=True):
    kb[str(lev)] = dict(analyses=int(len(g)), **{n: 100 * float(g[n + "|cov"].sum() / g[n + "|n"].sum()) for n in METHODS})
out["loo_by_k"] = kb
# in-sample demonstration
I = pd.read_csv(R / "oos_insample.csv")
out["insample_demo"] = dict(analyses=int(len(I)), studies=int(I.k.sum()),
    std_micro_pct=100 * float(I.std_in.sum() / I.k.sum()), conf_micro_pct=100 * float(I.conf_in.sum() / I.k.sum()),
    std_macro_pct=100 * float((I.std_in / I.k).mean()), conf_macro_pct=100 * float((I.conf_in / I.k).mean()),
    median_width_ratio_conf_to_std=float((I.conf_w / I.std_w).median()))
json.dump(out, open(R / "oos_summary.json", "w"), indent=1, default=float)
S = pd.DataFrame(rows)
pd.set_option("display.width", 220)
print(S[S.stratum == "all"].round(1).to_string())
print(json.dumps({k: v for k, v in out.items()}, indent=1, default=float)[:3500])
