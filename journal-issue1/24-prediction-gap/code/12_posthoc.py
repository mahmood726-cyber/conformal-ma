"""Step 12: POST HOC sensitivity analyses (added 12 December 2026, after all planned results were known).

 A1  clustering / review weighting of the question-A share
 A2  other interval definitions (matched multipliers; RevMan-type; approximations to two earlier studies)
 B1  clustering / review weighting of question-B coverage
 B2  selection of the 1,948 time-ordered analyses out of 2,922
 B3  back-test of several later studies (to compare with Al Amer and Lin 2025)

Reads results/*.csv and work/studies.pkl (the latter is not redistributed). Writes aggregate and per-analysis
status only: results/posthoc.json and results/posthoc_selection_status.csv. Seed 20261212, 2,000 resamples of reviews."""
import json, math, pickle
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats, optimize
from pi_core import reml_fit, pooled, Z975

PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv")
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
rng = np.random.default_rng(20261212); B = 2000
D = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a"))
P = D[D.use_A_primary].reset_index(drop=True)
assert len(P) == 5049
K = ["review", "group", "number"]
METHODS = ["M1_REML_t(m-1)", "M2_REML_t(m-2)", "M3_REML_HKSJ_t(m-1)", "M4_DL_t(m-2)", "M5_DL_HKSJfloor_t(m-1)", "M6_conformal_LOO"]
out = {"seed": 20261212, "resamples": B}


def boot_ratio(review, num, den):
    g = pd.DataFrame(dict(r=np.asarray(review), n=np.asarray(num, float), d=np.asarray(den, float))).groupby("r")[["n", "d"]].sum()
    N, Dn = g.n.to_numpy(), g.d.to_numpy()
    idx = rng.integers(0, len(g), (B, len(g)))
    ss = Dn[idx].sum(1); ok = ss > 0
    x = 100 * N[idx].sum(1)[ok] / ss[ok]
    return dict(pct=float(100 * N.sum() / Dn.sum()), lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5)), se=float(x.std(ddof=1)))


def review_weighted(review, value):
    """mean over reviews of the within-review mean; bootstrap over reviews"""
    m = pd.DataFrame(dict(r=np.asarray(review), v=np.asarray(value, float))).groupby("r").v.mean().to_numpy()
    idx = rng.integers(0, len(m), (B, len(m)))
    x = 100 * m[idx].mean(1)
    return dict(pct=float(100 * m.mean()), lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5)), reviews=int(len(m)))


def one_per_review(review, value, draws=B):
    groups = [g.to_numpy(float) for _, g in pd.Series(np.asarray(value, float)).groupby(np.asarray(review))]
    n = np.array([len(g) for g in groups]); flat = np.concatenate(groups); start = np.concatenate([[0], np.cumsum(n)[:-1]])
    x = np.array([100 * flat[start + rng.integers(0, n)].mean() for _ in range(draws)])
    return dict(mean=float(x.mean()), lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5)), reviews=int(len(n)), draws=draws)


# ------------------------------------------------------------------ A1 weighting
sig = ((P.ci_lo > 0) | (P.ci_hi < 0)).to_numpy()
G = P[sig].copy()
G["k1"] = ((G.pi1_lo <= 0) & (G.pi1_hi >= 0)).astype(float)
G["k2"] = ((G.pi2_lo <= 0) & (G.pi2_hi >= 0)).astype(float)
per = G.groupby("review").size().sort_values(ascending=False)
ntop = int(math.ceil(0.10 * len(per)))
a1 = dict(reviews_with_sig=int(len(per)), sig_per_review_median=float(per.median()), sig_per_review_max=int(per.max()),
          top_decile_reviews=ntop, top_decile_share_of_sig_pct=float(100 * per.iloc[:ntop].sum() / per.sum()))
for c in ("k1", "k2"):
    pooledb = boot_ratio(G.review, G[c], np.ones(len(G)))
    p = G[c].mean()
    deff = (pooledb["se"] / 100) ** 2 / (p * (1 - p) / len(G))
    a1[c] = dict(analysis_weighted=pooledb, review_weighted=review_weighted(G.review, G[c]),
                 one_per_review=one_per_review(G.review, G[c]), design_effect=float(deff), effective_n=float(len(G) / deff))
    d = G[~G.review.isin(per.index[:10])]
    a1[c]["without_10_largest_reviews"] = dict(n_sig=int(len(d)), n_incl=int(d[c].sum()), **boot_ratio(d.review, d[c], np.ones(len(d))))
out["A_weighting"] = a1


# ------------------------------------------------------------------ A2 definitions
def share(df, ci_half, pi_half, mu):
    s = np.abs(mu) > ci_half
    inc = np.abs(mu) <= pi_half
    r = boot_ratio(df.review[s], inc[s].astype(float), np.ones(int(s.sum())))
    r.update(n=int(len(df)), n_sig=int(s.sum()), n_incl=int((s & inc).sum()), sig_incl_pct_of_all=float(100 * (s & inc).mean()),
             sig_pct_of_all=float(100 * s.mean()))
    return r


def defs(df):
    mu = df.mu.to_numpy(); se = df.se.to_numpy(); sek = df.se_knha.to_numpy(); t2 = df.tau2.to_numpy(); k = df.k.to_numpy()
    t1 = stats.t.ppf(.975, k - 1); t2q = stats.t.ppf(.975, k - 2)
    ps = np.sqrt(t2 + se ** 2); psk = np.sqrt(t2 + sek ** 2)
    hk = (t2 > 0) & (k > 2)
    d = {
        "planned_primary_zCI_t(k-1)PI": share(df, Z975 * se, t1 * ps, mu),
        "planned_zCI_t(k-2)PI": share(df, Z975 * se, t2q * ps, mu),
        "matched_z_z_RevMan_Wald": share(df, Z975 * se, Z975 * ps, mu),
        "matched_t(k-1)_t(k-1)": share(df, t1 * se, t1 * ps, mu),
        "matched_t(k-2)_t(k-2)": share(df, t2q * se, t2q * ps, mu),
        "HKSJ_t(k-1)_t(k-1)": share(df, t1 * sek, t1 * psk, mu),
        "RevMan_prompted_HKSJ_if_tau2pos_else_Wald": share(df, np.where(hk, t1 * sek, Z975 * se), np.where(hk, t1 * psk, Z975 * ps), mu),
    }
    return d


out["A_definitions_primary_set"] = defs(P)
out["A_definitions_all_rows"] = {"matched_t(k-2)_t(k-2)": defs(D)["matched_t(k-2)_t(k-2)"]}


def pm_tau2(y, v):
    """Paule-Mandel (empirical Bayes) between-study variance: Q(tau2) = k - 1."""
    k = len(y)
    def q(t):
        w = 1 / (v + t); m = (w * y).sum() / w.sum()
        return float((w * (y - m) ** 2).sum()) - (k - 1)
    if q(0.0) <= 0:
        return 0.0
    hi = max(1.0, float(np.var(y)))
    while q(hi) > 0:
        hi *= 2
    return float(optimize.brentq(q, 0.0, hi, xtol=1e-14, maxiter=500))


# approximation to IntHout 2016: first binary/continuous analysis per review with >= 2 studies, Paule-Mandel, HKSJ
cand = A[A.eligible_measure & A.single_est & (A.k >= 2) & A.dtype.isin(["binary", "continuous"])]
cand = cand.sort_values(K).groupby("review").head(1)
rows = []
for r in cand.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; y = s["y"]; v = s["se"] ** 2; k = len(y)
    t2 = pm_tau2(y, v)
    mu, se, w, sw = pooled(y, v, t2)
    se_h = math.sqrt(float((w * (y - mu) ** 2).sum()) / (k - 1) / sw)
    tc = stats.t.ppf(.975, k - 1)
    rows.append(dict(review=r.review, k=k, tau2=t2, sig=abs(mu) > tc * se_h, inc=abs(mu) <= tc * math.sqrt(t2 + se_h ** 2)))
H = pd.DataFrame(rows)
h = H[H.sig & (H.tau2 > 0)]
out["A_approx_IntHout"] = dict(first_analyses=int(len(H)), n_sig=int(H.sig.sum()), n_sig_tau2pos=int(len(h)), n_incl=int(h.inc.sum()),
                               **boot_ratio(h.review, h.inc.astype(float), np.ones(len(h))))

# ------------------------------------------------------------------ B status of every analysis with k >= 5
status, tie_rows = [], []
for r in P[P.k >= 5].sort_values(K).itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; yr = s["year"]; y = s["y"]; v = s["se"] ** 2
    if not np.isfinite(yr).all():
        st = "year_missing"
    elif (yr == yr.max()).sum() != 1:
        st = "tie_last_year"
    elif ((yr < 1900) | (yr > 2026)).any():
        st = "impossible_year"
    else:
        st = "included"
    status.append(dict(review=r.review, group=r.group, number=r.number, status=st))
    if st == "tie_last_year" and not ((yr < 1900) | (yr > 2026)).any():
        cov = []
        for i in np.flatnonzero(yr == yr.max()):
            keep = np.arange(len(y)) != i; f = reml_fit(y[keep], v[keep]); m = len(y) - 1
            h_ = math.sqrt(f["tau2"] + f["se"] ** 2 + v[i]); hk_ = math.sqrt(f["tau2"] + f["q"] / f["sw"] + v[i])
            cov.append([abs(y[i] - f["mu"]) <= stats.t.ppf(.975, m - 1) * h_, abs(y[i] - f["mu"]) <= stats.t.ppf(.975, m - 2) * h_,
                        abs(y[i] - f["mu"]) <= stats.t.ppf(.975, m - 1) * hk_])
        c = np.mean(cov, axis=0)
        tie_rows.append(dict(review=r.review, group=r.group, number=r.number, c0=c[0], c1=c[1], c2=c[2]))
ST = pd.DataFrame(status); ST.to_csv(R / "posthoc_selection_status.csv", index=False)
M = ST.merge(P[K + ["k", "I2", "tau2", "scale", "dtype", "ci_lo", "ci_hi", "pi1_lo", "pi1_hi"]], on=K)
M["sig"] = (M.ci_lo > 0) | (M.ci_hi < 0)
L = pd.read_csv(R / "oos_loo.csv")
for n in METHODS:
    L["loo" + n] = L[n + "|cov"] / L[n + "|n"]
M = M.merge(L[K + ["loo" + n for n in METHODS]], on=K, how="left")
assert len(M) == 2922 and M["loo" + METHODS[0]].notna().all()

M["group_"] = np.where(M.status == "included", "included", "excluded")
sel = {}
for name, g in [("included", M[M.status == "included"]), ("excluded", M[M.status != "included"])] + \
        [(x, M[M.status == x]) for x in ("year_missing", "tie_last_year", "impossible_year")] + [("all_k_ge5", M)]:
    sel[name] = dict(n=int(len(g)), reviews=int(g.review.nunique()), median_k=float(g.k.median()), median_I2=float(g.I2.median()),
                     pct_tau2_zero=float(100 * (g.tau2 == 0).mean()), pct_ratio=float(100 * (g.scale == "ratio").mean()),
                     pct_continuous=float(100 * (g.dtype == "continuous").mean()), pct_sig=float(100 * g.sig.mean()),
                     loo_coverage_pct={n: float(100 * g["loo" + n].mean()) for n in METHODS})
out["B_selection_groups"] = sel
# difference in leave-one-out coverage, included minus excluded (reviews resampled jointly)
diff = {}
revs = M.review.unique(); code = pd.Categorical(M.review, categories=revs).codes
for n in (METHODS[0], METHODS[5]):
    inc = (M.status == "included").to_numpy().astype(float); val = M["loo" + n].to_numpy()
    cols = np.array([np.bincount(code, w, len(revs)) for w in (val * inc, inc, val * (1 - inc), 1 - inc)])
    idx = rng.integers(0, len(revs), (B, len(revs)))
    s = np.array([c[idx].sum(1) for c in cols])
    x = 100 * (s[0] / s[1] - s[2] / s[3]); tot = cols.sum(1)
    diff[n] = dict(diff=float(100 * (tot[0] / tot[1] - tot[2] / tot[3])), lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5)))
out["B_selection_loo_difference"] = diff

T = pd.read_csv(R / "oos_time.csv"); T = T[~T.bad_year]
TT = T.merge(M[K + ["k", "I2", "scale"]].rename(columns={"I2": "I2_all"}), on=K + ["k", "scale"])
assert len(TT) == len(T) == 1948


def cells(df, i2col):
    return (pd.cut(df.k, [4, 6, 9, 19, 10**6], labels=False).astype(str) + "|" +
            pd.cut(df[i2col], [-1, 1e-9, 50, 101], labels=False).astype(str) + "|" + df.scale.astype(str))


TT["cell"] = cells(TT, "I2_all"); M["cell"] = cells(M, "I2")
tw = M.cell.value_counts(); iw = TT.cell.value_counts()
assert set(tw.index) <= set(iw.index)
w = TT.cell.map(tw / iw).to_numpy()
ps = {}
for n in METHODS:
    c = TT[n + "|cov"].to_numpy(float)
    ps[n] = boot_ratio(TT.review, c * w, w)
out["B_poststratified_to_2922"] = dict(cells=int(len(tw)), weight_min=float(w.min()), weight_max=float(w.max()), methods=ps)

Ti = pd.DataFrame(tie_rows)
tie = {}
for j, n in enumerate(METHODS[:3]):
    both = pd.concat([T[K + [n + "|cov"]].rename(columns={n + "|cov": "c"}), Ti[K + [f"c{j}"]].rename(columns={f"c{j}": "c"})])
    rest = M[~M.set_index(K).index.isin(both.set_index(K).index)]
    full = pd.concat([both, rest[K + ["loo" + n]].rename(columns={"loo" + n: "c"})])
    assert len(full) == 2922
    tie[n] = dict(tied_only=boot_ratio(Ti.review, Ti[f"c{j}"], np.ones(len(Ti))),
                  included_plus_ties=boot_ratio(both.review, both.c, np.ones(len(both))),
                  all_2922_with_loo_for_rest=boot_ratio(full.review, full.c, np.ones(len(full))))
out["B_ties"] = dict(tied_analyses=int(len(Ti)), included_plus_ties_n=int(len(T) + len(Ti)), rest_n=int(2922 - len(T) - len(Ti)), methods=tie)

# ------------------------------------------------------------------ B weighting
bw = {}
for n in METHODS:
    c = T[n + "|cov"].to_numpy(float)
    bw[n] = dict(review_weighted=review_weighted(T.review, c), one_per_review=one_per_review(T.review, c))
per_b = T.groupby("review").size().sort_values(ascending=False)
ntop = int(math.ceil(0.10 * len(per_b)))
out["B_weighting"] = dict(reviews=int(len(per_b)), per_review_median=float(per_b.median()), per_review_max=int(per_b.max()),
                          top_decile_reviews=ntop, top_decile_share_pct=float(100 * per_b.iloc[:ntop].sum() / per_b.sum()), methods=bw)

# Wald interval with the standard normal multiplier (the RevMan Wald option), last-published study
zc, zrev = [], []
for r in T.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; yr = s["year"]; li = int(np.argmax(yr)); keep = np.arange(len(yr)) != li
    y, v = s["y"][keep], s["se"][keep] ** 2; f = reml_fit(y, v)
    zc.append(abs(s["y"][li] - f["mu"]) <= Z975 * math.sqrt(f["tau2"] + f["se"] ** 2 + s["se"][li] ** 2)); zrev.append(r.review)
out["B_z_multiplier"] = dict(n=len(zc), covered=int(np.sum(zc)), **boot_ratio(zrev, zc, np.ones(len(zc))))

# ------------------------------------------------------------------ B3 back-test of all later studies
bt = {}
prim_bin = P[(P.dtype == "binary")].sort_values(K)
for m in (4, 5, 10):
    recs = []
    for r in prim_bin.itertuples(index=False):
        s = S[(r.review, r.group, r.number)]; yr = s["year"]
        if len(yr) <= m or not np.isfinite(yr).all() or ((yr < 1900) | (yr > 2026)).any():
            continue
        o = np.argsort(yr, kind="stable"); yr_, y, v = yr[o], s["y"][o], s["se"][o] ** 2
        if not yr_[m - 1] < yr_[m]:
            continue
        f = reml_fit(y[:m], v[:m])
        ok = np.abs(y[m:] - f["mu"]) <= stats.t.ppf(.975, m - 2) * np.sqrt(f["tau2"] + f["se"] ** 2 + v[m:])
        recs.append(dict(review=r.review, hit=int(ok.sum()), n=len(ok), all_=float(ok.all()), frac=float(ok.mean())))
    g = pd.DataFrame(recs)
    bt[str(m)] = dict(analyses=int(len(g)), later_studies=int(g.n.sum()),
                      per_study=boot_ratio(g.review, g.hit, g.n), per_analysis_mean_pct=float(100 * g.frac.mean()),
                      all_later_covered=boot_ratio(g.review, g.all_, np.ones(len(g))))
# counts printed in Table 2 of Al Amer and Lin 2025 (doi:10.1111/jep.70172): meta-analyses with 0 %, 0-100 %, 100 % success
published = {"4": (10, 159, 19848, 99.156), "5": (30, 510, 14480, 96.405), "10": (22, 813, 4155, 83.267)}
bt["published_table2"] = {m: dict(none=a, some=b, all=c, reported_pct=d, all_share_pct=100 * c / (a + b + c)) for m, (a, b, c, d) in published.items()}
out["B_backtest_binary"] = bt
# CI with t(k-1) and PI with t(k-2): the other possible reading of Al Amer and Lin 2021 (their CI degrees of freedom are not stated)
_t1 = stats.t.ppf(.975, D.k - 1) * D.se.to_numpy()
_p2 = stats.t.ppf(.975, D.k - 2) * np.sqrt(D.tau2.to_numpy() + D.se.to_numpy() ** 2)
out["A_definitions_all_rows"]["t(k-1)CI_t(k-2)PI"] = share(D, _t1, _p2, D.mu.to_numpy())
json.dump(out, open(R / "posthoc.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
