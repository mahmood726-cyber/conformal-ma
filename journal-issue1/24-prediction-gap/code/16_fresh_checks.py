"""Step 16: POST HOC checks added after the review of 17 December 2026.

 (1) last-published study: an interval that ignores heterogeneity (common-effect mean of the earlier studies,
     normal multiplier, plus the held-out study's own squared standard error), on the same analyses as Table 4;
 (2) share of significant analyses with a PI including the null, by what the review itself pooled
     (code/input_published_model.csv: per-analysis flags taken from the companion HKSJ-floor analysis);
 (3) overlap with the analysis set of that companion analysis.

Reads results/*.csv, work/studies.pkl (not redistributed). Writes aggregates only: results/fresh_checks.json."""
import json, math, pickle
from pathlib import Path
import numpy as np, pandas as pd
from pi_core import Z975

PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv"); T = pd.read_csv(R / "oos_time.csv")
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
M = pd.read_csv(Path(__file__).with_name("input_published_model.csv"))
B, SEED = 2000, 20261209


def boot(review, num, den):
    g = pd.DataFrame(dict(r=np.asarray(review), n=np.asarray(num, float), d=np.asarray(den, float))).groupby("r")[["n", "d"]].sum()
    N, D = g.n.to_numpy(), g.d.to_numpy(); m = len(g)
    idx = np.random.default_rng(SEED).integers(0, m, size=(B, m))
    s = D[idx].sum(1); x = N[idx].sum(1)[s > 0] / s[s > 0]
    return dict(pct=float(100 * N.sum() / D.sum()), lo=float(100 * np.percentile(x, 2.5)), hi=float(100 * np.percentile(x, 97.5)))


# (1) comparator with no heterogeneity
T = T[~T.bad_year].reset_index(drop=True)
cov = []
for r in T.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; yr = s["year"]; li = int(np.argmax(yr)); keep = np.arange(len(yr)) != li
    y, v = s["y"][keep], s["se"][keep] ** 2
    w = 1.0 / v; mu = (w * y).sum() / w.sum()
    cov.append(float(abs(s["y"][li] - mu) <= Z975 * math.sqrt(1.0 / w.sum() + s["se"][li] ** 2)))
T["c"] = cov
out = {"no_heterogeneity": {"n": len(T), "all": boot(T.review, T.c, np.ones(len(T)))}}
for name, g in T.groupby("dtype"):
    out["no_heterogeneity"][name] = dict(n=len(g), **boot(g.review, g.c, np.ones(len(g))))
out["no_heterogeneity"]["reviews_weighted_equally_pct"] = float(100 * T.groupby("review").c.mean().mean())

# (2) by what the review pooled
P = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a")).merge(M, on=["review", "group", "number"], how="left")
P = P[P.use_A_primary].reset_index(drop=True)
assert P.overall_pooled.notna().all()
sig = (P.ci_lo > 0) | (P.ci_hi < 0)
ps = np.sqrt(P.tau2 + P.se ** 2)
from scipy import stats
hk = (P.tau2 > 0) & (P.k > 2)
t1 = stats.t.ppf(0.975, P.k - 1)
defs = {"planned": (sig, (P.pi1_lo <= 0) & (P.pi1_hi >= 0)),
        "normal": (sig, P.mu.abs() <= Z975 * ps),
        "revman": (np.where(hk, P.mu.abs() > t1 * P.se_knha, sig).astype(bool),
                   np.where(hk, P.mu.abs() <= t1 * np.sqrt(P.tau2 + P.se_knha ** 2), P.mu.abs() <= Z975 * ps).astype(bool))}
subsets = {"all": np.ones(len(P), bool), "overall_estimate": P.overall_pooled.astype(bool),
           "no_overall_estimate": ~P.overall_pooled.astype(bool), "weights_random_only": P.weight_model == "random",
           "weights_random_or_both": P.weight_model.isin(["random", "both"])}
out["by_published_model"] = {}
for name, mask in subsets.items():
    mask = np.asarray(mask, bool); d = {"analyses": int(mask.sum())}
    for tag, (s_, inc) in defs.items():
        s_ = np.asarray(s_) & mask; i = s_ & np.asarray(inc)
        d[tag] = dict(n_sig=int(s_.sum()), n_incl=int(i.sum()), **boot(P.review[s_], i[s_], np.ones(int(s_.sum()))))
    out["by_published_model"][name] = d
out["no_pooled_weight"] = int((P.weight_sum.fillna(0) == 0).sum())

# (3) overlap with the companion analysis set
out["overlap"] = dict(primary=len(P), primary_in_companion=int(P.eligible15.sum()), companion=int(M.eligible15.sum()))
json.dump(out, open(R / "fresh_checks.json", "w"), indent=1)
print(json.dumps(out, indent=1))
