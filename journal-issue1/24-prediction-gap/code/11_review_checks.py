"""Step 11 (added at independent review, 9 Dec 2026): extra descriptive numbers used in the revised manuscript.
Reads results/ only. Writes results/review/review_checks.json."""
import json, pickle
from pathlib import Path
import numpy as np, pandas as pd
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv")
F = F.merge(A[A.use_A_primary][["review", "group", "number", "latest_version"]], on=["review", "group", "number"])
assert len(F) == 5049
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
sig = (F.ci_lo > 0) | (F.ci_hi < 0); i1 = (F.pi1_lo <= 0) & (F.pi1_hi >= 0); i2 = (F.pi2_lo <= 0) & (F.pi2_hi >= 0)
out = {}
z = sig & (F.tau2 == 0)
out["sig_tau2_zero"] = dict(n=int(z.sum()), pi_k1_incl_null=int((z & i1).sum()), pi_k2_incl_null=int((z & i2).sum()))
rng = np.random.default_rng(20261209)
def boot(df, s, i):
    g = df.assign(_s=s.values, _i=(s & i).values).groupby("review")[["_s", "_i"]].sum(); Sx, Ix = g._s.to_numpy(float), g._i.to_numpy(float)
    idx = rng.integers(0, len(g), (2000, len(g))); ss, ii = Sx[idx].sum(1), Ix[idx].sum(1); ok = ss > 0
    return [float(np.percentile(100 * ii[ok] / ss[ok], q)) for q in (2.5, 97.5)]
first = F.sort_values(["review", "group", "number"]).groupby("review").head(1)
h = first[first.tau2 > 0]; s = (h.ci_lo > 0) | (h.ci_hi < 0); a1 = (h.pi1_lo <= 0) & (h.pi1_hi >= 0); a2 = (h.pi2_lo <= 0) & (h.pi2_hi >= 0)
out["first_per_review_tau2_pos"] = dict(n=int(len(h)), n_sig=int(s.sum()), k1=int((s & a1).sum()), k2=int((s & a2).sum()),
    pct_k1=float(100 * (s & a1).sum() / s.sum()), pct_k2=float(100 * (s & a2).sum() / s.sum()), ci_k1=boot(h, s, a1), ci_k2=boot(h, s, a2))
h = F[F.tau2 > 0]; s = (h.ci_lo > 0) | (h.ci_hi < 0); a1 = (h.pi1_lo <= 0) & (h.pi1_hi >= 0); a2 = (h.pi2_lo <= 0) & (h.pi2_hi >= 0)
out["all_tau2_pos"] = dict(n=int(len(h)), n_sig=int(s.sum()), k1=int((s & a1).sum()), k2=int((s & a2).sum()),
    pct_k1=float(100 * (s & a1).sum() / s.sum()), pct_k2=float(100 * (s & a2).sum() / s.sum()))
F["key"] = [(round(float(np.sum(S[(r, g, n)]["y"])), 6), round(float(np.sum(S[(r, g, n)]["se"])), 6), len(S[(r, g, n)]["y"])) for r, g, n in zip(F.review, F.group, F.number)]
D = F.drop_duplicates("key"); sd = (D.ci_lo > 0) | (D.ci_hi < 0); d1 = (D.pi1_lo <= 0) & (D.pi1_hi >= 0)
out["distinct_study_sets"] = dict(n=int(len(D)), n_sig=int(sd.sum()), k1=int((sd & d1).sum()), pct_k1=float(100 * (sd & d1).sum() / sd.sum()), ci_k1=boot(D, sd, d1))
pr = A[A.use_A_primary]; out["old_versions_in_primary"] = dict(analyses=int((~pr.latest_version).sum()), reviews_with_old_version=int(pr[~pr.latest_version].review.nunique()))
O = pd.read_csv(R / "oos_time.csv"); T = O[~O.bad_year]; m = T.m.to_numpy(float); mm = np.ceil(.95 * (m + 1))
e = np.where(mm <= m, mm / (m + 1), m / (m + 1))   # coverage guaranteed by exchangeability of m scores when the max score is the multiplier (m<19)
c = T["M6_conformal_LOO|cov"].to_numpy(float); bins = {"4": (4, 4), "5-9": (5, 9), "10-18": (10, 18), ">=19": (19, 10**6)}
out["conformal_expected_by_construction"] = dict(overall_expected_pct=float(100 * e.mean()), overall_observed_pct=float(100 * c.mean()),
    by_m={k: dict(n=int(((T.m >= lo) & (T.m <= hi)).sum()), expected_pct=float(100 * e[(m >= lo) & (m <= hi)].mean()), observed_pct=float(100 * c[(m >= lo) & (m <= hi)].mean())) for k, (lo, hi) in bins.items()})
json.dump(out, open(R / "review" / "review_checks.json", "w"), indent=1); print(json.dumps(out, indent=1))
