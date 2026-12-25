"""Step 7: (i) check that se derived from Cochrane's stored CI equals the sampling SE recomputed from raw counts (binary ratio measures);
(ii) range of Study.year in the analyses used in part B.  Writes results/misc_checks.json."""
import json, pickle
from pathlib import Path
import numpy as np, pandas as pd, pyreadr
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"; D = PAPER.parents[2] / "Pairwise70" / "data"
A = pd.read_csv(R / "analyses.csv"); S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
rng = np.random.default_rng(20261209)
cand = A[A.use_A_primary & A.measure.isin(["OR", "RR"])]
revs = rng.choice(cand.review.unique(), size=min(60, cand.review.nunique()), replace=False)
rel = []; n_an = 0
for rv in revs:
    d = list(pyreadr.read_r(str(D / f"{rv}.rda")).values())[0]
    for r in cand[cand.review == rv].itertuples(index=False):
        x = d[(d["Analysis.group"] == r.group) & (d["Analysis.number"] == r.number)]
        a, n1, c, n2 = (x["Experimental.cases"].to_numpy(float), x["Experimental.N"].to_numpy(float), x["Control.cases"].to_numpy(float), x["Control.N"].to_numpy(float))
        m = pd.to_numeric(x["Mean"], errors="coerce").to_numpy(float); lo = pd.to_numeric(x["CI.start"], errors="coerce").to_numpy(float); hi = pd.to_numeric(x["CI.end"], errors="coerce").to_numpy(float)
        ok = np.isfinite(m) & (m > 0) & (lo > 0) & (hi > 0) & (np.log(hi) > np.log(lo))
        b, dd = n1 - a, n2 - c; zero = (a == 0) | (b == 0) | (c == 0) | (dd == 0); k_ = np.where(zero, 0.5, 0.0)
        A_, B_, C_, D_ = a + k_, b + k_, c + k_, dd + k_
        with np.errstate(all="ignore"):
            se_raw = np.sqrt(1 / A_ + 1 / B_ + 1 / C_ + 1 / D_) if r.measure == "OR" else np.sqrt(1 / A_ - 1 / (A_ + B_) + 1 / C_ - 1 / (C_ + D_))
        se_ci = (np.log(hi) - np.log(lo)) / (2 * 1.959963984540054)
        g = ok & np.isfinite(se_raw) & (se_raw > 0)
        rel += list(np.abs(se_ci[g] - se_raw[g]) / se_raw[g]); n_an += 1
rel = np.array(rel)
yrs = np.concatenate([s["year"] for s in S.values() if np.isfinite(s["year"]).all()]) if S else np.array([])
out = dict(n_analyses_checked=n_an, n_rows=int(len(rel)), median_rel_diff=float(np.median(rel)), p95_rel_diff=float(np.percentile(rel, 95)),
           share_within_1pct=float((rel < 0.01).mean()), share_within_5pct=float((rel < 0.05).mean()), max_rel_diff=float(rel.max()),
           year_min=float(yrs.min()), year_max=float(yrs.max()), n_years_below_1900=int((yrs < 1900).sum()), n_years_above_2026=int((yrs > 2026).sum()))
json.dump(out, open(R / "misc_checks.json", "w"), indent=1); print(out)
