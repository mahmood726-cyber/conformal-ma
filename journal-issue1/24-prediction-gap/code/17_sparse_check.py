"""Step 17: POST HOC sparse-data check (added 22 December 2026 after the fresh review, item F2).

Question: is the high coverage for yes/no (binary) outcomes in the last-published-study test (Table 4 analyses) a
feature of sparse data (zero cells), or of the held-out study's own variance?
Method: for the binary analyses of the coverage sample (the 1,948), re-read the review files (read only), rebuild the same
row filter as 01_prepare.py, flag studies with a zero cell (events 0 or all participants with the event, in either arm), and
report REML t(m-1) coverage and variance share for (a) analyses with no zero cell in any retained study, (b) analyses with at
least one, (c) analyses where the held-out study has no zero cell.
Reads results/oos_time.csv, work/studies.pkl (not redistributed), the .rda files. Writes aggregates only: results/sparse_check.json."""
import json, os, pickle, math
from pathlib import Path
import numpy as np, pandas as pd, pyreadr
from pi_core import reml_fit
HERE = Path(__file__).resolve().parent; PAPER = HERE.parent; R = PAPER / "results"
DATA = Path(os.environ.get("PAIRWISE70_DIR", HERE.parent.parents[2] / "Pairwise70" / "data"))
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
T = pd.read_csv(R / "oos_time.csv"); T = T[~T.bad_year & (T.dtype == "binary")].reset_index(drop=True)
A = pd.read_csv(R / "analyses.csv").set_index(["review", "group", "number"])
B, SEED = 2000, 20261209
M1 = "M1_REML_t(m-1)|cov"
RATIO = {"RR", "OR", "PetoOR", "expGIV"}

def boot(review, num):
    g = pd.DataFrame(dict(r=np.asarray(review), n=np.asarray(num, float), d=1.0)).groupby("r")[["n", "d"]].sum()
    N, D = g.n.to_numpy(), g.d.to_numpy(); m = len(g)
    idx = np.random.default_rng(SEED).integers(0, m, size=(B, m))
    x = N[idx].sum(1) / D[idx].sum(1)
    return dict(n=int(D.sum()), reviews=int(m), pct=float(100 * N.sum() / D.sum()), lo=float(100 * np.percentile(x, 2.5)), hi=float(100 * np.percentile(x, 97.5)))

Z = 1.959963984540054
zero_any, zero_last, own = [], [], []
cache = {}
for r in T.itertuples(index=False):
    if r.review not in cache:
        cache = {r.review: list(pyreadr.read_r(str(DATA / (r.review + ".rda"))).values())[0]}
    d = cache[r.review]
    x = d[(d["Analysis.group"] == r.group) & (d["Analysis.number"] == r.number)]
    m_ = pd.to_numeric(x["Mean"], errors="coerce").to_numpy(float); lo = pd.to_numeric(x["CI.start"], errors="coerce").to_numpy(float)
    hi = pd.to_numeric(x["CI.end"], errors="coerce").to_numpy(float)
    if A.loc[(r.review, r.group, r.number), "scale"] == "ratio":
        ok = np.isfinite(m_) & np.isfinite(lo) & np.isfinite(hi) & (m_ > 0) & (lo > 0) & (hi > 0)
        with np.errstate(all="ignore"): se = (np.log(hi) - np.log(lo)) / (2 * Z); y = np.log(m_)
    else:
        ok = np.isfinite(m_) & np.isfinite(lo) & np.isfinite(hi); se = (hi - lo) / (2 * Z); y = m_
    ok &= np.isfinite(se) & (se > 0) & np.isfinite(y)
    s = S[(r.review, r.group, r.number)]
    assert ok.sum() == len(s["y"]) and np.allclose(y[ok], s["y"]), (r.review, r.group, r.number)
    ec = pd.to_numeric(x["Experimental.cases"], errors="coerce").to_numpy(float)[ok]; en = pd.to_numeric(x["Experimental.N"], errors="coerce").to_numpy(float)[ok]
    cc = pd.to_numeric(x["Control.cases"], errors="coerce").to_numpy(float)[ok]; cn = pd.to_numeric(x["Control.N"], errors="coerce").to_numpy(float)[ok]
    assert np.isfinite(ec).all() and np.isfinite(cc).all() and np.isfinite(en).all() and np.isfinite(cn).all(), "missing counts"
    z = (ec == 0) | (cc == 0) | (ec == en) | (cc == cn)
    yr = s["year"]; li = int(np.argmax(yr)); keep = np.arange(len(yr)) != li
    zero_any.append(bool(z.any())); zero_last.append(bool(z[li]))
    f = reml_fit(s["y"][keep], s["se"][keep] ** 2); vn = float(s["se"][li] ** 2)
    own.append(vn / (f["tau2"] + f["se"] ** 2 + vn))
T["zero_any"] = zero_any; T["zero_last"] = zero_last; T["own"] = own
out = {"binary_in_sample": int(len(T)), "n_with_any_zero_cell": int(T.zero_any.sum()), "n_without_zero_cell": int((~T.zero_any).sum())}
for name, mask in {"no_zero_cell_any_study": ~T.zero_any, "some_zero_cell": T.zero_any, "held_out_study_no_zero_cell": ~T.zero_last, "all_binary": T.zero_any | ~T.zero_any}.items():
    g = T[mask]
    out[name] = dict(**boot(g.review, g[M1]), own_variance_share_median_pct=float(100 * g.own.median()))
json.dump(out, open(R / "sparse_check.json", "w"), indent=1)
print(json.dumps(out, indent=1))
