"""Step 15: POST HOC checks added after referee review (12 December 2026).

 (1) question A on the analyses that are significant under EVERY confidence-interval definition (fixed set);
 (2) share of the predictive variance of the last-published study that comes from that study's own standard error;
 (3) standard errors of mean differences against the value recomputed from the stored group SDs and sizes.

Reads results/*.csv, work/studies.pkl (not redistributed) and the Pairwise70 files (PAIRWISE70_DIR).
Writes aggregates only: results/referee_checks.json."""
import json, math, os, pickle
from pathlib import Path
import numpy as np, pandas as pd, pyreadr
from scipy import stats
from pi_core import reml_fit, Z975

PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
DATA = Path(os.environ.get("PAIRWISE70_DIR", PAPER.parents[2] / "Pairwise70" / "data"))
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv")
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
D = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a"))
P = D[D.use_A_primary].reset_index(drop=True)
out = {}

# (1) fixed set
mu, se, sek, t2, k = (P[c].to_numpy() for c in ("mu", "se", "se_knha", "tau2", "k"))
t1 = stats.t.ppf(.975, k - 1); t2q = stats.t.ppf(.975, k - 2)
hk = (t2 > 0) & (k > 2)
cis = [Z975 * se, t1 * se, t2q * se, t1 * sek, np.where(hk, t1 * sek, Z975 * se)]
common = np.all([np.abs(mu) > c for c in cis], axis=0)
ps = np.sqrt(t2 + se ** 2)
n = int(common.sum())
sh = lambda half: dict(n_incl=int((common & (np.abs(mu) <= half)).sum()), pct=float(100 * (common & (np.abs(mu) <= half)).sum() / n))
out["common_set"] = dict(n=n, reviews=int(P[common].review.nunique()), pi_normal=sh(Z975 * ps), pi_t_k1=sh(t1 * ps), pi_t_k2=sh(t2q * ps))

# (2) variance share in the last-published-study test
T = pd.read_csv(R / "oos_time.csv"); T = T[~T.bad_year]
rows = []
for r in T.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; yr = s["year"]; li = int(np.argmax(yr)); keep = np.arange(len(yr)) != li
    f = reml_fit(s["y"][keep], s["se"][keep] ** 2)
    v_new = float(s["se"][li] ** 2); tot = f["tau2"] + f["se"] ** 2 + v_new
    rows.append(dict(dtype=r.dtype, own=v_new / tot, tau=f["tau2"] / tot))
V = pd.DataFrame(rows)
assert len(V) == 1948
out["variance_share_pct"] = {name: dict(n=int(len(g)), own_median=float(100 * g.own.median()), tau2_median=float(100 * g.tau.median()))
                             for name, g in [("all", V)] + list(V.groupby("dtype"))}

# (3) mean-difference standard errors
rel = []
for rid, g in A[A.use_A_primary & (A.measure == "MD")].groupby("review"):
    d = list(pyreadr.read_r(str(DATA / f"{rid}.rda")).values())[0]
    keys = set(zip(g.group, g.number))
    for (a, b), x in d.groupby(["Analysis.group", "Analysis.number"]):
        if (int(a), int(b)) not in keys:
            continue
        c = {m: pd.to_numeric(x[m], errors="coerce").to_numpy(float)
             for m in ("Experimental.SD", "Control.SD", "Experimental.N", "Control.N", "CI.start", "CI.end")}
        with np.errstate(all="ignore"):
            stored = (c["CI.end"] - c["CI.start"]) / (2 * Z975)
            raw = np.sqrt(c["Experimental.SD"] ** 2 / c["Experimental.N"] + c["Control.SD"] ** 2 / c["Control.N"])
        ok = np.isfinite(stored) & np.isfinite(raw) & (raw > 0) & (stored > 0)
        rel += list(np.abs(stored[ok] / raw[ok] - 1))
rel = np.array(rel)
out["md_se_check"] = dict(n_rows=int(len(rel)), share_within_1pct=float((rel < 0.01).mean()), max_rel_diff=float(rel.max()))
json.dump(out, open(R / "referee_checks.json", "w"), indent=1)
print(json.dumps(out, indent=1))
