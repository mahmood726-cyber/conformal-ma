"""Step 5 (question B): out-of-sample coverage of prediction intervals.
 B1-B3: predict the LAST-published study (by Study.year) from the earlier ones, 6 interval methods.
 B4   : leave-one-out over all studies of every primary analysis with k>=5 (order free).
 B5   : in-sample 'coverage' demonstration (the circular design of the superseded conformal-ma claim).
Writes results/oos_time.csv, oos_loo.csv, oos_insample.csv, oos_eligibility.json.  Restartable (overwrites)."""
import json, pickle, sys, time, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from pi_core import reml_fit, obs_pi, i2_typical
import conformal_core_cma as cc
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
P = A[A.use_A_primary].sort_values(["review", "group", "number"])
METHODS = ["M1_REML_t(m-1)", "M2_REML_t(m-2)", "M3_REML_HKSJ_t(m-1)", "M4_DL_t(m-2)", "M5_DL_HKSJfloor_t(m-1)", "M6_conformal_LOO"]

def all_intervals(y, v, v_new):
    """Intervals for a new OBSERVED effect with sampling variance v_new, from studies (y, v). dict name -> (lo, hi) or None."""
    m = len(y); out = {}
    f = reml_fit(y, v)
    out[METHODS[0]] = obs_pi(f["mu"], f["se"] ** 2, f["tau2"], v_new, m - 1)
    out[METHODS[1]] = obs_pi(f["mu"], f["se"] ** 2, f["tau2"], v_new, m - 2) if m > 2 else None
    out[METHODS[2]] = obs_pi(f["mu"], f["q"] / f["sw"], f["tau2"], v_new, m - 1)
    sen = math.sqrt(v_new)
    fd = cc.dl_pool(y, v)
    s = cc.standard_pi(fd, sen); out[METHODS[3]] = (s["lo"], s["hi"]) if s else None
    h = cc.hksj_pi(y, v, fd, sen); out[METHODS[4]] = (h["lo"], h["hi"]) if h else None
    c = cc.conformal_pi(y, v, fd, sen); out[METHODS[5]] = (c["lo"], c["hi"]) if c else None
    return out

def width(iv): return None if iv is None else iv[1] - iv[0]

# ---------------- B1-B3 time-ordered
elig = dict(primary_analyses=int(len(P)), k_ge5=0, years_missing=0, tie_last_year=0, eligible_before_year_filter=0, bad_year_analyses=0)
rows = []; t0 = time.time()
for r in P.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; k = len(s["y"])
    if k < 5: continue
    elig["k_ge5"] += 1
    yr = s["year"]
    if not np.isfinite(yr).all(): elig["years_missing"] += 1; continue
    mx = yr.max()
    if (yr == mx).sum() != 1: elig["tie_last_year"] += 1; continue
    li = int(np.argmax(yr)); keep = np.arange(k) != li
    y, v = s["y"][keep], s["se"][keep] ** 2; ynew, vnew = float(s["y"][li]), float(s["se"][li] ** 2)
    try:
        ivs = all_intervals(y, v, vnew)
    except Exception as e:
        print("fail", r.review, r.group, r.number, e); continue
    elig["eligible_before_year_filter"] += 1
    bad = bool(((yr < 1900) | (yr > 2026)).any()); elig["bad_year_analyses"] += int(bad)
    f = reml_fit(y, v)
    rec = dict(review=r.review, group=r.group, number=r.number, k=k, m=k - 1, ynew=ynew, se_new=math.sqrt(vnew),
               year_last=float(mx), bad_year=bad, tau2=f["tau2"], I2=i2_typical(v, f["tau2"]), scale=r.scale, dtype=r.dtype)
    for n in METHODS:
        iv = ivs[n]
        rec[n + "|cov"] = np.nan if iv is None else float(iv[0] <= ynew <= iv[1])
        rec[n + "|w"] = np.nan if iv is None else iv[1] - iv[0]
    rows.append(rec)
full = pd.DataFrame(rows); full.to_csv(PAPER / "work" / "oos_time_full.csv", index=False)
full.drop(columns=["ynew", "se_new", "year_last"]).to_csv(R / "oos_time.csv", index=False)   # no study-level values in results/
json.dump(elig, open(R / "oos_eligibility.json", "w"), indent=1); print("B time-ordered", elig, round(time.time() - t0, 1), flush=True)

# ---------------- B4 LOO and B5 in-sample
loo, ins = [], []
for r in P.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; k = len(s["y"])
    if k < 5: continue
    y, se = s["y"], s["se"]; v = se ** 2
    cov = {n: 0 for n in METHODS}; nn = {n: 0 for n in METHODS}; wsum = {n: [] for n in METHODS}
    for i in range(k):
        keep = np.arange(k) != i
        try:
            ivs = all_intervals(y[keep], v[keep], float(v[i]))
        except Exception as e:
            continue
        for n in METHODS:
            iv = ivs[n]
            if iv is None: continue
            nn[n] += 1; cov[n] += int(iv[0] <= y[i] <= iv[1]); wsum[n].append(iv[1] - iv[0])
    rec = dict(review=r.review, group=r.group, number=r.number, k=k)
    for n in METHODS: rec[n + "|cov"] = cov[n]; rec[n + "|n"] = nn[n]; rec[n + "|w"] = float(np.median(wsum[n])) if wsum[n] else np.nan
    loo.append(rec)
    # B5: one interval from all k studies, share of those same k studies inside it (se_new = median se, as in the superseded design)
    sen2 = float(np.median(v))
    fd = cc.dl_pool(y, v); st = cc.standard_pi(fd, math.sqrt(sen2)); cf = cc.conformal_pi(y, v, fd, math.sqrt(sen2))
    ins.append(dict(review=r.review, group=r.group, number=r.number, k=k,
                    std_in=float(((y >= st["lo"]) & (y <= st["hi"])).sum()), conf_in=float(((y >= cf["lo"]) & (y <= cf["hi"])).sum()),
                    std_w=st["width"], conf_w=cf["width"]))
pd.DataFrame(loo).to_csv(R / "oos_loo.csv", index=False); pd.DataFrame(ins).to_csv(R / "oos_insample.csv", index=False)
print("B4/B5 done", len(loo), round(time.time() - t0, 1))
