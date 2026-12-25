"""Step 18: POST HOC parametric benchmark for the last-published-study coverage (added 23 December 2026, fresh review F3).

Question: if the random-effects model fitted to an analysis were exactly true, how often would each interval built from the
earlier m studies contain a new OBSERVED study effect (true effect + between-study draw + sampling error)? This is the expected
coverage that the observed 96.6 to 97.3% should be read against.
Method: for each of the analyses in Table 4 (oos_time.csv, bad-year rows excluded as in oos_summary.json), fit REML to ALL k studies
(mu, tau2); keep the k study variances as given (the last-published study's variance is the held-out variance); draw
y_i ~ N(mu, tau2 + v_i) for i = 1..k; build the five planned intervals from the earlier m = k-1 studies exactly as in 05_outofsample.py
and check whether the held-out draw lies inside. NREP replicates per analysis. Sampling variances are treated as fixed and known,
so for binary data the simulation ignores the dependence of the variance on the estimate (stated limitation).
Writes aggregates only: results/simulated_coverage.json. Seed fixed. Reads work/studies.pkl (not redistributed)."""
import json, math, pickle, time
from pathlib import Path
import numpy as np, pandas as pd
from pi_core import reml_fit, obs_pi
import conformal_core_cma as cc
HERE = Path(__file__).resolve().parent; PAPER = HERE.parent; R = PAPER / "results"
NREP, SEED, B = 200, 20261223, 2000
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
T = pd.read_csv(R / "oos_time.csv"); T = T[~T.bad_year].reset_index(drop=True)
M = ["M1_REML_t(m-1)", "M2_REML_t(m-2)", "M3_REML_HKSJ_t(m-1)", "M4_DL_t(m-2)", "M5_DL_HKSJfloor_t(m-1)"]

def inside(iv, x):
    return np.nan if iv is None else float(iv[0] <= x <= iv[1])

def intervals(y, v, vnew):
    m = len(y); f = reml_fit(y, v); out = [obs_pi(f["mu"], f["se"] ** 2, f["tau2"], vnew, m - 1),
        obs_pi(f["mu"], f["se"] ** 2, f["tau2"], vnew, m - 2) if m > 2 else None,
        obs_pi(f["mu"], f["q"] / f["sw"], f["tau2"], vnew, m - 1)]
    sen = math.sqrt(vnew); fd = cc.dl_pool(y, v)
    s = cc.standard_pi(fd, sen); out.append((s["lo"], s["hi"]) if s else None)
    h = cc.hksj_pi(y, v, fd, sen); out.append((h["lo"], h["hi"]) if h else None)
    return out

def work(args):
    i, r = args
    rng = np.random.default_rng([SEED, i])
    s = S[(r["review"], r["group"], r["number"])]; yr = s["year"]; li = int(np.argmax(yr)); keep = np.arange(len(yr)) != li
    y0, se0 = s["y"], s["se"]; v0 = se0 ** 2
    f = reml_fit(y0, v0); mu, t2 = f["mu"], f["tau2"]
    cov = np.zeros(5); cnt = np.zeros(5)
    for _ in range(NREP):
        yy = mu + rng.normal(0, np.sqrt(t2 + v0))
        try:
            ivs = intervals(yy[keep], v0[keep], float(v0[li]))
        except Exception:
            continue
        for j in range(5):
            c = inside(ivs[j], yy[li])
            if not np.isnan(c): cov[j] += c; cnt[j] += 1
    return dict(review=r["review"], dtype=r["dtype"], **{M[j] + "|obs": r[M[j] + "|cov"] for j in range(5)},
                **{M[j] + "|sim": (cov[j] / cnt[j] if cnt[j] else np.nan) for j in range(5)})

if __name__ == "__main__":
    import multiprocessing as mp
    t0 = time.time(); recs = T.to_dict("records")
    with mp.Pool(max(1, mp.cpu_count() - 1)) as pool:
        rows = []
        for n_, rec in enumerate(pool.imap(work, list(enumerate(recs)), chunksize=8)):
            rows.append(rec)
            if n_ % 200 == 0: print(n_, round(time.time() - t0), flush=True)
    D = pd.DataFrame(rows); print("done", len(D), round(time.time() - t0, 1), flush=True)

    def boot_diff(g, j):
        sub = g[[M[j] + "|obs", M[j] + "|sim", "review"]].dropna()
        a = sub.groupby("review")[[M[j] + "|obs", M[j] + "|sim"]].agg(["sum", "count"])
        o_s, o_n = a[(M[j] + "|obs", "sum")].to_numpy(), a[(M[j] + "|obs", "count")].to_numpy()
        s_s = a[(M[j] + "|sim", "sum")].to_numpy(); m = len(a)
        idx = np.random.default_rng(SEED + 1).integers(0, m, size=(B, m))
        obs = 100 * o_s[idx].sum(1) / o_n[idx].sum(1); sim = 100 * s_s[idx].sum(1) / o_n[idx].sum(1); d = obs - sim
        return dict(n=int(o_n.sum()), reviews=int(m), observed_pct=float(100 * o_s.sum() / o_n.sum()), simulated_pct=float(100 * s_s.sum() / o_n.sum()),
                    simulated_lo=float(np.percentile(sim, 2.5)), simulated_hi=float(np.percentile(sim, 97.5)),
                    diff_pts=float(100 * o_s.sum() / o_n.sum() - 100 * s_s.sum() / o_n.sum()), diff_lo=float(np.percentile(d, 2.5)), diff_hi=float(np.percentile(d, 97.5)))
    out = {"seed": SEED, "replicates_per_analysis": NREP, "resamples": B, "analyses": int(len(D))}
    for name, g in {"all": D, "binary": D[D.dtype == "binary"], "continuous": D[D.dtype == "continuous"], "giv": D[D.dtype == "giv"]}.items():
        out[name] = {M[j]: boot_diff(g, j) for j in range(5)}
    json.dump(out, open(R / "simulated_coverage.json", "w"), indent=1)
    for k, v in out["all"].items(): print(k, v)
    for k in ("binary", "continuous"): print(k, out[k][M[0]])
