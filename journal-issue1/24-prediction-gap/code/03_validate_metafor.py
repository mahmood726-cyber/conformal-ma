"""Step 3: validate pi_core against metafor (R 4.6.0). Sample: 80 random analyses in each of 5 k strata (seed 20261209)
+ forced edge cases (20 with REML tau2 = 0, 20 with k = 3, the 5 largest k).  Writes work/val_input.csv, runs
03_validate_metafor.R, compares; writes results/validation_metafor.json and .csv."""
import os, pickle, shutil, subprocess, json
from pathlib import Path
import numpy as np, pandas as pd
from pi_core import analyse
PAPER = Path(__file__).resolve().parent.parent; W = PAPER / "work"; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv")
S = pickle.load(open(W / "studies.pkl", "rb"))
F = F.merge(A[["review", "group", "number"]], on=["review", "group", "number"])
rng = np.random.default_rng(20261209)
bins = [(3, 3), (4, 4), (5, 9), (10, 19), (20, 10**6)]
ids = []
for lo, hi in bins:
    c = F[(F.k >= lo) & (F.k <= hi)].index.to_numpy()
    ids += list(rng.choice(c, size=min(80, len(c)), replace=False))
ids += list(F[F.tau2 == 0].sample(20, random_state=1).index)
ids += list(F[F.k == 3].sample(20, random_state=2).index)
ids += list(F.sort_values("k", ascending=False).head(5).index)
ids = sorted(set(ids))
rows = []
for j in ids:
    r = F.loc[j]; s = S[(r.review, int(r.group), int(r.number))]
    for y, se in zip(s["y"], s["se"]): rows.append((j, y, se))
pd.DataFrame(rows, columns=["id", "yi", "sei"]).to_csv(W / "val_input.csv", index=False)
env = dict(os.environ, RENV_CONFIG_SYNCHRONIZED_CHECK="FALSE")
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript") or "Rscript"  # R 4.6.0 was used
subprocess.run([RSCRIPT, str(Path(__file__).with_name("03_validate_metafor.R")), str(W / "val_input.csv"), str(W / "val_metafor.csv")], check=True, env=env)
M = pd.read_csv(W / "val_metafor.csv").set_index("id")
rep = []
for j in ids:
    r = F.loc[j]; s = S[(r.review, int(r.group), int(r.number))]
    o = analyse(s["y"], s["se"] ** 2); m = M.loc[j]
    from scipy import stats
    k = o["k"]; t1 = stats.t.ppf(.975, k - 1); t2 = stats.t.ppf(.975, k - 2)
    mps = np.sqrt(m.tau2 + m.se ** 2)  # Wald PI from metafor's own mu, se, tau2
    cmp = dict(id=j, k=k, tau2_py=o["tau2"], tau2_R=m.tau2,
        d_mu=abs(o["mu"] - m.mu), d_se=abs(o["se"] - m.se), d_tau2=abs(o["tau2"] - m.tau2),
        d_tau2_lb=abs(o["tau2_lb"] - m.tau2_lb), d_tau2_ub=abs(o["tau2_ub"] - m.tau2_ub),
        d_knha_lo=abs(o["ci_lo_knha"] - m.knha_lo), d_knha_hi=abs(o["ci_hi_knha"] - m.knha_hi),
        d_pi_knha_lo=abs(o["pi1_lo_knha"] - m.pi_knha_lo), d_pi_knha_hi=abs(o["pi1_hi_knha"] - m.pi_knha_hi),
        d_pi1_lo=abs(o["pi1_lo"] - (m.mu - t1 * mps)), d_pi1_hi=abs(o["pi1_hi"] - (m.mu + t1 * mps)),
        d_pi2_lo=abs(o["pi2_lo"] - (m.mu - t2 * mps)), d_pi2_hi=abs(o["pi2_hi"] - (m.mu + t2 * mps)),
        d_I2=abs(o["I2"] - m.I2), d_dl_tau2=abs(o["tau2_dl"] - m.tau2_dl),
        verdict_ci=(o["ci_lo"] > 0 or o["ci_hi"] < 0) == (m.ci_lo > 0 or m.ci_hi < 0),
        verdict_pi1=((o["pi1_lo"] <= 0 <= o["pi1_hi"]) == ((m.mu - t1 * mps) <= 0 <= (m.mu + t1 * mps))))
    rep.append(cmp)
D = pd.DataFrame(rep); D.to_csv(R / "validation_metafor.csv", index=False)
cols = [c for c in D.columns if c.startswith("d_")]
summ = dict(n=len(D), tolerance="abs diff <= 1e-6 * max(1,|value|) on mu/tau2/limits; I2 in percentage points 1e-4",
            max_diff={c: float(D[c].max()) for c in cols},
            n_exceeding_1e6={c: int((D[c] > 1e-6).sum()) for c in cols},
            verdict_ci_agree=int(D.verdict_ci.sum()), verdict_pi1_agree=int(D.verdict_pi1.sum()),
            n_tau2_zero=int((D.tau2_R == 0).sum()), k_min=int(D.k.min()), k_max=int(D.k.max()))
json.dump(summ, open(R / "validation_metafor.json", "w"), indent=1); print(json.dumps(summ, indent=1))
