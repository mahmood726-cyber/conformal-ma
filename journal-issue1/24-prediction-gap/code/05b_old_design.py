"""Step 5b: re-enact the superseded in-sample design of conformal-ma (commit before b6bd7f4) on the corrected corpus, to show what it measured.
Faithful re-implementation of its conformal_prediction_set (default np.quantile, DL with k-2 constant for the k-1 LOO fits, median-se proxy)
and its standard PI (theta +/- t_{k-2} sqrt(tau2 + se_theta^2), i.e. the PI for the TRUE effect, no sampling-error term), graded on the SAME k studies.
Writes results/oos_old_design.json."""
import json, math, pickle
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
A = pd.read_csv(R / "analyses.csv"); S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
P = A[A.use_A_primary].sort_values(["review", "group", "number"])
def dl(y, se, kk):
    w = 1 / se ** 2; sw = w.sum(); th = (w * y).sum() / sw; Q = (w * (y - th) ** 2).sum(); C = sw - (w ** 2).sum() / sw
    t2 = max(0, (Q - (kk - 1)) / C) if C > 0 else 0
    ws = 1 / (se ** 2 + t2); return (ws * y).sum() / ws.sum(), t2, math.sqrt(1 / ws.sum())
rows = []
for r in P.itertuples(index=False):
    s = S[(r.review, r.group, r.number)]; y, se = s["y"], s["se"]; k = len(y)
    if k < 5: continue
    sc = np.zeros(k)
    for i in range(k):
        yl, sl = np.delete(y, i), np.delete(se, i)
        th, t2, _ = dl(yl, sl, k - 1)   # old code used (k-2) as the df constant for the k-1 fit == (k-1)-1
        sc[i] = abs(y[i] - th) / math.sqrt(se[i] ** 2 + t2)
    thr = np.quantile(sc, min(math.ceil(0.95 * (k + 1)) / k, 1.0))
    th, t2, seth = dl(y, se, k)
    sp = math.sqrt(float(np.median(se)) ** 2 + t2)
    clo, chi = th - thr * sp, th + thr * sp
    tc = stats.t.ppf(0.975, k - 2); half = tc * math.sqrt(t2 + seth ** 2)
    rows.append(dict(review=r.review, k=k, conf_old=((y >= clo) & (y <= chi)).mean(), std_old=((y >= th - half) & (y <= th + half)).mean(),
                     w_ratio=(chi - clo) / (2 * half)))
D = pd.DataFrame(rows)
out = dict(analyses=len(D), conf_macro_pct=100 * float(D.conf_old.mean()), std_macro_pct=100 * float(D.std_old.mean()),
           conf_micro_pct=100 * float((D.conf_old * D.k).sum() / D.k.sum()), std_micro_pct=100 * float((D.std_old * D.k).sum() / D.k.sum()),
           median_width_ratio=float(D.w_ratio.median()), mean_width_ratio=float(D.w_ratio.mean()))
json.dump(out, open(R / "oos_old_design.json", "w"), indent=1); print(out)
