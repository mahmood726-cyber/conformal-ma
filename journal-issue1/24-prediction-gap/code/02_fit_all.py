"""Step 2: fit every analysis with k>=3 (use_A_all): REML + Wald/HKSJ CIs, PIs (t_{k-1}, t_{k-2}), DL variant, Q-profile tau2 CI.
Writes results/fits.csv. Restartable: re-running overwrites. Log to stdout."""
import pickle, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from pi_core import analyse
PAPER = Path(__file__).resolve().parent.parent
A = pd.read_csv(PAPER / "results" / "analyses.csv")
S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
rows = []; t0 = time.time()
sel = A[A.use_A_all]
for i, r in enumerate(sel.itertuples(index=False)):
    s = S[(r.review, r.group, r.number)]
    try:
        o = analyse(s["y"], s["se"] ** 2)
    except Exception as e:
        o = dict(error=str(e))
    o.update(review=r.review, group=r.group, number=r.number)
    rows.append(o)
    if i % 1000 == 0: print(i, len(sel), round(time.time() - t0, 1), flush=True)
F = pd.DataFrame(rows)
F.to_csv(PAPER / "results" / "fits.csv", index=False)
print("done", len(F), "errors", int(F["error"].notna().sum()) if "error" in F else 0)
