"""Step 1: build the analysis table and study-level data (plan: code/PLAN.txt, D1-D5).

Reads the 595 Pairwise70 .rda files (read only), groups rows by (Analysis.group, Analysis.number)
(the corrected loader's grouping), takes the effect measure from paper 21's validation output, and builds
yi/se from Cochrane's stored study estimate and CI.
Writes results/analyses.csv and work/studies.pkl.  Log: results/01_prepare.log
"""
import os, re, sys, pickle, json
from pathlib import Path
import numpy as np, pandas as pd, pyreadr

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
DATA = Path(os.environ.get("PAIRWISE70_DIR", HERE.parent.parents[2] / "Pairwise70" / "data"))
VAL = HERE / "input_effect_measure.csv"   # per-analysis effect measure, made by the loader-correction project
Z = 1.959963984540054
RATIO = {"RR", "OR", "PetoOR", "expGIV"}
DIFF = {"RD", "MD", "SMD", "GIV"}

val = pd.read_csv(VAL)
val_idx = {(r.review, int(r.group), int(r.number)): r for r in val.itertuples(index=False)}
rows, studies = [], {}
files = sorted(DATA.glob("*.rda"))
print("files", len(files), flush=True)
for f in files:
    d = list(pyreadr.read_r(str(f)).values())[0]
    rid = f.stem
    has_sub = "Subgroup.number" in d.columns
    for (g, n), x in d.groupby(["Analysis.group", "Analysis.number"], sort=True):
        key = (rid, int(g), int(n))
        v = val_idx.get(key)
        rec = dict(review=rid, group=int(g), number=int(n), rows=len(x),
                   name=str(x["Analysis.name"].iloc[0]) if len(x) else "")
        if v is None:
            rec.update(measure="", n_assess=0, match=0, eligible_measure=False)
        else:
            rec.update(measure=v.fixed_measure, dtype=v.fixed_type, n_assess=int(v.n_assess), match=int(v.fixed_match),
                       eligible_measure=bool(v.n_assess > 0 and v.fixed_match == v.n_assess and v.fixed_measure in (RATIO | DIFF)))
        sub = x["Subgroup.number"] if has_sub else pd.Series(dtype=float)
        nsub = sub.dropna().nunique()
        rec["n_subgroups"] = int(nsub)
        if rec["eligible_measure"]:
            scale = "ratio" if rec["measure"] in RATIO else "difference"
            m = pd.to_numeric(x["Mean"], errors="coerce").to_numpy(float)
            lo = pd.to_numeric(x["CI.start"], errors="coerce").to_numpy(float)
            hi = pd.to_numeric(x["CI.end"], errors="coerce").to_numpy(float)
            yr = pd.to_numeric(x["Study.year"], errors="coerce").to_numpy(float)
            lab = x["Study"].astype(str).to_numpy()
            if scale == "ratio":
                ok = np.isfinite(m) & np.isfinite(lo) & np.isfinite(hi) & (m > 0) & (lo > 0) & (hi > 0)
                with np.errstate(all="ignore"):
                    y = np.log(m); se = (np.log(hi) - np.log(lo)) / (2 * Z)
            else:
                ok = np.isfinite(m) & np.isfinite(lo) & np.isfinite(hi)
                y = m; se = (hi - lo) / (2 * Z)
            ok &= np.isfinite(se) & (se > 0) & np.isfinite(y)
            k = int(ok.sum())
            rec.update(scale=scale, k=k, rows_dropped=int(len(x) - k),
                       dup_study=bool(pd.Series(lab[ok]).duplicated().any()),
                       years_all_finite=bool(np.isfinite(yr[ok]).all()) if k else False)
            studies[(rid, int(g), int(n))] = dict(y=y[ok], se=se[ok], year=yr[ok], label=lab[ok])
        else:
            rec.update(scale="", k=0, rows_dropped=len(x), dup_study=False, years_all_finite=False)
        rows.append(rec)
A = pd.DataFrame(rows)
A["cd"] = A.review.str.extract(r"^(CD\d+)")
A["pub"] = pd.to_numeric(A.review.str.extract(r"_pub(\d+)")[0], errors="coerce").fillna(0).astype(int)
maxpub = A.groupby("cd").pub.transform("max")
A["latest_version"] = A.pub == maxpub
A["single_est"] = (A.n_subgroups <= 1) & (~A.dup_study)
A["use_A_all"] = A.eligible_measure & (A.k >= 3)
A["use_A_primary"] = A.use_A_all & A.single_est
A.to_csv(PAPER / "results" / "analyses.csv", index=False)
pickle.dump(studies, open(PAPER / "work" / "studies.pkl", "wb"))
summ = dict(files=len(files), analyses=len(A), eligible_measure=int(A.eligible_measure.sum()),
            use_A_all=int(A.use_A_all.sum()), use_A_primary=int(A.use_A_primary.sum()),
            reviews_primary=int(A[A.use_A_primary].review.nunique()),
            n_multi_subgroup=int((A.n_subgroups > 1).sum()), n_dup=int(A.dup_study.sum()),
            not_matched_measure=int((~A.eligible_measure).sum()))
json.dump(summ, open(PAPER / "results" / "01_prepare_summary.json", "w"), indent=1)
print(summ)
