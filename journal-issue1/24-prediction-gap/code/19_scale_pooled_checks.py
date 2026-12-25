"""Step 19: POST HOC checks added 23 December 2026 after the fresh review (items F4, F5, F6).

 F4  standard errors of standardised mean differences (SMD) and risk differences (RD) against the value recomputed from the stored
     group counts / SDs (Hedges g variance as in Review Manager for SMD; Wald variance for RD); share of primary analyses on scales
     that cannot be checked against raw data (generic inverse variance).
 F5  Al Amer and Lin 2021 approximation (t(k-2) for CI and PI, all rows with at least three studies): the same share after
     dropping studies with no events in either group in binary analyses (their stated exclusion), refitting REML.
 F6  the 424 primary analyses with no overall estimate and the 57 with no stored pooled weight: how the stored weights are
     structured (raw Subgroup labels, weight sums per label), and the headline shares with analyses that carry more than one
     raw Subgroup label removed.
Reads results/*.csv, work/studies.pkl (not redistributed), code/input_published_model.csv and the Pairwise70 files (PAIRWISE70_DIR).
Writes aggregates only: results/scale_pooled_checks.json."""
import json, os, pickle
from pathlib import Path
import numpy as np, pandas as pd, pyreadr
from scipy import stats
from pi_core import reml_fit, Z975
PAPER = Path(__file__).resolve().parent.parent; R = PAPER / "results"
DATA = Path(os.environ.get("PAIRWISE70_DIR", PAPER.parents[2] / "Pairwise70" / "data"))
A = pd.read_csv(R / "analyses.csv"); F = pd.read_csv(R / "fits.csv"); S = pickle.load(open(PAPER / "work" / "studies.pkl", "rb"))
M = pd.read_csv(Path(__file__).with_name("input_published_model.csv"))
B, SEED = 2000, 20261209
RATIO = {"RR", "OR", "PetoOR", "expGIV"}
AA = A[A.use_A_all].copy(); keys = set(zip(AA.review, AA.group, AA.number))
num = lambda x, c: pd.to_numeric(x[c], errors="coerce").to_numpy(float)

nosubnum = set(); primrev = set(AA[AA.use_A_primary].review)
se_rel = {"SMD": [], "RD": [], "RD_no_zero_cell": []}; zz_by_measure = {}; nsub, zz, misalign = {}, {}, 0
for rid, g in AA.groupby("review"):
    d = list(pyreadr.read_r(str(DATA / f"{rid}.rda")).values())[0]
    if "Subgroup.number" not in d.columns: nosubnum.add(rid)
    for (a, b), x in d.groupby(["Analysis.group", "Analysis.number"]):
        key = (rid, int(a), int(b))
        if key not in keys: continue
        meas = AA.loc[(AA.review == rid) & (AA.group == int(a)) & (AA.number == int(b)), "measure"].iloc[0]
        m_, lo, hi = num(x, "Mean"), num(x, "CI.start"), num(x, "CI.end")
        if meas in RATIO:
            ok = np.isfinite(m_) & np.isfinite(lo) & np.isfinite(hi) & (m_ > 0) & (lo > 0) & (hi > 0)
            with np.errstate(all="ignore"): se = (np.log(hi) - np.log(lo)) / (2 * Z975); y = np.log(m_)
        else:
            ok = np.isfinite(m_) & np.isfinite(lo) & np.isfinite(hi); se = (hi - lo) / (2 * Z975); y = m_
        ok &= np.isfinite(se) & (se > 0) & np.isfinite(y)
        s = S[key]
        if ok.sum() != len(s["y"]) or not np.allclose(y[ok], s["y"]): misalign += 1; continue
        lab = x["Subgroup"].astype(str).str.strip().to_numpy()[ok]; lab = lab[(lab != "") & (lab != "nan") & (lab != "None")]
        nsub[key] = int(pd.Series(lab).nunique())
        if meas in ("SMD", "RD") and AA.loc[(AA.review == rid) & (AA.group == int(a)) & (AA.number == int(b)), "use_A_primary"].iloc[0]:
            n1, n2 = num(x, "Experimental.N"), num(x, "Control.N")
            with np.errstate(all="ignore"):
                if meas == "SMD":
                    N = n1 + n2; raw = np.sqrt(N / (n1 * n2) + m_ ** 2 / (2 * (N - 3.94)))
                else:
                    c1, c2 = num(x, "Experimental.cases"), num(x, "Control.cases"); p1, p2 = c1 / n1, c2 / n2
                    raw = np.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
                st_ = (hi - lo) / (2 * Z975)
            good = np.isfinite(raw) & (raw > 0) & np.isfinite(st_) & (st_ > 0)
            rel_ = np.abs(st_ / raw - 1)
            if meas == "RD":
                zc = (c1 == 0) | (c2 == 0) | (c1 == n1) | (c2 == n2)
                se_rel["RD_no_zero_cell"] += list(rel_[good & ~zc]); good = good | (np.isfinite(st_) & (st_ > 0) & (raw == 0))
                rel_ = np.where(raw > 0, rel_, np.inf)
            se_rel[meas] += list(rel_[good])
        if meas in ("RR", "OR", "PetoOR", "RD"):
            c1, c2 = num(x, "Experimental.cases")[ok], num(x, "Control.cases")[ok]
            if np.isfinite(c1).all() and np.isfinite(c2).all():
                zz[key] = ((c1 == 0) & (c2 == 0))
                if zz[key].any(): zz_by_measure[meas] = zz_by_measure.get(meas, 0) + 1
out = {"analyses_read": len(nsub), "misaligned_skipped": misalign, "primary_reviews": len(primrev), "primary_review_files_without_subgroup_number_column": len(primrev & nosubnum)}

# ---- F4
P = A[A.use_A_primary]
out["F4"] = {"primary_by_measure": {k: int(v) for k, v in P.measure.value_counts().items()}}
for k, v in se_rel.items():
    v = np.array(v); out["F4"][k] = dict(n_rows=int(len(v)), share_within_1pct=float((v < 0.01).mean()), share_within_5pct=float((v < 0.05).mean()), median_rel_diff_finite=float(np.median(v[np.isfinite(v)])), n_infinite=int((~np.isfinite(v)).sum()))
PF = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a")); PF = PF[PF.use_A_primary].reset_index(drop=True)
sig = (PF.ci_lo > 0) | (PF.ci_hi < 0)
giv = PF.measure.isin(["GIV", "expGIV"])
out["F4"]["giv_primary"] = int(giv.sum()); out["F4"]["giv_primary_significant"] = int((giv & sig).sum()); out["F4"]["primary"] = int(len(PF)); out["F4"]["primary_significant"] = int(sig.sum())

# ---- F6
PF = PF.merge(M, on=["review", "group", "number"], how="left")
PF["nsub"] = [nsub.get((r.review, r.group, r.number), -1) for r in PF.itertuples()]
assert (PF.nsub >= 0).all()
nop = ~PF.overall_pooled.astype(bool); nowt = PF.weight_sum.fillna(0) == 0
out["F6"] = dict(no_overall_estimate=int(nop.sum()), no_pooled_weight=int(nowt.sum()), no_weight_within_no_overall=int((nop & nowt).sum()),
                 no_overall_multiple_of_100=int((nop & ~nowt & (np.abs(PF.weight_sum / 100 - np.round(PF.weight_sum / 100)) < 1e-3)).sum()),
                 no_overall_with_gt1_label=int((nop & (PF.nsub > 1)).sum()), no_overall_with_le1_label=int((nop & (PF.nsub <= 1) & ~nowt).sum()),
                 no_weight_with_gt1_label=int((nowt & (PF.nsub > 1)).sum()), primary_with_gt1_label=int((PF.nsub > 1).sum()),
                 primary_with_gt1_label_and_overall=int(((PF.nsub > 1) & ~nop).sum()),
                 primary_n_subgroups_flag_gt1=int((PF.n_subgroups > 1).sum()))
def boot(review, n_, d_):
    g = pd.DataFrame(dict(r=np.asarray(review), n=np.asarray(n_, float), d=np.asarray(d_, float))).groupby("r")[["n", "d"]].sum()
    N, D = g.n.to_numpy(), g.d.to_numpy(); m = len(g); idx = np.random.default_rng(SEED).integers(0, m, size=(B, m))
    s = D[idx].sum(1); x = N[idx].sum(1)[s > 0] / s[s > 0]
    return dict(pct=float(100 * N.sum() / D.sum()), lo=float(100 * np.percentile(x, 2.5)), hi=float(100 * np.percentile(x, 97.5)))
ps = np.sqrt(PF.tau2 + PF.se ** 2); hk = (PF.tau2 > 0) & (PF.k > 2); t1 = stats.t.ppf(0.975, PF.k - 1)
defs = {"planned": (sig, (PF.pi1_lo <= 0) & (PF.pi1_hi >= 0)), "normal": (sig, PF.mu.abs() <= Z975 * ps),
        "revman": (np.where(hk, PF.mu.abs() > t1 * PF.se_knha, sig).astype(bool),
                   np.where(hk, PF.mu.abs() <= t1 * np.sqrt(PF.tau2 + PF.se_knha ** 2), PF.mu.abs() <= Z975 * ps).astype(bool))}
out["F6"]["shares_by_subset"] = {}
for name, mask in {"all_primary": np.ones(len(PF), bool), "label_count_le1": (PF.nsub <= 1).to_numpy(), "label_count_gt1": (PF.nsub > 1).to_numpy(),
                   "no_pooled_weight": nowt.to_numpy(), "no_overall_estimate": nop.to_numpy()}.items():
    d = {"analyses": int(mask.sum())}
    for tag, (s_, inc) in defs.items():
        s_ = np.asarray(s_) & mask; i = s_ & np.asarray(inc)
        d[tag] = dict(n_sig=int(s_.sum()), n_incl=int(i.sum()), **(boot(PF.review[s_], i[s_], np.ones(int(s_.sum()))) if s_.sum() else {}))
    out["F6"]["shares_by_subset"][name] = d

# ---- F5
FA = F.merge(A, on=["review", "group", "number"], suffixes=("", "_a")); FA = FA[FA.use_A_all].reset_index(drop=True)
def share(mu, se, t2, k):
    q = stats.t.ppf(0.975, k - 2); sg = np.abs(mu) > q * se; inc = sg & (np.abs(mu) <= q * np.sqrt(t2 + se ** 2)); return sg, inc
sg0, in0 = share(FA.mu.to_numpy(), FA.se.to_numpy(), FA.tau2.to_numpy(), FA.k.to_numpy())
mu, se, t2, kk = FA.mu.to_numpy().copy(), FA.se.to_numpy().copy(), FA.tau2.to_numpy().copy(), FA.k.to_numpy().copy()
keep = np.ones(len(FA), bool); changed = 0; dropped_k = 0
for i, r in enumerate(FA.itertuples(index=False)):
    z = zz.get((r.review, r.group, r.number))
    if z is None or not z.any(): continue
    s = S[(r.review, r.group, r.number)]; yk, vk = s["y"][~z], s["se"][~z] ** 2; changed += 1
    if len(yk) < 3: keep[i] = False; dropped_k += 1; continue
    f = reml_fit(yk, vk); mu[i], se[i], t2[i], kk[i] = f["mu"], f["se"], f["tau2"], len(yk)
sg1, in1 = share(mu, se, t2, kk); sg1 &= keep; in1 &= keep
chg_sig = int(((sg0 != sg1)).sum()); chg_inc = int(((in0 != in1)).sum())
out["F5"] = dict(status_changed_sig=chg_sig, status_changed_incl=chg_inc, analyses=int(len(FA)), zero_zero_analyses_by_measure=zz_by_measure, binary_with_zero_zero_study=int(changed), dropped_below_3_studies=int(dropped_k),
                 baseline=dict(n_sig=int(sg0.sum()), n_incl=int(in0.sum()), **boot(FA.review[sg0], in0[sg0], np.ones(int(sg0.sum())))),
                 zero_event_excluded=dict(n_sig=int(sg1.sum()), n_incl=int(in1.sum()), **boot(FA.review[sg1], in1[sg1], np.ones(int(sg1.sum())))))
json.dump(out, open(R / "scale_pooled_checks.json", "w"), indent=1); print(json.dumps(out, indent=1))
