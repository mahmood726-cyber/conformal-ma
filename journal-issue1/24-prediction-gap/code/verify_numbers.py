"""Check every number in manuscript.md and supplement.md against the files in results/.

Two tests. (1) CLAIMS: each sentence fragment is rebuilt from the result files and must occur verbatim in the
document. (2) COVERAGE: every digit string in the document must lie inside a passing claim, or be one of the
declared notational items (citation numbers, table labels, symbols such as t(k-1), the 95% level).
The reference lists are checked separately against results/references_verified.json.
Numbers quoted from other publications are checked against results/literature_values.json (transcribed, not computed).
Exit status 0 only if everything passes."""
import json, re, sys, datetime
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent; R = ROOT / "results"
J = lambda p: json.load(open(R / p, encoding="utf-8"))
prep, prev, ph = J("01_prepare_summary.json"), J("prevalence.json"), J("posthoc.json")
oos, old, elig, misc = J("oos_summary.json"), J("oos_old_design.json"), J("oos_eligibility.json"), J("misc_checks.json")
val, rc, lit, refs = J("validation_metafor.json"), J("review/review_checks.json"), J("literature_values.json"), J("references_verified.json")
ST = pd.read_csv(R / "prevalence_strata.csv", dtype={"level": str}); OS = pd.read_csv(R / "oos_strata.csv", dtype={"level": str})
A = pd.read_csv(R / "analyses.csv"); VC = pd.read_csv(R / "validation_metafor.csv")
AC, BC = pd.read_csv(R / "review" / "A_check.csv"), pd.read_csv(R / "review" / "B_check.csv")
V, X = prev["variants"], prev["extra"]

n = lambda x: f"{int(round(x)):,}"
p = lambda x: f"{x:.1f}"
ci = lambda lo, hi: f"{p(lo)} to {p(hi)}"
pct = lambda d: f"{p(d['pct'])} ({ci(d['lo'], d['hi'])})"
pc = lambda d: f"{p(d['pct'])}% ({ci(d['lo'], d['hi'])})"
sci = lambda x: f"{x:.1e}".replace("e-0", "e-")


def v(key):
    d = V[key]
    return d, f"{p(d['pct'])} ({ci(*d['ci95_cluster'])})"


def st(col, lev, conv):
    r = ST[(ST.stratum == col) & (ST.level == lev) & (ST.convention == conv)].iloc[0]
    return r, f"{p(r.pct)} ({ci(r.ci_lo, r.ci_hi)})"


def os_(stratum, level, method):
    return OS[(OS.stratum == stratum) & (OS.level == level) & (OS.method == method)].iloc[0]


M = ["M1_REML_t(m-1)", "M2_REML_t(m-2)", "M3_REML_HKSJ_t(m-1)", "M4_DL_t(m-2)", "M5_DL_HKSJfloor_t(m-1)", "M6_conformal_LOO"]
M1, M2, M3, M4, M5, M6 = M


def cov(method, stratum="all", level="all"):
    r = os_(stratum, level, method)
    return r, f"{p(r.cov_pct)} ({ci(r.ci_lo, r.ci_hi)})"


C = {"manuscript.md": [], "supplement.md": []}
def m(*s): C["manuscript.md"].extend(s)
def s(*t): C["supplement.md"].extend(t)


prim, _ = v("V1_primary_REML_Wald_t(k-1)"); alt, _ = v("V2_REML_Wald_t(k-2)")
D = ph["A_definitions_primary_set"]
z = D["matched_z_z_RevMan_Wald"]; t1 = D["matched_t(k-1)_t(k-1)"]; t2 = D["matched_t(k-2)_t(k-2)"]; hk = D["HKSJ_t(k-1)_t(k-1)"]
rm = D["RevMan_prompted_HKSJ_if_tau2pos_else_Wald"]
matched = [x["pct"] for x in (z, t1, t2, hk, rm)]
W = ph["A_weighting"]; k1, k2 = W["k1"], W["k2"]
tb = [cov(x)[0].cov_pct for x in M[:5]]
zc = ph["B_z_multiplier"]; ps = ph["B_poststratified_to_2922"]; PS = ps["methods"]
r6, _ = cov(M6)
assert prim["n_sig"] == D["planned_primary_zCI_t(k-1)PI"]["n_sig"] and prim["n_sig_pi_incl_null"] == D["planned_primary_zCI_t(k-1)PI"]["n_incl"]
assert min(tb) > 95

# ---------------------------------------------------------------- abstract
RC = J("referee_checks.json"); CS, VS, MD = RC["common_set"], RC["variance_share_pct"], RC["md_se_check"]
defs_all = [prim["pct"], alt["pct"]] + matched
m(f"used {n(prep['files'])} Cochrane review data files",
  f"{n(prep['use_A_primary'])} meta-analyses ({n(prep['reviews_primary'])} reviews) with at least three studies",
  f"Of {n(prim['n_sig'])} significant meta-analyses, {p(prim['pct'])}% (95% interval {ci(*prim['ci95_cluster'])})",
  f"and {p(z['pct'])}% ({ci(z['lo'], z['hi'])}) with a normal multiplier for both intervals",
  f"The choice Review Manager prompts gave {p(rm['pct'])}%",
  f"Across seven calculations the range was {p(min(defs_all))}% to {p(max(defs_all))}%",
  f"Among {n(CS['n'])} meta-analyses significant under all five confidence-interval definitions, changing only the PI multiplier gave {p(CS['pi_normal']['pct'])}% to {p(CS['pi_t_k2']['pct'])}%",
  f"In the prediction test ({n(oos['time_ordered']['n'])} meta-analyses), the main interval contained the last result in {p(tb[0])}% ({ci(cov(M1)[0].ci_lo, cov(M1)[0].ci_hi)})",
  f"{p(os_('dtype','binary',M1).cov_pct)}% for yes/no outcomes and {p(os_('dtype','continuous',M1).cov_pct)}% for outcomes measured on a scale",
  f"(median {p(VS['binary']['own_median'])}%)", f"which cannot reach 95% with few studies, contained {p(r6.cov_pct)}%")
K_ = lit["known_to_planner"]
m(f"a result of {p(K_['earlier_share_pct'])}% from an analysis of the same review files", f"coverage of about {K_['expected_standard_coverage_pct'][0]}% to {K_['expected_standard_coverage_pct'][1]}% was expected")
assert f"{K_['earlier_share_pct']}%" in (ROOT / "code" / "PLAN.txt").read_text(encoding="utf-8")
# added after referee review
assert MD["share_within_1pct"] == 1.0 and CS["pi_t_k1"]["n_incl"] <= CS["n"]
ratio = lambda meth: f"{os_('all', 'all', meth).median_width_ratio_to_M1:.2f}"
bd, cd_ = os_("dtype", "binary", M1), os_("dtype", "continuous", M1)
m(f"all {n(MD['n_rows'])} study rows agreed within 1%", "under all five definitions of the CI",
  f"Among the {n(CS['n'])} analyses ({CS['reviews']} reviews) that were significant under all five CI definitions, the share including the null was {p(CS['pi_normal']['pct'])}% with a normal PI multiplier, {p(CS['pi_t_k1']['pct'])}% with t(k-1) and {p(CS['pi_t_k2']['pct'])}% with t(k-2)",
  f"In {p(X['pct_tau2_ci_lb_pos'])}% of the primary set, the lower limit of the 95% interval",
  f"Median widths relative to REML with t(m-1) were {ratio(M2)} for REML with t(m-2), {ratio(M3)} for REML with Hartung-Knapp, {ratio(M4)} for DerSimonian-Laird with t(m-2) and {ratio(M5)} for",
  f"For continuous outcomes it was {p(cd_.cov_pct)}% ({ci(cd_.ci_lo, cd_.ci_hi)}), and for binary outcomes {p(bd.cov_pct)}% ({ci(bd.ci_lo, bd.ci_hi)})",
  f"a median {p(VS['binary']['own_median'])}% of the predictive variance for binary outcomes and {p(VS['continuous']['own_median'])}% for continuous outcomes; tau squared made up {p(VS['binary']['tau2_median'])}% and {p(VS['continuous']['tau2_median'])}%",
  "with fewer than 19 earlier studies the version tested cannot reach 95%",
  "covered more than 95% overall",
  f"it moved the share from {p(z['pct'])}% to {p(alt['pct'])}%",
  f"Across seven definitions the share ran from {p(min(defs_all))}% to {p(max(defs_all))}%",
  f"from {p(CS['pi_normal']['pct'])}% to {p(CS['pi_t_k2']['pct'])}%", "below 95% for continuous outcomes",
  f"ranged from {p(min(defs_all))}% to {p(max(defs_all))}% according to")
for label, lev in [("Binary data", "binary"), ("Continuous data", "continuous"), ("Generic inverse variance", "giv")]:
    r, a_ = st("dtype", lev, "t(k-1)"); _, b_ = st("dtype", lev, "t(k-2)")
    m(f"| {label} | {n(r.n_sig)} | {a_} | {b_} | {st('dtype', lev, 'normal')[1]} |")
s("fixed set of analyses significant under every CI definition")
# ---------------------------------------------------------------- introduction
I, A1, Sm = lit["inthout2016"], lit["alamer2021"], lit["siemens2022"]
assert round(100 * I["n_incl"] / I["n_sig_i2pos"], 1) == I["pct_pi_null"] and round(100 * Sm["n_pi_null"] / Sm["n"], 1) == Sm["pct_pi_null"]
assert round(100 * A1["n_sig_pi_null"] / A1["n_analyses"], 1) == A1["pct_sig_pi_null_of_all"]
A1pct = p(100 * A1["n_sig_pi_null"] / A1["n_sig"])
m(f"published in {I['years'][0]} to {I['years'][1]} and reported that {p(I['pct_pi_null'])}% of {n(I['n_sig_i2pos'])} statistically significant",
  f"analysed {n(A1['n_analyses'])} Cochrane meta-analyses",
  f"{A1pct}% of significant results ({n(A1['n_sig_pi_null'])} of {n(A1['n_sig'])})",
  f"reported {p(Sm['pct_pi_null'])}% of {n(Sm['n'])} significant meta-analyses",
  f"studies of {n(lit['alamer2025']['n_analyses'])} Cochrane meta-analyses of binary outcomes",
  "a correction to that article was published in 2026")
# ---------------------------------------------------------------- methods
assert ph["resamples"] == 2000 and elig["bad_year_analyses"] == 12 and val["n"] == 443
m(f"We used {n(prep['files'])} Cochrane review data files", f"({n(prep['analyses'])} analyses)",
  f"In a check on {n(misc['n_rows'])} study rows", f"{p(100 * misc['share_within_1pct'])}% of these standard errors were within 1% of values",
  f"from {n(ph['resamples'])} resamples of whole reviews", f"drew one analysis per review at random {n(k1['one_per_review']['draws'])} times",
  f"all {n(elig['k_ge5'])} analyses with at least five studies", "removed the ten reviews with most significant analyses",
  "the first 4, 5 or 10 studies predicted every later study", "analyses with ten or more studies",
  f"on {n(val['n'])} analyses", f"excluded {elig['bad_year_analyses']} analyses with impossible study years")
# ---------------------------------------------------------------- results: question A
m(f"Of {n(prep['analyses'])} analyses, {n(prep['eligible_measure'])} had a verified effect measure, {n(prep['use_A_all'])} of these had at least three usable studies ({n(A[A.use_A_all].review.nunique())} reviews) and {n(prep['use_A_primary'])} ({n(prep['reviews_primary'])} reviews) formed the primary set",
  f"median number of studies was {n(X['median_k'])} (range {X['k_min']} to {X['k_max']})", f"median I2 was {p(X['median_I2'])}%",
  f"zero in {n(X['n_tau2_zero'])} analyses ({p(X['pct_tau2_zero'])}%)",
  f"{n(X['n_sig'])} analyses ({p(100 * X['n_sig'] / X['n_primary'])}%), from {prim['reviews_with_sig']} reviews, were significant",
  f"{n(prim['n_sig_pi_incl_null'])} of {n(prim['n_sig'])} significant analyses ({p(prim['pct'])}%; {ci(*prim['ci95_cluster'])})",
  f"With t(k-2) the share was {p(alt['pct'])}% ({ci(*alt['ci95_cluster'])})",
  f"Of {n(rc['sig_tau2_zero']['n'])} significant analyses with zero estimated tau squared, {n(rc['sig_tau2_zero']['pi_k1_incl_null'])} had",
  f"shares were between {p(min(matched))}% and {p(max(matched))}%")


def t1row(a, b, d): return f"| {a} | {b} | {n(d['n_sig'])} | {n(d['n_incl'])} | {pct(d)} |"


def t1planned(a, b, key):   # planned rows quote the planned bootstrap in prevalence.json
    d, t = v(key)
    return f"| {a} | {b} | {n(d['n_sig'])} | {n(d['n_sig_pi_incl_null'])} | {t} |"


m(t1planned("Normal (planned primary)", "t(k-1)", "V1_primary_REML_Wald_t(k-1)"), t1planned("Normal (planned)", "t(k-2)", "V2_REML_Wald_t(k-2)"),
  t1row("Normal", "Normal", z), t1row("t(k-1)", "t(k-1)", t1), t1row("t(k-2)", "t(k-2)", t2),
  t1planned("Hartung-Knapp, t(k-1) (planned)", "t(k-1)", "V4_REML_HKSJ_knha_t(k-1)"), t1row("Review Manager prompted choice", "matched", rm))
H = ph["A_approx_IntHout"]; AR = ph["A_definitions_all_rows"]; a2 = AR["matched_t(k-2)_t(k-2)"]
m(f"gave {p(H['pct'])}% ({n(H['n_incl'])} of {n(H['n_sig_tau2pos'])} analyses; {ci(H['lo'], H['hi'])}), close to their {p(I['pct_pi_null'])}%",
  f"gave {p(a2['pct'])}% of significant analyses ({n(a2['n_incl'])} of {n(a2['n_sig'])})",
  f"higher than their {A1pct}%",
  f"upper limit of tau squared it was {p(V['V11_exploratory_PI_with_tau2_upper_QP_limit']['pct'])}%")


def t2row(a, key):
    d, t = v(key)
    return f"| {a} | {n(d['n'])} | {n(d['reviews'])} | {n(d['n_sig'])} | {t} |"


m(t2row("DerSimonian-Laird, t(k-1)", "V3b_DL_Wald_t(k-1)"), t2row("DerSimonian-Laird, t(k-2)", "V3_DL_Wald_t(k-2)_earlier_method"),
  t2row("Floored Hartung-Knapp CI and PI, t(k-1)", "V5_REML_HKSJ_floored_t(k-1)"), t2row("All rows, t(k-1)", "V6_all_rows_REML_Wald_t(k-1)"),
  t2row("All rows, t(k-2)", "V7_all_rows_REML_Wald_t(k-2)"), t2row("Latest review versions, t(k-1)", "V8_latest_version_only_t(k-1)"),
  t2row("First analysis per review, t(k-1)", "V9_first_analysis_per_review_t(k-1)"), t2row("First analysis per review, t(k-2)", "V9b_first_analysis_per_review_t(k-2)"),
  t2row("Ten or more studies, t(k-1)", "V10_k>=10_t(k-1)"))
for label, col, lev in [("3 studies", "kbin", "3"), ("4 studies", "kbin", "4"), ("5 to 9 studies", "kbin", "5-9"), ("10 to 19 studies", "kbin", "10-19"),
                        ("20 or more studies", "kbin", ">=20"), ("I2 below 25%", "i2bin", "<25"), ("I2 25 to 75%", "i2bin", "25-75"), ("I2 above 75%", "i2bin", ">75"),
                        ("Ratio measures", "scale", "ratio"), ("Difference measures", "scale", "difference")]:
    r, a_ = st(col, lev, "t(k-1)"); _, b_ = st(col, lev, "t(k-2)")
    m(f"| {label} | {n(r.n_sig)} | {a_} | {b_} | {st(col, lev, 'normal')[1]} |")
sv = lambda col, lev, c="t(k-1)": p(st(col, lev, c)[0].pct)
kl = ["3", "4", "5-9", "10-19", ">=20"]
m(f"with t on k-1, 3 studies {sv('kbin','3')}, 4 studies {sv('kbin','4')}, 5 to 9 studies {sv('kbin','5-9')}, 10 to 19 studies {sv('kbin','10-19')}, 20 or more {sv('kbin','>=20')} per cent",
  "with t on k-2, " + ", ".join(sv("kbin", x, "t(k-2)") for x in kl),
  "with normal multipliers for both intervals, " + ", ".join(sv("kbin", x, "normal") for x in kl),
  f"with t on k-1, below 25 per cent {sv('i2bin','<25')}, 25 to 75 per cent {sv('i2bin','25-75')}, above 75 per cent {sv('i2bin','>75')}",
  "with t on k-2, " + ", ".join(sv("i2bin", x, "t(k-2)") for x in ["<25", "25-75", ">75"]),
  "with normal multipliers, " + ", ".join(sv("i2bin", x, "normal") for x in ["<25", "25-75", ">75"]) + ". Bars show 95 per cent")
m(f"the share rose from {sv('kbin', '3', 'normal')}% at three studies to {sv('kbin', '>=20', 'normal')}% at 20 or more")
assert [float(sv("kbin", x, "normal")) for x in kl] == sorted(float(sv("kbin", x, "normal")) for x in kl)   # rises steadily
for tag in ("t(k-1)", "normal"):   # the rise with heterogeneity is present under both
    seq = [float(sv("i2bin", x, tag)) for x in ["<25", "25-75", ">75"]]
    assert seq == sorted(seq)
for col in ["kbin", "i2bin", "scale", "dtype"]:   # the new series adds up to the overall matched-normal figure
    g = ST[(ST.stratum == col) & (ST.convention == "normal")]
    assert (int(g.n_sig.sum()), int(g.n_sig_pi_incl_null.sum())) == (z["n_sig"], z["n_incl"]), col
# weighting
m(f"the median review contributed {n(W['sig_per_review_median'])}, the largest {n(W['sig_per_review_max'])}, and the top tenth of reviews ({W['top_decile_reviews']}) contributed {p(W['top_decile_share_of_sig_pct'])}%",
  f"design effect of clustering was {p(k1['design_effect'])}, so the {n(prim['n_sig'])} analyses carried about as much information as {n(k1['effective_n'])} independent ones",
  f"gave {pc(k1['review_weighted'])} with t(k-1) and {pc(k2['review_weighted'])} with t(k-2)",
  f"gave a mean of {p(k1['one_per_review']['mean'])}% (central 95% of draws {ci(k1['one_per_review']['lo'], k1['one_per_review']['hi'])})",
  f"ten largest contributors gave {p(k1['without_10_largest_reviews']['pct'])}%",
  f"Among {n(rc['distinct_study_sets']['n_sig'])} significant analyses with distinct sets of study results the share was {p(rc['distinct_study_sets']['pct_k1'])}%")
# added after the panel review
m(f"gave a similar value, on only {n(H['n_sig_tau2pos'])} analyses", "t-based intervals for an observed effect covered",
  "whatever model the review authors used and whether or not they reported a pooled estimate, so these are not all meta-analyses that were published as such",
  "No person has independently repeated the analysis", "[OWNER TO CONFIRM: model and version]")
# "whether or not they reported a pooled estimate": some primary-set analyses carry no pooled weights in the data files
import os
import numpy as np, pyreadr
DATA = Path(os.environ.get("PAIRWISE70_DIR", ROOT.parents[2] / "Pairwise70" / "data"))
unpooled = 0
for rev, g in A[A.use_A_primary].groupby("review"):
    d = list(pyreadr.read_r(str(DATA / f"{rev}.rda")).values())[0]
    w = pd.to_numeric(d["Weight"], errors="coerce").fillna(0)
    tot = w.groupby([d["Analysis.group"], d["Analysis.number"]]).sum()
    unpooled += sum(tot.loc[(a, b)] == 0 for a, b in zip(g.group, g.number))
assert unpooled > 0, "no analysis without pooled weights"
print(f"primary-set analyses with no pooled weight in the data files: {unpooled}")
# question B
m(f"Of {n(elig['k_ge5'])} analyses with at least five studies, {elig['years_missing']} lacked a year for some study, {elig['tie_last_year']} had a tie for the latest year and {elig['bad_year_analyses']} of the remainder",
  f"left {n(oos['time_ordered']['n'])} analyses from {oos['time_ordered']['reviews']} reviews (median {n(oos['time_ordered']['m_median'])} earlier studies)",
  "All five planned t-based intervals covered more than 95%",
  f"normal-multiplier interval covered {p(zc['pct'])}% ({ci(zc['lo'], zc['hi'])})",
  f"conformal interval covered {p(r6.cov_pct)}% ({ci(r6.ci_lo, r6.ci_hi)})",
  f"({n(oos['time_ordered']['n'])} analyses, {oos['time_ordered']['reviews']} reviews), %")
BW = ph["B_weighting"]["methods"]
for label, meth in zip(["REML, t(m-1)", "REML, t(m-2)", "REML, Hartung-Knapp, t(m-1)", "DerSimonian-Laird, t(m-2)", "DerSimonian-Laird, floored Hartung-Knapp, t(m-1)"], M[:5]):
    m(f"| {label} | {cov(meth)[1]} | {pct(BW[meth]['review_weighted'])} |")
cm = lambda meth, lev: p(os_("mbin", lev, meth).cov_pct)
assert oos["time_ordered"]["n"] == 1948
m(f"REML with t on m-1 {p(tb[0])}, REML with t on m-2 {p(tb[1])}, REML with Hartung-Knapp {p(tb[2])}, DerSimonian-Laird {p(tb[3])}, DerSimonian-Laird with floored Hartung-Knapp {p(tb[4])} per cent",
  f"4 studies {cm(M1,'4')}, {cm(M2,'4')}, {cm(M3,'4')}; 5 to 9 studies {cm(M1,'5-9')}, {cm(M2,'5-9')}, {cm(M3,'5-9')}; 10 or more {cm(M1,'>=10')}, {cm(M2,'>=10')}, {cm(M3,'>=10')}. A dashed line marks 95 per cent",
  f"all {n(oos['time_ordered']['n'])} analyses", "the vertical axis starts at 90%")
rd = os_("scale", "difference", M1)
m(f"{p(os_('scale','ratio',M1).cov_pct)}% for ratio and {p(rd.cov_pct)}% ({ci(rd.ci_lo, rd.ci_hi)}) for difference measures")
L = oos["loo"]; lp = [L["methods"][x]["micro_pct"] for x in M[:5]]
m(f"({n(L['held_out'])} held-out studies) the five planned intervals covered {p(min(lp))}% to {p(max(lp))}%")
G = ph["B_selection_groups"]; inc, exc = G["included"], G["excluded"]; dfm = ph["B_selection_loo_difference"][M1]
ties = ph["B_ties"]; T1 = ties["methods"][M1]
m(f"The {n(exc['n'])} excluded analyses were similar to the {n(inc['n'])} included in median number of studies ({n(exc['median_k'])} and {n(inc['median_k'])})",
  f"higher median I2 ({p(exc['median_I2'])}% and {p(inc['median_I2'])}%)", f"more often significant ({p(exc['pct_sig'])}% and {p(inc['pct_sig'])}%)",
  f"with t(m-1) was {p(inc['loo_coverage_pct'][M1])}% in included and {p(exc['loo_coverage_pct'][M1])}% in excluded analyses (difference {p(dfm['diff'])} points; {ci(dfm['lo'], dfm['hi'])})",
  f"all {n(elig['k_ge5'])} gave {p(PS[M1]['pct'])}% ({ci(PS[M1]['lo'], PS[M1]['hi'])})",
  f"For {ties['tied_analyses']} tied analyses with plausible years, mean coverage over the tied studies was {pc(T1['tied_only'])}",
  f"gave {p(T1['included_plus_ties']['pct'])}% ({n(ties['included_plus_ties_n'])} analyses)", "explains coverage above 95%")
BT = ph["B_backtest_binary"]; pub = BT["published_table2"]
assert all(abs(pub[k]["all_share_pct"] - pub[k]["reported_pct"]) < 0.0015 for k in pub)
assert [pub[k]["reported_pct"] for k in ("4", "5", "10")] == lit["alamer2025"]["pct_table2_m4_m5_m10"]
a3 = lambda f: f"{p(f('4'))}%, {p(f('5'))}% and {p(f('10'))}%"
m(f"first 4, 5 and 10 studies covered {a3(lambda k: BT[k]['per_study']['pct'])} of later studies ({n(BT['4']['analyses'])}, {n(BT['5']['analyses'])} and {n(BT['10']['analyses'])} analyses)",
  f"covered in {a3(lambda k: BT[k]['all_later_covered']['pct'])} of analyses",
  f"reported {a3(lambda k: pub[k]['reported_pct'])} for the same values of m", "counts in their Table 2")
# discussion and conclusions
m(f"In {n(prep['use_A_primary'])} Cochrane meta-analyses", f"covered {p(min(tb))}% to {p(max(tb))}% of last-published studies")

# ---------------------------------------------------------------- supplement
s(f"({n(oos['time_ordered']['n'])} analyses, {oos['time_ordered']['reviews']} reviews) the conformal interval covered {p(r6.cov_pct)}% (95% interval from resampling reviews {ci(r6.ci_lo, r6.ci_hi)})",
  f"median width {r6.median_width_ratio_to_M1:.2f} times that", f"{p(-r6.diff_vs_M1)} points lower in coverage ({ci(-r6.diff_hi, -r6.diff_lo)})",
  f"Weighting reviews equally gave {pc(BW[M6]['review_weighted'])}",
  f"Reweighted to all {n(elig['k_ge5'])} candidate analyses (post hoc) it was {p(PS[M6]['pct'])}%",
  f"It covered {p(cov(M6,'mbin','4')[0].cov_pct)}% ({ci(cov(M6,'mbin','4')[0].ci_lo, cov(M6,'mbin','4')[0].ci_hi)}) with 4 earlier studies",
  f"{p(cov(M6,'mbin','5-9')[0].cov_pct)}% ({ci(cov(M6,'mbin','5-9')[0].ci_lo, cov(M6,'mbin','5-9')[0].ci_hi)}) with 5 to 9",
  f"{p(cov(M6,'mbin','>=10')[0].cov_pct)}% ({ci(cov(M6,'mbin','>=10')[0].ci_lo, cov(M6,'mbin','>=10')[0].ci_hi)}) with 10 or more",
  f"At I2 below 25% it covered {p(cov(M6,'i2bin','<25')[0].cov_pct)}% ({ci(cov(M6,'i2bin','<25')[0].ci_lo, cov(M6,'i2bin','<25')[0].ci_hi)})",
  f"covered {p(L['methods'][M6]['micro_pct'])}% ({ci(L['methods'][M6]['ci_lo'], L['methods'][M6]['ci_hi'])}) of {n(L['held_out'])} held-out studies",
  f"per-analysis coverage was {p(L['methods'][M6]['macro_analysis_pct'])}%",
  "which happens for n below 19", "of rank ceil(0.95 (n+1))", "A finite distribution-free 95% interval")
E = rc["conformal_expected_by_construction"]
for label, key in [("4", "4"), ("5 to 9", "5-9"), ("10 to 18", "10-18"), ("19 or more", ">=19")]:
    d = E["by_m"][key]
    s(f"| {label} | {n(d['n'])} | {p(d['expected_pct'])} | {p(d['observed_pct'])} |")
s(f"| All | {n(oos['time_ordered']['n'])} | {p(E['overall_expected_pct'])} | {p(E['overall_observed_pct'])} |")
s(f"A, six methods: REML t on m-1 {p(tb[0])}, REML t on m-2 {p(tb[1])}, REML Hartung-Knapp {p(tb[2])}, DerSimonian-Laird {p(tb[3])}, DerSimonian-Laird floored Hartung-Knapp {p(tb[4])}, conformal {p(r6.cov_pct)} per cent",
  f"(4, 5 to 9, 10 or more): conformal {cm(M6,'4')}, {cm(M6,'5-9')}, {cm(M6,'>=10')} per cent, below the REML intervals except at 10 or more",
  "The dashed line marks 95%")
for label, col, lev in [("4 earlier studies", "mbin", "4"), ("5 to 9", "mbin", "5-9"), ("10 or more", "mbin", ">=10"), ("I2 below 25%", "i2bin", "<25"),
                        ("I2 25 to 75%", "i2bin", "25-75"), ("I2 above 75%", "i2bin", ">75"), ("Ratio measures", "scale", "ratio"),
                        ("Difference measures", "scale", "difference"), ("Binary data", "dtype", "binary"), ("Continuous data", "dtype", "continuous"),
                        ("Generic inverse variance", "dtype", "giv")]:
    s(f"| {label} | {n(os_(col, lev, M1).n)} | {cov(M1, col, lev)[1]} | {cov(M2, col, lev)[1]} | {cov(M3, col, lev)[1]} |")
nf = oos["time_ordered_no_year_filter"]; c = nf["cov_pct"]
s(f"({n(nf['n'])} analyses) coverage was {p(c[M1])}%, {p(c[M2])}% and {p(c[M3])}% for these three methods, {p(c[M4])}% and {p(c[M5])}% for the two DerSimonian-Laird methods, and {p(c[M6])}% for the conformal interval",
  f"was {p(lp[0])}% for REML t(m-1), {p(lp[1])}% for REML t(m-2), {p(lp[2])}% for REML Hartung-Knapp, {p(lp[3])}% for DerSimonian-Laird and {p(lp[4])}% for DerSimonian-Laird with floored")
for label, key in [("Included", "included"), ("Excluded, all", "excluded"), ("Year missing", "year_missing"), ("Tie for latest year", "tie_last_year"), ("Impossible year", "impossible_year")]:
    d = G[key]
    s(f"| {label} | {n(d['n'])} | {n(d['reviews'])} | {n(d['median_k'])} | {p(d['median_I2'])} | {p(d['pct_sig'])} | {p(d['loo_coverage_pct'][M1])} |")
d6 = ph["B_selection_loo_difference"][M6]
tm = ties["methods"]
s(f"conformal interval was {p(d6['diff'])} points ({ci(d6['lo'], d6['hi'])})",
  "(5 to 6, 7 to 9, 10 to 19, 20 or more)", "(zero, up to 50%, above 50%)",
  f"({ps['cells']} cells; weights {ps['weight_min']:.2f} to {ps['weight_max']:.2f})",
  f"was {p(PS[M1]['pct'])}% (REML t(m-1)), {p(PS[M2]['pct'])}% (t(m-2)) and {p(PS[M3]['pct'])}% (Hartung-Knapp)",
  f"Adding the {ties['tied_analyses']} tied analyses with plausible years (each tied study held out in turn) gave {p(tm[M1]['included_plus_ties']['pct'])}%, {p(tm[M2]['included_plus_ties']['pct'])}% and {p(tm[M3]['included_plus_ties']['pct'])}%",
  f"remaining {ties['rest_n']} analyses",
  f"gave {p(tm[M1]['all_2922_with_loo_for_rest']['pct'])}%, {p(tm[M2]['all_2922_with_loo_for_rest']['pct'])}% and {p(tm[M3]['all_2922_with_loo_for_rest']['pct'])}% for all {n(elig['k_ge5'])}",
  f"mean coverage of {p(BW[M1]['one_per_review']['mean'])}% for REML t(m-1) (central 95% of draws {ci(BW[M1]['one_per_review']['lo'], BW[M1]['one_per_review']['hi'])})",
  f"median review contributed {n(ph['B_weighting']['per_review_median'])} analyses, the largest {ph['B_weighting']['per_review_max']}, and the top tenth of reviews {p(ph['B_weighting']['top_decile_share_pct'])}%")
md_ = val["max_diff"]
ntau = int((VC.tau2_py <= 1e-12).sum())
assert ntau == int((VC.tau2_R <= 1e-12).sum()) and val["verdict_ci_agree"] == val["n"] == val["verdict_pi1_agree"]
limit = max(md_[k] for k in md_ if k not in ("d_I2", "d_mu", "d_se", "d_tau2", "d_dl_tau2"))
s(f"In {val['n']} analyses ({val['k_min']} to {val['k_max']} studies; {ntau} with tau squared zero to within 1e-12)",
  f"by at most {sci(md_['d_mu'])} in the pooled effect, {sci(md_['d_tau2'])} in tau squared and {sci(limit)} in any limit",
  f"agreed in all {val['n']}", f"agreed for {len(AC)} randomly chosen analyses of the significance question and {len(BC)} of the coverage question")
plan = (ROOT / "code" / "PLAN.txt").read_text(encoding="utf-8")
assert "2026-12-09 16:35" in plan and "400" in plan
s("The plan was dated 9 December 2026", "study years outside 1900 to 2026", "Twelve analyses", "sample was 443 analyses",
  "rather than 400 plus edge cases", "Added on 9 December 2026", "Added on 12 December 2026",
  "A planned in-sample demonstration is not reported because it concerns an unpublished analysis",
  "as a sixth method for predicting the last-published study and in a leave-one-out analysis")
# no local folder or user path in any shipped code file
for f in (ROOT / "code").rglob("*"):
    if f.suffix in (".py", ".R", ".txt") and "_pre_" not in f.name:
        assert not re.search(r"(?<![A-Za-z])[A-Za-z]:(?:\\|/)(?![/])|/[U]sers/|\bpapers\\", f.read_text(encoding="utf-8")), f"local path in {f.name}"

# ---------------------------------------------------------------- run
NOTATION = [r"^\| \d{1,2} (?=\| )", r"^9\. ", r"Tables 1 to 4", r"\[[0-9]+(?:[-,][0-9]+)*\]", r"\[S1\]", r"t\([km]-[12]\)", r"\b[km]-[12]\b", r"\bn\+1\b", r"n/\(n\+1\)", r"\bI2\b", r"95% (?:PI|CI|prediction|confidence|interval|percentile|coverage)", r"Pairwise70",
            r"\b(?:Table|Tables|Figure) S?[0-9](?: and [0-9])?", r"\bsections? S[0-9]", r"^#{2,3} S[0-9](?:\.[0-9])?", r"\*\*Figure S?[0-9]\.\*\*",
            r"\bS[1-6]\b", r"^\d\. ", r"figures/figure[0-9a-z_]+\.png", r"^S1\. "]
fails, npass, uncovered = [], 0, []
for doc, claims in C.items():
    text = (ROOT / doc).read_text(encoding="utf-8")
    body = text.split("\n## References")[0].split("\n## Supplementary references")[0]
    covered = bytearray(len(body))
    for c_ in claims:
        hits = [h.start() for h in re.finditer(re.escape(c_), body)]
        if hits:
            npass += 1
            for h in hits:
                covered[h:h + len(c_)] = b"\x01" * len(c_)
        else:
            fails.append((doc, c_))
    for pat in NOTATION:
        for h in re.finditer(pat, body, flags=re.M):
            covered[h.start():h.end()] = b"\x01" * (h.end() - h.start())
    for h in re.finditer(r"\d(?:[\d,.:]*\d)?", body):
        if not all(covered[h.start():h.end()]):
            uncovered.append((doc, h.group(), body[max(0, h.start() - 60):h.end() + 30].replace("\n", " ")))

# references: DOI, PMID, year, volume, first page and first author must match results/references_verified.json
nref = 0
for doc in C:
    for line in (ROOT / doc).read_text(encoding="utf-8").split("\n"):
        md = re.search(r"doi:(10\.\S+?)\.(?: PMID: (\d+)\.)?$", line)
        if not md:
            continue
        doi, pmid = md.group(1), md.group(2); r = refs.get(doi); nref += 1
        ok = r is not None and r["pmid"] == pmid and str(r["year"]) in line
        if ok and r["volume"]:
            ok = f";{r['volume']}" in line
        if ok and r["pages"]:
            ok = r["pages"].split("-")[0] in line
        if ok and r["authors"]:
            ok = r["authors"][0] in line
        if ok:
            npass += 1
        else:
            fails.append((doc, "reference " + doi))
main = (ROOT / "manuscript.md").read_text(encoding="utf-8")
cited = set()
for h in re.finditer(r"\[([0-9]+(?:[-,][0-9]+)*)\]", main.split("\n## References")[0]):
    for part in h.group(1).split(","):
        a, _, b = part.partition("-"); cited |= set(range(int(a), int(b or a) + 1))
listed = {int(x) for x in re.findall(r"^(\d+)\. ", main.split("\n## References")[1], flags=re.M)}
if cited == listed:
    npass += 1
else:
    fails.append(("manuscript.md", f"citations and list differ: {sorted(cited ^ listed)}"))
abstract = main.split("## Abstract")[1].split("## Introduction")[0]
words = len([w for w in abstract.replace("**", "").split() if re.search(r"\w", w)])
if words <= 350:
    npass += 1
else:
    fails.append(("manuscript.md", f"abstract has {words} words"))

for f in fails:
    print("FAIL", f)
for u in uncovered:
    print("UNCHECKED NUMBER", u)
print(f"claims and checks passed: {npass}; failed: {len(fails)}; numbers not covered by any check: {len(uncovered)}; references checked: {nref}; abstract words: {words}")
json.dump(dict(passed=npass, failed=len(fails), uncovered=len(uncovered), references=nref, abstract_words=words), open(R / "verify_numbers.json", "w"), indent=1)
sys.exit(1 if fails or uncovered else 0)
