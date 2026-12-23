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
  f"against {p(prim['pct'])}% ({ci(*prim['ci95_cluster'])}) of {n(prim['n_sig'])} significant meta-analyses under the planned definition",
  f"With a normal multiplier for both intervals it was {p(z['pct'])}% (95% interval {ci(z['lo'], z['hi'])}; post hoc)",
  f"About half of {n(rm['n_sig'])} significant meta-analyses ({p(rm['pct'])}%; 95% interval {ci(rm['lo'], rm['hi'])}) had a PI including no effect",
  f"In the prediction test ({n(oos['time_ordered']['n'])} meta-analyses), the main interval contained the last-published result in {p(tb[0])}% ({ci(cov(M1)[0].ci_lo, cov(M1)[0].ci_hi)}) of cases")
assert 45 < rm["pct"] < 55   # "about half" in the abstract
K_ = lit["known_to_planner"]
EL = K_["earlier_loo"]; elf = ROOT / "work" / "cma" / "data" / "output" / "conformal_loo_summary.json"
if elf.exists():   # the earlier repository copy is not part of the deposit
    w = json.loads(elf.read_text(encoding="utf-8")); mm = w["loo_coverage_macro_mean"]
    assert (w["n_reviews"], round(100 * mm["standard"], 1), round(100 * mm["conformal"], 1)) == (EL["reviews"], EL["standard_macro_pct"], EL["conformal_macro_pct"])
s(f"had given a share of {p(K_['earlier_share_pct'])}%",
  f"leave-one-out coverage (mean over {EL['reviews']} reviews) of {p(EL['standard_macro_pct'])}% for standard intervals and {p(EL['conformal_macro_pct'])}% for the conformal interval, below the nominal 95%")
s(f"mean leave-one-out coverage over {EL['reviews']} reviews, {p(EL['conformal_macro_pct'])}%")
# plan timing: the stated time against file stamps (recorded in results/plan_file_stamps.json)
PS_ = J("plan_file_stamps.json")
assert [PS_[f][11:16] for f in ("code/PLAN_pre_panel.txt", "results/01_prepare_summary.json", "results/fits.csv")] == ["16:33", "16:34", "16:36"]
s("written at 16:35 (UTC)", "stamped 16:33", "with no shares or coverage) 16:34", "first model fits 16:36")
# worked example in Implications (hypothetical inputs, computed here)
import math
ey, ese, et2, ek = -0.35, 0.10, 0.02, 6
sd = math.sqrt(et2 + ese ** 2); lim = lambda h: f"{ey - h:.2f} to {ey + h:.2f}"
from scipy.stats import t as tdist
ew, ez, et = lim(1.959964 * ese), lim(1.959964 * sd), lim(float(tdist.ppf(0.975, ek - 1)) * sd)
m(f"a log risk ratio of {ey:.2f} with standard error {ese:.2f}, tau squared of {et2:.2f} and six studies. The Wald 95% CI is {ew}. With a normal multiplier the PI is {ez} and excludes no effect; with t(k-1) it is {et} and includes it",
  f"six studies; REML tau squared {et2:.2f}; Wald 95% CI {ew}; 95% PI {et}")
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
  f"across seven definitions the share ranged from {p(min(defs_all))}% to {p(max(defs_all))}%")
for label, lev in [("Binary data", "binary"), ("Continuous data", "continuous"), ("Generic inverse variance", "giv")]:
    r, a_ = st("dtype", lev, "t(k-1)"); _, b_ = st("dtype", lev, "t(k-2)")
    m(f"| {label} | {n(r.n_sig)} | {a_} | {b_} | {st('dtype', lev, 'normal')[1]} |")
s("fixed set of analyses significant under every CI definition")
# ---------------------------------------------------------------- added after the 17 December review
FC = J("fresh_checks.json"); NH, BP, OV = FC["no_heterogeneity"], FC["by_published_model"], FC["overlap"]
inp = pd.read_csv(ROOT / "code" / "input_published_model.csv")
n15, r15 = int(inp.eligible15.sum()), inp[inp.eligible15].review.str.extract(r"^(CD\d+)")[0].nunique()
assert OV["companion"] == n15
f5 = V["V5_REML_HKSJ_floored_t(k-1)"]
m(f"The study-level data are the {n(prep['files'])} review data files ({A.cd.nunique()} distinct Cochrane review numbers) of Pairwise70, an R data package (version 2.0.0, public commit c9115b3, https://github.com/mahmood726-cyber/Pairwise70).",
  # public README at commit c9115b3, read 17 December 2026 (not computed here)
  f"it counts 501 unique datasets and notes that the data folder holds {n(prep['files'])} files. All {n(prep['files'])} files were read here",
  f"The {n(prep['files'])} review data files that hold them are in the public Pairwise70 repository (https://github.com/mahmood726-cyber/Pairwise70, commit c9115b3)",
  f"uses the same {n(prep['files'])} files",
  "study weights summing to 99% to 101%",
  f"for {n(prep['use_A_primary'] - BP['overall_estimate']['analyses'])} of the {n(prep['use_A_primary'])} the review showed no overall estimate")
s(f"{n(n15)} meta-analyses in {r15} Cochrane reviews and simulations", f"it uses the same {n(prep['files'])} files",
  f"Its set differs: {n(n15)} analyses with at least two studies",
  f"Of the {n(OV['primary'])} analyses here, {n(OV['primary_in_companion'])} are also in that set",
  f"({n(f5['n_sig'])} significant, against {n(V['V4_REML_HKSJ_knha_t(k-1)']['n_sig'])} unfloored in Table 1)",
  "checked on 17 December 2026", "Added on 22 December 2026 after a further review")
assert (n15, r15) == (9363, 534)
ov, ro, rb = BP["overall_estimate"], BP["weights_random_only"], BP["weights_random_or_both"]
m(f"Among the {n(ov['analyses'])} primary analyses for which the review showed an overall estimate, they were {p(ov['planned']['pct'])}% under the planned definition, {p(ov['normal']['pct'])}% with matched normal multipliers and {p(ov['revman']['pct'])}% with the Review Manager choice",
  f"the matched normal share was {p(ro['normal']['pct'])}%", f"alone or together with a common-effect one, it was {p(rb['normal']['pct'])}%")
h = lambda k: f"{p(NH[k]['pct'])}% ({ci(NH[k]['lo'], NH[k]['hi'])})"
m(f"covered {h('all')} of last-published studies: {h('binary')} for binary and {h('continuous')} for continuous outcomes",
  "differ by less than 1 point",
  f"With the matched definitions that Review Manager uses, about half did: {p(rm['pct'])}% with its prompted choice and {p(z['pct'])}% with normal multipliers",
  f"The planned primary definition gave {p(prim['pct'])}%",
  f"matched definitions Review Manager uses ({p(rm['pct'])}% and {p(z['pct'])}%, post hoc), against {p(prim['pct'])}% under the planned definition")
assert max(tb) - min(tb) < 1
m(f"so even {p(tb[0])}% coverage")
# ---------------------------------------------------------------- added 22 December 2026 (fresh review F2, F5)
SP = J("sparse_check.json"); nz, sz, allb = SP["no_zero_cell_any_study"], SP["some_zero_cell"], SP["all_binary"]
assert nz["n"] == SP["n_without_zero_cell"] and sz["n"] == SP["n_with_any_zero_cell"] and allb["n"] == SP["binary_in_sample"]
assert abs(allb["pct"] - bd.cov_pct) < 0.05 and abs(allb["own_variance_share_median_pct"] - VS["binary"]["own_median"]) < 0.05   # reproduces the main figures
assert nz["pct"] > 95 and nz["own_variance_share_median_pct"] > 50   # the sentence "zero cells do not account for" depends on this
from scipy.stats import t as _t
kb3 = st("kbin", "3", "t(k-2)")[0]
m(f"we restricted the {n(allb['n'])} binary analyses to the {n(nz['n'])} in which no study had a zero cell (post hoc)",
  f"Coverage with t(m-1) was {p(nz['pct'])}% ({ci(nz['lo'], nz['hi'])}) and the held-out study's squared standard error made up a median {p(nz['own_variance_share_median_pct'])}% of the predictive variance, against {p(allb['pct'])}% and {p(allb['own_variance_share_median_pct'])}% in all binary analyses",
  f"in the {n(sz['n'])} analyses with a zero cell they were {p(sz['pct'])}% ({ci(sz['lo'], sz['hi'])}) and {p(sz['own_variance_share_median_pct'])}%",
  f"the t(k-2) share of {p(kb3.pct)}% at three studies uses a t multiplier with one degree of freedom ({_t.ppf(0.975, 1):.1f})")
assert abs(NH["all"]["pct"] - 82.2) < 0.05 and abs(NH["binary"]["pct"] - 89.4) < 0.05 and abs(NH["continuous"]["pct"] - 71.2) < 0.05
s("Added on 17 December 2026", "code/17_sparse_check.py")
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
m(f"({n(prep['analyses'])} analyses)",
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
  "No person has independently repeated the analysis", "[OWNER TO CONFIRM: model and version;")
# "whether or not they reported a pooled estimate": some primary-set analyses carry no pooled weights in the data files
import os
DATA = Path(os.environ.get("PAIRWISE70_DIR", ROOT.parents[2] / "Pairwise70" / "data"))
try:
    import pyreadr
    unpooled = 0
    for rev, g in A[A.use_A_primary].groupby("review"):
        d = list(pyreadr.read_r(str(DATA / f"{rev}.rda")).values())[0]
        w = pd.to_numeric(d["Weight"], errors="coerce").fillna(0)
        tot = w.groupby([d["Analysis.group"], d["Analysis.number"]]).sum()
        unpooled += sum(tot.loc[(a, b)] == 0 for a, b in zip(g.group, g.number))
except ImportError:   # raw files cannot be read here: use the shipped per-analysis weight sums
    print("pyreadr not available: pooled-weight check uses code/input_published_model.csv")
    unpooled = FC["no_pooled_weight"]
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

# ---------------------------------------------------------------- added 23 December 2026 (fresh review F2 to F7)
SC, SPC = J("simulated_coverage.json"), J("scale_pooled_checks.json")
F4, F5, F6 = SPC["F4"], SPC["F5"], SPC["F6"]; G = F6["shares_by_subset"]; fc = BP["all"]
# F7 wording and abstract additions
m("The share depended on the definition: under the matched definitions that Review Manager uses it was about half (post hoc; Table 1), and under the planned primary definition",
  f"A planned exclusion of analyses with several subgroups was not applied to every file; without the {n(F6['primary_with_gt1_label'])} analyses affected (post hoc), the matched shares were {p(G['label_count_le1']['normal']['pct'])}% and {p(G['label_count_le1']['revman']['pct'])}%.")
sim1 = SC["all"][M1]
m(f"close to the {p(sim1['simulated_pct'])}% expected if the fitted model were true (post hoc simulation)")
assert 45 < G["label_count_le1"]["normal"]["pct"] < 50 and G["label_count_le1"]["revman"]["pct"] < 45
# F4: effect-scale checks
RDz = F4["RD"]; RDn = F4["RD_no_zero_cell"]; SM = F4["SMD"]
assert SM["share_within_1pct"] == 1.0 and RDn["share_within_1pct"] == 1.0 and RDz["share_within_1pct"] * RDz["n_rows"] == RDn["n_rows"]
gv = F4["giv_primary"]
m(f"for standardised mean differences all {n(SM['n_rows'])} study rows agreed within 1% with the standard error computed from the group sizes. For risk differences, all {n(RDn['n_rows'])} study rows without a zero cell agreed; the {n(RDz['n_rows'] - RDn['n_rows'])} rows with a zero cell did not",
  f"Generic inverse variance analyses ({n(gv)} of the {n(F4['primary'])}, of which {n(F4['giv_primary_significant'])} of the {n(F4['primary_significant'])} significant analyses)")
s(f"all {n(SM['n_rows'])} standardised-mean-difference rows agreed within 1% with the Hedges g variance; {n(RDn['n_rows'])} of {n(RDn['n_rows'])} risk-difference rows without a zero cell agreed and 0 of {n(RDz['n_rows'] - RDn['n_rows'])} with a zero cell did ({n(RDz['n_infinite'])} of these have a computed standard error of zero")
assert F4["primary_by_measure"]["GIV"] + F4["primary_by_measure"]["expGIV"] == gv
# F6: subgroup labels
pr, nsn = SPC["primary_reviews"], SPC["primary_review_files_without_subgroup_number_column"]
assert F6["primary_n_subgroups_flag_gt1"] == 0 and pr == prep["reviews_primary"]
le, gt, al = G["label_count_le1"], G["label_count_gt1"], G["all_primary"]
assert le["analyses"] + gt["analyses"] == al["analyses"] == prep["use_A_primary"]
m(f"absent from the files of {n(nsn)} of the {n(pr)} reviews in the set, so {n(F6['primary_with_gt1_label'])} of the {n(prep['use_A_primary'])} analyses carry more than one subgroup label",
  f"(1,534 of 5,049 remain; Results)".replace("1,534", n(F6["primary_with_gt1_label"])).replace("5,049", n(prep["use_A_primary"])),
  f"A cross-check of the {n(F6['no_overall_estimate'])} analyses with no overall estimate and the {n(F6['no_pooled_weight'])} with no stored pooled weight",
  f"All {n(F6['no_overall_multiple_of_100'])} analyses with no overall estimate whose weights add to a multiple of 100, and {n(F6['no_weight_with_gt1_label'])} of the {n(F6['no_pooled_weight'])} without weights, have more than one label",
  f"More generally, {n(F6['primary_with_gt1_label'])} of the {n(prep['use_A_primary'])} primary analyses ({p(100 * F6['primary_with_gt1_label'] / prep['use_A_primary'])}%) have more than one subgroup label",
  f"Without them ({n(le['analyses'])} analyses) the share of significant analyses with a PI including the null was {p(le['planned']['pct'])}% ({ci(le['planned']['lo'], le['planned']['hi'])}) under the planned definition, {p(le['normal']['pct'])}% ({ci(le['normal']['lo'], le['normal']['hi'])}) with matched normal multipliers and {p(le['revman']['pct'])}% ({ci(le['revman']['lo'], le['revman']['hi'])}) with the Review Manager choice; in the {n(gt['analyses'])} it was {p(gt['planned']['pct'])}%, {p(gt['normal']['pct'])}% and {p(gt['revman']['pct'])}%",
  "the matched shares are about 4 to 5 points lower",
  f"The {n(F6['no_pooled_weight'])} analyses without weights held {n(G['no_pooled_weight']['normal']['n_sig'])} significant analyses, {n(G['no_pooled_weight']['normal']['n_incl'])} of them with a PI including the null under normal multipliers")
assert F6["no_overall_with_gt1_label"] == F6["no_overall_multiple_of_100"] + F6["no_weight_with_gt1_label"] and F6["no_overall_with_le1_label"] == 0
assert 4 <= al["normal"]["pct"] - le["normal"]["pct"] <= 5.3 and 4 <= al["revman"]["pct"] - le["revman"]["pct"] <= 5.3
assert F6["no_overall_estimate"] == BP["no_overall_estimate"]["analyses"] and F6["no_pooled_weight"] == FC["no_pooled_weight"]
s(f"of the {n(prep['use_A_primary'])} primary analyses, {n(F6['primary_with_gt1_label'])} have more than one raw subgroup label", f"absent from the files of {n(nsn)} of the {n(pr)} reviews in the primary set",
  f"so {n(F6['primary_with_gt1_label'])} of the {n(prep['use_A_primary'])} primary analyses were pooled across subgroup labels")
# F5: zero-event exclusion
z5 = F5["zero_event_excluded"]; b5 = F5["baseline"]
assert (z5["n_sig"], z5["n_incl"]) == (b5["n_sig"], b5["n_incl"]) == (a2["n_sig"], a2["n_incl"]) and F5["status_changed_sig"] == 0 and F5["status_changed_incl"] == 0
assert F5["zero_zero_analyses_by_measure"] == {"RD": 48, "PetoOR": 4} and sum(F5["zero_zero_analyses_by_measure"].values()) == F5["binary_with_zero_zero_study"]
m(f"only {F5['binary_with_zero_zero_study']} of the {n(F5['analyses'])} analyses did ({F5['zero_zero_analyses_by_measure']['RD']} risk difference and {F5['zero_zero_analyses_by_measure']['PetoOR']} Peto odds ratio), leaving {n(z5['n_incl'])} of {n(z5['n_sig'])} ({p(z5['pct'])}%) unchanged")
# F2: two intervals for the same share
nrm, plc = fc["normal"], fc["planned"]
assert abs(nrm["n_incl"] - z["n_incl"]) == 0
m(f"Table 1 gives {ci(z['lo'], z['hi'])} and the repeat in the published-model analysis gave {ci(nrm['lo'], nrm['hi'])} (the planned share, {ci(*prim['ci95_cluster'])} in Table 1, gave {ci(plc['lo'], plc['hi'])})")
s(f"46.7 to 56.3 in Table 1 and 46.8 to 56.1 in the published-model analysis")
assert ci(z["lo"], z["hi"]) == "46.7 to 56.3" and ci(nrm["lo"], nrm["hi"]) == "46.8 to 56.1"
# F3: simulated benchmark
assert SC["analyses"] == oos["time_ordered"]["n"] == 1948 and SC["replicates_per_analysis"] == 200
sims = [SC["all"][k]["simulated_pct"] for k in M[:5]]; dfs = [SC["all"][k]["diff_pts"] for k in M[:5]]
assert all(SC["all"][k]["diff_lo"] < 0 < SC["all"][k]["diff_hi"] for k in M[:5]) and all(abs(SC["all"][k]["observed_pct"] - cov(k)[0].cov_pct) < 1e-9 for k in M[:5])
sb, sc = SC["binary"][M1], SC["continuous"][M1]
assert sb["diff_lo"] > 0 and sc["diff_lo"] < 0 < sc["diff_hi"]
d_ = lambda x: f"{x:.1f}"
m(f"we simulated each of the {n(SC['analyses'])} analyses from its own fitted model", f"In each of {SC['replicates_per_analysis']} replicates",
  f"the five planned intervals would be expected to cover {p(min(sims))}% to {p(max(sims))}% of last-published studies (post hoc). For REML with t(m-1) the expected coverage was {p(sim1['simulated_pct'])}% ({ci(sim1['simulated_lo'], sim1['simulated_hi'])}) against {p(sim1['observed_pct'])}% observed, a difference of {d_(sim1['diff_pts'])} points ({d_(sim1['diff_lo'])} to {d_(sim1['diff_hi'])}), and the observed minus expected difference for the other four intervals lay between {d_(min(dfs[1:]))} and {d_(max(dfs[1:]))} points",
  f"coverage was {p(sb['observed_pct'])}% against {p(sb['simulated_pct'])}% expected (difference {d_(sb['diff_pts'])} points; {d_(sb['diff_lo'])} to {d_(sb['diff_hi'])}), and for continuous outcomes {p(sc['observed_pct'])}% against {p(sc['simulated_pct'])}% expected (difference {d_(sc['diff_pts'])} points; {d_(sc['diff_lo'])} to {d_(sc['diff_hi'])})",
  f"(simulated {p(sim1['simulated_pct'])}% for REML with t(m-1)), and the continuous shortfall against {p(sc['simulated_pct'])}% expected was {d_(sc['diff_pts'])} points ({d_(sc['diff_lo'])} to {d_(sc['diff_hi'])})")
s(f"binary {p(sb['simulated_pct'])}% expected against {p(sb['observed_pct'])}% observed, continuous {p(sc['simulated_pct'])}% expected against {p(sc['observed_pct'])}% observed", f"draws {SC['replicates_per_analysis']} replicates per analysis with seed {SC['seed']}")
m(f"for the matched normal share in all {n(prep['use_A_primary'])} analyses, Table 1", "Coverage above 95% is therefore", "The excess over 95% is what", f"and the {n(prep['files'])} files are of uncertain representativeness")
s(f"all {n(prep['use_A_primary'])} analyses: 46.7")
m(f"{p(100 * (elig['years_missing'] + elig['tie_last_year'] + elig['bad_year_analyses'] ) / elig['k_ge5'])}% of the {n(elig['k_ge5'])} eligible analyses were dropped for missing years, ties or impossible years")
s("Added on 23 December 2026", "Found on 23 December 2026", "Post hoc checks added on 23 December 2026", "code/18_simulated_coverage.py, code/19_scale_pooled_checks.py", "results/simulated_coverage.json, results/scale_pooled_checks.json")

# ---------------------------------------------------------------- run
NOTATION = [r"^\| \d{1,2} (?=\| )", r"^9\. ", r"Tables 1 to 4", r"\[[0-9]+(?:[-,][0-9]+)*\]", r"\[S1\]", r"t\([km]-[12]\)", r"\b[km]-[12]\b", r"\bn\+1\b", r"n/\(n\+1\)", r"\bI2\b", r"95% (?:PI|CI|prediction|confidence|interval|percentile|coverage)", r"Pairwise70",
            r"\b(?:Table|Tables|Figure) S?[0-9](?: and [0-9])?", r"\bsections? S[0-9]", r"^#{2,3} S[0-9](?:\.[0-9])?", r"\*\*Figure S?[0-9]\.\*\*",
            r"\bS[1-6]\b", r"10\.10\.4\.[34]", r"Tables 1 to 3", r"equation 1", r"^\d{1,2}\. ", r"figures/figure[0-9a-z_]+\.png", r"^S1\. "]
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

