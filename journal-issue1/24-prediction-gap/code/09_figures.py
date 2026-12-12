"""Figures (PNG, 300 dpi) from results/. Okabe-Ito palette. Error bars: 95% intervals from resampling reviews."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = Path(__file__).resolve().parent.parent / "results"; F = Path(__file__).resolve().parent.parent / "figures"; F.mkdir(exist_ok=True)
C = dict(blue="#0072B2", orange="#E69F00", green="#009E73", verm="#D55E00", grey="#999999", sky="#56B4E9")
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
# Fig 1
S = pd.read_csv(R / "prevalence_strata.csv"); P = json.load(open(R / "prevalence.json"))["variants"]
fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.4), sharey=True)
for a, col, order, ttl in ((ax[0], "kbin", ["3", "4", "5-9", "10-19", ">=20"], "A. By number of studies (k)"), (ax[1], "i2bin", ["<25", "25-75", ">75"], "B. By heterogeneity (I$^2$, %)")):
    x = np.arange(len(order))
    for j, (conv, colr, lab) in enumerate((("t(k-1)", C["blue"], "PI t$_{k-1}$ (planned)"), ("t(k-2)", C["orange"], "PI t$_{k-2}$ (planned)"), ("normal", C["green"], "Normal CI and PI (post hoc)"))):
        d = S[(S.stratum == col) & (S.convention == conv)].set_index("level").loc[order]
        a.bar(x + (j - 1) * .27, d.pct, .25, color=colr, label=lab, yerr=[d.pct - d.ci_lo, d.ci_hi - d.pct], error_kw=dict(lw=.8, capsize=2))
    a.set_xticks(x); a.set_xticklabels(order); a.set_title(ttl, fontsize=9, loc="left"); a.set_ylim(0, 105)
ax[0].set_ylabel("Significant analyses whose 95% PI\nincludes the null (%)"); fig.legend(*ax[0].get_legend_handles_labels(), frameon=False, fontsize=8, loc="upper center", ncol=3)
fig.tight_layout(rect=(0, 0, 1, .92)); fig.savefig(F / "figure1_pi_includes_null.png", dpi=300); plt.close(fig)
# Fig 2
O = pd.read_csv(R / "oos_strata.csv"); short = {"M1_REML_t(m-1)": "M1 REML\nt$_{m-1}$", "M2_REML_t(m-2)": "M2 REML\nt$_{m-2}$", "M3_REML_HKSJ_t(m-1)": "M3 REML\nHKSJ", "M4_DL_t(m-2)": "M4 DL\nt$_{m-2}$", "M5_DL_HKSJfloor_t(m-1)": "M5 DL\nHKSJ floor", "M6_conformal_LOO": "M6\nconformal"}
fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.4), gridspec_kw=dict(width_ratios=[1.3, 1]))
d = O[O.stratum == "all"].set_index("method").loc[list(short)]
ax[0].bar(range(6), d.cov_pct, color=[C["blue"]] * 5 + [C["verm"]], yerr=[d.cov_pct - d.ci_lo, d.ci_hi - d.cov_pct], error_kw=dict(lw=.8, capsize=2))
ax[0].axhline(95, color="k", lw=.8, ls="--"); ax[0].set_ylim(80, 100); ax[0].set_xticks(range(6)); ax[0].set_xticklabels(list(short.values()), fontsize=7)
ax[0].set_ylabel("Coverage of the last-published study (%)"); ax[0].set_title("A. All methods", fontsize=9, loc="left")
order = ["4", "5-9", ">=10"]
for j, (m, colr) in enumerate((("M1_REML_t(m-1)", C["blue"]), ("M2_REML_t(m-2)", C["orange"]), ("M6_conformal_LOO", C["verm"]))):
    dd = O[(O.stratum == "mbin") & (O.method == m)].set_index("level").loc[order]
    ax[1].bar(np.arange(3) + (j - 1) * .27, dd.cov_pct, .25, color=colr, label=short[m].replace("\n", " "), yerr=[dd.cov_pct - dd.ci_lo, dd.ci_hi - dd.cov_pct], error_kw=dict(lw=.8, capsize=2))
ax[1].axhline(95, color="k", lw=.8, ls="--"); ax[1].set_ylim(75, 101); ax[1].set_xticks(range(3)); ax[1].set_xticklabels(order)
ax[1].set_xlabel("Earlier studies (m)"); ax[1].set_title("B. By number of earlier studies", fontsize=9, loc="left"); ax[1].legend(frameon=False, fontsize=7, loc="lower right")
fig.tight_layout(); fig.savefig(F / "figure2_time_ordered_coverage.png", dpi=300); plt.close(fig)
# Fig 3
old = json.load(open(R / "oos_old_design.json")); s = json.load(open(R / "oos_summary.json"))
ins = s["insample_demo"]; lm = s["loo"]["methods"]; T = O[O.stratum == "all"].set_index("method")
vals = [("Superseded design\n(in-sample, true-effect PI\nscored on observed effects)", old["std_macro_pct"], old["conf_macro_pct"]),
        ("Same studies, matched\ntarget (in-sample)", ins["std_macro_pct"], ins["conf_macro_pct"]),
        ("Leave-one-out\n(held out)", lm["M4_DL_t(m-2)"]["macro_analysis_pct"], lm["M6_conformal_LOO"]["macro_analysis_pct"]),
        ("Last-published\nstudy (held out)", T.loc["M4_DL_t(m-2)", "cov_pct"], T.loc["M6_conformal_LOO", "cov_pct"])]
fig, ax = plt.subplots(figsize=(7.5, 3.4)); x = np.arange(4)
ax.bar(x - .19, [v[1] for v in vals], .36, color=C["blue"], label="Standard PI (DL, t$_{k-2}$)"); ax.bar(x + .19, [v[2] for v in vals], .36, color=C["verm"], label="Conformal PI")
for i, v in enumerate(vals): ax.text(i - .19, v[1] + 1, f"{v[1]:.1f}", ha="center", fontsize=8); ax.text(i + .19, v[2] + 1, f"{v[2]:.1f}", ha="center", fontsize=8)
ax.axhline(95, color="k", lw=.8, ls="--"); ax.set_ylim(60, 102); ax.set_xticks(x); ax.set_xticklabels([v[0] for v in vals], fontsize=7.5); ax.set_ylabel("Mean coverage (%)")
ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2); fig.tight_layout(); fig.savefig(F / "figure3_circular_vs_honest.png", dpi=300); plt.close(fig)
print("figures written")
