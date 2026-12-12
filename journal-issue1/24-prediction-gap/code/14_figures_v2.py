"""Step 14: Figure 2 of the revised manuscript (standard intervals only), from results/oos_strata.csv.
The conformal figures made by 09_figures.py are used unchanged in the supplement."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent
O = pd.read_csv(ROOT / "results" / "oos_strata.csv")
names = {"M1_REML_t(m-1)": "REML\nt(m-1)", "M2_REML_t(m-2)": "REML\nt(m-2)", "M3_REML_HKSJ_t(m-1)": "REML\nHKSJ",
         "M4_DL_t(m-2)": "DL\nt(m-2)", "M5_DL_HKSJfloor_t(m-1)": "DL HKSJ\nfloored"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.4), sharey=True, gridspec_kw=dict(width_ratios=[1.3, 1]))
d = O[O.stratum == "all"].set_index("method").loc[list(names)]
ax[0].errorbar(range(5), d.cov_pct, yerr=[d.cov_pct - d.ci_lo, d.ci_hi - d.cov_pct], fmt="o", color="#0072B2", capsize=3)
ax[0].set_xticks(range(5)); ax[0].set_xticklabels(list(names.values()), fontsize=7.5); ax[0].set_xlim(-.5, 4.5)
ax[0].set_ylabel("Coverage of the last-published study (%)"); ax[0].set_title("A. All 1,948 analyses", fontsize=9, loc="left")
order = ["4", "5-9", ">=10"]
for j, (m, colour, marker) in enumerate((("M1_REML_t(m-1)", "#0072B2", "o"), ("M2_REML_t(m-2)", "#E69F00", "s"), ("M3_REML_HKSJ_t(m-1)", "#009E73", "^"))):
    s = O[(O.stratum == "mbin") & (O.method == m)].set_index("level").loc[order]
    ax[1].errorbar(np.arange(3) + (j - 1) * .18, s.cov_pct, yerr=[s.cov_pct - s.ci_lo, s.ci_hi - s.cov_pct], fmt=marker, color=colour, capsize=3, label=names[m].replace("\n", " "))
ax[1].set_xticks(range(3)); ax[1].set_xticklabels(["4", "5 to 9", "10 or more"]); ax[1].set_xlabel("Earlier studies (m)")
ax[1].set_title("B. By number of earlier studies", fontsize=9, loc="left"); ax[1].legend(frameon=False, fontsize=7.5, loc="lower left")
for a in ax:
    a.axhline(95, color="black", lw=.8, ls="--"); a.set_ylim(90, 100.4)
fig.tight_layout(); fig.savefig(ROOT / "figures" / "figure2_standard_coverage.png", dpi=300); plt.close(fig)
print("written")
