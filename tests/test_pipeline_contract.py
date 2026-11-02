"""README contract: `python pipeline.py --data DIR --out DIR` must write conformal_loo_summary.json with the honest
leave-one-out result (each held-out study predicted from the other k-1 at its own SE by conformal_core.all_pis).

At 34b7a40 pipeline.main() takes no --data/--out, does not use conformal_core and writes conformal_summary.json, so the
committed data/output/conformal_loo_summary.json could not be regenerated from the repository."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import conformal_core as C  # noqa: E402


def _review(rng, k, ratio):
    y = rng.normal(0.1, 0.3, k)
    se = rng.uniform(0.1, 0.4, k)
    if ratio:
        mean, lo, hi = np.exp(y), np.exp(y - 1.96 * se), np.exp(y + 1.96 * se)
        cases = rng.integers(1, 30, k).astype(float)
    else:
        mean, lo, hi = y, y - 1.96 * se, y + 1.96 * se
        cases = np.full(k, np.nan)
    return pd.DataFrame({"Analysis group": 1, "Analysis number": 1, "Experimental cases": cases,
                         "Mean": mean, "CI start": lo, "CI end": hi})


def _honest(yi, sei):
    vi = sei ** 2
    hits = {m: 0 for m in ("standard", "hksj", "conformal")}
    for i in range(len(yi)):
        pis = C.all_pis(np.delete(yi, i), np.delete(vi, i), se_new=float(sei[i]))
        for m in hits:
            hits[m] += int(pis[m]["lo"] <= yi[i] <= pis[m]["hi"])
    return {m: h / len(yi) for m, h in hits.items()}


def test_readme_command_writes_honest_loo_summary(tmp_path):
    rng = np.random.default_rng(7)
    data = tmp_path / "data"
    data.mkdir()
    expect = []
    for n, (k, ratio) in enumerate([(7, True), (9, False), (6, True)]):
        df = _review(rng, k, ratio)
        pyreadr.write_rdata(str(data / f"CD{n:06d}_pub1_data.rda"), df, df_name=f"CD{n:06d}_pub1_data")
        y = np.log(df["Mean"].values) if ratio else df["Mean"].values
        se = ((np.log(df["CI end"].values) - np.log(df["CI start"].values)) if ratio
              else (df["CI end"].values - df["CI start"].values)) / (2 * 1.96)
        expect.append(_honest(y, se))
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(ROOT / "pipeline.py"), "--data", str(data), "--out", str(out)],
                       cwd=str(tmp_path), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    s = json.loads((out / "conformal_loo_summary.json").read_text(encoding="utf-8"))
    assert s["n_reviews"] == 3
    assert s["n_heldout_studies"] == 7 + 9 + 6
    for m in ("standard", "hksj", "conformal"):
        assert abs(s["loo_coverage_macro_mean"][m] - round(float(np.mean([e[m] for e in expect])), 4)) < 1e-12
