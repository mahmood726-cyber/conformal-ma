"""Unit tests for benchmark.py -- the fast reproducible coverage benchmark.

These lock the benchmark's *machinery* (determinism, the Monte Carlo verdict
band, table/summary structure), NOT specific empirical coverage values (those are
simulation outputs, graded with a relaxed 3-sigma band, and would be brittle as
exact assertions). Small rep counts keep the suite fast; the coverage assertions
use a generous band per the project's stochastic-test guidance.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import benchmark as B  # noqa: E402


def test_verdict_band_logic():
    # nominal inside band -> PASS
    assert B.verdict(0.95, 0.01, 0.95) == "PASS"
    assert B.verdict(0.94, 0.02, 0.95) == "PASS"   # 0.95 within 0.94 +/- 3*0.02
    # whole band below nominal -> UNDER
    assert B.verdict(0.85, 0.01, 0.95) == "UNDER"
    # whole band above nominal -> OVER
    assert B.verdict(0.99, 0.001, 0.95) == "OVER"


def test_coverage_cell_structure_and_reproducible():
    rng1 = np.random.default_rng(B.BASE_SEED)
    rng2 = np.random.default_rng(B.BASE_SEED)
    c1 = B.coverage_cell(0.2, 0.05, 10, "normal", reps=120, alpha=0.05, rng=rng1)
    c2 = B.coverage_cell(0.2, 0.05, 10, "normal", reps=120, alpha=0.05, rng=rng2)
    # identical seed -> identical result (reproducibility contract)
    for m in B.METHODS:
        assert c1[m]["cov"] == c2[m]["cov"]
    assert c1["n"] == c2["n"] == 120
    assert c1["nominal"] == 0.95
    for m in B.METHODS:
        assert 0.0 <= c1[m]["cov"] <= 1.0
        assert c1[m]["se"] >= 0.0
        assert c1[m]["mean_width"] > 0.0


def test_coverage_reflects_known_ordering():
    """A coarse sanity check (relaxed band, per the stats rules): at small k the
    conformal PI under-covers relative to the standard PI. This is the documented
    negative result, not a tight numerical claim -- so we only assert the sign of
    the gap with a comfortable margin, which is stable across seeds."""
    rng = np.random.default_rng(B.BASE_SEED)
    cell = B.coverage_cell(0.2, 0.05, 6, "t3", reps=1000, alpha=0.05, rng=rng)
    # standard should be near/above nominal; conformal below it at small k, heavy tails
    assert cell["standard"]["cov"] > 0.90
    assert cell["conformal"]["cov"] < cell["standard"]["cov"]


def test_run_and_summary_shapes():
    cells = B.run(0.2, 0.05, ks=[8], re_dists=["normal", "t3"], reps=80, alpha=0.05)
    assert set(cells) == {("normal", 8), ("t3", 8)}
    summary = B.summarise(cells)
    assert set(summary) == set(B.METHODS)
    for m in B.METHODS:
        counts = summary[m]
        assert set(counts) == {"PASS", "UNDER", "OVER"}
        assert sum(counts.values()) == len(cells)
    table = B.format_table(cells, alpha=0.05)
    assert table.startswith("| law | k | n |")
    assert "normal" in table and "t3" in table


def test_verdict_rejects_bad_inputs_indirectly():
    # coverage_cell relies on validated all_pis; a non-positive tau2 request still
    # yields finite draws (dgp handles tau2=0), so just confirm it runs and is bounded.
    rng = np.random.default_rng(1)
    cell = B.coverage_cell(0.0, 0.0, 12, "normal", reps=60, alpha=0.10, rng=rng)
    assert cell["nominal"] == pytest.approx(0.90)
    assert 0.0 <= cell["conformal"]["cov"] <= 1.0
