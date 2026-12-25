"""Pages, README and submission text must state the validated out-of-sample result, not the in-sample claim.

The P40 validation (honest leave-one-out on 365 Pairwise70 review files) found that the in-sample advantage
(conformal 92.1% against standard 70.5%, 307 reviews) came mostly from the original interval definitions, and that out
of sample conformal covered less than the standard interval (micro 0.9407 against 0.9565), under-covering at k 5 to 9
(macro 0.846 against 0.985). The earlier statement that conformal "never overtakes" standard is not supported either.

Requirement:
  1. No page, README or submission text restates the in-sample figures, or "never overtakes", as current. A mention is
     allowed only on a line that carries the dated note marker "Correction (4 Dec 2026)".
  2. Every surface that carried the in-sample claim states the validated out-of-sample micro coverage.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Text surfaces: pages, README, protocol and submission/paper text. Code, results files and tool logs are excluded.
EXCLUDED_DIRS = {"journal-issue1", ".git", "data", "sim_output", "tools", "tests", "src", "__pycache__", "node_modules"}
SUFFIXES = {".md", ".html", ".json"}

BANNED = [
    re.compile(r"(?<![\d.])92\.1(?!\d)"),
    re.compile(r"(?<![\d.])70\.5(?!\d)"),
    re.compile(r"never\s+overtakes?", re.IGNORECASE),
]
MARKER = "Correction (4 Dec 2026)"

# The surfaces that stated the in-sample claim at 266718b; each must now carry the validated statement.
SURFACES = [
    "README.md",
    "E156-PROTOCOL.md",
    "index.html",
    "e156-submission/index.html",
    "e156-submission/paper.json",
    "e156-submission/paper.md",
    "e156-submission/assets/index.html",
    "e156-submission/assets/dashboard.html",
    "paper/conformal_ma_stat_med.md",
]
VALIDATED = ["0.9407", "0.9565"]


def _text_files():
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT)
        if p.is_file() and p.suffix.lower() in SUFFIXES and not (set(rel.parts[:-1]) & EXCLUDED_DIRS):
            yield p


def test_scan_finds_the_surfaces():
    found = {p.relative_to(ROOT).as_posix() for p in _text_files()}
    missing = [s for s in SURFACES if s not in found]
    assert not missing, f"scan did not reach: {missing}"


def test_no_surface_restates_the_insample_claim_as_current():
    offenders = []
    for p in _text_files():
        for n, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if MARKER in line:
                continue
            for pat in BANNED:
                m = pat.search(line)
                if m:
                    offenders.append(f"{p.relative_to(ROOT).as_posix()}:{n}: {m.group(0)!r}")
    assert not offenders, "in-sample claim stated as current:\n" + "\n".join(offenders)


def test_surfaces_state_the_validated_out_of_sample_result():
    lacking = []
    for s in SURFACES:
        text = (ROOT / s).read_text(encoding="utf-8", errors="replace")
        for v in VALIDATED:
            if v not in text:
                lacking.append(f"{s}: {v}")
    assert not lacking, "validated out-of-sample statement missing:\n" + "\n".join(lacking)


def test_marker_lines_do_not_count_as_current(tmp_path):
    # negative control for the allow-list: an unmarked line is caught, a marked one is not
    bad = "Conformal achieves 92.1% vs 70.5%."
    good = f"{MARKER}: earlier versions stated 92.1% against 70.5% in-sample."
    hits = lambda line: MARKER not in line and any(p.search(line) for p in BANNED)  # noqa: E731
    assert hits(bad)
    assert not hits(good)
    assert hits("conformal never overtakes standard")
