# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\breakpoint_2d_20261111.py sha256=0c0c126745be42bd57476cb45c9d207b3dc666e7e7455d2c5222def2d59696cc (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - input: the new cohort's pr_breakpoint_phase_means.csv = the A1 port's PYC\pr_tables_<run>\ (from the new cohort's Step 10 table; env POSTHOC_PR_PHASE_MEANS for the guard's copy); no fallback to the previous cohort's reference copy: exit 3 = WAITING when it is missing
#   - the table's groups are checked against cohort_manifest.csv (stop if different)
#   - output: PYC\breakpoint_2d_20261111.json (was this folder)
#   - kept: phases, x / y definitions, exact two-sided Mann-Whitney (4 vs 4: smallest p = 2/70 = 0.029), quadrants
"""breakpoint_2d_20261111.py (2026-11-11) - lab-feedback answer for slide 33 ('addiction score').
The most transparent view of the score: raw PR breakpoints only, no factor analysis, nothing chosen from the data.
  x = withdrawal (days 14-16, water) minus Pre (days 4-5, water)
  y = morphine days minus Pre; morphine days = mean of Post (days 11-13) and re-exposure (days 17-18)
Source = the same per-mouse phase means as slides 29-30 (round2/pr_breakpoint_phase_means.csv, MATLAB step10 per-day
breakpoints, mean over the phase's days). Cross-check: the events file (requirement_last - 1) differs by <= 1 lick in 6
mouse-phases and gives the same phase p values.
Writes NEW files in feedback_20261111/ only.
"""
import csv
import json
import os  # PORT 2026-12-01
import sys
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parent
# PORTABLE: was <USER_HOME>\Research_Projects\CLAUDE_SCIENCE\labmeeting_NOV26_2026\round2\pr_breakpoint_phase_means.csv
# now <portable>/data/derived/, rebuilt by python/pr_tables/make_pr_tables.py (falls back to the shipped reference copy)
# PORT 2026-12-01: the new cohort's table only, NEVER the previous cohort's reference copy. Default = the A1 port
# (port_py\BC\pr_tables\make_pr_tables.py, from the new cohort's Step 10 table) -> PYC\pr_tables_<run>\; the
# same file from `posthoc_guard.py pr-tables` can be given with env POSTHOC_PR_PHASE_MEANS.
sys.path.insert(0, str(HERE.parent))
import newcohort_paths as npth  # noqa: E402
SRC = Path(os.environ.get("POSTHOC_PR_PHASE_MEANS") or npth.OUT_C / f"pr_tables_{npth.RUN_DIR.name.replace('work_', '')}"
           / "pr_breakpoint_phase_means.csv")
if not SRC.exists():
    print(f"WAITING: {SRC} does not exist yet (it needs the new cohort's Step 10 table: MATLAB port "
          "run_step10_pr_lick_trajectory_phenotype, then A1 = run_py_step.py A1). Nothing written.")
    sys.exit(3)
PHS = ("Pre", "Post", "Withdrawal", "Re-exp")
rows = []
for r in csv.DictReader(open(SRC, encoding="utf-8")):
    d = {"mouse": r["mouse_key"], "group": r["group"]}
    for ph in PHS:
        d[ph] = float(r[ph]) if r[ph] not in ("", "NaN", "nan") else None
    rows.append(d)
_g = {r["mouse"]: r["group"] for r in rows}  # PORT 2026-12-01: the table's groups must be the manifest's (else stop)
assert _g == npth.GROUP_OF, f"{SRC.name} groups {_g} differ from cohort_manifest.csv {npth.GROUP_OF}"


def mw(a, b):
    r = mannwhitneyu(a, b, alternative="two-sided", method="exact")
    return {"U": float(r.statistic), "p": float(r.pvalue), "nA": len(a), "nP": len(b), "test": "Mann-Whitney U, exact, two-sided, mice as n"}


out = {"source": str(SRC), "definition": __doc__, "phase": {}}
for ph in PHS:
    a = [r[ph] for r in rows if r["group"] == "Active" and r[ph] is not None]
    p = [r[ph] for r in rows if r["group"] == "Passive" and r[ph] is not None]
    out["phase"][ph] = {"median_Active": float(np.median(a)), "median_Passive": float(np.median(p)), **mw(a, p)}
for r in rows:
    if r["Pre"] is not None and r["Withdrawal"] is not None:
        r["x_WD_minus_Pre"] = r["Withdrawal"] - r["Pre"]
    if r["Pre"] is not None and r["Post"] is not None:
        r["Post_minus_Pre"] = r["Post"] - r["Pre"]
    if r["Pre"] is not None and r["Re-exp"] is not None:
        r["Re_minus_Pre"] = r["Re-exp"] - r["Pre"]
    if None not in (r["Pre"], r["Post"], r["Re-exp"]):
        r["y_morphine_minus_Pre"] = 0.5 * (r["Post"] + r["Re-exp"]) - r["Pre"]
    if "x_WD_minus_Pre" in r and "y_morphine_minus_Pre" in r:
        r["y_minus_x"] = r["y_morphine_minus_Pre"] - r["x_WD_minus_Pre"]
out["mice"] = rows
out["excluded_from_2d"] = [r["mouse"] for r in rows if "y_minus_x" not in r]
tests = {}
for col in ("x_WD_minus_Pre", "y_morphine_minus_Pre", "Post_minus_Pre", "Re_minus_Pre", "y_minus_x"):
    a = [r[col] for r in rows if r["group"] == "Active" and col in r]
    p = [r[col] for r in rows if r["group"] == "Passive" and col in r]
    tests[col] = {**mw(a, p), "median_Active": float(np.median(a)), "median_Passive": float(np.median(p)),
                  "range_Active": [float(min(a)), float(max(a))], "range_Passive": [float(min(p)), float(max(p))]}
out["tests"] = tests
both = [r for r in rows if "y_minus_x" in r]


def quad(r):
    x, y = r["x_WD_minus_Pre"], r["y_morphine_minus_Pre"]
    return ("up" if y > 0 else "down" if y < 0 else "y0") + "_" + ("right" if x > 0 else "left" if x < 0 else "x0")


out["quadrants"] = {g: {} for g in ("Active", "Passive")}
for r in both:
    q = quad(r)
    out["quadrants"][r["group"]][q] = out["quadrants"][r["group"]].get(q, 0) + 1
out["above_diagonal"] = {g: sum(1 for r in both if r["group"] == g and r["y_minus_x"] > 0) for g in ("Active", "Passive")}
out["n_in_2d"] = {g: sum(1 for r in both if r["group"] == g) for g in ("Active", "Passive")}
(npth.OUT_C / "breakpoint_2d_20261111.json").write_text(  # PORT 2026-12-01: was HERE
    json.dumps(out, indent=1), encoding="utf-8")
print(json.dumps({"phase": out["phase"], "tests": tests, "quadrants": out["quadrants"], "above_diagonal": out["above_diagonal"],
                  "n_in_2d": out["n_in_2d"], "excluded": out["excluded_from_2d"]}, indent=1))
for r in rows:
    print(r["group"][:3], r["mouse"], {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items() if k not in ("mouse", "group")})
