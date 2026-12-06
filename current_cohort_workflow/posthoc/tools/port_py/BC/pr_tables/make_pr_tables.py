# PORT_SOURCE: python\pr_tables\make_pr_tables.py sha256=90e0303c092092537e6e7d6a28a76d992efcb583f8f420bf2ffeb8ccacc7eba3 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - SRC: the work run's ALL_mice_longitudinal.csv (POSTHOC_RUNDIR) instead of <DRIVE_K>:\...\run_009
#   - Step 10 table: the new cohort's S10 port output (<date folder>\S10\out_step10\pr_licking_mouse_by_day.csv or env POSTHOC_STEP10_TABLE); exit 3 = WAITING when missing; NEVER the previous cohort's reference copy
#   - OUT: PYC\pr_tables_<run> instead of PP data\derived; compare() finds no reference_*.csv there (as with the guard)
#   - group: cohort_manifest.csv (the 'ever isPassive' rule kept as an assert); Step 10 mice checked against the manifest
#   - P09 mask: pr_per_mouse_day.csv RL and TR of the Passive group on days 6-10 = NaN (no phase uses those days)
#   - kept: phases Pre 4-5 / Post 11-13 / Withdrawal 14-16 / Re-exp 17-18, official = Step 10 max PR trial, the RequirementLast - 1 cross-check table, chunked read
"""Rebuild the PR breakpoint tables used by the lab-meeting analysis (portable pipeline, 2026-11-12).

Writes into  <portable>/data/derived/ :
  pr_per_mouse_day.csv           mouse_key, day_index, isP, RL, TR, par   (one row per mouse x day, from the longitudinal CSV)
      isP = isPassive of that day, RL = RequirementLast, TR = last TrialRequirement, par = Session_Paradigm
  pr_breakpoint_phase_means.csv  mouse_key, group, Post, Pre, Re-exp, Withdrawal   <- read by breakpoint_2d_20261111.py
      OFFICIAL definition (slides 29-30): MATLAB Step 10 'pr_breakpoint' = max PR trial per mouse-day
      (step10_pr_licking_trajectory_phenotype/out_step10/pr_licking_mouse_by_day.csv), mean over the phase's days:
      Pre 4-5, Post 11-13, Withdrawal 14-16, Re-exp 17-18. group = Passive if the mouse has any isPassive == 1 day.
      Step 10 source used: the portable MATLAB copy's out_step10 if you re-ran Step 04 -> 08 -> 10, otherwise the shipped
      data/derived/reference_step10_pr_licking_mouse_by_day.csv (copied 2026-11-12 from the original machine).
  pr_breakpoint_phase_means_RLminus1.csv  same layout, breakpoint = RequirementLast - 1 from the longitudinal CSV
      (cross-check only; differs from the official table by <= 1 lick on a few days).

Each output is compared with the reference copy the original analysis used (data/derived/reference_*.csv).

Usage:  python -X utf8 make_pr_tables.py [path\\to\\ALL_mice_longitudinal.csv]
Reads only 6 columns in chunks (the CSV is ~3.9 GB, ~7 M rows).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PORTABLE = HERE.parents[1]
import os  # noqa: E402  PORT 2026-12-01
sys.path.insert(0, str(HERE.parent / "drug_filter_model"))  # PORT 2026-12-01: newcohort_paths.py
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
# PORT 2026-12-01: OUT was PORTABLE / "data" / "derived" (the previous cohort's tables) -> PYC\pr_tables_<run>
OUT = npth.OUT_C / f"pr_tables_{npth.RUN_DIR.name.replace('work_', '')}"
# PORT 2026-12-01: the NEW cohort's Step 10 table (MATLAB port run_step10_pr_lick_trajectory_phenotype, written to
# <date folder of the work run>\S10\out_step10\; env POSTHOC_STEP10_TABLE overrides). No fallback: STEP10_REF is the
# same file, so the previous cohort's reference_step10_pr_licking_mouse_by_day.csv is never read.
STEP10_RUN = Path(os.environ.get("POSTHOC_STEP10_TABLE") or npth.OUT_ROOT / "S10" / "out_step10" / "pr_licking_mouse_by_day.csv")
STEP10_REF = STEP10_RUN
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else npth.CSV  # PORT 2026-12-01: was <DRIVE_K>:\...\run_009\ALL_mice_longitudinal.csv
PHASES = {"Pre": [4, 5], "Post": [11, 12, 13], "Withdrawal": [14, 15, 16], "Re-exp": [17, 18]}
COLS = ["mouse_key", "day_index", "isPassive", "RequirementLast", "TrialRequirement", "Session_Paradigm"]
ORDER = ["mouse_key", "group", "Post", "Pre", "Re-exp", "Withdrawal"]


def phase_means(day_table, value_col, groups):
    rows = []
    for mk in sorted(groups.index):
        sub = day_table[day_table["mouse_key"] == mk]
        r = {"mouse_key": mk, "group": groups[mk]}
        for ph, days in PHASES.items():
            v = sub.loc[sub["day_index"].isin(days), value_col].dropna()
            r[ph] = v.mean() if len(v) else np.nan
        rows.append(r)
    return pd.DataFrame(rows)[ORDER]


def compare(name, keys):
    ref_p = OUT / f"reference_{name}"
    if not ref_p.exists():
        return
    ref = pd.read_csv(ref_p).sort_values(keys).reset_index(drop=True)
    new = pd.read_csv(OUT / name).sort_values(keys).reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(ref, new, check_dtype=False, check_exact=False, rtol=1e-9)
        print(f"CHECK {name}: identical to reference_{name}")
    except AssertionError as e:
        print(f"CHECK {name}: DIFFERS from reference_{name}\n{e}")


def main():
    if not SRC.exists():
        sys.exit(f"ERROR: longitudinal CSV not found: {SRC}\n(set the data root with tools/set_data_root.py, "
                 f"or pass the CSV path as the first argument)")
    if not STEP10_RUN.exists():  # PORT 2026-12-01: wait for the new cohort's Step 10 table (no fallback)
        print(f"WAITING: new-cohort Step 10 table not found: {STEP10_RUN}. Nothing written.")
        sys.exit(3)
    print("reading", SRC)
    parts = []
    for i, ch in enumerate(pd.read_csv(SRC, usecols=COLS, chunksize=1_000_000, low_memory=False)):
        parts.append(ch.groupby(["mouse_key", "day_index"], sort=False).agg(
            isP=("isPassive", "first"), RL=("RequirementLast", "first"),
            TR=("TrialRequirement", "last"), par=("Session_Paradigm", "first")))
        print(f"  chunk {i + 1}", flush=True)
    t = pd.concat(parts).reset_index()
    # a mouse-day can be split across chunks: keep first isP/RL/par and the last TR, as one pass would
    t = t.groupby(["mouse_key", "day_index"], sort=True).agg(
        isP=("isP", "first"), RL=("RL", "first"), TR=("TR", "last"), par=("par", "first")).reset_index()
    t["day_index"] = t["day_index"].astype(int)
    t["isP"] = t["isP"].astype(int)
    # PORT 2026-12-01: P09 mask - PR of the Passive group on days 6-10 (replay sessions) = NaN: RL and the last TR
    _p09 = (t["mouse_key"].map(npth.GROUP_OF) == "Passive") & t["day_index"].between(6, 10)
    t.loc[_p09, ["RL", "TR"]] = np.nan
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT / "pr_per_mouse_day.csv", index=False)
    print("wrote", OUT / "pr_per_mouse_day.csv", f"({len(t)} mouse-days)")
    _g_isp = t.groupby("mouse_key")["isP"].max().map({1: "Passive", 0: "Active"})
    # PORT 2026-12-01: group = cohort_manifest.csv; the original "any isPassive == 1 day" rule is kept as a check
    groups = pd.Series(npth.GROUP_OF).sort_index()
    assert _g_isp.sort_index().to_dict() == groups.to_dict(), f"isPassive groups {_g_isp.to_dict()} != manifest"

    # official: Step 10 max PR trial
    s10 = STEP10_RUN if STEP10_RUN.exists() else STEP10_REF
    print("Step 10 breakpoints from", s10, "(re-run output)" if s10 == STEP10_RUN else "(shipped reference)")
    d10 = pd.read_csv(s10)
    assert sorted(d10["mouse_key"].unique()) == sorted(npth.GROUP_OF), f"{s10} mice differ from the manifest"  # PORT 2026-12-01
    phase_means(d10, "pr_breakpoint", groups).to_csv(OUT / "pr_breakpoint_phase_means.csv", index=False)
    print("wrote", OUT / "pr_breakpoint_phase_means.csv")

    # cross-check: RequirementLast - 1
    t2 = t.assign(bp=t["RL"] - 1)
    phase_means(t2, "bp", groups).to_csv(OUT / "pr_breakpoint_phase_means_RLminus1.csv", index=False)
    print("wrote", OUT / "pr_breakpoint_phase_means_RLminus1.csv  (cross-check only)")

    compare("pr_per_mouse_day.csv", ["mouse_key", "day_index"])
    compare("pr_breakpoint_phase_means.csv", ["mouse_key"])


if __name__ == "__main__":
    main()
