# PORT 2026-12-02 (agent J): NEW helper (not a copy). Inputs and constants for the previous cohort (Dec 2025).
r"""prev_paths.py - where agent J's previous-cohort runs of the NEW methods read and write (2026-12-02).

Previous cohort = Dec 2025, cages 0910 (M), 0911 (F), 6099 (M), 6100 (F), 14 mice: 6 Active + 8 Passive group.
Yoke map (prev_cohort_pairs.csv = Eli manifest PairID 1-6): 6 yoke families, two of them 1 Active : 2 Passive
(0910_black -> 0910_orange + 0910_red; 6100_black -> 6100_orange + 6100_red). 6099_white died after day 13
(no sessions days 14-18), so the 6099_black family has no Passive mouse from day 14 (5 families, 7 Passive).
Sessions were stopped by hand at 13-17 min: every measure that the new-cohort code takes in the first 910 s is taken
here in the FIRST 780 s (13 min; every previous session lasts >= 795 s); PR (RequirementLast) = the whole session,
as published. P09: Passive group days 6-10 = yoked replay, lick line locked out -> no lick value anywhere.

READ ONLY inputs (never written):
  ARCH   <DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100 (local copy of the archive)
  I13    analysis\posthoc\20261201\I13_preregistered\data (frozen event build of both cohorts from the logs)
  PREVT  analysis\prev_cohort\prev_cohort_mouse_day_table.csv, prev_cohort_pairs.csv, prev_yoked_x_notes.csv
  PPEV   the portable package copy of run009_events.pkl + the published drug_filter.json / drug_filter_stats.json
  HPINV  prev_cohort_reference\drive_zip\auto_scoring_work\inventory_hp_tst.csv (per-class frames / bouts of the
         previous hand-scored hot-plate .mat files; the .mat files themselves are not on this PC)
Outputs: analysis\posthoc\20261201\PREV_new_methods\<ID>\ only (+ a frame cache in the session scratchpad).
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(r"<PROJECT_ROOT>")
ARCH = Path(r"<DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100")
FRAME_CSV = ARCH / "01_ALL_mice_longitudinal" / "ALL_mice_longitudinal.csv"
SESSION_SUMMARY = ARCH / "01_ALL_mice_longitudinal" / "session_summary_from_ALL_mice_longitudinal.csv"
DAY_MAP = ARCH / "01_ALL_mice_longitudinal" / "day_map_and_session_check.csv"
I13 = PROJECT / "analysis" / "posthoc" / "20261201" / "I13_preregistered" / "data"
PREV_DIR = PROJECT / "analysis" / "prev_cohort"
PREV_TABLE = PREV_DIR / "prev_cohort_mouse_day_table.csv"
PREV_PAIRS = PREV_DIR / "prev_cohort_pairs.csv"
PREV_XNOTES = PREV_DIR / "prev_yoked_x_notes.csv"
PP_DF = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\_unzipped_opioid_posthoc_portable_20261112"
             r"\opioid_posthoc_portable\python\autoresearch\drug_filter_model\data_extract")
PP_EVENTS = PP_DF / "run009_events.pkl"
HP_INV = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\auto_scoring_work\inventory_hp_tst.csv")
HP_MAT_LOCAL = [Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\auto_scoring_work\verify\hot\e2e\matlab\scratch_step02"
                     r"\day16\0911\red\ManualScoringResults_0911redhot.mat"),
                Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\auto_scoring_work\verify\hot\e2e\matlab\scratch_step02"
                     r"\day18\0911\orange\ManualScoringResults_0911orangehot.mat")]

OUT = PROJECT / "analysis" / "posthoc" / "20261201" / "PREV_new_methods"
DATA = OUT / "data"
SCRATCH = Path(os.environ.get("J_SCRATCH", r"<USER_HOME>\AppData\Local\Temp\claude\594b7fa095477553"
                                            r"\2672420a-6e25-4aab-95c3-d06c951675fb\scratchpad\J_cache"))
FRAME_CACHE = SCRATCH / "prev_frames_session1.pkl"
for _p in (OUT, DATA):
    assert "OneDrive" not in str(_p) and "step02_base" not in str(_p)

WIN_S = 780.0                      # previous cohort: first 13 min (sessions 795-1026 s) where the new cohort used 910 s
NEW_WIN_S = 910.0
SEX = {"0910": "M", "0911": "F", "6099": "M", "6100": "F"}        # Eli manifest sheet 2 (cage-level, m / f)
LAST_DAY = {"6099_white": 13}                                      # died after day 13
PHASES_USER = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
PHASE_DAYS_USER = {"Baseline": (1, 2, 3, 4, 5), "Yoked": (6, 7, 8, 9, 10), "Equal Access": (11, 12, 13),
                   "Withdrawal": (14, 15, 16), "Re-exposure": (17, 18)}


def manifest() -> pd.DataFrame:
    """14 mice: mouse_key (0910_black ...), cage, colour, sex, group, family (= the Active mouse of the yoke family),
    pair_id (Eli PairID 1-6, same family numbers), last_day. Group from prev_cohort_mouse_day_table.csv; the yoke map
    from prev_cohort_pairs.csv (replay_source of the Passive logs)."""
    t = pd.read_csv(PREV_TABLE)
    g = t.groupby("mouse_key").group.agg(lambda s: ";".join(sorted(set(s))))
    assert len(g) == 14 and not g.str.contains(";").any(), g
    pr = pd.read_csv(PREV_PAIRS)
    fam = dict(zip(pr.passive_mouse_key, pr.partner_mouse_key))
    pid_of_active = {"6100_black": 1, "0911_red": 2, "0911_white": 3, "0910_black": 4, "6099_orange": 5, "6099_black": 6}
    rows = []
    for m, grp in g.items():
        cage, col = m.split("_", 1)
        f = m if grp == "Active" else fam[m]
        rows.append(dict(mouse_key=m, cage=cage, colour=col, sex=SEX[cage], group=grp, family=f,
                         pair_id=pid_of_active[f], last_day=LAST_DAY.get(m, 18)))
    M = pd.DataFrame(rows).sort_values(["group", "mouse_key"]).reset_index(drop=True)
    assert (M.group == "Active").sum() == 6 and (M.group == "Passive").sum() == 8, M
    assert set(M[M.group == "Active"].mouse_key) == set(pid_of_active), M
    for a in pid_of_active:                                       # every Active mouse has 1 or 2 Passive partners
        assert 1 <= ((M.family == a) & (M.group == "Passive")).sum() <= 2, a
    return M


def phase_of(day: int) -> str:
    for k, v in PHASE_DAYS_USER.items():
        if int(day) in v:
            return k
    return "?"


def reward_of(day: int) -> str:
    d = int(day)
    return "natural" if (d <= 5 or 14 <= d <= 16) else "morphine"


def frame_onsets(ttl: np.ndarray) -> np.ndarray:
    """indices of frames where TTL is 1 and the previous frame is not 1 (extract_events.py / Step 02 rule)."""
    t = np.asarray(ttl) == 1
    return np.flatnonzero(t & ~np.r_[False, t[:-1]])


if __name__ == "__main__":
    print(manifest().to_string())
