# PORT_SOURCE: python\autoresearch\drug_filter_model\extract_events.py sha256=d2636d0a5d5d17d2c48cfb588e5891dd98198745e5079c2a4ea5c4534dd729b2 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - input: POSTHOC_RUNDIR (default analysis\posthoc\20261201\work_run_031)\ALL_mice_longitudinal.csv instead of <DRIVE_K>:\...\run_009
#   - output: PYB\data\events_<run folder>.pkl instead of data_extract\run009_events.pkl (same dict layout)
#   - P09 mask: Passive group sessions of days 6-10 keep their reward onsets but no lick onsets (empty) and requirement_last NaN; key 'p09_lick_masked' = True on those 20 sessions
#   - kept: columns, chunked read, onset rule (TTL frame = 1 whose previous TTL-high frame is not the frame before), metadata
"""Stream run_009 ALL_mice_longitudinal.csv once (read-only) and keep, per session, the lick-onset and
reward-onset times plus session metadata. Onset = a frame with TTL = 1 whose previous frame was not 1.
Output: data_extract/run009_events.pkl  (dict keyed by (mouse_key, day_index, session_idx))
"""
import pickle
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

import newcohort_paths as npth  # PORT 2026-12-01: new-cohort paths (newcohort_paths.py, next to this file)

SRC = str(npth.CSV)  # PORT 2026-12-01: was r"<DRIVE_K>:\addiction_concate_Dec_2025\longitudinal_outputs\run_009\ALL_mice_longitudinal.csv"
OUT = npth.EVENTS  # PORT 2026-12-01: was data_extract\run009_events.pkl next to the code -> PYB\data\events_<run folder>.pkl
COLS = ["mouse_key", "day_index", "session_idx", "Session_Paradigm", "isPassive", "RequirementLast",
        "Frame", "CamTime_rel_s", "Lick_TTL", "Injector_TTL"]

on_rows = defaultdict(list)       # key -> list of (Frame, t, lick, inj) for TTL-high frames
meta = {}
dur = defaultdict(float)
for ch in pd.read_csv(SRC, usecols=COLS, chunksize=3_000_000, low_memory=False):
    ch = ch[ch["day_index"] >= 1]
    for key, g in ch.groupby(["mouse_key", "day_index", "session_idx"], sort=False):
        if key not in meta:
            meta[key] = {"paradigm": g["Session_Paradigm"].iloc[0], "isPassive": int(g["isPassive"].iloc[0]),
                         "requirement_last": float(g["RequirementLast"].iloc[0])}
        dur[key] = max(dur[key], float(g["CamTime_rel_s"].max()))
        hi = g[(g["Lick_TTL"] == 1) | (g["Injector_TTL"] == 1)]
        if len(hi):
            on_rows[key].append(hi[["Frame", "CamTime_rel_s", "Lick_TTL", "Injector_TTL"]].to_numpy())
    print("chunk done; sessions so far", len(meta), flush=True)

events = {}
for key, m in meta.items():
    arr = np.concatenate(on_rows[key]) if on_rows[key] else np.zeros((0, 4))
    arr = arr[np.argsort(arr[:, 0])]
    out = dict(m, duration_s=dur[key])
    for col, name in ((2, "lick_on"), (3, "reward_on")):
        fr = arr[arr[:, col] == 1]
        if len(fr) == 0:
            out[name] = np.zeros(0)
            continue
        frames = fr[:, 0]
        is_onset = np.r_[True, np.diff(frames) > 1]
        out[name] = fr[is_onset, 1]
    # PORT 2026-12-01: P09 mask - Passive group (cohort_manifest.csv), days 6-10 = replay through an intraoral spout:
    # the Lick_TTL signal there is not licking -> lick onsets left out (empty), PR (requirement_last) NaN; the
    # rewards / deliveries stay (they are yoked). These sessions are not in the pause model either (story_model.py).
    if npth.GROUP_OF.get(key[0]) == "Passive" and 6 <= key[1] <= 10:
        assert m["isPassive"] == 1, f"{key}: Passive group day 6-10 session without isPassive = 1"
        out["lick_on"] = np.zeros(0)
        out["requirement_last"] = float("nan")
        out["p09_lick_masked"] = True
    events[key] = out
OUT.parent.mkdir(exist_ok=True)
pickle.dump(events, open(OUT, "wb"))
print("saved", OUT, "sessions", len(events))
