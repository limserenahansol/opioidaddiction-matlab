# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m01_table.py - P07 / C01: the combined mouse-day table of both cohorts (22 mice x days 1-18), built ONLY from the
saved per-cohort outputs (nothing of the daily routine is re-run; no frame-level 5-GB combined file is written).

Why not harmonize_longitudinal.py (tools\opioidaddiction-matlab\current_cohort_workflow\python): it concatenates the
two frame-level Step 02 tables (3.9 + 1.4 GB) into one file; every analysis here needs one row per mouse-day, which
the agents' saved tables already give (and K's frame caches give the 780-s values). Its duplicate-session rule is the
same as here: the previous cohort's duplicates (6099_white d3 x3, 0911_orange d7 x2) -> the first copy (session 1).

Sources (read only):
  new  FXD\data\mouse_day_long.csv (agent G: PR, rewards, 910-s licks, pupil, TI / TST / HOT, grades)
  prev PREV_new_methods\data\mouse_day_long_prev.csv (agent J: PR, 780-s licks / rewards / pupil, assays, Straub)
  both BEHAV_items\_cache\session_micro.csv (agent K: frame-sampled licks, bouts, drops in the first 780 s; exact
       licks: new Saleae, previous Python log), sessions_k.csv, frames_new.pkl / frames_prev.pkl (Diameter_px,
       CamTime_rel_s -> 780-s pupil, camera rate), I13_preregistered\data\sessions.csv (lock-out, start time),
       N_nov\N16_straub_values.csv (new Straub)
Output: analysis\posthoc\20261201\COMBINED\P07\ (combined_mouse_day.csv, column_dictionary.csv, protocol_by_cohort.csv,
        source_checks_P07.csv, P07_overview.png, README.md)
"""
from __future__ import annotations

import pickle
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

C.background()
T0 = time.time()
OUTD = C.OUT / "P07"
OUTD.mkdir(parents=True, exist_ok=True)
MAN = C.manifest()
checks = []


def check(name, a, b, tol=1e-6, note=""):
    a = pd.Series(np.asarray(a, float))
    b = pd.Series(np.asarray(b, float))
    ok = a.notna() & b.notna()
    d = (a[ok] - b[ok]).abs()
    checks.append(dict(check=name, n_both=int(ok.sum()), n_disagree=int((d > tol).sum()),
                       max_abs_diff=float(d.max()) if len(d) else np.nan, tolerance=tol, note=note))


# ------------------------------------------------------------------------------------------------ per-cohort tables
G = pd.read_csv(C.NEW_MDL)
J = pd.read_csv(C.PREV_MDL)
J = J[J.in_previous_analysis == "yes"].copy()
assert J.groupby(["mouse_key", "day"]).size().max() == 1

new = pd.DataFrame(dict(
    cohort="new", mouse_key=G.mouse_key, day=G.day.astype(int), task=G.task, is_yoked_passive=G.is_yoked_passive.astype(bool),
    PR_RL=G.PR_RL, PR_rewards_whole=G.PR_rewards, rewards_whole=G.rewards_whole,
    PR_RL_ownwin=G.PR_RL_910, rewards_ownwin=G.rewards_910, lpm_frame_ownwin=G.lpm_frame,
    lpm_exact_ownwin=G.lpm_saleae_910, pupil_px_ownwin=G.pupil_frame, pupil_grade=G.pupil_grade.fillna(""),
    TI_s=G.TI_s, TST_pct=G.TST_pct, TST_source=G.TST_source.fillna(""), HOT_pct=G.HOT_pct, session_s=G.session_s))
new["ownwin"] = "first 910 s (day 13 = first 15:10; PR_RL_ownwin = RequirementLast at 910 s)"
prev = pd.DataFrame(dict(
    cohort="prev", mouse_key=J.mouse_key, day=J.day.astype(int), task=J.task, is_yoked_passive=J.is_yoked_passive.astype(bool),
    PR_RL=J.PR_RL, PR_rewards_whole=J.PR_rewards, rewards_whole=J.rewards_whole,
    PR_RL_ownwin=J.PR_RL, rewards_ownwin=J.rewards_whole, lpm_frame_ownwin=J.lpm_frame_whole,
    lpm_exact_ownwin=np.nan, pupil_px_ownwin=J.pupil_frame_whole, pupil_grade=np.where(J.pupil_out_pct_780 >= 10, "noisy (rule)", "ok (rule)"),
    TI_s=J.TI_s, TST_pct=J.TST_pct, TST_source="hand score (previous table)", HOT_pct=J.HOT_pct, session_s=J.session_end_s,
    STRAUB_pct=J.STRAUB_pct_tail,
    j_lpm_780=J.lpm_frame, j_pupil_780=J.pupil_frame, j_PR_RL_780=J.PR_RL_780, j_rewards_780=J.rewards_780))
prev["ownwin"] = "whole session (stopped by hand, 795-1026 s)"
T = pd.concat([prev, new], ignore_index=True)
T = T.merge(MAN, on=["cohort", "mouse_key"], how="left", validate="many_to_one")
assert T.group.notna().all()
T["phase"] = T.day.map(C.PHASE_OF_DAY)
T["phase_user"] = T.phase.map(C.PHASE_USER)
T["reward_type"] = T.day.map(C.reward_of)
T["whole_eye"] = T.mouse_key.isin(C.WHOLE_EYE)
assert (T.is_yoked_passive == ((T.group == "Passive") & T.day.between(6, 10))).all(), "P09 flag differs from group/day"

# ------------------------------------------------------------------------------------------------ agent K: 780-s microstructure
S = pd.read_csv(C.K_SESS)
MI = pd.read_csv(C.K_MICRO)
key = S.set_index("sid")[["mouse_key", "day", "cohort"]]


def micro(defn_new, defn_prev, prefix):
    m = MI[(MI.window.astype(str) == "780") & (MI.gap_s == 1.0) &
           (((MI.cohort == "new") & (MI.lick_def == defn_new)) | ((MI.cohort == "prev") & (MI.lick_def == defn_prev)))].copy()
    m["mouse_key"] = m.sid.map(key.mouse_key)
    m["day"] = m.sid.map(key.day).astype(int)
    cols = {"n_licks": f"licks_{prefix}780", "lick_rate_min": f"lpm_{prefix}780", "n_bouts": f"bouts_{prefix}780",
            "bout_starts_min": f"bout_starts_{prefix}780", "within_bout_hz": f"within_bout_hz_{prefix}780",
            "bout_size_mean": f"bout_size_{prefix}780", "n_drops": f"drops_{prefix}780"}
    return m[["cohort", "mouse_key", "day"] + list(cols)].rename(columns=cols)


T = T.merge(micro("FRM", "FRM", ""), on=["cohort", "mouse_key", "day"], how="left", validate="one_to_one")
T = T.merge(micro("SAL", "PY", "exact_"), on=["cohort", "mouse_key", "day"], how="left", validate="one_to_one")
T = T.drop(columns=["drops_exact_780"])
T["rewards_780"] = T.drops_780
T["PR_RL_780"] = np.where(T.task == "PR", T.rewards_780 + 1, np.nan)
for c in [c for c in T.columns if c.startswith(("licks_", "lpm_", "bouts_", "bout_starts_", "within_bout_", "bout_size_"))]:
    T.loc[T.is_yoked_passive, c] = np.nan                                           # P09 (already NaN in K's table)
for c in ("PR_RL", "PR_RL_780", "PR_RL_ownwin", "PR_rewards_whole"):
    T.loc[T.is_yoked_passive, c] = np.nan

# ------------------------------------------------------------------------------------------------ frames: pupil 780 s, camera rate
pup, cam = {}, {}
for coh in ("new", "prev"):
    F = pickle.load(open(C.K_FRAMES[coh], "rb"))
    for (mk, day, sidx), v in F.items():
        if sidx != 1:
            continue
        t = v["t"].astype(float)
        d = v["diam"].astype(float)
        w = (t <= C.WIN) & np.isfinite(d)
        w9 = (t <= 910.0) & np.isfinite(d)
        dt = np.diff(t[np.isfinite(t)])
        pup[(coh, mk, int(day))] = (float(d[w].mean()) if w.any() else np.nan, float(d[w9].mean()) if w9.any() else np.nan,
                                    float(np.nanmax(t)), int(np.sum(np.isfinite(t) & (t <= C.WIN))))
        cam[(coh, mk, int(day))] = float(1 / np.median(dt[dt > 0])) if len(dt) else np.nan
    del F
T["pupil_px_780"] = [pup.get((r.cohort, r.mouse_key, r.day), (np.nan,) * 4)[0] for r in T.itertuples()]
T["_pup910"] = [pup.get((r.cohort, r.mouse_key, r.day), (np.nan,) * 4)[1] for r in T.itertuples()]
T["camera_last_s"] = [pup.get((r.cohort, r.mouse_key, r.day), (np.nan,) * 4)[2] for r in T.itertuples()]
T["frames_le_780"] = [pup.get((r.cohort, r.mouse_key, r.day), (np.nan,) * 4)[3] for r in T.itertuples()]
T["cam_real_hz"] = [cam.get((r.cohort, r.mouse_key, r.day), np.nan) for r in T.itertuples()]
T["cam_mean_hz_780"] = T.frames_le_780 / C.WIN                                     # frames per real second
T.loc[T.whole_eye, ["pupil_px_780", "pupil_px_ownwin", "_pup910"]] = np.nan          # whole eye = eye opening, not pupil
pre = T[T.phase == "Pre"].groupby("mouse_key").pupil_px_780.mean()
T["pupil_pct_pre"] = 100 * (T.pupil_px_780 / T.mouse_key.map(pre) - 1)

# ------------------------------------------------------------------------------------------------ Straub: ONE rule (user 2026-12-03)
# User decision 2026-12-03 (relayed by the coordinator): Straub is compared across days with ONE rule, the day-16 rule =
# Straub time / ALL time of the 5 min (tail on the floor, rearing / grooming and unseen frames = no Straub).
#   new cohort, automatic v9.1: 100 x #frames(state == 1) / #frames of analysis\straub_auto\dayN\*_frames.csv (the
#     routine's auto_straub_pct_all_time; days 16 / 18 have it in straub_dayN.csv, day 9 is recomputed here the same way)
#   new cohort, 9669m black day 9 (hand score = the user's choice of source, 11-23): hand 'a' (Straub) frames that are not
#     vertical-body frames of the v9.1 run (state != -1) / ALL frames (sensitivity: hand % of all frames, automatic all-time)
#   previous cohort: 100 - STRAUB_Pct_Non_moving = the 'a' (Licking-key = Straub) frames / STRAUB_TotalFrames (the 5 min);
#     the previous hand scores used only 2 keys (the other 4 keys 0 frames in all 27 files) = Straub time / ALL time
import glob as _glob
import scipy.io as _sio


def _mouse_of(fname):
    f = fname.lower()
    cage = "9669" if f.startswith("9669") else ("9670" if f.startswith("9670") else None)
    for col in ("green1", "green2", "black", "white"):
        if col in f:
            return f"{cage}_{col}"
    return None


SA = C.PROJECT / "analysis" / "straub_auto"
srows = []
for day in (9, 16, 18):
    R = pd.read_csv(C.PROJECT / "analysis" / "days" / f"day{day}" / f"straub_day{day}.csv")
    R["mouse_key"] = R.cage.str[:4] + "_" + R["mouse"]
    rmap = R.set_index("mouse_key")
    for f in sorted(_glob.glob(str(SA / f"day{day}" / "*_frames.csv"))):
        mk = _mouse_of(Path(f).name)
        stv = pd.read_csv(f, usecols=["state"]).state.to_numpy(dtype=float)
        n_s, n_n = int(np.sum(stv == 1)), int(np.sum(stv == 0))
        rec = dict(mouse_key=mk, day=day, frames_file=Path(f).name, n_frames=len(stv), n_straub=n_s,
                   pct_counted=100 * n_s / (n_s + n_n) if (n_s + n_n) else np.nan, pct_all_time=100 * n_s / len(stv),
                   routine_auto_straub_pct=rmap.loc[mk, "auto_straub_pct"],
                   routine_auto_all_time=rmap.loc[mk, "auto_straub_pct_all_time"] if "auto_straub_pct_all_time" in rmap else np.nan,
                   routine_final=rmap.loc[mk, "straub_final_pct"], routine_source=rmap.loc[mk, "straub_final_source"])
        rec["STRAUB_onerule"] = rec["pct_all_time"]
        rec["onerule_source"] = "automatic v9.1: Straub frames / ALL frames"
        hand = sorted((C.PROJECT / "assays" / f"day{day}" / mk.split("_")[0].replace("9669", "9669m").replace("9670", "9670f") / mk.split("_")[1]).glob("ManualScoringResults*straub*.mat"))
        if hand and str(rec["routine_source"]).startswith("hand"):
            S_ = _sio.loadmat(hand[-1], squeeze_me=True)
            sc = np.asarray(S_["score"]).ravel()
            nf = int(np.asarray(S_.get("numFrames", len(sc))).ravel()[0])
            sc = sc[:nf]
            k = min(len(stv), len(sc))
            rec["hand_pct_all_frames"] = 100 * float(np.mean(sc == 1))
            rec["hand_pct_counting"] = 100 * float(np.mean(sc[:k][stv[:k] != -1] == 1))
            rec["STRAUB_onerule"] = 100 * float(np.mean((sc[:k] == 1) & (stv[:k] != -1)))
            rec["onerule_source"] = ("hand score (user's source for this mouse): 'a' frames outside the v9.1 vertical-body "
                                     "frames / ALL frames")
        srows.append(rec)
SO = pd.DataFrame(srows)
SO.to_csv(OUTD / "straub_one_rule_new_cohort.csv", index=False)
d_cnt = SO[SO.onerule_source.str.startswith("automatic")]
check("new Straub: recomputed S/(S+N) per frames file vs routine auto_straub_pct (file -> mouse mapping)", d_cnt.pct_counted,
      d_cnt.routine_auto_straub_pct, tol=0.051)
check("new Straub: recomputed all-time vs routine auto_straub_pct_all_time (days 16, 18)", SO.pct_all_time,
      SO.routine_auto_all_time, tol=0.051)
hb = SO[SO.onerule_source.str.startswith("hand")]
check("new Straub: hand score over counting frames recomputed vs routine final (9669m black d9)", hb.hand_pct_counting,
      hb.routine_final, tol=0.006)
T = T.merge(SO[["mouse_key", "day", "STRAUB_onerule", "routine_final", "onerule_source"]].assign(cohort="new"),
            on=["cohort", "mouse_key", "day"], how="left")
T["STRAUB_pct_routine_dayrule"] = T.STRAUB_pct.where(T.cohort == "prev", T.routine_final)
T["STRAUB_pct"] = T.STRAUB_pct.where(T.cohort == "prev", T.STRAUB_onerule)
T["STRAUB_def"] = np.where(T.STRAUB_pct.isna(), "",
                           np.where(T.cohort == "prev", "ONE rule = Straub time / ALL time: previous hand score 'a' frames / all frames "
                                    "(= 100 - STRAUB_Pct_Non_moving)", "ONE rule = Straub time / ALL time: " + T.onerule_source.fillna("")))
T = T.drop(columns=["STRAUB_onerule", "routine_final", "onerule_source"])
FS = pd.read_csv(C.FROZEN / "sessions.csv")
FS = FS[(FS.cohort == "current") | (FS.in_previous_analysis == "yes")].copy()
FS["cohort"] = FS.cohort.map({"current": "new", "previous": "prev"})
FS["mouse_key"] = np.where(FS.cohort == "new", FS.mouse.str.replace("m_", "_").str.replace("f_", "_"), FS.mouse)
FS = FS.rename(columns={"session_end_s": "log_session_end_s", "requirement_last": "log_requirement_last",
                        "n_rewards_full": "log_rewards_full"})
T = T.merge(FS[["cohort", "mouse_key", "day", "lockout_s", "start_hour", "hours_since_prev_session", "log_session_end_s",
                "log_requirement_last", "log_rewards_full", "session_id"]],
            on=["cohort", "mouse_key", "day"], how="left", validate="one_to_one")

# ------------------------------------------------------------------------------------------------ protocol columns
PROT = pd.DataFrame([
    dict(cohort="prev", FR_ratios="FR1 / FR3 (days 1-2)", valve_PR_ms=180, valve_FR_ms=100, lockout_PR_s=0.20,
         lockout_FR_note="0.7 s (log meta)", pump_FR_s=0.1, saleae_MHz=10, cam_nominal_fps=40,
         session_end="stopped by hand 13-17 min (795-1026 s)", lick_signal="Lick_TTL read at camera frames",
         note="valve 180 ms measured (179.8; firmware said 200); KB section 9 protocol table"),
    dict(cohort="new", FR_ratios="FR3 / FR5 (days 1-2)", valve_PR_ms=200, valve_FR_ms=200, lockout_PR_s=0.22,
         lockout_FR_note="log meta total_lockout_duration 0.7 s; reward -> lockout end about 1.0 s (pump 0.5 s + 0.5 s)",
         pump_FR_s=0.5, saleae_MHz=20, cam_nominal_fps=60,
         session_end="auto-stop 910 s (day 13 = 1210 s; day 1: two long untimed runs)", lick_signal="Saleae 20 MHz + frame-sampled",
         note="day 3 9670f green1 ran lock-out 0.20 s (FX13: no effect); KB section 9 protocol table")])
T = T.merge(PROT[["cohort", "FR_ratios", "valve_PR_ms", "lockout_PR_s", "pump_FR_s", "saleae_MHz", "cam_nominal_fps"]],
            on="cohort", how="left")

# ------------------------------------------------------------------------------------------------ source checks
P = T[T.cohort == "prev"]
N = T[T.cohort == "new"]
check("prev: frame-sampled licks/min 780 s, K session_micro vs J mouse_day_long_prev", P.lpm_780, P.j_lpm_780)
check("prev: rewards in 780 s, K Injector_TTL onsets vs J log reward commands", P.rewards_780, P.j_rewards_780)
check("prev: PR_RL_780, this table vs J", P.PR_RL_780, P.j_PR_RL_780)
check("prev: pupil mean 780 s, recomputed from K frames_prev.pkl vs J", P.pupil_px_780, P.j_pupil_780, tol=1e-4,
      note="float32 cache vs float64")
check("new: pupil mean 910 s recomputed (t <= 910) vs G pupil_frame (Step 02 session mean, day 13 first 15:10)",
      N._pup910, N.pupil_px_ownwin, tol=0.05, note="same frames, t <= 910 vs the Step 02 table; the 2 differences = day 1 untimed long runs (9670f green1 30.8 min, white 26.4 min: the Step 02 table keeps the whole run); day 1 is in no phase")
check("new: RequirementLast whole session, G vs frozen-build log", N.PR_RL, np.where(N.task == "PR", N.log_requirement_last, np.nan))
check("prev: RequirementLast whole session, J vs frozen-build log", P.PR_RL, np.where(P.task == "PR", P.log_requirement_last, np.nan))
check("new: rewards whole session, G vs frozen-build log", N.rewards_whole, N.log_rewards_full)
# new cohort: frame-sampled drops 780 s vs exact Saleae drops and vs the frozen-build rewards in the first 780 s
R = pd.read_csv(C.FROZEN / "rewards.csv", usecols=["session_id", "cohort", "t_s"])
r780 = R[(R.cohort == "current") & (R.t_s >= 0) & (R.t_s < C.WIN)].groupby("session_id").size()
N2 = N.assign(log_rew780=N.session_id.map(r780).fillna(0))
check("new: rewards in 780 s, frame Injector_TTL onsets (this table) vs frozen-build log rewards t < 780 s",
      N2.rewards_780, N2.log_rew780, tol=0, note="clock: camera vs Saleae/log; a drop within a frame of 780 s can fall either side")
sal = MI[(MI.cohort == "new") & (MI.lick_def == "SAL") & (MI.window.astype(str) == "780") & (MI.gap_s == 1.0)].copy()
sal["mouse_key"] = sal.sid.map(key.mouse_key)
sal["day"] = sal.sid.map(key.day).astype(int)
N3 = N.merge(sal[["mouse_key", "day", "n_drops"]], on=["mouse_key", "day"], how="left")
check("new: rewards in 780 s, frame Injector_TTL onsets vs exact Saleae valve onsets", N3.rewards_780, N3.n_drops, tol=0,
      note="the 1 difference = 9670f white d9: Saleae valve onset 779.99999 s, its frame onset 780.013 s (window edge)")
own = T[(T.task == "PR") & T.PR_RL.notna() & T.PR_rewards_whole.notna()]
exc = own[(own.PR_RL - own.PR_rewards_whole) != 1]
checks.append(dict(check="PR sessions with RequirementLast != rewards + 1 (whole session)", n_both=len(own), n_disagree=len(exc),
                   max_abs_diff=float((own.PR_RL - own.PR_rewards_whole - 1).abs().max()), tolerance=0,
                   note="; ".join(f"{r.cohort} {r.mouse_key} d{r.day} RL {r.PR_RL:g} rewards {r.PR_rewards_whole:g}" for r in exc.itertuples())))
low = T[T.camera_last_s < C.WIN]
checks.append(dict(check="sessions whose camera time ends before 780 s", n_both=int(T.camera_last_s.notna().sum()),
                   n_disagree=len(low), max_abs_diff=np.nan, tolerance=np.nan,
                   note="; ".join(f"{r.cohort} {r.mouse_key} d{r.day} last frame {r.camera_last_s:.1f} s" for r in low.itertuples())))
for coh in ("prev", "new"):
    z = T[(T.cohort == coh) & T.cam_real_hz.notna()]
    checks.append(dict(check=f"{coh}: real camera rate (1 / median CamTime_rel_s step), Hz", n_both=len(z), n_disagree=0,
                       max_abs_diff=np.nan, tolerance=np.nan,
                       note=f"median {z.cam_real_hz.median():.3f}, range {z.cam_real_hz.min():.3f} .. {z.cam_real_hz.max():.3f}; "
                            f"mean rate (frames / 780 s) median {z.cam_mean_hz_780.median():.3f}, range {z.cam_mean_hz_780.min():.3f} .. {z.cam_mean_hz_780.max():.3f}; "
                            f"nominal video fps {40 if coh == 'prev' else 60} (PupilTimestamp_s = frame / nominal, not used here)"))
leak = T[T.is_yoked_passive & T[["lpm_780", "bout_starts_780", "PR_RL", "PR_RL_780"]].notna().any(axis=1)]
checks.append(dict(check="P09: Passive days 6-10 rows with a lick or PR value", n_both=int(T.is_yoked_passive.sum()),
                   n_disagree=len(leak), max_abs_diff=np.nan, tolerance=0, note="must be 0"))
we = T[T.whole_eye & T[["pupil_px_780", "pupil_pct_pre"]].notna().any(axis=1)]
checks.append(dict(check="whole-eye mice with a pupil value", n_both=int(T.whole_eye.sum()), n_disagree=len(we),
                   max_abs_diff=np.nan, tolerance=0, note="must be 0"))
CK = pd.DataFrame(checks)
CK.to_csv(OUTD / "source_checks_P07.csv", index=False)

# ------------------------------------------------------------------------------------------------ write
order = ["cohort", "mouse_key", "cage", "sex", "group", "pair", "family_active", "day", "phase", "phase_user", "reward_type",
         "task", "is_yoked_passive", "whole_eye", "session_id",
         "PR_RL", "PR_RL_780", "PR_rewards_whole", "rewards_whole", "rewards_780",
         "licks_780", "lpm_780", "bouts_780", "bout_starts_780", "within_bout_hz_780", "bout_size_780",
         "licks_exact_780", "lpm_exact_780", "bout_starts_exact_780", "within_bout_hz_exact_780",
         "pupil_px_780", "pupil_pct_pre", "pupil_grade",
         "TI_s", "TST_pct", "TST_source", "HOT_pct", "STRAUB_pct", "STRAUB_def", "STRAUB_pct_routine_dayrule",
         "ownwin", "PR_RL_ownwin", "rewards_ownwin", "lpm_frame_ownwin", "lpm_exact_ownwin", "pupil_px_ownwin",
         "session_s", "camera_last_s", "frames_le_780", "cam_real_hz", "cam_mean_hz_780", "lockout_s", "start_hour", "hours_since_prev_session",
         "FR_ratios", "valve_PR_ms", "lockout_PR_s", "pump_FR_s", "saleae_MHz", "cam_nominal_fps"]
OUTT = T[order].sort_values(["cohort", "mouse_key", "day"], ascending=[False, True, True]).reset_index(drop=True)
OUTT.to_csv(OUTD / "combined_mouse_day.csv", index=False)
PROT.to_csv(OUTD / "protocol_by_cohort.csv", index=False)
DICT = [
    ("cohort", "prev = Dec-2025 (0910/0911/6099/6100, 14 mice), new = Nov-2026 (9669m/9670f, 8 mice)"),
    ("pair", "yoke family / pair, cohort-prefixed (prev_fam1..6 = Eli PairID; new_<manifest pair_id>); random effect"),
    ("family_active", "the Active mouse of the yoke family (previous families 1 and 4 have 2 Passive mice)"),
    ("phase", "Pre 3-5, During 6-10, Post 11-13 (Equal Access), Withdrawal 14-16, Re-exposure 17-18; days 1-2 none"),
    ("is_yoked_passive", "P09: Passive group days 6-10 (intraoral replay) -> every lick / PR value NaN"),
    ("PR_RL", "RequirementLast, whole session (user definition; new day 13 = 20 min; previous hand-stopped 795-1026 s)"),
    ("PR_RL_780", "rewards in the first 780 s + 1 (PR sessions) = the between-cohort PR"),
    ("rewards_780", "Injector_TTL frame onsets in the first 780 s camera time (previous: = log rewards 243/243)"),
    ("licks_780 / lpm_780", "frame-sampled Lick_TTL onsets (LD-FS, previous published definition), first 780 s; / 13 min"),
    ("bouts_780 / bout_starts_780", "bouts of LD-FS licks (new bout after an inter-lick gap >= 1 s; agent K), count / per min"),
    ("within_bout_hz_780 / bout_size_780", "median (n-1)/duration over bouts with >= 3 licks; mean licks per bout (LD-FS)"),
    ("*_exact_780", "exact licks: new = Saleae 20 MHz onsets, previous = Python-logged licks (LD-PY) on the camera clock"),
    ("pupil_px_780", "mean Diameter_px of finite frames with CamTime_rel_s <= 780 s; whole-eye mice NaN"),
    ("pupil_pct_pre", "100 x (pupil_px_780 / the mouse's mean Pre (days 3-5) value - 1): the pooled pupil measure"),
    ("pupil_grade", "new: routine grade (ok / noisy / check / whole_eye); previous: out-frame rule (>= 10 % = noisy (rule))"),
    ("TI_s / TST_pct / HOT_pct", "tail immersion latency (s); TST / hot plate % non-moving (days 5/10/13/16/18)"),
    ("TST_source", "new: automatic TST model, day 16 Claude per-second score (user rule); previous: hand score"),
    ("STRAUB_pct / STRAUB_def", "Straub % under the ONE rule of the user (2026-12-03) = Straub time / ALL time of the 5 min (tail on the floor, rearing / grooming, unseen = no Straub); new: automatic v9.1 frames (9669m black d9: hand score outside vertical frames), previous: hand score; scorers and angle criteria still differ (previous hand > 30 deg, new automatic > 25 deg from the body line)"),
    ("STRAUB_pct_routine_dayrule", "the value under the earlier per-day rules (new routine straub_final_pct: d9 / d18 = % of counted frames, d16 = all time; previous unchanged) - reference only"),
    ("ownwin / *_ownwin", "each cohort's own analysis window (new first 910 s; previous whole session), shown beside"),
    ("cam_real_hz", "1 / median CamTime_rel_s step (modal real camera rate)"),
    ("cam_mean_hz_780", "frames with CamTime_rel_s <= 780 s / 780 s (mean real rate; lower than the modal rate when frame intervals are irregular)"),
    ("lockout_s / start_hour / hours_since_prev_session", "from the frozen event build (I13_preregistered\\data\\sessions.csv)"),
    ("FR_ratios .. cam_nominal_fps", "protocol settings: constant within each cohort (aliased with cohort; not separable)")]
pd.DataFrame(DICT, columns=["column", "meaning"]).to_csv(OUTD / "column_dictionary.csv", index=False)

# ------------------------------------------------------------------------------------------------ figure: day medians
meas = [("PR_RL_780", "PR (rewards in 780 s + 1)"), ("PR_RL", "PR = RequirementLast, whole session"),
        ("lpm_780", "licks / min (frame-sampled, 780 s)"), ("bout_starts_780", "bout starts / min (780 s)"),
        ("pupil_pct_pre", "pupil, % of own Pre (780 s)"), ("TI_s", "tail immersion latency (s)"),
        ("TST_pct", "TST % non-moving"), ("HOT_pct", "hot plate % non-moving")]
fig, axes = plt.subplots(2, 4, figsize=(20, 8.5), dpi=130)
for ax, (col, lab) in zip(axes.ravel(), meas):
    for coh, ls in (("prev", "-"), ("new", "--")):
        for g in ("Active", "Passive"):
            z = OUTT[(OUTT.cohort == coh) & (OUTT.group == g) & OUTT.day.between(3, 18)]
            md = z.groupby("day")[col].median()
            if md.notna().sum() == 0:
                continue
            ax.plot(md.index, md.values, ls=ls, marker=C.CMARK[coh], ms=4, color=C.COL[g], lw=1.6,
                    label=f"{g} {coh} (n {z.mouse_key.nunique()})")
    for x in (5.5, 10.5, 13.5, 16.5):
        ax.axvline(x, color="#CCCCCC", lw=0.8)
    ax.set_title(lab, fontsize=10)
    ax.set_xlabel("day")
    ax.set_xticks(range(3, 19, 2))
axes[0, 0].legend(fontsize=7, frameon=False)
fig.suptitle("P07 combined mouse-day table: group medians per day, previous (solid, circles) vs new (dashed, squares); "
             "Passive days 6-10 lick / PR = NaN (P09); pupil without the 2 whole-eye mice", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUTD / "P07_overview.png", facecolor="white")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ README
n_rows = OUTT.groupby("cohort").size().to_dict()
lines = [
    "agent M, 2026-12-02. 코드 `tools\\posthoc\\port_py\\M\\m01_table.py` (Python `tools\\.venv_mrpe`). 탐색 분석의 입력 표.",
    "",
    "## 무엇",
    f"- `combined_mouse_day.csv`: 두 코호트의 쥐 x 날 표 ({len(OUTT)} 줄 = 이전 {n_rows.get('prev')} (14마리, 0911 은 2일 없음, 6099_white 는 13일까지) + "
    f"새 {n_rows.get('new')} (8마리 x 18일)). 열 설명 `column_dictionary.csv`, protocol `protocol_by_cohort.csv`, 자료 대조 `source_checks_P07.csv`.",
    "- **harmonize_longitudinal.py 를 쓰지 않은 이유**: 그 스크립트는 frame 단위 Step 02 표 두 개 (3.9 + 1.4 GB) 를 한 파일로 붙입니다. 여기 분석은 "
    "모두 쥐 x 날 값만 쓰고, 각 agent 가 저장한 표 (G, J, K 의 780 s 값과 frame cache) 가 그 값을 이미 가집니다 → 더 가벼운 쥐-날 표를 만들었습니다 "
    "(daily routine 단계는 다시 돌리지 않음). 중복 세션 규칙은 같음 (이전 6099_white 3일 x3, 0911_orange 7일 x2 → 첫 사본).",
    "- 코호트 사이 창 = 처음 780 s (CamTime_rel_s = 실제 초, 두 코호트 모두). PupilTimestamp_s (= frame / nominal fps: 이전 40, 새 60) 는 쓰지 않음.",
    "  각 코호트 자기 창 값 (`*_ownwin`: 새 910 s, 이전 세션 전체) 과 PR 세션 전체 (`PR_RL`) 를 옆에 둠.",
    "- protocol 차이 (FR, 밸브, lock-out, pump, Saleae, 카메라 nominal fps) 는 코호트 안에서 상수 → cohort 항과 같음 (따로 추정 불가).",
    "- **Straub (사용자 결정 2026-12-03)**: `STRAUB_pct` = ONE rule = Straub 시간 / 5분 전체 (꼬리 바닥, rearing / grooming, 안 보임 = no Straub). "
    "새 = 자동 v9.1 per-frame (`straub_one_rule_new_cohort.csv`; 9669m black 9일 = 손 채점에서 v9.1 vertical frame 을 뺀 'a' frame / 전체 = 77.8 %), "
    "이전 = 손 채점 'a' frame / 전체 (key 2개만 씀). 전 규칙 값 = `STRAUB_pct_routine_dayrule`.",
    "",
    "## 자료 대조 (`source_checks_P07.csv`)",
]
for r in CK.itertuples():
    lines.append(f"- {r.check}: n {r.n_both}, 다름 {r.n_disagree}" + (f", 최대 차 {r.max_abs_diff:.4g}" if np.isfinite(r.max_abs_diff) else "")
                 + (f" — {r.note}" if isinstance(r.note, str) and r.note else ""))
lines += ["", "## 그림", "- `P07_overview.png`: 날마다 그룹 중앙값, 이전 (실선) vs 새 (점선).", "",
          f"실행 {time.time() - T0:.0f} s."]
C.write_readme(OUTD, "P07 / C01 — 두 코호트 합친 쥐 x 날 표 (22마리)", lines)
C.runs_line(1, "P07_table", "m01_table.py", "G mouse_day_long; J mouse_day_long_prev; K session_micro + frame caches; frozen build",
            (time.time() - T0) / 60, f"ok ({len(OUTT)} rows; checks: {int((CK.n_disagree > 0).sum())} with differences, see csv)",
            r"analysis\posthoc\20261201\COMBINED\P07\combined_mouse_day.csv (+ column_dictionary, protocol_by_cohort, source_checks_P07, P07_overview.png)",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m01_table.py")
print(CK.to_string())
print(f"rows {len(OUTT)}; {time.time() - T0:.1f} s")
