# PORT 2026-12-02 (agent J): NEW script (not a copy). Builds the previous cohort's input tables for the new methods.
r"""j_prep.py - previous-cohort (Dec 2025, 14 mice) tables for agent J's runs of E1-E7, FX01, D01-D05 and D07.

Reads only (never writes there): the frame table ALL_mice_longitudinal.csv (one streamed pass; Step 02 run_009 = the
previous pipeline's own table), session_summary_from_ALL_mice_longitudinal.csv, the frozen event build of the logs
(I13_preregistered\data, cohort == previous: Python-logged licks with the valid flag, reward commands, trial starts,
session starts / ends), prev_cohort_mouse_day_table.csv (PR, assays, pupil), prev_cohort_pairs.csv.

Writes:
  scratch  J_cache\prev_frames_session1.pkl  per session (session_idx 1): Frame, CamTime_rel_s, Diameter_px, CenterX_px,
           CenterY_px, UsedScoreFallback, Lick_TTL, Injector_TTL (+ session constants). A cache, rebuilt in ~1 min.
  data\    frame_session_summary.csv, master_prev.csv (one row per session, the new cohort's master_day_level
           columns), licks_py_prev.csv / rewards_py_prev.csv (log events, P09 applied), licks_fs_prev.csv /
           rewards_fs_prev.csv (frame-sampled onsets), mouse_day_long_prev.csv (FX01 / D07 input), source_checks.csv
Rules: window = first 780 s (13 min) where the new cohort uses 910 s; PR = RequirementLast of the whole session;
P09 = PASSIVE task sessions (Passive group days 6-10) give no lick value (lick line locked out; their 'observed_lick'
log lines are contacts / nothing and are dropped); delivered drops of those sessions are kept as 'delivered'.
Lick definitions (named in every output): LD-PY = Python-logged licks (main event definition of the frozen build for
this cohort; on the two Saleae-checked days 6 and 13 they equal the Saleae licks), LD-FS = frame-sampled Lick_TTL
0->1 onsets of the frame table (the previous cohort's published primary).
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import ctypes
import pickle
import sys
import time

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)   # idle priority
except Exception:  # noqa: BLE001
    pass

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prev_paths as PP  # noqa: E402

BOUT_WITHIN_IEI, BOUT_GAP_IEI = 0.25, 0.5           # quick_analysis.py (new cohort master_day_level bout columns)
JUMP_POS, JUMP_SIZE, WIN_ROLL = 0.5, 0.30, 61         # pupil_check_examples.py out-frame rules (held / jump / odd)
ODD_HI, ODD_LO = 1.5, 0.5
COLS = ["mouse_key", "day_index", "session_idx", "Session_Paradigm", "isPassive", "RequirementLast",
        "Immersion_Latency_s", "Frame", "CamTime_rel_s", "Diameter_px", "CenterX_px", "CenterY_px", "UsedScoreFallback",
        "Lick_TTL", "Injector_TTL", "Trial",
        "TST_Pct_Non_moving", "HOT_Pct_Non_moving", "HOT_Pct_Licking", "HOT_Pct_Rearing", "HOT_Pct_Flinching",
        "HOT_Pct_HindlimbLicking", "HOT_Pct_Jump", "HOT_TotalFrames", "STRAUB_Pct_Non_moving"]
CONST = ["Session_Paradigm", "isPassive", "RequirementLast", "Immersion_Latency_s", "TST_Pct_Non_moving",
         "HOT_Pct_Non_moving", "HOT_Pct_Licking", "HOT_Pct_Rearing", "HOT_Pct_Flinching", "HOT_Pct_HindlimbLicking",
         "HOT_Pct_Jump", "HOT_TotalFrames", "STRAUB_Pct_Non_moving"]


# ------------------------------------------------------------------------------------------------ frame pass
def build_frame_cache():
    t0 = time.time()
    parts, const = {}, {}
    n = 0
    for ch in pd.read_csv(PP.FRAME_CSV, usecols=COLS, chunksize=1_000_000, low_memory=False):
        n += len(ch)
        ch = ch[(ch.day_index >= 1) & (ch.session_idx == 1)]
        for key, g in ch.groupby(["mouse_key", "day_index", "session_idx"], sort=False):
            key = (str(key[0]), int(key[1]), int(key[2]))
            if key not in const:
                const[key] = {c: g[c].iloc[0] for c in CONST}
            parts.setdefault(key, []).append(np.column_stack([
                g.Frame.to_numpy(float), g.CamTime_rel_s.to_numpy(float), g.Diameter_px.to_numpy(float),
                g.CenterX_px.to_numpy(float), g.CenterY_px.to_numpy(float), g.UsedScoreFallback.to_numpy(float),
                g.Lick_TTL.to_numpy(float), g.Injector_TTL.to_numpy(float), g.Trial.to_numpy(float)]))
        print(f"  {time.time() - t0:6.1f} s rows {n:,} sessions {len(const)}", flush=True)
    cache = {}
    for key, ps in parts.items():
        a = np.concatenate(ps)
        a = a[np.argsort(a[:, 0], kind="stable")]
        cache[key] = dict(const[key], frame=a[:, 0].astype(np.int32), t=a[:, 1], d=a[:, 2].astype(np.float32),
                          cx=a[:, 3].astype(np.float32), cy=a[:, 4].astype(np.float32), fb=a[:, 5].astype(np.float32),
                          lick=np.nan_to_num(a[:, 6], nan=0.0).astype(np.int8),
                          inj=np.nan_to_num(a[:, 7], nan=0.0).astype(np.int8), trial=a[:, 8].astype(np.float32),
                          n_nan_lick_ttl=int(np.isnan(a[:, 6]).sum()), n_nan_inj_ttl=int(np.isnan(a[:, 7]).sum()))
    PP.SCRATCH.mkdir(parents=True, exist_ok=True)
    with open(PP.FRAME_CACHE, "wb") as f:
        pickle.dump(dict(rows_read=n, sessions=cache), f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"frame cache: {len(cache)} sessions, {n:,} rows read, {time.time() - t0:.1f} s -> {PP.FRAME_CACHE}")
    return cache


def load_frame_cache():
    if not PP.FRAME_CACHE.exists():
        return build_frame_cache()
    with open(PP.FRAME_CACHE, "rb") as f:
        return pickle.load(f)["sessions"]


def onsets_by_frame(frame: np.ndarray, ttl: np.ndarray) -> np.ndarray:
    """extract_events.py rule: among TTL-high frames, an onset is one whose Frame number is not previous + 1.
    Returns row indices."""
    hi = np.flatnonzero(ttl == 1)
    if not len(hi):
        return hi
    fr = frame[hi]
    return hi[np.r_[True, np.diff(fr) > 1]]


def rolling_median(x, w, min_periods=None):
    mp = max(5, w // 6) if min_periods is None else min_periods
    return pd.Series(x).rolling(w, center=True, min_periods=mp).median().to_numpy()


def out_frames(d, cx, cy):
    """pupil_check_examples.pupil_session rules on the previous trace (Diameter_px is both the raw and the table
    diameter): held = same value as the frame before or not finite; jump = centre > 0.5 median diameter or size
    > 30 % from a 61-frame rolling median; odd = < 0.5 or > 1.5 x the session median."""
    d = np.asarray(d, float)
    held = np.r_[False, d[1:] == d[:-1]] | ~np.isfinite(d)
    med = float(np.nanmedian(d)) if np.isfinite(d).any() else np.nan
    mx = rolling_median(np.where(held, np.nan, cx), WIN_ROLL)
    my = rolling_median(np.where(held, np.nan, cy), WIN_ROLL)
    md = rolling_median(np.where(held, np.nan, d), WIN_ROLL)
    with np.errstate(invalid="ignore", divide="ignore"):
        jump = ~held & ((np.hypot(cx - mx, cy - my) > JUMP_POS * med) | (np.abs(d / md - 1) > JUMP_SIZE))
        odd = ~held & ~jump & ((d > ODD_HI * med) | (d < ODD_LO * med))
    return held, jump, odd


def frame_summaries(cache):
    rows, Lfs, Rfs = [], [], []
    for (m, day, s), v in cache.items():
        t, fr = v["t"], v["frame"]
        lo = onsets_by_frame(fr, v["lick"])
        io = onsets_by_frame(fr, v["inj"])
        w = t <= PP.WIN_S
        held, jump, odd = out_frames(v["d"], v["cx"], v["cy"])
        d = v["d"].astype(float)
        ok = np.isfinite(d)
        dw = d[w & ok]
        # quick_analysis pupil_reward_response_pct on the camera clock (Injector_TTL onsets), first 780 s
        resp = []
        tt = t[ok]
        dd = d[ok]
        for r in t[io][t[io] < PP.WIN_S - 3]:
            base = dd[(tt >= r - 1) & (tt < r)]
            post = dd[(tt >= r + 0.5) & (tt < r + 2.5)]
            if len(base) > 5 and len(post) > 5 and np.mean(base) > 0:
                resp.append((np.mean(post) - np.mean(base)) / np.mean(base) * 100)
        dt_ = np.diff(t)
        rows.append(dict(
            mouse=m, day=day, session_idx=s, paradigm=v["Session_Paradigm"], isPassive=int(v["isPassive"]),
            RequirementLast_table=float(v["RequirementLast"]), n_frames=len(t), t_first=float(t[0]), t_last=float(t[-1]),
            cam_hz=float(1 / np.median(dt_[dt_ > 0])) if len(dt_) else np.nan,
            frames_le780=int(w.sum()), covers_780=bool(t[-1] >= PP.WIN_S),
            lick_on_fs_whole=len(lo), lick_on_fs_780=int((t[lo] <= PP.WIN_S).sum()),
            inj_on_fs_whole=len(io), inj_on_fs_780=int((t[io] <= PP.WIN_S).sum()),
            pupil_mean_whole=float(np.nanmean(d)) if ok.any() else np.nan,
            pupil_median_whole=float(np.nanmedian(d)) if ok.any() else np.nan,
            pupil_mean_780=float(dw.mean()) if len(dw) else np.nan,
            pupil_median_780=float(np.median(dw)) if len(dw) else np.nan,
            pupil_finite_pct_780=100 * float(np.mean(ok[w])) if w.any() else np.nan,
            pupil_out_pct_780=100 * float(np.mean((held | jump | odd)[w])) if w.any() else np.nan,
            pupil_held_pct_780=100 * float(np.mean(held[w])) if w.any() else np.nan,
            pupil_jump_pct_780=100 * float(np.mean(jump[w])) if w.any() else np.nan,
            pupil_odd_pct_780=100 * float(np.mean(odd[w])) if w.any() else np.nan,
            fallback_pct_780=100 * float(np.nanmean(v["fb"][w])) if w.any() else np.nan,
            pupil_reward_response_pct_780=float(np.mean(resp)) if resp else np.nan, pupil_rewards_used_780=len(resp),
            n_nan_lick_ttl=v.get("n_nan_lick_ttl", np.nan), n_nan_inj_ttl=v.get("n_nan_inj_ttl", np.nan),
            TI_table=float(v["Immersion_Latency_s"]) if pd.notna(v["Immersion_Latency_s"]) else np.nan,
            **{c: float(v[c]) if pd.notna(v[c]) else np.nan for c in CONST if c.startswith(("TST_", "HOT_", "STRAUB_"))}))
        Lfs.append(pd.DataFrame(dict(mouse=m, day=day, t_s=t[lo], frame_idx=lo, frame=fr[lo])))
        Rfs.append(pd.DataFrame(dict(mouse=m, day=day, t_s=t[io], frame_idx=io, frame=fr[io])))
    return pd.DataFrame(rows).sort_values(["day", "mouse"]), pd.concat(Lfs, ignore_index=True), pd.concat(Rfs, ignore_index=True)


# ------------------------------------------------------------------------------------------------ log events
def lick_bouts(on: np.ndarray, dur_s: float):
    """quick_analysis.lick_bouts (port of compute_session_features_full, MATLAB step04_lick), unchanged."""
    out = dict(bout_count=0, bouts_per_min=np.nan, mean_licks_per_bout=np.nan,
               within_bout_ili_ms=np.nan, between_bout_gap_s=np.nan, burst_fraction=np.nan,
               duty_cycle=np.nan)
    if len(on) < 2:
        return out
    iei = np.diff(on)
    gap = np.r_[np.inf, iei]
    in_bout, bc, c, lick_in_bout = False, 0, 0, 0
    wb, bb = [], []
    for k in range(1, len(gap)):
        g = gap[k]
        if not in_bout and g < BOUT_WITHIN_IEI:
            in_bout, bc, c = True, bc + 1, 1
            wb.append(g)
        elif in_bout:
            if g < BOUT_WITHIN_IEI:
                c += 1
                wb.append(g)
            elif g >= BOUT_GAP_IEI:
                in_bout = False
                bb.append(g)
        if not in_bout and c > 0:
            lick_in_bout += c + 1
            c = 0
    mins = max(dur_s / 60, 1e-9)
    out.update(bout_count=bc, bouts_per_min=bc / mins,
               mean_licks_per_bout=lick_in_bout / max(bc, 1) if bc else np.nan,
               within_bout_ili_ms=float(np.median(wb)) * 1000 if wb else np.nan,
               between_bout_gap_s=float(np.median(bb)) if bb else np.nan,
               burst_fraction=float(np.mean(iei < BOUT_WITHIN_IEI)),
               duty_cycle=float(np.sum(wb)) / max(dur_s, 1e-9))
    return out


def main():
    t0 = time.time()
    PP.DATA.mkdir(parents=True, exist_ok=True)
    man = PP.manifest()
    man.to_csv(PP.DATA / "prev_manifest.csv", index=False)
    grp = dict(zip(man.mouse_key, man.group))
    print("frame pass ...", flush=True)
    cache = load_frame_cache() if "--rebuild" not in sys.argv else build_frame_cache()
    FS, Lfs, Rfs = frame_summaries(cache)
    FS.to_csv(PP.DATA / "frame_session_summary.csv", index=False)

    # ---- log events of the frozen build (previous cohort)
    S = pd.read_csv(PP.I13 / "sessions.csv")
    S = S[S.cohort == "previous"].copy()
    L = pd.read_csv(PP.I13 / "licks.csv", usecols=["session_id", "cohort", "t_s", "source", "is_contact", "counted",
                                                   "trial", "def_py"])
    L = L[L.cohort == "previous"].copy()
    R = pd.read_csv(PP.I13 / "rewards.csv")
    R = R[R.cohort == "previous"].copy()
    key = S.set_index("session_id")[["mouse", "day", "task", "task_detail", "group"]]
    for D_ in (L, R):
        D_["mouse"] = D_.session_id.map(key.mouse)
        D_["day"] = D_.session_id.map(key.day).astype(int)
        D_["task"] = D_.session_id.map(key.task_detail)
    n_contacts = int(L.is_contact.astype(bool).sum())
    Lpy = L[~L.is_contact.astype(bool) & L.def_py.astype(bool)].copy()         # P09: replay contacts dropped
    assert not (Lpy.task == "PASSIVE").any()
    Lpy = Lpy.rename(columns={"session_id": "session"})[["mouse", "day", "session", "task", "t_s", "counted", "trial"]]
    Lpy.to_csv(PP.DATA / "licks_py_prev.csv", index=False)
    Rpy = R.rename(columns={"session_id": "session"})[["mouse", "day", "session", "task", "t_s", "trial", "req",
                                                        "t_trial_start_s", "time_to_reward_s", "kind"]]
    Rpy.to_csv(PP.DATA / "rewards_py_prev.csv", index=False)
    # frame-sampled events (P09 on licks too)
    FSkey = FS.set_index(["mouse", "day"])
    sid = {(r.mouse, int(r.day)): r.session_id for r in S.itertuples()}
    tk = {(r.mouse, int(r.day)): r.task_detail for r in S.itertuples()}
    for D_ in (Lfs, Rfs):
        D_["session"] = [sid.get((m, int(d)), "") for m, d in zip(D_.mouse, D_.day)]
        D_["task"] = [tk.get((m, int(d)), "") for m, d in zip(D_.mouse, D_.day)]
    n_fs_contacts = int((Lfs.task == "PASSIVE").sum())
    Lfs = Lfs[Lfs.task != "PASSIVE"].copy()
    Lfs.to_csv(PP.DATA / "licks_fs_prev.csv", index=False)
    Rfs.to_csv(PP.DATA / "rewards_fs_prev.csv", index=False)

    # ---- master_prev: one row per session (the new cohort's master_day_level columns, first 780 s)
    rows = []
    for s in S.sort_values(["day", "mouse"]).itertuples():
        lk = Lpy[Lpy.session == s.session_id]
        on = np.sort(lk[(lk.t_s >= 0) & (lk.t_s < PP.WIN_S)].t_s.to_numpy(float))
        rw = R[(R.session_id == s.session_id)]
        rw_w = rw[(rw.t_s >= 0) & (rw.t_s < PP.WIN_S)]
        own = s.task != "PASSIVE"
        dur = PP.WIN_S
        ili = np.diff(on)
        r = dict(day=int(s.day), mouse=s.mouse, session=s.session_id, task=s.task_detail, group=s.group, cage=s.cage,
                 sex=s.sex, phase=PP.phase_of(s.day), reward=PP.reward_of(s.day), start_time=s.start_time,
                 start_hour=s.start_hour, session_end_s=s.session_end_s, in_previous_analysis=s.in_previous_analysis,
                 rewards=len(rw_w), rewards_full=len(rw), rewards_per_min=len(rw_w) / (dur / 60),
                 pr_final_req=float(s.requirement_last) if s.task == "PR" else np.nan,
                 licks=len(on) if own else np.nan, licks_per_min=len(on) / (dur / 60) if own else np.nan,
                 licks_valid=int((lk[(lk.t_s >= 0) & (lk.t_s < PP.WIN_S)].counted == 1).sum()) if own else np.nan,
                 licks_lockout=int((lk[(lk.t_s >= 0) & (lk.t_s < PP.WIN_S)].counted == 0).sum()) if own else np.nan,
                 licks_full=len(lk) if own else np.nan,
                 first_lick_s=float(on[0]) if (own and len(on)) else np.nan,
                 ili_median_ms=float(np.median(ili)) * 1000 if (own and len(ili)) else np.nan,
                 licks_per_reward=(len(on) / len(rw_w)) if (own and len(rw_w)) else np.nan)
        b = lick_bouts(on, dur) if own else {k: np.nan for k in lick_bouts(np.zeros(0), dur)}
        r.update(b)
        r["lick_rate_in_bout_hz"] = 1000.0 / r["within_bout_ili_ms"] if np.isfinite(r["within_bout_ili_ms"]) else np.nan
        # time to reward: trial start -> reward command, trials starting in the window (own sessions only)
        ttr = rw_w[(rw_w.t_trial_start_s < PP.WIN_S) & rw_w.time_to_reward_s.notna()].time_to_reward_s.to_numpy(float)
        r["time_to_reward_median_s"] = float(np.median(ttr)) if (own and len(ttr)) else np.nan
        r["pr_last_reward_min"] = float(rw.t_s.max()) / 60 if (s.task == "PR" and len(rw)) else np.nan
        f = FSkey.loc[(s.mouse, int(s.day))] if (s.mouse, int(s.day)) in FSkey.index else None
        r["in_frame_table"] = f is not None
        for c in ("pupil_median_780", "pupil_mean_780", "pupil_mean_whole", "pupil_reward_response_pct_780",
                  "pupil_out_pct_780", "cam_hz", "lick_on_fs_780", "lick_on_fs_whole", "inj_on_fs_780",
                  "inj_on_fs_whole", "t_last"):
            r[c] = float(f[c]) if f is not None else np.nan
        if not own:
            r["lick_on_fs_780"] = r["lick_on_fs_whole"] = np.nan            # P09
        r["pupil_median_px"] = r["pupil_median_780"]
        r["pupil_reward_response_pct"] = r["pupil_reward_response_pct_780"]
        r["pupil_grade"] = "-"
        r["licks_per_min_fs_780"] = r["lick_on_fs_780"] / (PP.WIN_S / 60) if own else np.nan
        rows.append(r)
    M = pd.DataFrame(rows)
    M.to_csv(PP.DATA / "master_prev.csv", index=False)

    # ---- mouse_day_long_prev (FX01 / D07): previous-cohort analogue of FXD\data\mouse_day_long.csv
    T = pd.read_csv(PP.PREV_TABLE)
    T = T.rename(columns={"mouse_key": "mouse", "day_index": "day"})
    SS = pd.read_csv(PP.SESSION_SUMMARY)
    SS = SS[SS.session_idx == 1].rename(columns={"mouse_key": "mouse", "day_index": "day"})
    X = M.merge(T[["mouse", "day", "RequirementLast", "rew_n", "minutes", "pupil_mean_px", "Immersion_Latency_s",
                   "TST_Pct_Non_moving", "HOT_Pct_Non_moving", "STRAUB_Pct_Non_moving", "is_passive_session"]],
                on=["mouse", "day"], how="left")
    X = X.merge(SS[["mouse", "day", "lick_on", "inj_on", "session_min_camera", "licks_per_min_old"]],
                on=["mouse", "day"], how="left")
    X["family"] = X.mouse.map(dict(zip(man.mouse_key, man.family)))
    X["pair_id"] = X.mouse.map(dict(zip(man.mouse_key, man.pair_id)))
    X["phase_fx"] = X.day.map({**{d: "Pre" for d in (3, 4, 5)}, **{d: "During" for d in range(6, 11)},
                               **{d: "Post" for d in (11, 12, 13)}, **{d: "Withdrawal" for d in (14, 15, 16)},
                               17: "Re-exposure", 18: "Re-exposure"})
    X["is_yoked_passive"] = (X.group == "Passive") & X.day.between(6, 10)
    pr = X.task == "PR"
    X["PR_RL"] = np.where(pr, X.pr_final_req, np.nan)
    X["PR_RL_780"] = np.where(pr, X.rewards + 1, np.nan)
    X["PR_rewards"] = np.where(pr, X.rewards_full, np.nan)
    X["PR_rewards_780"] = np.where(pr, X.rewards, np.nan)
    X["rewards_whole"] = X.rewards_full
    X["rewards_780"] = X.rewards
    X["lpm_frame"] = X.licks_per_min_fs_780                                   # PRIMARY (LD-FS, first 780 s)
    X["lpm_frame_whole"] = np.where(~X.is_yoked_passive, X.lick_on / X.session_min_camera, np.nan)
    X["lpm_py_780"] = X.licks_per_min
    X["pupil_frame"] = X.pupil_mean_780                                       # PRIMARY (frame mean, first 780 s)
    X["pupil_frame_whole"] = X.pupil_mean_px
    X["TI_s"] = X.Immersion_Latency_s
    X["TST_pct"] = X.TST_Pct_Non_moving
    X["HOT_pct"] = X.HOT_Pct_Non_moving
    X["STRAUB_pct_tail"] = 100 - X.STRAUB_Pct_Non_moving                     # Nov deck N16 definition
    for c in ("PR_RL", "PR_RL_780", "PR_rewards", "PR_rewards_780", "lpm_frame", "lpm_frame_whole", "lpm_py_780"):
        X.loc[X.is_yoked_passive, c] = np.nan                                 # P09 (PR of a replay = none)
    X = X.rename(columns={"mouse": "mouse_key"})
    X.to_csv(PP.DATA / "mouse_day_long_prev.csv", index=False)

    # ---- source checks (report disagreements with numbers; never pick silently)
    chk = []

    def add(name, a, b, note=""):
        a = pd.Series(np.asarray(a, dtype=float))          # positional (an ndarray from np.where has no index)
        b = pd.Series(np.asarray(b, dtype=float))
        ok = a.notna() & b.notna()
        dif = (a[ok] - b[ok]).abs()
        chk.append(dict(check=name, n_both=int(ok.sum()), n_disagree=int((dif > 1e-6).sum()),
                        max_abs_diff=float(dif.max()) if len(dif) else np.nan, note=note))

    an = X[X.in_previous_analysis == "yes"]
    add("rewards whole: log reward_cmd vs table rew_n", an.rewards_full, an.rew_n)
    add("rewards whole: log reward_cmd vs frame Injector_TTL onsets", an.rewards_full, an.inj_on_fs_whole)
    add("PR RequirementLast: log vs table (PR sessions)", an.PR_RL, np.where(an.task == "PR", an.RequirementLast, np.nan))
    add("frame-sampled lick onsets whole: my re-extraction vs session_summary lick_on (own-lick sessions)",
        an.lick_on_fs_whole, np.where(an.is_yoked_passive, np.nan, an.lick_on))
    add("pupil mean whole: frame table vs prev table pupil_mean_px", an.pupil_mean_whole, an.pupil_mean_px)
    add("licks/min whole frame-sampled: lick_on / session_min_camera vs session_summary licks_per_min_old",
        an.lpm_frame_whole, np.where(an.is_yoked_passive, np.nan, an.licks_per_min_old))
    own = an[(an.task != "PASSIVE") & an.licks.notna() & an.lick_on_fs_780.notna() & (an.licks > 0)]
    under = 100 * (1 - own.lick_on_fs_780 / own.licks)
    chk.append(dict(check="LD-FS vs LD-PY licks, first 780 s: % fewer frame-sampled onsets", n_both=len(own),
                    n_disagree=int((under.abs() > 0).sum()), max_abs_diff=float(under.abs().max()),
                    note=f"median {under.median():.2f} %, range {under.min():.2f} .. {under.max():.2f} %, r = "
                         f"{np.corrcoef(own.lick_on_fs_780, own.licks)[0, 1]:.4f} (archive README: 0-10.8 %, r 0.9995)"))
    camhz = FS.cam_hz
    chk.append(dict(check="camera rate (1 / median frame interval of CamTime_rel_s), Hz", n_both=len(FS), n_disagree=0,
                    max_abs_diff=np.nan, note=f"median {camhz.median():.3f}, range {camhz.min():.3f} .. {camhz.max():.3f}"))
    chk.append(dict(check="sessions whose camera time covers 780 s", n_both=len(FS),
                    n_disagree=int((~FS.covers_780).sum()), max_abs_diff=np.nan,
                    note="; ".join(f"{r.mouse} d{r.day} last frame {r.t_last:.1f} s" for r in FS[~FS.covers_780].itertuples())))
    chk.append(dict(check="session end (log) >= 780 s", n_both=len(S), n_disagree=int((S.session_end_s < PP.WIN_S).sum()),
                    max_abs_diff=np.nan, note=f"min {S.session_end_s.min():.1f} s, max {S.session_end_s.max():.1f} s"))
    chk.append(dict(check="P09: replay contact rows dropped (log 'observed_lick' / frame onsets of PASSIVE sessions)",
                    n_both=n_contacts, n_disagree=0, max_abs_diff=np.nan,
                    note=f"log contacts {n_contacts}, frame-sampled onsets on replay sessions {n_fs_contacts}"))
    C = pd.DataFrame(chk)
    C.to_csv(PP.DATA / "source_checks.csv", index=False)
    print(C.to_string())
    print(f"master_prev {M.shape}, mouse_day_long_prev {X.shape}, licks LD-PY {len(Lpy)}, LD-FS {len(Lfs)}; "
          f"{time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
