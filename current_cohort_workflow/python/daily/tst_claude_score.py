#!/usr/bin/env python3
"""
tst_claude_score.py - Claude's own TST score (one call per second) written in the format of the automatic / manual TST
files (added 2026-11-29). User, day-16 TST: "no no do your self tst", "do yourself again for day 16 only and please show
me one short 2 videos you are not sure so I can do give you examples"; the examples (two 15-s clips) = "no movement at
all.. it was just swing because of the chamber a bit moved" -> passive swing / turning = non-moving.

Input: analysis/tst/day<N>/claude_score/<video>_seconds.csv with columns s, label (active / none / unclear), judge1,
judge2, tiebreak - made from the blind per-second judging of 1-s tiles (row 1 fixed window, row 2 body axis rotated;
2 judges per mouse + a tie-break judge on the seconds they did not agree on; workflow wf_2aeca4b6-244 for day 16).
Per frame: active -> 1 (Moving, stored as 'Licking' as in the automatic files), none -> 0 (Non-moving), unclear -> the
automatic scorer's own call for those frames (its scoreBehaviourTiming). As in the automatic files, `score` carries the
human key-press lag (lagFramesApplied of the automatic file, 59 frames: the first 59 entries are 0) so that it lines up
with hand scores and with the automatic values of the other days; scoreBehaviourTiming is behaviour time.
Output: assays/day<N>/<cage>/<mouse>/ManualScoringResults_<video>_CLAUDE.mat. The daily table (assays_day.py) and the
original Step 02 read it like a hand score: it wins over the _AUTO file; the table marks it tst_source = 'claude'.
Dry run unless --apply.
usage: python tst_claude_score.py --day 16 [--apply]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

P = Path(__file__).resolve().parents[1]


def build(day: int, seconds_csv: Path, apply: bool, log: list):
    video = seconds_csv.stem[:-len("_seconds")]
    auto_res = P / "analysis" / "tst" / f"day{day}" / video / f"AutoScoringResults_{video}.mat"
    autos = sorted((P / "assays" / f"day{day}").glob(f"*/*/ManualScoringResults_{video}_AUTO.mat"))
    if not auto_res.exists() or len(autos) != 1:
        log.append(f"  !! {video}: automatic result {auto_res.name} or its _AUTO file in assays/day{day} not found "
                   f"({len(autos)}) - skipped")
        return None
    cage, mouse = autos[0].parent.parent.name, autos[0].parent.name
    A = sio.loadmat(auto_res, mat_dtype=True)
    beh_auto = np.asarray(A["scoreBehaviourTiming"]).ravel().astype(float)
    n = int(np.asarray(A["numFrames"]).ravel()[0])
    fr = float(np.asarray(A["frameRate"]).ravel()[0])
    if "lagFramesApplied" not in A:
        log.append(f"  !! {video}: the automatic file has no lagFramesApplied - score written without the key-press lag")
    lag = int(np.asarray(A.get("lagFramesApplied", [[0]])).ravel()[0])
    S = pd.read_csv(seconds_csv)
    lab = dict(zip(S.s.astype(int), S.label.astype(str).str.strip().str.lower()))   # 2026-11-29: case-insensitive
    beh = beh_auto[:n].copy()
    cnt = {"active": 0, "none": 0, "unclear": 0}
    for s in range(int(np.ceil(n / fr))):
        a, b = int(round(s * fr)), min(n, int(round((s + 1) * fr)))
        L = lab.get(s, "unclear")
        cnt[L if L in cnt else "unclear"] += 1
        if L == "active":
            beh[a:b] = 1.0
        elif L == "none":
            beh[a:b] = 0.0                                    # unclear: keep the automatic call
    score = np.zeros(n)
    score[lag:] = beh[:n - lag] if lag else beh
    out = P / "assays" / f"day{day}" / cage / mouse / f"ManualScoringResults_{video}_CLAUDE.mat"
    M = dict(score=score.reshape(-1, 1), timeAxis=(np.arange(n) / fr).reshape(1, -1), behaviorNames=A["behaviorNames"],
             frameRate=np.array([[fr]]), numFrames=np.array([[float(n)]]), jump=np.zeros((n, 1), bool), assay="tst",
             scoredBy="Claude (per-second visual score)", scoreBehaviourTiming=beh.reshape(-1, 1), timing="manual",
             lagFramesApplied=np.array([[float(lag)]]), sourceVideo=str(np.asarray(A.get("sourceVideo", [video])).ravel()[0]),
             claudeSeconds=np.array([[float(cnt["active"]), float(cnt["none"]), float(cnt["unclear"])]]),
             codesNote=("TST: 0 = Non-moving, 1 = Moving (stored as 'Licking' as in the automatic files). One call per second "
                        "by Claude's blind judges (active -> 1, none -> 0; unclear -> the automatic scorer's call). score = "
                        "scoreBehaviourTiming shifted lagFramesApplied frames later like human key presses. claudeSeconds = "
                        "[active, none, unclear] seconds. Source: " + seconds_csv.relative_to(P).as_posix()))
    pct_score = round(100 * float(np.mean(score == 0)), 2)
    pct_beh = round(100 * float(np.mean(beh == 0)), 2)
    auto_score = np.asarray(sio.loadmat(autos[0], mat_dtype=True)["score"]).ravel()[:n]
    log.append(f"  {'write' if apply else 'would write'} {out.relative_to(P).as_posix()}: non-moving {pct_score} % "
               f"(behaviour time {pct_beh} %; automatic {round(100 * float(np.mean(auto_score == 0)), 2)} %); seconds active "
               f"{cnt['active']}, none {cnt['none']}, unclear {cnt['unclear']} (unclear = automatic call)")
    if apply:
        sio.savemat(out, M, do_compression=False)
    return dict(cage=cage, mouse=mouse, video=video, claude_pct=pct_score, claude_pct_behaviour=pct_beh,
                auto_pct=round(100 * float(np.mean(auto_score == 0)), 2), **{f"sec_{k}": v for k, v in cnt.items()})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", type=int, required=True)
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args(argv)
    src = P / "analysis" / "tst" / f"day{a.day}" / "claude_score"
    log = [f"=== TST day {a.day}: Claude's per-second score -> ManualScoringResults_*_CLAUDE.mat ==="]
    rows = [r for f in sorted(src.glob("*_seconds.csv")) for r in [build(a.day, f, a.apply, log)] if r]
    if not rows:
        log.append(f"  no {src.relative_to(P).as_posix()}/*_seconds.csv")
    elif a.apply:
        pd.DataFrame(rows).to_csv(src / f"claude_vs_auto_day{a.day}.csv", index=False)
        log.append(f"  table: {(src / f'claude_vs_auto_day{a.day}.csv').relative_to(P).as_posix()}")
    print("\n".join(log))
    return 0


if __name__ == "__main__":
    sys.exit(main())
