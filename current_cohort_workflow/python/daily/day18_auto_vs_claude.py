#!/usr/bin/env python3
"""
day18_auto_vs_claude.py - day-18 TST and Straub (filmed on day 17; user 2026-11-30: "try your claude or auto both way and
show me"), the automatic score next to Claude's own score (added 2026-12-01).

Inputs
  --claude  the result JSON of the Claude scoring workflow ({tst: [...per mouse: final labels...], straub: [...per batch:
            judges + tie-break...]})
  --key     the Straub sheet key (id -> mouse, frame, automatic v9.1 state of that frame)
  analysis/days/day18/assays_day18.csv (automatic TST), analysis/days/day18/straub_day18.csv (automatic Straub),
  analysis/tst/day18/<video>/AutoScoringResults_<video>.mat (automatic per-second calls)
Writes
  analysis/tst/day18/claude_score/<video>_seconds.csv (s, label, judge1, judge2, tiebreak) - Claude's per-second TST
    labels, the input of tools/tst_claude_score.py (filed into assays/day18 only after the user decides)
  analysis/days/day18/tst_straub_day18_auto_vs_claude.png / .csv
Straub, Claude: every frame gets the call of the two blind judges when they agree, else the majority with the tie-break
judge; % of counted frames = O / (O + X) (the day-9 measure: vertical body, tail on the floor and unseen not counted);
% of all frames = O / all (the day-16 rule: everything else = no Straub). TST, Claude: the value tst_claude_score.py
would file (dry run: per-second calls, 59-frame key-press lag as in the automatic file, unclear seconds = the automatic
call), next to the automatic file's value; claude_decided_pct = % of the decided seconds only (no lag). 2026-12-01:
several result JSONs are merged (9670f white's TST, filmed on day 18, came in a 2nd run); the seconds CSV is named
after the TST video (<video>_seconds.csv, video from the day table's tst_file).
Descriptive only.
usage: python day18_auto_vs_claude.py --claude RESULT.json [RESULT2.json] --key KEY.csv
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[1]
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}
GMARK = {"Active": "o", "Passive": "s"}
ACTIVE = {"9670fgreen2", "9670fwhite", "9669mgreen2", "9669mblack"}


def grp(m):
    return "Active" if m in ACTIVE else "Passive"


def video_of(A, m):
    """the TST video name of mouse key m (e.g. 9669mblack) from the day table's tst_file: 9669mblack_TST_day18 for the
    7 renamed day-17 recordings, 9670whitetst_prday18 for 9670f white (filmed on day 18, own name; 2026-12-01)"""
    a = A[(A.cage.astype(str) + A["mouse"].astype(str)) == m]
    f = str(a.tst_file.iloc[0]) if len(a) else ""
    v = re.sub(r"_(AUTO|CLAUDE)\.mat$", "", f.replace("ManualScoringResults_", ""))
    return v if v and v != "nan" else f"{m}_TST_day18"


def tst_part(res, day=18):
    import tst_claude_score as TCS                          # same folder; the filed value (dry run here)
    out = []
    sdir = P / "analysis" / "tst" / f"day{day}" / "claude_score"
    sdir.mkdir(parents=True, exist_ok=True)
    A = pd.read_csv(P / "analysis" / "days" / f"day{day}" / f"assays_day{day}.csv", dtype={"cage": str})
    for t in res.get("tst", []):
        m = t["mouse"]
        J = [{l["tile"]: l["label"] for l in j} for j in t["judges"]]
        TB = {l["tile"]: l["label"] for l in t.get("tiebreak", [])}
        rows = []
        for s in range(180):
            k = f"S{s:03d}"
            rows.append(dict(s=s, label=t["final"].get(k, "unclear"), judge1=J[0].get(k, "") if J else "",
                             judge2=J[1].get(k, "") if len(J) > 1 else "", tiebreak=TB.get(k, "")))
        S = pd.DataFrame(rows)
        video = video_of(A, m)
        S.to_csv(sdir / f"{video}_seconds.csv", index=False)
        dec = S[S.label.isin(["active", "none"])]
        log = []
        b = TCS.build(day, sdir / f"{video}_seconds.csv", False, log)   # dry run: the value that would be filed
        print("\n".join(log))
        out.append(dict(mouse=m, group=grp(m), video=video, judges=len(J), decided_s=len(dec),
                        unclear_s=int((S.label == "unclear").sum()), tiebreak_s=len(t.get("disagreed", [])),
                        claude_decided_pct=round(100 * float((dec.label == "none").mean()), 1) if len(dec) else np.nan,
                        claude_nonmoving_pct=round(b["claude_pct"], 1) if b else np.nan,
                        auto_nonmoving_pct=round(b["auto_pct"], 1) if b else np.nan))
    return pd.DataFrame(out)


def straub_part(res, key, day=18):
    K = pd.read_csv(key)
    calls = {}
    for b in res.get("straub", []):
        by = {}
        for j in b.get("judges", []):
            for f in j:
                by.setdefault(f["id"], []).append(f["call"])
        tb = {f["id"]: f["call"] for f in b.get("tiebreak", [])}
        for fid, v in by.items():
            if len(v) >= 2 and v[0] == v[1]:
                calls[fid] = v[0]
            else:
                allv = v + ([tb[fid]] if fid in tb else [])
                best = max(set(allv), key=allv.count) if allv else None
                calls[fid] = best if best is not None and allv.count(best) >= 2 else "?"
    K["claude"] = K["id"].map(calls)
    S = pd.read_csv(P / "analysis" / "days" / f"day{day}" / f"straub_day{day}.csv", dtype={"cage": str})
    out = []
    for m, g in K.groupby("mouse"):
        c = g.claude.dropna()
        c = c[c != "?"]
        o, x = int((c == "O").sum()), int((c == "X").sum())
        s = S[(S.cage.astype(str) + S["mouse"].astype(str)) == m]
        out.append(dict(mouse=m, group=grp(m), frames=len(g), judged=len(c), O=o, X=x,
                        TV=int((c == "TV").sum()), TF=int((c == "TF").sum()), TU=int((c == "TU").sum()),
                        claude_counted_pct=round(100 * o / (o + x), 1) if o + x else np.nan,
                        claude_all_pct=round(100 * o / len(c), 1) if len(c) else np.nan,
                        auto_counted_pct=float(s.auto_straub_pct.iloc[0]) if len(s) else np.nan,
                        auto_all_time_pct=float(s.auto_straub_pct_all_time.iloc[0]) if len(s) else np.nan,
                        auto_vs_claude_same_frame_agree=round(100 * float(np.mean([
                            (r.v91_state == "S") == (r.claude == "O") for r in g.itertuples()
                            if r.claude in ("O", "X") and r.v91_state in ("S", "N")])), 1)
                        if any(r.claude in ("O", "X") and r.v91_state in ("S", "N") for r in g.itertuples()) else np.nan))
    return pd.DataFrame(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--claude", required=True, nargs="+", help="one or more workflow result JSONs (merged)")
    ap.add_argument("--key", required=True)
    a = ap.parse_args(argv)
    res = {"tst": [], "straub": []}
    for f in a.claude:                                     # 2026-12-01: 9670f white's TST came in a 2nd run
        r = json.load(open(f, encoding="utf-8"))
        r = r.get("result", r)
        res["tst"] += r.get("tst", [])
        res["straub"] += r.get("straub", [])
    T, S = tst_part(res), straub_part(res, a.key)
    out = P / "analysis" / "days" / "day18"
    T.to_csv(out / "tst_day18_auto_vs_claude.csv", index=False)
    S.to_csv(out / "straub_day18_auto_vs_claude.csv", index=False)
    print(T.to_string()); print(S.to_string())
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.8))
    for ax, (D, col_a, col_c, title, ylab) in zip(axes, [
            (T, "auto_nonmoving_pct", "claude_nonmoving_pct", "TST non-moving % (first 3 min)", "% of the first 180 s"),
            (S, "auto_counted_pct", "claude_counted_pct", "Straub % of counted frames (day-9 measure)", "%"),
            (S, "auto_all_time_pct", "claude_all_pct", "Straub % of all frames (day-16 rule)", "%")]):
        placed = []
        for r in D.sort_values(col_c).itertuples():
            ya, yc = getattr(r, col_a), getattr(r, col_c)
            ax.plot([0, 1], [ya, yc], color=GCOL[r.group], lw=1.2, alpha=0.6)
            ax.scatter([0], [ya], s=46, facecolors="white", edgecolors=GCOL[r.group], marker=GMARK[r.group], lw=1.6, zorder=3)
            ax.scatter([1], [yc], s=46, color=GCOL[r.group], marker=GMARK[r.group], zorder=3)
            if yc == yc:
                yv = yc if not placed or yc - placed[-1] >= 3.0 else placed[-1] + 3.0
                placed.append(yv)
                ax.annotate(f"{r.mouse}  {ya:.1f} -> {yc:.1f}", (1, yc), xytext=(1.08, yv), textcoords="data",
                            va="center", fontsize=7.8, color=GCOL[r.group],
                            arrowprops=dict(arrowstyle="-", color=GCOL[r.group], lw=0.5, alpha=0.5))
        for g in ("Active", "Passive"):
            d = D[D.group == g]
            if len(d):
                ax.plot([-0.12, 0.12], [d[col_a].median()] * 2, color=GCOL[g], lw=3)
                ax.plot([0.88, 1.12], [d[col_c].median()] * 2, color=GCOL[g], lw=3)
        ax.set_xticks([0, 1], ["automatic", "Claude"])
        ax.set_xlim(-0.35, 2.0)
        ax.set_ylim(0, 105)
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", fontsize=11.5, color="#1f3a5f", fontweight="bold")
        ax.grid(axis="y", color="#e4e7eb", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("18일차 TST · Straub (17일 촬영): 자동 대 Claude (day-18 TST / Straub filmed on day 17, automatic vs "
                 "Claude) - red circles Active group, blue squares Passive group, thick = group median", x=0.01,
                 ha="left", fontsize=11.5, color="#1f3a5f")
    fig.text(0.01, 0.01, f"TST: {len(T)} mice (9670f white filmed on day 18, the others on day 17), Claude = 2 blind "
             "judges per second + a tie-break judge (calibrated on the user's clips A-D), the value that would be "
             "filed (59-frame key-press lag as the automatic file, unclear s = automatic call); Straub: 40 systematic "
             "frames per mouse (one per 7.5 s), 2 blind judges + tie-break; automatic = v9.1 on every frame. "
             "Descriptive only.", fontsize=7.6, color="#52606d")
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(out / "tst_straub_day18_auto_vs_claude.png", dpi=125)
    print(out / "tst_straub_day18_auto_vs_claude.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
