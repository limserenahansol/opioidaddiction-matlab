#!/usr/bin/env python3
"""
tst_doubt_day16.py - why the automatic TST score of day 16 was not used (added 2026-11-30, user: "show me what you are
doubt"). Three panels from saved files only (no video is read):
  A  clips C (9670f black 110-125 s) and D (9669m green2 12-27 s): per second, the user's label vs Claude's per-second
     score vs the automatic scorer (analysis/tst/day16/claude_score/tst_day16_clips_CD_user_vs_claude.csv)
  B  share of frames in which the scorer's mouse mask touches the frame border, every TST video of days 5 / 10 / 13 / 16
     (AutoScoringResults_<video>_summary.csv, pct_frames_touch_border; day 16 = the day-15 recordings)
  C  day-16 non-moving % per mouse: automatic vs Claude (analysis/tst/day16/claude_score/claude_vs_auto_day16.csv)
Output: analysis/tst/day16/tst_day16_why_not_automatic.png + _border.csv
usage: python tst_doubt_day16.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[1]
T16 = P / "analysis" / "tst" / "day16"
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}
GMARK = {"Active": "o", "Passive": "s"}
ACTIVE = {("9670f", "green2"), ("9670f", "white"), ("9669m", "green2"), ("9669m", "black")}   # cohort_manifest groups
MOVE, STILL, MISS = "#3e4c59", "#e4e7eb", "#f0b429"


def border_table() -> pd.DataFrame:
    rows = []
    for d in (5, 10, 13, 16):
        for f in sorted((P / "analysis" / "tst" / f"day{d}").glob("*/AutoScoringResults_*_summary.csv")):
            S = pd.read_csv(f)
            v = f.parent.name.lower()
            cage = "9669m" if v.startswith("9669") else "9670f" if v.startswith("9670") else ""
            mouse = next((m for m in ("green1", "green2", "black", "white") if m in v), "")
            rows.append(dict(day=d, cage=cage, mouse=mouse, video=f.parent.name,
                             pct_frames_touch_border=float(S.pct_frames_touch_border.iloc[0]),
                             qc_status=str(S.qc_status.iloc[0])))
    return pd.DataFrame(rows)


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    C = pd.read_csv(T16 / "claude_score" / "tst_day16_clips_CD_user_vs_claude.csv")
    V = pd.read_csv(T16 / "claude_score" / "claude_vs_auto_day16.csv", dtype={"cage": str})
    B = border_table()
    B.to_csv(T16 / "tst_day16_why_not_automatic_border.csv", index=False)

    fig = plt.figure(figsize=(15, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], width_ratios=[1.25, 1], hspace=0.55, wspace=0.18)
    ax = fig.add_subplot(gs[0, :])
    # ---- A: clips C and D, one cell per second
    rows_ = [("user", "your label"), ("claude", "Claude (used)"), ("auto", "automatic (not used)")]
    agree = {}
    for ci, clip in enumerate(("C", "D")):
        c = C[C["clip"] == clip].sort_values("clip_s")          # C["clip"]: C.clip is DataFrame.clip
        x0 = ci * 17
        for ri, (col, _) in enumerate(rows_):
            for _, r in c.iterrows():
                mv = str(r[col]).strip().lower() == "active"
                ax.add_patch(Rectangle((x0 + r.clip_s, 2 - ri), 0.92, 0.8, color=MOVE if mv else STILL, lw=0))
                if col != "user" and (str(r[col]).strip().lower() == "active") != (str(r.user).strip().lower() == "active"):
                    ax.add_patch(Rectangle((x0 + r.clip_s, 2 - ri), 0.92, 0.8, fill=False, ec=MISS, lw=2.2))
            if col != "user":
                agree[(clip, col)] = int(((c[col].str.lower() == "active") == (c.user.str.lower() == "active")).sum())
        nm_user = int((c.user.str.lower() == "active").sum())
        ax.text(x0, 3.25, f"clip {clip}: {c.mouse.iloc[0]} {int(c.video_s.min())}-{int(c.video_s.max()) + 1} s  "
                f"(you: {nm_user} of {len(c)} s moving)", fontsize=10, color="#1f3a5f", fontweight="bold")
        for ri, (col, _) in enumerate(rows_):
            if col != "user":
                ax.text(x0 + 15.2, 2 - ri + 0.4, f"{agree[(clip, col)]}/15", va="center", fontsize=9.5,
                        color="#1f3a5f")
        for s in range(0, 15, 5):
            ax.text(x0 + s + 0.46, -0.32, f"{s}", ha="center", fontsize=8, color="#7b8794")
    for ri, (_, lab) in enumerate(rows_):
        ax.text(-0.4, 2 - ri + 0.4, lab, ha="right", va="center", fontsize=10, color="#1f3a5f")
    ax.set_xlim(-7.5, 33.5)
    ax.set_ylim(-1.2, 3.7)
    ax.axis("off")
    tot_c = agree[("C", "claude")] + agree[("D", "claude")]
    tot_a = agree[("C", "auto")] + agree[("D", "auto")]
    ax.set_title(f"A  Your labels of clips C and D (30 s) vs the two scores: Claude agrees on {tot_c}/30 s, the automatic "
                 f"scorer on {tot_a}/30 s (it called every second of D still)", loc="left", fontsize=11.5,
                 color="#1f3a5f", fontweight="bold")
    ax.text(-7.4, -0.95, "dark = moving, light = still, yellow frame = differs from your label; numbers under the cells = "
            "seconds from the clip start", ha="left", fontsize=8.5, color="#52606d")
    # ---- B: border share per video and day
    bx = fig.add_subplot(gs[1, 0])
    order = [("9669m", m) for m in ("black", "green1", "green2", "white")] + \
            [("9670f", m) for m in ("black", "green1", "green2", "white")]
    d16 = B[B.day == 16]
    others = B[B.day != 16]
    for k, (cg, ms) in enumerate(order):
        g = "Active" if (cg, ms) in ACTIVE else "Passive"
        q = d16[(d16.cage == cg) & (d16.mouse == ms)]
        y = float(q.pct_frames_touch_border.iloc[0]) if len(q) else np.nan
        bx.bar(k, y, width=0.7, color=GCOL[g], alpha=0.8)
        bx.text(k, (y if y == y else 0) + 1.3, f"{y:.1f} %" if y == y else "-", ha="center", fontsize=9, color=GCOL[g])
    bx.set_xticks(range(len(order)), [f"{c}\n{m}" for c, m in order], fontsize=8.5)
    bx.set_ylabel("% of frames: the mouse touches the frame border", fontsize=9.5)
    bx.set_ylim(0, 72)
    mx = others.pct_frames_touch_border.max() if len(others) else float("nan")
    bx.set_title(f"B  Day-16 videos (filmed on day 15): the mouse hangs low, its head leaves the frame\n"
                 f"(days 5 / 10 / 13: {mx:.1f} % in all {len(others)} videos)", loc="left", fontsize=11.5,
                 color="#1f3a5f", fontweight="bold")
    bx.grid(axis="y", color="#e4e7eb", lw=0.6)
    bx.spines[["top", "right"]].set_visible(False)
    # ---- C: per mouse automatic vs Claude
    cx = fig.add_subplot(gs[1, 1])
    V["g"] = ["Active" if (c, m) in ACTIVE else "Passive" for c, m in zip(V.cage, V.mouse)]
    V = V.sort_values(["g", "cage", "mouse"]).reset_index(drop=True)
    for i, r in V.iterrows():
        cx.plot([0, 1], [r.auto_pct, r.claude_pct], color=GCOL[r.g], lw=1.2, alpha=0.6)
        cx.scatter([0], [r.auto_pct], s=46, facecolors="white", edgecolors=GCOL[r.g], marker=GMARK[r.g], lw=1.6, zorder=3)
        cx.scatter([1], [r.claude_pct], s=46, color=GCOL[r.g], marker=GMARK[r.g], zorder=3)
    placed = []                                        # labels at the right, pushed apart (min 2.6 points)
    for i, r in V.sort_values("claude_pct").iterrows():
        yv = r.claude_pct if not placed or r.claude_pct - placed[-1] >= 2.6 else placed[-1] + 2.6
        placed.append(yv)
        cx.annotate(f"{r.cage} {r.mouse}  {r.auto_pct:.1f} -> {r.claude_pct:.1f}", (1, r.claude_pct),
                    xytext=(1.08, yv), textcoords="data", va="center", fontsize=8, color=GCOL[r.g],
                    arrowprops=dict(arrowstyle="-", color=GCOL[r.g], lw=0.5, alpha=0.5))
    dif = (V.claude_pct - V.auto_pct)
    cx.set_xticks([0, 1], ["automatic\n(not used)", "Claude per second\n(used)"])
    cx.set_xlim(-0.3, 2.05)
    cx.set_ylim(40, 95)
    cx.set_ylabel("TST non-moving % (first 3 min)", fontsize=9.5)
    cx.set_title(f"C  Day-16 non-moving %: Claude {abs(dif.mean()):.1f} points lower on average\n"
                 f"({dif.min():+.1f} to {dif.max():+.1f}; red circles Active group, blue squares Passive group)",
                 loc="left", fontsize=11.5, color="#1f3a5f", fontweight="bold")
    cx.grid(axis="y", color="#e4e7eb", lw=0.6)
    cx.spines[["top", "right"]].set_visible(False)
    fig.suptitle("TST 16일차: 자동 채점을 쓰지 않은 이유 (why the automatic TST score was not used on day 16)", x=0.01,
                 ha="left", fontsize=13, color="#1f3a5f")
    fig.text(0.01, 0.01, "Your criterion (clips A-D): curls / body twists / limb reaching = moving; passive swing after the "
             "chamber moves = still. Sources: analysis/tst/day16/claude_score/*.csv, AutoScoringResults_*_summary.csv "
             "-> analysis/tst/day16/tst_day16_why_not_automatic_border.csv", fontsize=8, color="#52606d")
    out = T16 / "tst_day16_why_not_automatic.png"
    fig.savefig(out, dpi=125, bbox_inches="tight")
    plt.close(fig)
    print(out)
    print(B.pivot_table(index=["cage", "mouse"], columns="day", values="pct_frames_touch_border").round(1).to_string())
    print("agree", agree)
    return 0


if __name__ == "__main__":
    sys.exit(main())
