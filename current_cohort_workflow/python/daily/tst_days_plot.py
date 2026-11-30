#!/usr/bin/env python3
"""
tst_days_plot.py - TST non-moving % of every TST day so far (first 3 min), one line per mouse + the group medians, and
the change from the day-5 baseline (added 2026-11-30, user: "TST across all days show me chart").
The value of a day is the one the daily table uses (results_days1-N.csv, from assays_dayN.csv): the automatic scorer on
days 5 / 10 / 13, Claude's per-second score on day 16 (the user's criterion). Where a Claude score replaced the
automatic one, the automatic value is drawn too (hollow, dashed) from analysis/tst/dayN/claude_score/
claude_vs_auto_dayN.csv, so the size of the method difference is visible.
Output: analysis/days/tst_nonmoving_days<days>.png + .csv. Descriptive only (4 vs 4); no test before day 18.
usage: python tst_days_plot.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[1]
DAYS = P / "analysis" / "days"
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}
GMARK = {"Active": "o", "Passive": "s"}
GNAME = {"Active": "Active group", "Passive": "Passive group"}
PHASE = {**{d: "Baseline" for d in range(1, 6)}, **{d: "Yoked" for d in range(6, 11)},
         **{d: "Equal Access" for d in range(11, 14)}, **{d: "Withdrawal" for d in range(14, 17)}, 17: "Re-exposure",
         18: "Re-exposure"}
MORPHINE = set(range(6, 14)) | {17, 18}


def newest_results() -> Path:
    best = None
    for f in DAYS.glob("results_days1-*.csv"):
        m = re.fullmatch(r"results_days1-(\d+)", f.stem)
        if m and (best is None or int(m.group(1)) > best[0]):
            best = (int(m.group(1)), f)
    if best is None:
        raise SystemExit("no analysis/days/results_days1-N.csv")
    return best[1]


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    src = newest_results()
    R = pd.read_csv(src, dtype={"cage": str})
    H = R[R.measure == "tst_nonmoving_pct"].copy()
    H["day"] = H.day.astype(int)
    H["key"] = H.cage.astype(str) + " " + H.mouse.astype(str)
    days = sorted(H.day.unique())
    base = days[0]
    W = H.pivot_table(index=["group", "key"], columns="day", values="value")
    D = W.sub(W[base], axis=0)
    med = H.groupby(["day", "group"]).value.median().unstack()
    grp = dict(zip(H.key, H.group))
    # automatic values that a Claude score replaced
    auto = {}
    for d in days:
        f = P / "analysis" / "tst" / f"day{d}" / "claude_score" / f"claude_vs_auto_day{d}.csv"
        if f.exists():
            A = pd.read_csv(f, dtype={"cage": str})
            for r in A.itertuples():
                auto[(d, f"{r.cage} {r.mouse}")] = float(r.auto_pct)
    adays = sorted({d for d, _ in auto})
    tag = "-".join(map(str, days))
    out_png, out_csv = DAYS / f"tst_nonmoving_days{tag}.png", DAYS / f"tst_nonmoving_days{tag}.csv"
    rows = []
    for (g, k), r in W.iterrows():
        for d in days:
            rows.append(dict(group=g, mouse=k, day=d, phase=PHASE.get(d, ""), tst_nonmoving_pct=round(r[d], 3),
                             source="Claude per-second" if (d, k) in auto else "automatic",
                             automatic_pct=round(auto[(d, k)], 3) if (d, k) in auto else np.nan,
                             change_from_day5=round(D.loc[(g, k), d], 3)))
    for d in days:
        for g in med.columns:
            am = [auto[(d, k)] for k in W.loc[g].index if (d, k) in auto]
            rows.append(dict(group=g, mouse="group median", day=d, phase=PHASE.get(d, ""),
                             tst_nonmoving_pct=round(med.loc[d, g], 2), source="",
                             automatic_pct=round(float(np.median(am)), 2) if am else np.nan,
                             change_from_day5=round(float(D.loc[g][d].median()), 2)))
    pd.DataFrame(rows).to_csv(out_csv, index=False)

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14.5, 6.4), gridspec_kw=dict(width_ratios=[1.4, 1]))
    xs = np.arange(len(days))
    xi = {d: i for i, d in enumerate(days)}
    for a in (ax, bx):
        for i, d in enumerate(days):
            if d in MORPHINE:
                a.axvspan(i - 0.42, i + 0.42, color="#f3efe6", zorder=0, lw=0)
    lab_y = {}
    for (g, k), r in W.iterrows():
        ax.plot(xs, r[days].to_numpy(), color=GCOL[g], alpha=0.33, lw=1.3, marker=GMARK[g], ms=4.5, zorder=2)
        lab_y[(g, k)] = r[days[-1]]
        for d in adays:                                # the automatic value that was replaced, hollow + dashed
            if (d, k) in auto:
                ax.plot([xi[d] + 0.16, xi[d]], [auto[(d, k)], r[d]], color=GCOL[g], lw=0.8, ls=":", alpha=0.6)
                ax.scatter([xi[d] + 0.16], [auto[(d, k)]], s=24, facecolors="white", edgecolors=GCOL[g],
                           marker=GMARK[g], lw=1.1, zorder=3)
    for g in ("Active", "Passive"):
        if g not in med.columns:
            continue
        y = med[g].reindex(days).to_numpy()
        ax.plot(xs, y, color=GCOL[g], lw=3.2, marker=GMARK[g], ms=9, mec="white", mew=1.5, zorder=4,
                label=f"{GNAME[g]} median (n = 4)")
        for i, v in enumerate(y):
            off = 10 if v >= med.loc[days[i]].max() else -17
            ax.annotate(f"{v:.1f}", (xs[i], v), xytext=(0, off), textcoords="offset points", ha="center",
                        fontsize=9.5, color=GCOL[g], fontweight="bold", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
        for d in adays:
            am = [auto[(d, k)] for k in W.loc[g].index if (d, k) in auto]
            if am:
                m_ = float(np.median(am))
                ax.scatter([xi[d] + 0.16], [m_], s=95, facecolors="white", edgecolors=GCOL[g], marker=GMARK[g],
                           lw=2.2, zorder=4)
                ax.annotate(f"auto {m_:.1f}", (xi[d] + 0.16, m_), xytext=(9, 0), textcoords="offset points",
                            va="center", fontsize=8.5, color=GCOL[g])
    if adays:
        ax.scatter([], [], s=60, facecolors="white", edgecolors="#52606d", marker="o", lw=1.6,
                   label="automatic value that was replaced (hollow)")
    order = sorted(lab_y.items(), key=lambda kv: kv[1])
    placed = []
    for (g, k), v in order:
        yv = v if not placed or v - placed[-1] >= 3.2 else placed[-1] + 3.2
        placed.append(yv)
        ax.annotate(k, (xs[-1], v), xytext=(xs[-1] + 0.62, yv), textcoords="data", va="center", fontsize=8.3,
                    color=GCOL[g], arrowprops=dict(arrowstyle="-", color=GCOL[g], lw=0.5, alpha=0.5))
    ax.set_xticks(xs, [f"day {d}\n{PHASE.get(d, '')}\n" + ("morphine" if d in MORPHINE else "natural reward") +
                       ("\nClaude per-second" if d in adays else "\nautomatic") for d in days], fontsize=9.2)
    ax.set_xlim(-0.4, len(days) - 0.4 + 1.25)
    ax.set_ylim(0, 105)
    ax.set_ylabel("non-moving (% of the first 3 min)", fontsize=10)
    ax.set_title("TST non-moving % per day", loc="left", fontsize=12.5, color="#1f3a5f", fontweight="bold", pad=10)
    ax.grid(axis="y", color="#e4e7eb", lw=0.6)
    ax.legend(loc="lower left", fontsize=8.8, frameon=False)
    for gi, g in enumerate(("Active", "Passive")):
        sub = D.loc[g]
        for i, d in enumerate(days[1:], start=1):
            x0 = i + (-0.13 if g == "Active" else 0.13)
            vals = sub[d].to_numpy()
            bx.scatter(np.full(len(vals), x0), vals, s=34, color=GCOL[g], marker=GMARK[g], alpha=0.55, zorder=3,
                       edgecolors="white", linewidths=0.6)
            m = float(np.median(vals))
            bx.plot([x0 - 0.09, x0 + 0.09], [m, m], color=GCOL[g], lw=3, zorder=4)
            bx.annotate(f"{m:+.1f}", (x0, m), xytext=(0, 7 if m >= 0 else -14), textcoords="offset points",
                        ha="center", fontsize=9, color=GCOL[g], fontweight="bold")
    bx.axhline(0, color="#52606d", lw=0.9)
    bx.set_xticks(np.arange(1, len(days)), [f"day {d}\n{PHASE.get(d, '')}" + ("\n(Claude)" if d in adays else "")
                                            for d in days[1:]], fontsize=9.5)
    bx.set_xlim(0.45, len(days) - 0.45)
    bx.set_ylabel(f"change from day {base} (percentage points)", fontsize=10)
    bx.set_title(f"Change from day {base} (Baseline), per mouse", loc="left", fontsize=12.5, color="#1f3a5f",
                 fontweight="bold", pad=10)
    bx.grid(axis="y", color="#e4e7eb", lw=0.6)
    for a in (ax, bx):
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("TST 안 움직임 % - 지금까지의 모든 TST 날 (tail suspension non-moving, first 3 min)", x=0.01, ha="left",
                 fontsize=12, color="#1f3a5f")
    fig.text(0.01, 0.012, "Days 5 / 10 / 13 = the automatic scorer (standard view); day 16 = Claude's per-second score "
             "with your criterion (the day-15 videos, head often out of the frame) - two methods: on the same day-16 "
             "videos Claude is 16.4 points lower than the automatic scorer,\nand the automatic scorer also missed "
             "curls in your clip D, so days 5 / 10 / 13 may count some movement as still (not checked per second). "
             "Shaded = morphine days. Descriptive only - no test before day 18. "
             f"Data: {out_csv.relative_to(P).as_posix()}", fontsize=8, color="#52606d", va="bottom")
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    print(out_png)
    print(out_csv)
    print(med.round(1).to_string())
    print(D.groupby(level="group").median().T.round(1).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
