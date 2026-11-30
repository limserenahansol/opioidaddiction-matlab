#!/usr/bin/env python3
"""
hot_days_plot.py - hot plate (HOT) non-moving % of every HOT day so far, one line per mouse + the group medians, and
the change from the day-5 baseline (added 2026-11-30, user: "HOT 안 움직임 % comparison chart for all days so far").

Input : the newest analysis/days/results_days1-N.csv (measure hot_nonmoving_pct; its values come from
        analysis/days/dayN/assays_dayN.csv = the user's hand score, first 30 s; group from the cohort manifest)
Output: analysis/days/hot_nonmoving_days<d1>-<d2>-....png + .csv (per mouse: value, change from day 5; group medians)
Descriptive only (mouse = unit, 4 vs 4); no test (the pre-registered tests run once after day 18).
usage: python hot_days_plot.py            (all HOT days in the newest results table)
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[1]
DAYS = P / "analysis" / "days"
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}          # same colours as results_plots / assay_day_compare
GMARK = {"Active": "o", "Passive": "s"}                       # shape too, so the group is not told by colour alone
GNAME = {"Active": "Active group", "Passive": "Passive group"}
PHASE = {1: "Baseline", 2: "Baseline", 3: "Baseline", 4: "Baseline", 5: "Baseline", 6: "Yoked", 7: "Yoked", 8: "Yoked",
         9: "Yoked", 10: "Yoked", 11: "Equal Access", 12: "Equal Access", 13: "Equal Access", 14: "Withdrawal",
         15: "Withdrawal", 16: "Withdrawal", 17: "Re-exposure", 18: "Re-exposure"}
MORPHINE = set(range(6, 14)) | {17, 18}                       # natural reward on days 1-5 and 14-16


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
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]   # Korean title line on Windows
    src = newest_results()
    R = pd.read_csv(src, dtype={"cage": str})
    H = R[R.measure == "hot_nonmoving_pct"].copy()
    H["day"] = H.day.astype(int)
    days = sorted(H.day.unique())
    if not days:
        raise SystemExit(f"no hot_nonmoving_pct rows in {src.name}")
    H["key"] = H.cage.astype(str) + " " + H.mouse.astype(str)
    base = days[0]
    W = H.pivot_table(index=["group", "key"], columns="day", values="value")
    D = W.sub(W[base], axis=0)                                        # change from the first HOT day (day 5)
    med = H.groupby(["day", "group"]).value.median().unstack()
    dmed = D.groupby(level="group").median().T
    tag = "-".join(map(str, days))
    out_png, out_csv = DAYS / f"hot_nonmoving_days{tag}.png", DAYS / f"hot_nonmoving_days{tag}.csv"
    rows = []
    for (g, k), r in W.iterrows():
        for d in days:
            rows.append(dict(group=g, mouse=k, day=d, phase=PHASE.get(d, ""), hot_nonmoving_pct=round(r[d], 3),
                             change_from_day5=round(D.loc[(g, k), d], 3)))
    for d in days:
        for g in med.columns:
            rows.append(dict(group=g, mouse="group median", day=d, phase=PHASE.get(d, ""),
                             hot_nonmoving_pct=round(med.loc[d, g], 2), change_from_day5=round(dmed.loc[d, g], 2)))
    pd.DataFrame(rows).to_csv(out_csv, index=False)

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14, 6.2), gridspec_kw=dict(width_ratios=[1.35, 1]))
    xs = np.arange(len(days))
    # morphine days shaded lightly (days 6-13, 17-18); natural reward otherwise
    for a in (ax, bx):
        for i, d in enumerate(days):
            if d in MORPHINE:
                a.axvspan(i - 0.42, i + 0.42, color="#f3efe6", zorder=0, lw=0)
    # panel A: value per mouse + group medians
    lab_y = {}
    for (g, k), r in W.iterrows():
        ax.plot(xs, r[days].to_numpy(), color=GCOL[g], alpha=0.33, lw=1.3, marker=GMARK[g], ms=4.5, zorder=2)
        lab_y[(g, k)] = r[days[-1]]
    for g in ("Active", "Passive"):
        if g in med.columns:
            y = med[g].reindex(days).to_numpy()
            ax.plot(xs, y, color=GCOL[g], lw=3.2, marker=GMARK[g], ms=9, mec="white", mew=1.5, zorder=4,
                    label=f"{GNAME[g]} median (n = 4)")
            for i, v in enumerate(y):
                # the higher median of the day gets its number above, the lower one below (no overlap)
                off = 10 if (len(med.columns) < 2 or v >= med.loc[days[i]].max()) else -17
                ax.annotate(f"{v:.1f}", (xs[i], v), xytext=(0, off), textcoords="offset points", ha="center",
                            fontsize=9.5, color=GCOL[g], fontweight="bold", zorder=5,
                            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    # mouse labels at the right end, pushed apart so they do not overlap
    order = sorted(lab_y.items(), key=lambda kv: kv[1])
    placed = []
    for (g, k), v in order:
        yv = v
        if placed and yv - placed[-1] < 3.2:
            yv = placed[-1] + 3.2
        placed.append(yv)
        ax.annotate(k, (xs[-1], v), xytext=(xs[-1] + 0.3, yv), textcoords="data", va="center", fontsize=8.3,
                    color=GCOL[g], arrowprops=dict(arrowstyle="-", color=GCOL[g], lw=0.5, alpha=0.5))
    ax.set_xticks(xs, [f"day {d}\n{PHASE.get(d, '')}\n" + ("morphine" if d in MORPHINE else "natural reward")
                       for d in days], fontsize=9.5)
    ax.set_xlim(-0.4, len(days) - 0.4 + 0.95)
    ax.set_ylim(0, 105)
    ax.set_ylabel("non-moving (% of the first 30 s)", fontsize=10)
    ax.set_title("HOT non-moving % per day", loc="left", fontsize=12.5, color="#1f3a5f", fontweight="bold", pad=10)
    ax.grid(axis="y", color="#e4e7eb", lw=0.6)
    ax.legend(loc="lower left", fontsize=9, frameon=False)
    # panel B: change from day 5
    for gi, g in enumerate(("Active", "Passive")):
        sub = D.loc[g] if g in D.index.get_level_values(0) else None
        if sub is None:
            continue
        for i, d in enumerate(days[1:], start=1):
            x0 = i + (-0.13 if g == "Active" else 0.13)
            vals = sub[d].to_numpy()
            bx.scatter(np.full(len(vals), x0), vals, s=34, color=GCOL[g], marker=GMARK[g], alpha=0.55, zorder=3,
                       edgecolors="white", linewidths=0.6)
            m = np.median(vals)
            bx.plot([x0 - 0.09, x0 + 0.09], [m, m], color=GCOL[g], lw=3, zorder=4)
            bx.annotate(f"{m:+.1f}", (x0, m), xytext=(0, 7 if m >= 0 else -14), textcoords="offset points",
                        ha="center", fontsize=9, color=GCOL[g], fontweight="bold")
    bx.axhline(0, color="#52606d", lw=0.9)
    bx.set_xticks(np.arange(1, len(days)), [f"day {d}\n{PHASE.get(d, '')}" for d in days[1:]], fontsize=9.5)
    bx.set_xlim(0.45, len(days) - 0.45)
    bx.set_ylabel(f"change from day {base} (percentage points)", fontsize=10)
    bx.set_title(f"Change from day {base} (Baseline), per mouse", loc="left", fontsize=12.5, color="#1f3a5f",
                 fontweight="bold", pad=10)
    bx.grid(axis="y", color="#e4e7eb", lw=0.6)
    for a in (ax, bx):
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("HOT 안 움직임 % - 지금까지의 모든 HOT 날 (hot plate non-moving, the user's hand score, first 30 s)",
                 x=0.01, ha="left", fontsize=12, color="#1f3a5f")
    fig.text(0.01, 0.012, "One line / dot per mouse, thick = group median (Active group red circles, Passive group blue "
             "squares; 4 mice each). Shaded = morphine days. Descriptive only - no test before day 18.\n"
             f"Source: {src.relative_to(P).as_posix()} (values from assays_dayN.csv) -> "
             f"{out_csv.relative_to(P).as_posix()}", fontsize=8, color="#52606d", va="bottom")
    fig.tight_layout(rect=(0, 0.06, 1, 0.94))
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    print(out_png)
    print(out_csv)
    print(med.round(1).to_string())
    print(dmed.round(1).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
