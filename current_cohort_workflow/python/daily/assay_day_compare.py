#!/usr/bin/env python3
"""
assay_day_compare.py - TST, hot plate and Straub tail of two (or more) assay days side by side, per mouse (added
2026-11-23; user: "TST and HoT and STraub comparison with day 5 vs day 10"). Report only.
  TST        non-moving %, automatic, first 180 s (analysis/days/dayN/assays_dayN.csv, tst_pct_nonmoving)
  hot plate  non-moving %, the user's hand score, first 30 s (assays_dayN.csv, hot_pct_Non-moving) - the two measures
             the previous pipeline's dashboard shows; the other hot-plate behaviours are in the csv
  Straub     % of the first 5 min, final value (analysis/days/dayN/straub_dayN.csv straub_final_pct: automatic v9.1, or
             the user's hand score over the counting frames; a day rule in straub_video/final_rule_by_day.csv can
             change it - day 16: Straub time / all time, user 2026-11-29), on every day that has one (first = 9)
One line per mouse (Active red, Passive blue, as cohort_plots.py), thick = group median.
usage: python assay_day_compare.py --days 5 10   -> analysis/days/assay_compare_days5-10.png + .csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

T = Path(__file__).resolve().parent
P = T.parent
DAYS_DIR = P / "analysis" / "days"
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}
MICE = [(c, m) for c in ("9669m", "9670f") for m in ("black", "green1", "green2", "white")]



def filmed_elsewhere() -> dict:
    """{(kind, day filed): {day filmed}} for assay videos the user filed as another day (tst_video/name_fixes.csv,
    straub_video/name_fixes.csv; 2026-11-29: the day-15 TST + Straub = the day-16 data)"""
    import re as _re
    out = {}
    for nf, kind0 in ((P / "tst_video" / "name_fixes.csv", None), (P / "straub_video" / "name_fixes.csv", "Straub")):
        if not nf.exists():
            continue
        NF = pd.read_csv(nf, dtype=str, encoding="utf-8-sig").fillna("")
        for q in NF.itertuples():
            m = _re.search(r"day(\d+)", str(q.file), _re.I)
            try:
                dd = int(str(q.day).strip())
            except ValueError:
                continue
            kind = kind0 or str(getattr(q, "assay", "")).strip().upper()
            if m and int(m.group(1)) != dd:
                out.setdefault((kind, dd), set()).add(int(m.group(1)))
    return out


def claude_tst_days() -> set:
    """days with Claude's per-second TST score (assays_dayN.csv tst_source = 'claude'; 2026-11-29, day 16)"""
    out = set()
    for af in (P / "analysis" / "days").glob("day*/assays_day*.csv"):
        try:
            A = pd.read_csv(af, dtype=str).fillna("")
            if "tst_source" in A.columns and (A.tst_source == "claude").any():
                out.add(int(af.stem.replace("assays_day", "")))
        except (ValueError, OSError):
            continue
    return out


def tst_source_notes() -> dict:
    """2026-11-30 (4th check): {day: "Claude's per-second score (...)" / 'your hand score', with 'for k of n mice' on a
    mixed day} from assays_dayN.csv tst_source per mouse; days whose TST is automatic for every mouse are left out"""
    out = {}
    for af in (P / "analysis" / "days").glob("day*/assays_day*.csv"):
        d_ = af.stem.replace("assays_day", "")
        if not d_.isdigit() or af.parent.name != f"day{d_}":
            continue
        try:
            A = pd.read_csv(af, dtype=str).fillna("")
        except (ValueError, OSError):
            continue
        if "tst_source" not in A.columns or "tst_file" not in A.columns:
            continue
        A = A[A.tst_file != ""]
        n, kc, kh = len(A), int((A.tst_source == "claude").sum()), int((A.tst_source == "hand").sum())
        parts = (["Claude's per-second score" + (f" for {kc} of {n} mice" if kc < n else "") +
                  " (your examples: swing = non-moving)"] if kc else []) + \
                (["your hand score" + (f" for {kh} of {n} mice" if kh < n else "")] if kh else [])
        if parts:
            out[int(d_)] = " + ".join(parts) + (", automatic for the rest" if kc + kh < n else "")
    return out


def unreliable_tst_days() -> set:
    """days whose AUTOMATIC TST Claude judged not reliable (analysis/tst/tst_checks.csv, latest row per mouse-day says
    'needs a hand score' / 'not reliable') and that have no hand score yet (assays_dayN.csv tst_source); 2026-11-29"""
    f = P / "analysis" / "tst" / "tst_checks.csv"
    if not f.exists():
        return set()
    C = pd.read_csv(f, dtype=str, encoding="utf-8-sig").fillna("")
    last = {}
    for q in C.itertuples():
        try:
            last[(int(q.day), q.cage.strip(), q.mouse.strip())] = q.verdict.lower()
        except ValueError:
            continue
    out = set()
    for (d, c, m), v in last.items():
        if "needs a hand score" in v or "not reliable" in v:
            af = P / "analysis" / "days" / f"day{d}" / f"assays_day{d}.csv"
            if af.exists():
                A = pd.read_csv(af, dtype=str).fillna("")
                g = A[(A.cage == c) & (A["mouse"] == m)]
                if len(g) and g.tst_source.iloc[0] in ("hand", "claude"):     # 2026-11-29: Claude's score too
                    continue
            out.add(d)
    return out


def _rule_rows() -> dict:
    """last APPROVED row per day of straub_video/final_rule_by_day.csv - the row straub_day.final_rules() uses"""
    import csv as csv_
    f = P / "straub_video" / "final_rule_by_day.csv"
    out = {}
    if f.exists():
        with open(f, newline="", encoding="utf-8-sig") as fh:
            for q in csv_.DictReader(fh):
                try:
                    if str(q.get("approved", "") or "").strip():
                        out[int(str(q.get("day", "")).strip())] = q
                except ValueError:
                    continue
    return out


def floor_rule_days() -> set:
    """days whose rule row says tail_on_floor = 'no Straub' (2026-11-29, user, day 16)"""
    return {d for d, q in _rule_rows().items() if str(q.get("tail_on_floor", "")).strip().lower() == "no straub"}


def vertical_rule_days() -> set:
    """days whose rule row ALSO says vertical_body = 'no Straub' (2026-11-29 later, user, day 16)"""
    return {d for d, q in _rule_rows().items() if str(q.get("tail_on_floor", "")).strip().lower() == "no straub"
            and str(q.get("vertical_body", "")).strip().lower() == "no straub"}

def groups():
    G = pd.read_csv(P / "cohort_manifest.csv", dtype=str).fillna("")
    return {(r.cage_folder, r.mouse): r.group for r in G.itertuples()}


def collect(days):
    G, rows = groups(), []
    for d in sorted(set(days) | set(range(min(days), max(days) + 1))):
        f = DAYS_DIR / f"day{d}" / f"assays_day{d}.csv"
        if d in days and f.exists():
            A = pd.read_csv(f, dtype={"cage": str})
            for _, r in A.iterrows():
                for meas, col in (("TST non-moving (%)", "tst_pct_nonmoving"), ("Hot plate non-moving (%)", "hot_pct_Non-moving")):
                    v = pd.to_numeric(r.get(col), errors="coerce")
                    if pd.notna(v):
                        rows.append(dict(day=d, cage=r.cage, mouse=r.mouse, group=G.get((r.cage, r.mouse), ""), measure=meas,
                                         value=float(v), source=f"analysis/days/day{d}/assays_day{d}.csv"))
        s = DAYS_DIR / f"day{d}" / f"straub_day{d}.csv"
        if s.exists():
            S = pd.read_csv(s, dtype={"cage": str})
            for _, r in S.iterrows():
                v = pd.to_numeric(r.get("straub_final_pct"), errors="coerce")
                if pd.isna(v):
                    v = pd.to_numeric(r.get("auto_straub_pct"), errors="coerce")
                if pd.notna(v):
                    rows.append(dict(day=d, cage=r.cage, mouse=r.mouse, group=G.get((r.cage, r.mouse), ""),
                                     measure="Straub tail (%)", value=float(v), source=f"analysis/days/day{d}/straub_day{d}.csv"))
    return pd.DataFrame(rows)


def panel(ax, D, meas, days, first):
    g = D[D.measure == meas]
    dd = sorted(int(x) for x in g.day.unique()) if len(g) else []
    ax.set_title(meas.replace(" (%)", ""), loc="left", fontsize=12, color="#1f3a5f", fontweight="bold", pad=10)
    if not dd:
        ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", va="center", color="#7b8794")
        ax.set_xticks([]); ax.set_yticks([])
        return
    xs = {d: i for i, d in enumerate(dd)}
    ends = []                                     # (label x, y, text, colour): spread below so they do not overlap
    for c, m in MICE:
        h = g[(g.cage == c) & (g.mouse == m)].sort_values("day")
        if h.empty:
            continue
        col = GCOL.get(h.group.iloc[0], "#7b8794")
        x = [xs[d] for d in h.day] if len(dd) > 1 else [xs[d] + (0.06 if h.group.iloc[0] == "Passive" else -0.06) for d in h.day]
        ax.plot(x, h.value, "-o", color=col, alpha=0.45, lw=1.2, ms=4, zorder=2)
        lx = x[-1] + 0.06 if len(dd) > 1 else xs[h.day.iloc[-1]] + (0.16 if h.group.iloc[0] == "Passive" else -0.32)
        ends.append([lx, float(h.value.iloc[-1]), f"{c[-1]}{m}", col])
    for lx in sorted({round(e[0], 3) for e in ends}):
        L = sorted((e for e in ends if round(e[0], 3) == lx), key=lambda e: e[1])
        for k in range(1, len(L)):
            L[k][1] = max(L[k][1], L[k - 1][1] + 3.6)    # at least 3.6 percentage points apart
        for x_, y_, t_, c_ in L:
            ax.text(x_, y_, t_, fontsize=7, color=c_, va="center",
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.75))
    for grp, col in GCOL.items():
        M = g[g.group == grp].groupby("day").value.median()
        if len(M):
            ax.plot([xs[d] for d in M.index], M.values, "-o", color=col, lw=3, ms=7, zorder=3, label=f"{grp} group median")
    ax.set_xticks(range(len(dd)))
    ax.set_xticklabels([f"day {d}" for d in dd])
    ax.set_xlim(-0.4, len(dd) - 0.4 + 0.35)
    ax.set_ylim(0, 105)
    ax.set_ylabel("% of time")
    ax.grid(axis="y", color="#e4e7eb", lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    if first:
        ax.legend(fontsize=8, frameon=False, loc="lower right")
    kind = "Straub" if meas.startswith("Straub") else ("TST" if meas.startswith("TST") else "HOT")
    fe = filmed_elsewhere()                                   # 2026-11-29: day-16 TST + Straub filmed on day 15
    moved = [f"day {d} = videos filmed on day {', '.join(map(str, sorted(fe[(kind, d)])))} (your instruction)"
             for d in dd if (kind, d) in fe]
    if kind == "TST":                                         # 2026-11-29: automatic TST judged not reliable
        moved += [f"day {d} = automatic, NOT reliable (being re-scored)" for d in dd if d in unreliable_tst_days()]
        moved += [f"day {d} = {t}" for d, t in sorted(tst_source_notes().items()) if d in dd]   # 2026-11-30: per mouse
    if moved and not meas.startswith("Straub"):
        ax.set_xlabel(chr(10).join(moved), fontsize=8.5, color="#52606d")
    if meas.startswith("Straub"):
        notes = ["Straub was recorded from day 9 (no day-5 baseline)"] if set(dd) != set(days) else []
        notes += moved
        rd = [d for d in dd if d in floor_rule_days()]          # 2026-11-29: per-day rule (user, day 16)
        rv = [d for d in rd if d in vertical_rule_days()]       # 2026-11-29 (later): rearing / grooming too
        if rv:
            notes.append("day " + ", ".join(map(str, rv)) + ": tail on the floor + rearing / grooming = no Straub")
            notes.append("(Straub time / all time, your rule 11-29)")
            if [d for d in dd if d not in rv]:                    # 2026-11-29 (day-16 check)
                notes.append("not the same measure: day " + ", ".join(map(str, [d for d in dd if d not in rv])) +
                             " = % of counted frames")
        if [d for d in rd if d not in rv]:
            notes.append("day " + ", ".join(map(str, [d for d in rd if d not in rv])) +
                         ": tail on the floor = no Straub (your rule 11-29)")
        if notes:
            ax.set_xlabel(chr(10).join(notes), fontsize=8.5, color="#52606d")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--days", type=int, nargs="+", required=True)
    a = ap.parse_args(argv)
    days = sorted(a.days)
    D = collect(days)
    tag = f"days{'-'.join(map(str, days))}"
    out_csv, out_png = DAYS_DIR / f"assay_compare_{tag}.csv", DAYS_DIR / f"assay_compare_{tag}.png"
    D.to_csv(out_csv, index=False, encoding="utf-8-sig")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.4))
    for k, meas in enumerate(("TST non-moving (%)", "Hot plate non-moving (%)", "Straub tail (%)")):
        panel(axes[k], D, meas, days, k == 0)
    hand = D[(D.measure == "Straub tail (%)")].copy()
    hand_txt = ""                                 # 2026-11-23 (review): the Straub source is read from the tables
    srcs = []
    for d in sorted(hand.day.unique()) if len(hand) else []:
        S = pd.read_csv(DAYS_DIR / f"day{d}" / f"straub_day{d}.csv", dtype={"cage": str})
        if "straub_final_source" in S:
            srcs += [f"{r.cage} {r.mouse} d{d}" for r in S.itertuples() if str(r.straub_final_source).startswith("hand")]
    if srcs:
        hand_txt = ", your hand score: " + ", ".join(srcs)
    import textwrap                                # 2026-11-30: a long title (many days) wraps instead of running off
    title_ = (f"Assays: day {' vs day '.join(map(str, days))} (TST automatic 3 min" + "".join(
        f", day {d}: " + t.replace(" (your examples: swing = non-moving)", "") for d, t in sorted(tst_source_notes().items())
        if d in days) + " · hot plate your hand score 30 s · "
              f"Straub automatic 5 min{hand_txt})")
    lines_ = textwrap.wrap(title_, 180) or [title_]
    fig.suptitle("\n".join(lines_), fontsize=11, color="#1f3a5f", x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94 - 0.025 * (len(lines_) - 1)))
    fig.savefig(out_png, dpi=120)
    plt.close(fig)
    print(out_png)
    print(out_csv)
    for meas in ("TST non-moving (%)", "Hot plate non-moving (%)", "Straub tail (%)"):
        g = D[D.measure == meas]
        if len(g):
            med = g.groupby(["day", "group"]).value.median().round(1)
            print(f"  {meas}: " + "; ".join(f"day {d} {grp} {v:g}" for (d, grp), v in med.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
