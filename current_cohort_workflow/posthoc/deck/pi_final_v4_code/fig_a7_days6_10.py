r"""fig_a7_days6_10.py - PI deck slide A7 (p(lick), day 10 -> 11-13) with EVERY Yoked day 6-10 drawn.

User 2026-12-13 (on the A7 figure): "make this figure to see 6,7,8,9,10 all", then "and show me just 1 png file".

Same figure rule, data and marks as figs_A.fig_a7 (pi_final_v3\code, read only; imported in its own dev mode, so
nothing in pi_final_v3 or in the v4 deck figures is written):
  previous | new | both cohorts, one y axis, Active = red circle, Passive group = blue square (filled = previous,
  open = new), grey line = one yoke pair, group mean bar + line, amber band = days 11-13;
  black mark = yoke-pair exact sign-flip of the change from the reference day (Active day 10, Passive group day 5);
  blue mark = the Passive group vs its own day 5 (exact Wilcoxon signed-rank).
Only change: days 6, 7, 8, 9 are drawn between day 5 and day 10 (the v3 figure showed day 10 only).
  Days 6-10 = Yoked: a Passive-group mouse gets its partner's replay through an intraoral spout (no licking, its
  p(lick) is empty = NaN in the source table), so only the Active mice are drawn there (grey 'replay d6-10' band,
  as on slide A6 and in the v3 rule).
  Days 6-9 carry no mark: no test of this slide uses them (shown only); every drawn mark is asserted equal to the
  v3 mark of the same column (pi_final_v3\tables_A\sig_marks_A.csv).
Writes only deck\pi_final_v4\extra_20261213_A7_days6-10\ (the PNG, its marks, figure text, check).
Run (after posthoc_guard.py pins):
  <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 fig_a7_days6_10.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V3C = HERE.parent.parent / "pi_final_v3" / "code"
OUT = HERE.parent / "extra_20261213_A7_days6-10"
NAME = "A7_T2_day10_to_11-13_with_days6-10.png"
sys.argv = [sys.argv[0], "--dev", str(OUT), "A7_days6_10"]      # figs_A dev mode: its figures go to OUT only
sys.path.insert(0, str(V3C))
import figs_A as A  # noqa: E402

G, S, PLICK, T_BSG = A.G, A.S, A.PLICK, A.T_BSG
assert A.DEV and A.FIG == OUT and "onedrive" not in str(OUT).lower()

DAYS = [5, 6, 7, 8, 9, 10, 11, 12, 13]
YOKED = (6, 7, 8, 9, 10)
COL = {d: i for i, d in enumerate(DAYS)}
REPLAY = tuple(COL[d] for d in YOKED)                             # columns 1-5: the Passive group is not drawn


def fig_a7_days6_10():
    """fig_a7 with columns 5, 6, 7, 8, 9, 10, 11, 12, 13 (the marks, tests and label of fig_a7 at the new columns)"""
    vals = A.plick_vals(DAYS, replay_days=YOKED)
    fig, axs = G.figure(A.PL_YLAB, ylim=(-0.66, 1.42), ybounds=(0, 1), yticks=np.round(np.arange(0, 1.01, 0.2), 1),
                        xlabel="day (reference day: Active 10,\nPassive group 5)", geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, COL[11] - 0.5, COL[13] + 0.5)                  # days 11-13
        lay = G.draw(ax, pn, [str(d) for d in DAYS], vals, [f"day {d}" for d in DAYS], replay=REPLAY)
        G.mean_line_gaps(ax, lay)
        A.merge_replay_texts(ax, REPLAY)                          # one 'replay d6-10' text over the five columns
        lays.append(lay)
    A.rule_titles(axs, lays, "A7")
    for ax, lay in zip(axs, lays):
        for d in (11, 12, 13):
            i = COL[d]
            tid = f"p_lick|T2|{d}|between"
            A.rule_families_change(lay, i, {"Active": COL[10], "Passive": COL[5]}, "bsg", tid)
            ch = pd.concat([(PLICK[d] - PLICK[10])[[k for k in PLICK.index if S.GROUP[k] == "Active"]],
                            (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Passive"]]]).dropna()
            A.m_between("A7", ax, lay, i, f"day {d}", ch, f"bsg/{tid}", (T_BSG, tid, "p_head", "n"))
        spec = []
        for d in (11, 13):
            tid = f"p_lick|T2|{d}|within_Passive"
            dl = (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Passive"]].dropna()
            spec.append((COL[d], "Passive", f"day {d} Passive vs day 5", dl, f"bsg/{tid}", (T_BSG, tid, "p_head", "n")))
        A.stack_within("A7", ax, lay, spec)
    r11, r13 = T_BSG.loc["p_lick|T2|11|between"], T_BSG.loc["p_lick|T2|13|between"]
    both = lays[2]
    assert both.means[(COL[11], "Active")] > both.means[(COL[11], "Passive")]
    assert both.means[(COL[13], "Active")] > both.means[(COL[13], "Passive")]
    assert r11.effect > 0 and r13.effect > 0 and r11.n_pos > r11.n / 2 and r13.n_pos == r13.n
    # arrow tips: with 9 columns a column is ~55 % as wide as in v3, so the v3 'gap' tip (centre line, between the two
    # group means) put the arrow head on the day-11 markers (G.check: -0.32 pt); the tips go just below the lowest
    # Passive-group marker of days 11 and 13 instead (the group that fell, as the message says), the label text is v3's
    xs = (COL[11] + G.OFF, COL[13] + G.OFF)
    t1 = A.fit_label(axs[2], "A7", f"change from reference day\nlarger in Active: {A.kofn(r11.n_pos, r11.n)} yoke\n"
                                   f"pairs on day 11, {A.kofn(r13.n_pos, r13.n)} on day 13",
                     (COL[11] + 0.75, -0.36), starts=xs)
    for d, x in zip((11, 13), xs):
        G.arrow(axs[2], t1, G.tip(axs[2], both, COL[d], "below:Passive"), start=(float(x), -0.36))
    p0, n = A.floor_new("A7")
    A.key(fig, "A7", f"yoke-pair sign-flip; blue: Passive group vs day 5, exact Wilcoxon signed-rank; new cohort alone: "
                     f"smallest p {p0}")
    return A.done(fig, "A7", NAME), lays


def check_marks():
    """every drawn mark = the v3 mark of the same panel / column / test (the extra days change no statistic)"""
    v3 = pd.read_csv(A.TAB / "sig_marks_A.csv")
    v3 = v3[v3.slide == "A7"]
    new = pd.DataFrame(A.MARKS)
    keys = ["panel", "column", "kind", "test"]
    m = new.merge(v3, on=keys, how="outer", suffixes=("", "_v3"), indicator=True)
    assert (m["_merge"] == "both").all(), m[m["_merge"] != "both"][keys + ["_merge"]]
    assert np.allclose(m.p, m.p_v3, rtol=0, atol=1e-12) and (m.mark == m.mark_v3).all() and (m.n == m.n_v3).all()
    return m[keys + ["p", "p_v3", "mark", "mark_v3", "n", "n_v3"]]


if __name__ == "__main__":
    path, lays = fig_a7_days6_10()
    chk = check_marks()
    chk.to_csv(OUT / "check_marks_vs_v3.csv", index=False, encoding="utf-8")
    pd.DataFrame(A.MARKS).to_csv(OUT / "sig_marks.csv", index=False, encoding="utf-8")
    (OUT / "figure_text.json").write_text(json.dumps(A.FIGTEXT, ensure_ascii=False, indent=1), encoding="utf-8")
    cnt = []
    for lay in lays:
        for d in DAYS:
            pts = lay.pts[COL[d]]
            cnt.append(dict(panel=lay.panel, day=d, active=sum(g == "Active" for _, g, _, _ in pts),
                            passive_group=sum(g == "Passive" for _, g, _, _ in pts)))
    cnt = pd.DataFrame(cnt)
    cnt.to_csv(OUT / "drawn_mice_per_day.csv", index=False, encoding="utf-8")
    assert (cnt[cnt.day.isin(YOKED)].passive_group == 0).all()
    miss = [k for k in PLICK.index if S.GROUP[k] == "Active" and not np.isfinite(PLICK.loc[k, 9])]
    print("figure:", path)
    print("marks equal to v3:", len(chk), "rows")
    print(cnt[cnt.panel == "both"].to_string(index=False))
    print("Active without a day-9 value:", miss)
