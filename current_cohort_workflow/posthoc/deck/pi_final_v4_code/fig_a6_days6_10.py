r"""fig_a6_days6_10.py - PI deck slide A6 (p(lick), day 5 -> the Yoked days) with EVERY Yoked day 6-10.

User 2026-12-13, on the A6 figure (days 5 -> 6, 7, 8): "I need this in 6,7,8,910".
Same rule and data as figs_A.fig_a6 (pi_final_v3\code, read only; imported in its own dev mode, so nothing in
pi_final_v3 or in the v4 deck figures is written):
  columns = days 5, 6, 7, 8, 9, 10; days 6-10 = Yoked: only the Active mice are drawn (the Passive group gets its
  partner's replay through an intraoral spout: no own licks, its p(lick) is empty in the source table).
Marks (red) = the Active change from day 5, exact Wilcoxon signed-rank, one short red bracket over each day column
(the v4.1 short coloured brackets; five long day-5 brackets stacked would not fit the panel).
  days 6, 7, 8 = the registered tests (behaviour_stopglm tests.csv p_lick|T1|d|within_Active; asserted equal, and
  equal to the v3 marks of slide A6);
  days 9, 10 = the same test, NOT registered (added 2026-12-13), no correction (as the registered 6-8 marks).
Writes only deck\pi_final_v4\extra_20261213_A6_days6-10\ (the PNG, its marks, figure text, checks).
Run (after posthoc_guard.py pins):
  <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 fig_a6_days6_10.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V3C = HERE.parent.parent / "pi_final_v3" / "code"
OUT = HERE.parent / "extra_20261213_A6_days6-10"
NAME = "A6_T1_day5_to_6-10.png"
sys.argv = [sys.argv[0], "--dev", str(OUT), "A6_days6_10"]      # figs_A dev mode: its figures go to OUT only
sys.path.insert(0, str(V3C))
import figs_A as A  # noqa: E402

G, S, PLICK, T_BSG = A.G, A.S, A.PLICK, A.T_BSG
assert A.DEV and A.FIG == OUT and "onedrive" not in str(OUT).lower()
DAYS = [5, 6, 7, 8, 9, 10]
YOKED = (6, 7, 8, 9, 10)
REPLAY = (1, 2, 3, 4, 5)


def short_brackets(slide, ax, lay, specs):
    """figs_A.stack_within without a black mark in the column (A6 has no Active vs Passive-group test): each short
    group-colour bracket sits just above the data of its column (as figs_A.v41_marks); exact signed-rank of the
    per-mouse changes; a registered test is asserted equal (figs_A._reg)"""
    for j, g, col, delta, test, reg in specs:
        y = A.y_above(ax, j - G.OFF - 0.2, j + G.OFF + 0.2, pad_pt=5.5)
        p, n, fl = G.within_signrank(delta, g, lay.panel)
        A._reg(slide, lay, p, n, reg)
        G.stars_group(ax, lay, j, g, p, y=y, what=f"{g}: column 0 -> {j}")
        A._row(slide, lay, col, f"within_{g}", test, p, n, fl)


def merge_replay_texts_at(ax, cols, x):
    """figs_A.merge_replay_texts with the one band text at x (data units): the middle of days 6-10 is day 8, where the
    label's day-8 arrow runs, so the text sits over day 7, between the two arrows (as on the v3 slide)"""
    txts = [b for b in G.BOXES if b[0] is ax and b[2] == "band label"]
    assert len(txts) == len(cols), (len(txts), cols)
    y, s = txts[0][1].get_position()[1], txts[0][1].get_text()
    for b in txts:
        b[1].remove()
        G.BOXES.remove(b)
    t = ax.text(x, y, s, ha="center", va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT, fontweight="bold",
                linespacing=1.05, zorder=6)
    G.BOXES.append((ax, t, "band label"))
    return t


def fig_a6_days6_10():
    vals = A.plick_vals(DAYS, replay_days=YOKED)
    fig, axs = G.figure(A.PL_YLAB, ylim=(-0.62, 1.42), ybounds=(0, 1), yticks=np.round(np.arange(0, 1.01, 0.2), 1),
                        xlabel="day")
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band_over(ax, 0.5, 5.5)                                  # the slide is about the Yoked days
        lay = G.draw(ax, pn, [str(d) for d in DAYS], vals, [f"day {d}" for d in DAYS], replay=REPLAY)
        G.mean_line_gaps(ax, lay)
        merge_replay_texts_at(ax, REPLAY, 2.0)                     # over day 7
        lays.append(lay)
    A.rule_titles(axs, lays, "A6")
    for ax, lay in zip(axs, lays):
        spec = []
        for j, d in enumerate(YOKED, start=1):
            delta = (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Active"]].dropna()
            tid = f"p_lick|T1|{d}|within_Active"
            if tid in T_BSG.index:
                spec.append((j, "Active", f"day 5 -> {d}", delta, f"bsg/{tid}", (T_BSG, tid, "p_head", "n")))
            else:
                spec.append((j, "Active", f"day 5 -> {d}", delta, f"added_20261213/{tid} (not registered)", None))
        short_brackets("A6", ax, lay, spec)
    r6, r8 = T_BSG.loc["p_lick|T1|6|within_Active"], T_BSG.loc["p_lick|T1|8|within_Active"]
    both = lays[2]
    assert both.means[(1, "Active")] > both.means[(0, "Active")] and both.means[(3, "Active")] > both.means[(0, "Active")]
    t = A.fit_label(axs[2], "A6", f"p(lick) up from day 5 in Active:\n{A.kofn(r6.n_pos, r6.n)} mice on day 6,\n"
                                  f"{A.kofn(r8.n_pos, r8.n)} on day 8", (1.7, -0.33), starts=(0.72, 2.72))
    G.arrow(axs[2], t, G.tip(axs[2], both, 1, "below:Active"), start=(0.72, -0.33))
    G.arrow(axs[2], t, G.tip(axs[2], both, 3, "below:Active"), start=(2.72, -0.33))
    p0, n = A.floor_new("A6")
    A.key(fig, "A6", f"red: Active vs day 5, exact Wilcoxon signed-rank (days 9-10: added); new cohort alone "
                     f"({n} mice): smallest p {p0}")
    return A.done(fig, "A6", NAME)


def check_marks():
    """the day 6-8 marks = the registered tests and the v3 A6 marks (same panel, column, p, n)"""
    v3 = pd.read_csv(A.TAB / "sig_marks_A.csv")
    v3 = v3[v3.slide == "A6"].set_index(["panel", "column"])
    new = pd.DataFrame(A.MARKS)
    rows = []
    for _, r in new.iterrows():
        k = (r.panel, r.column)
        reg = k in v3.index
        if reg:
            assert abs(r.p - v3.loc[k, "p"]) < 1e-12 and int(r.n) == int(v3.loc[k, "n"]), (k, r.p, v3.loc[k, "p"])
        rows.append(dict(panel=r.panel, column=r.column, p=r.p, mark=r.mark, n=int(r.n),
                         registered=reg, v3_p=float(v3.loc[k, "p"]) if reg else np.nan))
    out = pd.DataFrame(rows)
    assert out.registered.sum() == 9 and (~out.registered).sum() == 6, out   # 3 panels x (days 6-8 | days 9-10)
    return out


if __name__ == "__main__":
    path = fig_a6_days6_10()
    chk = check_marks()
    chk.to_csv(OUT / "marks_and_check_vs_v3.csv", index=False, encoding="utf-8")
    (OUT / "figure_text.json").write_text(json.dumps(A.FIGTEXT, ensure_ascii=False, indent=1), encoding="utf-8")
    print("figure:", path)
    print(chk.to_string(index=False))
    for d in YOKED:
        dl = (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Active"]].dropna()
        print(f"day {d}: Active n {len(dl)}, up {int((dl > 0).sum())}, down {int((dl < 0).sum())}, "
              f"mean change {dl.mean():+.3f}")
