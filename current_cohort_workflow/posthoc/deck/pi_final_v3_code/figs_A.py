r"""figs_A.py - final PI deck v3, PART A (behaviour): one PNG per slide (12.3 x 5.3 in, 200 dpi) + spec_A.json.

Run (after posthoc_guard.py pins):
  <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 figs_A.py
Steps: compute_A.main() (the one-cohort tests that are new in Part A) -> figures A2-A14 + A7m + A9m -> spec_A.build()
(EN + KR titles, messages, highlight text, notes; every number a placeholder rendered from a table) -> check_A.py
(separately) asserts every number, figure label and significance mark against the source tables.
Dev mode (layout iteration only, writes nothing in the deck folder): figs_A.py --dev <out folder> [slide ...].

THE UNIFORM FIGURE RULE on every result figure (user 2026-12-10: "please do not make different plots in one deck the
format or rule should be same so people can understand... and put arrow where to see"; code\fig_grammar.py,
FIGURE_RULES.md): previous | new | both cohorts together, one y axis, one marker per mouse (Active red circle, Passive
group blue square; filled = previous, open = new), grey line = one yoke pair, group mean bar + line, amber band + arrow +
label box at the place the message is about, one legend row; yoked days 6-10 = grey replay band, the Passive group is
not drawn there (its thick mean line is not drawn across it either: fig_grammar.mean_line_gaps; A4 draws the drops
DELIVERED to the Passive group by replay = the design check). The minute-by-minute slides (A7m, A10, A9m) use the
time-course variant of the rule (fig_grammar rule 11). Rule 10 (user 2026-12-10: "all plots need to have statistics
with * or ** or *** and ns.. mark together"): every compared column of every panel carries the mark of the slide's own
test, computed here from the values that test uses (Active vs Passive group = yoke-pair exact sign-flip; a change inside
one group = exact signed-rank); in the both-cohorts panel it is asserted equal to the registered headline p of the
notes; every mark is written to tables_A\sig_marks_A.csv and check_A.py recomputes it from the source tables. One key
line under the legend names the test; the new cohort alone (4 yoke pairs) cannot go below p 0.125.
While drawing: the grey yoke-pair lines reproduce the registered pair d of every column (rule_families), every arrow /
label box / mark / bracket is asserted clear of the data and of each other (fig_grammar.check, check_sig).
Reads only the source analyses (SOURCES in spec_A.py). Writes only deck\pi_final_v3\ (figs_A, tables_A, spec_A.json).
Term (user 2026-12-10, glossary deck\PI_TERMS_20261210\terms.csv): 'yoke pair' is the user's name of the design unit.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402,F401  (figure text record)
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fmt_A as F  # noqa: E402
import compute_A  # noqa: E402
import stats_A as S  # noqa: E402
import arrow_clear as AC  # noqa: E402
import fig_grammar as G  # noqa: E402  (THE UNIFORM FIGURE RULE)

ROOT = HERE.parent
DEV = "--dev" in sys.argv
import os  # noqa: E402  (v4.1 switches; without them every figure is byte-identical to v3)
V41 = os.environ.get("PI_V4_WITHIN") == "1"      # v4.1 (user 12-12): red / blue within-group marks (WITHIN_MARKS RULES)
V41_OUT = os.environ.get("PI_V4_TAB_OUT")        # v4.1: folder for the within tables, marks and figure text (dev mode)
W41, W41P, W41M = [], [], []                     # v4.1 within tests: both-cohorts rows / every panel / per-mouse changes
FIG = Path(sys.argv[sys.argv.index("--dev") + 1]) if DEV else ROOT / "figs_A"
ONLY = set(sys.argv[sys.argv.index("--dev") + 2:]) if DEV else set()
TAB = ROOT / "tables_A"
FIG.mkdir(parents=True, exist_ok=True)
assert "onedrive" not in str(ROOT).lower()
PH = S.PH
BEH = PH / "COMBINED" / "PI_ONE_COHORT_20261209" / "behaviour"
BSG = PH / "COMBINED" / "TRANSITION_TRAJECTORIES_20261209" / "behaviour_stopglm"
MIC = PH / "COMBINED" / "ONE_COHORT_EXTRA_20261209" / "microstructure"
REENG = PH / "NEXT_LEVEL_20261207" / "REENG"
MINP = PH / "COMBINED" / "TRANSITION_MINUTES_20261210"
LPP = PH / "COMBINED" / "LICK_PUPIL_PATTERNS_20261210" / "tables"            # deck v3 12-11 (H10, within-session)
DIP = PH / "COMBINED" / "DROP_INTERVAL_20261212" / "tables"                  # deck v3.1 12-12 (interval between drops)
PLAN = PH / "deck" / "PI_ADD_TRANSITIONS_20261210" / "marks_pvalues.csv"      # the marks of slides A / C as planned
D07 = {"new": PH / "FXD" / "D07" / "d07_day11_within_session.csv",
       "prev": PH / "PREV_new_methods" / "D07" / "d07_day11_within_session.csv"}

plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 13, "axes.unicode_minus": True,
    "axes.edgecolor": "#8C8C8C", "axes.linewidth": 0.9, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white"})

LABELS = {}            # slide -> annotation strings drawn on the figure (check_A re-builds the ones with numbers)
MARKS = []             # rule 10: one row per drawn significance mark (check_A recomputes each from the sources)
FIGTEXT = {}           # every text drawn on each figure (make_pi_final_v3.py checks the wording on it)
T_BEH = pd.read_csv(BEH / "tests.csv").set_index("test_id")
T_BSG = pd.read_csv(BSG / "tests.csv").set_index("test_id")
T_MIC = pd.read_csv(MIC / "tests.csv").set_index("test_id")
T_LP = pd.read_csv(LPP / "tests.csv").set_index("test_id")
T_DI = pd.read_csv(DIP / "tests.csv").set_index("test_id")


def T_A():
    return pd.read_csv(TAB / "tests_A.csv").set_index("test_id")


def DIRS():
    return pd.read_csv(TAB / "cohort_directions.csv").assign(key=lambda d: d.src + "/" + d.test_id).set_index("key")


def famd(src, tid):
    path = {"beh": BEH / "family_values.csv", "bsg": BSG / "family_values.csv", "mic": MIC / "family_values.csv",
            "A": TAB / "family_A.csv", "lp": LPP / "family_values.csv", "di": DIP / "family_values.csv"}[src]
    f = pd.read_csv(path)
    out = f[f.test_id == tid][["family", "cohort", "d"]]
    assert len(out) > 0, (src, tid)
    return out


def mvals(tid, path=BEH / "mouse_values.csv"):
    m = pd.read_csv(path)
    out = m[m.test_id == tid].set_index("mouse_key").value
    assert len(out) > 0, tid
    return out


CMD = pd.read_csv(S.CMD)


def cmd_mean(meas, days):
    return CMD[CMD.day.isin(days)].groupby("mouse_key")[meas].mean()


MDV = pd.read_csv(BSG / "mouse_day_values.csv")
PLICK = MDV.pivot_table(index="mouse_key", columns="day", values="p_lick", aggfunc="first")
PH_CATS = ["Base-\nline\nd3-5", "Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
PH_KEYS = ["Baseline", "Yoked", "EqualAccess", "Withdrawal", "Re-exposure"]
PH_UNITS = ["Baseline", "Yoked", "Equal Access", "day 14", "day 17"]
PH_DAYS = {"Baseline": [3, 4, 5], "Yoked": [6, 7, 8, 9, 10], "EqualAccess": [11, 12, 13],
           "Withdrawal": [14, 15, 16], "Re-exposure": [17, 18]}
PH_NAME = {"Baseline": "Baseline", "Yoked": "Yoked", "EqualAccess": "Equal Access", "Withdrawal": "Withdrawal",
           "Re-exposure": "Re-exposure"}


# ------------------------------------------------------------------------------------------------ small helpers
def lab(slide, s):
    LABELS.setdefault(slide, []).append(s)
    return s


def kofn(k, n):
    return f"{F.f_i(k)} of {F.f_i(n)}"


def save(fig, name):
    p = FIG / name
    fig.canvas.draw()
    FIGTEXT[name] = [t.get_text() for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    fig.savefig(p, dpi=G.DPI)
    plt.close(fig)
    return p


def rule_families(lay, i, src, tid):
    """rule 4 = the pairing of the statistics: at column i of a panel, the yoke-pair d of the DRAWN values (Active -
    mean of its drawn Passive-group partners) equals the registered family table, pair by pair (asserted)"""
    got = G.family_d(lay, i)
    f = famd(src, tid)
    if lay.panel != "both":
        f = f[f.cohort == lay.panel]
    want = f.set_index("family").d
    assert sorted(got) == sorted(want.index), (tid, lay.panel, sorted(got), sorted(want.index))
    for k, v in got.items():
        assert abs(v - float(want[k])) < 1e-6, (tid, lay.panel, k, v, float(want[k]))
    return len(got)


def rule_families_change(lay, i, ref, src, tid):
    """rule 4 for a change test drawn as levels: the change from the reference column(s) ref = {group: column} of the
    DRAWN values reproduces the registered pair d (Active change - mean change of its Passive-group partners)"""
    got = {}
    for fam in S.FAM_ORDER:
        g = S.FAM[S.FAM.pair == fam]
        a = [k for k in g[g.group == "Active"].mouse_key if k in lay.vals[i] and k in lay.vals[ref["Active"]]]
        ps = [lay.vals[i][k] - lay.vals[ref["Passive"]][k] for k in g[g.group == "Passive"].mouse_key
              if k in lay.vals[i] and k in lay.vals[ref["Passive"]]]
        if a and ps:
            got[fam] = (lay.vals[i][a[0]] - lay.vals[ref["Active"]][a[0]]) - float(np.mean(ps))
    f = famd(src, tid)
    if lay.panel != "both":
        f = f[f.cohort == lay.panel]
    want = f.set_index("family").d
    assert sorted(got) == sorted(want.index), (tid, lay.panel)
    assert all(abs(got[k] - float(want[k])) < 1e-6 for k in got), (tid, lay.panel)


def rule_titles(axs, lays, slide):
    """rule 1: titles + count subtitles; the subtitles are figure labels (check_A.py re-counts them from the sources)"""
    for s in G.titles(axs, lays):
        lab(slide, s)


def key(fig, slide, test):
    """rule 10: THE key line right under the legend row (fig_grammar.sig_key), asserted inside the figure and clear of
    every panel title / subtitle; recorded as a figure label (check_A.py re-builds it)"""
    fig.canvas.draw()
    lg = fig.legends[0].get_window_extent()
    t = G.sig_key(fig, test, y=(lg.y0 - 1.0 * fig.dpi / 72.0) / fig.bbox.height)
    fig.canvas.draw()
    kb = t.get_window_extent()
    assert kb.x0 >= 2 and kb.x1 <= fig.bbox.width - 2, (slide, "key line wider than the figure")
    tops = []
    for ax in fig.axes:
        for tt in [ax.title] + [x for x in ax.texts if x.get_transform() == ax.transAxes and x.get_position()[1] > 1]:
            if tt.get_text().strip():
                tops.append(tt.get_window_extent().y1)
    assert not tops or kb.y0 >= max(tops) + 2.0 * fig.dpi / 72.0, (slide, "key line touches a panel title",
                                                                     kb.y0, max(tops))
    lab(slide, t.get_text())
    return t


def merge_replay_texts(ax, cols):
    """several neighbouring replay columns (A6: days 6, 7, 8): one band text at their middle instead of one per column"""
    txts = [b for b in G.BOXES if b[0] is ax and b[2] == "band label"]
    assert len(txts) == len(cols), (len(txts), cols)
    t0 = txts[0][1]
    y, s = t0.get_position()[1], t0.get_text()
    for b in txts:
        b[1].remove()
        G.BOXES.remove(b)
    t = ax.text((min(cols) + max(cols)) / 2, y, s, ha="center", va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT,
                fontweight="bold", linespacing=1.05, zorder=6)
    G.BOXES.append((ax, t, "band label"))
    return t


def zero_line(ax):
    """a thin dashed 0 line on panels whose y is a change (not data: no gid)"""
    ax.axhline(0, color=G.SPINE, lw=0.9, ls=(0, (4, 3)), zorder=0.6)


def y_above(ax, x0, x1, pad_pt=4.0, axes=None):
    """data y just above every data marker and data line (yoke-pair lines, mean bars / lines, curves, CI edges) that
    lies within x0..x1 (data units) of ax - or of all the panels given (one y axis: the same display height) - + pad_pt"""
    fig = ax.figure
    fig.canvas.draw()
    k = fig.dpi / 72.0
    top = -1e18
    for a in (axes or [ax]):
        X0, X1 = sorted((a.transData.transform((x0, 0))[0], a.transData.transform((x1, 0))[0]))
        for q in AC.marker_outlines(a):
            sel = q[(q[:, 0] >= X0) & (q[:, 0] <= X1)]
            if len(sel):
                top = max(top, float(sel[:, 1].max()))
        for xy, hw in G._data_lines_px(a):
            for (ax_, ay), (bx, by) in zip(xy[:-1], xy[1:]):
                lo, hi = max(min(ax_, bx), X0), min(max(ax_, bx), X1)
                if lo > hi:
                    continue
                for xx in (lo, hi):
                    yy = ay if bx == ax_ else ay + (xx - ax_) / (bx - ax_) * (by - ay)
                    top = max(top, yy + hw)
    assert top > -1e17, "no data in the range"
    return float(ax.transData.inverted().transform((0, top + pad_pt * k))[1])


def fit_label(ax, slide, text, xy, starts=()):
    """G.label at xy, moved sideways (only) so the box lies inside its panel with 3 pt to spare; every arrow start x in
    starts must then lie inside the box (asserted by G.arrow too). The text is a figure label (check_A re-builds it)."""
    t = G.label(ax, lab(slide, text), xy)
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    bb, ab = t.get_bbox_patch().get_window_extent(), ax.get_window_extent()
    dx = 0.0
    if bb.x0 < ab.x0 + 3 * k:
        dx = ab.x0 + 3 * k - bb.x0
    elif bb.x1 > ab.x1 - 3 * k:
        dx = ab.x1 - 3 * k - bb.x1
    if dx:
        px = ax.transData.transform(xy)
        t.set_position(tuple(ax.transData.inverted().transform((px[0] + dx, px[1]))))
        ax.figure.canvas.draw()
        bb = t.get_bbox_patch().get_window_extent()
    for x in starts:
        sx = ax.transData.transform((x, xy[1]))[0]
        assert bb.x0 + 6 < sx < bb.x1 - 6, (slide, "arrow start outside its label box", x, text[:30])
    return t


# ------------------------------------------------------------------------------------------------ rule 10 marks
def _row(slide, lay, col, kind, test, p, n, fl, p_raw=None):
    """one drawn mark (p = the value the mark shows: BH-adjusted where the slide says so; p_raw = before BH)"""
    MARKS.append(dict(slide=slide, panel=lay.panel, column=col, kind=kind, test=test, p=float(p), mark=G.sig_text(p),
                      n=int(n), p_floor=float(fl), p_raw=float(p if p_raw is None else p_raw)))


def _reg(slide, lay, p, n, reg):
    """the both-cohorts mark = the registered headline p (and n) of the notes (asserted)"""
    if lay.panel == "both" and reg is not None:
        tab, tid, fp, fn = reg
        assert abs(p - float(tab.loc[tid, fp])) < 1e-12, (slide, tid, p, float(tab.loc[tid, fp]))
        assert n == int(tab.loc[tid, fn]), (slide, tid, n, tab.loc[tid, fn])


def m_between(slide, ax, lay, i, col, v, test, reg, y=None):
    """Active vs Passive group at column i: yoke-pair exact sign-flip of the per-mouse values v the test uses"""
    p, n, fl = G.family_sign_flip(v, lay.panel)
    _reg(slide, lay, p, n, reg)
    if y is None:                                     # above every data mark / line in the bracket's x-span
        y = y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5)
    t = G.stars(ax, lay, i, p, y=y, what=test)
    _row(slide, lay, col, "between", test, p, n, fl)
    return t


def m_within(slide, ax, lay, i, j, col, group, delta, test, reg, y=None):
    """a change inside one group from column i to column j: exact signed-rank of the per-mouse changes delta"""
    p, n, fl = G.within_signrank(delta, group, lay.panel)
    _reg(slide, lay, p, n, reg)
    t = G.stars_within(ax, lay, i, j, group, p, y=y, what=test)
    _row(slide, lay, col, f"within_{group}", test, p, n, fl)
    return t


def m_group(slide, ax, lay, i, col, group, delta, test, reg, y=None):
    """one group's drawn change at column i against 0: exact signed-rank"""
    p, n, fl = G.within_signrank(delta, group, lay.panel)
    _reg(slide, lay, p, n, reg)
    t = G.stars_group(ax, lay, i, group, p, y=y, what=test)
    _row(slide, lay, col, f"within_{group}", test, p, n, fl)
    return t


def m_span(slide, ax, lay, i, j, col, v, test, reg, y=None):
    """Active vs Passive group on the change from column i to column j: yoke-pair exact sign-flip of the changes v"""
    p, n, fl = G.family_sign_flip(v, lay.panel)
    _reg(slide, lay, p, n, reg)
    t = G.stars_span(ax, lay, i, j, p, y=y, what=test)
    _row(slide, lay, col, "between_change", test, p, n, fl)
    return t


def m_window(slide, ax, lay, x0, x1, col, v, test, reg, y):
    """time course: Active vs Passive group in a minute window, yoke-pair exact sign-flip of the per-mouse window means"""
    p, n, fl = G.family_sign_flip(v, lay.panel)
    _reg(slide, lay, p, n, reg)
    t = G.window_stars(ax, x0, x1, p, y, what=test)
    _row(slide, lay, col, "between_window", test, p, n, fl)
    return t


def floor_new(slide):
    """the smallest possible p of the new-cohort panel's marks of this slide (4 yoke pairs / 4 mice: 2 / 2^4)"""
    rows = [r for r in MARKS if r["slide"] == slide and r["panel"] == "new"]
    assert rows, slide
    fl, n = min(r["p_floor"] for r in rows), max(r["n"] for r in rows)
    assert abs(fl - 2.0 / 2 ** n) < 1e-12, (slide, fl, n)          # the floor of the largest n (no zero, no tie)
    return F.f_m(fl), n


def key_between(fig, slide, what):
    """the key line of a slide whose marks are Active vs Passive group (what = the test in a few words)"""
    p0, n = floor_new(slide)
    return key(fig, slide, f"{what}; new cohort alone ({n} pairs): smallest p {p0}")


def done(fig, slide, name):
    G.check(fig, slide)
    G.check_sig(fig, slide)
    return save(fig, name)


def want(slide):
    return not ONLY or slide in ONLY


# ================================================================================================ v4.1 within-group marks
# user 2026-12-12: "can we also compare across days? ... but active baseline vs equal access sth like this", then "not
# just 하루씩 그림 6장에 빨강 · 파랑 별 넣기 but also all others as well having 빨강 · 파랑 별 if necessary"
# (COMBINED\WITHIN_MARKS_20261212\RULES.md and DAILY_TRAJECTORY_20261212\RULES_v3.md, sealed before these results)
SPEC7 = [(1, "Active"), (2, "Active"), (3, "Active"), (4, "Active"), (2, "Passive"), (3, "Passive"), (4, "Passive")]


def v41_marks(slide, ax, lay, vals, spec, names, ref=0, regs=None):
    """the within-group change of every (column j, group g) of spec from column ref (ref None: the drawn value is
    already a change, tested against 0): exact signed-rank of the DRAWN per-mouse values (G.within_signrank), BH over
    the spec inside this panel, one row of group-colour short brackets (G.stars_group, as A4iri) just above the marks
    already in each column; regs {(j, g): (table, test_id, p field, n field)} = registered both-cohorts p (_reg)"""
    k_ = G.DPI / 72.0
    tests = []
    for j, g in spec:
        ks = [m for m in vals[j].index if S.GROUP[m] == g and np.isfinite(float(vals[j][m]))
              and (ref is None or (m in vals[ref].index and np.isfinite(float(vals[ref][m]))))]
        # rounded to 6 decimals: the stored values carry 9, so their differences carry +-1e-9 noise that would break
        # real ties of the signed ranks (PR phase means are thirds); the registered tests keep those ties
        delta = pd.Series({m: float(vals[j][m]) - (0.0 if ref is None else float(vals[ref][m])) for m in ks},
                          dtype=float).round(6)
        p, n, fl = G.within_signrank(delta, g, lay.panel)
        if regs and (j, g) in regs:
            _reg(slide, lay, p, n, regs[(j, g)])
        tests.append((j, g, delta, p, n, fl))
    qs = bh([t[3] for t in tests])
    rows = {}
    refname = "0" if ref is None else names[ref]
    for (j, g, delta, p, n, fl), q in zip(tests, qs):
        if j not in rows:
            ax.figure.canvas.draw()      # every mark / band label over the column (a span mark sits at j +- 0.5)
            tp = [t.get_window_extent().y1 for a, t, kd in G.BOXES
                  if a is ax and kd in ("sig mark", "band label") and abs(t.get_position()[0] - j) <= 0.55]
            y_dat = y_above(ax, j - G.OFF - 0.2, j + G.OFF + 0.2, pad_pt=5.5)     # above the data, always
            rows[j] = max(y_dat, float(ax.transData.inverted().transform((0, max(tp) + 7.0 * k_))[1])) if tp else y_dat
        G.stars_group(ax, lay, j, g, q, y=rows[j], what=f"{g}: {names[j]} vs {refname}, BH over {len(tests)}")
        _row(slide, lay, f"{names[j]} {g}", f"within_{g}_bh", f"v41/{slide}|{j}|{g}", q, n, fl, p_raw=p)
        W41P.append(dict(slide=slide, panel=lay.panel, column=j, column_name=names[j], group=g, ref=refname, p=p, n=n,
                         p_floor=fl, q_bh=float(q), bh_m=len(tests), mark=G.sig_text(q)))
        if lay.panel == "both":
            r = S.within(f"{slide}|{j}|{g}", delta, g)
            r.update(slide=slide, column=j, column_name=names[j], group=g, ref=refname, q_bh=float(q),
                     bh_m=len(tests), mark=G.sig_text(q))
            W41.append(r)
            for m, v in delta.items():
                W41M.append(dict(slide=slide, column=j, column_name=names[j], group=g, ref=refname, mouse_key=m,
                                 cohort=S.COHORT[m], delta=float(v)))
    return tests


def v41_dump():
    """dev mode + PI_V4_TAB_OUT: the within tables, every drawn mark and the figure text of the slides drawn"""
    out = Path(V41_OUT)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(W41).to_csv(out / "within_v41_A.csv", index=False)
    pd.DataFrame(W41P).to_csv(out / "within_v41_A_panels.csv", index=False)
    pd.DataFrame(W41M).to_csv(out / "within_v41_A_mouse.csv", index=False)
    pd.DataFrame(MARKS).to_csv(out / "sig_marks_v41_A.csv", index=False)
    (out / "figure_text_v41_A.json").write_text(json.dumps(FIGTEXT, ensure_ascii=False, indent=1), encoding="utf-8")
    (out / "figure_labels_v41_A.json").write_text(json.dumps(LABELS, ensure_ascii=False, indent=1), encoding="utf-8")


# ================================================================================================ A2 how to read
def fig_a2():
    """A2 'how to read' = the one-page picture of THE RULE: three schematic panels drawn by fig_grammar (random values
    on the real 22 mice and 10 yoke pairs), marks of the schematic test, every legend item explained in plain words"""
    rng = np.random.default_rng(7)
    mu = {("Baseline", "Active"): 29.0, ("Baseline", "Passive"): 28.0, ("Yoked", "Active"): 33.0,
          ("EqualAccess", "Active"): 35.0, ("EqualAccess", "Passive"): 22.0}
    cols = ["Baseline", "Yoked", "EqualAccess"]
    vals = []
    for c in cols:
        v = {}
        for k in S.MICE:
            g = S.GROUP[k]
            if (c, g) in mu:
                v[k] = float(np.round(mu[(c, g)] + rng.normal(0, 2.6), 1))
        vals.append(pd.Series(v))
    pd.DataFrame({c: v for c, v in zip(cols, vals)}).rename_axis("mouse_key").to_csv(TAB / "a2_schematic_values.csv")
    fig, axs = G.figure("measure\n(schematic values)", ylim=(-13, 58), ybounds=(10, 40), yticks=range(10, 41, 10),
                        geom=dict(bottom=0.46, top=0.75))
    cats = ["Baseline", "Yoked", "Equal Access"]
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        lay = G.draw(ax, pn, cats, vals, ["Baseline", "Yoked", "Equal Access"], replay=(1,), replay_y=10.5)
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A2")
    for ax, lay in zip(axs, lays):
        for i in (0, 2):
            m_between("A2", ax, lay, i, cats[i], vals[i], f"schematic/{cols[i]}", None)
    ax = axs[2]
    t = fit_label(ax, "A2", "where to look: the finding\nand how many yoke pairs", (1.2, -2.5), starts=(2.0,))
    G.arrow(ax, t, G.tip(ax, lays[2], 2, frm="below"), start=(2.0, -2.5))
    key_between(fig, "A2", "schematic test: yoke-pair exact sign-flip, Active vs Passive group")
    G.check(fig, "A2")
    G.check_sig(fig, "A2")
    TXT_H = 0.40                                        # height of the text block (figure fraction)
    n_new = G.design_counts("new")[1]                   # yoke pairs of the new cohort (from the family table)
    tx = fig.add_axes([0.0, 0.0, 1.0, TXT_H])
    tx.set_axis_off()
    tx.set_xlim(0, 1)
    tx.set_ylim(0, 1)
    rows_l = [
        ("Active", "Active mouse = red circle: filled = previous cohort (Dec-2025),\nopen = new cohort (Nov-2026)"),
        ("Passive", "Passive-group mouse = blue square (filled = previous, open = new);\n'Passive group (own PR)' "
                    "on figures with only days 1-5 / 11-18"),
        ("fam", "grey line = one yoke pair: the Active mouse and its own\nPassive-group partner(s) on that day / phase"),
        ("none", "each day / phase: Active mice on the left, the Passive group on the right"),
        ("mean", "thick bar = group mean on that day / phase; thick line = the\nmeans joined (a description only)"),
    ]
    rows_r = [
        ("replay", "grey band = yoked days 6-10 (replay): drops delivered to the Passive\ngroup; lick / PR: "
                   "Passive group not drawn (assays, pupil: drawn)"),
        ("amber", "amber band + arrow = where to look; the label says the finding\nand how many yoke pairs show it"),
        ("sig", "black ** = Active vs Passive group; red / blue ** = a change inside\none group (from its own Baseline or "
                "the day named); * p < 0.05,\n** p < 0.01, *** p < 0.001, ns p ≥ 0.05; test named under the legend")
        if V41 else
        ("sig", "** above a day / phase = the slide's test there: * p < 0.05,\n** p < 0.01, *** p < 0.001, ns p ≥ "
                "0.05; the line under the legend\nnames the test; all statistics are in the speaker notes"),
        ("none", lab("A2", f"new cohort alone, yoke-pair test ({n_new} pairs): smallest p "
                           f"{F.f_m(2.0 / 2 ** n_new)}, so ns (too\nfew pairs); registered 4 v 4 tests (slides "
                           f"{__import__('os').environ.get('PI_V4_A2_SLIDES', '12, 14, 44, 49')}"
                           f") can be < 0.05")),          # v3.1 (12-12): +1 after slide 6; v4: slide numbers by env
    ]

    def sym(x, y, kind):
        if kind in ("Active", "Passive"):
            tx.plot(x, y, ls="", marker=G.MK[kind], ms=9, mfc=G.C[kind], mec=G.C[kind], mew=G.MEW_PREV)
            tx.plot(x + 0.016, y, ls="", marker=G.MK[kind], ms=9, mfc="white", mec=G.C[kind], mew=G.MEW_NEW)
        elif kind == "fam":
            tx.plot([x - 0.006, x + 0.022], [y, y], color=G.FAM_C, lw=1.6)
        elif kind == "mean":
            tx.plot([x - 0.006, x + 0.006], [y, y], color=G.C["Active"], lw=G.LW_BAR, solid_capstyle="butt")
            tx.plot([x + 0.010, x + 0.022], [y, y], color=G.C["Passive"], lw=G.LW_BAR, solid_capstyle="butt")
        elif kind == "replay":
            tx.add_patch(Rectangle((x - 0.007, y - 0.04), 0.03, 0.08, color=G.REPLAY_C, lw=0))
        elif kind == "amber":
            tx.add_patch(Rectangle((x - 0.007, y - 0.04), 0.03, 0.08, color=G.HL, alpha=0.6, lw=0))
            tx.annotate("", xy=(x + 0.026, y), xytext=(x - 0.004, y), arrowprops=dict(G.ARROW, mutation_scale=11))
        elif kind == "sig":
            tx.text(x + 0.008, y, "**", ha="center", va="center", fontsize=G.FS["sig"], fontweight="bold", color=G.INK)

    line_h = 11.5 * 1.15 / 72.0 / (TXT_H * G.H)         # one text line in units of the text axes
    for x0, rows in ((0.012, rows_l), (0.512, rows_r)):
        top = 0.975
        for kind, txt in rows:
            h = (txt.count("\n") + 1) * line_h
            y = top - h / 2
            if kind != "none":
                sym(x0 + 0.008, y, kind)
            tx.text(x0 + 0.04, y, txt, ha="left", va="center", fontsize=11.5, color=G.INK, linespacing=1.12)
            top -= h + 0.033
        assert top > -0.01, "A2 text block does not fit"
    return save(fig, "A2_how_to_read.png")


# ================================================================================================ A3 PR by phase
# audit H01 (deck v3, 12-11): the within-group change from own Baseline that makes the gap, as brackets in the group
# colour from the Baseline column (the claims of the message; the other within-group changes are ns: notes + claims)
WITHIN_A3 = ((2, "Passive", "EqualAccess"), (3, "Active", "Withdrawal"), (4, "Passive", "Re-exposure"))


def within_brackets(slide, ax, lay, spec):
    """rule 10 brackets of a change from the Baseline column 0, stacked above every mark already drawn in the panel
    (lowest first): exact signed-rank of the registered per-mouse changes (behaviour S2_PR780_<phase>_vsBL_<group>)"""
    ax.figure.canvas.draw()
    k = G.DPI / 72.0
    tops = [t.get_window_extent().y1 for a, t, kind in G.BOXES if a is ax and kind == "sig mark"]
    base = max(tops) + 7.0 * k
    for j, (i, g, ph) in enumerate(spec):
        tid = f"S2_PR780_{ph}_vsBL_{g}"
        y = float(ax.transData.inverted().transform((0, base + j * 17.0 * k))[1])
        m_within(slide, ax, lay, 0, i, f"{PH_NAME[ph]} {g} vs Baseline", g, mvals(tid), f"beh/{tid}",
                 (T_BEH, tid, "p_wilcoxon", "n_A" if g == "Active" else "n_P"), y=y)


def stack_within(slide, ax, lay, specs, ref_col=0):
    """fix 1 (12-11): rule 10 marks of the within-group changes the title claims (A7, A8): the change of group g from
    the reference column ref_col to column j, exact signed-rank (G.within_signrank), drawn as a short bracket in the
    group colour over that group's markers at column j (G.stars_group), just above the column's black yoke-pair mark
    (the key line says 'coloured: change from day N'); specs = [(j, group, column name, per-mouse changes, test,
    (table, test_id, p field, n field))]; groups of one column share one row (their brackets do not overlap in x)"""
    k = G.DPI / 72.0
    rows = {}
    for j, g, col, delta, test, reg in specs:
        if j not in rows:
            rows[j] = float(ax.transData.inverted().transform((0, max(tops_px(ax, [j])) + 7.0 * k))[1])
        p, n, fl = G.within_signrank(delta, g, lay.panel)
        _reg(slide, lay, p, n, reg)
        G.stars_group(ax, lay, j, g, p, y=rows[j], what=f"{g}: column {ref_col} -> {j}")
        _row(slide, lay, col, f"within_{g}", test, p, n, fl)


def fig_a3():
    """A3 PR by phase (replay column Yoked: the Passive group has no own PR, not drawn). Marks: Active vs Passive group
    per phase (S2_PR780_*_AvsP). Labels: both-cohorts panel; the new cohort (the message names it)."""
    vals = []
    for k in PH_KEYS:
        if k == "Yoked":
            v = cmd_mean("PR_RL_780", PH_DAYS[k])
            v = v[[m for m in v.index if S.GROUP[m] == "Active"]]
            assert abs(np.median(v.values) - T_BEH.loc["S2_PR780_Yoked_Active_desc", "median_A"]) < 1e-9
            vals.append(v)
        else:
            vals.append(mvals(f"S2_PR780_{k}_AvsP"))
    fig, axs = G.figure("PR (rewards in the\nfirst 780 s + 1)", ylim=(-50, 104), ybounds=(0, 45), yticks=range(0, 41, 10),
                        geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 4.5)                          # days 11-18: the morphine phases and Withdrawal
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS, replay=(1,))
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A3")
    for ax, lay in zip(axs, lays):
        for i, k in enumerate(PH_KEYS):
            if k != "Yoked":
                tid = f"S2_PR780_{k}_AvsP"
                rule_families(lay, i, "beh", tid)
                m_between("A3", ax, lay, i, PH_NAME[k], vals[i], f"beh/{tid}", (T_BEH, tid, "p_signflip", "n_families"))
        if V41:      # v4.1: all 7 changes from own Baseline (BH 7) instead of the 3 claimed brackets
            v41_marks("A3", ax, lay, vals, SPEC7, [PH_NAME[k] for k in PH_KEYS], ref=0,
                      regs={(j, g): (T_BEH, f"S2_PR780_{PH_KEYS[j]}_vsBL_{g}", "p_wilcoxon",
                                     "n_A" if g == "Active" else "n_P") for j, g in SPEC7})
        else:
            within_brackets("A3", ax, lay, WITHIN_A3)
    ea, wd, re_ = (T_BEH.loc[f"S2_PR780_{k}_AvsP"] for k in ("EqualAccess", "Withdrawal", "Re-exposure"))
    both, new = lays[2], lays[1]
    assert both.means[(2, "Active")] > both.means[(2, "Passive")] and both.means[(4, "Active")] > both.means[(4, "Passive")]
    assert both.means[(3, "Passive")] > both.means[(3, "Active")]
    assert ea.n_pos == ea.n_families and re_.n_pos == re_.n_families and wd.n_neg == wd.n_families
    t1 = fit_label(axs[2], "A3", f"Active higher on morphine:\nEqual Access {kofn(ea.n_pos, ea.n_families)}, "
                                 f"Re-exposure\n{kofn(re_.n_pos, re_.n_families)}; Passive group higher in\n"
                                 f"Withdrawal: {kofn(wd.n_neg, wd.n_families)} yoke pairs", (3.0, -28.0), starts=(2, 3, 4))
    for i in (2, 3, 4):
        G.arrow(axs[2], t1, G.tip(axs[2], both, i, frm="below"), start=(float(i), -28.0))
    # new cohort (the message names it): what holds in each of its pairs + the larger gaps (p_het < 0.05)
    D = DIRS()
    dn = [D.loc[f"beh/S2_PR780_{k}_AvsP"] for k in ("EqualAccess", "Withdrawal", "Re-exposure")]
    assert dn[0].n_pos_new == dn[0].n_fam_new and dn[1].n_neg_new == dn[1].n_fam_new and dn[2].n_pos_new == dn[2].n_fam_new
    assert dn[0].n_fam_new == dn[1].n_fam_new == dn[2].n_fam_new
    assert ea.effect_new > ea.effect_prev > 0 and re_.effect_new > re_.effect_prev > 0 and wd.effect_new < wd.effect_prev < 0
    assert max(ea.p_het, wd.p_het, re_.p_het) < 0.05
    t3 = fit_label(axs[1], "A3", f"{kofn(dn[0].n_pos_new, dn[0].n_fam_new)} yoke pairs: Active higher on\nmorphine, "
                                 f"Passive group higher in\nWithdrawal; gaps larger than in\nthe previous cohort",
                   (3.0, -28.0), starts=(2, 3, 4))
    for i in (2, 3, 4):
        G.arrow(axs[1], t3, G.tip(axs[1], new, i, frm="below"), start=(float(i), -28.0))
    key_between(fig, "A3", "yoke-pair sign-flip; coloured: vs own Baseline, signed-rank, BH over 7" if V41 else
                "yoke-pair sign-flip; coloured bracket: exact Wilcoxon signed-rank")
    return done(fig, "A3", "A3_pr_by_phase.png")


# ================================================================================================ A4 drops
def fig_a4():
    """A4 drops in the first 780 s per phase; Yoked = drops DELIVERED to the Passive group by replay (the design check:
    drawn for both groups, grey replay band). Marks: Active vs Passive group per phase (S3_drops780_*_AvsP)."""
    vals = [mvals(f"S3_drops780_{k}_AvsP") for k in PH_KEYS]
    fig, axs = G.figure("drops in the first 780 s\n(earned; Yoked: delivered)", ylim=(-46, 66) if V41 else (-46, 57),
                        ybounds=(0, 45),
                        yticks=range(0, 41, 10), geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        G.band(ax, 3.5, 4.5)
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS)
        G.replay_band(ax, 1, "replay\nd6-10", y=42.5)
        lays.append(lay)
    rule_titles(axs, lays, "A4")
    for ax, lay in zip(axs, lays):
        for i, k in enumerate(PH_KEYS):
            tid = f"S3_drops780_{k}_AvsP"
            rule_families(lay, i, "beh", tid)
            m_between("A4", ax, lay, i, PH_NAME[k], vals[i], f"beh/{tid}", (T_BEH, tid, "p_signflip", "n_families"))
        if V41:      # v4.1: earned drops vs own Baseline (the Passive group's Yoked drops = replay: not a change)
            v41_marks("A4", ax, lay, vals, SPEC7, [PH_NAME[k] for k in PH_KEYS], ref=0,
                      regs={(j, g): (T_BEH, f"S3_drops780_{PH_KEYS[j]}_vsBL_{g}", "p_wilcoxon",
                                     "n_A" if g == "Active" else "n_P") for j, g in SPEC7 if j > 1})
    yk, ea, re_ =(T_BEH.loc[f"S3_drops780_{k}_AvsP"] for k in ("Yoked", "EqualAccess", "Re-exposure"))
    both = lays[2]
    assert both.means[(2, "Active")] > both.means[(2, "Passive")] and both.means[(4, "Active")] > both.means[(4, "Passive")]
    assert ea.n_pos == ea.n_families and re_.n_pos == re_.n_families and yk.n_zero >= yk.n_families - 1
    ax = axs[2]
    t1 = fit_label(ax, "A4", f"Yoked (replay): drops delivered\nidentical in {kofn(yk.n_zero, yk.n_families)} yoke "
                             f"pairs;\nActive earned more on morphine:\nEqual Access {kofn(ea.n_pos, ea.n_families)},\n"
                             f"Re-exposure {kofn(re_.n_pos, re_.n_families)}", (2.5, -24.0), starts=(1.8, 2, 4))
    ax.figure.canvas.draw()
    k = G.DPI / 72.0
    low = min(ax.transData.transform((x, y))[1] for _, _, x, y in both.pts[1]) - (G.MS / 2 + G.MEW_NEW) * k - 3 * k
    G.arrow(ax, t1, (1.0, float(ax.transData.inverted().transform((0, low))[1])), start=(1.8, -24.0))
    for i in (2, 4):
        G.arrow(ax, t1, G.tip(ax, both, i, frm="below"), start=(float(i), -24.0))
    key_between(fig, "A4", "yoke-pair sign-flip; coloured: vs own Baseline, signed-rank, BH over 7" if V41 else
                "yoke-pair exact sign-flip per phase")
    return done(fig, "A4", "A4_drops.png")


# ================================================================================================ A5 day 11 blocks
def a5_blocks():
    """day-11 drops per block 0-5 / 5-10 / 10-13 min for every mouse: D07 gives 0-5 and 5-10 min (and the previous
    10-13 min); 10-13 min = drops in the first 780 s (combined_mouse_day.csv rewards_780, day 11) minus the two 5-min
    blocks (asserted exactly on every previous-cohort mouse; new cohort 0 <= 10-13 min <= its 10-15 min); the 0-5 min
    block = the behaviour test's mouse values (asserted)"""
    r780 = CMD[CMD.day == 11].set_index("mouse_key").rewards_780.astype(float)
    out = []
    for coh in ("prev", "new"):
        t = pd.read_csv(D07[coh]).set_index("mouse_key")
        t = t.loc[[k for k in t.index if k in r780.index]]
        first = t["0-5 min"].astype(float) + t["5-10 min"].astype(float)
        last = r780[t.index] - first
        if coh == "prev":
            assert (last == t["10-13 min"].astype(float)).all(), "D07 10-13 min != rewards_780 - 0-10 min"
        else:
            assert ((last >= 0) & (last <= t["10-15 min"].astype(float))).all(), "new 10-13 min outside 0 .. 10-15 min"
        out.append(pd.DataFrame({0: t["0-5 min"].astype(float), 1: t["5-10 min"].astype(float), 2: last}))
    val = pd.concat(out)
    assert len(val) == 22 and set(val.index) == set(S.MICE)
    v05 = mvals("S4_drops0to5min_d11_AvsP")
    assert all(abs(val.loc[k, 0] - v05[k]) < 1e-9 for k in v05.index) and len(v05) == 22
    return val


def fig_a5():
    val = a5_blocks()
    TA = T_A()
    for j, tid in ((1, "A5_drops5to10_d11_AvsP"), (2, "A5_drops10to13_d11_AvsP")):     # = compute_A.py's values
        r, _ = S.between(tid, val[j])
        assert abs(r["p_signflip"] - TA.loc[tid, "p_signflip"]) < 1e-12 and abs(r["effect"] - TA.loc[tid, "effect"]) < 1e-9
    cats = ["0-5\nmin", "5-10\nmin", "10-13\nmin"]
    units = ["0-5 min", "5-10 min", "10-13 min"]
    vals = [val[j] for j in range(3)]
    fig, axs = G.figure("drops earned on day 11 per block\n(10-13 min = 3 min long)", ylim=(-14, 29), ybounds=(0, 22),
                        yticks=range(0, 21, 5), xlabel="block of the session")
    G.use_own_pr_legend(fig)                          # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 0.5)
        lays.append(G.draw(ax, pn, cats, vals, units))
    rule_titles(axs, lays, "A5")
    regs = [(T_BEH, "S4_drops0to5min_d11_AvsP"), (TA, "A5_drops5to10_d11_AvsP"), (TA, "A5_drops10to13_d11_AvsP")]
    for ax, lay in zip(axs, lays):
        rule_families(lay, 0, "beh", "S4_drops0to5min_d11_AvsP")
        for j, (tab, tid) in enumerate(regs):
            m_between("A5", ax, lay, j, units[j], vals[j], f"{'beh' if tab is T_BEH else 'A'}/{tid}",
                      (tab, tid, "p_signflip", "n_families"))
    r = T_BEH.loc["S4_drops0to5min_d11_AvsP"]
    assert r.n_pos == r.n_families and lays[2].means[(0, "Active")] > lays[2].means[(0, "Passive")]
    t = fit_label(axs[2], "A5", f"Active earned more drops in\nthe first 5 min: {kofn(r.n_pos, r.n_families)} yoke "
                                f"pairs", (0.8, -7.0), starts=(0.0,))
    G.arrow(axs[2], t, G.tip(axs[2], lays[2], 0, frm="below"), start=(0.0, -7.0))
    key_between(fig, "A5", "yoke-pair exact sign-flip per block")
    return done(fig, "A5", "A5_day11_first5min.png")


# ================================================================================================ A6-A9 p(lick) transitions
PL_YLAB = "p(lick): share of 30-s bins\nwith licking (first 15 min)"


def plick_vals(days, replay_days=()):
    out = []
    for d in days:
        v = PLICK[d].dropna()
        if d in replay_days:
            v = v[[k for k in v.index if S.GROUP[k] == "Active"]]
        out.append(v)
    return out


def fig_a6():
    """A6 day 5 -> 6-8 (Active only on days 6-8: the Passive group is on replay). Marks: the Active change from day 5,
    exact signed-rank (p_lick|T1|d|within_Active), one bracket per day, stacked."""
    days = [5, 6, 7, 8]
    vals = plick_vals(days, replay_days=(6, 7, 8))
    fig, axs = G.figure(PL_YLAB, ylim=(-0.62, 1.72), ybounds=(0, 1), yticks=np.round(np.arange(0, 1.01, 0.2), 1),
                        xlabel="day")
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band_over(ax, 0.5, 3.5)
        lay = G.draw(ax, pn, [str(d) for d in days], vals, [f"day {d}" for d in days], replay=(1, 2, 3))
        G.mean_line_gaps(ax, lay)
        merge_replay_texts(ax, (1, 2, 3))
        lays.append(lay)
    rule_titles(axs, lays, "A6")
    k = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        y0 = y_above(ax, -G.OFF - 0.05, 3 - G.OFF + 0.05, pad_pt=5.5)
        top = ax.transData.transform((0, y0))[1]
        for j, d in enumerate((6, 7, 8)):
            ypx = top + j * 19.0 * k
            y = float(ax.transData.inverted().transform((0, ypx))[1])
            delta = (PLICK[d] - PLICK[5]).dropna()
            tid = f"p_lick|T1|{d}|within_Active"
            m_within("A6", ax, lay, 0, j + 1, f"day 5 -> {d}", "Active", delta, f"bsg/{tid}", (T_BSG, tid, "p_head", "n"),
                     y=y)
    r6, r8 = T_BSG.loc["p_lick|T1|6|within_Active"], T_BSG.loc["p_lick|T1|8|within_Active"]
    both = lays[2]
    assert both.means[(1, "Active")] > both.means[(0, "Active")] and both.means[(3, "Active")] > both.means[(0, "Active")]
    t = fit_label(axs[2], "A6", f"p(lick) up from day 5 in Active:\n{kofn(r6.n_pos, r6.n)} mice on day 6,\n"
                                f"{kofn(r8.n_pos, r8.n)} on day 8", (1.7, -0.33), starts=(0.72, 2.72))
    G.arrow(axs[2], t, G.tip(axs[2], both, 1, "below:Active"), start=(0.72, -0.33))
    G.arrow(axs[2], t, G.tip(axs[2], both, 3, "below:Active"), start=(2.72, -0.33))
    p0, n = floor_new("A6")
    key(fig, "A6", f"exact Wilcoxon signed-rank, Active change from day 5; new cohort alone ({n} mice): smallest p {p0}")
    return done(fig, "A6", "A6_T1_day5_to_6-8.png")


def fig_a7():
    """A7 p(lick) on days 5, 10, 11, 12, 13 (day 10 = a replay day: the Passive group is not drawn). The test: change
    from the reference day (Active day 10, Passive group day 5), yoke-pair sign-flip (p_lick|T2|d|between)."""
    days = [5, 10, 11, 12, 13]
    vals = plick_vals(days, replay_days=(10,))
    fig, axs = G.figure(PL_YLAB, ylim=(-0.66, 1.42), ybounds=(0, 1), yticks=np.round(np.arange(0, 1.01, 0.2), 1),
                        xlabel="day (reference day: Active 10,\nPassive group 5)", geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 4.5)                          # days 11-13
        lay = G.draw(ax, pn, [str(d) for d in days], vals, [f"day {d}" for d in days], replay=(1,))
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A7")
    for ax, lay in zip(axs, lays):
        for i, d in ((2, 11), (3, 12), (4, 13)):
            tid = f"p_lick|T2|{d}|between"
            rule_families_change(lay, i, {"Active": 1, "Passive": 0}, "bsg", tid)
            ch = pd.concat([(PLICK[d] - PLICK[10])[[k for k in PLICK.index if S.GROUP[k] == "Active"]],
                            (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Passive"]]]).dropna()
            m_between("A7", ax, lay, i, f"day {d}", ch, f"bsg/{tid}", (T_BSG, tid, "p_head", "n"))
        # fix 1 (12-11): the title's claim = the Passive group below its own day 5 (exact signed-rank, blue brackets)
        spec = []
        for i, d in ((2, 11), (4, 13)):
            tid = f"p_lick|T2|{d}|within_Passive"
            dl = (PLICK[d] - PLICK[5])[[k for k in PLICK.index if S.GROUP[k] == "Passive"]].dropna()
            spec.append((i, "Passive", f"day {d} Passive vs day 5", dl, f"bsg/{tid}", (T_BSG, tid, "p_head", "n")))
        stack_within("A7", ax, lay, spec)
    r11, r13 = T_BSG.loc["p_lick|T2|11|between"], T_BSG.loc["p_lick|T2|13|between"]
    both = lays[2]
    assert both.means[(2, "Active")] > both.means[(2, "Passive")] and both.means[(4, "Active")] > both.means[(4, "Passive")]
    assert r11.effect > 0 and r13.effect > 0 and r11.n_pos > r11.n / 2 and r13.n_pos == r13.n
    t1 = fit_label(axs[2], "A7", f"change from reference day\nlarger in Active: {kofn(r11.n_pos, r11.n)} yoke\n"
                                 f"pairs on day 11, {kofn(r13.n_pos, r13.n)} on day 13", (2.75, -0.36), starts=(2, 4))
    G.arrow(axs[2], t1, G.tip(axs[2], both, 2, frm="below"), start=(2.0, -0.36))
    G.arrow(axs[2], t1, G.tip(axs[2], both, 4, frm="below"), start=(4.0, -0.36))
    p0, n = floor_new("A7")
    key(fig, "A7", f"yoke-pair sign-flip; blue: Passive group vs day 5, exact Wilcoxon signed-rank; new cohort alone: "
                   f"smallest p {p0}")
    return done(fig, "A7", "A7_T2_day10_to_11-13.png")


def fig_change_days(slide, ref, later, T, fname, ylim, lbl, lbl_xy, arrows, new_lbl=None, within=()):
    """A8 / A9: p(lick) on the reference day and the days after (both groups own PR); the test: change from the
    reference day, yoke-pair sign-flip (p_lick|T|d|between); within (fix 1, 12-11) = [(day, group)] the title claims a
    change inside one group from the reference day: exact signed-rank brackets in the group colour (p_lick|T|d|within_g)"""
    days = [ref] + later
    vals = plick_vals(days)
    fig, axs = G.figure(PL_YLAB, ylim=ylim, ybounds=(0, 1), yticks=np.round(np.arange(0, 1.01, 0.2), 1), xlabel="day",
                        geom=dict(top=0.71))
    G.use_own_pr_legend(fig)                          # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, len(days) - 0.5)
        lays.append(G.draw(ax, pn, [str(d) for d in days], vals, [f"day {d}" for d in days]))
    rule_titles(axs, lays, slide)
    for ax, lay in zip(axs, lays):
        for i, d in enumerate(later, start=1):
            tid = f"p_lick|{T}|{d}|between"
            rule_families_change(lay, i, {"Active": 0, "Passive": 0}, "bsg", tid)
            m_between(slide, ax, lay, i, f"day {d}", (PLICK[d] - PLICK[ref]).dropna(), f"bsg/{tid}",
                      (T_BSG, tid, "p_head", "n"))
        spec = []
        for d, g in within:
            tid = f"p_lick|{T}|{d}|within_{g}"
            dl = (PLICK[d] - PLICK[ref])[[k for k in PLICK.index if S.GROUP[k] == g]].dropna()
            spec.append((later.index(d) + 1, g, f"day {d} {g} vs day {ref}", dl, f"bsg/{tid}", (T_BSG, tid, "p_head", "n")))
        if spec:
            stack_within(slide, ax, lay, spec)
    t = fit_label(axs[2], slide, lbl, lbl_xy, starts=arrows)
    for i in arrows:
        G.arrow(axs[2], t, G.tip(axs[2], lays[2], i, frm="below"), start=(float(i), lbl_xy[1]))
    if new_lbl:
        txt, xy, i, where = new_lbl
        tp = G.tip(axs[1], lays[1], i, where)
        t2 = fit_label(axs[1], slide, txt, xy, starts=(tp[0],))
        G.arrow(axs[1], t2, tp, start=(tp[0], xy[1]))
    if within:
        p0, n = floor_new(slide)
        key(fig, slide, f"yoke-pair sign-flip; coloured: change from day {ref}, exact Wilcoxon signed-rank; new cohort "
                        f"alone: smallest p {p0}")
    else:
        key_between(fig, slide, f"yoke-pair sign-flip, change from day {ref}")
    return done(fig, slide, fname)


def fig_a8():
    rs = [T_BSG.loc[f"p_lick|T3|{d}|between"] for d in (14, 15, 16)]
    assert all(r.n_neg == r.n for r in rs) and rs[0].n == rs[1].n == rs[2].n
    a8 = T_A().loc["A8_plick_13to14_Active"]
    assert a8.n_neg_new == a8.n_new and a8.n_pos_new == 0
    lbl = f"change from day 13 lower in Active:\n{kofn(rs[0].n_neg, rs[0].n)} yoke pairs on days 14, 15, 16"
    new = (f"Active, day 13 → 14: p(lick)\ndown in {kofn(a8.n_neg_new, a8.n_new)} mice", (1.2, -0.33), 1, "below:Active")
    # fix 1 (12-11): arrows into all three gaps (days 14, 15, 16; the label names them); the title's within-group claims
    # (Passive group up at once on day 14; Active down, clear from day 15) as coloured brackets from day 13
    return fig_change_days("A8", 13, [14, 15, 16], "T3", "A8_T3_day13_to_14-16.png", (-0.62, 1.52), lbl, (2.0, -0.33),
                           (1, 2, 3), new_lbl=new,
                           within=((14, "Passive"), (14, "Active"), (15, "Active"), (16, "Active"))
                           + (((15, "Passive"), (16, "Passive")) if V41 else ()))


def fig_a9():
    rs = [T_BSG.loc[f"p_lick|T4|{d}|between"] for d in (17, 18)]
    assert all(r.n_pos == r.n for r in rs) and rs[0].n == rs[1].n
    lbl = f"change from day 16 higher in Active:\n{kofn(rs[0].n_pos, rs[0].n)} yoke pairs on days 17 and 18"
    return fig_change_days("A9", 16, [17, 18], "T4", "A9_T4_day16_to_17-18.png", (-0.62, 1.42) if V41 else (-0.62, 1.3),
                           lbl, (1.1, -0.33), (1, 2),
                           within=(((17, "Active"), (17, "Passive"), (18, "Active"), (18, "Passive")) if V41 else ()))


# ================================================================================================ minute by minute
MIN_TESTS = None


def min_tables():
    """TRANSITION_MINUTES_20261210 (RULES.md sealed before any result; sha256 verified against RULES.sha256)"""
    global MIN_TESTS
    want_sha = (MINP / "RULES.sha256").read_text(encoding="utf-8").split()[0]
    assert hashlib.sha256((MINP / "RULES.md").read_bytes()).hexdigest() == want_sha, "minute RULES.md changed"
    V = pd.read_csv(MINP / "tables" / "minute_values.csv")
    GS = pd.read_csv(MINP / "tables" / "group_minute_summary.csv")
    MIN_TESTS = pd.read_csv(MINP / "tables" / "tests.csv").set_index("test_id")
    PK = pd.read_csv(MINP / "tables" / "peaks.csv").set_index("transition")
    return V, GS, MIN_TESTS, PK


def fig_minutes(slide, tid, ylab, fname, band, target, lbl_txt, lbl_xy, ylim, ybounds, yticks,
                xlabel="minute of the session", within=()):
    """rule 11: the minute-by-minute change in licks/min (transition day - the day before; Passive group on 10 -> 11:
    - its day 5) per mouse, group mean + 95 % t-interval; marks = the two pre-specified windows (minutes 1-2, 3-13),
    Active vs Passive group, yoke-pair sign-flip of the per-mouse window means (tests.csv T*_E2_AvsP / T*_RS_AvsP in
    the both-cohorts panel; the same test inside each cohort panel); the drawn group means / intervals are asserted
    equal to the package's group_minute_summary.csv"""
    V, GS, TT, PK = min_tables()
    X = V[V.transition == tid]
    piv = X.pivot_table(index="mouse_key", columns="minute", values="delta")
    minutes = list(range(1, 14))
    assert list(piv.columns) == minutes
    E2 = piv[[1, 2]].mean(1)
    RS = piv[list(range(3, 14))].mean(1)
    fig, axs = G.figure_curves(ylab, ylim=ylim, ybounds=ybounds, yticks=yticks, xlabel=xlabel,
                               geom=dict(top=0.735), own_pr=True)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band_over(ax, *band, alpha=0.22)
        zero_line(ax)
        lay = G.draw_curves(ax, pn, minutes, piv, unit="minutes 1-13", clip=ybounds)
        coh = "both" if pn == "both" else pn
        for g in ("Active", "Passive"):
            s = GS[(GS.transition == tid) & (GS.cohort == coh) & (GS.group == g)].sort_values("minute")
            assert np.allclose(lay.means[g], s["mean"].to_numpy(float), atol=1e-9), (slide, pn, g)
            assert np.allclose(lay.ci[g][0], s.ci_lo.to_numpy(float), atol=1e-9, equal_nan=True), (slide, pn, g)
            assert np.allclose(lay.ci[g][1], s.ci_hi.to_numpy(float), atol=1e-9, equal_nan=True), (slide, pn, g)
            assert int(s.n.iloc[0]) == sum(1 for k in lay.vals if S.GROUP[k] == g)
        lays.append(lay)
    rule_titles(axs, lays, slide)
    ybr = y_above(axs[0], 0.5, 13.5, pad_pt=5.5, axes=axs)
    k = G.DPI / 72.0
    yrow = [ybr]
    for n in (1, 2):                                  # fix 1: the red / blue rows of the within-group marks above
        yrow.append(float(axs[0].transData.inverted().transform(
            (0, axs[0].transData.transform((0, ybr))[1] + n * 17.0 * k))[1]))
    for ax, lay in zip(axs, lays):
        for (x0, x1, col, ser, nm) in ((0.5, 2.5, "minutes 1-2", E2, "E2"), (2.5, 13.5, "minutes 3-13", RS, "RS")):
            t_id = f"{tid}_{nm}_AvsP"
            m_window(slide, ax, lay, x0, x1, col, ser, f"min/{t_id}", (TT, t_id, "p_signflip", "n_families"), ybr)
            # fix 1 (12-11): the title names a change inside one group (vs its own reference day): exact signed-rank
            # of the per-mouse window means, red = Active, blue = Passive group (tests.csv T*_E2_g / T*_RS_g); only the
            # windows / groups the title speaks about (within = ((window, group), ...))
            for row, g in ((1, "Active"), (2, "Passive")):
                if (nm, g) not in within:
                    continue
                tw = f"{tid}_{nm}_{g}"
                p, n, fl = G.within_signrank(ser, g, lay.panel)
                _reg(slide, lay, p, n, (TT, tw, "p_wilcoxon", "n"))
                G.window_stars_group(ax, x0, x1, g, p, yrow[row], what=f"{g} window")
                _row(slide, lay, f"{col} {g}", f"within_{g}", f"min/{tw}", p, n, fl)
    t = fit_label(axs[2], slide, lbl_txt, lbl_xy, starts=(float(target),))
    G.arrow(axs[2], t, G.tip_curve(axs[2], lays[2], target, frm="below", gap_pt=6.0), start=(float(target), lbl_xy[1]))
    if within:
        p0, n = floor_new(slide)
        key(fig, slide, f"black: yoke-pair sign-flip; red / blue: within group, exact Wilcoxon signed-rank; new cohort "
                        f"alone: smallest p {p0}")
    else:
        key_between(fig, slide, "yoke-pair sign-flip, minutes 1-2 and 3-13")
    return done(fig, slide, fname)


def pk_label(PK, TT, tid, words):
    r = PK.loc[tid]
    return r, f"{words}: minute {F.f_i(r.peak_minute)}"


def fig_a7m():
    V, GS, TT, PK = min_tables()
    pk, e2 = PK.loc["T2"], TT.loc["T2_E2_AvsP"]
    assert pk.peak_effect > 0 and pk.peak_minute <= 2 and e2.effect > 0
    lbl = (f"largest gap: minute {F.f_i(pk.peak_minute)}, Active\nhigher in {kofn(pk.peak_n_pos, pk.n_families)} "
           f"yoke pairs")
    return fig_minutes("A7m", "T2", "change in licks/min\nvs the reference day", "A7m_T2_minutes_10to11.png",
                       (0.5, 2.5), float(pk.peak_minute), lbl, (4.6, -172.0), (-205, 262), (-130, 140),
                       range(-100, 101, 50), xlabel="minute (reference day: Active 10,\nPassive group 5)",
                       within=(("E2", "Active"), ("E2", "Passive")))


def fig_a10():
    V, GS, TT, PK = min_tables()
    pk, rs, e2 = PK.loc["T3"], TT.loc["T3_RS_AvsP"], TT.loc["T3_E2_AvsP"]
    assert pk.peak_effect < 0 and pk.peak_minute >= 3 and rs.effect < 0 and e2.p_signflip >= 0.05
    lbl = (f"minutes 3-13: change lower in Active\nin {kofn(rs.n_neg, rs.n_families)} yoke pairs (largest gap:\n"
           f"minute {F.f_i(pk.peak_minute)}, {kofn(pk.peak_n_neg, pk.n_families)})")
    return fig_minutes("A10", "T3", "change in licks/min\nvs day 13", "A10_T3_minutes_13to14.png", (2.5, 13.5),
                       float(pk.peak_minute), lbl, (8.0, -228.0), (-290, 252), (-160, 190), range(-150, 151, 50))


def fig_a9m():
    V, GS, TT, PK = min_tables()
    pk, e2, rs = PK.loc["T4"], TT.loc["T4_E2_AvsP"], TT.loc["T4_RS_AvsP"]
    assert pk.peak_effect > 0 and pk.peak_minute <= 2 and e2.n_pos == e2.n_families and rs.n_pos == rs.n_families
    lbl = (f"largest gap: minute {F.f_i(pk.peak_minute)}, Active higher\nin {kofn(pk.peak_n_pos, pk.n_families)} yoke "
           f"pairs; minutes 3-13: higher\nin {kofn(rs.n_pos, rs.n_families)} yoke pairs too")
    return fig_minutes("A9m", "T4", "change in licks/min\nvs day 16", "A9m_T4_minutes_16to17.png", (0.5, 2.5),
                       float(pk.peak_minute), lbl, (4.9, -262.0), (-338, 338), (-180, 170), range(-150, 151, 50),
                       within=(("E2", "Active"), ("E2", "Passive"), ("RS", "Active"), ("RS", "Passive")))


# ================================================================================================ A11 last 5 - first 5 min
def fig_a11():
    MC = pd.read_csv(MIC / "mouse_change_values.csv")
    days = ["BL", "d14", "d15", "d16", "d17", "d18"]
    cats = ["Base-\nline", "14", "15", "16", "17", "18"]
    units = ["Baseline", "day 14", "day 15", "day 16", "day 17", "day 18"]
    vals = [MC[MC.test_id.isin([f"D_LmE_{d}_Active", f"D_LmE_{d}_Passive"])].set_index("mouse_key").value for d in days]
    fig, axs = G.figure("licks/min: last 5 min − first 5 min\n(< 0 = lower in the last 5 min)", ylim=(-262, 152) if V41 else (-262, 102),
                        ybounds=(-230, 60), yticks=range(-200, 51, 50), xlabel="day", geom=dict(top=0.71))
    G.use_own_pr_legend(fig)                          # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, 1.5)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, units))
    rule_titles(axs, lays, "A11")
    for ax, lay in zip(axs, lays):
        for i, d in enumerate(days):
            tid = f"D_LmE_{d}_AvsP"
            rule_families(lay, i, "mic", tid)
            m_between("A11", ax, lay, i, units[i], vals[i], f"mic/{tid}", (T_MIC, tid, "p_signflip", "n_families"))
        if V41:  # v4.1: each group's last - first 5 min against 0 (BH 12)
            v41_marks("A11", ax, lay, vals, [(i, g) for i in range(len(days)) for g in ("Active", "Passive")],
                      units, ref=None, regs={(i, g): (T_MIC, f"D_LmE_{days[i]}_{g}", "p_wilcoxon",
                                                       "n_A" if g == "Active" else "n_P")
                                             for i in range(len(days)) for g in ("Active", "Passive")})
    r = T_MIC.loc["D_LmE_d14_AvsP"]
    assert lays[2].means[(1, "Active")] < lays[2].means[(1, "Passive")] and r.effect < 0
    t = fit_label(axs[2], "A11", f"day 14: lower in\nActive, {kofn(r.n_neg, r.n_families)}\nyoke pairs", (0.6, -168.0),
                  starts=(1 - G.OFF,))
    tp = G.tip(axs[2], lays[2], 1, "below:Active")       # (the day-14 gap is too short for an arrow head: the axis holds -225)
    G.arrow(axs[2], t, tp, start=(tp[0], -168.0))
    key_between(fig, "A11", "yoke-pair sign-flip; coloured: group vs 0, signed-rank, BH 12" if V41
                else "yoke-pair exact sign-flip per day")
    return done(fig, "A11", "A11_first_vs_last5.png")


# ================================================================================================ A12 bout starts
def fig_a12():
    trs = ["12to13", "13to14", "15to16", "16to17"]
    cats = ["12→13", "13→14", "15→16", "16→17"]
    vals = [mvals(f"S8_bouts780_{t}_AvsP") for t in trs]
    fig, axs = G.figure("change in bout starts / min\n(first 780 s)", ylim=(-29, 23.5) if V41 else (-29, 18.5), ybounds=(-13, 11),
                        yticks=range(-10, 11, 5), xlabel="days", geom=dict(top=0.71))
    G.use_own_pr_legend(fig)                          # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        for i in (1, 3):
            G.band(ax, i - 0.5, i + 0.5)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, ["12→13", "13→14", "15→16", "16→17"]))
    rule_titles(axs, lays, "A12")
    for ax, lay in zip(axs, lays):
        for i, t in enumerate(trs):
            tid = f"S8_bouts780_{t}_AvsP"
            rule_families(lay, i, "beh", tid)
            m_between("A12", ax, lay, i, cats[i], vals[i], f"beh/{tid}", (T_BEH, tid, "p_signflip", "n_families"))
        if V41:  # v4.1: each group's change against 0 (BH 8)
            v41_marks("A12", ax, lay, vals, [(i, g) for i in range(len(trs)) for g in ("Active", "Passive")],
                      cats, ref=None, regs={(i, g): (T_BEH, f"S8_bouts780_{trs[i]}_{g}", "p_wilcoxon",
                                                      "n_A" if g == "Active" else "n_P")
                                            for i in range(len(trs)) for g in ("Active", "Passive")})
    a, b = T_BEH.loc["S8_bouts780_13to14_AvsP"], T_BEH.loc["S8_bouts780_16to17_AvsP"]
    both = lays[2]
    assert both.means[(1, "Active")] < both.means[(1, "Passive")] and both.means[(3, "Active")] > both.means[(3, "Passive")]
    assert a.n_neg == a.n_families and b.n_pos == b.n_families
    t = fit_label(axs[2], "A12", f"change lower in Active off morphine\n(13→14): {kofn(a.n_neg, a.n_families)} yoke "
                                 f"pairs; higher\nback on morphine (16→17): {kofn(b.n_pos, b.n_families)}", (1.6, -22.5),
                  starts=(1, 3))
    G.arrow(axs[2], t, G.tip(axs[2], both, 1, frm="below"), start=(1.0, -22.5))
    G.arrow(axs[2], t, G.tip(axs[2], both, 3, frm="below"), start=(3.0, -22.5))
    key_between(fig, "A12", "yoke-pair sign-flip; coloured: group vs 0, signed-rank, BH 8"
                if V41 else "yoke-pair exact sign-flip per day pair")
    return done(fig, "A12", "A12_bout_starts_switch.png")


# ================================================================================================ A13 REENG P2
def phase_subtitles(axs, lays, slide, names):
    """fix 1 (12-11): a count subtitle that names the phases when the counts change between them (A13: MORE mice have a
    value from Withdrawal on, so the usual '(from day 14: ...)', which elsewhere means fewer mice after 6099 white died,
    would mislead): 'with values: Baseline / Equal Access N mice, F yoke pairs;' + newline + 'Withdrawal / Re-exposure N
    mice, F pairs' -> written as 'with values: N mice, F yoke pairs' + newline + '(Withdrawal, Re-exposure: N mice, F
    pairs)'; replaces the subtitle text drawn by G.titles and its figure label (check_A.py re-builds it)"""
    for ax, lay in zip(axs, lays):
        cs = [(i, c) for i, c in sorted(lay.counts.items()) if c is not None]
        runs = []
        for i, c in cs:
            if runs and runs[-1][1] == c:
                runs[-1][0].append(names[i])
            else:
                runs.append(([names[i]], c))
        old = G.count_text(lay)
        if len(runs) == 1:
            continue
        dm, dfam = G.design_counts(lay.panel)
        head = runs[0][1]
        pre = "with values: " if head[0] < dm or head[1] < dfam else ""
        assert len(runs) == 2, (slide, lay.panel, runs)
        (n0, c0), (n1, c1) = runs
        txt = f"{pre}{c0[0]} mice, {c0[1]} yoke pairs\n({', '.join(n1)}: {c1[0]} mice, {c1[1]} pairs)"
        hit = [t for t in ax.texts if t.get_text() == old and t.get_transform() == ax.transAxes]
        assert len(hit) == 1, (slide, lay.panel, old)
        hit[0].set_text(txt)
        LABELS[slide][LABELS[slide].index(old)] = txt


def fig_a13():
    """A13 P2 per phase; marks: Active vs Passive group at each phase (A13_P2_*_AvsP) and, bracket over Withdrawal ->
    Re-exposure, on the change (A13_dP2_AvsP, the slide's headline test)"""
    P = pd.read_csv(REENG / "pr2_per_mouse.csv").set_index("mouse_key")
    phs = ["BL", "EA", "WD", "RE"]
    cats = ["Baseline\nd3-5", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-\nexposure\nd17-18"]
    units = ["Baseline", "Equal Access", "day 14", "day 17"]
    names = ["Baseline", "Equal Access", "Withdrawal", "Re-exposure"]
    vals = [P[p] for p in phs]
    fig, axs = G.figure("REENG P2: share of 30-s pauses\nthat end within 2 min", ylim=(-0.34, 1.7) if V41 else (-0.34, 1.48), ybounds=(0, 1),
                        yticks=np.round(np.arange(0, 1.01, 0.2), 1), geom=dict(top=0.71))
    G.use_own_pr_legend(fig)                          # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 3.5)
        lays.append(G.draw(ax, pn, cats, vals, units))
    rule_titles(axs, lays, "A13")
    phase_subtitles(axs, lays, "A13", names)     # fix 1: more mice have values from Withdrawal on - name the phases
    TA = T_A()
    k = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        tops = []
        for i, p in enumerate(phs):
            tid = f"A13_P2_{p}_AvsP"
            rule_families(lay, i, "A", tid)
            t = m_between("A13", ax, lay, i, names[i], vals[i], f"A/{tid}", (TA, tid, "p_signflip", "n_families"))
            if i in (2, 3):
                ax.figure.canvas.draw()
                tops.append(t.get_window_extent().y1)
        y = float(ax.transData.inverted().transform((0, max(tops) + 6.0 * k))[1])
        m_span("A13", ax, lay, 2, 3, "Withdrawal -> Re-exposure", (P.RE - P.WD).round(12), "A/A13_dP2_AvsP",
               (TA, "A13_dP2_AvsP", "p_signflip", "n_families"), y=y)
        if V41:  # v4.1: the 6 changes from own Baseline (BH 6)
            v41_marks("A13", ax, lay, vals, [(1, "Active"), (2, "Active"), (3, "Active"), (1, "Passive"),
                                           (2, "Passive"), (3, "Passive")], names, ref=0)
    r = TA.loc["A13_dP2_AvsP"]
    both = lays[2]
    assert both.means[(2, "Passive")] > both.means[(2, "Active")] and both.means[(3, "Active")] > both.means[(3, "Passive")]
    assert r.effect > 0 and r.n_pos > r.n_families / 2
    t1 = fit_label(axs[2], "A13", f"change from Withdrawal to Re-exposure\nlarger in Active: "
                                  f"{kofn(r.n_pos, r.n_families)} yoke pairs", (1.4, -0.185), starts=(2 - G.OFF, 3 - G.OFF))
    # the arrows point at the Active mice of Withdrawal and Re-exposure (their rise is the change the label names); the
    # Withdrawal gap cannot hold an arrow head: both mean lines cross its centre line inside the gap (fig_grammar.tip)
    for i in (2, 3):
        tp = G.tip(axs[2], both, i, "below:Active")
        G.arrow(axs[2], t1, tp, start=(tp[0], -0.185))
    key_between(fig, "A13", "sign-flip, bracket = change; coloured: vs own Baseline, signed-rank, BH 6" if V41
                else "yoke-pair sign-flip per phase, bracket = the change")
    return done(fig, "A13", "A13_returns_after_pause.png")


# ================================================================================================ A14 ILI peak
def fig_a14():
    """A14 ILI peak, change from the mouse's own Baseline (ms), per phase (Yoked: Active only, the Passive group is on
    replay); marks: each group's change against 0, exact signed-rank (C_early5_*_vsBL_*)"""
    MC = pd.read_csv(MIC / "mouse_change_values.csv")
    keys = ["YK", "EA", "WD", "RE"]
    cats = ["Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-\nexposure\nd17-18"]
    units = ["Yoked", "Equal Access", "day 14", "day 17"]           # (the phases' first days, as on A3 / A4 / A13)
    names = ["Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
    vals = []
    for kk in keys:
        tids = [f"C_early5_{kk}_vsBL_{g}" for g in ("Active", "Passive") if f"C_early5_{kk}_vsBL_{g}" in T_MIC.index]
        vals.append(MC[MC.test_id.isin(tids)].set_index("mouse_key").value)
    fig, axs = G.figure("ILI peak (ms; higher = longer interval):\nchange from own Baseline", ylim=(-122, 168),
                        ybounds=(-50, 125), yticks=range(-50, 101, 50), geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        for i in (0, 1, 3):
            G.band(ax, i - 0.5, i + 0.5)
        zero_line(ax)
        lay = G.draw(ax, pn, cats, vals, units, replay=(0,))
        G.mean_line_gaps(ax, lay)
        for b in [b for b in G.BOXES if b[0] is ax and b[2] == "band label"]:
            x, y = b[1].get_position()
            b[1].set_position((x + 0.24, y))
        lays.append(lay)
    rule_titles(axs, lays, "A14")
    for ax, lay in zip(axs, lays):
        for i, kk in enumerate(keys):
            for g in ("Active", "Passive"):
                tid = f"C_early5_{kk}_vsBL_{g}"
                if tid not in T_MIC.index:
                    assert kk == "YK" and g == "Passive"
                    continue
                v = MC[MC.test_id == tid].set_index("mouse_key").value
                xc = i - G.OFF if g == "Active" else i + G.OFF
                m_group("A14", ax, lay, i, f"{names[i]} {g}", g, v, f"mic/{tid}",
                        (T_MIC, tid, "p_wilcoxon", "n_A" if g == "Active" else "n_P"),
                        y=y_above(ax, xc - 0.15, xc + 0.15, pad_pt=5.5))
    rs = [T_MIC.loc[f"C_early5_{kk}_vsBL_Active"] for kk in ("YK", "EA", "RE")]
    wa, wp = T_MIC.loc["C_early5_WD_vsBL_Active"], T_MIC.loc["C_early5_WD_vsBL_Passive"]
    assert all(r.effect > 0 for r in rs) and wa.effect > 0 and wp.effect > 0 and rs[0].n_A == rs[1].n_A == rs[2].n_A
    t = fit_label(axs[2], "A14", f"above own Baseline: Active {F.f_i(rs[0].n_pos)}, {F.f_i(rs[1].n_pos)} and\n"
                                 f"{F.f_i(rs[2].n_pos)} of {F.f_i(rs[0].n_A)} mice on morphine; Withdrawal:\n"
                                 f"Active {kofn(wa.n_pos, wa.n_A)}, Passive group {kofn(wp.n_pos, wp.n_P)}", (1.5, -86.0),
                  starts=(-G.OFF, 1 - G.OFF, 2 - G.OFF, 2 + G.OFF, 3 - G.OFF))
    both = lays[2]
    for i in (0, 1, 2, 3):        # fix 1: the label names the Withdrawal Active mice too -> an arrow to them
        G.arrow(axs[2], t, G.tip(axs[2], both, i, "below:Active"), start=(i - G.OFF, -86.0))
    G.arrow(axs[2], t, G.tip(axs[2], both, 2, "below:Passive"), start=(2 + G.OFF, -86.0))
    p0, n = floor_new("A14")
    key(fig, "A14", f"exact Wilcoxon signed-rank, change from own Baseline; new cohort alone ({n} mice): smallest p "
                    f"{p0}")
    return done(fig, "A14", "A14_lick_rhythm.png")


# ================================================================================================ deck v3 12-11: new slides
from math import comb  # noqa: E402
from scipy import stats as SS  # noqa: E402


def bh(ps):
    """Benjamini-Hochberg adjusted values (step-up), the slide plan's correction over the columns of one question"""
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    m, run, q = len(ps), 1.0, np.empty(len(ps))
    for rank in range(m, 0, -1):
        i = o[rank - 1]
        run = min(run, ps[i] * m / rank)
        q[i] = run
    return q


def holm(ps):
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    m, run, out = len(ps), 0.0, np.empty(len(ps))
    for r, i in enumerate(o):
        run = max(run, min(1.0, (m - r) * ps[i]))
        out[i] = run
    return out


def tops_px(ax, cols=None):
    """display y of the top of every mark already drawn in ax (optionally only the marks over the given x columns)"""
    ax.figure.canvas.draw()
    out = []
    for a, t, kind in G.BOXES:
        if a is ax and kind == "sig mark":
            x = t.get_position()[0]
            if cols is None or any(abs(x - c) < 0.5 for c in cols):
                out.append(t.get_window_extent().y1)
    return out


def phase_fig(slide, vals, tids, tab, famsrc, pfield, ylab, ylim, ybounds, yticks, fname, label, key_words, qmap=None,
              within=False):
    """A3-like figure of one measure by phase (Baseline, Yoked = Active only, Equal Access, Withdrawal, Re-exposure):
    marks = yoke-pair exact sign-flip per compared phase (the registered p of tab); label in the both-cohorts panel.
    qmap (fix 1, 12-11; A3lpm): panel -> {test_id: (q, p, n, floor)} = the BH q of the source package's correction
    family recomputed inside each panel; the mark then shows q (the drawn values' sign-flip p is asserted = p)"""
    fig, axs = G.figure(ylab, ylim=ylim, ybounds=ybounds, yticks=yticks, geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 4.5)
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS, replay=(1,),
                     replay_y=ybounds[1] + 0.02 * (ylim[1] - ylim[0]))   # replay text above the data
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, slide)
    for ax, lay in zip(axs, lays):
        for i, k in enumerate(PH_KEYS):
            if k == "Yoked":
                continue
            rule_families(lay, i, famsrc, tids[k])
            if qmap is None:
                m_between(slide, ax, lay, i, PH_NAME[k], vals[i], f"{famsrc}/{tids[k]}",
                          (tab, tids[k], pfield, "n_families"))
                continue
            p, n, fl = G.family_sign_flip(vals[i], lay.panel)
            q, p_d, n_d, _ = qmap(lay.panel)[tids[k]]
            assert abs(p - p_d) < 1e-12 and n == n_d, (slide, lay.panel, k, p, p_d, n, n_d)
            _reg(slide, lay, p, n, (tab, tids[k], pfield, "n_families"))
            if lay.panel == "both":
                assert abs(q - float(tab.loc[tids[k], "q_bh"])) < 1e-12, (slide, k)
            G.stars(ax, lay, i, q, y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5),
                    what="yoke-pair sign-flip, BH")
            _row(slide, lay, PH_NAME[k], "between_bh", f"{famsrc}/{tids[k]}", q, n, fl, p_raw=p)
        if within:   # v4.1: the 7 changes from own Baseline (BH 7)
            v41_marks(slide, ax, lay, vals, SPEC7, [PH_NAME[k] for k in PH_KEYS], ref=0)
    both = lays[2]
    t = fit_label(axs[2], slide, label, (3.0, ylim[0] + 0.16 * (ylim[1] - ylim[0])), starts=(2, 3, 4))
    for i in (2, 3, 4):
        G.arrow(axs[2], t, G.tip(axs[2], both, i, frm="below"), start=(float(i), ylim[0] + 0.16 * (ylim[1] - ylim[0])))
    key_between(fig, slide, key_words)
    return done(fig, slide, fname), lays


def fig_a3lpm():
    """audit H10: licks/min by phase (LICK_PUPIL_PATTERNS a_lpm_*; lpm_w of mouse_phase_values.csv)"""
    L = pd.read_csv(LPP / "mouse_phase_values.csv")
    tids = {k: f"a_lpm_{s}" for k, s in zip(PH_KEYS, ("BL", "YK", "EA", "WD", "RE"))}
    vals = []
    for k in PH_KEYS:
        v = L[L.phase == PH_NAME[k]].set_index("mouse_key").lpm_w.dropna()
        if k == "Yoked":
            v = v[[m for m in v.index if S.GROUP[m] == "Active"]]
        vals.append(v)
    r = {k: T_LP.loc[tids[k]] for k in ("EqualAccess", "Withdrawal", "Re-exposure")}
    assert r["EqualAccess"].n_pos == r["EqualAccess"].n_families and r["Re-exposure"].n_pos == r["Re-exposure"].n_families
    assert r["Withdrawal"].n_neg == r["Withdrawal"].n_families
    lbl = (f"Active higher on morphine:\nEqual Access {kofn(r['EqualAccess'].n_pos, r['EqualAccess'].n_families)}, "
           f"Re-exposure\n{kofn(r['Re-exposure'].n_pos, r['Re-exposure'].n_families)}; Passive group higher in\n"
           f"Withdrawal: {kofn(r['Withdrawal'].n_neg, r['Withdrawal'].n_families)} yoke pairs")
    n_a = int((T_LP.comparison == "a").sum())            # the package's Active vs Passive group tests (BH family)
    path, lays = phase_fig("A3lpm", vals, tids, T_LP, "lp", "p_head", "licks/min\n(first 780 s)",
                           (-62, 128) if V41 else (-62, 112), (0, 80),
                           range(0, 81, 20), "A3lpm_licks_per_min_by_phase.png", lbl,
                           (f"yoke-pair sign-flip, BH {n_a}; coloured: vs own Baseline, signed-rank, BH 7"
                            if V41 else f"yoke-pair sign-flip, BH over {n_a} Active vs Passive group tests"), qmap=a_q,
                           within=V41)
    return path


AQ = {}


def a_q(panel):
    """fix 1 (12-11): the yoke-pair exact sign-flip of every one of the package's 32 Active vs Passive group tests
    (comparison a; family_values.csv d) inside a panel, BH over them = the package's own rule (RULES_v3 V3-1: the mark is
    the BH q); {test_id: (q, p, n yoke pairs, floor)}; both cohorts = the package's p_head / q_bh (asserted)"""
    if panel in AQ:
        return AQ[panel]
    FV = pd.read_csv(LPP / "family_values.csv")
    ta = T_LP[T_LP.comparison == "a"]
    rows = []
    for tid in ta.index:
        f = FV[FV.test_id == tid]
        d = f.d.to_numpy(float) if panel == "both" else f[f.cohort == panel].d.to_numpy(float)
        p, fl = S.signflip_exact(S.rv(d))
        rows.append((tid, float(p), len(d), float(fl)))
    q = bh([r[1] for r in rows])
    out = {tid: (float(qq), p, n, fl) for (tid, p, n, fl), qq in zip(rows, q)}
    if panel == "both":
        for tid in ta.index:
            assert abs(out[tid][1] - T_LP.loc[tid, "p_head"]) < 1e-12 and abs(out[tid][0] - T_LP.loc[tid, "q_bh"]) < 1e-12, tid
    AQ[panel] = out
    return out


# ================================================================================================ v3.1 12-12: A4iri
# user 2026-12-12 ('iti' = "Interval between drops"): COMBINED\DROP_INTERVAL_20261212 (RULES.md sealed 08:38 before any
# result; EXPLORATORY). interval between drops, drops 1-11 = median of the first 10 intervals of the session (each next
# drop needs 2-11 licks: the same work for every mouse, day and cohort). Marks: Active vs Passive group = yoke-pair exact
# sign-flip, BH over the 4 compared phases; coloured short brackets = the within-group changes from own Baseline the
# title names, exact Wilcoxon signed-rank, BH over the package's 7 within-group tests; in a cohort panel both corrections
# are re-done inside that cohort (the package's panel_tests.csv; the drawn values' p asserted equal to it)
DI_SHORT = {"Baseline": "BL", "Yoked": "YK", "EqualAccess": "EA", "Withdrawal": "WD", "Re-exposure": "RE"}
DI_WITHIN = ((1, "Active", "Yoked"), (2, "Active", "EqualAccess"), (2, "Passive", "EqualAccess"),
             (4, "Active", "Re-exposure"), (4, "Passive", "Re-exposure"))
DI_WITHIN_ALL = ((1, "Active", "Yoked"), (2, "Active", "EqualAccess"), (3, "Active", "Withdrawal"),
                 (4, "Active", "Re-exposure"), (2, "Passive", "EqualAccess"), (3, "Passive", "Withdrawal"),
                 (4, "Passive", "Re-exposure"))     # v4.1: the whole BH-7 family of DROP_INTERVAL drawn
DQ = {}


def di_panel(panel):
    """the package's 11 sealed tests inside one panel: p, n, BH q within the panel (a: 4 tests, b: 7 tests)"""
    if panel not in DQ:
        t = pd.read_csv(DIP / "panel_tests.csv")
        DQ[panel] = t[t.panel == panel].set_index("test_id")
    return DQ[panel]


def fig_a4iri():
    """v3.1: interval between drops (drops 1-11) by phase; Yoked = Active only (the Passive group's drops were delivered
    by replay at its partner's times, so its intervals are the partner's: not drawn)"""
    M = pd.read_csv(DIP / "mouse_phase_values.csv")
    vals = []
    for k in PH_KEYS:
        v = M[M.phase == PH_NAME[k]].set_index("mouse_key").iri_d11.dropna()
        if k == "Yoked":
            v = v[[m for m in v.index if S.GROUP[m] == "Active"]]
        vals.append(v)
    ylim, ybounds = (-17.0, 38.0), (0.0, 25.0)
    fig, axs = G.figure("interval between drops (s)\nmedian of drops 1-11", ylim=ylim, ybounds=ybounds,
                        yticks=range(0, 26, 5), geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 3.5, 4.5)                          # Re-exposure: the message's gap
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS, replay=(1,), replay_y=ybounds[1] + 0.02 * (ylim[1] - ylim[0]))
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A4iri")
    k_ = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        pt = di_panel(lay.panel)
        for i, k in enumerate(PH_KEYS):
            if k == "Yoked":
                continue
            tid = f"a_iri_d11_{DI_SHORT[k]}"
            rule_families(lay, i, "di", tid)
            p, n, fl = G.family_sign_flip(vals[i], lay.panel)
            assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), ("A4iri", lay.panel, k, p, n)
            _reg("A4iri", lay, p, n, (T_DI, tid, "p_head", "n_families"))
            q = float(pt.loc[tid, "q_bh_panel"])
            if lay.panel == "both":
                assert abs(q - float(T_DI.loc[tid, "q_bh"])) < 1e-12, ("A4iri", k)
            G.stars(ax, lay, i, q, y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5),
                    what="yoke-pair sign-flip, BH over 4")
            _row("A4iri", lay, PH_NAME[k], "between_bh", f"di/{tid}", q, n, fl, p_raw=p)
        rows = {}
        for j, g, ph in (DI_WITHIN_ALL if V41 else DI_WITHIN):   # the title's within-group changes (v4.1: all 7)
            tid = f"b_iri_d11_{DI_SHORT[ph]}_{g}"
            if j not in rows:
                tp = tops_px(ax, [j])
                rows[j] = (float(ax.transData.inverted().transform((0, max(tp) + 7.0 * k_))[1]) if tp
                           else y_above(ax, j - G.OFF - 0.2, j + G.OFF + 0.2, pad_pt=5.5))
            mk_ = [m for m in vals[j].index if S.GROUP[m] == g and m in vals[0].index]
            delta = pd.Series({m: float(vals[j][m]) - float(vals[0][m]) for m in mk_})
            p, n, fl = G.within_signrank(delta, g, lay.panel)
            assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), ("A4iri", lay.panel, tid, p, n)
            _reg("A4iri", lay, p, n, (T_DI, tid, "p_head", "n"))
            q = float(pt.loc[tid, "q_bh_panel"])
            if lay.panel == "both":
                assert abs(q - float(T_DI.loc[tid, "q_bh"])) < 1e-12, ("A4iri", tid)
            G.stars_group(ax, lay, j, g, q, y=rows[j], what=f"{g}: change from own Baseline, BH over 7")
            _row("A4iri", lay, f"{PH_NAME[ph]} {g}", f"within_{g}_bh", f"di/{tid}", q, n, fl, p_raw=p)
    wd, re_ = T_DI.loc["a_iri_d11_WD"], T_DI.loc["a_iri_d11_RE"]
    both = lays[2]
    assert both.means[(3, "Active")] > both.means[(3, "Passive")] and both.means[(4, "Active")] < both.means[(4, "Passive")]
    assert re_.n_neg >= re_.n_families - 1 and re_.q_bh < 0.05
    yl = ylim[0] + 0.17 * (ylim[1] - ylim[0])
    t = fit_label(axs[2], "A4iri", f"Re-exposure: Active shorter than\nits Passive group in "
                                   f"{kofn(re_.n_neg, re_.n_families)} yoke pairs", (3.4, yl), starts=(4,))
    G.arrow(axs[2], t, G.tip(axs[2], both, 4, frm="below"), start=(4.0, yl))
    key_between(fig, "A4iri", "yoke-pair sign-flip; coloured: vs own Baseline, signed-rank; BH per panel")
    return done(fig, "A4iri", "A4iri_interval_between_drops.png")


def fig_a12bp():
    """audit H09: bout starts / min by phase (microstructure A_bout_starts_min_*; exact lick times = headline)"""
    M = pd.read_csv(MIC / "mouse_phase_values.csv")
    tids = {k: f"A_bout_starts_min_{s}_AvsP" for k, s in zip(PH_KEYS, ("BL", "YK", "EA", "WD", "RE"))}
    vals = []
    for k in PH_KEYS:
        v = M[M.phase == PH_NAME[k]].set_index("mouse_key").h_bout_starts_min.dropna()
        if k == "Yoked":
            v = v[[m for m in v.index if S.GROUP[m] == "Active"]]
        vals.append(v)
    ea, wd, re_ = (T_MIC.loc[tids[k]] for k in ("EqualAccess", "Withdrawal", "Re-exposure"))
    assert ea.n_pos == ea.n_families and re_.n_pos == re_.n_families and wd.effect < 0
    lbl = (f"Active higher on morphine:\nEqual Access {kofn(ea.n_pos, ea.n_families)}, Re-exposure\n"
           f"{kofn(re_.n_pos, re_.n_families)}; Withdrawal: Passive group\nhigher in {kofn(wd.n_neg, wd.n_families)} yoke pairs")
    path, lays = phase_fig("A12bp", vals, tids, T_MIC, "mic", "p_signflip", "bout starts / min\n(first 780 s)",
                           (-11, 24) if V41 else (-11, 21),
                           (0, 15), range(0, 16, 5), "A12bp_bout_starts_by_phase.png", lbl,
                           ("yoke-pair sign-flip; coloured: vs own Baseline, signed-rank, BH over 7" if V41 else
                            "yoke-pair exact sign-flip per phase"), within=V41)
    return path


def fig_a12ibi():
    """v3.3 (user 12-12 'bout interval?' -> 'Yes, add it'): inter-bout interval by phase (LICK_PUPIL_PATTERNS a_ibi_s_*;
    ibi_s_w of mouse_phase_values.csv); marks = the package's BH q over its 32 Active vs Passive group tests (a_q, as
    A3lpm); label + arrow = the Equal Access gap (the only q < 0.05 column)"""
    L = pd.read_csv(LPP / "mouse_phase_values.csv")
    tids = {k: f"a_ibi_s_{s}" for k, s in zip(PH_KEYS, ("BL", "YK", "EA", "WD", "RE"))}
    vals = []
    for k in PH_KEYS:
        v = L[L.phase == PH_NAME[k]].set_index("mouse_key").ibi_s_w.dropna()
        if k == "Yoked":
            v = v[[m for m in v.index if S.GROUP[m] == "Active"]]
        vals.append(v)
    ylim, ybounds = ((-24.0, 54.0) if V41 else (-24.0, 46.0)), (0.0, 32.0)
    fig, axs = G.figure("inter-bout interval (s)\n(first 780 s)", ylim=ylim, ybounds=ybounds, yticks=range(0, 31, 5),
                        geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS, replay=(1,), replay_y=ybounds[1] + 0.02 * (ylim[1] - ylim[0]))
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A12ibi")
    for ax, lay in zip(axs, lays):
        for i, k in enumerate(PH_KEYS):
            if k == "Yoked":
                continue
            rule_families(lay, i, "lp", tids[k])
            p, n, fl = G.family_sign_flip(vals[i], lay.panel)
            q, p_d, n_d, _ = a_q(lay.panel)[tids[k]]
            assert abs(p - p_d) < 1e-12 and n == n_d, ("A12ibi", lay.panel, k, p, p_d, n, n_d)
            _reg("A12ibi", lay, p, n, (T_LP, tids[k], "p_head", "n_families"))
            if lay.panel == "both":
                assert abs(q - float(T_LP.loc[tids[k], "q_bh"])) < 1e-12, ("A12ibi", k)
            G.stars(ax, lay, i, q, y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5),
                    what="yoke-pair sign-flip, BH")
            _row("A12ibi", lay, PH_NAME[k], "between_bh", f"lp/{tids[k]}", q, n, fl, p_raw=p)
        if V41:      # v4.1: the 7 changes from own Baseline (BH 7)
            v41_marks("A12ibi", ax, lay, vals, SPEC7, [PH_NAME[k] for k in PH_KEYS], ref=0)
    ea = T_LP.loc["a_ibi_s_EA"]
    both = lays[2]
    assert both.means[(2, "Active")] < both.means[(2, "Passive")] and ea.q_bh < 0.05 and ea.effect < 0
    yl = ylim[0] + 0.17 * (ylim[1] - ylim[0])
    t = fit_label(axs[2], "A12ibi", f"Equal Access: Active shorter in\n{kofn(ea.n_neg, ea.n_families)} yoke pairs",
                  (2.0, yl), starts=(2,))
    G.arrow(axs[2], t, G.tip(axs[2], both, 2, frm="below"), start=(2.0, yl))
    n_a = int((T_LP.comparison == "a").sum())
    key_between(fig, "A12ibi", f"yoke-pair sign-flip, BH {n_a}; coloured: vs own Baseline, signed-rank, BH 7"
                if V41 else f"yoke-pair sign-flip, BH over {n_a} Active vs Passive group tests")
    return done(fig, "A12ibi", "A12ibi_inter_bout_interval.png")


# ------------------------------------------------------------------------------------------------ A8pre (audit H02)
def fig_a8pre():
    """the pre-registered P1 / S1-S4 as registered: column 0 = P1 / S1 lag of every Active mouse, column 1 = S2 change
    13 -> 14 of every mouse; marks = the registered tests recomputed on the drawn values (asserted equal)"""
    LAG4 = os.environ.get("PI_V4_LAG") == "1"     # v4.2 (user 12-12): + the Passive-group lag (not registered)
    lag_all = (PLICK[14] - (PLICK[15] + PLICK[16]) / 2).dropna()
    lag = (PLICK[14] - (PLICK[15] + PLICK[16]) / 2)
    lag = lag[[k for k in lag.index if S.GROUP[k] == "Active"]].dropna()
    reg_lag = mvals("S5_lag_pooled_desc")
    assert all(abs(lag[k] - reg_lag[k]) < 1e-9 for k in reg_lag.index) and len(reg_lag) == len(lag)
    chg = (PLICK[14] - PLICK[13]).dropna()
    cats = ["P1 / S1: lag\n(day 14 − mean\nof days 15-16)", "S2: change\nday 13 → 14"]
    units = ["P1 lag", "S2 change"]
    fig, axs = G.figure("p(lick) difference", ylim=(-1.12, 1.24), ybounds=(-0.5, 0.75),
                        yticks=np.round(np.arange(-0.5, 0.76, 0.25), 2), geom=dict(top=0.71))
    G.use_own_pr_legend(fig)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 1.5)
        zero_line(ax)
        lay = G.draw(ax, pn, cats, [lag_all if LAG4 else lag, chg], units)
        G.mean_line_segments(ax, lay, [])          # two different measures (lag, S2 change): no mean line joins them
        if not LAG4:
            lay.counts[0] = None                   # Active only (the registered P1 / S1 is about the Active mice)
        lays.append(lay)
    rule_titles(axs, lays, "A8pre")
    A = [k for k in S.MICE if S.GROUP[k] == "Active"]
    Pm = [k for k in S.MICE if S.GROUP[k] == "Passive"]
    coh = lambda ks, c: [k for k in ks if S.COHORT[k] == c and k in chg.index]  # noqa: E731  (mice with day 14)
    y = lag[A].to_numpy(float)
    X = np.c_[np.ones(len(y)), [1.0 if S.COHORT[k] == "prev" else -1.0 for k in A]]
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    se = np.sqrt((res @ res / (len(y) - 2)) * np.linalg.inv(X.T @ X)[0, 0])
    p_s1 = 2 * SS.t.sf(abs(b[0] / se), len(y) - 2)
    p_s2 = SS.ttest_ind(chg[coh(A, "new")], chg[coh(Pm, "new")], equal_var=False).pvalue
    p_s3 = SS.ttest_1samp((PLICK[17] - PLICK[16])[coh(A, "new")], 0.0).pvalue
    p_s4 = SS.ttest_1samp(((PLICK[17] - PLICK[16]).abs() - chg.abs())[coh(A, "new")], 0.0).pvalue
    hol = holm([p_s1, p_s2, p_s3, p_s4])
    lag_p = {"prev": SS.ttest_1samp(lag[coh(A, "prev")], 0.0).pvalue, "new": SS.ttest_1samp(lag[coh(A, "new")], 0.0).pvalue,
             "both": hol[0]}
    s2_p = {"prev": SS.ttest_ind(chg[coh(A, "prev")], chg[coh(Pm, "prev")], equal_var=False).pvalue, "new": hol[1]}
    for v, tid, f in ((lag_p["prev"], "S5_P1_prev_ref", "p_prereg"), (lag_p["new"], "S5_P1_new", "p_prereg"),
                      (lag_p["both"], "S5_S1_pooled", "p_holm"), (s2_p["prev"], "S6_S2_prev_ref", "p_prereg"),
                      (s2_p["new"], "S6_S2_new", "p_holm")):
        assert abs(v - T_BEH.loc[tid, f]) < 1e-9, (tid, f, v, T_BEH.loc[tid, f])
    k = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        pn = lay.panel
        nA = len(lag[A] if pn == "both" else lag[coh(A, pn)])
        if LAG4:     # v4.2: black = Active vs Passive group lag, then one row: red (registered) + blue (not registered)
            TLP = pd.read_csv(PH / "COMBINED" / "TST_LAG_20261212" / "tables" / "panel_tests.csv")
            ptl = TLP[TLP.panel == pn].set_index("test_id")
            p2, n2, fl2 = G.family_sign_flip(lag_all, pn)
            assert abs(p2 - float(ptl.loc["LAG_L2_AvsP", "p"])) < 1e-12 and n2 == int(ptl.loc["LAG_L2_AvsP", "n"])
            G.stars(ax, lay, 0, p2, y=y_above(ax, -G.OFF - 0.03, G.OFF + 0.03, pad_pt=5.5),
                    what="not registered: Active vs Passive group lag")
            _row("A8pre", lay, "lag, Active vs Passive group", "between_notreg", "tl/LAG_L2_AvsP", p2, n2, fl2)
            ax.figure.canvas.draw()
            tp = [tt.get_window_extent().y1 for a, tt, kd in G.BOXES if a is ax and kd == "sig mark"
                  and abs(tt.get_position()[0]) <= 0.55]
            yrow = float(ax.transData.inverted().transform((0, max(tp) + 7.0 * k))[1])
            t = G.stars_group(ax, lay, 0, "Active", lag_p[pn], y=yrow, what="registered lag test")
            pl = lag_all[[m for m in lag_all.index if S.GROUP[m] == "Passive"]].round(9)
            p1, n1, fl1 = G.within_signrank(pl, "Passive", pn)
            assert abs(p1 - float(ptl.loc["LAG_L1_Passive_vs0", "p"])) < 1e-12 and \
                n1 == int(ptl.loc["LAG_L1_Passive_vs0", "n"])
            G.stars_group(ax, lay, 0, "Passive", p1, y=yrow, what="not registered: Passive lag vs 0")
            _row("A8pre", lay, "lag, Passive group", "within_Passive_notreg", "tl/LAG_L1_Passive_vs0", p1, n1, fl1)
        else:
            t = G.stars_group(ax, lay, 0, "Active", lag_p[pn], what="registered lag test")
        _row("A8pre", lay, "P1 / S1 lag", "prereg_lag_holm" if pn == "both" else "prereg_lag_t", "beh/S5", lag_p[pn], nA,
             0.0, p_raw=p_s1 if pn == "both" else lag_p[pn])
        if pn == "both":
            p, n, fl = G.family_sign_flip(chg, "both")
            assert abs(p - T_BSG.loc["p_lick|T3|14|between", "p_head"]) < 1e-12
            G.stars(ax, lay, 1, p, y=y_above(ax, 1 - G.OFF - 0.03, 1 + G.OFF + 0.03, pad_pt=5.5), what="yoke-pair sign-flip")
            _row("A8pre", lay, "S2 change", "between", "bsg/p_lick|T3|14|between", p, n, fl)
        else:
            G.stars(ax, lay, 1, s2_p[pn], y=y_above(ax, 1 - G.OFF - 0.03, 1 + G.OFF + 0.03, pad_pt=5.5),
                    what="registered S2 test")
            _row("A8pre", lay, "S2 change", "prereg_s2_holm" if pn == "new" else "prereg_s2_welch", "beh/S6", s2_p[pn],
                 len(chg[coh(A, pn)]) + len(chg[coh(Pm, pn)]), 0.0, p_raw=p_s2 if pn == "new" else s2_p[pn])
        assert t is not None
    rn, rb = T_BEH.loc["S5_P1_new"], T_BEH.loc["S5_lag_pooled_desc"]
    a8a, a8p = T_A().loc["A8_plick_13to14_Active"], T_A().loc["A8_plick_13to14_Passive"]
    assert a8a.n_neg_new == a8a.n_new and a8p.n_pos_new == a8p.n_new
    new = lays[1]
    HUMAN = __import__("os").environ.get("PI_V4_HUMAN") == "1"     # v4 (user 12-12): no 'above 0' wording
    t1 = fit_label(axs[1], "A8pre", (f"P1: day 14 higher than days 15-16\nin {kofn(rn.n_pos, rn.n_A)} Active mice: "
                                     "not replicated") if HUMAN else
                   f"P1: lag above 0 in {kofn(rn.n_pos, rn.n_A)}\nActive mice: not replicated", (0.35, -0.86),
                   starts=(-G.OFF,))
    G.arrow(axs[1], t1, G.tip(axs[1], new, 0, "below:Active"), start=(-G.OFF, -0.86))
    t2 = fit_label(axs[2], "A8pre", (f"S1 (both cohorts): day 14 higher than\ndays 15-16 in {kofn(rb.n_pos, rb.n_A)} "
                                     f"Active mice;\nS2 split: Active down, Passive group up") if HUMAN else
                   (f"S1 (both cohorts): lag above 0\nin {kofn(rb.n_pos, rb.n_A)} Active mice; S2 split:\n"
                    f"Active down, Passive group up"), (0.48, -0.84), starts=(-G.OFF, 1.0))
    G.arrow(axs[2], t2, G.tip(axs[2], lays[2], 0, "below:Active"), start=(-G.OFF, -0.84))
    G.arrow(axs[2], t2, G.tip(axs[2], lays[2], 1, frm="below"), start=(1.0, -0.84))
    key(fig, "A8pre", "red: registered lag t (S1 Holm); S2 Welch t (Holm), both cohorts sign-flip; lag black / blue: "
                      "not registered" if LAG4 else
        "registered: lag one-sample t (S1 Holm), S2 Welch t (Holm); both-cohort S2: yoke-pair sign-flip")
    return done(fig, "A8pre", "A8pre_preregistered.png")


# ------------------------------------------------------------------------------------------------ log2 ratio axis
def ratio_ticks(axs, lo, hi):
    """y ticks of a log2 ratio axis written as x ratios (x1/16 ... x256); the dashed x1 line = no change"""
    ticks = list(range(lo, hi + 1, 2))
    lab_ = {t: ("×1" if t == 0 else (f"×{2 ** t}" if t > 0 else f"×1/{2 ** -t}")) for t in ticks}
    for ax in axs:
        ax.set_yticks(ticks)
        ax.set_yticklabels([lab_[t] for t in ticks], fontsize=G.FS["tick"], color=G.INK2)


def mw_exact(a, b):
    """exact two-sided Mann-Whitney (all C(n, n_a) relabellings, ties by mid-ranks); AUC of a over b"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    x = np.r_[a, b]
    r = SS.rankdata(x)
    n = len(a)
    E = n * (len(x) + 1) / 2.0
    obs = abs(r[:n].sum() - E)
    cnt = tot = 0
    for c in __import__("itertools").combinations(range(len(x)), n):
        tot += 1
        cnt += abs(r[list(c)].sum() - E) >= obs - 1e-9
    return cnt / tot, (r[:n].sum() - n * (n + 1) / 2) / (n * len(b))


PLAN_MK = None


def plan_mark(slide, panel, column, test, group):
    """the slide plan's mark row (deck\\PI_ADD_TRANSITIONS_20261210\\marks_pvalues.csv): (p, q_bh, mark)"""
    global PLAN_MK
    if PLAN_MK is None:
        PLAN_MK = pd.read_csv(PLAN).set_index("mark_id")
    r = PLAN_MK.loc[f"{slide}|{panel}|{column}|{test}|{group}"]
    return float(r.p), float(r.q_bh), str(r.mark)


# ------------------------------------------------------------------------------------------------ A9t1 (slide C)
MK_BOTH = {}


def fig_a9t1():
    """the pre-registered I13 test 1 (16 -> 17) and its no-switch control 17 -> 18; cohort panels = the pre-registered
    exact Mann-Whitney, BH over the 2 windows of a day pair; both cohorts = the yoke-pair sign-flip, BH over all 4
    compared columns of the panel (main-session decision 12-11, V3_TODO C2: rule 10 'one question with many columns =
    BH in its panel', the conservative reading; = the slide plan's marks_pvalues.csv q values in every panel)"""
    V = compute_A.t1_values()
    keys = [("16->17", "first"), ("16->17", "last"), ("17->18", "first"), ("17->18", "last")]
    cols = ["16 → 17 first 5 min", "16 → 17 last 5 min", "17 → 18 first 5 min", "17 → 18 last 5 min"]
    plan_cols = ["16->17 first 5 min", "16->17 last 5 min", "17->18 first 5 min", "17->18 last 5 min"]
    cats = ["16 → 17\nfirst 5 min", "16 → 17\nlast 5 min", "17 → 18\nfirst 5 min\n(control)", "17 → 18\nlast 5 min\n(control)"]
    vals = [V[k] for k in keys]
    fig, axs = G.figure("change in licks from the day before\n(log2 ratio)", ylim=(-12.0, 14.6), ybounds=(-5, 9.5),
                        yticks=range(-4, 9, 2), xlabel="day pair and window", geom=dict(top=0.71, left=0.09))
    G.use_own_pr_legend(fig)
    ratio_ticks(axs, -4, 8)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 1.5)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, cols))
    rule_titles(axs, lays, "A9t1")
    TA = T_A()
    pname = {"prev": "previous", "new": "new", "both": "both"}
    for ax, lay in zip(axs, lays):
        pn = lay.panel
        raw = []
        for i, (pr, nm) in enumerate(keys):
            tid = f"A9t1_{pr.replace('->', 'to')}_{nm}_AvsP"
            rule_families(lay, i, "A", tid)
            v = vals[i]
            if pn == "both":
                p, n, fl = G.family_sign_flip(v, "both")
                assert abs(p - TA.loc[tid, "p_signflip"]) < 1e-12
            else:
                ks = [k for k in v.index if S.COHORT[k] == pn]
                a = [v[k] for k in ks if S.GROUP[k] == "Active"]
                b_ = [v[k] for k in ks if S.GROUP[k] == "Passive"]
                p, _ = mw_exact(a, b_)
                n, fl = len(a) + len(b_), 1.0 / comb(len(a) + len(b_), len(a)) * 2
            raw.append((p, n, fl))
        if pn == "both":                          # merge 12-11 (C2): BH over all 4 compared columns of the panel
            qs = list(bh([x[0] for x in raw]))
        else:                                     # cohort panels: BH over the 2 windows of one day pair
            qs = [q for d in (0, 2) for q in bh([raw[d][0], raw[d + 1][0]])]
        for i in range(4):
            p, n, fl = raw[i]
            test = "yoke-pair sign-flip" if pn == "both" else "pre-registered Mann-Whitney"
            pp, pq, pm = plan_mark("C", pname[pn], plan_cols[i], test, "A-P")
            assert abs(pp - p) < 1e-9, (pn, cols[i])               # the plan's raw p, every panel
            # the slide plan's q and mark, every panel (its both-cohorts q values are BH over its 4 columns)
            assert abs(pq - qs[i]) < 1e-9 and pm == G.sig_text(qs[i]), (pn, cols[i], pq, qs[i])
            G.stars(ax, lay, i, qs[i], y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5), what=test)
            _row("A9t1", lay, cols[i], "between_bh" if pn == "both" else "mw_bh", f"t1/{cols[i]}", qs[i], n, fl,
                 p_raw=p)
            if pn == "both":
                MK_BOTH[cols[i]] = qs[i]
    r = TA.loc["A9t1_16to17_first_AvsP"]
    rl, cl = TA.loc["A9t1_16to17_last_AvsP"], TA.loc["A9t1_17to18_last_AvsP"]
    na = TA.loc["A9t1_16to17_first_Active"]
    assert r.n_pos == r.n_families and na.n_pos_new == na.n_new
    # fix 1 (12-11): the new cohort's label says 'both windows' -> an arrow into each 16 -> 17 window; the both-cohorts
    # label points at the part specific to the switch = the last 5 min (the no-switch 17 -> 18 control also splits in its
    # first 5 min: previous * / both **), 16 -> 17 against the 17 -> 18 control
    assert G.sig_text(MK_BOTH["16 → 17 last 5 min"]) != "ns" and G.sig_text(MK_BOTH["17 → 18 last 5 min"]) == "ns"
    assert G.sig_text(MK_BOTH["17 → 18 first 5 min"]) != "ns"
    t = fit_label(axs[1], "A9t1", f"pre-registered: all {F.f_i(na.n_new)} Active above\nall "
                                  f"{F.f_i(TA.loc['A9t1_16to17_first_Passive', 'n_new'])} Passive-group mice,\nboth windows",
                  (1.0, -8.6), starts=(0.0, 1.0))
    G.arrow(axs[1], t, G.tip(axs[1], lays[1], 0, frm="below"), start=(0.0, -8.6))
    G.arrow(axs[1], t, G.tip(axs[1], lays[1], 1, frm="below"), start=(1.0, -8.6))
    t2 = fit_label(axs[2], "A9t1", f"last 5 min, Active above its partner(s):\n{kofn(rl.n_pos, rl.n_families)} yoke pairs "
                                   f"at 16 → 17;\nno detectable split at 17 → 18 ({kofn(cl.n_pos, cl.n_families)})",
                   (2.0, -8.6), starts=(1.0, 3.0))
    G.arrow(axs[2], t2, G.tip(axs[2], lays[2], 1, frm="below"), start=(1.0, -8.6))
    G.arrow(axs[2], t2, G.tip(axs[2], lays[2], 3, frm="below"), start=(3.0, -8.6))
    fl = F.f_p(2.0 / comb(8, 4))
    key(fig, "A9t1", f"cohorts: pre-registered Mann-Whitney, BH 2 windows; both: yoke-pair sign-flip, BH 4 columns; "
                     f"smallest new p {fl}")
    return done(fig, "A9t1", "A9t1_I13_test1.png")


# ------------------------------------------------------------------------------------------------ A10d15 (slide A)
def fig_a10d15():
    """day 14 and day 15 against day 13, first 2 min and after minute 2 (tests_A.csv A10_*); marks: black = yoke pairs
    A - P (sign-flip), red = Active change from day 13 (signed-rank), each BH over the 4 columns of a panel; red bracket
    per day = Active D2 (signed-rank, BH over the 2 days) - the slide plan A"""
    VA = pd.read_csv(TAB / "values_A.csv")
    ids = ["A10_e2_13to14", "A10_r2_13to14", "A10_e2_13to15", "A10_r2_13to15"]
    vals = [VA[VA.test_id.isin([f"{t}_Active", f"{t}_Passive"])].set_index("mouse_key").value for t in ids]
    D2 = {d: VA[VA.test_id.isin([f"A10_D2_13to{d}_Active", f"A10_D2_13to{d}_Passive"])].set_index("mouse_key").value
          for d in (14, 15)}
    cols = ["day 14 first 2 min", "day 14 after minute 2", "day 15 first 2 min", "day 15 after minute 2"]
    cats = ["day 14\nfirst 2 min", "day 14\nafter min 2", "day 15\nfirst 2 min", "day 15\nafter min 2"]
    fig, axs = G.figure("change in licks from day 13\n(log2 ratio)", ylim=(-9.8, 10.2), ybounds=(-5.2, 4.4),
                        yticks=range(-4, 5, 2), xlabel="day and window", geom=dict(top=0.71, left=0.09))
    G.use_own_pr_legend(fig)
    ratio_ticks(axs, -4, 4)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 3.5)
        if pn == "new":
            G.band(ax, -0.5, 1.5)
        zero_line(ax)
        lay = G.draw(ax, pn, cats, vals, cols)
        G.mean_line_segments(ax, lay, [(0, 1), (2, 3)])
        lays.append(lay)
    rule_titles(axs, lays, "A10d15")
    TA = T_A()
    pname = {"prev": "previous", "new": "new", "both": "both"}
    k = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        pn = lay.panel
        for i, t in enumerate(ids):
            rule_families(lay, i, "A", f"{t}_AvsP")
        pa = [G.within_signrank(vals[i], "Active", pn) for i in range(4)]
        pb = [G.family_sign_flip(vals[i], pn) for i in range(4)]
        pd2 = [G.within_signrank(D2[d], "Active", pn) for d in (14, 15)]
        qa, qb, qd = bh([x[0] for x in pa]), bh([x[0] for x in pb]), bh([x[0] for x in pd2])
        if pn == "both":
            for i, t in enumerate(ids):
                assert abs(pa[i][0] - TA.loc[f"{t}_Active", "p_wilcoxon"]) < 1e-12
                assert abs(pb[i][0] - TA.loc[f"{t}_AvsP", "p_signflip"]) < 1e-12
            for j, d in enumerate((14, 15)):
                assert abs(pd2[j][0] - TA.loc[f"A10_D2_13to{d}_Active", "p_wilcoxon"]) < 1e-12
        for i in range(4):                                   # red: Active change from day 13
            pp, pq, pm = plan_mark("A", pname[pn], cols[i], "signed-rank change", "Active")
            assert abs(pp - pa[i][0]) < 1e-9 and abs(pq - qa[i]) < 1e-9 and pm == G.sig_text(qa[i]), (pn, cols[i])
            G.stars_group(ax, lay, i, "Active", qa[i], what="Active change from day 13",
                          y=y_above(ax, i - G.OFF - 0.15, i - G.OFF + 0.15, pad_pt=5.5))
            _row("A10d15", lay, f"{cols[i]} Active", "within_Active_bh", f"A/{ids[i]}_Active", qa[i], pa[i][1],
                 pa[i][2], p_raw=pa[i][0])
        for i in range(4):                                   # black: yoke pairs A - P
            pp, pq, pm = plan_mark("A", pname[pn], cols[i], "yoke-pair sign-flip", "A-P")
            assert abs(pp - pb[i][0]) < 1e-9 and abs(pq - qb[i]) < 1e-9 and pm == G.sig_text(qb[i]), (pn, cols[i])
            top = max(tops_px(ax, [i - G.OFF]) + [ax.transData.transform((0, y_above(ax, i - G.OFF - 0.03,
                                                                                         i + G.OFF + 0.03)))[1]])
            G.stars(ax, lay, i, qb[i], y=float(ax.transData.inverted().transform((0, top + 7.0 * k))[1]),
                    what="yoke-pair sign-flip")
            _row("A10d15", lay, cols[i], "between_bh", f"A/{ids[i]}_AvsP", qb[i], pb[i][1], pb[i][2], p_raw=pb[i][0])
        for j, d in enumerate((14, 15)):                     # red bracket: Active D2 of the day
            pp, pq, pm = plan_mark("A", pname[pn], f"day {d} D2", "signed-rank D2 bracket", "Active")
            assert abs(pp - pd2[j][0]) < 1e-9 and abs(pq - qd[j]) < 1e-9 and pm == G.sig_text(qd[j]), (pn, d)
            i0 = 2 * j
            top = max(tops_px(ax, [i0, i0 + 1, i0 - G.OFF, i0 + 1 - G.OFF]))
            G.stars_within(ax, lay, i0, i0 + 1, "Active", qd[j],
                           y=float(ax.transData.inverted().transform((0, top + 7.0 * k))[1]), what="Active D2")
            _row("A10d15", lay, f"day {d} D2 Active", "within_Active_bh", f"A/A10_D2_13to{d}_Active", qd[j], pd2[j][1],
                 pd2[j][2], p_raw=pd2[j][0])
    r15, r14 = TA.loc["A10_D2_13to15_Active"], TA.loc["A10_D2_13to14_Active"]
    assert r15.n_pos_prev == r15.n_prev and r14.n_pos_new == r14.n_new
    tb = fit_label(axs[2], "A10d15", f"fell more after minute 2:\n{kofn(r15.n_pos, r15.n)} Active mice (day 15)", (2.0, -7.3),
                   starts=(3 - G.OFF,))
    G.arrow(axs[2], tb, G.tip(axs[2], lays[2], 3, "below:Active"), start=(3 - G.OFF, -7.3))
    tp = fit_label(axs[0], "A10d15", f"day 15: {kofn(r15.n_pos_prev, r15.n_prev)} Active", (2.4, -7.3), starts=(3 - G.OFF,))
    G.arrow(axs[0], tp, G.tip(axs[0], lays[0], 3, "below:Active"), start=(3 - G.OFF, -7.3))
    # fix 1 (12-11, audit H12 figure plan, slide_specs.json A): of the 4 new Active mice only the two 9669m mice fell below
    # the new cohort's no-change range after minute 2 on day 14 (I13-10, notes): one grey tag beside their two open circles
    # (the two lowest Active values of that column here too, asserted; two tags would overlap: the circles are 0.8 apart)
    low = sorted([(y, kk, x) for kk, g, x, y in lays[1].pts[1] if g == "Active"])[:2]
    assert {kk for _, kk, _ in low} == {"9669_black", "9669_green2"}, low
    tg = axs[1].text(min(x for _, _, x in low) - 0.13, float(np.mean([y for y, _, _ in low])), "9669m", ha="right",
                     va="center", fontsize=G.FS["band"], color=G.REPLAY_TXT, zorder=6)
    G.BOXES.append((axs[1], tg, "band label"))
    tn = fit_label(axs[1], "A10d15", f"day 14: {kofn(r14.n_pos_new, r14.n_new)} Active (2 beyond\nthe no-change range: 9669m)",
                   (0.9, -8.3), starts=(1 - G.OFF,))
    G.arrow(axs[1], tn, G.tip(axs[1], lays[1], 1, "below:Active"), start=(1 - G.OFF, -8.3))
    p0, n = floor_new("A10d15")
    key(fig, "A10d15", f"black: yoke-pair sign-flip; red: Active, exact Wilcoxon signed-rank; BH per panel; new cohort "
                       f"alone: smallest p {p0}")
    return done(fig, "A10d15", "A10d15_day15_first2min.png")


# ------------------------------------------------------------------------------------------------ A11ws (lick patterns c1)
C1Q = {}


def c1_q(panel):
    """exact signed-rank of every one of the package's 73 within-session tests (comparison c1) inside a panel, BH over
    them; {test_id: (q, p, n, floor)}; both cohorts = the package's p_head / q_bh (asserted)"""
    if panel in C1Q:
        return C1Q[panel]
    MC = pd.read_csv(LPP / "mouse_change_values.csv")
    c1 = T_LP[T_LP.comparison == "c1"]
    rows = []
    for tid in c1.index:
        v = MC[MC.test_id == tid]
        x = v[(v.cohort == panel) if panel != "both" else np.ones(len(v), bool)].value.to_numpy(float)
        r = S.signrank_exact(S.rv(x))
        rows.append((tid, r["p"], len(x), r["p_min"]))
    q = bh([r[1] for r in rows])
    out = {tid: (float(qq), float(p), n, float(fl)) for (tid, p, n, fl), qq in zip(rows, q)}
    if panel == "both":
        for tid in c1.index:
            assert abs(out[tid][1] - T_LP.loc[tid, "p_head"]) < 1e-12 and abs(out[tid][0] - T_LP.loc[tid, "q_bh"]) < 1e-12
    C1Q[panel] = out
    return out


def fig_a11ws():
    MC = pd.read_csv(LPP / "mouse_change_values.csv")
    sk = ("BL", "YK", "EA", "WD", "RE")
    vals = [MC[MC.test_id.isin([f"c1_lpm_{s}_Active", f"c1_lpm_{s}_Passive"])].set_index("mouse_key").value for s in sk]
    fig, axs = G.figure("licks/min: last 5 min − first 5 min\n(< 0 = lower in the last 5 min)", ylim=(-205, 78),
                        ybounds=(-110, 40), yticks=range(-100, 41, 25), geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 0.5)
        G.band(ax, 2.5, 3.5)
        zero_line(ax)
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS, replay=(1,), replay_y=45.0)   # replay text above the data
        G.mean_line_gaps(ax, lay)
        lays.append(lay)
    rule_titles(axs, lays, "A11ws")
    for ax, lay in zip(axs, lays):
        Q = c1_q(lay.panel)
        for i, s in enumerate(sk):
            for g in ("Active", "Passive"):
                tid = f"c1_lpm_{s}_{g}"
                if tid not in T_LP.index:
                    assert s == "YK" and g == "Passive"
                    continue
                q, p, n, fl = Q[tid]
                xc = i - G.OFF if g == "Active" else i + G.OFF
                G.stars_group(ax, lay, i, g, q, y=y_above(ax, xc - 0.15, xc + 0.15, pad_pt=5.5), what="c1 BH")
                _row("A11ws", lay, f"{PH_UNITS[i]} {g}", f"within_{g}_bh", f"lp/{tid}", q, n, fl, p_raw=p)
    r = {(s, g): T_LP.loc[f"c1_lpm_{s}_{g}"] for s in ("BL", "WD") for g in ("Active", "Passive")}
    lbl = (f"lower in the last 5 min\n(Active / Passive group):\nBaseline "
           f"{kofn(r[('BL', 'Active')].n_neg, r[('BL', 'Active')].n)} / {kofn(r[('BL', 'Passive')].n_neg, r[('BL', 'Passive')].n)},"
           f"\nWithdrawal {kofn(r[('WD', 'Active')].n_neg, r[('WD', 'Active')].n)} / "
           f"{kofn(r[('WD', 'Passive')].n_neg, r[('WD', 'Passive')].n)}")
    starts = (0.1, 0.35, 2.65, 2.9)                     # inside the box; the arrows run up to each group's markers
    t = fit_label(axs[2], "A11ws", lbl, (1.5, -160.0), starts=starts)
    for (i, g), sx in zip(((0, "Active"), (0, "Passive"), (3, "Active"), (3, "Passive")), starts):
        G.arrow(axs[2], t, G.tip(axs[2], lays[2], i, f"below:{g}"), start=(sx, -160.0))
    p0, n = floor_new("A11ws")
    n_c1 = int((T_LP.comparison == "c1").sum())          # the package's within-session tests (BH family)
    key(fig, "A11ws", f"exact Wilcoxon signed-rank vs 0, BH over {n_c1} within-session tests; new cohort alone ({n} mice): "
                      f"smallest p {p0}")
    return done(fig, "A11ws", "A11ws_within_session_by_phase.png")


# ================================================================================================ main

# ================================================================================================ v3.4 12-12: day by day
# user 2026-12-12 "also add daily trajectory as well day by day" + "add daily trajectory PR. lick frequency , bout freq,
# bout iti, p(lick)": COMBINED\DAILY_TRAJECTORY_20261212 (RULES.md + RULES_v2.md sealed before the results; EXPLORATORY).
# Time-course variant (rule 11) with days on x: thin line = one mouse (days without a value left out), thick = group
# mean, band = 95 % t-interval; grey band = days 6-10 (Passive group = replay, not drawn); marks = Active vs Passive
# group per tested day, yoke-pair exact sign-flip, BH over the measure's tested days (cohort panels: BH inside them)
DTP = PH / "COMBINED" / "DAILY_TRAJECTORY_20261212" / "tables"
T_DT = pd.read_csv(DTP / "tests.csv").set_index("test_id")
DT_DAYS = list(range(3, 19))
DT_CFG = {   # slide: (measure, y label, ylim, ybounds, yticks, amber band, target day, label maker)
    "A15pr": ("pr", "PR (rewards in the\nfirst 780 s + 1)", (-28.0, 74.0), (0.0, 52.0), range(0, 51, 10), (10.5, 18.5), 14),
    "A15pl": ("p_lick", "p(lick): share of 30-s\nbins with licking", (-0.55, 1.45), (0.0, 1.0),
              [0.0, 0.2, 0.4, 0.6, 0.8, 1.0], (10.5, 18.5), 14),
    "A15lpm": ("lpm", "licks/min\n(first 780 s)", (-52.0, 142.0), (0.0, 100.0), range(0, 101, 20), (10.5, 18.5), 14),
    "A15bs": ("bout_starts", "bout starts / min\n(first 780 s)", (-9.0, 24.5), (0.0, 17.0), range(0, 16, 5), (10.5, 18.5),
              14),
    "A15ibi": ("ibi_s", "inter-bout interval (s)\n(first 780 s)", (-32.0, 86.0), (0.0, 60.0), range(0, 61, 10),
               (11.5, 12.5), 12),
    "A15iri": ("iri_d11", "interval between drops (s)\nmedian of drops 1-11", (-18.0, 48.0), (0.0, 34.0), range(0, 31, 10),
               (16.5, 17.5), 17),
}
DTQ = {}


def dt_panel(panel):
    if panel not in DTQ:
        t = pd.read_csv(DTP / "panel_tests.csv")
        DTQ[panel] = t[t.panel == panel].set_index("test_id")
    return DTQ[panel]


def dt_label(slide):
    meas = DT_CFG[slide][0]
    if slide == "A15ibi":
        r = T_DT.loc["d_ibi_s_d12"]
        assert r.q_bh < 0.05 and r.effect < 0
        return f"day 12: Active shorter in\n{kofn(r.n_neg, r.n_families)} yoke pairs"
    if slide == "A15iri":
        r = T_DT.loc["d_iri_d11_d17"]
        assert r.q_bh >= 0.05 and r.effect < 0
        return f"day 17: Active shorter in {kofn(r.n_neg, r.n_families)}\nyoke pairs, ns after BH"
    r = T_DT.loc[f"d_{meas}_d14"]
    assert r.q_bh >= 0.05
    return "day 14 (the switch):\nno detectable difference"


DTW_DAYS = {"Baseline": [3, 4, 5], "Yoked": [6, 7, 8, 9, 10], "Equal Access": [11, 12, 13],
            "Withdrawal": [14, 15, 16], "Re-exposure": [17, 18]}
DTW_PH = [("Yoked", "YK", 5.5, 10.5), ("Equal Access", "EA", 10.5, 13.5), ("Withdrawal", "WD", 13.5, 16.5),
          ("Re-exposure", "RE", 16.5, 18.5)]
DTW_HEAD = 0.26                  # v4.1: extra room above the black row for the red and the blue row (part of y range)


def dt_within_rows(slide, meas, axs, lays, piv):
    """v4.1 (DAILY_TRAJECTORY RULES_v3, sealed): above the black row, a red row (Active) and a blue row (Passive group):
    over each phase's days a group-colour bracket + the mark of that phase mean vs the group's own Baseline (exact
    signed-rank of the drawn day values' phase means, BH over 7 inside the panel = tables within_panel_tests.csv,
    asserted); at the left of each row the reference in the group colour ('vs d3-5'; p(lick): 'vs d5')"""
    WP = pd.read_csv(DTP / "within_panel_tests.csv")
    WT = pd.read_csv(DTP / "within_tests.csv").set_index("test_id")
    k_ = G.DPI / 72.0
    pm = {ph: piv.reindex(columns=d).mean(axis=1, skipna=True) for ph, d in DTW_DAYS.items()}
    bl = [d for d in DTW_DAYS["Baseline"] if piv[d].notna().any()]
    reflab = f"vs d{bl[0]}-{bl[-1]}" if len(bl) > 1 else f"vs d{bl[0]}"
    for ax, lay in zip(axs, lays):
        pt = WP[WP.panel == lay.panel].set_index("test_id")
        ax.figure.canvas.draw()
        tops = [t.get_window_extent().y1 for a, t, kind in G.BOXES if a is ax and kind in ("sig mark", "band label")]
        base = max(tops) + 6.0 * k_
        for r_, g in enumerate(("Active", "Passive")):
            ypx = base + 3.0 * k_ + r_ * 17.0 * k_
            y = float(ax.transData.inverted().transform((0, ypx))[1])
            tl = ax.text(4.0, float(ax.transData.inverted().transform((0, ypx + 1.0 * k_))[1]), reflab, ha="center",
                         va="bottom", fontsize=G.FS["band"], color=G.C[g], zorder=6)
            G.BOXES.append((ax, tl, "band label"))
            for ph, sh, x0, x1 in DTW_PH:
                if g == "Passive" and ph == "Yoked":
                    continue
                tid = f"w_{meas}_{sh}_{g}"
                d = pm[ph] - pm["Baseline"]
                ks = [m for m in d.index if S.GROUP[m] == g and np.isfinite(d[m])]
                p, n, fl = G.within_signrank(d[ks], g, lay.panel)
                assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), (slide, lay.panel, tid, p, n)
                _reg(slide, lay, p, n, (WT, tid, "p_wilcoxon", "n"))
                q = float(pt.loc[tid, "q_bh_panel"])
                if lay.panel == "both":
                    assert abs(q - float(WT.loc[tid, "q_bh"])) < 1e-12, (slide, tid)
                G.window_stars_group(ax, x0, x1, g, q, y, what=f"{g} {ph} vs own Baseline, BH over 7", pad_x=0.2)
                _row(slide, lay, f"{ph} {g}", f"within_{g}_bh", f"dtw/{tid}", q, n, fl, p_raw=p)


def fig_daily(slide):
    meas, ylab, ylim, ybounds, yticks, band, target = DT_CFG[slide]
    if V41:
        # the room under the axis keeps its share of the panel (label box + 'band cut' words stay where they were)
        r0 = ylim[1] - ylim[0]
        a_ = (ybounds[0] - ylim[0]) / r0
        ylim = (ylim[0] - DTW_HEAD * a_ / (1 - a_) * r0, ylim[1] + DTW_HEAD * r0)
    DV = pd.read_csv(DTP / "day_values.csv")
    piv = DV[DV.measure == meas].pivot_table(index="mouse_key", columns="day", values="value", aggfunc="first")
    piv = piv.reindex(columns=DT_DAYS)
    fig, axs = G.figure_curves(ylab, ylim=ylim, ybounds=ybounds, yticks=yticks, xlabel="day", geom=dict(top=0.735))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band_over(ax, *band, alpha=0.22)
        ax.axvspan(5.5, 10.5, color=G.REPLAY_C, zorder=0.2, lw=0)
        lay = G.draw_curves(ax, pn, DT_DAYS, piv, unit="days 3-18", clip=ybounds, allow_missing=True)
        tr = ax.text(8.0, ybounds[1] + 0.02 * (ylim[1] - ylim[0]), "replay d6-10\n(Active only)", ha="center",
                     va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT, fontweight="bold", linespacing=1.05, zorder=6)
        G.BOXES.append((ax, tr, "band label"))
        lays.append(lay)
    rule_titles(axs, lays, slide)
    ybr = y_above(axs[0], 2.5, 18.5, pad_pt=5.5, axes=axs)
    tested = sorted(int(t.split("_d")[-1]) for t in T_DT.index if t.startswith(f"d_{meas}_d"))
    for ax, lay in zip(axs, lays):
        pt = dt_panel(lay.panel)
        for d in tested:
            tid = f"d_{meas}_d{d}"
            p, n, fl = G.family_sign_flip(piv[d].dropna(), lay.panel)
            assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), (slide, lay.panel, d, p, n)
            _reg(slide, lay, p, n, (T_DT, tid, "p_head", "n_families"))
            q = float(pt.loc[tid, "q_bh_panel"])
            if lay.panel == "both":
                assert abs(q - float(T_DT.loc[tid, "q_bh"])) < 1e-12, (slide, d)
            G.window_stars(ax, d - 0.45, d + 0.45, q, ybr, what=f"day {d}, BH")
            _row(slide, lay, f"day {d}", "between_bh", f"dt/{tid}", q, n, fl, p_raw=p)
    if V41:
        dt_within_rows(slide, meas, axs, lays, piv)
    yl = ylim[0] + 0.11 * (ylim[1] - ylim[0])     # under the 'band cut' words
    lx = min(max(float(target), 6.5), 15.5)
    sx = float(target)
    t = fit_label(axs[2], slide, dt_label(slide), (lx, yl), starts=(sx,))
    G.arrow(axs[2], t, G.tip_curve(axs[2], lays[2], target, frm="below", gap_pt=4.0), start=(sx, yl))
    key_between(fig, slide, f"sign-flip per day, BH {len(tested)}; coloured: phase vs own Baseline, BH 7" if V41 else
                f"yoke-pair sign-flip per day, BH over the {len(tested)} tested days")
    return done(fig, slide, f"{slide}_day_by_day.png")


FIGS = [("A2", fig_a2), ("A3", fig_a3), ("A3lpm", fig_a3lpm), ("A4", fig_a4), ("A4iri", fig_a4iri), ("A5", fig_a5),
        ("A6", fig_a6),
        ("A7", fig_a7), ("A7m", fig_a7m), ("A8", fig_a8), ("A8pre", fig_a8pre), ("A9", fig_a9), ("A9t1", fig_a9t1),
        ("A9m", fig_a9m), ("A10", fig_a10), ("A10d15", fig_a10d15), ("A11", fig_a11), ("A11ws", fig_a11ws),
        ("A12bp", fig_a12bp), ("A12ibi", fig_a12ibi), ("A12", fig_a12), ("A13", fig_a13), ("A14", fig_a14)] + [(s_, (lambda s__: (lambda: fig_daily(s__)))(s_)) for s_ in DT_CFG]


def main():
    if not DEV:
        compute_A.main()
    out = [fn() for sid, fn in FIGS if want(sid)]
    if V41_OUT:                                    # v4.1 / v4.2 dev runs: tables, marks, figure text
        v41_dump()
    return out


if __name__ == "__main__":
    paths = main()
    if DEV:
        print("dev figures:", [p.name for p in paths])
        sys.exit(0)
    made = {p.name for p in paths}
    for p in FIG.glob("*.png"):                      # a figure no slide uses any more (old A10) leaves the folder
        if p.name not in made:                       # (kept in _superseded_pre_partA_20261210\figs_A)
            p.unlink()
    (TAB / "figure_labels_A.json").write_text(json.dumps(LABELS, ensure_ascii=False, indent=1), encoding="utf-8")
    (TAB / "figure_text_A.json").write_text(json.dumps(
        {f"figs_A/{k}": dict(sha1=hashlib.sha1((FIG / k).read_bytes()).hexdigest(), text=v) for k, v in FIGTEXT.items()},
        ensure_ascii=False, indent=1), encoding="utf-8")
    pd.DataFrame(AC.LOG).to_csv(TAB / "arrow_clearance_A.csv", index=False, encoding="utf-8")
    pd.DataFrame(MARKS).to_csv(TAB / "sig_marks_A.csv", index=False, encoding="utf-8")
    import spec_A
    spec_A.build(LABELS)
    print("figures:", len(list(FIG.glob("*.png"))), "| marks:", len(MARKS))
