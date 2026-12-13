r"""v4_figs.py - the figures PI deck v4 needs beyond the v3 build (user 2026-12-12 rewrite):
  V4_design.png          the 18-day design (phase names / 'natural reward' as the user's rules; 'the only difference')
  V4_pupil_raw_drop.png  reward-locked pupil, RAW (no lick adjustment): 0-5 s after a drop minus the pre-drop stretch,
                         per phase, THE UNIFORM FIGURE RULE (user 12-12 'Plain pupil first'); marks = yoke-pair exact
                         sign-flip of the drawn values, asserted = the PUPIL_EVENT_LOCKED package (Yoked = registered,
                         quoted p; the other 4 phases = the package's BH within the drop lock); cohort panels = the same
                         tests inside the cohort, BH over the 4 exploratory phases inside the panel
  A2_how_to_read.png     regenerated with the v4 slide numbers of the registered 4 v 4 tests (figs_A --dev, env)
  B5o_drop_traces_equal_access.png  regenerated with the plain label (figs_B, env PI_V4_PLAIN_PUPIL, own output folder)
Run: <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 code\v4_figs.py   (writes figs\ + build_B\)
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
V4 = HERE.parent
V3C = V4.parent / "pi_final_v3" / "code"
sys.path.insert(0, str(V3C))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402,F401
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

import arrow_clear as AC  # noqa: E402
import fig_grammar as G  # noqa: E402
import stats_A as S  # noqa: E402
import v4_content as V  # noqa: E402

PY = r"<PROJECT_ROOT>\tools\.venv\Scripts\python.exe"
PH = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201")
PEL = PH / "COMBINED" / "PUPIL_EVENT_LOCKED_20261210" / "tables"
FIG = V4 / "figs"
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 13, "axes.unicode_minus": True,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white",
                     "savefig.facecolor": "white"})
PH_CATS = ["Base-\nline\nd3-5", "Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
PH_NAMES = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
PH_UNITS = ["Baseline", "Yoked", "Equal Access", "day 14", "day 17"]


# ------------------------------------------------------------------------------------------------ design
def design():
    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 24.6)
    ax.set_ylim(0, 11.4)
    ax.axis("off")
    x0, w = 4.6, 1.08                                  # day d occupies [x0 + (d-1) w, x0 + d w]
    X = lambda d: x0 + (d - 1) * w                     # noqa: E731
    for d in range(1, 19):
        ax.text(X(d) + w / 2, 10.85, str(d), ha="center", va="center", fontsize=15, color="#444444")
    ax.text(x0 - 0.3, 10.85, "day", ha="right", va="center", fontsize=15, color="#444444")
    rows = {"Phase": 9.45, "Reward": 7.75, "Active": 5.1, "Passive group": 3.15}
    for name, y in rows.items():
        col = {"Active": G.C["Active"], "Passive group": G.C["Passive"]}.get(name, "#222222")
        ax.text(x0 - 0.3, y, name, ha="right", va="center", fontsize=17, fontweight="bold", color=col)
    pairs = []                                          # (box patch, its text): the text must sit inside the box

    def box(d0, d1, y, text, fc, ec="none", tc="#222222", bold=True, lw=0.0, h=1.25, size=14.0, italic=False):
        p = ax.add_patch(FancyBboxPatch((X(d0) + 0.05, y - h / 2), (d1 - d0 + 1) * w - 0.1, h,
                                        boxstyle="round,pad=0.0,rounding_size=0.12", fc=fc, ec=ec, lw=lw))
        t = ax.text(X(d0) + (d1 - d0 + 1) * w / 2, y, text, ha="center", va="center", fontsize=size, color=tc,
                    fontweight="bold" if bold else "normal", style="italic" if italic else "normal", linespacing=1.05)
        pairs.append((p, t))
    grey, nat, mor = "#E6E6E6", "#C9DFF2", "#F2C4D6"
    box(1, 5, rows["Phase"], "Baseline\n(FR d1-2, PR from d3)", grey, size=13.5)
    box(6, 10, rows["Phase"], "Yoked", "#F7DCE7", size=15)
    box(11, 13, rows["Phase"], "Equal\nAccess", grey, size=14)
    box(14, 16, rows["Phase"], "Withdrawal", "#DCEAF6", size=14)
    box(17, 18, rows["Phase"], "Re-ex-\nposure", "#F7DCE7", size=13)
    box(1, 5, rows["Reward"], "natural reward", nat, size=14)
    box(6, 13, rows["Reward"], "morphine", mor, tc="#9C1F55", size=15)
    box(14, 16, rows["Reward"], "natural\nreward", nat, size=13.5)
    box(17, 18, rows["Reward"], "mor-\nphine", mor, tc="#9C1F55", size=13)
    for gname, y in (("Active", rows["Active"]), ("Passive group", rows["Passive group"])):
        c = G.C["Active"] if gname == "Active" else G.C["Passive"]
        box(1, 5, y, "earns its own", "white", ec=c, lw=2.0, tc="#555555", bold=False, italic=True, size=13.5)
        box(11, 18, y, "earns its own\n(from day 11 both groups self-administer)", "white", ec=c, lw=2.0,
            tc="#555555", bold=False, italic=True, size=13)
    box(6, 10, rows["Active"], "earns each\nmorphine drop", "white", ec=G.C["Active"], lw=2.2, tc=G.C["Active"],
        size=13.5)
    box(6, 10, rows["Passive group"], "receives its partner's\ndrops at the partner's\ntimes (replay)", "white",
        ec=G.C["Passive"], lw=2.2, tc=G.C["Passive"], size=12.5, h=1.45)
    ax.add_patch(Rectangle((X(6) - 0.05, 2.2), 5 * w + 0.1, 3.75, fill=False, ec="#9C1F55", lw=2.4, ls=(0, (5, 3))))
    ax.text(X(6) + 2.5 * w, 6.45, "the only difference", ha="center", va="center", fontsize=15, color="#9C1F55",
            fontweight="bold")
    ax.text(x0, 1.25, "PR (from day 3): every drop costs one more lick.", ha="left", va="center", fontsize=13.5,
            color="#555555")
    ax.text(x0, 0.55, "22 mice in 10 yoke pairs: previous cohort (Dec-2025) 14 mice, new cohort (Nov-2026) 8 mice.",
            ha="left", va="center", fontsize=13.5, color="#555555")
    fig.canvas.draw()
    fb = fig.bbox
    for p, t in pairs:                                  # every text inside its own box, 3 px clear of the edge
        bp, bt = p.get_window_extent(), t.get_window_extent()
        assert bp.x0 + 3 <= bt.x0 and bt.x1 <= bp.x1 - 3 and bp.y0 + 2 <= bt.y0 and bt.y1 <= bp.y1 - 2, \
            ("design: text outside its box", t.get_text())
    for t in ax.texts:                                  # and every text inside the figure
        bt = t.get_window_extent()
        assert fb.x0 + 2 <= bt.x0 and bt.x1 <= fb.x1 - 2 and fb.y0 + 2 <= bt.y0 and bt.y1 <= fb.y1 - 2, \
            ("design: text outside the figure", t.get_text())
    fig.savefig(FIG / "V4_design.png", dpi=G.DPI)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ helpers (as figs_A)
def y_above(ax, x0, x1, pad_pt=4.0):
    fig = ax.figure
    fig.canvas.draw()
    k = fig.dpi / 72.0
    top = -1e18
    X0, X1 = sorted((ax.transData.transform((x0, 0))[0], ax.transData.transform((x1, 0))[0]))
    for q in AC.marker_outlines(ax):
        sel = q[(q[:, 0] >= X0) & (q[:, 0] <= X1)]
        if len(sel):
            top = max(top, float(sel[:, 1].max()))
    for xy, hw in G._data_lines_px(ax):
        for (ax_, ay), (bx, by) in zip(xy[:-1], xy[1:]):
            lo, hi = max(min(ax_, bx), X0), min(max(ax_, bx), X1)
            if lo > hi:
                continue
            for xx in (lo, hi):
                yy = ay if bx == ax_ else ay + (xx - ax_) / (bx - ax_) * (by - ay)
                top = max(top, yy + hw)
    return float(ax.transData.inverted().transform((0, top + pad_pt * k))[1])


def bh(ps):
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    m, run, q = len(ps), 1.0, np.empty(len(ps))
    for rank in range(m, 0, -1):
        i = o[rank - 1]
        run = min(run, ps[i] * m / rank)
        q[i] = run
    return q


# ------------------------------------------------------------------------------------------------ raw drop pupil
def pupil_raw():
    M = pd.read_csv(PEL / "mouse_phase_windows.csv")
    M = M[M.lock == "drop"]
    T = pd.read_csv(PEL / "window_tests.csv")
    T = T[(T.lock == "drop") & (T.window == "W05")].set_index("phase")
    vals = [M[M.phase == ph].set_index("mouse_key").W05.dropna() for ph in PH_NAMES]
    ylim, ybounds = (-9.5, 9.2), (-4.0, 6.0)
    fig, axs = G.figure("pupil change, 0-5 s after a drop\n(% points vs before the drop)", ylim=ylim, ybounds=ybounds,
                        yticks=range(-4, 7, 2), geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 4.5)
        ax.axhline(0, color=G.SPINE, lw=0.9, ls=(0, (4, 3)), zorder=0.6)
        lay = G.draw(ax, pn, PH_CATS, vals, PH_UNITS)
        G.replay_band(ax, 1, "replay\nd6-10", y=-3.9)
        lays.append(lay)
    G.titles(axs, lays)
    rows = []
    for ax, lay in zip(axs, lays):
        ps = {}
        for i, ph in enumerate(PH_NAMES):
            p, n, fl = G.family_sign_flip(vals[i], lay.panel)
            ps[ph] = (p, n, fl)
            if lay.panel == "both":
                assert abs(p - float(T.loc[ph, "signflip_p"])) < 1e-9 and n == int(T.loc[ph, "n_families"]), (ph, p, n)
        expl = [ph for ph in PH_NAMES if ph != "Yoked"]
        # the package's BH = within the drop lock over its 8 exploratory tests (W05 and W510 x the 4 phases)
        p510 = [G.family_sign_flip(M[M.phase == ph].set_index("mouse_key").W510.dropna(), lay.panel)[0] for ph in expl]
        qq = bh([ps[ph][0] for ph in expl] + p510)
        q = dict(zip(expl, qq[:4]))
        for i, ph in enumerate(PH_NAMES):
            shown = ps[ph][0] if ph == "Yoked" else q[ph]
            if lay.panel == "both" and ph != "Yoked":
                assert abs(shown - float(T.loc[ph, "bh_q"])) < 1e-9, (ph, shown)
            G.stars(ax, lay, i, shown, y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5),
                    what="yoke-pair sign-flip")
            rows.append(dict(panel=lay.panel, phase=ph, p=ps[ph][0], n=ps[ph][1], shown=shown,
                             kind="registered p" if ph == "Yoked" else "BH q (8 drop-window tests)"))
    both = lays[2]
    nm = T.loc["Equal Access", "n_families"], T.loc["Withdrawal", "n_families"]
    lbl = (f"no detectable difference\nin any phase ({int(nm[0])} yoke pairs;\n{int(nm[1])} from day 14)")
    yl = ylim[0] + 0.15 * (ylim[1] - ylim[0])
    ab = axs[2].get_window_extent()
    # vertical arrows (start inside the box at the column's own x; no marker sits on a column centre line) to the two
    # phases after the yoked days that the box spans; column 1 is skipped (its replay text sits on that line)
    T_ = axs[2].transData
    for xc in (2.5, 2.4, 2.6, 2.3, 2.7):              # the first centre whose box sits inside the panel and spans 2-3
        t = G.label(axs[2], lbl, (xc, yl))
        bb = G._box_px(axs[2], t)
        x2, x3 = T_.transform((2.0, 0))[0], T_.transform((3.0, 0))[0]
        if bb.x0 >= ab.x0 + 3 and bb.x1 <= ab.x1 - 3 and bb.x0 + 6 < x2 and x3 < bb.x1 - 6:
            break
        t.remove()
        G.BOXES.pop()
    else:
        raise AssertionError("P_RAW: no label position inside the panel spanning columns 2-3")
    for i in (2, 3):
        G.arrow(axs[2], t, G.tip(axs[2], both, i, frm="below"), start=(float(i), yl))
    fig.canvas.draw()
    lg = fig.legends[0].get_window_extent()
    G.sig_key(fig, "yoke-pair sign-flip; Yoked as registered, others BH", y=(lg.y0 - 1.0 * fig.dpi / 72.0) /
              fig.bbox.height)
    fig.canvas.draw()
    for t in fig.texts:                                 # the key line must fit inside the figure (it ran off in v4 r1)
        bt = t.get_window_extent()
        assert fig.bbox.x0 + 2 <= bt.x0 and bt.x1 <= fig.bbox.x1 - 2, ("P_RAW: figure text outside", t.get_text()[:40])
    G.check(fig, "P_RAW")
    G.check_sig(fig, "P_RAW")
    fig.savefig(FIG / "V4_pupil_raw_drop.png", dpi=G.DPI)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(V4 / "tables_v4_pupil_raw_marks.csv", index=False)
    return rows


# ------------------------------------------------------------------------------------------------ regenerated v3 figures
def a2_numbers():
    pos = {sid: i + 1 for i, sid in enumerate(V.ORDER)}
    refs = ", ".join(str(pos[s]) for s in ("A8pre", "A9t1", "B9h", "B13"))
    dev = V4 / "build_A2"
    dev.mkdir(exist_ok=True)
    env = dict(os.environ, PI_V4_A2_SLIDES=refs)
    r = subprocess.run([PY, "-I", "-X", "utf8", str(V3C / "figs_A.py"), "--dev", str(dev), "A2"], env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-1500:]
    shutil.copy2(dev / "A2_how_to_read.png", FIG / "A2_how_to_read.png")
    return refs


def a8pre_human():
    """A8pre with the label in plain words (env PI_V4_HUMAN: 'day 14 higher than days 15-16', not 'lag above 0')"""
    dev = V4 / "build_A8pre"
    dev.mkdir(exist_ok=True)
    # v4.2 (user 12-12 '네, 둘 다 넣기'): + the Passive-group lag (PI_V4_LAG; COMBINED/TST_LAG_20261212, not registered);
    # the drawn text goes to build_A8pre (PI_V4_TAB_OUT) for the deck checks; the v4 figure is kept once in figs_v4/
    env = dict(os.environ, PI_V4_HUMAN="1", PI_V4_LAG="1", PI_V4_TAB_OUT=str(dev))
    r = subprocess.run([PY, "-I", "-X", "utf8", str(V3C / "figs_A.py"), "--dev", str(dev), "A8pre"], env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-1500:]
    keep = V4 / "figs_v4"
    keep.mkdir(exist_ok=True)
    if not (keep / "A8pre_preregistered.png").exists():
        shutil.copy2(FIG / "A8pre_preregistered.png", keep / "A8pre_preregistered.png")
    shutil.copy2(dev / "A8pre_preregistered.png", FIG / "A8pre_preregistered.png")


def b5o_plain():
    """figs_B into its own folder: B5o with the plain pupil label (PI_V4_PLAIN_PUPIL) and B6 with the label in plain
    words (PI_V4_HUMAN: 'more pausing 1-8 s after a morphine drop', not 'band above 0')"""
    out = V4 / "build_B"
    (out / "tables_B").mkdir(parents=True, exist_ok=True)
    for f in (V4.parent / "pi_final_v3" / "tables_B").glob("*"):
        shutil.copy2(f, out / "tables_B" / f.name)
    env = dict(os.environ, PI_V4_OUT=str(out), PI_V4_PLAIN_PUPIL="1", PI_V4_HUMAN="1")
    r = subprocess.run([PY, "-I", "-X", "utf8", str(V3C / "figs_B.py")], env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-2000:]
    for f in ("B5o_drop_traces_equal_access.png", "B6_drug_filter.png"):
        shutil.copy2(out / "figs_B" / f, FIG / f)


# ----------------------------------------------------------------------------------------------- v4.2 TST slide
TL = PH / "COMBINED" / "TST_LAG_20261212" / "tables"


def tst_fig():
    """v4.2 (user 12-12 'TST 슬라이드 ... 네, 둘 다 넣기'): TST % non-moving on the test days 5, 10, 13, 16, 18, the rule of
    the HOT slide (B1h): marks = yoke-pair exact sign-flip per day (no correction across days, as HOT), coloured =
    each group vs its own day 5 (signed-rank, BH 8); every p asserted = COMBINED/TST_LAG_20261212 tables (sealed)"""
    T = pd.read_csv(TL / "tests.csv").set_index("test_id")
    PN = pd.read_csv(TL / "panel_tests.csv")
    P7 = pd.read_csv(PH / "COMBINED" / "P07" / "combined_mouse_day.csv")
    days = [5, 10, 13, 16, 18]
    cats = ["Base-\nline\nd5", "Yoked\nd10", "Equal\nAccess\nd13", "With-\ndrawal\nd16", "Re-ex-\nposure\nd18"]
    names = ["day 5", "day 10", "day 13", "day 16", "day 18"]
    vals = [P7[P7.day == d].set_index("mouse_key").TST_pct.astype(float).dropna() for d in days]
    vals = [v[[k for k in v.index if k in S.MICE]] for v in vals]
    ylim, ybounds = (-64.0, 156.0), (0.0, 100.0)
    fig, axs = G.figure("TST (% non-moving)", ylim=ylim, ybounds=ybounds, yticks=range(0, 101, 20),
                        geom=dict(top=0.71))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 2.5, 4.5)
        lay = G.draw(ax, pn, cats, vals, names)
        G.mean_line_gaps(ax, lay)
        G.replay_band(ax, 1, "replay\nd6-10", y=2.0)
        lays.append(lay)
    G.titles(axs, lays)
    k_ = G.DPI / 72.0
    rows = []
    for ax, lay in zip(axs, lays):
        pt = PN[PN.panel == lay.panel].set_index("test_id")
        for i, d in enumerate(days):
            tid = f"TST_fam_d{d}"
            p, n, fl = G.family_sign_flip(vals[i], lay.panel)
            assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), (lay.panel, d, p, n)
            G.stars(ax, lay, i, p, y=y_above(ax, i - G.OFF - 0.03, i + G.OFF + 0.03, pad_pt=5.5),
                    what="yoke-pair sign-flip")
            rows.append(dict(panel=lay.panel, column=names[i], kind="between", p=p, n=n, shown=p))
        tops = {}
        for j, d in enumerate(days[1:], start=1):
            for g in ("Active", "Passive"):
                tid = f"TST_within_d{d}_{g}"
                dl = (vals[j] - vals[0]).dropna()
                dl = dl[[m for m in dl.index if S.GROUP[m] == g]].round(6)
                p, n, fl = G.within_signrank(dl, g, lay.panel)
                assert abs(p - float(pt.loc[tid, "p"])) < 1e-12 and n == int(pt.loc[tid, "n"]), (lay.panel, tid, p, n)
                q = float(pt.loc[tid, "q"])
                if j not in tops:
                    ax.figure.canvas.draw()
                    tp = [t.get_window_extent().y1 for a, t, kd in G.BOXES
                          if a is ax and kd in ("sig mark", "band label") and abs(t.get_position()[0] - j) <= 0.55]
                    tops[j] = float(ax.transData.inverted().transform((0, max(tp) + 7.0 * k_))[1])
                G.stars_group(ax, lay, j, g, q, y=tops[j], what=f"{g}: day {d} vs day 5, BH over 8")
                rows.append(dict(panel=lay.panel, column=f"{names[j]} {g}", kind="within_bh", p=p, n=n, shown=q))
    both = lays[2]
    r16, r18 = T.loc["TST_fam_d16"], T.loc["TST_fam_d18"]
    assert r16.effect < 0 and r18.effect > 0 and r16.p_signflip < 0.05 and r18.p_signflip < 0.05
    assert both.means[(3, "Passive")] > both.means[(3, "Active")] and both.means[(4, "Active")] > both.means[(4, "Passive")]
    lbl = (f"only with both cohorts:\nday 16: Passive group higher\nin {int(r16.n_neg)} of {int(r16.n_families)} yoke "
           f"pairs;\nday 18: Active higher in {int(r18.n_pos)} of {int(r18.n_families)}")
    yl = ylim[0] + 0.135 * (ylim[1] - ylim[0])
    T_ = axs[2].transData
    ab = axs[2].get_window_extent()
    for xc in (2.9, 2.8, 3.0, 2.7, 2.6, 2.5, 2.4):
        t = G.label(axs[2], lbl, (xc, yl))
        bb = G._box_px(axs[2], t)
        x3, x4 = T_.transform((3.0, 0))[0], T_.transform((4.0, 0))[0]
        if bb.x0 >= ab.x0 + 3 and bb.x1 <= ab.x1 - 3 and bb.x0 + 6 < x3 and x4 < bb.x1 - 6:
            break
        t.remove()
        G.BOXES.pop()
    else:
        raise AssertionError("TST: no label position inside the panel spanning columns 3-4")
    for i in (3, 4):
        G.arrow(axs[2], t, G.tip(axs[2], both, i, frm="below"), start=(float(i), yl))
    fig.canvas.draw()
    lg = fig.legends[0].get_window_extent()
    G.sig_key(fig, "yoke-pair sign-flip per day; coloured: vs own day 5, signed-rank, BH 8; new cohort alone (4 pairs): "
                   "smallest p 0.125", y=(lg.y0 - 1.0 * fig.dpi / 72.0) / fig.bbox.height)
    fig.canvas.draw()
    for tx in fig.texts:
        bt = tx.get_window_extent()
        assert fig.bbox.x0 + 2 <= bt.x0 and bt.x1 <= fig.bbox.x1 - 2, ("TST: figure text outside", tx.get_text()[:40])
    G.check(fig, "B1t")
    G.check_sig(fig, "B1t")
    fig.canvas.draw()
    text = [x.get_text() for x in fig.findobj(matplotlib.text.Text) if x.get_visible() and x.get_text().strip()]
    fig.savefig(FIG / "V4_tst.png", dpi=G.DPI)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(V4 / "tables_v4_tst_marks.csv", index=False)
    (V4 / "tables_v4_tst_figure_text.json").write_text(__import__("json").dumps({"text": text}, ensure_ascii=False,
                                                                                 indent=1), encoding="utf-8")
    return rows


# ----------------------------------------------------------------------------------------------- v4.1 within marks
V41_A = ["A2", "A3", "A4", "A3lpm", "A12bp", "A12ibi", "A4iri", "A13", "A11", "A12", "A8", "A9", "A15pr", "A15pl",
         "A15lpm", "A15bs", "A15ibi", "A15iri"]
V41_B = ["B1_tail_immersion.png", "B1h_hot.png"]


def within_v41():
    """v4.1 (user 12-12 'can we also compare across days? ... active baseline vs equal access' and 'not just 하루씩
    그림 6장에 빨강 · 파랑 별 넣기 but also all others as well having 빨강 · 파랑 별 if necessary'): figs_A dev (A2 + 17
    slides) and figs_B (all of Part B, B1 + B1h used) with PI_V4_WITHIN=1 into their own folders, rules =
    COMBINED/WITHIN_MARKS_20261212/RULES.md + DAILY_TRAJECTORY_20261212/RULES_v3.md (sealed before the results). The v4
    figure of each replaced file is kept once in figs_v4/ (add, never overwrite)."""
    pos = {sid: i + 1 for i, sid in enumerate(V.ORDER)}
    refs = ", ".join(str(pos[s]) for s in ("A8pre", "A9t1", "B9h", "B13"))
    outA = V4 / "build_v41_A"
    outA.mkdir(exist_ok=True)
    env = dict(os.environ, PI_V4_WITHIN="1", PI_V4_TAB_OUT=str(outA), PI_V4_A2_SLIDES=refs)
    r = subprocess.run([PY, "-I", "-X", "utf8", str(V3C / "figs_A.py"), "--dev", str(outA)] + V41_A, env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-2000:]
    outB = V4 / "build_v41_B"
    (outB / "tables_B").mkdir(parents=True, exist_ok=True)
    for f in (V4.parent / "pi_final_v3" / "tables_B").glob("*"):
        shutil.copy2(f, outB / "tables_B" / f.name)
    envb = dict(os.environ, PI_V4_OUT=str(outB), PI_V4_PLAIN_PUPIL="1", PI_V4_HUMAN="1", PI_V4_WITHIN="1")
    r = subprocess.run([PY, "-I", "-X", "utf8", str(V3C / "figs_B.py")], env=envb, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-2000:]
    keep = V4 / "figs_v4"
    keep.mkdir(exist_ok=True)
    names = sorted(f.name for f in outA.glob("*.png")) + V41_B
    assert len(names) == len(V41_A) + len(V41_B), names
    for f in names:
        src = outB / "figs_B" / f if f in V41_B else outA / f
        if not (keep / f).exists():
            shutil.copy2(FIG / f, keep / f)
        shutil.copy2(src, FIG / f)
    return names


if __name__ == "__main__":
    g = subprocess.run([PY, "-I", r"<PROJECT_ROOT>\tools\posthoc\posthoc_guard.py", "pins"],
                       capture_output=True, text=True)
    assert "RESULT: OK" in g.stdout, "guard"
    design()
    print("design ok")
    rows = pupil_raw()
    print("pupil raw ok:", [(r["phase"], round(r["shown"], 3)) for r in rows if r["panel"] == "both"])
    print("A2 slide numbers:", a2_numbers())
    a8pre_human()
    print("A8pre plain words ok")
    b5o_plain()
    print("B5o plain + B6 plain words ok")
    print("v4.1 within-group marks:", len(within_v41()), "figures")
    print("v4.2 TST slide marks:", len(tst_fig()))
