r"""fig_grammar.py - THE UNIFORM FIGURE RULE of the final PI deck v3: one drawing module for figs_A.py and figs_B.py.

Why (user 2026-12-10): "we should have 두 코호트 나란히 + 한 코호트 but also with showing and separating passive and active
mouse why it has only family?" and "please do not make different plots in one deck the format or rule should be same so
people can understand... and put arrow where to see". The rule in short plain Korean: deck\pi_final_v3\FIGURE_RULES.md.

THE RULE (every result figure; this module draws exactly this):
  1  three panels of one size, always in this order: 'Previous cohort (Dec-2025)' | 'New cohort (Nov-2026)' |
     'Both cohorts together'; subtitle = the mice / yoke families drawn, counted from the drawn values (never typed),
     with the columns that have fewer, e.g. '(from day 14: 21 mice, 9 families)'                   figure(), titles()
  2  one measure on one y axis: one label, one range, the same ticks on all three panels; the same x columns   figure()
  3  one marker per mouse: Active = red circle, Passive group = blue square; filled = previous cohort, open = new
     cohort (in every panel); at each column Active left, Passive group right, small fixed jitter            draw()
  4  thin grey line = one yoke pair (the user's term for the design unit, 12-10; Claude's older name: 'yoke family'):
     each Active mouse joined to its Passive-group partner(s) at the same column (two lines for a previous pair
     with two Passive-group mice) = the pairing of the statistics                                          draw()
  5  group mean: a short thick bar in the group colour at each column + a thick line in the group colour joining the
     group means across the columns (descriptive only)                                                      draw()
  6  where to look: a light amber band over the columns the slide is about; an amber arrow from a white label box
     (amber edge) to the place the message is about; the label = the finding in plain words + the registered family
     count                                                                                 band(), label(), arrow(), tip()
  7  yoked days 6-10: the same grey 'replay' band in every panel; the Passive group is not drawn there   draw(replay=)
  8  one legend row on top, identical on every slide                                       legend_row() (in figure())
  9  no family-difference diamonds, no other private encodings; the statistics stay in the speaker notes
Checks (check(fig, slide), asserted; logged to arrow_clear.LOG): every arrow >= arrow_clear.CLEAR_PT (2 pt) from every
data marker (arrow_clear.clear_arrow on the drawn figure); every label box and band label >= 2 pt from every data marker
and every data line (family lines, mean bars, mean lines) and inside its own panel.

API (small on purpose; x = column index 0..n-1, y = data units):
  fig, axs = figure(ylabel, ylim, ybounds, yticks=None, xlabel=None, geom=None)     axs = [previous, new, both];
                                                         geom = GEOM changes for one figure only (the how-to-read page)
  lay = draw(ax, panel, cats, vals, units, replay=(), replay_text=..., replay_y=None)
                                                         panel 'prev' | 'new' | 'both'; vals = one pd.Series per column
                                                         (mouse_key -> value; NaN / missing = not drawn); units = the
                                                         column names used in the subtitle ('day 14', 'Baseline');
                                                         replay = the columns of yoked days 6-10 (grey band + its text)
  titles(axs, lays)                                      the panel titles + count subtitles (one height for all three)
  band(ax, x0, x1)                                       light amber band
  t = label(ax, text, xy, ha="center", va="center")      white label box, amber edge
  arrow(ax, t, xy_tip, start=None, max_shrink_pt=0)      amber arrow from under the box t (start inside it) to xy_tip
  tip(ax, lay, i, where, frm)                            arrow tip at column i: 'gap' = on the column centre between the
                                                         two group means (the split of the yoke families), clear of the
                                                         mean lines; 'above:Active' / 'below:Passive' ... = just outside a
                                                         group; frm = where the label box is ('above' / 'below')
  family_d(lay, i)                                       {family: Active - mean(Passive-group partners)} as drawn
  check(fig, slide)                                      the clearance checks above (after the last drawing)
Reads nothing itself; the families are stats_A.FAM (COMBINED\P07\combined_mouse_day.csv: cohort, pair, group, mouse_key).
No rcParams are changed: importing this module changes nothing in the figures that do not use it.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D

import arrow_clear as AC
import stats_A as S

# ------------------------------------------------------------------------------------------------ style (one set)
W, H, DPI = 12.3, 5.3, 200          # every deck figure (make_pi_final_v3.py asserts 2460 x 1060 px)
C = {"Active": "#C0392B", "Passive": "#2E6DB4"}
MK = {"Active": "o", "Passive": "s"}
INK, INK2, GRID, SPINE = "#1F1F1F", "#454545", "#E3E3E3", "#8C8C8C"
FAM_C = "#A6A6A6"                   # thin grey line = one yoke pair
HL, HL_EDGE = "#F8D57E", "#B9770E"  # amber = where to look (band, arrow, label edge); never a group colour
REPLAY_C, REPLAY_TXT = "#E4E4E4", "#5A5A5A"
FS = dict(tick=12, xcat=11.5, ylab=13, xlab=12, title=14.5, sub=12, label=11.5, band=11, leg=12,  # all >= 10.5 pt
          sig=13.5, sig_ns=11.5, sigkey=11.5)
MS, MEW_PREV, MEW_NEW = 7.5, 0.8, 1.5     # marker size (pt); open markers get the thicker edge
OFF, SPREAD = 0.28, 0.09                  # Active at i - OFF, Passive group at i + OFF; markers that would overlap move
                                          # OUTWARD (away from the column centre) by at most SPREAD: the column centre
                                          # stays free for the 'gap' arrows
BAR = 0.15                                # half length of a group-mean bar (x units)
LW_FAM, LW_BAR, LW_MEAN = 0.9, 4.0, 2.2
ARROW = dict(arrowstyle="-|>", lw=2.0, color=HL_EDGE, shrinkA=0, shrinkB=0, mutation_scale=14)
PANELS = ("prev", "new", "both")
TITLE = {"prev": "Previous cohort (Dec-2025)", "new": "New cohort (Nov-2026)", "both": "Both cohorts together"}
LEGEND = ("Active, previous", "Active, new", "Passive group, previous", "Passive group, new", "one yoke pair",
          "group mean (bar + line)")
GEOM = dict(left=0.072, right=0.993, top=0.745, bottom=0.165, wspace=0.15)


def panel_mice(panel):
    """the mice of a panel in the fixed family order (stats_A.MICE)"""
    return [k for k in S.MICE if panel == "both" or S.COHORT[k] == panel]


def design_counts(panel):
    """(mice, yoke families) of the design in a panel, from the family table (not typed)"""
    ks = panel_mice(panel)
    return len(ks), int(S.PAIR[ks].nunique())


# ------------------------------------------------------------------------------------------------ 8 legend row
def legend_row(fig, y=0.997):
    """THE legend row: the same six items, words, font and place on every slide"""
    h = []
    for g in ("Active", "Passive"):
        h.append(Line2D([], [], ls="", marker=MK[g], ms=8.5, mfc=C[g], mec=C[g], mew=MEW_PREV))
        h.append(Line2D([], [], ls="", marker=MK[g], ms=8.5, mfc="white", mec=C[g], mew=MEW_NEW))
    h.append(Line2D([], [], color=FAM_C, lw=1.4))
    h.append((Line2D([], [], color=C["Active"], lw=LW_BAR), Line2D([], [], color=C["Passive"], lw=LW_BAR)))
    return fig.legend(handles=h, labels=list(LEGEND), loc="upper center", bbox_to_anchor=(0.5, y), ncol=len(LEGEND),
                      fontsize=FS["leg"], frameon=False, handletextpad=0.45, columnspacing=1.35, handlelength=1.9,
                      handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})


# ------------------------------------------------------------------------------------------------ 1 + 2 panels, y axis
def figure(ylabel, ylim, ybounds, yticks=None, xlabel=None, geom=None):
    """three equal panels (previous | new | both), one y axis (label on the first panel, the same range and ticks on
    all three), the legend row on top. ylim = the axis range (it may hold room for label boxes above / below the data);
    ybounds = the part of the y axis that is drawn and ticked (the data range). xlabel (optional) = the same x-axis
    title under each panel. geom = changes to GEOM for this figure only (the how-to-read slide)."""
    fig = plt.figure(figsize=(W, H), dpi=DPI)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(1, 3, **{**GEOM, **(geom or {})})
    axs = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for ax in axs:
        ax.set_ylim(*ylim)
        if yticks is not None:
            ax.set_yticks(yticks)
        ax.set_yticks([t for t in ax.get_yticks() if ybounds[0] - 1e-9 <= t <= ybounds[1] + 1e-9])
        ax.set_ylim(*ylim)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(SPINE)
            ax.spines[s].set_linewidth(0.9)
        ax.spines["left"].set_bounds(*ybounds)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", labelsize=FS["tick"], colors=INK2)
        ax.tick_params(axis="x", colors=INK2)
        ax.set_facecolor("white")
        if xlabel:
            ax.set_xlabel(xlabel, fontsize=FS["xlab"], color=INK, linespacing=1.1)
    axs[0].set_ylabel(ylabel, fontsize=FS["ylab"], color=INK, linespacing=1.1)
    yl = [tuple(np.round(a.get_yticks(), 9)) for a in axs]
    assert all(t == yl[0] for t in yl) and all(a.get_ylim() == axs[0].get_ylim() for a in axs), "rule 2: one y axis"
    legend_row(fig)
    return fig, axs


# ------------------------------------------------------------------------------------------------ 3-5 (+ 7) data
@dataclass
class Layout:
    panel: str
    cats: list
    units: list
    replay: tuple
    pts: dict = field(default_factory=dict)      # column -> [(mouse, group, x, y)]
    means: dict = field(default_factory=dict)    # (column, group) -> group mean
    counts: dict = field(default_factory=dict)   # column -> (mice drawn, yoke families drawn); replay columns: None
    vals: dict = field(default_factory=dict)     # column -> {mouse: value drawn}


def _outward(ax, x0, ys, sign):
    """small fixed jitter (rule 3): x of each marker of one group at one column. In value order, a marker stays at x0
    unless it would cover an already placed one (centre distance < 1.7 radii); then it moves outward (sign = -1 for
    Active = left, +1 for the Passive group = right) in steps of 0.9 radius, at most SPREAD; deterministic"""
    r = (MS / 2 + MEW_NEW / 2) * ax.figure.dpi / 72.0
    px0 = ax.transData.transform((x0, 0))[0]
    cap = abs(ax.transData.transform((x0 + SPREAD, 0))[0] - px0)
    yp = [ax.transData.transform((x0, y))[1] for y in ys]
    order = sorted(range(len(ys)), key=lambda j: (ys[j], j))
    placed, out = [], [x0] * len(ys)
    cands = [k * 0.9 * r for k in range(0, 1 + int(cap // (0.9 * r)))]
    for j in order:
        best, best_d = cands[0], -1.0
        for c in cands:
            d = min([np.hypot(c - pc, yp[j] - py) for pc, py in placed] or [1e9])
            if d >= 1.7 * r:
                best = c
                break
            if d > best_d:
                best, best_d = c, d
        placed.append((best, yp[j]))
        out[j] = float(ax.transData.inverted().transform((px0 + sign * best, yp[j]))[0])
    return out


def draw(ax, panel, cats, vals, units, replay=(), replay_text="replay\nd6-10", replay_y=None):
    """rules 3-5 + 7 in one panel. vals: per column a pd.Series mouse_key -> value (or None). A replay column (yoked
    days 6-10) gets the grey band + its text, and the Passive group is not drawn there (its lick signals are not
    licks / it has no own PR); it is left out of the count subtitle."""
    assert panel in PANELS and len(cats) == len(vals) == len(units)
    lay = Layout(panel, list(cats), list(units), tuple(replay))
    mice = panel_mice(panel)
    ax.set_xlim(-0.6, len(cats) - 0.4)                       # (the jitter is measured in display points)
    for i in replay:
        ax.axvspan(i - 0.5, i + 0.5, color=REPLAY_C, zorder=0.2, lw=0)
    for i, v in enumerate(vals):
        lay.pts[i], lay.vals[i] = [], {}
        if v is None:
            lay.counts[i] = None
            continue
        v = pd.Series(v, dtype=float)
        pos = {}
        for g in ("Active", "Passive"):
            if g == "Passive" and i in replay:
                continue
            ks = [k for k in mice if S.GROUP[k] == g and k in v.index and np.isfinite(v[k])]
            x0 = i - OFF if g == "Active" else i + OFF
            xs = _outward(ax, x0, [float(v[k]) for k in ks], -1 if g == "Active" else 1)
            for j, k in enumerate(ks):
                pos[k] = (xs[j], float(v[k]))
                new = S.COHORT[k] == "new"
                ax.plot(*pos[k], ls="", marker=MK[g], ms=MS, mfc="white" if new else C[g], mec=C[g],
                        mew=MEW_NEW if new else MEW_PREV, zorder=4.6 if new else 4.4, gid=f"data:mouse:{k}")
                lay.pts[i].append((k, g, pos[k][0], pos[k][1]))
                lay.vals[i][k] = float(v[k])
            if ks:
                m = float(np.mean([v[k] for k in ks]))
                lay.means[(i, g)] = m
                ax.plot([x0 - BAR, x0 + BAR], [m, m], color=C[g], lw=LW_BAR, solid_capstyle="butt", zorder=3.6,
                        gid=f"data:meanbar:{g}")
        nf = 0
        for f in S.FAM_ORDER:
            fam = S.FAM[S.FAM.pair == f]
            a = [k for k in fam[fam.group == "Active"].mouse_key if k in pos]
            ps = [k for k in fam[fam.group == "Passive"].mouse_key if k in pos]
            if a and ps:
                nf += 1
                for p in ps:
                    ax.plot([pos[a[0]][0], pos[p][0]], [pos[a[0]][1], pos[p][1]], color=FAM_C, lw=LW_FAM, zorder=2.4,
                            solid_capstyle="round", gid="data:family")
        lay.counts[i] = None if i in replay else (len(pos), nf)
    for g, sgn in (("Active", -1), ("Passive", 1)):          # thick line joining the group means
        xy = [(i + sgn * OFF, lay.means[(i, g)]) for i in range(len(cats)) if (i, g) in lay.means]
        if len(xy) > 1:
            ax.plot([x for x, _ in xy], [y for _, y in xy], color=C[g], lw=LW_MEAN, alpha=0.9, zorder=3.2,
                    solid_capstyle="round", gid=f"data:meanline:{g}")
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(cats, fontsize=FS["xcat"], color=INK2, linespacing=1.05)
    ax.set_xlim(-0.6, len(cats) - 0.4)
    for i in replay:
        yb = ax.spines["left"].get_bounds()[0] if replay_y is None else replay_y
        t = ax.text(i, yb, replay_text, ha="center", va="bottom", fontsize=FS["band"], color=REPLAY_TXT,
                    fontweight="bold", linespacing=1.05, zorder=6)
        BOXES.append((ax, t, "band label"))
    return lay


def count_text(lay):
    """subtitle from the drawn counts: 'N mice, F yoke pairs' ('with values: ' first when below the design), then the
    columns with other counts: '(from day 14: n mice, f pairs)' when they run to the last column, else listed
    (12-10: 'yoke pair' is the user's own term for the design unit; Claude's older name was 'yoke family')"""
    cs = [(i, c) for i, c in sorted(lay.counts.items()) if c is not None]
    assert cs, "no column with both groups"
    head = cs[0][1]
    dm, dfam = design_counts(lay.panel)
    txt = ("with values: " if head[0] < dm or head[1] < dfam else "") + f"{head[0]} mice, {head[1]} yoke pairs"
    other = [(i, c) for i, c in cs if c != head]
    if not other:
        return txt
    k = [i for i, _ in cs].index(other[0][0])
    tail = [c for _, c in cs[k:]]
    if len(tail) == len(other) and all(c == tail[0] for c in tail):
        return txt + f"\n(from {lay.units[other[0][0]]}: {tail[0][0]} mice, {tail[0][1]} pairs)"
    return txt + "\n(" + "; ".join(f"{lay.units[i]}: {c[0]} mice, {c[1]} pairs" for i, c in other) + ")"


def titles(axs, lays):
    """rule 1: the three panel titles with their count subtitles, at one height; returns the subtitles"""
    assert [L.panel for L in lays] == list(PANELS), "rule 1: panels in the order previous | new | both"
    subs = [count_text(L) for L in lays]
    nl = max(s.count("\n") + 1 for s in subs)
    for ax, L, s in zip(axs, lays, subs):
        ax.set_title(TITLE[L.panel], fontsize=FS["title"], fontweight="bold", color=INK, pad=7 + 16.5 * nl)
        ax.text(0.5, 1.014, s, transform=ax.transAxes, ha="center", va="bottom", fontsize=FS["sub"], color=INK2,
                linespacing=1.12)
    return subs


def family_d(lay, i):
    """{family: Active value - mean of its drawn Passive-group partner(s)} at column i, as drawn (the statistics' d)"""
    v = lay.vals[i]
    out = {}
    for f in S.FAM_ORDER:
        fam = S.FAM[S.FAM.pair == f]
        a = [k for k in fam[fam.group == "Active"].mouse_key if k in v]
        ps = [v[k] for k in fam[fam.group == "Passive"].mouse_key if k in v]
        if a and ps:
            out[f] = float(np.round(v[a[0]] - np.mean(ps), 9))
    return out


# ------------------------------------------------------------------------------------------------ 6 where to look
BOXES: list = []          # (ax, text artist, kind): every label box / band label, checked by check()
ARROWS: list = []         # (ax, annotation, label text, max_shrink_pt)


def band(ax, x0, x1):
    """light amber band over the columns the slide is about"""
    ax.axvspan(x0, x1, color=HL, alpha=0.36, zorder=0.1, lw=0)


def label(ax, text, xy, ha="center", va="center"):
    """white label box with the amber edge; text = the finding in plain words + its registered family count"""
    t = ax.text(*xy, text, ha=ha, va=va, fontsize=FS["label"], fontweight="bold", color=INK, zorder=9,
                linespacing=1.12, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=HL_EDGE, lw=1.3))
    BOXES.append((ax, t, "label box"))
    return t


def _box_px(ax, t):
    ax.figure.canvas.draw()
    return t.get_bbox_patch().get_window_extent()


def arrow(ax, t, xy, start=None, max_shrink_pt=0.0):
    """amber arrow from start (data units; default the box centre) to xy; the start must lie inside the label box t,
    so the box hides it (asserted)"""
    bb = _box_px(ax, t)
    if start is None:
        start = tuple(ax.transData.inverted().transform(((bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2)))
    px, py = ax.transData.transform(start)
    assert bb.x0 + 4 < px < bb.x1 - 4 and bb.y0 + 4 < py < bb.y1 - 4, ("arrow starts outside its label box",
                                                                         t.get_text()[:30])
    a = ax.annotate("", xy=xy, xytext=start, zorder=8, arrowprops=dict(ARROW))
    ARROWS.append((ax, a, t.get_text(), max_shrink_pt))
    return a


def _mean_crossings(lay, i):
    """y (data units) where the two group-mean lines cross the centre line x = i of column i"""
    out = []
    for g, sgn in (("Active", -1), ("Passive", 1)):
        pts = sorted((j + sgn * OFF, lay.means[(j, g)]) for j in range(len(lay.cats)) if (j, g) in lay.means)
        for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
            if x0 <= i <= x1 and x1 > x0:
                out.append(y0 + (i - x0) / (x1 - x0) * (y1 - y0))
    return out


TIPS: list = []           # (panel, column, 'gap' tip moved off the midpoint?) - printed by the figure scripts


def tip(ax, lay, i, where="gap", frm="above", gap_pt=3.0):
    """arrow tip at column i (data units). 'gap' = on the column centre line, between the two group means: the split of
    the yoke families (their grey lines cross there; no marker sits on the centre line). The tip is the point of that
    stretch nearest to the midpoint of the two means at which the arrow head (coming from the label: frm 'above' /
    'below') stays gap_pt clear of the two thick group-mean lines, so it does not read as pointing at a mean line.
    'above:<group>' / 'below:<group>' = the group's x position, gap_pt outside its highest / lowest marker"""
    if where == "gap":
        assert (i, "Active") in lay.means and (i, "Passive") in lay.means, (lay.panel, i)
        assert frm in ("above", "below"), frm
        ax.figure.canvas.draw()
        T = ax.transData
        xp = T.transform((i, 0))[0]
        k = ax.figure.dpi / 72.0
        lo, hi = sorted(T.transform((i, lay.means[(i, g)]))[1] for g in ("Active", "Passive"))
        head, hw, m = 0.4 * ARROW["mutation_scale"] * k, LW_MEAN * k / 2, gap_pt * k
        cross = [T.transform((i, y))[1] for y in _mean_crossings(lay, i)]
        a0, a1 = lo + m, hi - m       # the tip lies between the two group means
        if frm == "above":            # the head lies above its tip
            bad = [(c - head - m - hw, c + m + hw) for c in cross]
        else:
            bad = [(c - m - hw, c + head + m + hw) for c in cross]
        mid = (lo + hi) / 2
        cand = [y for y in np.linspace(a0, a1, 400) if all(not (b0 < y < b1) for b0, b1 in bad)] if a1 > a0 else []
        y = min(cand, key=lambda v: abs(v - mid)) if cand else mid
        TIPS.append((lay.panel, i, "midpoint (no free stretch)" if not cand else
                     ("midpoint" if abs(y - mid) < 1 else "moved off a mean line")))
        return float(i), float(T.inverted().transform((xp, y))[1])
    side, g = where.split(":")
    ax.figure.canvas.draw()
    r = (MS / 2 + MEW_NEW) * ax.figure.dpi / 72.0
    ys = [ax.transData.transform((x, y))[1] for _, gg, x, y in lay.pts[i] if gg == g]
    assert ys, (lay.panel, i, g)
    yd = max(ys) + r + gap_pt * ax.figure.dpi / 72.0 if side == "above" else min(ys) - r - gap_pt * ax.figure.dpi / 72.0
    x = i - OFF if g == "Active" else i + OFF
    return float(x), float(ax.transData.inverted().transform((ax.transData.transform((x, 0))[0], yd))[1])


# ------------------------------------------------------------------------------------------------ 10 significance marks
# user 2026-12-10: "all plots need to have statistics with * or ** or *** and ns.. mark together". Every compared
# column of every panel carries its mark; the test is the slide's own test (the one its notes report), computed from
# the values it uses (never typed): Active vs Passive group = the family-paired exact sign-flip (sealed rule 4.1,
# stats_A.signflip_exact; unit = yoke family, d = Active - mean of its Passive-group partners); a change inside one
# group = the exact signed-rank (stats_A.signrank_exact). A panel with many columns of one question (e.g. 13 minutes)
# uses BH-adjusted values and says so in its key line. Smallest possible two-sided p of the family sign-flip:
# 4 families 0.125, 5 0.0625, 6 0.031, 9 0.0039, 10 0.0020 - so the new cohort alone (4 families) is always 'ns'.
SIG_LEVELS = ((0.001, "***"), (0.01, "**"), (0.05, "*"))
SIG_WORDS = "* p < 0.05   ** p < 0.01   *** p < 0.001   ns p ≥ 0.05"
SIGS: list = []           # (ax, column(s), mark, p, what) - every mark drawn, for the figure scripts' tables / checks


def sig_text(p):
    """rule 10: the mark of one p value: '***' p < 0.001, '**' p < 0.01, '*' p < 0.05, 'ns' otherwise; '' = no test"""
    if p is None:
        return ""
    p = float(p)
    if not np.isfinite(p):
        return ""
    for thr, s in SIG_LEVELS:
        if p < thr:
            return s
    return "ns"


def family_sign_flip(v, panel):
    """(p, n families, smallest possible p) of the family-paired exact sign-flip of per-mouse values v (pd.Series
    mouse_key -> the value the slide's test uses) restricted to the mice of a panel ('prev' | 'new' | 'both');
    the same stats_A functions as the notes, so 'both' equals the registered headline p"""
    v = pd.Series(v, dtype=float)
    keep = set(panel_mice(panel))
    v = pd.Series({k: (float(v[k]) if k in v.index and k in keep else np.nan) for k in S.MICE})
    fd = S.family_d(S.rv(v))
    if len(fd) == 0:
        return np.nan, 0, np.nan
    p, floor = S.signflip_exact(fd.d.values)
    return float(p), int(len(fd)), float(floor)


def within_signrank(delta, group, panel):
    """(p, n mice, smallest possible p) of the exact signed-rank of one group's per-mouse changes in a panel"""
    d = pd.Series(delta, dtype=float)
    x = [float(d[k]) for k in panel_mice(panel) if S.GROUP[k] == group and k in d.index and np.isfinite(d[k])]
    if not x:
        return np.nan, 0, np.nan
    r = S.signrank_exact(S.rv(np.asarray(x, float)))
    return float(r["p"]), len(x), float(r["p_min"])


def _top_px(ax, lay, cols, groups=("Active", "Passive")):
    T = ax.transData
    ys = [T.transform((x, y))[1] for i in cols for _, g, x, y in lay.pts.get(i, []) if g in groups]
    ys += [T.transform((i, lay.means[(i, g)]))[1] for i in cols for g in groups if (i, g) in lay.means]
    return max(ys) if ys else T.transform((0, ax.get_ylim()[0]))[1]


def _mark(ax, xm, ypx, s, color):
    k = ax.figure.dpi / 72.0
    ns = s == "ns"
    yb = ax.transData.inverted().transform((0, ypx))[1]
    return ax.text(xm, yb + 0 * k, s, ha="center", va="bottom", fontsize=FS["sig_ns"] if ns else FS["sig"],
                   fontweight="normal" if ns else "bold", color=INK2 if ns else color, zorder=6.5)


def stars(ax, lay, i, p, y=None, pad_pt=4.0, what="Active vs Passive group"):
    """rule 10, Active vs Passive group at column i: a thin bracket from the Active to the Passive-group position just
    above the highest marker / mean bar of the column (or at y, data units) and the mark above it. Checked by check()
    like a label (>= 2 pt from every data mark, inside its panel). Returns the text artist (None = no test)."""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    T, Ti = ax.transData, ax.transData.inverted()
    r = (MS / 2 + MEW_NEW) * k
    ypx = (_top_px(ax, lay, [i]) + r + pad_pt * k) if y is None else T.transform((i, y))[1]
    yb, yt = Ti.transform((0, ypx))[1], Ti.transform((0, ypx - 3.0 * k))[1]
    ax.plot([i - OFF, i - OFF, i + OFF, i + OFF], [yt, yb, yb, yt], color=INK2, lw=0.9, zorder=5.5,
            solid_capstyle="butt", gid="sig:bracket")
    t = _mark(ax, i, ypx + 1.0 * k, s, INK)
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, i, s, float(p), what))
    return t


def stars_within(ax, lay, i, j, group, p, y=None, pad_pt=4.0, what=None):
    """rule 10, a change inside one group from column i to column j (e.g. the Passive group vs its own day 5): a thin
    bracket in the group colour between the group's positions at the two columns, above both, and the mark"""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    T, Ti = ax.transData, ax.transData.inverted()
    r = (MS / 2 + MEW_NEW) * k
    sg = -1 if group == "Active" else 1
    x0, x1 = i + sg * OFF, j + sg * OFF
    ypx = (_top_px(ax, lay, [i, j], (group,)) + r + pad_pt * k) if y is None else T.transform((x0, y))[1]
    yb, yt = Ti.transform((0, ypx))[1], Ti.transform((0, ypx - 3.0 * k))[1]
    ax.plot([x0, x0, x1, x1], [yt, yb, yb, yt], color=C[group], lw=1.1, zorder=5.5, solid_capstyle="butt",
            gid="sig:bracket")
    t = _mark(ax, (x0 + x1) / 2, ypx + 1.0 * k, s, C[group])
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, (i, j), s, float(p), what or f"{group}: column {i} -> {j}"))
    return t


def sig_key(fig, test, y=0.925):
    """rule 10: one key line under the legend row, the same words on every slide + the slide's test in a few words
    (e.g. 'Active vs Passive group, family-paired exact sign-flip; new cohort alone: 4 families, smallest p 0.125')"""
    return fig.text(0.5, y, f"{SIG_WORDS}   ({test})", ha="center", va="top", fontsize=FS["sigkey"], color=INK2)


# ------------------------------------------------------------------------------------------------ checks
def _data_lines_px(ax):
    """display-px polylines + half line width of the data lines (family lines, mean bars, mean lines)"""
    out = []
    for ln in ax.lines:
        gid = ln.get_gid() or ""
        if gid.startswith("data:") and not gid.startswith("data:mouse"):
            out.append((ln.get_transform().transform(np.asarray(ln.get_xydata(), float)),
                        ln.get_linewidth() * ax.figure.dpi / 72.0 / 2.0))
    return out


def _rect_gap_px(ax, bb, pad_px):
    """gap (px) between the rectangle bb (display px, widened by pad_px) and every data marker / data line of ax"""
    rect = [np.array(p, float) for p in ((bb.x0 - pad_px, bb.y0 - pad_px), (bb.x1 + pad_px, bb.y0 - pad_px),
                                         (bb.x1 + pad_px, bb.y1 + pad_px), (bb.x0 - pad_px, bb.y1 + pad_px))]
    best = 1e9
    for q in AC.marker_outlines(ax):
        best = min(best, AC._dist(rect, True, list(q)))
    for xy, hw in _data_lines_px(ax):
        for a, b in zip(xy[:-1], xy[1:]):
            if AC._inside(a, rect) or AC._inside(b, rect):
                d = 0.0
            else:
                d = min(AC._seg_seg(rect[k], rect[(k + 1) % 4], a, b) for k in range(4))
            best = min(best, d - hw)
    return best


def check(fig, slide):
    """the rule checks of one figure (asserted, logged to arrow_clear.LOG): arrows >= CLEAR_PT from every data marker
    (arrow_clear.clear_arrow; an arrow may stop up to max_shrink_pt earlier on its own line); label boxes and band
    labels >= CLEAR_PT from every data marker and data line; label boxes inside their own panel"""
    fig.canvas.draw()
    k0 = len(AC.LOG)
    for ax, a, txt, shrink in [r for r in ARROWS if r[0].figure is fig]:
        AC.clear_arrow(ax, a, slide, max_shrink_pt=shrink)
        AC.LOG[-1]["arrow"] = "arrow of: " + " ".join(txt.split())[:52]
    fig.canvas.draw()
    for ax, t, kind in [r for r in BOXES if r[0].figure is fig]:
        bp = t.get_bbox_patch()
        if bp is not None:
            bb, half = bp.get_window_extent(), bp.get_linewidth() * fig.dpi / 72.0 / 2.0
            ab = ax.get_window_extent()
            assert bb.x0 >= ab.x0 - 1 and bb.x1 <= ab.x1 + 1 and bb.y0 >= ab.y0 - 1 and bb.y1 <= ab.y1 + 1, \
                (slide, kind, t.get_text()[:40], "label box outside its panel")
        else:
            bb, half = t.get_window_extent(), 0.0
            if kind == "sig mark":                   # rule 10: a mark stays inside its panel (not on the titles)
                ab = ax.get_window_extent()
                assert bb.y1 <= ab.y1 + 1 and bb.y0 >= ab.y0 - 1, (slide, "sig mark outside its panel", t.get_text())
        g = _rect_gap_px(ax, bb, half) * 72.0 / fig.dpi
        AC.LOG.append(dict(slide=slide, arrow=f"{kind}: " + " ".join(t.get_text().split())[:50],
                           gap_pt=round(g, 2) if g < 1e8 else None, shrinkB_pt=None, min_pt=AC.CLEAR_PT))
        assert g >= AC.CLEAR_PT, f"{slide}: {kind} '{t.get_text()[:40]}' {g:.2f} pt from a data mark (< {AC.CLEAR_PT})"
    return AC.LOG[k0:]


# ================================================================================================ ADDED 12-10 / 12-11 (Part A)
# Functions ADDED for Part A of deck v3; every function above keeps its signature and its behaviour (the Part B agent
# uses them). In short:
#   mean_line_gaps(ax, lay)            rule 7: a group's thick mean line is drawn only between neighbouring columns
#                                      where that group is drawn - never across a yoked replay column where the Passive
#                                      group is not drawn (the A2 pilot drew the blue line through the replay band)
#   replay_band(ax, i, text, y)        the grey replay band + its text where BOTH groups are drawn on a replay column
#                                      (A4: drops delivered to the Passive group by replay = the design check)
#   stars_span(ax, lay, i, j, p)       rule 10: Active vs Passive group on the CHANGE from column i to column j
#   stars_group(ax, lay, i, g, p)      rule 10: one group's drawn value (already a change, e.g. from own Baseline)
#                                      against 0 at column i (exact signed-rank)
#   check_sig(fig, slide)              rule 10 checks (asserted): marks and brackets clear of label boxes, band texts,
#                                      arrows, the data and each other
#   rule 11 = THE TIME-COURSE VARIANT (minute-by-minute slides): the same three panels, one y axis, the same colours
#   and words; thin line per mouse in the group colour (solid = previous cohort, dashed = new cohort), thick line =
#   group mean, light band = its 95 % t-interval (stats_A.t_stats); one legend row LEGEND_CURVES in the same item order
#   and meanings as LEGEND (no yoke-pair lines in a time course: the pairs are used by the window tests)
#     fig, axs = figure_curves(ylabel, ylim, ybounds, yticks=None, xlabel=None, geom=None)
#     lay = draw_curves(ax, panel, x, vals, unit)         vals = DataFrame mouse_key x (x values); titles(axs, lays)
#     window_stars(ax, x0, x1, p, y)                      bracket over a time window (data units) + its mark
#     tip_curve(ax, lay, x, frm)                          arrow tip between the two group means at x
from matplotlib.patches import Patch  # noqa: E402

SIG_GAP_PT = AC.CLEAR_PT     # marks / brackets vs label boxes, band texts and arrows
SIG_DATA_PT = 1.0            # brackets vs the data (their ticks end 1 pt above the highest marker, by design)


def mean_line_gaps(ax, lay):
    """rule 7: redraw each group's thick mean line as segments between NEIGHBOURING columns where the group is drawn;
    no segment crosses a column where the group is not drawn (the Passive group on the yoked replay days). Same style
    and gid as draw(); call right after draw(). Returns {group: [(i, j), ...]} of the segments drawn."""
    out = {}
    for g, sgn in (("Active", -1), ("Passive", 1)):
        for ln in [x for x in ax.lines if x.get_gid() == f"data:meanline:{g}"]:
            ln.remove()
        cols = [i for i in range(len(lay.cats)) if (i, g) in lay.means]
        segs = [(a, b) for a, b in zip(cols[:-1], cols[1:]) if b == a + 1]
        for a, b in segs:
            ax.plot([a + sgn * OFF, b + sgn * OFF], [lay.means[(a, g)], lay.means[(b, g)]], color=C[g], lw=LW_MEAN,
                    alpha=0.9, zorder=3.2, solid_capstyle="round", gid=f"data:meanline:{g}")
        out[g] = segs
    return out


def replay_band(ax, i, text="replay\nd6-10", y=None):
    """the grey replay band of column i + its text, as draw(replay=...) makes it, for a figure that draws BOTH groups
    there (drops delivered by replay to the Passive group are real deliveries; its lick signals are never drawn)"""
    ax.axvspan(i - 0.5, i + 0.5, color=REPLAY_C, zorder=0.2, lw=0)
    yb = ax.spines["left"].get_bounds()[0] if y is None else y
    t = ax.text(i, yb, text, ha="center", va="bottom", fontsize=FS["band"], color=REPLAY_TXT, fontweight="bold",
                linespacing=1.05, zorder=6)
    BOXES.append((ax, t, "band label"))
    return t


def _bracket(ax, xs, ypx, color, lw):
    """a bracket at display height ypx over the data x positions xs (ticks 3 pt down at both ends)"""
    k = ax.figure.dpi / 72.0
    Ti = ax.transData.inverted()
    yb, yt = Ti.transform((0, ypx))[1], Ti.transform((0, ypx - 3.0 * k))[1]
    x0, x1 = min(xs), max(xs)
    ax.plot([x0, x0, x1, x1], [yt, yb, yb, yt], color=color, lw=lw, zorder=5.5, solid_capstyle="butt",
            gid="sig:bracket")


def stars_span(ax, lay, i, j, p, y=None, pad_pt=4.0, what="Active vs Passive group, change"):
    """rule 10, Active vs Passive group on the CHANGE from column i to column j (e.g. Withdrawal -> Re-exposure): a thin
    bracket from the Active position of column i to the Passive-group position of column j, above the highest marker /
    mean bar of both columns (or at y, data units), the mark above its middle"""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    r = (MS / 2 + MEW_NEW) * k
    ypx = (_top_px(ax, lay, [i, j]) + r + pad_pt * k) if y is None else ax.transData.transform((i, y))[1]
    _bracket(ax, (i - OFF, j + OFF), ypx, INK2, 0.9)
    t = _mark(ax, (i + j) / 2, ypx + 1.0 * k, s, INK)
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, (i, j), s, float(p), what))
    return t


def stars_group(ax, lay, i, group, p, y=None, pad_pt=4.0, what=None, half=0.13):
    """rule 10, one group's drawn values at column i against 0 (the drawn value is already a change, e.g. from the
    mouse's own Baseline; exact signed-rank): a short bracket in the group colour over that group's markers (its x
    position +- half), above its highest marker / mean bar (or at y, data units), the mark above it"""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    r = (MS / 2 + MEW_NEW) * k
    xc = i - OFF if group == "Active" else i + OFF
    ypx = (_top_px(ax, lay, [i], (group,)) + r + pad_pt * k) if y is None else ax.transData.transform((xc, y))[1]
    _bracket(ax, (xc - half, xc + half), ypx, C[group], 1.1)
    t = _mark(ax, xc, ypx + 1.0 * k, s, C[group])
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, i, s, float(p), what or f"{group} vs 0 at column {i}"))
    return t


# ------------------------------------------------------------------------------------------------ rule 8, own-PR legend
# glossary (deck\PI_TERMS_20261210\TERMS.md, 12-11): the Passive group is 'Passive group' on a figure that includes the
# yoked days 6-10 and 'Passive group (own PR)' on a figure with only days 1-5 / 11-18 (every mouse self-administers
# there). Same six items, same order, same handles; only the two Passive-group words differ (a little tighter spacing,
# so the row fits the figure width).
LEGEND_OWN_PR = ("Active, previous", "Active, new", "Passive group (own PR), previous", "Passive group (own PR), new",
                 "one yoke pair", "group mean (bar + line)")


def legend_row_own_pr(fig, y=0.997):
    """THE legend row with 'Passive group (own PR)' (figures with only days 1-5 / 11-18)"""
    h = []
    for g in ("Active", "Passive"):
        h.append(Line2D([], [], ls="", marker=MK[g], ms=8.5, mfc=C[g], mec=C[g], mew=MEW_PREV))
        h.append(Line2D([], [], ls="", marker=MK[g], ms=8.5, mfc="white", mec=C[g], mew=MEW_NEW))
    h.append(Line2D([], [], color=FAM_C, lw=1.4))
    h.append((Line2D([], [], color=C["Active"], lw=LW_BAR), Line2D([], [], color=C["Passive"], lw=LW_BAR)))
    return fig.legend(handles=h, labels=list(LEGEND_OWN_PR), loc="upper center", bbox_to_anchor=(0.5, y),
                      ncol=len(LEGEND_OWN_PR), fontsize=FS["leg"], frameon=False, handletextpad=0.4, columnspacing=0.7,
                      handlelength=1.4, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})


def use_own_pr_legend(fig):
    """swap the legend row made by figure() for the own-PR row (asserted inside the figure width)"""
    for lg in list(fig.legends):
        lg.remove()
    lg = legend_row_own_pr(fig)
    fig.canvas.draw()
    bb = lg.get_window_extent()
    assert bb.x0 >= 4 and bb.x1 <= fig.bbox.width - 4, "own-PR legend row wider than the figure"
    return lg


# ------------------------------------------------------------------------------------------------ rule 6 on other layers
def band_over(ax, x0, x1, alpha=0.36):
    """the amber band of rule 6 drawn ABOVE a grey replay band (A6: the slide is about the replay days 6-8 of the
    Active mice) or, lighter (alpha), over a time course with its CI bands; below every data mark"""
    ax.axvspan(x0, x1, color=HL, alpha=alpha, zorder=0.25, lw=0)


# ------------------------------------------------------------------------------------------------ rule 11 time course
LEGEND_CURVES = ("Active, previous", "Active, new", "Passive group, previous", "Passive group, new",
                 "group mean ± 95 % CI (line + band)")
LEGEND_CURVES_OWN_PR = ("Active, previous", "Active, new", "Passive group (own PR), previous",
                        "Passive group (own PR), new", "group mean ± 95 % CI (line + band)")
LS_NEW = (0, (3.4, 1.9))                  # dashed = new cohort (thin mouse lines)
LW_CURVE, LW_CURVE_MEAN, A_CURVE, A_BAND = 1.0, 2.8, 0.55, 0.17


def legend_row_curves(fig, y=0.997, own_pr=False):
    """THE legend row of the time-course variant: the same item order and meanings as LEGEND (one yoke pair is not
    drawn in a time course); words, font and place fixed; own_pr = the 'Passive group (own PR)' words (figures with
    only days 1-5 / 11-18)"""
    h = []
    for g in ("Active", "Passive"):
        h.append(Line2D([], [], color=C[g], lw=1.5, alpha=0.85))
        h.append(Line2D([], [], color=C[g], lw=1.5, alpha=0.85, ls=LS_NEW))
    pa = (Patch(fc=C["Active"], alpha=A_BAND + 0.08, lw=0), Line2D([], [], color=C["Active"], lw=LW_CURVE_MEAN))
    pp = (Patch(fc=C["Passive"], alpha=A_BAND + 0.08, lw=0), Line2D([], [], color=C["Passive"], lw=LW_CURVE_MEAN))
    h.append((pa, pp))
    hm = {pa: HandlerTuple(ndivide=1, pad=0.0), pp: HandlerTuple(ndivide=1, pad=0.0),
          tuple: HandlerTuple(ndivide=None, pad=0.25)}
    labels = LEGEND_CURVES_OWN_PR if own_pr else LEGEND_CURVES
    return fig.legend(handles=h, labels=list(labels), loc="upper center", bbox_to_anchor=(0.5, y),
                      ncol=len(labels), fontsize=FS["leg"], frameon=False, handletextpad=0.45,
                      columnspacing=1.0 if own_pr else 1.6, handlelength=2.0 if own_pr else 2.3, handler_map=hm)


def figure_curves(ylabel, ylim, ybounds, yticks=None, xlabel=None, geom=None, own_pr=False):
    """rules 1 + 2 for a time course: figure() (three equal panels, one y axis) with the legend row of the variant"""
    fig, axs = figure(ylabel, ylim, ybounds, yticks=yticks, xlabel=xlabel, geom=geom)
    for lg in list(fig.legends):
        lg.remove()
    lg = legend_row_curves(fig, own_pr=own_pr)
    fig.canvas.draw()
    bb = lg.get_window_extent()
    assert bb.x0 >= 4 and bb.x1 <= fig.bbox.width - 4, "curve legend row wider than the figure"
    return fig, axs


@dataclass
class CurveLayout:
    panel: str
    x: list
    units: list
    vals: dict = field(default_factory=dict)      # mouse -> drawn values (np.array over x)
    means: dict = field(default_factory=dict)     # group -> group mean over x
    ci: dict = field(default_factory=dict)        # group -> (lo, hi) of the 95 % t-interval over x
    counts: dict = field(default_factory=dict)    # {0: (mice drawn, yoke pairs drawn)} (count_text / titles)
    replay: tuple = ()


def draw_curves(ax, panel, x, vals, unit="minutes", clip=None, allow_missing=False):
    """rule 11 in one panel: vals = DataFrame (index mouse_key, columns = the x values); a mouse is drawn when it has a
    value at every x. Thin line per mouse (group colour; solid previous, dashed new), per group the mean line (thick)
    and its 95 % t-interval band (stats_A.t_stats, n >= 2). The band edges are kept as invisible data lines, so the
    label / mark checks keep labels off the bands too. clip = (lo, hi): the band is DRAWN cut at the drawn y axis (a
    4-mouse interval can run far beyond it); the layout keeps the full interval (lay.ci)."""
    assert panel in PANELS
    x = list(x)
    lay = CurveLayout(panel, x, [unit])
    mice = panel_mice(panel)
    if allow_missing:                       # v3.4 (12-12): day-by-day trajectories (days without a value)
        return _draw_curves_missing(ax, lay, mice, x, vals, clip)
    for g in ("Active", "Passive"):
        ks = [k for k in mice if S.GROUP[k] == g and k in vals.index
              and np.isfinite(vals.loc[k, x].to_numpy(float)).all()]
        for k in ks:
            yv = vals.loc[k, x].to_numpy(float)
            ax.plot(x, yv, color=C[g], lw=LW_CURVE, alpha=A_CURVE, ls=LS_NEW if S.COHORT[k] == "new" else "-",
                    zorder=2.2, gid=f"data:curve:{k}")
            lay.vals[k] = yv
        if len(ks) >= 2:
            Y = np.vstack([lay.vals[k] for k in ks])
            st = [S.t_stats(Y[:, j]) for j in range(Y.shape[1])]
            m = np.array([s_["mean"] for s_ in st])
            lo, hi = np.array([s_["lo"] for s_ in st]), np.array([s_["hi"] for s_ in st])
            dlo, dhi = (lo, hi) if clip is None else (np.clip(lo, *clip), np.clip(hi, *clip))
            ax.fill_between(x, dlo, dhi, color=C[g], alpha=A_BAND, lw=0, zorder=1.6)
            for e in (dlo, dhi):
                ax.plot(x, e, lw=0.0, alpha=0.0, gid=f"data:ciedge:{g}")
            ax.plot(x, m, color=C[g], lw=LW_CURVE_MEAN, zorder=3.4, solid_capstyle="round", gid=f"data:meancurve:{g}")
            lay.means[g], lay.ci[g] = m, (lo, hi)
    pairs = 0
    for f in S.FAM_ORDER:
        fam = S.FAM[S.FAM.pair == f]
        if any(k in lay.vals for k in fam[fam.group == "Active"].mouse_key) and \
                any(k in lay.vals for k in fam[fam.group == "Passive"].mouse_key):
            pairs += 1
    lay.counts = {0: (len(lay.vals), pairs)}
    ax.set_xticks(x)
    ax.set_xticklabels([str(v) for v in x], fontsize=FS["xcat"], color=INK2)
    ax.set_xlim(x[0] - 0.6, x[-1] + 0.6)
    # fix 1 (12-11, figures checker): a panel whose band really is cut at the drawn y axis says so (small grey words
    # under the axis, right; a 'band label' for the clearance checks), so the band is not read as the whole interval
    if clip is not None and any((np.asarray(lo_) < clip[0] - 1e-9).any() or (np.asarray(hi_) > clip[1] + 1e-9).any()
                                for lo_, hi_ in lay.ci.values()):
        ylow = min([clip[0]] + [float(np.nanmin(v)) for v in lay.vals.values()])     # under every curve of the panel
        t = ax.annotate("95 % band cut at the axis", xy=(x[-1], ylow), xytext=(0, -4), textcoords="offset points",
                        ha="right", va="top", fontsize=FS["band"], color=REPLAY_TXT, zorder=6)
        BOXES.append((ax, t, "band label"))
        lay.band_cut = True
    return lay


def _runs(y):
    """index runs of finite values (a line is drawn per run, so no NaN reaches a drawn line)"""
    ok = np.isfinite(y)
    out, i = [], 0
    while i < len(y):
        if ok[i]:
            j = i
            while j + 1 < len(y) and ok[j + 1]:
                j += 1
            out.append((i, j + 1))
            i = j + 1
        else:
            i += 1
    return out


def _draw_curves_missing(ax, lay, mice, x, vals, clip):
    """rule 11 with missing days (v3.4 day-by-day trajectories): a mouse is drawn on the days it has a value (one thin
    line per run of days); per group and day the mean and 95 % t-interval of the mice with a value (n >= 2), drawn per
    run of days; lay.vals keeps NaN for days without a value"""
    xa = np.asarray(x, float)
    for g in ("Active", "Passive"):
        ks = [k for k in mice if S.GROUP[k] == g and k in vals.index
              and np.isfinite(vals.loc[k, x].to_numpy(float)).any()]
        for k in ks:
            yv = vals.loc[k, x].to_numpy(float)
            for a, b in _runs(yv):
                ax.plot(xa[a:b], yv[a:b], color=C[g], lw=LW_CURVE, alpha=A_CURVE,
                        ls=LS_NEW if S.COHORT[k] == "new" else "-", zorder=2.2, gid=f"data:curve:{k}",
                        marker="o" if b - a == 1 else None, ms=2.0)
            lay.vals[k] = yv
        if len(ks) >= 2:
            Y = np.vstack([lay.vals[k] for k in ks])
            m, lo, hi = (np.full(len(x), np.nan) for _ in range(3))
            for j in range(len(x)):
                col = Y[:, j][np.isfinite(Y[:, j])]
                if len(col) >= 2:
                    st = S.t_stats(col)
                    m[j], lo[j], hi[j] = st["mean"], st["lo"], st["hi"]
            dlo, dhi = (lo, hi) if clip is None else (np.clip(lo, *clip), np.clip(hi, *clip))
            for a, b in _runs(m):
                ax.fill_between(xa[a:b], dlo[a:b], dhi[a:b], color=C[g], alpha=A_BAND, lw=0, zorder=1.6)
                for e in (dlo, dhi):
                    ax.plot(xa[a:b], e[a:b], lw=0.0, alpha=0.0, gid=f"data:ciedge:{g}")
                ax.plot(xa[a:b], m[a:b], color=C[g], lw=LW_CURVE_MEAN, zorder=3.4, solid_capstyle="round",
                        gid=f"data:meancurve:{g}")
            lay.means[g], lay.ci[g] = m, (lo, hi)
    pairs = 0
    for f in S.FAM_ORDER:
        fam = S.FAM[S.FAM.pair == f]
        if any(k in lay.vals for k in fam[fam.group == "Active"].mouse_key) and \
                any(k in lay.vals for k in fam[fam.group == "Passive"].mouse_key):
            pairs += 1
    lay.counts = {0: (len(lay.vals), pairs)}
    ax.set_xticks(x)
    ax.set_xticklabels([str(v) for v in x], fontsize=FS["xcat"], color=INK2)
    ax.set_xlim(x[0] - 0.6, x[-1] + 0.6)
    if clip is not None and any((np.nan_to_num(np.asarray(lo_), nan=clip[0]) < clip[0] - 1e-9).any() or
                                (np.nan_to_num(np.asarray(hi_), nan=clip[1]) > clip[1] + 1e-9).any()
                                for lo_, hi_ in lay.ci.values()):
        ylow = min([clip[0]] + [float(np.nanmin(v)) for v in lay.vals.values()])
        t = ax.annotate("95 % band cut at the axis", xy=(x[0], ylow), xytext=(0, -4), textcoords="offset points",
                        ha="left", va="top", fontsize=FS["band"], color=REPLAY_TXT, zorder=6)
        BOXES.append((ax, t, "band label"))
        lay.band_cut = True
    return lay


def window_stars(ax, x0, x1, p, y, what=None, pad_x=0.08):
    """rule 10 in the time-course variant: a thin bracket over the window x0..x1 (data units, inset by pad_x) at height
    y (data units) and the window test's mark above its middle"""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    ypx = ax.transData.transform((x0, y))[1]
    _bracket(ax, (x0 + pad_x, x1 - pad_x), ypx, INK2, 0.9)
    t = _mark(ax, (x0 + x1) / 2, ypx + 1.0 * k, s, INK)
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, (x0, x1), s, float(p), what or "window"))
    return t


def tip_curve(ax, lay, xv, frm="below", gap_pt=3.0):
    """arrow tip between the two group-mean lines at x = xv (data units): the point of that stretch nearest to the
    midpoint at which the arrow head (coming from the label: frm 'above' / 'below') stays gap_pt clear of both thick
    mean lines (the curves are continuous, so the vertical arrow crosses each mean line once, at its value at xv)"""
    assert frm in ("above", "below") and "Active" in lay.means and "Passive" in lay.means
    ax.figure.canvas.draw()
    T = ax.transData
    k = ax.figure.dpi / 72.0
    ys = [T.transform((xv, float(np.interp(xv, lay.x, lay.means[g]))))[1] for g in ("Active", "Passive")]
    lo, hi = sorted(ys)
    head, hw, m = 0.4 * ARROW["mutation_scale"] * k, LW_CURVE_MEAN * k / 2, gap_pt * k
    if frm == "below":
        a0, a1 = lo + head + m + hw, hi - m - hw
    else:
        a0, a1 = lo + m + hw, hi - head - m - hw
    mid = (lo + hi) / 2
    y = min(max(mid, a0), a1) if a1 >= a0 else mid
    TIPS.append((lay.panel, xv, "curve gap" if a1 >= a0 else "curve gap: midpoint (no free stretch)"))
    return float(xv), float(T.inverted().transform((T.transform((xv, 0))[0], y))[1])


# ------------------------------------------------------------------------------------------------ rule 10 checks
def _rect_pts(bb, pad=0.0):
    return [np.array(p, float) for p in ((bb.x0 - pad, bb.y0 - pad), (bb.x1 + pad, bb.y0 - pad),
                                         (bb.x1 + pad, bb.y1 + pad), (bb.x0 - pad, bb.y1 + pad))]


def _text_rect(t):
    bp = t.get_bbox_patch()
    if bp is not None:
        return _rect_pts(bp.get_window_extent(), bp.get_linewidth() * t.figure.dpi / 72.0 / 2.0)
    return _rect_pts(t.get_window_extent())


def _arrow_parts(ann):
    paths, _ = ann.arrow_patch._get_path_in_displaycoord()
    if not isinstance(paths, (list, tuple)):
        paths = [paths]
    out = []
    for p in paths:
        for poly in p.to_polygons(closed_only=False):
            poly = np.asarray(poly, float)
            if len(poly) >= 2:
                out.append(([np.array(q, float) for q in poly], len(poly) > 2 and np.allclose(poly[0], poly[-1])))
    return out, ann.arrow_patch.get_linewidth() * ann.figure.dpi / 72.0 / 2.0


def _pl_pl(P, Q):
    """distance (px) between two open polylines"""
    return min(AC._seg_seg(P[i], P[i + 1], Q[j], Q[j + 1]) for i in range(len(P) - 1) for j in range(len(Q) - 1))


def check_sig(fig, slide):
    """rule 10 checks of one figure (asserted, logged to arrow_clear.LOG), after the last drawing: every mark and every
    bracket >= SIG_GAP_PT from every label box and band text; every arrow >= SIG_GAP_PT from every mark and bracket and
    from every band text; label boxes and band texts >= SIG_GAP_PT apart;
    marks of one panel >= 1 pt apart; every bracket >= SIG_DATA_PT from the data markers and data lines; every mark
    inside its panel (check() asserts the marks' distance to the data and the panel top)"""
    fig.canvas.draw()
    k = fig.dpi / 72.0
    k0 = len(AC.LOG)
    marks = [(ax, t) for ax, t, kind in BOXES if kind == "sig mark" and ax.figure is fig]
    boxes = [(ax, t, kind) for ax, t, kind in BOXES if kind in ("label box", "band label") and ax.figure is fig]
    brs = [(ax, [np.array(p, float) for p in ln.get_transform().transform(np.asarray(ln.get_xydata(), float))],
            ln.get_linewidth() * k / 2.0) for ax in fig.axes for ln in ax.lines if (ln.get_gid() or "") == "sig:bracket"]
    arrows = [(ax, a, txt) for ax, a, txt, _ in ARROWS if ax.figure is fig]

    def log(what, g, need):
        AC.LOG.append(dict(slide=slide, arrow=what[:60], gap_pt=round(g, 2), shrinkB_pt=None, min_pt=need))
        assert g >= need, f"{slide}: {what} {g:.2f} pt (< {need} pt)"

    for ax, t in marks:
        ab = ax.get_window_extent()
        bb = t.get_window_extent()
        assert bb.y1 <= ab.y1 + 1 and bb.y0 >= ab.y0 - 1 and bb.x0 >= ab.x0 - 1 and bb.x1 <= ab.x1 + 1, \
            (slide, "sig mark outside its panel", t.get_text())
        R = _text_rect(t)
        for ax2, b, kind in boxes:
            if ax2 is ax:
                log(f"sig mark '{t.get_text()}' vs {kind}", AC._dist(R, True, _text_rect(b)) / k, SIG_GAP_PT)
        for ax2, t2 in marks:
            if ax2 is ax and t2 is not t and id(t) < id(t2):
                log(f"sig mark '{t.get_text()}' vs sig mark '{t2.get_text()}'", AC._dist(R, True, _text_rect(t2)) / k, 1.0)
        for ax2, a, txt in arrows:
            if ax2 is ax:
                parts, hw = _arrow_parts(a)
                g = min(AC._dist(P, c, R) for P, c in parts) - hw
                log(f"arrow of '{' '.join(txt.split())[:24]}' vs sig mark", g / k, SIG_GAP_PT)
    for i1, (ax, b1, k1) in enumerate(boxes):                 # label boxes / band texts apart from each other
        for ax2, b2, k2 in boxes[i1 + 1:]:
            if ax2 is ax:
                log(f"{k1} vs {k2}", AC._dist(_text_rect(b1), True, _text_rect(b2)) / k, SIG_GAP_PT)
        if k1 == "band label":                               # no arrow runs through a band text
            for ax2, a, txt in arrows:
                if ax2 is ax:
                    parts, hw = _arrow_parts(a)
                    g = min(AC._dist(P, c, _text_rect(b1)) for P, c in parts) - hw
                    log(f"arrow of '{' '.join(txt.split())[:24]}' vs band label", g / k, SIG_GAP_PT)
    for ax, B, hwb in brs:
        for ax2, b, kind in boxes:
            if ax2 is ax:
                log(f"sig bracket vs {kind}", (AC._dist(B, False, _text_rect(b)) - hwb) / k, SIG_GAP_PT)
        for ax2, a, txt in arrows:
            if ax2 is ax:
                parts, hw = _arrow_parts(a)
                g = min(_pl_pl(P + ([P[0]] if c else []), B) for P, c in parts) - hw - hwb
                log(f"arrow of '{' '.join(txt.split())[:24]}' vs sig bracket", g / k, SIG_GAP_PT)
        gd = 1e9
        for q in AC.marker_outlines(ax):
            gd = min(gd, AC._dist(B, False, list(q)) - hwb)
        for xy, hw in _data_lines_px(ax):
            if len(xy) >= 2:
                gd = min(gd, _pl_pl(B, [np.array(p, float) for p in xy]) - hwb - hw)
        if gd < 1e8:
            log("sig bracket vs the data", gd / k, SIG_DATA_PT)
    return AC.LOG[k0:]


# ================================================================================================ ADDED 12-11 (Part A text pass)
# mean_line_segments(ax, lay, segs)   rule 5 variant: a group's thick mean line drawn only over the given column pairs
#                                     (the day-15 slide joins 'first 2 min' and 'after minute 2' within each day only,
#                                     so the slope of each segment is that day's D2); same style and gid as draw()
def mean_line_segments(ax, lay, segs):
    """redraw each group's thick mean line as the segments (i, j) given (both columns drawn for that group)"""
    out = {}
    for g, sgn in (("Active", -1), ("Passive", 1)):
        for ln in [x for x in ax.lines if x.get_gid() == f"data:meanline:{g}"]:
            ln.remove()
        done = []
        for a, b in segs:
            if (a, g) in lay.means and (b, g) in lay.means:
                ax.plot([a + sgn * OFF, b + sgn * OFF], [lay.means[(a, g)], lay.means[(b, g)]], color=C[g], lw=LW_MEAN,
                        alpha=0.9, zorder=3.2, solid_capstyle="round", gid=f"data:meanline:{g}")
                done.append((a, b))
        out[g] = done
    return out


# ================================================================================================ ADDED 12-11 (fix round 1)
# window_stars_group(ax, x0, x1, group, p, y)   rule 10 in the time-course variant for a change INSIDE one group (its own
#                                               reference day; exact signed-rank of the per-mouse window means): the
#                                               bracket and the mark in the group colour (the minute slides whose title
#                                               names one group's change: A7m, A9m); window_stars is unchanged
def window_stars_group(ax, x0, x1, group, p, y, what=None, pad_x=0.08):
    """a thin bracket in the group colour over the window x0..x1 (data units, inset by pad_x) at height y (data units)
    and the mark of the group's within-group window test above its middle"""
    s = sig_text(p)
    if not s:
        return None
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    ypx = ax.transData.transform((x0, y))[1]
    _bracket(ax, (x0 + pad_x, x1 - pad_x), ypx, C[group], 1.1)
    t = _mark(ax, (x0 + x1) / 2, ypx + 1.0 * k, s, C[group])
    BOXES.append((ax, t, "sig mark"))
    SIGS.append((ax, (x0, x1), s, float(p), what or f"{group} window"))
    return t
