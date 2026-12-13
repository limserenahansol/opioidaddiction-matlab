r"""fig_b11a_equal_access.py - PI deck slide B11a (TI vs morphine drops, one point per mouse) on the Equal Access days.

User 2026-12-13, on the B11a figure (yoked days 6-10): "show me also how it looks like in Equal acess day".
B11a draws the SECONDARY test of the sealed package COMBINED\ASSAY_MORPHINE_20261210 (RULES.md sealed before the
results): the yoked days 6-10. The PRIMARY test of the same package is Equal Access, until now only in the notes.
This draws it with B11a's code and rule (figs_B.b11a, pi_final_v3\code, read only; imported with PI_V4_OUT = this
script's own output folder, so nothing in pi_final_v3 or in the v4 deck is written):
  x = morphine drops per session, mean of days 11, 12, 13 (both groups earn by their own PR)
  y = TI latency (s), mean of days 11-13 (longer = analgesic effect)
  one point per mouse, grey line = one yoke pair, thick line = each group's slope inside the cohort through its mean;
  marks = the registered BH q of each group's r (results_all.csv, phase EA: exact permutation inside each cohort, BH
  over the Equal Access assays TI, HOT, TST, + Straub day 18 in the new cohort).
Every drawn r, n and slope is asserted equal to results_all.csv.
Writes only deck\pi_final_v4\extra_20261213_B11a_equal_access\ (the PNG, its marks, figure text).
Run (after posthoc_guard.py pins):
  <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 fig_b11a_equal_access.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V3C = HERE.parent.parent / "pi_final_v3" / "code"
OUT = HERE.parent / "extra_20261213_B11a_equal_access"
OUT.mkdir(exist_ok=True)
os.environ["PI_V4_OUT"] = str(OUT)                                 # figs_B writes only here
sys.path.insert(0, str(V3C))
import figs_B as B  # noqa: E402

G, S = B.G, B.S
assert B.OUT == OUT and "onedrive" not in str(OUT).lower()
SID, PH = "B11a", "EA"
NAME = "B11a_TI_vs_drops_equal_access.png"


def legend_scatter_own_pr(fig, y=0.997):
    """figs_B.legend_scatter with 'Passive group (own PR)' (days 11-13: both groups earn by their own PR)"""
    for lg in list(fig.legends):
        lg.remove()
    h = []
    for g in ("Active", "Passive"):
        h.append(B.Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc=G.C[g], mec=G.C[g], mew=G.MEW_PREV))
        h.append(B.Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc="white", mec=G.C[g], mew=G.MEW_NEW))
    h.append(B.Line2D([], [], color=G.FAM_C, lw=1.4))
    h.append((B.Line2D([], [], color=G.C["Active"], lw=G.LW_MEAN), B.Line2D([], [], color=G.C["Passive"], lw=G.LW_MEAN)))
    labels = ["Active, previous", "Active, new", "Passive group (own PR), previous", "Passive group (own PR), new",
              "one yoke pair", "group slope (line)"]      # shorter than B11a's (the row must fit with '(own PR)')
    lg = fig.legend(handles=h, labels=labels, loc="upper center", bbox_to_anchor=(0.5, y), ncol=6, fontsize=G.FS["leg"],
                    frameon=False, handletextpad=0.45, columnspacing=0.8, handlelength=1.9,
                    handler_map={tuple: B.HandlerTuple(ndivide=None, pad=0.2)})
    fig.canvas.draw()
    bb = lg.get_window_extent()
    assert bb.x0 >= 4 and bb.x1 <= fig.bbox.width - 4, "legend row wider than the figure"
    return lg


def b11a_ea():
    """figs_B.b11a with phase EA (the figure part only; b11a's notes are not built here)"""
    C = B.csv(B.P_AMC)
    C = C[(C.phase == PH) & (C.assay == "TI") & (C.in_cell.astype(str).str.lower() == "true")].set_index("mouse_key")
    assert C.index.is_unique and len(C) == 22
    assert (C.x_days == "11+12+13").all() and (C.y_days == "11+12+13").all()
    x, y = C.x.astype(float), C.y.astype(float)
    RA = B.csv(B.P_AMR)

    def rrow(g, coh):
        r = RA[(RA.phase == PH) & (RA.assay == "TI") & (RA.group == g) & (RA.cohort_set == coh)]
        assert len(r) == 1, (g, coh)
        return r.iloc[0]

    def centred(g, coh):
        ks = [k for k in S.MICE if k in x.index and S.GROUP[k] == g and (coh == "both" or S.COHORT[k] == coh)]
        xx, yy = np.array([x[k] for k in ks]), np.array([y[k] for k in ks])
        cc = np.array([S.COHORT[k] for k in ks])
        for c in set(cc):
            xx[cc == c] -= xx[cc == c].mean()
            yy[cc == c] -= yy[cc == c].mean()
        return ks, xx, yy

    for g in ("Active", "Passive"):
        for coh in ("prev", "new", "both"):
            ks, xx, yy = centred(g, coh)
            assert abs(float(np.corrcoef(xx, yy)[0, 1]) - float(rrow(g, coh).r)) < 1e-9, (g, coh)
            assert len(ks) == int(rrow(g, coh).n)
    xlo, xhi = float(x.min()), float(x.max())
    fig, axs = G.figure("TI latency (s), Equal Access\ndays 11-13 mean", ylim=(-5.6, 10.4), ybounds=(0, 8),
                        yticks=range(0, 9, 2),
                        xlabel="morphine drops per session, Equal Access\ndays 11-13 (each mouse earned, own PR)")
    legend_scatter_own_pr(fig)
    subs, ends = [], {}
    for ax, pn in zip(axs, G.PANELS):
        ks = [k for k in G.panel_mice(pn) if k in x.index]
        ax.set_xlim(xlo - 2.5, xhi + 5.5)
        ax.spines["bottom"].set_bounds(np.floor(xlo / 5) * 5, np.ceil(xhi / 5) * 5)
        ax.set_xticks(range(int(np.floor(xlo / 5) * 5), int(np.ceil(xhi / 5) * 5) + 1, 5))
        ax.tick_params(axis="x", labelsize=G.FS["tick"], colors=G.INK2)
        nf = 0
        for fam_ in S.FAM_ORDER:
            fm = S.FAM[S.FAM.pair == fam_]
            a = [k for k in fm[fm.group == "Active"].mouse_key if k in ks]
            ps = [k for k in fm[fm.group == "Passive"].mouse_key if k in ks]
            if a and ps:
                nf += 1
                for p_ in ps:
                    ax.plot([x[a[0]], x[p_]], [y[a[0]], y[p_]], color=G.FAM_C, lw=G.LW_FAM, zorder=2.4, gid="data:family")
        for k in ks:
            g, new = S.GROUP[k], S.COHORT[k] == "new"
            ax.plot(x[k], y[k], ls="", marker=G.MK[g], ms=G.MS, mfc="white" if new else G.C[g], mec=G.C[g],
                    mew=G.MEW_NEW if new else G.MEW_PREV, zorder=4.6 if new else 4.4, gid=f"data:mouse:{k}")
        for g in ("Active", "Passive"):
            kg, xx, yy = centred(g, pn)
            b = float(np.polyfit(xx, yy, 1)[0])
            assert abs(b - float(rrow(g, pn).slope_y_per_drop)) < 1e-9, (g, pn, b)
            xm, ym = float(np.mean([x[k] for k in kg])), float(np.mean([y[k] for k in kg]))
            xa, xb = min(x[k] for k in kg) - 1.5, max(x[k] for k in kg) + 1.5
            ax.plot([xa, xb], [ym + b * (xa - xm), ym + b * (xb - xm)], color=G.C[g], lw=G.LW_MEAN, alpha=0.9, zorder=3.4,
                    solid_capstyle="round", gid=f"data:fit:{g}")
            ends[(pn, g)] = (xm, ym, b, max(x[k] for k in kg))
            rw = rrow(g, pn)
            q = float(rw.bh_q)
            B.add_mark(SID, pn, f"r_{g}", f"TI vs drops, {'Active' if g == 'Active' else 'Passive group (own PR)'}",
                       "corr", "Pearson r, exact permutation inside each cohort, BH q", q, {"kind": "rp"}, group=g,
                       p_raw=q, reg={"csv": B.P_AMR, "where": {"phase": PH, "assay": "TI", "group": g, "cohort_set": pn},
                                     "col": "bh_q"}, n=int(rw.n), what="r, morphine drops vs TI")
            yend = ym + b * (xb - xm)
            # the Passive-group mark 1.8 s below its line end (B11a: 1.05): on Equal Access the yoke-pair lines run from
            # the Passive group (16-21 drops) to the Active mice (25-38) right past that line end
            B.mark_at(ax, xb + 0.9, yend + (0.25 if g == "Active" else -1.8), q, color=G.C[g], what=f"{g} r")
        subs.append(f"{len(ks)} mice, {nf} yoke pairs")
    B.custom_titles(axs, subs)
    assert all(float(rrow(g, "both").bh_q) >= 0.05 for g in ("Active", "Passive"))     # the label's claim
    tips = []
    for g in ("Active", "Passive"):                      # on each drawn slope line, 1 drop past its last mouse
        xm, ym, b, xmax = ends[("both", g)]
        xt = xmax + 1.0
        tips.append((xt, ym + b * (xt - xm) - 0.3))
    B.lab_arrows(axs[2], "primary test - Equal Access:\nno detectable relationship\nin either group",
                 ((xlo + xhi) / 2 + 1.5, -2.8), tips, starts=[(t[0], -2.8) for t in tips])
    B.key_fit(fig, G.sig_key(fig, "colour: each group's r (Pearson, inside each cohort), exact permutation, BH q over "
                                  "the Equal Access assays"))
    G.check(fig, SID)
    G.check_sig(fig, SID)
    return B.save(fig, NAME)


if __name__ == "__main__":
    f = b11a_ea()
    pd.DataFrame(B.MARKS).to_csv(OUT / "marks.csv", index=False, encoding="utf-8")
    (OUT / "figure_text.json").write_text(json.dumps(B.FIGTEXT, ensure_ascii=False, indent=1), encoding="utf-8")
    RA = B.csv(B.P_AMR)
    t = RA[(RA.phase == PH) & (RA.assay == "TI")][["group", "cohort_set", "n", "r", "p_perm", "bh_q", "slope_y_per_drop"]]
    t.to_csv(OUT / "results_shown.csv", index=False, encoding="utf-8")
    print(t.round(3).to_string(index=False))
