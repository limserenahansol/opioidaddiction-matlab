r"""fig_b4_explain.py - three plain explanation figures for PI deck slide B4 (reward pupil with licking taken out).

User 2026-12-13, on slide B4: "make this figure to explain much easy for people do not know GLM and lick response etc
so make delaborated more details figures for this figure to 2-3 more figures".

E1  what the reward pupil is: the pupil lined up on every drop (Equal Access traces, both cohorts) and the licks at that
    moment (licks in the first 2 s after a drop, Equal Access and Re-exposure)
E2  the two ways slide B4 takes licking out: PU06 (one line per mouse: pupil change vs lick count; its slope beta is
    subtracted) and the lick GLM (every lick gets its own small pupil bump, the drop keeps what is left; E7 kernels of
    the previous cohort, Equal Access)
E3  the same drops measured three ways (nothing taken out, 0-5 s | PU06, 0-2 s | lick GLM), Equal Access and
    Re-exposure, with each test as in the B4 notes
Every number printed on a figure is read from the source tables and asserted against the numbers of the B4 notes.
The only test that is not in a source package: the yoke-pair sign-flip of licks per drop (E1 right; the pupil package
has no licks test) - computed with fig_grammar.family_sign_flip and marked 'added' in numbers_used.csv.
Sources (read only): COMBINED\ONE_COHORT_EXTRA_20261209\pupil_events, PREV_new_methods\E7_pupil_glm,
BEHAV_items\NEW5\baseline_days3-5_20261207; fig_grammar / stats_A of pi_final_v3\code (read only).
Writes only deck\pi_final_v4\extra_20261213_B4_explain\.
Run (after posthoc_guard.py pins):
  <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 fig_b4_explain.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

HERE = Path(__file__).resolve().parent
PH = HERE.parents[2]                                              # analysis\posthoc\20261201
sys.path.insert(0, str(PH / "deck" / "pi_final_v3" / "code"))
import fig_grammar as G  # noqa: E402  (colours, markers, sizes, marks, yoke-pair sign-flip; read only)
import stats_A as S  # noqa: E402

PE = PH / "COMBINED" / "ONE_COHORT_EXTRA_20261209" / "pupil_events"
E7D = PH / "PREV_new_methods" / "E7_pupil_glm"
N5D = PH / "BEHAV_items" / "NEW5" / "baseline_days3-5_20261207"
OUT = HERE.parent / "extra_20261213_B4_explain"
OUT.mkdir(exist_ok=True)
assert "onedrive" not in str(OUT).lower()

plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 13, "axes.unicode_minus": True,
    "axes.edgecolor": "#8C8C8C", "axes.linewidth": 0.9, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white"})
CA, CP = G.C["Active"], G.C["Passive"]
GREYBAND = "#E6E6E6"
NUM = []                                                          # every number printed: value, source


def fp(p):
    """p with 2 significant digits (the deck rule)"""
    if p < 0.001:
        return f"{p:.1e}"
    d = -int(np.floor(np.log10(p))) + 1
    return f"{p:.{d}f}"


def rec(name, value, text, source, note=""):
    NUM.append(dict(figure=name, value=float(value), printed=text, source=source, note=note))
    return text


def box(ax, x, y, text, ha="center", va="center", fs=None, transform=None):
    return ax.text(x, y, text, ha=ha, va=va, fontsize=fs or G.FS["label"], fontweight="bold", color=G.INK, zorder=9,
                   linespacing=1.15, transform=transform or ax.transAxes,
                   bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=G.HL_EDGE, lw=1.3))


def legend_groups(fig, own_pr=True, y=0.995, extra=()):
    h = [Line2D([], [], ls="", marker="o", ms=8.5, mfc=CA, mec=CA),
         Line2D([], [], ls="", marker="s", ms=8.5, mfc=CP, mec=CP)]
    lab = ["Active", "Passive group (own PR)" if own_pr else "Passive group"]
    for hh, ll in extra:
        h.append(hh)
        lab.append(ll)
    return fig.legend(handles=h, labels=lab, loc="upper center", bbox_to_anchor=(0.5, y), ncol=len(h),
                      fontsize=G.FS["leg"], frameon=False, handletextpad=0.45, columnspacing=1.6)


def tests():
    return pd.read_csv(PE / "tests.csv").set_index("test_id")


def mpv(measure, phase):
    v = pd.read_csv(PE / "mouse_phase_values.csv")
    v = v[(v.measure == measure) & (v.phase == phase)].set_index("mouse_key").value.astype(float)
    assert v.index.is_unique and len(v) >= 19, (measure, phase, len(v))
    return v


# ================================================================================================ E1
def e1():
    name = "E1_reward_pupil_and_licks.png"
    T = tests()
    TR = pd.read_csv(PE / "mouse_phase_traces.csv")
    d = TR[(TR.event == "drop") & (TR.phase == "Equal Access")].reset_index(drop=True)
    cols = [c for c in d.columns if c[:1] == "t" and c[1:2] in "+-"]
    t = np.array([float(c[1:]) for c in cols])
    o = np.argsort(t)
    v, t = d[cols].to_numpy(float)[:, o], t[o]
    keep = np.isfinite(v).all(0)
    v, t = v[:, keep], t[keep]
    assert len(d) == 20 and abs(t[1] - t[0] - 0.1) < 1e-9 and t.min() == -5 and t.max() == 10
    v = v - v[:, (t >= -2) & (t < 0)].mean(1, keepdims=True)    # each mouse: the 2 s before the drop = 0

    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    gs = fig.add_gridspec(1, 2, left=0.065, right=0.985, top=0.83, bottom=0.25, wspace=0.28, width_ratios=[1.65, 1])
    ax, bx = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    legend_groups(fig, extra=[(Line2D([], [], color="0.5", lw=6, alpha=0.35), "± 1 SEM over mice")])
    sel = (t >= -2) & (t <= 8)
    ax.axvspan(-2, 0, color=GREYBAND, zorder=0.2, lw=0)
    ax.axvspan(0, 2, color=G.HL, alpha=0.45, zorder=0.3, lw=0)
    ax.axvline(0, color=G.INK2, lw=1.0, ls=(0, (4, 3)), zorder=0.5)
    ax.axhline(0, color="#BDBDBD", lw=0.9, zorder=0.4)
    for g, c in (("Active", CA), ("Passive", CP)):
        x = v[(d.group == g).to_numpy()]
        m, se = x.mean(0), x.std(0, ddof=1) / np.sqrt(len(x))
        ax.fill_between(t[sel], (m - se)[sel], (m + se)[sel], color=c, alpha=0.18, lw=0, zorder=2)
        ax.plot(t[sel], m[sel], color=c, lw=2.6, zorder=3)
        rec(name, len(x), str(len(x)), "mouse_phase_traces.csv event drop, Equal Access", f"{g} mice")
    ax.set_xlim(-2.2, 8.2)
    ax.set_ylim(-1.6, 6.2)
    ax.set_xticks(range(-2, 9, 1))
    ax.set_xlabel("time from the drop (s)", fontsize=G.FS["xlab"])
    ax.set_ylabel("pupil change (% points,\n2 s before the drop = 0)", fontsize=G.FS["ylab"])
    ax.tick_params(labelsize=G.FS["tick"], colors=G.INK2)
    ax.set_title("Equal Access: the pupil lined up on every drop (20 mice)", fontsize=G.FS["title"], fontweight="bold",
                 color=G.INK, pad=10)
    ax.text(-1.0, -1.35, "before\nthe drop", ha="center", va="bottom", fontsize=G.FS["band"], color=G.INK2,
            fontweight="bold")
    ax.text(1.0, -1.35, "first 2 s\n(PU06)", ha="center", va="bottom", fontsize=G.FS["band"], color="#8A6100",
            fontweight="bold")
    yb = 5.55                                                     # the 0-5 s bracket of the plain measure
    ax.plot([0, 0, 5, 5], [yb - 0.18, yb, yb, yb - 0.18], color=G.INK, lw=1.3, zorder=6)
    ax.text(2.5, yb + 0.08, "0-5 s (the plain measure)", ha="center", va="bottom", fontsize=G.FS["band"],
            color=G.INK, fontweight="bold")
    r2, r5 = T.loc["b_raw_fam_Equal Access"], T.loc["c_drop_fam_Equal Access"]
    assert fp(r2.signflip_p) == "0.031" and fp(r5.signflip_p) == "0.28" and round(r2.effect, 2) == -1.41
    nlow2 = int(r2.n_families - r2.k_pos)
    t2 = rec(name, r2.signflip_p, fp(r2.signflip_p), "pupil_events tests.csv b_raw_fam_Equal Access")
    t5 = rec(name, r5.signflip_p, fp(r5.signflip_p), "pupil_events tests.csv c_drop_fam_Equal Access")
    rec(name, nlow2, f"{nlow2} of {int(r2.n_families)}", "b_raw_fam_Equal Access n_families - k_pos")
    box(ax, 0.985, 0.46, f"nothing taken out yet:\n0-2 s: Active rose less\n({nlow2} of {int(r2.n_families)} yoke pairs, "
                         f"p {t2})\n0-5 s: no detectable difference\n(p {t5})", ha="right")
    # ---- right: licks in the first 2 s after a drop
    phases = ["Equal Access", "Re-exposure"]
    vals = [mpv("b_licks", ph) for ph in phases]
    lay = G.draw(bx, "both", ["Equal\nAccess", "Re-ex-\nposure"], vals, phases)
    bx.set_ylim(0, 11.5)
    bx.set_yticks(range(0, 11, 2))
    bx.spines["left"].set_bounds(0, 10)
    bx.set_ylabel("licks in the first 2 s\nafter a drop (per mouse)", fontsize=G.FS["ylab"])
    bx.tick_params(axis="y", labelsize=G.FS["tick"], colors=G.INK2)
    bx.set_title("...and the mouse licks at that moment", fontsize=G.FS["title"], fontweight="bold", color=G.INK, pad=10)
    pl = {}
    for i, ph in enumerate(phases):
        p, n, fl = G.family_sign_flip(vals[i], "both")
        pl[ph] = rec(name, p, fp(p), f"added: yoke-pair exact sign-flip (fig_grammar.family_sign_flip) of b_licks, {ph}",
                     f"n yoke pairs {n}; not a test of the pupil package")
        G.stars(bx, lay, i, p, y=10.35, what="licks per drop, Active vs Passive group")
    assert all(float(v_) >= 0.05 for v_ in pl.values())          # the text below says: no detectable group difference
    med = {(ph, g): float(vals[i][[k for k in vals[i].index if S.GROUP[k] == g]].median())
           for i, ph in enumerate(phases) for g in ("Active", "Passive")}
    ma, mp = (rec(name, med[("Equal Access", g)], f"{med[('Equal Access', g)]:.1f}",
                  "mouse_phase_values b_licks, Equal Access, group median") for g in ("Active", "Passive"))
    fig.text(0.5, 0.075, f"Right after a drop both groups lick (Equal Access median {ma} and {mp} licks in 2 s; "
                         f"no detectable group difference, p {pl['Equal Access']}).", ha="center", va="bottom",
             fontsize=G.FS["label"], color=G.INK)
    fig.text(0.5, 0.018, "Licking itself can enlarge the pupil, so the rise after a drop mixes 'reward' and 'licking': "
                         "next, two ways to take licking out.", ha="center", va="bottom",
             fontsize=G.FS["label"], fontweight="bold", color=G.INK)
    fig.savefig(OUT / name, dpi=G.DPI)
    plt.close(fig)
    return name


# ================================================================================================ E2
def kernels_ea():
    """E7 kernels of the previous cohort, Equal Access sessions (days 11-13): per mouse mean over its sessions, then
    per group mean over mice; A = drop kernel of the drop-only model, Br = drop kernel with every lick in the model,
    Bl = one lick's kernel (E7 explore_prev.py: ker[(day, mouse)] = A, Br, Bl, adj, naive)"""
    K = np.load(E7D / "E7_kernels.npz", allow_pickle=True)
    P7 = pd.read_csv(E7D / "E7_per_mouse_phase.csv")
    grp = {m.replace(" ", "_"): g for m, g in zip(P7.mouse, P7.group)}
    out = {}
    for g in ("Active", "Passive"):
        per = {nm: [] for nm in ("A", "Br", "Bl")}
        mice = sorted({k.split("_", 1)[1].rsplit("_", 1)[0] for k in K.files if k.startswith("d1")})
        for m in mice:
            if grp.get(m) != g:
                continue
            ks = {nm: [K[f"d{d}_{m}_{nm}"] for d in (11, 12, 13) if f"d{d}_{m}_{nm}" in K.files] for nm in per}
            for nm in per:
                arr = [a for a in ks[nm] if np.isfinite(a).all()]
                if arr:
                    per[nm].append(np.mean(arr, 0))
        out[g] = {nm: np.array(per[nm]) for nm in per}
    return K["lag_reward_s"], K["lag_lick_s"], out


def e2():
    name = "E2_two_ways_to_take_licking_out.png"
    EV = pd.read_csv(PE / "events_pu06.csv")
    B = pd.read_csv(PE / "lick_beta.csv").set_index("mouse_key")
    bmed, bmin, bmax = B.beta_pct_per_lick.median(), B.beta_pct_per_lick.min(), B.beta_pct_per_lick.max()
    assert (f"{bmed:.2f}", f"{bmin:.2f}", f"{bmax:.2f}") == ("-0.10", "-0.39", "0.18")
    cand = B[B.n_events >= 300]
    ex = (cand.beta_pct_per_lick - bmed).abs().idxmin()           # the example mouse: beta nearest the median
    e = EV[(EV.mouse_key == ex) & EV.valid & (EV.task == "PR")].dropna(subset=["resp_0_2", "licks_0_2"])
    assert len(e) == int(B.loc[ex, "n_events"]), (ex, len(e), B.loc[ex, "n_events"])
    T = tests()
    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    gs = fig.add_gridspec(2, 4, left=0.06, right=0.985, top=0.72, bottom=0.20, wspace=0.45, hspace=0.95,
                          width_ratios=[1.35, 0.42, 1, 1])
    ax = fig.add_subplot(gs[:, 0])
    sx = fig.add_subplot(gs[:, 1])
    k1, k2, k3 = fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[0, 3]), fig.add_subplot(gs[1, 2:])
    legend_groups(fig, extra=[(Line2D([], [], color="0.3", lw=2.4, ls=(0, (4, 2))), "licks left out of the model"),
                              (Line2D([], [], color="0.3", lw=2.4), "every lick in the model")])
    for x_, s_ in ((0.255, "PU06: one line per mouse\n(pupil change vs number of licks)"),
                   (0.775, "lick GLM: every lick gets its own small bump\n(previous cohort, Equal Access)")):
        fig.text(x_, 0.865, s_, ha="center", va="center", fontsize=G.FS["title"] - 1, fontweight="bold", color=G.INK,
                 linespacing=1.15)
    # ---- PU06: one mouse, one line
    gcol = CA if S.GROUP[ex] == "Active" else CP
    rng = np.random.default_rng(0)                                # small fixed jitter so stacked counts can be seen
    ax.scatter(e.licks_0_2 + rng.uniform(-0.18, 0.18, len(e)), e.resp_0_2, s=10, color=gcol, alpha=0.25, lw=0, zorder=2)
    b = float(B.loc[ex, "beta_pct_per_lick"])
    xm, ym = float(e.licks_0_2.mean()), float(e.resp_0_2.mean())
    xs = np.array([0, float(e.licks_0_2.max())])
    ax.plot(xs, ym + b * (xs - xm), color=G.INK, lw=2.6, zorder=4)
    ax.axhline(0, color="#BDBDBD", lw=0.9, zorder=1)
    lo, hi = np.nanpercentile(e.resp_0_2, [1, 99])
    ax.set_ylim(lo - 1, hi + 1)
    ax.set_xlabel("licks in the first 2 s after the drop", fontsize=G.FS["xlab"])
    ax.set_ylabel("pupil change 0-2 s (% points)", fontsize=G.FS["ylab"])
    ax.tick_params(labelsize=G.FS["tick"], colors=G.INK2)
    grp = "Active" if S.GROUP[ex] == "Active" else "Passive group"
    ax.set_title(f"example: one {grp} mouse ({len(e)} drops)\nslope of its line = {b:.2f} % points per lick",
                 fontsize=G.FS["sub"], fontweight="bold", color=G.INK, pad=8, linespacing=1.15)
    rec(name, len(e), str(len(e)), "events_pu06.csv valid PR drops of the example mouse", ex)
    rec(name, b, f"{b:.2f}", "lick_beta.csv beta of the example mouse", ex)
    # ---- all 20 slopes
    for k, r in B.iterrows():
        c = CA if r.group == "Active" else CP
        new = r.cohort == "new"
        xj = (0.12 if r.group == "Active" else -0.12) + 0.02 * ((hash(k) % 7) - 3)
        sx.plot(xj, r.beta_pct_per_lick, ls="", marker="o" if r.group == "Active" else "s", ms=7.5,
                mfc="white" if new else c, mec=c, mew=1.6 if new else 1.0, zorder=3)
    sx.axhline(0, color=G.INK2, lw=1.0, ls=(0, (4, 3)))
    sx.plot([-0.3, 0.3], [bmed, bmed], color=G.INK, lw=3.0, zorder=4)
    sx.set_xlim(-0.45, 0.45)
    sx.set_xticks([])
    sx.spines["bottom"].set_visible(False)
    sx.set_ylim(-0.6, 0.6)
    sx.tick_params(labelsize=G.FS["tick"], colors=G.INK2)
    sx.set_title("slope, all\n20 mice", fontsize=G.FS["sub"], fontweight="bold", color=G.INK, pad=8)
    sx.set_ylabel("% points per lick", fontsize=G.FS["ylab"] - 1)
    rec(name, bmed, f"{bmed:.2f}", "lick_beta.csv median beta")
    ra, rr = T.loc["b_raw_fam_Equal Access"], T.loc["b_adj_fam_Equal Access"]
    assert (round(ra.effect, 2), round(rr.effect, 2)) == (-1.41, -1.49)
    rec(name, ra.effect, f"{ra.effect:.2f}", "tests.csv b_raw_fam_Equal Access effect")
    rec(name, rr.effect, f"{rr.effect:.2f}", "tests.csv b_adj_fam_Equal Access effect")
    sx.text(0.0, -0.585, f"median {bmed:.2f}", ha="center", va="bottom", fontsize=G.FS["band"], color=G.INK,
            fontweight="bold")
    # ---- lick GLM kernels (previous cohort, Equal Access)
    lr, ll, KER = kernels_ea()
    for kx, g, ttl in ((k1, "Active", "Active"), (k2, "Passive", "Passive group\n(own PR)")):
        c = CA if g == "Active" else CP
        kx.axvspan(0.5, 2.5, color=G.HL, alpha=0.45, lw=0, zorder=0.2)
        kx.axhline(0, color="#BDBDBD", lw=0.9)
        kx.axvline(0, color=G.INK2, lw=1.0, ls=(0, (4, 3)))
        for nm, ls in (("A", (0, (4, 2))), ("Br", "-")):
            kx.plot(lr, KER[g][nm].mean(0), color=c, lw=2.4, ls=ls, zorder=3)
        kx.set_xlim(-2.1, 6.1)
        kx.set_ylim(-1.0, 2.6)
        kx.set_xticks([-2, 0, 2, 4, 6])
        kx.tick_params(labelsize=G.FS["tick"] - 1, colors=G.INK2)
        kx.set_title(f"bump after a drop\n{ttl.replace(chr(10), ' ')}, {len(KER[g]['A'])} mice", fontsize=10.5,
                     fontweight="bold", color=G.INK, pad=6, linespacing=1.15)
        kx.set_xlabel("s from the drop", fontsize=G.FS["xlab"] - 1)
        rec(name, len(KER[g]["A"]), str(len(KER[g]["A"])), "E7_kernels.npz Equal Access sessions", f"{g} mice")
    k1.set_ylabel("% of session\nmedian", fontsize=G.FS["ylab"] - 1)
    for g in ("Active", "Passive"):
        c = CA if g == "Active" else CP
        k3.plot(ll, KER[g]["Bl"].mean(0), color=c, lw=2.4, zorder=3)
    k3.axhline(0, color="#BDBDBD", lw=0.9)
    k3.axvline(0, color=G.INK2, lw=1.0, ls=(0, (4, 3)))
    k3.set_xlim(-1.05, 3.15)
    k3.tick_params(labelsize=G.FS["tick"] - 1, colors=G.INK2)
    k3.set_xlabel("s from one lick", fontsize=G.FS["xlab"] - 1)
    k3.set_ylabel("% of session\nmedian", fontsize=G.FS["ylab"] - 1)
    k3.set_title("the small bump after ONE lick (fitted together)", fontsize=G.FS["sub"] - 1,
                 fontweight="bold", color=G.INK, pad=6)
    # the Passive group's 'every lick in' curve sits above 0 before the drop: the pre-drop gap of E3 panel 3
    k2.annotate("already higher\nbefore the drop", xy=(-1.0, 0.72), xytext=(-1.9, -0.45), ha="left", va="center",
                fontsize=G.FS["band"], fontweight="bold", color=G.INK,
                arrowprops=dict(arrowstyle="-|>", lw=1.6, color=G.HL_EDGE, shrinkA=2, shrinkB=2, mutation_scale=11))
    fig.text(0.255, 0.075, "PU06 subtracts slope x licks from every drop; most slopes are near 0,", ha="center",
             va="bottom", fontsize=G.FS["label"] - 1, color=G.INK)
    fig.text(0.255, 0.025, f"so the Equal Access gap moves little (Active - Passive group {ra.effect:.2f} -> "
                           f"{rr.effect:.2f} % points).", ha="center", va="bottom", fontsize=G.FS["label"] - 1, color=G.INK)
    fig.text(0.775, 0.075, "Solid = what is left for the drop once every lick has its own bump:", ha="center",
             va="bottom", fontsize=G.FS["label"] - 1, color=G.INK)
    fig.text(0.775, 0.025, "much smaller than dashed (licks left out of the model).", ha="center", va="bottom",
             fontsize=G.FS["label"] - 1, color=G.INK)
    fig.savefig(OUT / name, dpi=G.DPI)
    plt.close(fig)
    return name


# ================================================================================================ E1b
def e1b():
    """E1b (user 2026-12-13: 'need to explain lick GLM for the public as well'): the lick GLM in plain words, an
    ILLUSTRATION with made-up event times and made-up bump shapes (no data, no numbers): every drop adds one bump,
    every lick a small bump, the bumps add up to the pupil the model rebuilds; the computer picks the two shapes that
    best rebuild the measured pupil of the whole session"""
    name = "E1b_lick_glm_in_plain_words.png"
    t = np.arange(0, 20.0001, 0.02)

    def bump(t0, a, tau):                                         # alpha-shaped bump: 0 before t0, peak a at t0 + tau
        x = np.clip(t - t0, 0, None) / tau
        return a * x * np.exp(1 - x)

    drops = [2.0, 12.5]
    licks = [d + 0.3 + 0.2 * i for d in drops for i in range(8)] + [7.2 + 0.2 * i for i in range(6)]
    dpart = sum(bump(d, 1.0, 1.6) for d in drops)
    lparts = [bump(x, 0.16, 1.0) for x in licks]
    lpart = sum(lparts)
    COLD, COLL = "#B8860B", "#7F7F7F"
    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    gs = fig.add_gridspec(4, 2, left=0.215, right=0.985, top=0.86, bottom=0.12, hspace=0.55, wspace=0.08,
                          width_ratios=[1.55, 1], height_ratios=[0.55, 1, 1, 1.25])
    axs = [fig.add_subplot(gs[i, 0]) for i in range(4)]
    tx = fig.add_subplot(gs[:, 1])
    tx.axis("off")
    fig.text(0.40, 0.955, "the lick GLM in plain words (illustration: made-up times and shapes)", ha="center",
             va="center", fontsize=G.FS["title"] - 0.5, fontweight="bold", color=G.INK)
    ev = axs[0]
    for d in drops:
        ev.plot([d, d], [0, 1.0], color=COLD, lw=3.0, solid_capstyle="butt")
    for x in licks:
        ev.plot([x, x], [0, 0.45], color=COLL, lw=1.6, solid_capstyle="butt")
    ev.set_ylim(0, 1.15)
    ev.set_ylabel("the times of\ndrops and licks", rotation=0, ha="right", va="center", fontsize=G.FS["band"],
                  fontweight="bold", color=G.INK, labelpad=8, linespacing=1.1)
    ev.text(drops[0] + 0.15, 1.0, "drop", ha="left", va="top", fontsize=G.FS["band"], fontweight="bold", color=COLD)
    ev.text(7.7, 0.6, "licks without a drop", ha="center", va="bottom", fontsize=G.FS["band"], color=COLL,
            fontweight="bold")
    rows = [(axs[1], "① every drop adds\none bump", [dpart], COLD, 2.6, 1.45),
            (axs[2], "② every lick adds a small\nbump; many licks add up", lparts + [lpart], COLL, 2.6, 1.45),
            (axs[3], "③ added together = the\npupil the model rebuilds", [dpart + lpart], G.INK, 2.8, 2.6)]
    for ax, lab, curves, col, lw, top in rows:
        for j, c in enumerate(curves):
            last = j == len(curves) - 1
            ax.plot(t, c, color=col, lw=lw if last else 0.8, alpha=1.0 if last else 0.55, zorder=3 if last else 2)
        ax.set_ylim(-0.05, top)
        ax.set_ylabel(lab, rotation=0, ha="right", va="center", fontsize=G.FS["band"], fontweight="bold", color=G.INK,
                      labelpad=8, linespacing=1.1)
    axs[3].plot(t, dpart, color=COLD, lw=1.4, ls=(0, (4, 2)), zorder=2)
    axs[3].text(5.6, 2.55, "dashed = the drop's own part", ha="left", va="top", fontsize=G.FS["band"], color=COLD,
                fontweight="bold")
    for ax in axs:
        ax.set_xlim(0, 20)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        for d in drops:
            ax.axvline(d, color=COLD, lw=0.8, ls=(0, (2, 3)), alpha=0.6, zorder=1)
        if ax is not axs[3]:
            ax.set_xticks([])
            ax.spines["bottom"].set_visible(False)
    axs[3].set_xticks(range(0, 21, 5))
    axs[3].tick_params(labelsize=G.FS["tick"], colors=G.INK2)
    axs[3].set_xlabel("time (s)", fontsize=G.FS["xlab"])
    steps = ("How the computer uses it:\n\n"
             "1  mark the time of every drop\n    and every lick\n\n"
             "2  find the two bump shapes\n    (one drop, one lick) that best\n    rebuild the measured pupil of\n"
             "    the whole session\n\n"
             "3  keep the drop's bump = the\n    drop's own response, with\n    licking already counted\n\n"
             "Hard part: licks come right\nafter drops, so the two are\nhard to tell apart.")
    tx.text(0.02, 0.5, steps, ha="left", va="center", fontsize=G.FS["label"], color=G.INK, linespacing=1.18,
            transform=tx.transAxes, bbox=dict(boxstyle="round,pad=0.6", fc="white", ec=G.HL_EDGE, lw=1.3))
    rec(name, 0, "-", "illustration: made-up event times and bump shapes", "no data, no numbers")
    fig.savefig(OUT / name, dpi=G.DPI)
    plt.close(fig)
    return name


# ================================================================================================ E3
def mw(a, b):
    return float(mannwhitneyu(a, b, alternative="two-sided", method="exact").pvalue)


def e3():
    name = "E3_three_ways_three_answers.png"
    T = tests()
    phases = ["Equal Access", "Re-exposure"]
    cats = ["Equal Access", "Re-exposure"]
    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    gs = fig.add_gridspec(1, 3, left=0.065, right=0.985, top=0.76, bottom=0.40, wspace=0.42)
    axs = [fig.add_subplot(gs[0, i]) for i in range(3)]
    h = [Line2D([], [], ls="", marker="o", ms=8.5, mfc=CA, mec=CA), Line2D([], [], ls="", marker="o", ms=8.5, mfc="white",
                                                                            mec=CA, mew=1.6),
         Line2D([], [], ls="", marker="s", ms=8.5, mfc=CP, mec=CP), Line2D([], [], ls="", marker="s", ms=8.5, mfc="white",
                                                                            mec=CP, mew=1.6),
         Line2D([], [], color=G.FAM_C, lw=1.4)]
    fig.legend(handles=h, labels=["Active, previous", "Active, new", "Passive group (own PR), previous",
                                  "Passive group (own PR), new", "one yoke pair"], loc="upper center",
               bbox_to_anchor=(0.5, 0.995), ncol=5, fontsize=G.FS["leg"], frameon=False, handletextpad=0.45,
               columnspacing=1.2)
    answers = []
    # ---- 1 and 2: the pupil package (both cohorts, yoke-pair sign-flip)
    for ax, meas, tid, ttl, ylab, yl in (
            (axs[0], "c_drop", "c_drop_fam", "1  nothing taken out\n(0-5 s after the drop)", "% points", (-4, 9)),
            (axs[1], "b_adj", "b_adj_fam", "2  PU06: lick count taken out\n(0-2 s after the drop)", "% points", (-4, 9))):
        vals = [mpv(meas, ph) for ph in phases]
        lay = G.draw(ax, "both", cats, vals, phases)
        ax.set_ylim(*yl)
        ax.spines["left"].set_bounds(yl[0], yl[1] - 2)
        ax.set_yticks(range(yl[0], yl[1] - 1, 2))
        ax.axhline(0, color="#BDBDBD", lw=0.9, zorder=0.5)
        ax.set_ylabel(ylab, fontsize=G.FS["ylab"])
        ax.tick_params(axis="y", labelsize=G.FS["tick"], colors=G.INK2)
        ax.set_title(ttl, fontsize=G.FS["title"] - 1, fontweight="bold", color=G.INK, pad=8)
        res = []
        for i, ph in enumerate(phases):
            r = T.loc[f"{tid}_{ph}"]
            p, n, fl = G.family_sign_flip(vals[i], "both")
            assert abs(p - float(r.signflip_p)) < 1e-12 and n == int(r.n_families), (tid, ph, p, r.signflip_p)
            rec(name, p, fp(p), f"pupil_events tests.csv {tid}_{ph} signflip_p")
            G.stars(ax, lay, i, p, y=yl[1] - 1.55, what="Active vs Passive group")
            res.append((ph, p, int(r.n_families - r.k_pos), int(r.n_families)))
        answers.append(res)
    assert all(p >= 0.05 for _, p, _, _ in answers[0]) and all(p < 0.05 for _, p, _, _ in answers[1])
    # ---- 3: the lick GLM (previous E7, new NEW5), exact Mann-Whitney per cohort
    P7 = pd.read_csv(E7D / "E7_per_mouse_phase.csv")
    P7 = P7[P7.version == "all usable sessions"].assign(mouse_key=lambda z: z.mouse.str.replace(" ", "_"))
    N5 = pd.read_csv(N5D / "NEW5_mouse_phase_versions.csv")
    N5 = N5[N5.version.str.startswith("A")].assign(mouse_key=lambda z: z.mouse.str.replace(r"^(\d{4})[mf]_", r"\1_",
                                                                                            regex=True))
    ax = axs[2]
    vals, info = [], {}
    for ph in phases:
        a = P7[P7.phase == ph].set_index("mouse_key").reward_peak_lick_adjusted.astype(float)
        bnew = N5[N5.part == ph].set_index("mouse_key").glm_lick_adjusted.astype(float)
        assert set(a.index) <= set(S.MICE) and set(bnew.index) <= set(S.MICE), (set(a.index) | set(bnew.index)) - set(S.MICE)
        vals.append(pd.concat([a, bnew]))
        for coh, s in (("prev", a), ("new", bnew)):
            A_ = s[[k for k in s.index if S.GROUP[k] == "Active"]]
            P_ = s[[k for k in s.index if S.GROUP[k] == "Passive"]]
            info[(ph, coh)] = (float(A_.median()), float(P_.median()), mw(A_, P_), len(A_), len(P_))
    lay = G.draw(ax, "both", cats, vals, phases)
    ax.set_ylim(-3, 10.4)
    ax.spines["left"].set_bounds(-2, 7)
    ax.set_yticks(range(-2, 8, 2))
    ax.axhline(0, color="#BDBDBD", lw=0.9, zorder=0.5)
    ax.set_ylabel("% of session median", fontsize=G.FS["ylab"])
    ax.tick_params(axis="y", labelsize=G.FS["tick"], colors=G.INK2)
    ax.set_title("3  lick GLM: every lick taken out\n(the drop's own bump)", fontsize=G.FS["title"] - 1,
                 fontweight="bold", color=G.INK, pad=8)
    want = {("Equal Access", "prev"): ("-0.046", "0.58", "0.020"), ("Re-exposure", "prev"): ("-0.049", "1.1", "0.23"),
            ("Equal Access", "new"): ("2.1", "1.6", "0.40"), ("Re-exposure", "new"): ("0.24", "2.8", "0.70")}
    for k, (ma, mp, pw) in want.items():
        got = info[k]
        assert (f"{got[0]:.2g}" if abs(got[0]) < 1 else f"{got[0]:.1f}") in (ma, f"{float(ma):.2g}"), (k, got)
        assert fp(got[2]) == pw, (k, got[2], pw)
        rec(name, got[2], fp(got[2]), f"exact Mann-Whitney recomputed = B4 notes ({'E7' if k[1] == 'prev' else 'NEW5'})",
            f"{k[0]} {k[1]}: median A {got[0]:.3g} vs P {got[1]:.3g}, n {got[3]} v {got[4]}")
    for i, ph in enumerate(phases):
        pp, pn = info[(ph, "prev")][2], info[(ph, "new")][2]
        ax.text(i, 7.75, f"previous p {fp(pp)} {G.sig_text(pp)}\nnew p {fp(pn)} {G.sig_text(pn)}", ha="center",
                va="bottom", fontsize=G.FS["band"], color=G.INK, linespacing=1.1)
    a7 = P7[P7.phase == "Equal Access"].set_index("mouse_key")
    pre = a7.reward_pre_lick_adjusted.astype(float)
    rem = a7.reward_peak_lick_adjusted.astype(float) - pre
    gA = [k for k in a7.index if S.GROUP[k] == "Active"]
    gP = [k for k in a7.index if S.GROUP[k] == "Passive"]
    p_pre, p_rem = mw(pre[gA], pre[gP]), mw(rem[gA], rem[gP])
    assert fp(p_pre) == "0.020" and fp(p_rem) == "0.95", (p_pre, p_rem)
    rec(name, p_pre, fp(p_pre), "E7 per mouse reward_pre_lick_adjusted, Equal Access, exact Mann-Whitney (= B4 notes)")
    rec(name, p_rem, fp(p_rem), "E7 per mouse peak - pre (lick-adjusted), Equal Access, exact Mann-Whitney (= B4 notes)")
    # ---- the plain answer under each panel
    (e1_, p1, _, _), (r1_, p1r, _, _) = answers[0]
    (e2_, p2, l2, n2), (r2_, p2r, l2r, n2r) = answers[1]
    txt = [f"no detectable difference\n(Equal Access p {fp(p1)},\nRe-exposure p {fp(p1r)})",
           f"Active smaller:\nEqual Access {l2} of {n2} yoke pairs (p {fp(p2)}),\nRe-exposure {l2r} of {n2r} (p {fp(p2r)})",
           f"previous: Equal Access gap was\nthere BEFORE the drop (p {fp(p_pre)};\nremoved: p {fp(p_rem)}); "
           f"Re-exposure gone;\nnew (3 v 3): no detectable difference"]
    for ax, s in zip(axs, txt):
        box(ax, 0.5, -0.17, s, va="top", fs=G.FS["label"] - 1)
    fig.text(0.5, 0.062, "One set of drops, three ways of taking licking out, different answers:", ha="center", va="bottom",
             fontsize=G.FS["label"], fontweight="bold", color="#B03A2E")
    fig.text(0.5, 0.012, "the reward-pupil group difference is weak and depends on the method, so the main slides use 1 "
                         "(nothing taken out).", ha="center", va="bottom", fontsize=G.FS["label"], fontweight="bold",
             color="#B03A2E")
    fig.savefig(OUT / name, dpi=G.DPI)
    plt.close(fig)
    return name


if __name__ == "__main__":
    made = [e1(), e1b(), e2(), e3()]
    pd.DataFrame(NUM).to_csv(OUT / "numbers_used.csv", index=False, encoding="utf-8")
    print("figures:", made)
    print(pd.DataFrame(NUM)[["figure", "printed", "source"]].to_string(index=False))
