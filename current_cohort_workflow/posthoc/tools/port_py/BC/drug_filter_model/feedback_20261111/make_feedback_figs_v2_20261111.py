# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\make_feedback_figs_v2_20261111.py sha256=86408e358a975713a1bdf64f440b3526b4ced65fc34dc6d65dc75f5ff571d542 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - inputs: the C JSONs in PYC; figures to PYC\figs
#   - fig_people_vs_mice (cartoon): 'same second' -> 'same times from session start' (not true for this cohort; user rule)
#   - fig_effort_2d: typed counts (Active 6 / 6, Passive 7 / 7) -> counted; limits widened only if a mouse is outside
#   - fig_across_days panel C: y limits 5-45 widened only if a mouse is outside
#   - fig_stop_profile: y limit 5 stops / 100 licks widened only if a mean + SEM is above it (Passive morphine middle third = 6.0 in this cohort)
#   - __main__: a figure whose input JSON does not exist yet (waiting step) is skipped with a WAITING line; exit code 3 if any was skipped (else 0), so the other figures are still made
#   - kept: everything else (labels keep the old wording: 'water' = natural reward, 'Post' = Equal Access)
"""make_feedback_figs_v2_20261111.py (2026-11-11) - EASY v2 figures for the lab-feedback answer slides (v1 figures kept).
  figs/fig_v2_people_vs_mice.png  - cartoon: in people the motive comes with the person; in mice we assign the roles
  figs/fig_v2_effort_2d.png       - raw breakpoints in 2-D with plain-language axes and shaded halves
  figs/fig_v2_two_clocks.png      - cartoon of one session: slow drug build-up vs fast push after each drink
  figs/fig_v2_stop_profile.png    - stops per 100 licks by third of the session and by third of the drinks, water vs morphine
  figs/fig_v2_across_days.png     - fast push at Post vs re-exposure (odds, 0-60 s) + slow effort across phases
Data: breakpoint_2d_20261111.json, stop_profile_20261111.json, drug_filter_by_phase_20261111.json (all written today).
Cartoons are drawn in inch coordinates (equal aspect) so circles stay round.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # PORT 2026-12-01: drug_filter_model (newcohort_paths.py)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
FIG = npth.FIGS_C  # PORT 2026-12-01: was HERE / "figs" -> PYC\figs
FIG.mkdir(exist_ok=True)
ACT, PAS, INK, MUT, TEAL, MOR, WAT = "#D62728", "#1F77B4", "#222222", "#6E6E6E", "#00796B", "#B3266B", "#5B7FA6"
ACT_L, PAS_L = "#F2A0A0", "#9EC5E8"
plt.rcParams.update({"font.family": "Arial", "font.size": 14, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 15, "axes.titleweight": "bold", "axes.labelsize": 14, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "legend.fontsize": 13, "axes.edgecolor": "#444444"})


def J(name):
    return json.loads((npth.OUT_C / name).read_text(encoding="utf-8"))  # PORT 2026-12-01: was HERE / name


def save(fig, name):
    p = FIG / name
    fig.savefig(p, dpi=220, facecolor="white")
    plt.close(fig)
    print("saved", p)


def arrow(ax, a, b, col=INK, lw=2.0, ms=18):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=ms, color=col, lw=lw, shrinkA=0, shrinkB=0))


def box(ax, x, y, w, h, text, fc, ec, col=INK, fs=15, bold=True):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.10", fc=fc, ec=ec, lw=2))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=col, fontweight="bold" if bold else "normal")


def person(ax, x, y, col="#7A7A7A"):
    """head + body, about 0.75 in tall, centred at (x, y)"""
    ax.add_patch(Circle((x, y + 0.27), 0.12, color=col))
    ax.add_patch(FancyBboxPatch((x - 0.17, y - 0.38), 0.34, 0.50, boxstyle="round,pad=0,rounding_size=0.12", color=col))


def mouse(ax, x, y, col, facing=1):
    """simple side-view mouse, ~1.1 in long, facing +1 (right) or -1 (left)"""
    ax.add_patch(Ellipse((x, y), 0.80, 0.42, color=col))
    hx = x + facing * 0.45
    ax.add_patch(Ellipse((hx, y + 0.04), 0.34, 0.28, color=col))
    ax.add_patch(Circle((hx - facing * 0.06, y + 0.22), 0.09, color=col))
    ax.add_patch(Circle((hx + facing * 0.05, y + 0.08), 0.03, color="white"))
    t = np.linspace(0, 1, 40)
    ax.plot(x - facing * (0.40 + 0.45 * t), y - 0.08 + 0.10 * np.sin(t * 3.4), color=col, lw=2.4)


# ------------------------------------------------------------------ 1. people vs mice (cartoon)
def fig_people_vs_mice():
    W, H = 12.3, 4.35
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.plot([W / 2, W / 2], [0.2, H - 0.15], color="#CCCCCC", lw=1.5)
    ax.text(0.20, H - 0.30, "PEOPLE", fontsize=17, fontweight="bold", color=MUT, va="center")
    ax.text(W / 2 + 0.25, H - 0.30, "OUR MICE", fontsize=17, fontweight="bold", color=TEAL, va="center")
    px, py = 2.10, 2.25
    for i, t in enumerate(("genes", "pain", "mood", "past drug use")):
        yy = 3.25 - i * 0.62
        box(ax, 0.85, yy, 1.40, 0.46, t, "#F3F3F3", "#BBBBBB", fs=13)
        arrow(ax, (1.58, yy), (px - 0.24, py + 0.05 + (yy - 2.32) * 0.30), col="#9A9A9A", lw=1.5, ms=13)
    person(ax, px, py)
    arrow(ax, (px + 0.26, py), (px + 0.82, py), col=INK, lw=2, ms=16)
    box(ax, px + 1.65, py, 1.55, 0.72, "why they\ntake it", "#FFFFFF", INK, fs=14)
    arrow(ax, (px + 2.45, py), (px + 2.95, py), col=INK, lw=2, ms=16)
    box(ax, px + 3.45, py, 0.95, 0.56, "risk", "#FFFFFF", INK, fs=14)
    ax.text(W / 4, 0.50, "Motive and person are mixed: only an association", ha="center", fontsize=15, color="#B0302A",
            fontweight="bold")
    mx = W * 0.75
    box(ax, mx, 3.45, 3.2, 0.50, "We assign the roles", "#E8F4F2", TEAL, col=TEAL, fs=15)
    arrow(ax, (mx - 0.75, 3.18), (mx - 1.45, 2.75), col=TEAL, lw=2, ms=16)
    arrow(ax, (mx + 0.75, 3.18), (mx + 1.45, 2.75), col=TEAL, lw=2, ms=16)
    mouse(ax, mx - 1.55, 2.25, ACT, facing=1)
    mouse(ax, mx + 1.55, 2.25, PAS, facing=-1)
    ax.text(mx - 1.55, 1.68, "Active: licks to earn", ha="center", fontsize=13.5, color=ACT, fontweight="bold")
    ax.text(mx + 1.55, 1.68, "Passive: gets it, no choice", ha="center", fontsize=13.5, color=PAS, fontweight="bold")
    # PORT 2026-12-01: 'same second' is not true for this cohort (the Passive session replays the partner's log ~18 min
    # later; same delivery times from session start) and the user's rule forbids it -> "same times from session start"
    ax.text(mx, 1.12, "same morphine · same dose · same times from session start", ha="center", fontsize=13.5, color=INK, fontweight="bold")
    ax.text(mx, 0.50, "What differs: earning it, and the control that comes with it", ha="center", fontsize=15, color=TEAL, fontweight="bold")
    save(fig, "fig_v2_people_vs_mice.png")


# ------------------------------------------------------------------ 2. effort in 2-D, plain words
def fig_effort_2d():
    d = J("breakpoint_2d_20261111.json")
    fig = plt.figure(figsize=(7.6, 4.95))
    ax = fig.add_axes([0.13, 0.17, 0.49, 0.75])
    xx = np.array([-60, 60])  # PORT 2026-12-01: was [-30, 30]; longer so the shading spans widened limits
    ax.fill_between(xx, xx, 60, color="#FBE3E3", zorder=0)  # PORT 2026-12-01: 30 -> 60 (see xx)
    ax.fill_between(xx, -60, xx, color="#E1ECF7", zorder=0)
    ax.axhline(0, color="#BBBBBB", lw=1, ls="--", zorder=1)
    ax.axvline(0, color="#BBBBBB", lw=1, ls="--", zorder=1)
    hd, = ax.plot(xx, xx, color=INK, lw=1.8, ls=":", zorder=2, label="no shift")
    hs = []
    for g, col in (("Active", ACT), ("Passive", PAS)):
        pts = [(r["x_WD_minus_Pre"], r["y_morphine_minus_Pre"]) for r in d["mice"] if r["group"] == g and "y_minus_x" in r]
        x, y = np.array(pts).T
        hs.append(ax.scatter(x, y, s=100, color=col, edgecolor="white", linewidth=1.2, zorder=3, label=f"{g} (n = {len(pts)})"))
    # PORT 2026-12-01: the fixed limits (-18..14, -21..14) were set for the previous cohort; widened only if a
    # new-cohort mouse would fall outside them
    _xy = np.array([(r["x_WD_minus_Pre"], r["y_morphine_minus_Pre"]) for r in d["mice"] if "y_minus_x" in r])
    ax.set_xlim(min(-18, _xy[:, 0].min() - 2), max(14, _xy[:, 0].max() + 2))
    ax.set_ylim(min(-21, _xy[:, 1].min() - 2), max(14, _xy[:, 1].max() + 2))
    ax.set_aspect("equal")
    ax.set_xlabel("Extra effort for WATER in withdrawal\n(breakpoint, licks vs Pre)")
    ax.set_ylabel("Extra effort for MORPHINE\n(breakpoint, licks vs Pre)")
    ax.set_title("Where each mouse moved its effort", loc="left")
    ax.text(-17.3, 12.8, "toward morphine", fontsize=14, color=ACT, fontweight="bold", va="top")
    ax.text(13.4, -20.3, "toward water", fontsize=14, color=PAS, fontweight="bold", ha="right", va="bottom")
    fig.legend(handles=hs + [hd], frameon=False, loc="upper left", bbox_to_anchor=(0.645, 0.88), fontsize=13, labelspacing=1.0)
    _n, _ab = d["n_in_2d"], d["above_diagonal"]  # PORT 2026-12-01: counted here (the original typed the previous cohort's)
    _bel = {g: sum(1 for r in d["mice"] if r["group"] == g and "y_minus_x" in r and r["y_minus_x"] < 0) for g in _n}
    fig.text(0.655, 0.44, f"Active: {_ab['Active']} / {_n['Active']}\ntoward morphine", fontsize=13.5, color=ACT, fontweight="bold", va="top")
    fig.text(0.655, 0.29, f"Passive: {_bel['Passive']} / {_n['Passive']}\ntoward water", fontsize=13.5, color=PAS, fontweight="bold", va="top")
    save(fig, "fig_v2_effort_2d.png")


# ------------------------------------------------------------------ 3. two clocks (cartoon, no data)
def fig_two_clocks():
    fig = plt.figure(figsize=(12.3, 3.55))
    ax = fig.add_axes([0.08, 0.20, 0.90, 0.66])
    t = np.linspace(0, 15, 3000)
    drinks = np.array([0.6, 1.3, 1.9, 2.6, 3.6, 4.3, 5.2, 6.1, 7.0, 8.2, 9.0, 10.3, 11.1, 12.4, 13.3, 14.2])
    slow = 1.0 * (1 - np.exp(-t / 5.0))
    fast = np.zeros_like(t)
    for d0 in drinks:
        lag = (t - d0) * 60
        k = lag > 0
        fast[k] += 0.42 * (lag[k] / 6) * np.exp(1 - lag[k] / 6)
    ax.plot(t, slow, color=MOR, lw=4, label="SLOW clock: drug building up in the body (minutes; also across days)")
    ax.plot(t, fast - 0.05, color=INK, lw=1.8, label="FAST clock: a short push in the seconds after each drink (= drug filter)")
    ax.vlines(drinks, -0.30, -0.16, color=TEAL, lw=2.5)
    ax.text(-0.15, -0.23, "drinks", color=TEAL, fontsize=13, fontweight="bold", va="center", ha="right")
    ax.set_xlim(0, 15)
    ax.set_ylim(-0.34, 1.25)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("minutes in one session")
    ax.set_title("One session, two clocks (cartoon, not data)", loc="left")
    ax.legend(frameon=False, loc="upper left", fontsize=13)
    save(fig, "fig_v2_two_clocks.png")


# ------------------------------------------------------------------ 4. stops per 100 licks by thirds
def fig_stop_profile():
    d = J("stop_profile_20261111.json")
    P, LR = d["profiles"], d["late_rise"]
    fig, axes = plt.subplots(1, 4, figsize=(12.3, 4.6), sharey=True, gridspec_kw={"wspace": 0.12, "left": 0.065, "right": 0.99,
                                                                               "bottom": 0.21, "top": 0.74})
    xs = np.arange(3)
    hs = None
    for ax, (proxy, g) in zip(axes, (("time", "Active"), ("time", "Passive"), ("drinks", "Active"), ("drinks", "Passive"))):
        gc = ACT if g == "Active" else PAS
        hh = []
        for dn, col, ls in (("water", WAT, "--"), ("morphine", MOR, "-")):
            p = P[f"{proxy}|{g}|{dn}"]
            hh.append(ax.errorbar(xs, p["mean"], yerr=p["sem"], color=col, ls=ls, lw=3, marker="o", ms=8, capsize=4,
                                  label=f"{dn} days"))
        hs = hh
        ax.set_xticks(xs)
        ax.set_xticklabels(["first", "middle", "last"])
        ax.set_xlim(-0.4, 2.4)
        _top = float(np.nanmax([np.add(v["mean"], v["sem"]) for v in P.values()]))  # PORT 2026-12-01: widen only if a value is above 5
        ax.set_ylim(0, max(5, float(np.ceil(_top + 0.3))))
        lr = LR[f"{proxy}|{g}"]
        ax.set_title(f"{g} (n = {lr['n']})", color=gc, loc="left", fontsize=14)
        ax.set_xlabel("third of the " + ("session" if proxy == "time" else "drinks"), fontsize=12.5)
    axes[0].set_ylabel("stops per 100 licks")
    fig.legend(handles=hs, labels=["water days", "morphine days"], frameon=False, loc="upper center", ncol=2,
               bbox_to_anchor=(0.5, 1.0), fontsize=13)
    fig.text(0.29, 0.865, "By time in the session (~15 min)", ha="center", fontsize=15, fontweight="bold")
    fig.text(0.775, 0.865, "By drinks so far in that session", ha="center", fontsize=15, fontweight="bold")
    save(fig, "fig_v2_stop_profile.png")


# ------------------------------------------------------------------ 5. across days: fast push (odds) + slow effort
def fig_across_days():
    d = J("drug_filter_by_phase_20261111.json")
    bp = J("breakpoint_2d_20261111.json")
    tau = np.array(d["tau_s"])
    k = tau <= 60
    S = d["split"]
    fig = plt.figure(figsize=(12.3, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.05], wspace=0.30, left=0.07, right=0.975, bottom=0.17, top=0.84)
    for i, (g, cl, cd) in enumerate((("Active", ACT_L, ACT), ("Passive", PAS_L, PAS))):
        ax = fig.add_subplot(gs[i])
        ax.axhline(1, color="#999999", lw=1.2)
        for ph, col, ls, lab in (("post", cl, "--", "Post (days 11–13)"), ("re", cd, "-", "Re-exposure (17–18)")):
            r = S[g][ph]
            ax.fill_between(tau[k], np.exp(np.array(r["lo"])[k]), np.exp(np.array(r["hi"])[k]), color=col, alpha=0.22, lw=0)
            ax.plot(tau[k], np.exp(np.array(r["mid"])[k]), color=col, lw=3, ls=ls, label=lab)
        ax.set_yscale("log")
        ax.set_yticks([0.5, 1, 2, 4])
        ax.set_yticklabels(["0.5×", "1×", "2×", "4×"])
        ax.minorticks_off()
        ax.set_ylim(0.4, 4.8)
        ax.set_xlim(0, 60)
        ax.set_xticks([0, 10, 20, 30, 40, 50, 60])
        ax.set_xlabel("seconds after a drink")
        nm = S[g]["n_mice"]
        ax.set_title(f"{'A' if i == 0 else 'B'}  FAST · {g} (n = {nm['post']}" + (f", {nm['re']} at re-exp.)" if nm['re'] != nm['post'] else ")"),
                     loc="left", color=cd, fontsize=14)
        ax.legend(frameon=False, loc="upper right", fontsize=12)
        if i == 0:
            ax.set_ylabel("chance to stop vs after a water drink")
            ax.text(31, 0.47, "below 1× = keeps licking", fontsize=11.5, color=MUT)
        else:
            ax.text(31, 0.47, "above 1× = stops more", fontsize=11.5, color=MUT)
    ax = fig.add_subplot(gs[2])
    phs = ["Pre", "Post", "Withdrawal", "Re-exp"]
    for g, col in (("Active", ACT), ("Passive", PAS)):
        for r in bp["mice"]:
            if r["group"] == g:
                ax.plot(range(4), [r[p] if r[p] is not None else np.nan for p in phs], color=col, alpha=0.18, lw=1)
        med = [bp["phase"][p][f"median_{g}"] for p in phs]
        ax.plot(range(4), med, color=col, lw=3.2, marker="o", ms=9)
        ax.text(3.15, med[-1], g, color=col, fontsize=13, fontweight="bold", va="center")
    ax.axvspan(1.6, 2.4, color="#EEEEEE", zorder=0)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["Pre\nwater", "Post\nmorph.", "Withdr.\nwater", "Re-exp.\nmorph."], fontsize=12)
    ax.set_xlim(-0.3, 3.9)
    ax.set_ylabel("PR breakpoint (licks)")
    _v = [r[p] for r in bp["mice"] for p in phs if r[p] is not None]  # PORT 2026-12-01: widen only if a mouse is outside 5-45
    ax.set_ylim(min(5, min(_v) - 2), max(45, max(_v) + 2))
    ax.set_title("C  SLOW · effort across days", loc="left", fontsize=14)
    save(fig, "fig_v2_across_days.png")


if __name__ == "__main__":
    # PORT 2026-12-01: a figure whose input JSON is not there yet (waiting step) is skipped instead of stopping the rest
    _skipped = []
    for _f in (fig_people_vs_mice, fig_effort_2d, fig_two_clocks, fig_stop_profile, fig_across_days):
        try:
            _f()
        except FileNotFoundError as e:
            _skipped.append(_f.__name__)
            print("WAITING", _f.__name__, "- input missing:", e.filename)
    sys.exit(3 if _skipped else 0)
