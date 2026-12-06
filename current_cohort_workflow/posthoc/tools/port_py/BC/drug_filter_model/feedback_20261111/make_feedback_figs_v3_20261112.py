# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\make_feedback_figs_v3_20261112.py sha256=7cd4044e3bd21e3ad9f4ac47bd8767616a786fe2c83f2dd57191eaf3714f8a89 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - input PYC\reward_filter_4phase_20261112.json; figures to PYC\figs
#   - panel B title: the previous cohort's ', 7 after day 13' (6099_white) removed
#   - cartoon: 'same second' -> 'same times from session start' (not true for this cohort; user rule)
#   - kept: everything else (labels keep the old wording: 'water' = natural reward, 'Post' = Equal Access)
"""make_feedback_figs_v3_20261112.py (2026-11-12) - v3 figure (v1/v2 figures kept): the push after each drink in all four
phases, per group, from reward_filter_4phase_20261112.json.
  figs/fig_v3_four_phases.png - A Active, B Passive: reward filter per phase (0-60 s, odds vs that fit's baseline);
                                C: mean push over the first 30 s per phase (95 % bootstrap CI); D: morphine phase divided by the
                                NEIGHBOURING water phase (Post / Pre, re-exposure / withdrawal), mean over 1-30 s.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # PORT 2026-12-01: drug_filter_model (newcohort_paths.py)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
FIG = npth.FIGS_C  # PORT 2026-12-01: was HERE / "figs" -> PYC\figs
ACT, PAS, INK, MUT = "#D62728", "#1F77B4", "#222222", "#6E6E6E"
PHC = {"Pre": ("#8FB3D9", "--"), "Post": ("#D98CB3", "-"), "Withdrawal": ("#1F4E79", "--"), "Re-exposure": ("#8E1B54", "-")}
LAB = {"Pre": "Pre (water)", "Post": "Post (morphine)", "Withdrawal": "Withdrawal (water)", "Re-exposure": "Re-exposure (morphine)"}
TICKS = ["Pre", "Post", "WD", "Re"]
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 14, "axes.titleweight": "bold", "axes.labelsize": 13, "xtick.labelsize": 12,
                     "ytick.labelsize": 12, "legend.fontsize": 11.5, "axes.edgecolor": "#444444"})


def odds_axis(ax, ticks, lim):
    ax.set_yscale("log")
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}×" for t in ticks])
    ax.minorticks_off()
    ax.set_ylim(*lim)


def fig_four_phases():
    d = json.loads((npth.OUT_C / "reward_filter_4phase_20261112.json").read_text(encoding="utf-8"))  # PORT 2026-12-01: was HERE
    tau = np.array(d["tau_s"])
    k = tau <= 60
    fig = plt.figure(figsize=(12.3, 4.7))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.12, 1.12, 0.90, 0.72], wspace=0.42, left=0.085, right=0.995, bottom=0.19,
                          top=0.86)
    phs = ["Pre", "Post", "Withdrawal", "Re-exposure"]
    for i, (g, gc) in enumerate((("Active", ACT), ("Passive", PAS))):
        ax = fig.add_subplot(gs[i])
        ax.axhline(1, color="#999999", lw=1.2)
        for ph in phs:
            r = d["groups"][g]["phases"][ph]
            col, ls = PHC[ph]
            ax.fill_between(tau[k], np.exp(np.array(r["lo"])[k]), np.exp(np.array(r["hi"])[k]), color=col, alpha=0.10, lw=0)
            ax.plot(tau[k], np.exp(np.array(r["mid"])[k]), color=col, lw=2.8, ls=ls, label=LAB[ph])
        odds_axis(ax, [0.25, 0.5, 1, 2, 4], (0.2, 5))
        ax.set_xlim(0, 60)
        ax.set_xticks([0, 10, 20, 30, 40, 50, 60])
        ax.set_xlabel("seconds after a drink")
        n = d["counts"][f"{g}|Pre"]["mice"]
        ax.set_title(f"{'A' if i == 0 else 'B'}  {g} (n = {n})", loc="left",  # PORT 2026-12-01: ', 7 after day 13' = the previous cohort's 6099_white (no sessions after day 13); none here
                     color=gc)
        if i == 0:
            ax.set_ylabel("chance to stop after a drink\n(× vs that phase's baseline)")
            ax.legend(frameon=False, loc="upper right", fontsize=11)
        ax.text(59, 0.22, "below 1× = keeps licking", ha="right", fontsize=10.5, color=MUT)
    ax = fig.add_subplot(gs[2])
    ax.axhline(1, color="#999999", lw=1.2)
    for x0 in (0, 2):
        ax.axvspan(x0 - 0.4, x0 + 0.4, color="#EEF3F8", zorder=0)
    for g, gc, dx in (("Active", ACT, -0.09), ("Passive", PAS, 0.09)):
        m = np.array([d["groups"][g]["phases"][ph]["mean_1_30s"] for ph in phs])
        lo = np.array([d["groups"][g]["phases"][ph]["mean_1_30s_ci95"][0] for ph in phs])
        hi = np.array([d["groups"][g]["phases"][ph]["mean_1_30s_ci95"][1] for ph in phs])
        x = np.arange(4) + dx
        ax.errorbar(x, np.exp(m), yerr=[np.exp(m) - np.exp(lo), np.exp(hi) - np.exp(m)], color=gc, lw=2.2, marker="o", ms=8,
                    capsize=4, label=g)
    odds_axis(ax, [0.5, 1, 2], (0.4, 2.6))
    ax.set_xticks(range(4))
    ax.set_xticklabels(TICKS, fontsize=12)
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylabel("mean push, first 30 s (×)")
    ax.set_title("C  Push by phase", loc="left")
    ax.legend(frameon=False, loc="upper left", fontsize=11)
    ax.text(3.45, 0.42, "shaded = water", fontsize=10.5, color=MUT, ha="right")
    ax = fig.add_subplot(gs[3])
    ax.axhline(1, color="#999999", lw=1.2)
    pairs = ["Post - Pre", "Re-exposure - Withdrawal"]
    for g, gc, dx in (("Active", ACT, -0.09), ("Passive", PAS, 0.09)):
        for j, key in enumerate(pairs):
            r = d["groups"][g]["neighbour_drug_filter"][key]
            m, (lo, hi) = r["mean_1_30s"], r["mean_1_30s_ci95"]
            ax.errorbar([j + dx], [np.exp(m)], yerr=[[np.exp(m) - np.exp(lo)], [np.exp(hi) - np.exp(m)]], color=gc, lw=2.2,
                        marker="s", ms=8, capsize=4)
    odds_axis(ax, [0.5, 1, 2], (0.4, 2.6))
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Post\nvs Pre", "Re\nvs WD"], fontsize=12)
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel("morphine ÷ neighbouring water")
    ax.set_title("D  vs neighbour", loc="left")
    p = FIG / "fig_v3_four_phases.png"
    fig.savefig(p, dpi=220, facecolor="white")
    plt.close(fig)
    print("saved", p)


# ------------------------------------------------------------------ v3 people-vs-mice cartoon (yoke wording from the raw logs)
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch  # noqa: E402
TEAL, MOR = "#00796B", "#B3266B"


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
def fig_people_vs_mice_v3():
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
    # PORT 2026-12-01: 'same second' -> 'same times from session start' (this cohort's replay ran ~18 min later; user rule)
    ax.text(mx, 1.18, "days 6–10: same doses at the same times from session start", ha="center", fontsize=14.5, color=INK,
            fontweight="bold")
    ax.text(mx, 0.86, "(each Passive session replays an Active partner's earned rewards)", ha="center", fontsize=12, color=MUT)
    ax.text(mx, 0.50, "What differs: earning it, and the control that comes with it", ha="center", fontsize=15, color=TEAL, fontweight="bold")
    save(fig, "fig_v3_people_vs_mice.png")



if __name__ == "__main__":
    fig_four_phases()
    fig_people_vs_mice_v3()
