# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\make_feedback_figs_20261111.py sha256=f624609ce510bbee84bfd3d4d23beddf28b9b54db2ca3987b44ab3061a60c3fb (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - inputs: the C JSONs in PYC; figures to PYC\figs
#   - fig_breakpoint_2d: the typed counts ('all 6 Active above', 'all 7 Passive below') -> counted from the JSON; axis limits widened only if a mouse falls outside; y = x line made longer
#   - fig_efa_loadings: n typed (18 inputs, 14 mice) -> counted; the 2 factor names -> one note marked 'previous cohort'
#   - fig_filter_fast: the previous cohort's typed result (title 'over within a minute', windows 1-8 s / 5-23 s, '1-15 min: no lag') -> neutral title + one note marked 'previous cohort', no arrows
#   - __main__: a figure whose input JSON does not exist yet (waiting step) is skipped with a WAITING line; exit code 3 if any was skipped (else 0), so the other figures are still made
#   - kept: everything else (labels keep the old wording: 'water' = natural reward, 'Post' = Equal Access)
"""make_feedback_figs_20261111.py (2026-11-11) - figures for the lab-feedback answer slides (NEW files only, figs/).
Reads the JSONs written today in this folder:
  breakpoint_2d_20261111.json        -> figs/fig_breakpoint_2d.png        (answer to slide 33: raw breakpoints in 2-D)
  efa_loadings_20261111.json         -> figs/fig_efa_loadings.png         (answer to slide 33: what the two factors are)
  drug_filter_by_phase_20261111.json -> figs/fig_filter_fast.png          (answer to slide 71: the filter is fast)
  slow_state_proxies_20261111.json   -> figs/fig_slow_proxies.png         (answer to slide 71: slow-state proxies)
  drug_filter_by_phase_20261111.json -> figs/fig_filter_post_vs_re.png    (answer to slide 71: Post vs re-exposure)
Colours as the deck: Active #D62728, Passive #1F77B4. Arial. Every panel: title, axis labels with units, legend, n.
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
FIG.mkdir(exist_ok=True)
ACT, PAS, INK, MUT, GRID = "#D62728", "#1F77B4", "#222222", "#6E6E6E", "#BBBBBB"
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
    return p


# ------------------------------------------------------------------ 1. raw breakpoints in 2-D
def fig_breakpoint_2d():
    d = J("breakpoint_2d_20261111.json")
    fig = plt.figure(figsize=(7.6, 4.9))
    ax = fig.add_axes([0.12, 0.17, 0.48, 0.75])
    ax.axhline(0, color=GRID, lw=1.2, ls="--", zorder=1)
    ax.axvline(0, color=GRID, lw=1.2, ls="--", zorder=1)
    xx = np.array([-60, 60])  # PORT 2026-12-01: was [-25, 25]; longer so the y = x line spans widened limits
    hd, = ax.plot(xx, xx, color=INK, lw=1.8, ls=":", zorder=1, label="y = x: same change\nfor morphine\nas for water")
    hs = []
    for g, col in (("Active", ACT), ("Passive", PAS)):
        pts = [(r["x_WD_minus_Pre"], r["y_morphine_minus_Pre"]) for r in d["mice"] if r["group"] == g and "y_minus_x" in r]
        x, y = np.array(pts).T
        hs.append(ax.scatter(x, y, s=95, color=col, edgecolor="white", linewidth=1.2, zorder=3, label=f"{g} (n = {len(pts)})"))
    # PORT 2026-12-01: the fixed limits (-18..14, -21..14) were set for the previous cohort; widened only if a
    # new-cohort mouse would fall outside them
    _xy = np.array([(r["x_WD_minus_Pre"], r["y_morphine_minus_Pre"]) for r in d["mice"] if "y_minus_x" in r])
    ax.set_xlim(min(-18, _xy[:, 0].min() - 2), max(14, _xy[:, 0].max() + 2))
    ax.set_ylim(min(-21, _xy[:, 1].min() - 2), max(14, _xy[:, 1].max() + 2))
    ax.set_aspect("equal")
    ax.set_xlabel("Withdrawal − Pre (both water)\nchange in breakpoint (licks)")
    ax.set_ylabel("Morphine days − Pre\nchange in breakpoint (licks)")
    ax.set_title("Raw breakpoints, no factor analysis", loc="left")
    ax.text(-17.4, 13.3, "more for morphine, less for water", fontsize=11, color=MUT, va="top")
    ax.text(13.6, -20.5, "less for morphine, more for water", fontsize=11, color=MUT, ha="right", va="bottom")
    _n, _ab = d["n_in_2d"], d["above_diagonal"]  # PORT 2026-12-01: counted here (the original typed the previous cohort's)
    _bel = {g: sum(1 for r in d["mice"] if r["group"] == g and "y_minus_x" in r and r["y_minus_x"] < 0) for g in _n}
    ax.annotate(f"{_ab['Active']} / {_n['Active']} Active\nabove the line", xy=(-8.0, -8.0), xytext=(-17.2, 4.6), fontsize=12.5, color=ACT,
                fontweight="bold", va="center", arrowprops=dict(arrowstyle="->", color=ACT, lw=1.5))
    ax.annotate(f"{_bel['Passive']} / {_n['Passive']} Passive\nbelow the line", xy=(-1.0, -1.0), xytext=(6.2, -11.6), fontsize=12.5, color=PAS,
                fontweight="bold", va="center", arrowprops=dict(arrowstyle="->", color=PAS, lw=1.5))
    fig.legend(handles=hs + [hd], frameon=False, loc="upper left", bbox_to_anchor=(0.62, 0.90), fontsize=12.5,
               handletextpad=0.4, labelspacing=0.9)
    return save(fig, "fig_breakpoint_2d.png")


# ------------------------------------------------------------------ 2. what the two factors are
def fig_efa_loadings():
    d = J("efa_loadings_20261111.json")
    L = d["loadings"]
    blocks = [("Post − Pre", "Post-Pre", "morphine"), ("Re-exposure − Pre", "Re-exposure-Pre", "morphine"),
              ("Withdrawal − Pre", "Withdrawal-Pre", "water")]
    meas = ["RequirementLast", "lick_freq_per_min", "bout_n", "rew_n", "rew_freq_per_min", "Requirement_speed_per_min"]
    fig = plt.figure(figsize=(6.3, 4.8))
    ax = fig.add_axes([0.15, 0.19, 0.83, 0.68])
    x0 = 0
    xt, xl = [], []
    for bi, (lab, suf, rw) in enumerate(blocks):
        xs = np.arange(len(meas)) + x0
        f1 = [L[f"{m}_{suf}"][0] for m in meas]
        f2 = [L[f"{m}_{suf}"][1] for m in meas]
        ax.bar(xs - 0.2, f1, 0.38, color="#808080", label="F1" if bi == 0 else None)
        ax.bar(xs + 0.2, f2, 0.38, color="#B3266B", label="F2" if bi == 0 else None)
        xt.append(xs.mean())
        xl.append(f"{lab}\n({rw})")
        x0 += len(meas) + 1.2
    ax.axhline(0, color=INK, lw=1)
    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=12.5)
    ax.set_ylim(-1.3, 1.15)
    ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    ax.set_ylabel("loading (−1 to 1)")
    ax.set_title(f"What the two factors are ({len(L)} inputs, n = {len(d['mice'])} mice)", loc="left", fontsize=14)  # PORT 2026-12-01: n was typed (18 inputs, 14 mice)
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=12.5)
    # PORT 2026-12-01: the 2 factor names were the previous cohort's reading of its loadings (F2 = more effort on
    # morphine days, F1 = LESS effort for water) -> one grey note marked 'previous cohort'
    ax.text(0.01, 0.02, "previous cohort: F1 = LESS effort for water,\nF2 = more effort on morphine days", transform=ax.transAxes,
            fontsize=11, color=MUT, ha="left", va="bottom")
    return save(fig, "fig_efa_loadings.png")


# ------------------------------------------------------------------ 3. the filter is fast (pooled, 95 % band, log axis)
def fig_filter_fast():
    d = J("drug_filter_by_phase_20261111.json")
    tau = np.array(d["tau_s"])
    fig = plt.figure(figsize=(6.6, 4.8))
    ax = fig.add_axes([0.16, 0.16, 0.80, 0.72])
    ax.axvspan(60, 900, color="#EEEEEE", lw=0, zorder=0)
    ax.axhline(0, color="#999999", lw=1.2)
    hs = []
    for g, col in (("Active", ACT), ("Passive", PAS)):
        p = d["pooled"][g]
        ax.fill_between(tau, p["lo"], p["hi"], color=col, alpha=0.2, lw=0)
        n = d["counts"][f"{g}|mor"]["mice"]
        hs.append(ax.plot(tau, p["mid"], color=col, lw=3, label=f"{g} (n = {n} mice)")[0])
    ax.set_xscale("log")
    ax.set_xticks([1, 3, 10, 30, 60, 100, 300, 900])
    ax.set_xticklabels(["1", "3", "10", "30", "60", "100", "300", "900"])
    ax.minorticks_off()
    ax.set_xlim(1, 900)
    ax.set_ylim(-0.8, 1.45)
    ax.set_xlabel("time since a reward (s, log scale)")
    ax.set_ylabel("extra push toward stopping\n(morphine − water reward, log-odds)")
    ax.set_title("The drug filter (pooled morphine days)", loc="left")  # PORT 2026-12-01: was "The drug filter is over within a minute" = the previous cohort's result (note below)
    # PORT 2026-12-01: the title, this text and the 2 arrows below gave the PREVIOUS cohort's result (slide 73: over
    # within a minute; 95 % band above 0 at 1-8 s in Passive, below 0 at 5-23 s in Active, nothing at 1-15 min).
    # Kept as one grey note marked 'previous cohort'.
    ax.text(70, 1.36, "previous cohort: over\nwithin a minute (Passive\n1–8 s, Active 5–23 s;\nnone at 1–15 min)", fontsize=11.5, color=MUT, va="top")
    ax.legend(handles=hs, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=12.5)
    pass  # PORT 2026-12-01: the 2 previous-cohort arrows ("Passive 1–8 s" at 2.6 s, "Active 5–23 s" at 9.2 s) are in the note above
    return save(fig, "fig_filter_fast.png")


# ------------------------------------------------------------------ 4. slow-state proxies: water vs morphine days
def fig_slow_proxies():
    d = J("slow_state_proxies_20261111.json")
    P = d["paired_water_vs_morphine"]
    fig = plt.figure(figsize=(6.0, 4.8))
    ax = fig.add_axes([0.16, 0.27, 0.81, 0.60])
    preds = [("time in session (later)", "time in session"), ("rewards so far (more)", "rewards so far")]
    tr = ax.get_xaxis_transform()
    xpos = 0
    ticks, labs = [], []
    for pk, plab in preds:
        x_first = xpos
        for g, col in (("Active", ACT), ("Passive", PAS)):
            r = P[f"{g} | {pk}"]
            pm = r["per_mouse"]
            ms = sorted(m for m in pm if len(pm[m]) == 2)
            for m in ms:
                ax.plot([xpos, xpos + 0.7], [pm[m]["water"], pm[m]["morphine"]], color=col, alpha=0.45, lw=1.2, marker="o",
                        ms=4.5)
            ax.plot([xpos - 0.13, xpos + 0.13], [r["median_water"]] * 2, color=col, lw=3.5)
            ax.plot([xpos + 0.57, xpos + 0.83], [r["median_morphine"]] * 2, color=col, lw=3.5)
            ptxt = f"p = {r['p']:.2f}" if r["p"] >= 0.01 else f"p = {r['p']:.3f}"
            ax.text(xpos + 0.35, 0.905, ptxt, ha="center", fontsize=11.5, color=INK)
            ax.plot([xpos, xpos, xpos + 0.7, xpos + 0.7], [0.875, 0.885, 0.885, 0.875], color=INK, lw=1)
            ticks += [xpos, xpos + 0.7]
            labs += ["W", "M"]
            ax.text(xpos + 0.35, -0.13, f"{g}\nn = {r['n']}", transform=tr, ha="center", va="top", fontsize=11.5, color=col,
                    fontweight="bold")
            xpos += 1.35
        ax.text((x_first + xpos - 1.35 + 0.7) / 2, -0.30, plab, transform=tr, ha="center", va="top", fontsize=12.5,
                color=INK, fontweight="bold")
        xpos += 0.45
    ax.axhline(0.5, color=MUT, ls="--", lw=1.3)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labs, fontsize=12)
    ax.set_xlim(-0.4, xpos - 0.6)
    ax.set_ylim(0.3, 0.95)
    ax.set_ylabel("pause prediction (AUC per mouse;\n0.5 = no information)")
    ax.set_title("Slow-state proxies: water (W) vs morphine (M) days", loc="left", fontsize=14)
    return save(fig, "fig_slow_proxies.png")


# ------------------------------------------------------------------ 5. Post vs re-exposure
def fig_post_vs_re():
    d = J("drug_filter_by_phase_20261111.json")
    tau = np.array(d["tau_s"])
    S = d["split"]
    fig = plt.figure(figsize=(12.3, 4.75))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.25, 0.85], wspace=0.34, left=0.075, right=0.985, bottom=0.22, top=0.88)
    axes = [fig.add_subplot(gs[0]), fig.add_subplot(gs[1])]
    for ax, g, cl, cd in ((axes[0], "Active", ACT_L, ACT), (axes[1], "Passive", PAS_L, PAS)):
        ax.axhline(0, color="#999999", lw=1.2)
        a, b = d["lobe_windows_s"][g]
        ax.axvspan(a, b, color="#EDEDED", lw=0, zorder=0)
        for ph, col, ls, lab in (("post", cl, "--", "Post, days 11–13"), ("re", cd, "-", "Re-exposure, days 17–18")):
            r = S[g][ph]
            ax.fill_between(tau, r["lo"], r["hi"], color=col, alpha=0.22 if ph == "re" else 0.28, lw=0)
            n = S[g]["n_mice"][ph]
            npz = d["counts"][f"{g}|{ph}"]["pauses"]
            ax.plot(tau, r["mid"], color=col, lw=3, ls=ls, label=f"{lab}\n({n} mice, {npz} pauses)")
        ax.set_xscale("log")
        ax.set_xticks([1, 3, 10, 30, 100, 900])
        ax.set_xticklabels(["1", "3", "10", "30", "100", "900"])
        ax.minorticks_off()
        ax.set_xlim(1, 900)
        ax.set_ylim(-1.0, 1.6)
        ax.set_xlabel("time since a reward (s, log scale)")
        ax.set_title(f"{'A' if g == 'Active' else 'B'}  {g}: drug filter by phase", loc="left", color=cd)
        ax.legend(frameon=False, loc="upper right", fontsize=11.5, labelspacing=0.6)
    axes[0].set_ylabel("extra push toward stopping\n(morphine − water reward, log-odds)")
    ax = fig.add_subplot(gs[2])
    ax.axhline(0, color="#999999", lw=1.2)
    xs = {"Active": (0, 0.8), "Passive": (2.0, 2.8)}
    tr = ax.get_xaxis_transform()
    for g, cl, cd in (("Active", ACT_L, ACT), ("Passive", PAS_L, PAS)):
        for (ph, col), x in zip((("post", cl), ("re", cd)), xs[g]):
            r = S[g][ph]
            ax.errorbar([x], [r["lobe"]], yerr=[[r["lobe"] - r["lobe_ci95"][0]], [r["lobe_ci95"][1] - r["lobe"]]], fmt="o",
                        color=col, ms=9, lw=2.4, capsize=5)
        ch = S[g]["change_re_minus_post"]
        top = 1.42
        ax.plot([xs[g][0], xs[g][0], xs[g][1], xs[g][1]], [top - 0.04, top, top, top - 0.04], color=INK, lw=1)
        ax.text(np.mean(xs[g]), top + 0.03, f"{ch['point']:+.2f}\n[{ch['ci95'][0]:+.2f}, {ch['ci95'][1]:+.2f}]",
                ha="center", va="bottom", fontsize=11, color=INK)
        win = "5.3–23 s" if g == "Active" else "1–8 s"
        ax.text(np.mean(xs[g]), -0.13, f"{g}\n({win})", transform=tr, ha="center", va="top", fontsize=11.5, color=cd,
                fontweight="bold")
    ax.set_xticks([0, 0.8, 2.0, 2.8])
    ax.set_xticklabels(["Post", "Re-exp."] * 2, fontsize=11.5)
    ax.set_xlim(-0.5, 3.3)
    ax.set_ylim(-1.0, 1.95)
    ax.set_ylabel("mean drug filter in the window\n(log-odds, 95 % CI)")
    ax.set_title("C  Lobe size", loc="left")
    return save(fig, "fig_filter_post_vs_re.png")


if __name__ == "__main__":
    # PORT 2026-12-01: a figure whose input JSON is not there yet (waiting step) is skipped instead of stopping the rest
    _skipped = []
    for _f in (fig_breakpoint_2d, fig_efa_loadings, fig_filter_fast, fig_slow_proxies, fig_post_vs_re):
        try:
            _f()
        except FileNotFoundError as e:
            _skipped.append(_f.__name__)
            print("WAITING", _f.__name__, "- input missing:", e.filename)
    sys.exit(3 if _skipped else 0)
