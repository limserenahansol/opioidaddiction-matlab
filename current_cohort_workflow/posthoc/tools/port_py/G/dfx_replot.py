# PORT 2026-12-02 (agent G): NEW helper (not in PP). Re-draws the D04 figures from the saved filter tables with one
# colour per variant (the dfx_run.py figures draw every variant in black); no refit.
r"""dfx_replot.py - D04 figures from FXD\D04\<variant>_filters.csv (agent G, 2026-12-02)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import newcohort_paths as npth

OD = npth.OUT_ROOT / "D04"
COL = {"Active": "#C0392B", "Passive": "#2E6DB4"}
SETS = {
    "D04_drug_filter_bumps.png": ("D04 bump number / spacing (band = original: 8 bumps, centres 2-600 s, window 900 s)",
                                  ["nb8_2-600_w900", "nb4_2-600_w900", "nb6_2-600_w900", "nb12_2-600_w900",
                                   "nb8_1-300_w900", "nb8_4-900_w900"]),
    "D04_drug_filter_window.png": ("D04 history window 15 min (band) vs 2 min",
                                   ["nb8_2-600_w900", "nb8_2-600_w120", "nb8_1-100_w120"]),
}
LAB = {"nb8_2-600_w900": "8 bumps 2-600 s, 900 s (original)", "nb4_2-600_w900": "4 bumps 2-600 s",
       "nb6_2-600_w900": "6 bumps 2-600 s", "nb12_2-600_w900": "12 bumps 2-600 s", "nb8_1-300_w900": "8 bumps 1-300 s",
       "nb8_4-900_w900": "8 bumps 4-900 s", "nb8_2-600_w120": "2-min window, same bumps",
       "nb8_1-100_w120": "2-min window, 8 bumps 1-100 s"}
cmap = plt.get_cmap("tab10")
for fname, (title, vs) in SETS.items():
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4), dpi=150, sharey=True)
    for ax, g in zip(axes, ("Active", "Passive")):
        ax.axhline(0, color="#BBBBBB", lw=1)
        for i, v in enumerate(vs):
            T = pd.read_csv(OD / f"{v}_filters.csv")
            if i == 0:
                ax.fill_between(T.tau_s, T[f"{g}_drug_lo95"], T[f"{g}_drug_hi95"], color=COL[g], alpha=0.15, lw=0,
                                label="95 % paired-mouse band (original)")
                ax.plot(T.tau_s, T[f"{g}_drug_filter"], color=COL[g], lw=2.6, label=LAB[v])
            else:
                ax.plot(T.tau_s, T[f"{g}_drug_filter"], color=cmap(i + 1), lw=1.6, label=LAB[v])
        ax.set_xscale("log")
        ax.set_xticks([1, 10, 60, 300, 900])
        ax.set_xticklabels(["1", "10", "60", "300", "900"])
        ax.set_xlabel("time since a reward (s)")
        ax.set_title(f"{g}: drug filter", color=COL[g], fontsize=10)
        ax.legend(frameon=False, fontsize=7.5)
    axes[0].set_ylabel("log-odds of stopping per reward")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(OD / fname, facecolor="white")
    plt.close(fig)
print("re-plotted D04")
