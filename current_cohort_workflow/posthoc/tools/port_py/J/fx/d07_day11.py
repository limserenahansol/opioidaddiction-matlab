# PORT_SOURCE: analysis\posthoc\20261201\FXD\code\d07_day11.py sha256=6a4c28f2777ba2c9cd37a3488c195c3d38a4513c1aab788385b14758c26051a7 (agent G; unchanged); copied 2026-12-02 by agent J
# PORT NOTES (agent J, previous cohort Dec 2025): inputs PREV_new_methods\data\mouse_day_long_prev.csv + master_prev
#   columns (first 780 s, LD-PY licks; the new cohort used its whole 910-s session) + rewards_py_prev.csv; drug history
#   days 6-10 also with the aborted-replay drops of prev_yoked_x_notes.csv; tests: exact MWU 6 vs 8 (p >= 0.00067) and
#   exact signed-rank over the 6 yoke FAMILIES (Active - median of its Passive mice; p >= 0.031); within-session bins
#   0-5 / 5-10 / 10-13 min (780 s) instead of 0-5 / 5-10 / 10-15 min.
r"""d07_day11.py (agent J copy) - D07 on the previous cohort: day 11 only, the first day both groups self-administer
(morphine, Equal Access day 1); drug history up to day 10 is matched within each yoke family (Passive = replay of the
partner's deliveries, days 6-10). Change from day 5 (the last natural-reward PR day).
Outputs: PREV_new_methods\D07\d07_day11_per_mouse.csv, d07_day11_tests.csv, d07_day11_within_session.csv, d07_day11.png
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fxd_common as C

OUT = C.FXD / "D07"
OUT.mkdir(parents=True, exist_ok=True)
man = C.load_manifest()
GRP = dict(zip(man.mouse_key, man.group))
df = pd.read_csv(C.DATA / "mouse_day_long_prev.csv")
df = df[df.in_previous_analysis == "yes"].copy()
xn = pd.read_csv(C.PROJECT / "analysis" / "prev_cohort" / "prev_yoked_x_notes.csv")
extra_drops = {"0910_red": 7, "6099_white": 24, "0911_orange": 6, "6100_red": 8}       # from the note texts (days 6-10)
for m, k in extra_drops.items():
    assert ((xn.mouse_key == m) & xn.note.str.contains(f"delivered {k} more drops")).any(), (m, k)

# drug history: deliveries days 6-10 (Active earned, Passive yoked replay), per mouse
hist = df[df.day.between(6, 10)].groupby("mouse_key").rewards_whole.sum().rename("deliveries_days6_10")
meas = {"PR_RL": "PR (RequirementLast, whole session)", "rewards_whole": "rewards = morphine doses (whole session)",
        "rewards_780": "rewards in the first 780 s", "lpm_frame": "licks/min (frame, first 780 s)",
        "lpm_py_780": "licks/min (Python log, first 780 s)", "first_lick_s": "first lick (s)",
        "pr_last_reward_min": "last reward (min)", "time_to_reward_median_s": "median time to reward (s, first 780 s)",
        "ili_median_ms": "median inter-lick interval (ms, first 780 s)", "bouts_per_min": "bouts / min (first 780 s)",
        "mean_licks_per_bout": "licks / bout (first 780 s)", "licks_per_reward": "licks / reward (first 780 s)",
        "pupil_frame": "pupil (px; first 780 s)"}
d11 = df[df.day == 11].set_index("mouse_key")
d5 = df[df.day == 5].set_index("mouse_key")
pm = pd.DataFrame({"group": pd.Series(GRP), "pair_id": man.set_index("mouse_key").pair_id,
                   "family": man.set_index("mouse_key").family})
pm = pm.join(hist)
pm["extra_drops_aborted_replays_days6_10"] = pd.Series(extra_drops).reindex(pm.index).fillna(0)
pm["deliveries_days6_10_incl_aborted"] = pm.deliveries_days6_10 + pm.extra_drops_aborted_replays_days6_10
for c in meas:
    pm[f"{c}_d11"] = d11[c]
    pm[f"{c}_d5"] = d5[c]
    pm[f"{c}_d11_minus_d5"] = d11[c] - d5[c]
pm.to_csv(OUT / "d07_day11_per_mouse.csv")

rows = []
for c, lab in meas.items():
    for suf, what in (("_d11", "day 11"), ("_d11_minus_d5", "day 11 - day 5")):
        col = c + suf
        a = pm[pm.group == "Active"][col].dropna()
        b = pm[pm.group == "Passive"][col].dropna()
        r = C.mwu_exact(a.values, b.values)
        pdif = [x for _, x in C.pair_diffs(pm, col, man)]
        sr = C.signrank_exact(pdif)
        rows.append({"measure": lab, "value": what, "mean_A": a.mean(), "mean_P": b.mean(), "median_A": a.median(),
                     "median_P": b.median(), "n_A": len(a), "n_P": len(b), "p_MWU_exact": r["p"], "p_min": r["p_min"],
                     "pairs_A_gt_P": sr["n_pos"], "pairs_n": sr["n_nonzero"], "p_pairs_signrank": sr["p"]})
    if c in ("PR_RL", "rewards_whole", "lpm_frame"):
        for g in ("Active", "Passive"):
            x = pm[pm.group == g][c + "_d11_minus_d5"].dropna()
            s = C.signrank_exact(x.values)
            rows.append({"measure": lab, "value": f"day 11 - day 5 within {g}", "mean_A": x.mean() if g == "Active" else np.nan,
                         "mean_P": x.mean() if g == "Passive" else np.nan, "n_A": len(x) if g == "Active" else np.nan,
                         "n_P": len(x) if g == "Passive" else np.nan, "p_signrank_within": s["p"], "mice_up": s["n_pos"],
                         "p_min": s["p_min"]})
# drug history matched? family-wise Active - median(Passive) deliveries days 6-10
for col in ("deliveries_days6_10", "deliveries_days6_10_incl_aborted"):
    a = pm[pm.group == "Active"][col]
    b = pm[pm.group == "Passive"][col]
    r = C.mwu_exact(a.values, b.values)
    pdif = [x for _, x in C.pair_diffs(pm, col, man)]
    rows.append({"measure": col, "value": "days 6-10", "mean_A": a.mean(), "mean_P": b.mean(), "median_A": a.median(),
                 "median_P": b.median(), "n_A": len(a), "n_P": len(b), "p_MWU_exact": r["p"], "p_min": r["p_min"],
                 "pairs_A_gt_P": int(np.sum(np.asarray(pdif) > 0)), "pairs_n": len(pdif),
                 "family_diffs": "; ".join(f"{x:+.0f}" for x in pdif)})
T = pd.DataFrame(rows)

# within-session time course on day 11: rewards per bin (log reward commands; first 780 s)
rl = pd.read_csv(C.DATA / "rewards_py_prev.csv")
rl = rl[(rl.day == 11)].copy()
rl = rl.rename(columns={"mouse": "mouse_key"})
bins = ["0-5 min", "5-10 min", "10-13 min"]
rl = rl[rl.t_s <= 780]
rl["bin"] = pd.cut(rl.t_s, [-1, 300, 600, 780], labels=bins)
ws = rl.groupby(["mouse_key", "bin"], observed=False).size().unstack(fill_value=0)
ws = ws.reindex(list(GRP)).fillna(0)
ws["group"] = ws.index.map(GRP)
ws.to_csv(OUT / "d07_day11_within_session.csv")
for b in bins:
    r = C.mwu_exact(ws[ws.group == "Active"][b].values, ws[ws.group == "Passive"][b].values)
    pdif = [x for _, x in C.pair_diffs(ws.rename(columns={b: "v"}), "v", man)]
    T = pd.concat([T, pd.DataFrame([{"measure": f"rewards in {b}", "value": "day 11", "mean_A": ws[ws.group == "Active"][b].mean(),
                                     "mean_P": ws[ws.group == "Passive"][b].mean(), "p_MWU_exact": r["p"], "p_min": r["p_min"],
                                     "pairs_A_gt_P": int(np.sum(np.asarray(pdif) > 0)), "pairs_n": len(pdif)}])])
T.to_csv(OUT / "d07_day11_tests.csv", index=False)
print(T.round(4).to_string())
print(pm[["group", "family", "deliveries_days6_10", "deliveries_days6_10_incl_aborted", "PR_RL_d5", "PR_RL_d11",
          "rewards_whole_d11", "lpm_frame_d11"]].to_string())

fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), dpi=150)
for ax, c in zip(axes[:2], ("PR_RL", "lpm_frame")):
    for m, r in pm.iterrows():
        ax.plot([0, 1], [r[f"{c}_d5"], r[f"{c}_d11"]], "-o", color=C.COL[r.group], alpha=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["day 5 (natural reward)", "day 11 (morphine, both earn)"])
    t = T[(T.measure == meas[c]) & (T.value == "day 11")].iloc[0]
    t2 = T[(T.measure == meas[c]) & (T.value == "day 11 - day 5")].iloc[0]
    ax.set_title(f"{meas[c]}: day 11 A vs P p {t.p_MWU_exact:.4f} ({int(t.pairs_A_gt_P)}/{int(t.pairs_n)} families A>P)\n"
                 f"change from day 5 p {t2.p_MWU_exact:.4f}", fontsize=9)
ax = axes[2]
x = np.arange(3)
for m, r in ws.iterrows():
    ax.plot(x, r[bins].values.astype(float), "-o", color=C.COL[r.group], alpha=0.8)
ax.set_xticks(x)
ax.set_xticklabels(bins)
ax.set_ylabel("rewards (doses) in the bin")
ax.set_title("day 11 within session (first 780 s)", fontsize=9)
fig.suptitle("D07 PREVIOUS cohort, day 11 only (first day both groups self-administer); red = Active (6), blue = Passive "
             "group (8); lines = mice", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(OUT / "d07_day11.png", facecolor="white")
