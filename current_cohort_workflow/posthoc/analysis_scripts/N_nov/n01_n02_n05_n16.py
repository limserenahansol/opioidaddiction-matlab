r"""n01_n02_n05_n16.py - November-deck analyses N01, N02, N05, N16 on the new cohort (post-hoc, 2026-12-02, Claude).

Definitions from analysis\posthoc_plan\sources\nov26_deck_analyses.md (previous cohort, 14 mice):
  N01 PR breakpoint by phase: breakpoint = requirement of the last reward earned (= rewards; Step-10 pr_breakpoint);
      phase value = MEAN over the phase days; Pre = days 4-5 only; no transition-day exclusion; exact two-sided
      Mann-Whitney per phase (mouse = unit); Bonferroni x4 (Pre, Post = Equal Access, Withdrawal, Re-exposure).
      Day 13 has two values in this cohort (user rule: tables = the whole 20-min session; the old pipeline's Step-10
      table reads the 910-s frame table): both are run. The routine's RequirementLast version (= rewards + 1) beside it.
  N02 pair-level lick-total crossover: in how many yoke pairs Active > Passive (phase mean of total licks).
  N05 session-rate concession: licks/min on natural-reward days vs morphine days within each group, exact sign test.
  N16 Straub tail: the routine's final Straub % per mouse-day (straub_dayN.csv; day rules as the user set them:
      day 9 = % of counted frames, day 16 = Straub time / all time, day 18 = % of counted frames), days 9 (Yoked),
      16 (Withdrawal), 18 (Re-exposure); within group exact paired Wilcoxon between days, between groups exact
      Mann-Whitney per day.
Inputs (read only): final\S10\out_step10\pr_licking_mouse_by_day.csv (P09-masked Step 10 table of the final run),
  analysis\days\pr_table_days1-18.csv, analysis\session_metrics.csv (full-session rewards / licks: Python / Saleae),
  analysis\days\day{9,16,18}\straub_day{N}.csv, cohort_manifest.csv.
Output: this folder: N01_pr_phase_means.csv, N01_tests.csv, N02_pairs.csv, N05_rates.csv, N16_straub.csv, N_nov.png
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

P = Path(r"<PROJECT_ROOT>")
OUT = Path(__file__).resolve().parent
MAN = pd.read_csv(P / "cohort_manifest.csv", dtype=str)
GRP = dict(zip(MAN.mouse_key, MAN.group))
PAIR = dict(zip(MAN.mouse_key, MAN.pair_id))
PH = {"Pre": [4, 5], "Post": [11, 12, 13], "Withdrawal": [14, 15, 16], "Re-exposure": [17, 18]}
LAB = {"Pre": "Baseline (days 4-5)", "Post": "Equal Access 11-13", "Withdrawal": "Withdrawal 14-16",
       "Re-exposure": "Re-exposure 17-18"}


def mw_exact(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    x = np.r_[a, b]
    r = stats.rankdata(x)
    obs = r[:len(a)].sum()
    sums = np.array([r[list(c)].sum() for c in combinations(range(len(x)), len(a))])
    mu = sums.mean()
    p = float(np.mean(np.abs(sums - mu) >= abs(obs - mu) - 1e-9))
    u = obs - len(a) * (len(a) + 1) / 2
    return float(u), p, float(u / (len(a) * len(b)))


def key_of(m):                                   # 9669m_black -> 9669_black
    c, k = m.split("_", 1)
    return f"{c[:4]}_{k}"


# ------------------------------------------------------------------ N01
S10 = pd.read_csv(P / "analysis" / "posthoc" / "20261201" / "final" / "S10" / "out_step10" / "pr_licking_mouse_by_day.csv")
SM = pd.read_csv(P / "analysis" / "session_metrics.csv", dtype={"mouse": str})
SM = SM[SM.window == "full_session"].copy()
SM["key"] = SM["mouse"].map(key_of)
RW = SM.set_index(["key", "day"]).rewards
PT = pd.read_csv(P / "analysis" / "days" / "pr_table_days1-18.csv", dtype={"cage": str})
PT["key"] = PT.cage.str[:4] + "_" + PT["mouse"]
RL = PT.set_index(["key", "day"]).pr
rows = []
for r in S10.itertuples():
    k, d = r.mouse_key, int(r.day_index)
    rows.append(dict(mouse=k, group=GRP[k], day=d, bp_step10=r.pr_breakpoint, total_licks=r.total_lick_count,
                     bp_rewards_whole=RW.get((k, d), np.nan), RL_whole=RL.get((k, d), np.nan)))
MD = pd.DataFrame(rows)
MD.loc[(MD.group == "Passive") & MD.day.between(6, 10), ["bp_step10", "bp_rewards_whole", "RL_whole", "total_licks"]] = np.nan
VAR = {"bp_step10": "breakpoint = rewards, Step-10 table (day 13 = first 15:10)",
       "bp_rewards_whole": "breakpoint = rewards, whole session (day 13 = 20 min; user rule)",
       "RL_whole": "RequirementLast = rewards + 1, whole session (the routine's PR)"}
pm, tests = [], []
for v, desc in VAR.items():
    for ph, days in PH.items():
        g = MD[MD.day.isin(days)].groupby(["mouse", "group"])[v].mean().reset_index()
        for x in g.itertuples():
            pm.append(dict(variant=v, phase=ph, mouse=x.mouse, group=x.group, value=getattr(x, v)))
        a, p_ = g[g.group == "Active"][v].dropna(), g[g.group == "Passive"][v].dropna()
        u, p, auc = mw_exact(a, p_)
        tests.append(dict(variant=v, desc=desc, phase=ph, nA=len(a), nP=len(p_), med_A=a.median(), med_P=p_.median(),
                          mean_A=a.mean(), mean_P=p_.mean(), U=u, auc_A_gt_P=auc, p_exact=p,
                          p_bonferroni4=min(1.0, 4 * p)))
PM, T1 = pd.DataFrame(pm), pd.DataFrame(tests)
PM.to_csv(OUT / "N01_pr_phase_means.csv", index=False)
T1.to_csv(OUT / "N01_tests.csv", index=False)

# ------------------------------------------------------------------ N02
n2 = []
for ph, days in [("Post", PH["Post"]), ("Withdrawal", PH["Withdrawal"]), ("Re-exposure", PH["Re-exposure"])]:
    g = MD[MD.day.isin(days)].groupby("mouse").total_licks.mean()
    for pid in sorted(set(PAIR.values())):
        ms = [m for m, q in PAIR.items() if q == pid]
        a = [m for m in ms if GRP[m] == "Active"][0]
        p_ = [m for m in ms if GRP[m] == "Passive"][0]
        n2.append(dict(phase=ph, pair=pid, active=a, passive=p_, licks_A=g.get(a), licks_P=g.get(p_),
                       active_gt_passive=bool(g.get(a) > g.get(p_))))
N2 = pd.DataFrame(n2)
N2.to_csv(OUT / "N02_pairs.csv", index=False)

# ------------------------------------------------------------------ N05 (licks / min, Python LD-PY licks of the whole session)
SM["lpm"] = SM.licks / SM.duration_min
nat, mor = [4, 5, 14, 15, 16], [11, 12, 13, 17, 18]
n5 = []
for k in sorted(GRP):
    x = SM[SM.key == k]
    w, m = x[x.day.isin(nat)].lpm.mean(), x[x.day.isin(mor)].lpm.mean()
    n5.append(dict(mouse=k, group=GRP[k], lpm_natural=w, lpm_morphine=m, morphine_lower=bool(m < w)))
N5 = pd.DataFrame(n5)
for g in ("Active", "Passive"):
    d = N5[N5.group == g]
    k_ = int(d.morphine_lower.sum())
    N5.loc[N5.group == g, "sign_test_p_two_sided"] = stats.binomtest(k_, len(d), 0.5).pvalue
N5.to_csv(OUT / "N05_rates.csv", index=False)

# ------------------------------------------------------------------ N16
st = []
for d in (9, 16, 18):
    S = pd.read_csv(P / "analysis" / "days" / f"day{d}" / f"straub_day{d}.csv", dtype={"cage": str})
    for r in S.itertuples():
        k = f"{str(r.cage)[:4]}_{r.mouse}"
        st.append(dict(day=d, mouse=k, group=GRP[k], straub_pct=r.straub_final_pct, source=r.straub_final_source,
                       rule=getattr(r, "straub_rule", "")))
ST = pd.DataFrame(st)
w = ST.pivot(index="mouse", columns="day", values="straub_pct")
n16 = []
for g in ("Active", "Passive"):
    ms = [m for m in w.index if GRP[m] == g]
    for d1, d2 in [(9, 16), (16, 18), (9, 18)]:
        x = w.loc[ms, [d1, d2]].dropna()
        p = stats.wilcoxon(x[d1], x[d2], method="exact").pvalue if len(x) >= 2 and (x[d1] != x[d2]).any() else np.nan
        n16.append(dict(test="within", group=g, a=d1, b=d2, n=len(x), med_a=x[d1].median(), med_b=x[d2].median(), p=p))
for d in (9, 16, 18):
    a = w.loc[[m for m in w.index if GRP[m] == "Active"], d].dropna()
    b = w.loc[[m for m in w.index if GRP[m] == "Passive"], d].dropna()
    u, p, auc = mw_exact(a, b)
    n16.append(dict(test="between", group="A vs P", a=d, b=d, n=len(a) + len(b), med_a=a.median(), med_b=b.median(),
                    p=p, auc=auc))
N16 = pd.DataFrame(n16)
ST.to_csv(OUT / "N16_straub_values.csv", index=False)
N16.to_csv(OUT / "N16_straub_tests.csv", index=False)

pd.set_option("display.width", 220)
print(T1[["variant", "phase", "nA", "nP", "med_A", "med_P", "auc_A_gt_P", "p_exact", "p_bonferroni4"]].round(3).to_string())
print(N2.groupby("phase").active_gt_passive.agg(["sum", "count"]).to_string())
print(N5.round(2).to_string())
print(N16.round(3).to_string())

# ------------------------------------------------------------------ figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
C = {"Active": "#c0392b", "Passive": "#2c6fbb"}
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
v = "bp_rewards_whole"
for i, ph in enumerate(PH):
    for g, dx in (("Active", -0.15), ("Passive", 0.15)):
        y = PM[(PM.variant == v) & (PM.phase == ph) & (PM.group == g)].value
        ax[0].scatter(np.full(len(y), i + dx), y, color=C[g], s=36, zorder=3)
        ax[0].plot([i + dx - 0.1, i + dx + 0.1], [y.median()] * 2, color=C[g], lw=3)
    t = T1[(T1.variant == v) & (T1.phase == ph)].iloc[0]
    ax[0].text(i, ax[0].get_ylim()[1] if i else 50, f"p {t.p_exact:.3f}\nBonf {t.p_bonferroni4:.2f}", ha="center",
               va="bottom", fontsize=8.5)
ax[0].set_xticks(range(4), [LAB[p] for p in PH], fontsize=8.5)
ax[0].set_ylabel("PR breakpoint (rewards), phase mean")
ax[0].set_title("N01 PR breakpoint by phase (whole sessions)", loc="left", fontsize=11)
for g in ("Active", "Passive"):
    d = N5[N5.group == g]
    for r in d.itertuples():
        ax[1].plot([0, 1], [r.lpm_natural, r.lpm_morphine], color=C[g], marker="o", alpha=0.8)
ax[1].set_xticks([0, 1], ["natural reward days\n4-5, 14-16", "morphine days\n11-13, 17-18"])
ax[1].set_ylabel("licks / min (Python, whole session)")
ax[1].set_title("N05 licks / min, natural reward vs morphine", loc="left", fontsize=11)
for g, dx in (("Active", -0.12), ("Passive", 0.12)):
    for m in [m for m in w.index if GRP[m] == g]:
        ax[2].plot(np.array([0, 1, 2]) + dx, w.loc[m, [9, 16, 18]].values, color=C[g], marker="o", alpha=0.7)
ax[2].set_xticks([0, 1, 2], ["day 9 (Yoked)", "day 16 (Withdrawal)", "day 18 (Re-exposure)"])
ax[2].set_ylabel("Straub tail % (routine final value, day rules)")
ax[2].set_title("N16 Straub tail", loc="left", fontsize=11)
for a_ in ax:
    a_.spines[["top", "right"]].set_visible(False)
fig.suptitle("November-deck analyses on the new cohort (red = Active group, blue = Passive group; mouse = point)",
             x=0.01, ha="left", fontsize=11.5)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(OUT / "N_nov.png", dpi=120)
print(OUT / "N_nov.png")
