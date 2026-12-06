# -*- coding: utf-8 -*-
r"""n05_v2_day13_first15m10s.py - N05 (licks / min, natural-reward days vs morphine days) again, with the user's DAY-13
rule (2026-12-05, Claude; post-hoc deck D1 v3 fix).

Why: the original N05 (N_nov\n01_n02_n05_n16.py, block N05; output N_nov\N05_rates.csv, kept unchanged) used the
session_metrics window 'full_session' on every day, so day 13 (the only 20-min session) counted licks over the whole
20.17 min. The user's rule (11-26; PROJECT_KNOWLEDGE_IMPORTANT.md star 8): day 13 PR = the whole session, every other
measure (licks, rewards, pupil, peri-reward, assays) = the first 15:10.

What this does (read only: analysis\session_metrics.csv, cohort_manifest.csv, N_nov\N05_rates.csv):
  MAIN  = session_metrics window 'first_15m10s' on every day (the 15:10 window everywhere; on days other than 13 it equals
          the auto-stopped 910-s session except for licks after 910 s: day 17 only, <= 0.13 /min)
  VAR_D13ONLY = only day 13 changed to 'first_15m10s', every other day 'full_session' as the original N05
  licks / min = licks / duration_min of that window (the original N05 formula); natural-reward days 4-5, 14-16 vs morphine
  days 11-13, 17-18, mean of the days per mouse; mouse = unit; exact two-sided sign test per group (scipy binomtest),
  as the original.
Writes only into this folder: N05_v2_rates.csv (MAIN, same columns as N05_rates.csv), N05_v2_old_vs_new.csv,
N05_v2_day13_per_mouse.csv, N05_v2.png. The README.md of this folder explains it.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

P = Path(r"<PROJECT_ROOT>")
OUT = Path(__file__).resolve().parent
NNOV = OUT.parent
MAN = pd.read_csv(P / "cohort_manifest.csv", dtype=str)
GRP = dict(zip(MAN.mouse_key, MAN.group))
NAT, MOR = [4, 5, 14, 15, 16], [11, 12, 13, 17, 18]


def key_of(m):                                   # 9669m_black -> 9669_black
    c, k = m.split("_", 1)
    return f"{c[:4]}_{k}"


SM = pd.read_csv(P / "analysis" / "session_metrics.csv", dtype={"mouse": str})
SM["key"] = SM["mouse"].map(key_of)
SM["lpm"] = SM.licks / SM.duration_min
FULL, F15 = SM[SM.window == "full_session"], SM[SM.window == "first_15m10s"]
assert len(FULL) == len(F15) == 144, (len(FULL), len(F15))
assert (F15.duration_min.round(2) == 15.17).all(), F15.duration_min.unique()
assert set(FULL[FULL.day == 13].duration_min.round(2)) == {20.17}, FULL[FULL.day == 13].duration_min.unique()
VARS = {"main_first15m10s_all_days": F15,
        "day13_only_first15m10s": pd.concat([FULL[FULL.day != 13], F15[F15.day == 13]]),
        "old_full_session": FULL}


def n05(S):
    rows = []
    for k in sorted(GRP):
        x = S[S.key == k]
        assert sorted(x[x.day.isin(NAT + MOR)].day.tolist()) == sorted(NAT + MOR), (k, x.day.tolist())
        w, m = x[x.day.isin(NAT)].lpm.mean(), x[x.day.isin(MOR)].lpm.mean()
        rows.append(dict(mouse=k, group=GRP[k], lpm_natural=w, lpm_morphine=m, morphine_lower=bool(m < w)))
    D = pd.DataFrame(rows)
    for g in ("Active", "Passive"):
        d = D[D.group == g]
        D.loc[D.group == g, "sign_test_p_two_sided"] = stats.binomtest(int(d.morphine_lower.sum()), len(d), 0.5).pvalue
    return D


R = {v: n05(S) for v, S in VARS.items()}
old_file = pd.read_csv(NNOV / "N05_rates.csv")
# the 'old_full_session' rebuild must equal the kept original N05 file (the same formula and data)
m_ = old_file.merge(R["old_full_session"], on=["mouse", "group"], suffixes=("_file", "_rebuilt"))
for c in ("lpm_natural", "lpm_morphine", "sign_test_p_two_sided"):
    assert np.allclose(m_[f"{c}_file"], m_[f"{c}_rebuilt"], atol=1e-9), c
main = R["main_first15m10s_all_days"]
main.to_csv(OUT / "N05_v2_rates.csv", index=False)

cmp_ = main[["mouse", "group"]].copy()
for v, lab in (("old_full_session", "old"), ("main_first15m10s_all_days", "new"), ("day13_only_first15m10s", "d13only")):
    for c in ("lpm_natural", "lpm_morphine", "morphine_lower", "sign_test_p_two_sided"):
        cmp_[f"{c}_{lab}"] = R[v][c].values
cmp_["morphine_new_minus_old"] = cmp_.lpm_morphine_new - cmp_.lpm_morphine_old
cmp_["natural_new_minus_old"] = cmp_.lpm_natural_new - cmp_.lpm_natural_old
cmp_["d13only_minus_new_morphine"] = cmp_.lpm_morphine_d13only - cmp_.lpm_morphine_new
cmp_.to_csv(OUT / "N05_v2_old_vs_new.csv", index=False)

d13 = FULL[FULL.day == 13][["key", "licks", "duration_min", "lpm"]].merge(
    F15[F15.day == 13][["key", "licks", "duration_min", "lpm"]], on="key", suffixes=("_whole20min", "_first15m10s"))
d13.insert(1, "group", d13.key.map(GRP))
d13 = d13.rename(columns={"key": "mouse"}).sort_values(["group", "mouse"])
d13.to_csv(OUT / "N05_v2_day13_per_mouse.csv", index=False)

# other days: how far the two windows are apart (the README quotes it)
dd = FULL.set_index(["key", "day"]).lpm - F15.set_index(["key", "day"]).lpm
other = dd[dd.index.get_level_values(1).isin([d for d in NAT + MOR if d != 13])].abs()
print("max |full - first15m10s| licks/min on the N05 days other than 13:", round(float(other.max()), 3),
      "at", other.idxmax())

pd.set_option("display.width", 220)
print(cmp_.round(3).to_string())
print(d13.round(3).to_string())

# ------------------------------------------------------------------ figure (style of the N05 panel of N_nov.png)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
C = {"Active": "#C0392B", "Passive": "#2E6DB4"}          # the binding deck colours (N_nov.png had #2c6fbb for Passive)
fig, ax = plt.subplots(figsize=(6.0, 5.4))
for g, lab in (("Active", "Active"), ("Passive", "Passive group")):
    d = main[main.group == g]
    for i, r in enumerate(d.itertuples()):
        ax.plot([0, 1], [r.lpm_natural, r.lpm_morphine], color=C[g], marker="o", ms=7, lw=2, alpha=0.85,
                label=f"{lab} (n = {len(d)})" if i == 0 else None)
ax.set_xticks([0, 1], ["natural reward days\n4-5, 14-16", "morphine days\n11-13, 17-18"], fontsize=12)
ax.set_xlim(-0.25, 1.25)
ax.set_ylabel("licks / min (session_metrics licks, first 15:10)", fontsize=12)
ax.tick_params(axis="y", labelsize=11)
ax.set_title("N05 licks / min: natural reward vs morphine days\n(day 13 = first 15:10; mouse = line, mean of its days)",
             loc="left", fontsize=12)
ax.legend(loc="upper center", fontsize=11, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "N05_v2.png", dpi=150)
print("saved", OUT / "N05_v2.png")
