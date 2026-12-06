# PORT_SOURCE: analysis\posthoc\20261201\FXD\code\fx_assemble.py sha256=31aa928d4fc375a5b7c2328530d5674a16d9cf06c64cc93034c59d91543034ab (agent G; unchanged); copied 2026-12-02 by agent J
# PORT NOTES (agent J, previous cohort): only the FX01 part of G's assembler (tables + the figure, unchanged logic),
#   plus PORT J tables: the window / published-definition sensitivities and the N01 reproduction; outputs
#   PREV_new_methods\FX01; figure texts give the previous cohort's floors (6 vs 8 MWU 0.00067; 6 families 0.031).
r"""fx_assemble.py (agent J copy) - FX01 tables and figure for the previous cohort from the mouse-level tests
(fx_jobs.py) and the MATLAB mixed models (fx_lmm_batch.m). Writes only into PREV_new_methods\FX01.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fxd_common as C
import fx_tests as T

D = C.DATA
J = pd.read_csv(D / "lmm_jobs.csv")
MT = pd.read_csv(D / "mouse_tests_all.csv")
MP = pd.read_csv(D / "mouse_phase_all.csv")
AN = pd.read_csv(D / "lmm" / "lmm_anova.csv")
CO = pd.read_csv(D / "lmm" / "lmm_contrasts.csv")
RE = pd.read_csv(D / "lmm" / "lmm_randeff.csv")
FI = pd.read_csv(D / "lmm" / "lmm_fitinfo.csv")
man = C.load_manifest()
GRP = dict(zip(man.mouse_key, man.group))


def ap_table(job, agg="mean"):
    """mouse-level Active vs Passive per phase + LMM A / B / C contrasts for one job."""
    m = MT[(MT.job_id == job) & (MT["aggregate"] == agg) & (MT.test == "Active vs Passive")].copy()
    out = m[["phase", "n_A", "n_P", "mean_A", "mean_P", "median_A", "median_P", "p_MWU_exact", "p_min_possible",
             "pairs_n", "pairs_A_gt_P", "p_pairs_signrank"]].copy()
    for mod in ("A", "B", "C"):
        c = CO[(CO.job_id == job) & (CO.model == mod) & (CO.contrast == "Active-Passive")][["phase", "estimate", "SE", "DF2", "p"]]
        c = c.rename(columns={"estimate": f"LMM{mod}_A_minus_P", "SE": f"LMM{mod}_SE", "DF2": f"LMM{mod}_DF", "p": f"LMM{mod}_p"})
        out = out.merge(c, on="phase", how="left")
    out.insert(0, "job_id", job)
    return out


def change_table(job, agg="mean"):
    m = MT[(MT.job_id == job) & (MT["aggregate"] == agg) & MT.test.str.contains("Pre")].copy()
    rows = []
    for _, r in m.iterrows():
        if "within group" in r.test:
            c = CO[(CO.job_id == job) & (CO.model == "A") & CO.contrast.str.startswith("phase-") &
                   (CO.phase == r.phase) & (CO.group == r.group)]
            rows.append({"job_id": job, "test": r.test, "phase": r.phase, "group": r.group,
                         "mouse_mean_change": r.mean_A if r.group == "Active" else r.mean_P,
                         "mice_up": r.n_up, "n_mice": r.n_A if r.group == "Active" else r.n_P,
                         "p_mouse_signrank_exact": r.p_signrank_exact, "p_min_possible": r.p_min_possible,
                         "LMMA_estimate": c.estimate.iloc[0] if len(c) else np.nan, "LMMA_DF": c.DF2.iloc[0] if len(c) else np.nan,
                         "LMMA_p": c.p.iloc[0] if len(c) else np.nan})
        else:
            c = CO[(CO.job_id == job) & (CO.model == "A") & CO.contrast.str.startswith("(A-P) change") & (CO.phase == r.phase)]
            rows.append({"job_id": job, "test": r.test, "phase": r.phase, "group": "A vs P",
                         "mouse_mean_change": r.mean_A - r.mean_P, "mice_up": np.nan, "n_mice": r.n_A + r.n_P,
                         "p_mouse_signrank_exact": np.nan, "p_mouse_MWU_exact": r.p_MWU_exact, "p_min_possible": r.p_min_possible,
                         "LMMA_estimate": c.estimate.iloc[0] if len(c) else np.nan, "LMMA_DF": c.DF2.iloc[0] if len(c) else np.nan,
                         "LMMA_p": c.p.iloc[0] if len(c) else np.nan})
    return pd.DataFrame(rows)


def anova_table(job):
    a = AN[(AN.job_id == job) & (AN.term != "(Intercept)")].copy()
    return a


def randeff_table(job):
    r = RE[RE.job_id == job].copy()
    res = r[r.grouping == "Residual"].set_index("model").SD
    r["SD_over_residual"] = [sd / res.get(m, np.nan) for sd, m in zip(r.SD, r.model)]
    r["singular"] = (r.grouping != "Residual") & (r.SD_over_residual < 1e-3)
    return r


# ====================================================================== FX01
out = C.FXD / "FX01"
out.mkdir(parents=True, exist_ok=True)
summ, chg, anv, rnd, mpv = [], [], [], [], []
for o in T.OUTCOMES:
    job = f"FX01|{o}|primary"
    t = ap_table(job)
    t.insert(1, "outcome", o)
    summ.append(t)
    c = change_table(job)
    c.insert(1, "outcome", o)
    chg.append(c)
    a = anova_table(job)
    a.insert(1, "outcome", o)
    anv.append(a)
    r = randeff_table(job)
    r.insert(1, "outcome", o)
    rnd.append(r)
    v = MP[(MP.job_id == job) & (MP["aggregate"] == "mean")].copy()
    v.insert(1, "outcome", o)
    mpv.append(v)
summ = pd.concat(summ, ignore_index=True)
chg = pd.concat(chg, ignore_index=True)
anv = pd.concat(anv, ignore_index=True)
rnd = pd.concat(rnd, ignore_index=True)
mpv = pd.concat(mpv, ignore_index=True)
summ.to_csv(out / "fx01_group_by_phase_mouse_vs_lmm.csv", index=False)
chg.to_csv(out / "fx01_change_from_pre_mouse_vs_lmm.csv", index=False)
anv.to_csv(out / "fx01_lmm_anova_satterthwaite.csv", index=False)
rnd.to_csv(out / "fx01_lmm_random_effects.csv", index=False)
mpv.to_csv(out / "fx01_mouse_phase_means.csv", index=False)
FI[FI.job_id.str.startswith("FX01")].to_csv(out / "fx01_lmm_fitinfo.csv", index=False)
pd.concat([ap_table("FX01|pupil_frame|primary").assign(sessions="all"),
           ap_table("FX01|pupil_frame|without_noisy").assign(sessions="without >= 10 %-out sessions")],
          ignore_index=True).to_csv(out / "fx01_pupil_with_vs_without_noisy.csv", index=False)
# PORT J: window (780 s vs whole) and published-definition sensitivities
sens = {"PR RequirementLast whole session (primary)": "FX01|PR_RL|primary",
        "PR RequirementLast first 780 s": "FX01|PR_RL_780|window",
        "licks/min frame-sampled first 780 s (primary)": "FX01|lpm_frame|primary",
        "licks/min frame-sampled whole session (published)": "FX01|lpm_frame_whole|published",
        "licks/min Python-logged first 780 s (LD-PY)": "FX01|lpm_py_780|LDPY",
        "pupil frame mean first 780 s (primary)": "FX01|pupil_frame|primary",
        "pupil whole session (published table)": "FX01|pupil_frame_whole|published"}
pd.concat([ap_table(j).assign(measure=k) for k, j in sens.items()], ignore_index=True).to_csv(
    out / "fx01_window_and_definition_sensitivity.csv", index=False)
# PORT J: N01 reproduction (Nov deck: rewards = max Trial, Pre 4-5, phase mean; medians A / P and exact MWU)
n01 = pd.concat([ap_table("N01|PR_rewards|pre45").assign(definition="rewards (max Trial), Pre 4-5, phase mean"),
                 ap_table("N01|PR_RL|pre45").assign(definition="RequirementLast, Pre 4-5, phase mean"),
                 ap_table("FX01|PR_RL|primary").assign(definition="RequirementLast, Pre 3-5, phase mean (FX01 primary)")],
                ignore_index=True)
pub = {"Pre": (24.5, 25.3, 0.85), "Post": (29.5, 19.0, 0.0007), "Withdrawal": (23.5, 29.7, 0.008),
       "Re-exposure": (31.5, 14.0, 0.001)}
n01["published_median_A"] = n01.phase.map(lambda p: pub.get(p, (np.nan,) * 3)[0])
n01["published_median_P"] = n01.phase.map(lambda p: pub.get(p, (np.nan,) * 3)[1])
n01["published_p"] = n01.phase.map(lambda p: pub.get(p, (np.nan,) * 3)[2])
n01.to_csv(out / "fx01_N01_reproduction.csv", index=False)

fig, axes = plt.subplots(2, 3, figsize=(17, 9.5), dpi=150)
for ax, o in zip(axes.ravel(), T.OUTCOMES):
    col, days, phases, unit, note = T.OUTCOMES[o]
    v = mpv[mpv.outcome == o].pivot(index="mouse_key", columns="phase", values="value")
    v = v.reindex(columns=[p for p in C.PHASES if p in v.columns])
    x = np.arange(len(v.columns))
    for mk, row in v.iterrows():
        g = GRP[mk]
        ax.plot(x + (-0.06 if g == "Active" else 0.06), row.values, "-o", color=C.COL[g], alpha=0.35, lw=1, ms=4)
    for g in ("Active", "Passive"):
        gm = v[[GRP[m] == g for m in v.index]].mean()
        ax.plot(x, gm.values, "-o", ms=7, color=C.COL[g], lw=3, label=f"{g} (n = {int(v[[GRP[m] == g for m in v.index]].notna().any(axis=1).sum())})")
    s = summ[summ.outcome == o].set_index("phase")
    ymax = np.nanmax(v.values)
    for i, p in enumerate(v.columns):
        if p in s.index and np.isfinite(s.loc[p, "p_MWU_exact"]):
            lmm_p = s.loc[p, "LMMA_p"] if np.isfinite(s.loc[p, "LMMA_p"]) else s.loc[p, "LMMC_p"]
            tag = "A" if np.isfinite(s.loc[p, "LMMA_p"]) else "C"
            ax.text(i, ymax * 1.04, f"MWU {C.fmt_p(s.loc[p, 'p_MWU_exact'])}\nLMM{tag} {C.fmt_p(lmm_p)}", ha="center",
                    va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels([C.PHASE_NAME_USER[p].replace(" (", "\n(") for p in v.columns], fontsize=8)
    ax.set_ylim(top=ymax * 1.22)
    ax.set_title(f"{unit}", fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
fig.suptitle("FX01 PREVIOUS cohort (Dec 2025, 6 Active + 8 Passive; 7 Passive from day 14): mouse phase means (thin = mice; "
             "thick = group mean). Exact Mann-Whitney on mouse means (6 vs 8: p >= 0.00067)\nand the LMM y ~ phase*group + "
             "(1|mouse) + (1|pair = yoke family) Active - Passive contrast (Satterthwaite). Passive days 6-10: PR / licks NaN "
             "(P09). Licks / pupil: first 780 s", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(out / "fx01_mouse_vs_lmm.png", facecolor="white")
plt.close(fig)
print("assembled FX01 (previous cohort)")
