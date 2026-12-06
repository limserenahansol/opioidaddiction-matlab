# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m03_new2_assemble.py - NEW2: combined-cohort mixed models (MATLAB output of m02_lmm_batch.m) next to the mouse-level
tests, 22 mice. Mouse = unit; cohort = stratum. Exploratory.

Mouse-level tests per job x phase (one value per mouse x phase = mean of its days):
  per cohort   exact Mann-Whitney Active vs Passive (prev 6 v 8 / 6 v 7 from day 14; new 4 v 4; pupil new 3 v 3), AUC;
               pairs: previous = Active - median of its family's Passive mice (6 families, 5 from day 14), new = the 4
               pairs; exact signed-rank
  pooled       stratified exact Wilcoxon (van Elteren weights; labels permuted WITHIN cohort; all relabellings);
               stratified AUC; pairs A > P out of 10 (9 from day 14), exact sign test
  change from Pre (within group): per cohort and pooled exact signed-rank (all mice of the group); A vs P on the change
               per cohort (MWU) and pooled (van Elteren)
'driver' = which cohort carries an Active-vs-Passive result: both / previous only / new only / pooling only / none /
directions differ (per-cohort exact p < 0.05; new-cohort floor 0.029, new pupil floor 0.10).
Output: COMBINED\NEW2\ (NEW2_side_by_side.csv, NEW2_mouse_tests.csv, NEW2_change_from_pre.csv, NEW2_lmm_*.csv,
NEW2_mouse_phase_means.csv, NEW2_forest.png, NEW2_mouse_values.png, README.md)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

T0 = time.time()
OUTD = C.OUT / "NEW2"
D = OUTD / "data"
JOBS = pd.read_csv(D / "lmm_jobs.csv")
MP = pd.read_csv(D / "mouse_phase.csv")
MP["value"] = MP.value.round(9)          # float noise (e.g. pupil % of own Pre = 0 +- 1e-15) must not create ranks
AN = pd.read_csv(D / "lmm" / "lmm_anova.csv")
CO = pd.read_csv(D / "lmm" / "lmm_contrasts.csv")
RE = pd.read_csv(D / "lmm" / "lmm_randeff.csv")
FI = pd.read_csv(D / "lmm" / "lmm_fitinfo.csv")
LAB = dict(zip(JOBS.job_id, JOBS.label))


def pair_diffs(z, coh):
    """Active - Passive per yoke family (previous: Active - median of the family's Passive mice)."""
    out = []
    for fam, g in z[z.cohort == coh].groupby("family_active"):
        a = g[g.group == "Active"].value.dropna()
        b = g[g.group == "Passive"].value.dropna()
        if len(a) == 1 and len(b) >= 1:
            out.append(float(a.iloc[0] - np.median(b)))
    return np.asarray(out, float)


def driver(pp, pn, sp, sn, ppool):
    sig_p, sig_n = (pp < 0.05) if np.isfinite(pp) else False, (pn < 0.05) if np.isfinite(pn) else False
    if np.isfinite(sp) and np.isfinite(sn) and sp != 0 and sn != 0 and np.sign(sp) != np.sign(sn):
        if sig_p or sig_n:
            return "directions differ (" + ("previous" if sig_p else "new") + " p < 0.05)"
        return "directions differ (n.s.)"
    if sig_p and sig_n:
        return "both cohorts"
    if sig_p:
        return "previous only (new same direction, n.s.)"
    if sig_n:
        return "new only (previous same direction, n.s.)"
    if np.isfinite(ppool) and ppool < 0.05:
        return "pooling only (neither cohort alone)"
    return "none"


def rests_on(rec):
    """For a pooled stratified p < 0.05: is it carried by both cohorts? both alone p < 0.05 -> 'both (each alone)';
    both per-cohort AUCs on the same side of 0.5 by >= 0.1 -> 'both directions agree'; otherwise the cohort whose AUC is
    away from 0.5 ('rests on previous' / 'rests on new')."""
    pp = rec["pooled_p_strat_exact"]
    if not np.isfinite(pp) or pp >= 0.05:
        return ""
    if rec["prev_p_MWU"] < 0.05 and rec["new_p_MWU"] < 0.05:
        return "both (each cohort alone p < 0.05)"
    ap, an = rec["prev_AUC"], rec["new_AUC"]
    if np.isfinite(ap) and np.isfinite(an) and ((ap >= 0.6 and an >= 0.6) or (ap <= 0.4 and an <= 0.4)):
        return f"both directions agree (AUC prev {ap:.2f}, new {an:.2f})"
    return ("rests on previous" if abs(ap - 0.5) > abs(an - 0.5) else "rests on new") + f" (AUC prev {ap:.2f}, new {an:.2f})"


rows, chg = [], []
for jid, zj in MP.groupby("job_id", sort=False):
    for ph in C.PHASES:
        z = zj[zj.phase == ph]
        if z.empty:
            continue
        rec = dict(job_id=jid, measure=LAB[jid], phase=ph)
        strata = []
        for coh in C.COHORTS:
            a = z[(z.cohort == coh) & (z.group == "Active")].value.to_numpy(float)
            b = z[(z.cohort == coh) & (z.group == "Passive")].value.to_numpy(float)
            r = C.mwu_exact(a, b)
            pdif = pair_diffs(z, coh)
            sr = C.signrank_exact(pdif)
            rec.update({f"{coh}_n_A": r["n_a"], f"{coh}_n_P": r["n_b"], f"{coh}_mean_A": np.mean(a) if len(a) else np.nan,
                        f"{coh}_mean_P": np.mean(b) if len(b) else np.nan,
                        f"{coh}_median_A": np.median(a) if len(a) else np.nan, f"{coh}_median_P": np.median(b) if len(b) else np.nan,
                        f"{coh}_diff_means": (np.mean(a) - np.mean(b)) if len(a) and len(b) else np.nan,
                        f"{coh}_AUC": r["AUC"], f"{coh}_p_MWU": r["p"], f"{coh}_p_floor": r["p_min"],
                        f"{coh}_pairs_n": len(pdif), f"{coh}_pairs_A_gt_P": int((pdif > 0).sum()), f"{coh}_p_pairs": sr["p"]})
            strata.append((a, b))
        ve = C.van_elteren(strata)
        npos = rec["prev_pairs_A_gt_P"] + rec["new_pairs_A_gt_P"]
        npr = rec["prev_pairs_n"] + rec["new_pairs_n"]
        rec.update(pooled_AUC_strat=ve["AUC_strat"], pooled_p_strat_exact=ve["p"], pooled_p_floor=ve["p_min"],
                   pooled_relabellings=ve["n_relabellings"], pooled_pairs=f"{npos}/{npr}",
                   pooled_p_sign=C.sign_test(npos, npr) if npr else np.nan)
        rec["driver"] = driver(rec["prev_p_MWU"], rec["new_p_MWU"], rec["prev_diff_means"], rec["new_diff_means"],
                               rec["pooled_p_strat_exact"])
        rec["pooled_rests_on"] = rests_on(rec)
        if jid.startswith("NEW2|pupil_pct_pre") and ph == "Pre":
            rec["driver"] = rec["pooled_rests_on"] = "Pre = 0 by construction (reference of the % measure)"
        rows.append(rec)
        # change from Pre
        if ph == "Pre" or "Pre" not in set(zj.phase):
            continue
        w = zj.pivot_table(index=["cohort", "mouse_key", "group"], columns="phase", values="value").reset_index()
        if ph not in w:
            continue
        w["chg"] = w[ph] - w["Pre"]
        c = dict(job_id=jid, measure=LAB[jid], phase=ph)
        strata = []
        for coh in C.COHORTS:
            for g in ("Active", "Passive"):
                v = w[(w.cohort == coh) & (w.group == g)].chg.dropna().to_numpy(float)
                s = C.signrank_exact(v)
                c.update({f"{coh}_{g}_n": len(v), f"{coh}_{g}_median_chg": np.median(v) if len(v) else np.nan,
                          f"{coh}_{g}_n_up": int((v > 0).sum()), f"{coh}_{g}_p_signrank": s["p"]})
            a = w[(w.cohort == coh) & (w.group == "Active")].chg.to_numpy(float)
            b = w[(w.cohort == coh) & (w.group == "Passive")].chg.to_numpy(float)
            c[f"{coh}_AvsP_chg_p_MWU"] = C.mwu_exact(a, b)["p"]
            strata.append((a, b))
        for g in ("Active", "Passive"):
            v = w[w.group == g].chg.dropna().to_numpy(float)
            s = C.signrank_exact(v)
            c.update({f"pooled_{g}_n": len(v), f"pooled_{g}_median_chg": np.median(v) if len(v) else np.nan,
                      f"pooled_{g}_n_up": int((v > 0).sum()), f"pooled_{g}_p_signrank": s["p"]})
        ve = C.van_elteren(strata)
        c.update(pooled_AvsP_chg_AUC_strat=ve["AUC_strat"], pooled_AvsP_chg_p_strat=ve["p"])
        chg.append(c)
MT = pd.DataFrame(rows)
CH = pd.DataFrame(chg)

# ------------------------------------------------------------------------------------------------ LMM pieces
def con(jid, model, phase, cohort="common", contrast="Active-Passive"):
    z = CO[(CO.job_id == jid) & (CO.model == model) & (CO.phase == phase) & (CO.cohort == cohort) & (CO.contrast == contrast)]
    if z.empty:
        return dict(est=np.nan, se=np.nan, df=np.nan, p=np.nan)
    r = z.iloc[0]
    return dict(est=r.estimate, se=r.SE, df=r.DF2, p=r.p)


def anova_term(jid, model, parts):
    z = AN[(AN.job_id == jid) & (AN.model == model)]
    for r in z.itertuples():
        if set(str(r.term).split(":")) == set(parts):
            return dict(F=r.F, df1=r.DF1, df2=r.DF2, p=r.p)
    return dict(F=np.nan, df1=np.nan, df2=np.nan, p=np.nan)


SB = MT.copy()
for i, r in SB.iterrows():
    for m in ("A", "B", "S", "C"):
        c = con(r.job_id, m, r.phase)
        SB.loc[i, f"LMM_{m}_AminusP"] = c["est"]
        SB.loc[i, f"LMM_{m}_SE"] = c["se"]
        SB.loc[i, f"LMM_{m}_df"] = c["df"]
        SB.loc[i, f"LMM_{m}_p"] = c["p"]
    for coh in ("prev", "new", "new-prev", "mean of cohorts"):
        cn = "(A-P) new - prev" if coh == "new-prev" else "Active-Passive"
        c = con(r.job_id, "H", r.phase, coh, cn)
        tag = {"prev": "prev", "new": "new", "new-prev": "diff", "mean of cohorts": "mean"}[coh]
        SB.loc[i, f"LMM_H_{tag}_est"] = c["est"]
        SB.loc[i, f"LMM_H_{tag}_SE"] = c["se"]
        SB.loc[i, f"LMM_H_{tag}_p"] = c["p"]
het = []
for jid in JOBS.job_id:
    h1 = anova_term(jid, "H", ["group", "cohort"])
    h2 = anova_term(jid, "H", ["phase", "group", "cohort"])
    gx = anova_term(jid, "A", ["phase", "group"])
    sx = anova_term(jid, "S", ["sex"])
    ch = anova_term(jid, "A", ["cohort"])
    het.append(dict(job_id=jid, measure=LAB[jid],
                    A_phase_x_group_F=gx["F"], A_phase_x_group_df=f"{gx['df1']:.0f}, {gx['df2']:.1f}" if np.isfinite(gx["F"]) else "",
                    A_phase_x_group_p=gx["p"], A_cohort_F=ch["F"], A_cohort_p=ch["p"],
                    H_group_x_cohort_F=h1["F"], H_group_x_cohort_p=h1["p"],
                    H_phase_x_group_x_cohort_F=h2["F"], H_phase_x_group_x_cohort_df=f"{h2['df1']:.0f}, {h2['df2']:.1f}" if np.isfinite(h2["F"]) else "",
                    H_phase_x_group_x_cohort_p=h2["p"], S_sex_F=sx["F"], S_sex_p=sx["p"],
                    AIC_A=FI[(FI.job_id == jid) & (FI.model == "A")].AIC.min(),
                    AIC_H=FI[(FI.job_id == jid) & (FI.model == "H")].AIC.min()))
HET = pd.DataFrame(het)
RE_w = RE.pivot_table(index=["job_id", "model"], columns="grouping", values="SD").reset_index()
RE_w["singular_terms"] = RE_w.apply(lambda r: "; ".join(g for g in ("mouse", "pair", "mousephase") if g in RE_w.columns
                                                         and np.isfinite(r.get(g, np.nan)) and r.get(g) < 1e-6), axis=1)

# ------------------------------------------------------------------------------------------------ write tables
MT.to_csv(OUTD / "NEW2_mouse_tests.csv", index=False)
CH.to_csv(OUTD / "NEW2_change_from_pre.csv", index=False)
SB.to_csv(OUTD / "NEW2_side_by_side.csv", index=False)
HET.to_csv(OUTD / "NEW2_lmm_heterogeneity_and_terms.csv", index=False)
CO.to_csv(OUTD / "NEW2_lmm_contrasts.csv", index=False)
AN.to_csv(OUTD / "NEW2_lmm_anova.csv", index=False)
RE_w.to_csv(OUTD / "NEW2_lmm_random_effects.csv", index=False)
FI.to_csv(OUTD / "NEW2_lmm_fitinfo.csv", index=False)
MP.to_csv(OUTD / "NEW2_mouse_phase_means.csv", index=False)

# ------------------------------------------------------------------------------------------------ figures
MAIN = ["NEW2|PR_RL_780|780s", "NEW2|PR_RL|whole", "NEW2|lpm_780|780s", "NEW2|bout_starts_780|780s",
        "NEW2|pupil_pct_pre|780s", "NEW2|TI_s|assay", "NEW2|TST_pct|assay", "NEW2|HOT_pct|assay"]
fig, axes = plt.subplots(2, 4, figsize=(21, 9), dpi=130)
for ax, jid in zip(axes.ravel(), MAIN):
    z = SB[SB.job_id == jid].reset_index(drop=True)
    y = np.arange(len(z))[::-1]
    for k, (tag, colr, off, lab) in enumerate((("prev", "#555555", 0.22, "previous (H model)"), ("new", "#B9770E", 0.0, "new (H model)"),
                                               ("A", "k", -0.22, "pooled (model A)"))):
        if tag == "A":
            est, se = z.LMM_A_AminusP, z.LMM_A_SE
        else:
            est, se = z[f"LMM_H_{tag}_est"], z[f"LMM_H_{tag}_SE"]
        ax.errorbar(est, y + off, xerr=1.96 * se, fmt="o" if tag != "A" else "D", color=colr, ms=5, capsize=2, lw=1.2,
                    label=lab)
    ax.axvline(0, color="#BBBBBB", lw=1)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{p}\nstrat p {C.fp(q)}" for p, q in zip(z.phase, z.pooled_p_strat_exact)], fontsize=7.5)
    ax.set_title(LAB[jid], fontsize=9.5)
    ax.set_xlabel("Active - Passive (95 % CI, Satterthwaite SE x 1.96)", fontsize=8)
axes[0, 0].legend(fontsize=7, frameon=False, loc="lower right")
fig.suptitle("NEW2: Active - Passive per phase - previous and new cohort (model H) and pooled (model A: phase*group + cohort "
             "+ (1|mouse) + (1|pair)); y labels: stratified exact mouse-level p (labels permuted within cohort)", fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUTD / "NEW2_forest.png", facecolor="white")
plt.close(fig)

fig, axes = plt.subplots(2, 4, figsize=(21, 9), dpi=130)
for ax, jid in zip(axes.ravel(), MAIN):
    z = MP[MP.job_id == jid]
    phs = [p for p in C.PHASES if p in set(z.phase)]
    for i, ph in enumerate(phs):
        for coh, dx in (("prev", -0.2), ("new", 0.2)):
            for g, gx in (("Active", -0.07), ("Passive", 0.07)):
                v = z[(z.phase == ph) & (z.cohort == coh) & (z.group == g)].value
                ax.scatter(np.full(len(v), i + dx + gx), v, s=18, marker=C.CMARK[coh], color=C.COL[g],
                           edgecolor="k" if coh == "new" else "none", lw=0.5, alpha=0.85)
    ax.set_xticks(range(len(phs)))
    ax.set_xticklabels(phs, fontsize=8)
    ax.set_title(LAB[jid], fontsize=9.5)
ax0 = axes[0, 0]
for g in ("Active", "Passive"):
    for coh in C.COHORTS:
        ax0.scatter([], [], marker=C.CMARK[coh], color=C.COL[g], edgecolor="k" if coh == "new" else "none",
                    label=f"{g} {coh}")
ax0.legend(fontsize=7, frameon=False)
fig.suptitle("NEW2: mouse x phase means (left of each phase = previous cohort circles, right = new cohort squares)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUTD / "NEW2_mouse_values.png", facecolor="white")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ README
L = ["agent M, 2026-12-02. **탐색 분석.** 코드 `tools\\posthoc\\port_py\\M\\m02_new2_jobs.py` → `m02_lmm_batch.m` (MATLAB R2026b fitlme, REML, "
     "Satterthwaite) → `m03_new2_assemble.py`. 입력 `COMBINED\\P07\\combined_mouse_day.csv`. 결정 `COMBINED\\DECISIONS_20261202.md`.",
     "",
     "## 모델",
     "- A (요청): `y ~ phase*group + cohort + (1|mouse) + (1|pair)` (pair = yoke family, 10개). B = A + (1|mouse:phase). S = A + sex. "
     "H = `phase*group*cohort` (코호트별 효과와 코호트 차이). C = pair 없이.",
     "- protocol 차이는 모두 코호트 안에서 상수라 cohort 항과 같음 (따로 넣을 수 없음). 성별은 코호트 안에서 cage = 시간대.",
     "- Straub = 사용자의 ONE rule (2026-12-03): Straub 시간 / 5분 전체 (꼬리 바닥, rearing / grooming, 안 보임 = no Straub); "
     "During (이전 10일, 새 9일) 과 Withdrawal (16일) 만 모델에 (새 18일은 이전 짝이 없음). 채점자 (이전 손, 새 자동) 와 각도 기준은 여전히 다름.",
     "- 쥐 단위: 코호트별 정확 MWU (바닥: 이전 6v8 0.00067, 6v7 0.0012; 새 4v4 0.029, 동공 3v3 0.10); 합침 = 층화 정확 검정 "
     "(라벨을 코호트 안에서만 바꿈, 모든 relabelling) + 층화 AUC; 짝 A > P 개수 (10 family, 14일부터 9) + 정확 sign test.",
     "- LMM p 는 쥐-날 잔차 자유도에서 나옴 (FX01 과 같은 문제) → 쥐 단위 p 를 결론으로.",
     "",
     "## 주요 숫자 (쥐 phase 평균 A − P 차; 층화 정확 p; LMM A 추정; 이질성)", ""]
show = ["NEW2|PR_RL_780|780s", "NEW2|PR_RL|whole", "NEW2|lpm_780|780s", "NEW2|bout_starts_780|780s", "NEW2|pupil_pct_pre|780s",
        "NEW2|TI_s|assay", "NEW2|TST_pct|assay", "NEW2|HOT_pct|assay", "NEW2|STRAUB_pct|onerule"]
L.append("| 측정 | phase | 이전 A − P (p) | 새 A − P (p) | 합침 층화 AUC, p | 짝 A>P | LMM A: A − P (p) | H: 새 − 이전 (p) | 누가 끄나 | 합친 p 가 기대는 곳 |")
L.append("|---|---|---|---|---|---|---|---|---|---|")
for jid in show:
    for r in SB[SB.job_id == jid].itertuples():
        L.append(f"| {LAB[jid]} | {r.phase} | {C.fnum(r.prev_diff_means)} ({C.fp(r.prev_p_MWU)}) | {C.fnum(r.new_diff_means)} ({C.fp(r.new_p_MWU)}) | "
                 f"{C.fnum(r.pooled_AUC_strat)}, {C.fp(r.pooled_p_strat_exact)} | {r.pooled_pairs} | {C.fnum(r.LMM_A_AminusP)} ({C.fp(r.LMM_A_p)}) | "
                 f"{C.fnum(r.LMM_H_diff_est)} ({C.fp(r.LMM_H_diff_p)}) | {r.driver} | {r.pooled_rests_on} |")
L += ["", "## 모델 항 (Satterthwaite F): phase x group (A), 이질성 group x cohort / phase x group x cohort (H), sex (S)", "",
      "| 측정 | A phase x group p | A cohort p | H group x cohort p | H phase x group x cohort p | S sex p | AIC A / H |", "|---|---|---|---|---|---|---|"]
for r in HET.itertuples():
    L.append(f"| {r.measure} | {C.fp(r.A_phase_x_group_p)} | {C.fp(r.A_cohort_p)} | {C.fp(r.H_group_x_cohort_p)} | "
             f"{C.fp(r.H_phase_x_group_x_cohort_p)} | {C.fp(r.S_sex_p)} | {r.AIC_A:.0f} / {r.AIC_H:.0f} |")
sing = RE_w[RE_w.singular_terms != ""]
L += ["", "## 랜덤 효과", f"- SD = 0 (singular) 인 항: " + "; ".join(f"{r.job_id} {r.model}: {r.singular_terms}" for r in sing.itertuples()),
      "", "## 파일",
      "- `NEW2_side_by_side.csv` (측정 x phase: 코호트별 쥐 단위, 합친 층화 검정, LMM A/B/S/C 대비, H 의 코호트별 / 차이 / 평균, driver)",
      "- `NEW2_mouse_tests.csv`, `NEW2_change_from_pre.csv` (그룹 안 Pre 대비 변화: 코호트별 + 합침), `NEW2_mouse_phase_means.csv`",
      "- `NEW2_lmm_contrasts.csv`, `NEW2_lmm_anova.csv`, `NEW2_lmm_heterogeneity_and_terms.csv`, `NEW2_lmm_random_effects.csv`, `NEW2_lmm_fitinfo.csv`",
      "- `NEW2_forest.png` (A − P: 이전 / 새 (H) / 합침 (A)), `NEW2_mouse_values.png` (쥐 값)", "- 모델 입력 `data\\`.",
      "", f"실행 {time.time() - T0:.0f} s."]
C.write_readme(OUTD, "NEW2 — 합친 코호트 LMM + 쥐 단위 층화 검정 (22마리)", L)
C.runs_line(2, "NEW2_jobs", "m02_new2_jobs.py", "P07_table", 0.01, "ok (12 jobs)", r"COMBINED\NEW2\data\lmm_jobs.csv, lmm_data.csv, mouse_phase.csv",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m02_new2_jobs.py")
C.runs_line(3, "NEW2_lmm", "m02_lmm_batch.m", "NEW2_jobs", 0.25, "ok (MATLAB R2026b fitlme REML, Satterthwaite; models A B S H C)",
            r"COMBINED\NEW2\data\lmm\lmm_anova.csv, lmm_contrasts.csv, lmm_randeff.csv, lmm_fitinfo.csv",
            extra_path="matlab -batch \"addpath('<M>'); m02_lmm_batch('<NEW2>\\data\\lmm_jobs.csv','<NEW2>\\data\\lmm_data.csv','<NEW2>\\data\\lmm')\"")
C.runs_line(4, "NEW2_assemble", "m03_new2_assemble.py", "NEW2_lmm", (time.time() - T0) / 60, "ok",
            r"COMBINED\NEW2\ (side_by_side, mouse tests, change from Pre, LMM tables, 2 figures, README)",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m03_new2_assemble.py")
print(f"done {time.time() - T0:.1f} s")
