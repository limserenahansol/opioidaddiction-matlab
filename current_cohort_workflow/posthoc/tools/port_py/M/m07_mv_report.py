# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m07_mv_report.py - C02 multivariate: tables, figures and README from the outputs of m05_mv.py, next to agent F's
within-cohort LOMO and previous -> new held-out results (PYD\heldout, PYD\output\permutation_fx; read only).
Output: COMBINED\C02_multivariate\ (C02_side_by_side_decoders.csv, C02_decoders.png, C02_EFA.png, README.md)
"""
from __future__ import annotations

import json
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
OUTD = C.OUT / "C02_multivariate"
FH = C.POSTHOC / "PYD" / "heldout"
FP = C.POSTHOC / "PYD" / "output" / "permutation_fx"
S = pd.read_csv(OUTD / "pooled_LOMO_decoders.csv")
PM = pd.read_csv(OUTD / "pooled_LOMO_group_per_mouse.csv")
PERM = pd.read_csv(OUTD / "pooled_LOMO_permutation.csv") if (OUTD / "pooled_LOMO_permutation.csv").exists() else pd.DataFrame()
R = pd.read_csv(OUTD / "REV_N13r_new_decoders_on_prev.csv")
REV = json.loads((OUTD / "REV_results.json").read_text(encoding="utf-8"))
EFA_T = pd.read_csv(OUTD / "EFA_pooled_scores.csv")
EFA_S = pd.read_csv(OUTD / "EFA_pooled_tests.csv")
EFA_J = json.loads((OUTD / "EFA_pooled_results.json").read_text(encoding="utf-8"))
N12r = pd.read_csv(OUTD / "REV_N12r_prev_scored_by_new_EFA.csv")
FX03r = pd.read_csv(OUTD / "REV_FX03r_prev_assigned_to_new_kmeans.csv")
F_N13 = pd.read_csv(FH / "N13_heldout_decoders.csv")
F_prev = pd.read_csv(FH / "N13_previous_cohort_LOMO_reference.csv")
F_new = pd.read_csv(FH / "N13_new_cohort_LOMO_refit_all_variants.csv")
F_perm = pd.read_csv(FP / "decoder_permutation_summary.csv")
F_J = json.loads((FH / "heldout_results_n12_n13_prevlomo_newlomo_fx03.json").read_text(encoding="utf-8"))
N12f = pd.read_csv(FH / "N12_heldout_addiction_scores.csv")

VAR = ["all", "no_cum", "no_nanind", "no_shortcuts"]
rows = []
for task in ("group", "period", "substance"):
    for v in VAR:
        def g(df, **kw):
            z = df
            for k, val in kw.items():
                z = z[z[k] == val]
            return z.iloc[0] if len(z) else None
        fp_ = g(F_prev, data="masked", config="nopupil", variant=v, task=task)
        fn_ = g(F_new, variant=v, task=task)
        fpm = g(F_perm, task=task, variant=v)
        po = g(S, prep="raw", variant=v, task=task)
        pz = g(S, prep="cohortz", variant=v, task=task)
        fw = g(F_N13, config="nopupil", variant=v, task=task)
        rv = g(R, prep="raw", variant=v, task=task)
        rz = g(R, prep="cohortz", variant=v, task=task)
        pp = g(PERM, prep="raw", variant=v, task=task) if len(PERM) else None
        pzp = g(PERM, prep="cohortz", variant=v, task=task) if len(PERM) else None
        rows.append(dict(
            task=task, variant=v,
            prev_within_LOMO=fp_.per_mouse_acc if fp_ is not None else np.nan,
            new_within_LOMO=fn_.per_mouse_acc if fn_ is not None else np.nan,
            new_within_LOMO_perm_p=(fpm.p_exact if task == "group" else fpm.p_mc) if fpm is not None else np.nan,
            pooled_LOMO_raw=po.per_mouse_acc, pooled_LOMO_raw_prev_mice=po.per_mouse_acc_prev, pooled_LOMO_raw_new_mice=po.per_mouse_acc_new,
            pooled_LOMO_raw_perm_p=pp.p_perm if pp is not None else np.nan,
            pooled_LOMO_raw_null_mean=pp.null_mean if pp is not None else np.nan,
            pooled_LOMO_cohortz=pz.per_mouse_acc, pooled_LOMO_cohortz_perm_p=pzp.p_perm if pzp is not None else np.nan,
            heldout_prev_to_new_F=fw.per_mouse_acc if fw is not None else np.nan,
            heldout_prev_to_new_F_p=(fw.perm_p_exact_70 if task == "group" else fw.perm_p_mc_per_mouse) if fw is not None else np.nan,
            heldout_new_to_prev=rv.per_mouse_acc,
            heldout_new_to_prev_p=(rv.perm_p_exact_3003 if task == "group" else rv.perm_p_mc_per_mouse),
            heldout_new_to_prev_cohortz=rz.per_mouse_acc,
            heldout_new_to_prev_cohortz_p=(rz.perm_p_exact_3003 if task == "group" else rz.perm_p_mc_per_mouse),
            group_meanP_noDuring_AUC_prev_to_new_F=fw.meanPActive_noDuring_AUC if (fw is not None and task == "group") else np.nan,
            group_meanP_noDuring_p_prev_to_new_F=fw.meanPActive_noDuring_p_one_sided if (fw is not None and task == "group") else np.nan,
            group_meanP_noDuring_AUC_new_to_prev=rv.meanPActive_noDuring_AUC if task == "group" else np.nan,
            group_meanP_noDuring_p_new_to_prev=rv.meanPActive_noDuring_p_one_sided if task == "group" else np.nan,
            pooled_group_meanP_noDuring_AUC_strat=po.meanP_noDuring_pooled_AUC_strat if task == "group" else np.nan,
            pooled_group_meanP_noDuring_p=po.meanP_noDuring_pooled_p_two if task == "group" else np.nan))
SB = pd.DataFrame(rows)
SB.to_csv(OUTD / "C02_side_by_side_decoders.csv", index=False)

# ------------------------------------------------------------------------------------------------ figure: decoders
fig, axes = plt.subplots(1, 3, figsize=(20, 5.2), dpi=130)
cols = [("prev_within_LOMO", "previous LOMO (14, F)", "#888888"), ("new_within_LOMO", "new LOMO (8, F)", "#D4AC0D"),
        ("pooled_LOMO_raw", "pooled LOMO (22)", "k"), ("pooled_LOMO_cohortz", "pooled LOMO, cohort-z", "#555555"),
        ("heldout_prev_to_new_F", "held-out previous -> new (F)", "#2E86C1"), ("heldout_new_to_prev", "held-out new -> previous", "#C0392B")]
for ax, task in zip(axes, ("group", "period", "substance")):
    z = SB[SB.task == task].reset_index(drop=True)
    x = np.arange(len(z))
    wdt = 0.13
    for k, (c, lab, colr) in enumerate(cols):
        ax.bar(x + (k - 2.5) * wdt, z[c], width=wdt, color=colr, label=lab)
    chance = {"group": 0.5, "period": 0.2, "substance": 0.5}[task]
    ax.axhline(chance, color="#BBBBBB", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(z.variant)
    ax.set_ylim(0, 1.05)
    ax.set_title(f"{task} decoding: per-mouse accuracy", fontsize=10)
axes[0].legend(fontsize=7.5, frameon=False, loc="lower left")
fig.suptitle("C02 decoders (stacking RF + SVM + LR; features_day_level of both cohorts, P09 on both): within-cohort, pooled 22-mouse "
             "LOMO and the two held-out directions", fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(OUTD / "C02_decoders.png", facecolor="white")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ figure: EFA
fig, axes = plt.subplots(1, 4, figsize=(21, 5), dpi=130)
for ax, col, title in ((axes[0], "pooled_composite", "pooled fit (22), in sample"),
                       (axes[1], "lomo_heldout_composite", "pooled 22-fold LOMO (held-out mouse)"),
                       (axes[2], "cohortscaled_lomo_heldout", "cohort-scaled EFA, LOMO")):
    for k, coh in enumerate(C.COHORTS):
        for j, gname in enumerate(("Active", "Passive")):
            v = EFA_T[(EFA_T.cohort == coh) & (EFA_T.group == gname)][col]
            xx = k * 2.4 + j + np.linspace(-0.12, 0.12, len(v))
            ax.scatter(xx, v, s=40, color=C.COL[gname], marker=C.CMARK[coh], edgecolor="k", lw=0.5)
    t = EFA_S[EFA_S.score == col].iloc[0]
    ax.set_xticks([0, 1, 2.4, 3.4])
    ax.set_xticklabels(["prev A", "prev P", "new A", "new P"])
    ax.set_title(f"{title}\nAUC prev {t.prev_AUC:.2f} / new {t.new_AUC:.2f}; stratified exact p {C.fp(t.pooled_p_two)}", fontsize=9)
    ax.set_ylabel("composite (factor scores aligned to the previous fit)")
ax = axes[3]
for k, (df, col, lab) in enumerate(((N12f, "heldout_score_0to100", "previous EFA -> new mice (F, N12)"),
                                    (N12r, "heldout_score_new_scale", "new EFA -> previous mice (N12r)"))):
    for j, gname in enumerate(("Active", "Passive")):
        v = df[df.group == gname][col]
        ax.scatter(k * 2.4 + j + np.linspace(-0.12, 0.12, len(v)), v, s=40, color=C.COL[gname], edgecolor="k", lw=0.5)
ax.set_xticks([0, 1, 2.4, 3.4])
ax.set_xticklabels(["new A", "new P", "prev A", "prev P"])
fwd = F_J["N12"]["heldout_test"]
rv = REV["N12r"]["test"]
ax.set_title(f"held-out EFA scores (training cohort's 0-100 scale)\nprev->new AUC {fwd['AUC']:.2f} (p {C.fp(fwd['p_one_sided'])}); "
             f"new->prev AUC {rv['AUC']:.2f} (p {C.fp(rv['p_one_sided'])})", fontsize=9)
fig.suptitle("C02 EFA addiction score (6 features x 3 deltas from Pre, RobustScaler, FA 2 factors quartimax; mouse = unit)", fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(OUTD / "C02_EFA.png", facecolor="white")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ README
st = EFA_J["stability"]
L = ["agent M, 2026-12-02. **탐색 분석.** 코드 `tools\\posthoc\\port_py\\M\\m05_mv.py` (+ `m05_mv_lib.py` = agent F 의 port 함수 사본, "
     "sha256 머리말) → `m07_mv_report.py`. Python `tools\\.venv_pkg313` (sklearn 1.8). 입력 = 두 코호트의 features_day_level.csv "
     "(이전 run_009, 새 final work_run_032; F 와 같은 파일), P09 마스크 두 코호트 모두. 결정 `COMBINED\\DECISIONS_20261202.md`.",
     "- 주의: 이 특징 파일은 세션 창이 코호트마다 다름 (이전 손으로 멈춤 795-1026 s, 새 910 s); 780 s 로 다시 만들지 않음 (S07a 를 다시 돌려야 함). "
     "lick / bout 지속 시간은 새 rig 에서 약 2배 (F) → 'cohort-z' (각 특징을 코호트 안에서 z, 라벨 안 씀) 를 옆에 둠.",
     "- 'per-mouse acc' = 쥐마다 정확도의 평균 (원래 지표). 우연 수준: group 0.5, period 0.2 (가장 흔한 것 0.31), substance 약 0.5-0.63.",
     "",
     "## 1. decoder: 코호트 안 LOMO / 합친 22마리 LOMO / 두 방향 held-out (per-mouse accuracy)", "",
     "| task | 변형 | 이전 LOMO (F) | 새 LOMO (F) [p] | 합친 LOMO raw [이전 쥐 / 새 쥐] (perm p) | 합친 cohort-z (perm p) | 이전→새 (F) [p] | 새→이전 [p] | 새→이전 cohort-z [p] |",
     "|---|---|---|---|---|---|---|---|---|"]
for r in SB.itertuples():
    L.append(f"| {r.task} | {r.variant} | {C.fnum(r.prev_within_LOMO, 3)} | {C.fnum(r.new_within_LOMO, 3)} [{C.fp(r.new_within_LOMO_perm_p)}] | "
             f"{C.fnum(r.pooled_LOMO_raw, 3)} [{C.fnum(r.pooled_LOMO_raw_prev_mice, 3)} / {C.fnum(r.pooled_LOMO_raw_new_mice, 3)}] ({C.fp(r.pooled_LOMO_raw_perm_p)}) | "
             f"{C.fnum(r.pooled_LOMO_cohortz, 3)} ({C.fp(r.pooled_LOMO_cohortz_perm_p)}) | {C.fnum(r.heldout_prev_to_new_F, 3)} [{C.fp(r.heldout_prev_to_new_F_p)}] | "
             f"{C.fnum(r.heldout_new_to_prev, 3)} [{C.fp(r.heldout_new_to_prev_p)}] | {C.fnum(r.heldout_new_to_prev_cohortz, 3)} [{C.fp(r.heldout_new_to_prev_cohortz_p)}] |")
L += ["",
      "- p: 합친 LOMO 의 group = 라벨을 **코호트 안에서** 바꾼 Monte Carlo (매번 22-fold 다시 학습), period / substance = 쥐마다 period 덩어리 "
      "relabelling (Monte Carlo); 새→이전 group = 6/14 relabelling 3003개 전부 (정확, 단측), period = 쥐마다 relabelling 10,000 (재학습 없음); "
      "이전→새 (F) group = 70개 전부, period = Monte Carlo.",
      "- **During 날의 함정**: Passive 그룹 6-10일 행은 P09 로 비어 있어서 (NaN 표시 또는 중앙값으로 채운 덩어리) group 을 알려 줌 (F 의 지적). "
      "그래서 쥐마다 평균 P(Active) 를 During 없이 다시 봄:"]
for r in SB[SB.task == "group"].itertuples():
    L.append(f"  - {r.variant}: 합친 LOMO 층화 AUC {C.fnum(r.pooled_group_meanP_noDuring_AUC_strat)} (p {C.fp(r.pooled_group_meanP_noDuring_p)}); "
             f"이전→새 AUC {C.fnum(r.group_meanP_noDuring_AUC_prev_to_new_F)} (p {C.fp(r.group_meanP_noDuring_p_prev_to_new_F)}); "
             f"새→이전 AUC {C.fnum(r.group_meanP_noDuring_AUC_new_to_prev)} (p {C.fp(r.group_meanP_noDuring_p_new_to_prev)})")
e = EFA_S.set_index("score")
CD = OUTD / "pooled_LOMO_cohort_decodability.csv"
if CD.exists():
    cd = pd.read_csv(CD).set_index(["prep", "variant"])
    L += ["", f"- 참고 (`m05c_cohort_check.py`): 같은 특징과 모델로 **코호트 자체** 를 맞히면 (22-fold LOMO) raw {cd.loc[('raw', 'all'), 'per_mouse_acc']:.2f} "
          f"(no_shortcuts {cd.loc[('raw', 'no_shortcuts'), 'per_mouse_acc']:.2f}), cohort-z 뒤에도 {cd.loc[('cohortz', 'all'), 'per_mouse_acc']:.2f} / "
          f"{cd.loc[('cohortz', 'no_shortcuts'), 'per_mouse_acc']:.2f} → 평균 / 척도를 맞춰도 특징의 날별 구조가 코호트마다 다름 (rig / protocol 차이); "
          "그래서 합친 모델에는 cohort 를 요인으로 둠."]
L += ["", "## 2. EFA addiction score (pipeline_efa 설정; factor 는 이전 코호트 고정 fit 의 loading 에 맞춤, 라벨 안 씀)", "",
      f"- 재현 확인: 이전 14마리 fit = BT `addiction_scores.csv` (최대 차 {EFA_J['check_prev_fit_vs_BT_scores_max_absdiff']:.1f}); 새 8마리 fit = D7 port "
      f"(최대 차 {EFA_J['check_new_fit_vs_D7_scores_max_absdiff']:.1f}).",
      f"- 합친 22마리 fit 의 loading 은 이전 fit 과 거의 같음 (r {EFA_J['pooled_alignment_r_to_prev'][0]:.2f} / {EFA_J['pooled_alignment_r_to_prev'][1]:.2f}); "
      f"새 8마리만의 fit 은 F1 만 같고 F2 는 다름 (r {EFA_J['new_fit_alignment_r_to_prev'][0]:.2f} / {EFA_J['new_fit_alignment_r_to_prev'][1]:.2f}).",
      "", "| 점수 | 이전 AUC (p) | 새 AUC (p) | 합친 층화 AUC (정확 p, 양측) |", "|---|---|---|---|"]
for k, lab in (("pooled_composite", "합친 fit, in sample"), ("lomo_heldout_composite", "합친 22-fold LOMO (빠진 쥐)"),
               ("cohortscaled_composite", "코호트 안 scaling, in sample"), ("cohortscaled_lomo_heldout", "코호트 안 scaling, LOMO"),
               ("pooled_F1", "합친 F1"), ("pooled_F2", "합친 F2"), ("own_cohort_score_0to100", "각 코호트 자기 fit (참고)")):
    t = e.loc[k]
    L.append(f"| {lab} | {t.prev_AUC:.2f} ({C.fp(t.prev_p_two)}) | {t.new_AUC:.2f} ({C.fp(t.new_p_two)}) | {t.pooled_AUC_strat:.2f} ({C.fp(t.pooled_p_two)}) |")
L += ["", f"- split-half 안정성 (원래 통계: 두 반쪽 loading 의 |Spearman| 평균): 22마리 무작위 11 + 11 = {st['random_11_11_orig_200']:.2f} "
      f"(층화 반쪽 {st['stratified_halves_200_mean']:.2f}); 구조 없는 null {st['structure_free_null_mean']:.2f} (q95 {st['structure_free_null_q95']:.2f}, p "
      f"{C.fp(st['p_random_vs_null'])}); **이전 14 fit vs 새 8 fit = {st['between_cohorts_prev14_vs_new8']:.2f}**. F (FX10): 이전 7 + 7 = 0.79, 새 4 + 4 = 0.52.",
      "", "## 3. 반대 방향 held-out (새 8마리로 학습 → 이전 14마리에 그대로)", ""]
n12 = REV["N12r"]
L.append(f"- **N12r (EFA)**: 이전 쥐 점수 (새 코호트 0-100 척도) Active 중앙값 {n12['heldout_active_median']:.1f} vs Passive {n12['heldout_passive_median']:.1f}, "
         f"U {n12['test']['U']:.0f}, AUC {n12['test']['AUC']:.2f}, 단측 정확 p {C.fp(n12['test']['p_one_sided'])} (양측 {C.fp(n12['test_two_sided_p'])}). "
         f"F1 만: AUC {n12['factor_tests']['heldout_F1']['AUC']:.2f} (p {C.fp(n12['factor_tests']['heldout_F1']['p_one_sided'])}); "
         f"F2: AUC {n12['factor_tests']['heldout_F2']['AUC']:.2f} (p {C.fp(n12['factor_tests']['heldout_F2']['p_one_sided'])}). "
         f"F 의 반대쪽 (이전→새, N12): AUC {fwd['AUC']:.2f}, p {C.fp(fwd['p_one_sided'])} (바닥 1/70).")
LDp = pd.read_csv(OUTD / "EFA_loadings_prev_new_pooled.csv")
blk = lambda col, key: LDp[LDp.feature.str.contains(key)][col]
L.append(f"  - 이유 (loading, `EFA_loadings_prev_new_pooled.csv`): 새 8마리 fit 의 F1 은 세 delta 묶음에 모두 실림 (Post − Pre "
         f"{blk('new_F1', 'Post-Pre').min():+.2f} ~ {blk('new_F1', 'Post-Pre').max():+.2f}, Re-exposure − Pre {blk('new_F1', 'Re-exposure-Pre').min():+.2f} ~ "
         f"{blk('new_F1', 'Re-exposure-Pre').max():+.2f}, Withdrawal − Pre {blk('new_F1', 'Withdrawal-Pre').min():+.2f} ~ {blk('new_F1', 'Withdrawal-Pre').max():+.2f}); "
         "이전 fit 은 F1 = Withdrawal 묶음, F2 = Post / Re-exposure 묶음으로 나뉨. 이전 F1 과의 r 은 주로 Withdrawal 묶음 때문. 새 fit 의 F2 는 남은 작은 구조 "
         "→ 두 factor 를 분산 가중치 (0.5 / 0.5) 로 더한 composite 가 옮겨지지 않음 (F1 만은 완전 분리). 즉 '그룹을 가르는 축' 은 두 방향 모두 옮겨지고, "
         "'2 factor composite 규칙' 은 8마리 fit 에서 옮겨지지 않음.")
fx = REV["FX03r"]
fxf = F_J["FX03"]
L.append(f"- **FX03r (k-means, S10 design A)**: 새 8마리 fit 은 그룹과 똑같이 4 / 4 ({fx['new_fit_partitions_50_seeds']} partition / 50 seeds); "
         f"이전 14마리를 가장 가까운 중심에: high-motivation cluster 에 Active {fx['prev_active_in_hm']}/6 + Passive {fx['prev_passive_in_hm']}/8 "
         f"(다수결 그룹과 맞음 {fx['prev_correct_by_majority']}/14; 초기하 단측 p {C.fp(fx['p_hypergeom_one_sided'])}, 설명용). "
         f"F 의 반대쪽 (이전→새): Active {fxf['new_active_in_high_motivation']}/4, Passive {fxf['new_passive_in_high_motivation']}/4. "
         "Active 쪽으로 간 Passive 3마리 = 6099_white (50칸 중 25칸 없음: 13일 뒤 죽음, 새 코호트 열 평균으로 채움), 6100_orange, 6100_red.")
rg = SB[SB.task == "group"].set_index("variant")
L.append(f"- **N13r (decoder)**: group all {rg.loc['all', 'heldout_new_to_prev']:.3f} (정확 p {C.fp(rg.loc['all', 'heldout_new_to_prev_p'])}), "
         f"no_shortcuts {rg.loc['no_shortcuts', 'heldout_new_to_prev']:.3f} (p {C.fp(rg.loc['no_shortcuts', 'heldout_new_to_prev_p'])}); "
         f"F 의 이전→새: all {rg.loc['all', 'heldout_prev_to_new_F']:.3f}, no_shortcuts {rg.loc['no_shortcuts', 'heldout_prev_to_new_F']:.3f}. 표 1.")
L += ["", "## 파일",
      "- `pooled_LOMO_decoders.csv` (task x 변형 x raw / cohort-z: per-mouse acc 전체 / 코호트별 / period 별; group 의 평균 P(Active) 검정)",
      "- `pooled_LOMO_group_per_mouse.csv`, `pooled_LOMO_permutation.csv` (+ `_nulls.json`)",
      "- `EFA_pooled_scores.csv`, `EFA_pooled_tests.csv`, `EFA_loadings_prev_new_pooled.csv`, `EFA_pooled_results.json`",
      "- `REV_N12r_prev_scored_by_new_EFA.csv`, `REV_N13r_new_decoders_on_prev.csv`, `REV_N13r_group_per_mouse.csv`, "
      "`REV_FX03r_prev_assigned_to_new_kmeans.csv`, `REV_results.json`",
      "- `C02_side_by_side_decoders.csv`, `C02_decoders.png`, `C02_EFA.png`",
      "", f"보고서 {time.time() - T0:.0f} s."]
C.write_readme(OUTD, "C02 다변량 — decoder / EFA / k-means: 합친 22마리 LOMO + 반대 방향 held-out", L)
print(SB.round(3).to_string())
