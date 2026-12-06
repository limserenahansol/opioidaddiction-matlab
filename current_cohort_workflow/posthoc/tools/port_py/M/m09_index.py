# PORT 2026-12-02 (agent M): NEW script (not a copy). Reads the COMBINED outputs; writes the index README + runs lines.
r"""m09_index.py - COMBINED\README.md: one block per ID with the key per-cohort / pooled numbers (read from the saved csv)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

O = C.OUT
P07 = pd.read_csv(O / "P07" / "combined_mouse_day.csv")
CK = pd.read_csv(O / "P07" / "source_checks_P07.csv")
SB = pd.read_csv(O / "NEW2" / "NEW2_side_by_side.csv")
HET = pd.read_csv(O / "NEW2" / "NEW2_lmm_heterogeneity_and_terms.csv")
MG = pd.read_csv(O / "NC2-01_NC10-08" / "meta_group_difference.csv")
MVS = pd.read_csv(O / "C02_multivariate" / "C02_side_by_side_decoders.csv")
EFA = pd.read_csv(O / "C02_multivariate" / "EFA_pooled_tests.csv").set_index("score")
EFAJ = json.loads((O / "C02_multivariate" / "EFA_pooled_results.json").read_text(encoding="utf-8"))
REV = json.loads((O / "C02_multivariate" / "REV_results.json").read_text(encoding="utf-8"))
DSH = pd.read_csv(O / "C02_drugfilter" / "DF_drug_filter_shape.csv")
DTT = pd.read_csv(O / "C02_drugfilter" / "DF_heldout_tests.csv")


def sb(job, phase):
    z = SB[(SB.job_id == job) & (SB.phase == phase)]
    return z.iloc[0]


def mg(job, phase):
    z = MG[(MG.job_id == job) & (MG.phase == phase)]
    return z.iloc[0] if len(z) else None


def het(job):
    return HET[HET.job_id == job].iloc[0]


CHG = pd.read_csv(O / "NEW2" / "NEW2_change_from_pre.csv")


def _chg_line():
    z = CHG[CHG.job_id == "NEW2|PR_RL|whole"].set_index("phase")
    t = []
    for ph in ("Post", "Re-exposure"):
        r = z.loc[ph]
        t.append(f"{ph}: Active 이전 {r.prev_Active_median_chg:+.1f} ({int(r.prev_Active_n_up)}/{int(r.prev_Active_n)} 증가) vs 새 "
                 f"{r.new_Active_median_chg:+.1f} ({int(r.new_Active_n_up)}/{int(r.new_Active_n)}); Passive 이전 {r.prev_Passive_median_chg:+.1f} "
                 f"({int(r.prev_Passive_n_up)}/{int(r.prev_Passive_n)}) vs 새 {r.new_Passive_median_chg:+.1f} ({int(r.new_Passive_n_up)}/{int(r.new_Passive_n)})")
    return ("- 그룹 안 Pre 대비 PR 변화 (세션 전체, 설명용): " + "; ".join(t) +
            " → 두 코호트의 A > P 는 같지만, **Active 의 Pre 대비 증가는 새 코호트만** (이전 Active 는 Pre 가 높고 그대로; 이전의 차이는 주로 Passive 감소).")


L = ["**두 코호트 합친 분석 (22마리 = 이전 Dec-2025 14 + 새 Nov-2026 8)**, agent M, 2026-12-02. 사용자 요청 2026-12-01 "
     "\"after that do all analysis with previous + current cohort combined pool\" (Q04 합치기 OK). **모두 탐색 분석** "
     "(사용자의 사전 등록 S1 은 `P1_S1-S4\\` 에서 한 번 실행된 것을 인용만).",
     "",
     "- 정한 방법 (결과 보기 전): `DECISIONS_20261202.md`. 코드 `tools\\posthoc\\port_py\\M\\` (실행 순서 `tools\\posthoc\\port_lib\\runs\\M.csv`).",
     "- 규칙: 쥐 = 단위; cohort = 요인 / 층; 짝 = yoke family (10개, yoke map 안에서만); P09 두 코호트 모두; whole-eye 쥐 (9669_black, "
     "9670_black) 는 동공에서 뺌; 코호트 사이 비교 = 처음 780 s (CamTime_rel_s, 실제 초; 세션 전체 값을 옆에); 순열은 라벨을 **코호트 안에서만** 바꿈.",
     "- protocol 차이 (FR 1/3 vs 3/5, 밸브 180 vs 200 ms, lock-out 0.2 vs 0.22 s, Saleae 10 vs 20 MHz, pump 0.1 vs 0.5 s, 카메라 nominal 40 vs 60 fps) "
     "는 모두 코호트 안에서 상수 → **cohort 항과 똑같아서 따로 추정할 수 없음** (cohort 항이 모두 흡수). 성별은 코호트 안에서 cage = 시간대 → 민감도.",
     "- p 비교 주의: 새 코호트 4 v 4 의 바닥 p = 0.029 (동공 3 v 3 = 0.10), 이전 6 v 8 = 0.00067; 합친 층화 정확 검정의 바닥 ≈ 1e-5.",
     ""]

# ---------------------------------------------------------------- P07
n = P07.groupby("cohort").size().to_dict()
dis = CK[CK.n_disagree > 0]
L += ["## P07 / C01 — 합친 쥐 x 날 표 → `P07\\`",
      f"- `combined_mouse_day.csv` {len(P07)} 줄 (이전 {n['prev']}, 새 {n['new']}); harmonize_longitudinal.py (frame 단위 5 GB 합치기) 대신 각 agent 의 저장 표 "
      "(G / J / K) 로 만든 가벼운 쥐-날 표 (이유: 모든 분석이 쥐-날 값만 씀; daily 단계는 다시 안 돌림).",
      "- 자료 대조 16개: 다름이 있는 것 = " + "; ".join(f"{r.check} ({r.n_disagree}/{r.n_both})" for r in dis.itertuples()) +
      " (모두 설명됨: 1일 시간 제한 없는 run 2개, 780 s 경계의 drop 1개, 9669m white 17일 RL = 보상).",
      "- 카메라: 두 코호트 모두 프레임 간격 최빈값 30.55 Hz, 평균 30.26 Hz (frame / 780 s) → 780 s 창은 같은 실제 시간.", ""]

# ---------------------------------------------------------------- NEW2
L += ["## NEW2 — 합친 LMM `y ~ phase*group + cohort + (1|mouse) + (1|pair)` + 쥐 단위 층화 검정 → `NEW2\\`", "",
      "| 측정 (창) | phase | 이전 A − P (p) | 새 A − P (p) | 합친 층화 p | LMM A − P (p) | 누가 끄나 |", "|---|---|---|---|---|---|---|"]
for job, lab in (("NEW2|PR_RL_780|780s", "PR (780 s)"), ("NEW2|PR_RL|whole", "PR RequirementLast (세션 전체)"),
                 ("NEW2|lpm_780|780s", "licks/min (780 s)"), ("NEW2|bout_starts_780|780s", "bout 시작/min (780 s)"),
                 ("NEW2|TI_s|assay", "tail immersion (s)"), ("NEW2|TST_pct|assay", "TST %"), ("NEW2|HOT_pct|assay", "hot plate %"),
                 ("NEW2|pupil_pct_pre|780s", "동공 % of Pre")):
    for ph in ("Post", "Withdrawal", "Re-exposure"):
        r = sb(job, ph)
        L.append(f"| {lab} | {ph} | {C.fnum(r.prev_diff_means)} ({C.fp(r.prev_p_MWU)}) | {C.fnum(r.new_diff_means)} ({C.fp(r.new_p_MWU)}) | "
                 f"{C.fp(r.pooled_p_strat_exact)} | {C.fnum(r.LMM_A_AminusP)} ({C.fp(r.LMM_A_p)}) | {r.driver} |")
L += ["", "- 이질성 (H 모델 phase x group x cohort, Satterthwaite): " + "; ".join(
    f"{lab} p {C.fp(het(j).H_phase_x_group_x_cohort_p)}" for j, lab in
    (("NEW2|PR_RL_780|780s", "PR"), ("NEW2|lpm_780|780s", "licks"), ("NEW2|bout_starts_780|780s", "bout 시작"), ("NEW2|TI_s|assay", "TI"),
     ("NEW2|TST_pct|assay", "TST"), ("NEW2|HOT_pct|assay", "HOT"), ("NEW2|pupil_pct_pre|780s", "동공"))) +
      " → 방향은 같고 **크기가 다름** (새 코호트 효과가 큼: PR Post +16.5 vs +9.5, TI Post +3.7 vs +0.9 s, HOT Post +34 vs +4 %).",
      "- 성별 (S 모델): TI 만 p " + C.fp(het("NEW2|TI_s|assay").S_sex_p) + ", 나머지 0.24-0.89; 그룹 대비는 그대로.",
      _chg_line(),
      "- TST 는 새 = 자동 모델 (16일 Claude 초 단위 점수), 이전 = 손 채점 → TST 의 코호트 차이 (새 Post A > P 만) 는 채점 방법 차이일 수도 있음. "
      "HOT 는 둘 다 손 채점.",
      "- bout 시작 Pre: LMM A p 0.039 이지만 쥐 단위 층화 p 0.146 → 쥐 단위로는 차이 없음 (LMM 자유도 문제의 예).",
      "- LMM p (1e-6 ~ 1e-16) 는 쥐-날 잔차 자유도 때문에 쥐 단위 p 보다 훨씬 작음 (FX01 과 같음) → 결론은 쥐 단위로.", ""]

# ---------------------------------------------------------------- NC2-01
L += ["## NC2-01 / NC10-08 — 코호트별 효과 크기 + random-effects 메타분석 → `NC2-01_NC10-08\\`", "",
      "| 측정 | phase | 이전 g [CI] | 새 g [CI] | RE g, p | Q p | I² | MD RE (단위), p |", "|---|---|---|---|---|---|---|---|"]
for job, lab in (("NEW2|PR_RL|whole", "PR (세션 전체)"), ("NEW2|PR_RL_780|780s", "PR (780 s)"), ("NEW2|lpm_780|780s", "licks/min"),
                 ("NEW2|bout_starts_780|780s", "bout 시작"), ("NEW2|TI_s|assay", "TI"), ("NEW2|TST_pct|assay", "TST"),
                 ("NEW2|HOT_pct|assay", "HOT"), ("NEW2|pupil_pct_pre|780s", "동공 %Pre")):
    for ph in ("Post", "Withdrawal", "Re-exposure"):
        r = mg(job, ph)
        if r is None:
            continue
        L.append(f"| {lab} | {ph} | {C.fnum(r.prev_g)} [{C.fnum(r.prev_g_lo)}, {C.fnum(r.prev_g_hi)}] | {C.fnum(r.new_g)} [{C.fnum(r.new_g_lo)}, "
                 f"{C.fnum(r.new_g_hi)}] | {C.fnum(r.meta_g_RE)}, {C.fp(r.meta_g_RE_p)} | {C.fp(r.meta_g_Q_p)} | {C.fnum(r.meta_g_I2, 0)} % | "
                 f"{C.fnum(getattr(r, 'meta_MD_RE', np.nan))}, {C.fp(getattr(r, 'meta_MD_RE_p', np.nan))} |")
STR = pd.read_csv(O / "NC2-01_NC10-08" / "meta_straub.csv")
STC = pd.read_csv(O / "NC2-01_NC10-08" / "straub_within_group_change.csv").set_index("group")
s1 = STR[(STR.variant == "one rule (primary)")].set_index("phase")
L += ["", f"- **Straub (사용자 ONE rule 2026-12-03 = Straub 시간 / 5분 전체)**: A vs P 차이 없음 — During (이전 d10 / 새 d9) 합친 층화 p "
      f"{C.fp(s1.loc['During', 'pooled_p_strat_exact'])}, Withdrawal (d16) {C.fp(s1.loc['Withdrawal', 'pooled_p_strat_exact'])}; 새 d18 (Re-exposure, 이전 짝 없음) "
      f"A {s1.loc['Re-exposure', 'new_median_A']:.1f} vs P {s1.loc['Re-exposure', 'new_median_P']:.1f} % (p {C.fp(s1.loc['Re-exposure', 'new_p_MWU'])}). "
      f"During → Withdrawal 감소는 모든 쥐 (Active {STC.loc['Active', 'pooled_n_down']}/{STC.loc['Active', 'pooled_n']}, p {C.fp(STC.loc['Active', 'pooled_p_signrank'])}; "
      f"Passive {STC.loc['Passive', 'pooled_n_down']}/{STC.loc['Passive', 'pooled_n']}, p {C.fp(STC.loc['Passive', 'pooled_p_signrank'])}; 두 코호트 각자도 전부). "
      "9669m black d9 는 손 채점에서 vertical frame 을 뺀 값 77.8 % (민감도 95.6 / 21.6: 결론 같음). 채점자 (손 / 자동) 와 각도 기준은 다름."]
L += ["", "- k = 2: I² / tau² 는 매우 불확실. 두 코호트 모두 p < 0.05 인데 RE g 가 n.s. 인 줄은 **방향이 아니라 크기 차이** (새 코호트 g 가 3-4 배) 때문 "
      "(MD 단위 RE 는 유의). 동공은 어느 phase 도 차이 없음 (g −0.9 ~ +1.6, RE p ≥ 0.15).", ""]

# ---------------------------------------------------------------- C02 MV
def mv(task, v, col):
    return MVS[(MVS.task == task) & (MVS.variant == v)].iloc[0][col]


L += ["## C02 다변량 — decoder / EFA / k-means → `C02_multivariate\\`",
      f"- 합친 22마리 LOMO, group decoder (per-mouse acc): all {mv('group', 'all', 'pooled_LOMO_raw'):.2f} (perm p {C.fp(mv('group', 'all', 'pooled_LOMO_raw_perm_p'))}), "
      f"no_shortcuts {mv('group', 'no_shortcuts', 'pooled_LOMO_raw'):.2f} (p {C.fp(mv('group', 'no_shortcuts', 'pooled_LOMO_raw_perm_p'))}); "
      f"코호트 안 LOMO 는 이전 {mv('group', 'all', 'prev_within_LOMO'):.2f} / {mv('group', 'no_shortcuts', 'prev_within_LOMO'):.2f}, "
      f"새 {mv('group', 'all', 'new_within_LOMO'):.2f} / {mv('group', 'no_shortcuts', 'new_within_LOMO'):.2f}.",
      f"- period: 합친 all {mv('period', 'all', 'pooled_LOMO_raw'):.2f}, no_shortcuts {mv('period', 'no_shortcuts', 'pooled_LOMO_raw'):.2f}; substance all "
      f"{mv('substance', 'all', 'pooled_LOMO_raw'):.2f}.",
      f"- held-out 두 방향 (group, all / no_shortcuts): 이전→새 (F) {mv('group', 'all', 'heldout_prev_to_new_F'):.2f} / "
      f"{mv('group', 'no_shortcuts', 'heldout_prev_to_new_F'):.2f}; **새→이전 {mv('group', 'all', 'heldout_new_to_prev'):.2f} (정확 p "
      f"{C.fp(mv('group', 'all', 'heldout_new_to_prev_p'))}) / {mv('group', 'no_shortcuts', 'heldout_new_to_prev'):.2f} (p "
      f"{C.fp(mv('group', 'no_shortcuts', 'heldout_new_to_prev_p'))})**; period 이전→새 {mv('period', 'all', 'heldout_prev_to_new_F'):.2f}, "
      f"새→이전 {mv('period', 'all', 'heldout_new_to_prev'):.2f}.",
      f"- EFA 합친 composite: 두 코호트 모두 완전 분리 (in sample, 22-fold LOMO 모두 AUC 1.00 / 1.00, 층화 정확 p {C.fp(EFA.loc['lomo_heldout_composite', 'pooled_p_two'])}); "
      f"split-half 11 + 11 = {EFAJ['stability']['random_11_11_orig_200']:.2f} (null {EFAJ['stability']['structure_free_null_mean']:.2f}), "
      f"이전 fit vs 새 fit = {EFAJ['stability']['between_cohorts_prev14_vs_new8']:.2f}.",
      f"- **N12r** (새 EFA → 이전 14마리): AUC {REV['N12r']['test']['AUC']:.2f}, 단측 p {C.fp(REV['N12r']['test']['p_one_sided'])} — 이전→새 (F, AUC 1.00, p 0.014) "
      f"보다 약함; F1 만은 AUC {REV['N12r']['factor_tests']['heldout_F1']['AUC']:.2f} (p {C.fp(REV['N12r']['factor_tests']['heldout_F1']['p_one_sided'])}); "
      f"새 fit 의 F2 는 이전 F2 와 다름 (loading r {REV['N12r']['loading_alignment_new_to_prev'][1]:.2f}).",
      f"- **FX03r** (새 k-means → 이전): high-motivation cluster 에 Active {REV['FX03r']['prev_active_in_hm']}/6 + Passive {REV['FX03r']['prev_passive_in_hm']}/8 "
      f"({REV['FX03r']['prev_correct_by_majority']}/14 맞음); F 의 이전→새 8/8.", ""]

# ---------------------------------------------------------------- C02 DF
def shp(g, fit):
    return DSH[(DSH.group == g) & (DSH.fit == fit)].iloc[0]


def dt(g, comp, scope):
    z = DTT[(DTT.group == g) & (DTT.comparison == comp) & (DTT.scope == scope)]
    return z.iloc[0]


gl = "grip loss: reward rate, drug-free vs morphine days"
fv = "morphine days: reward + lick filters vs reward rate"
cs = "morphine days: cohort-specific vs shared filters (+ cohort)"
L += ["## C02 drug filter — 합침 + cohort 항, 두 코호트 처음 780 s → `C02_drugfilter\\`",
      f"- 이전 코호트 780 s 결과 = agent J window780 과 같음 (차 1e-16). Passive 초기 peak: 이전 {shp('Passive', 'prev').peak_1_8s:+.2f} at "
      f"{shp('Passive', 'prev').peak_1_8s_at_s:.1f} s (band > 0 {shp('Passive', 'prev').band_above_0}), 새 {shp('Passive', 'new').peak_1_8s:+.2f} at "
      f"{shp('Passive', 'new').peak_1_8s_at_s:.1f} s (1-8 s 에서 band 가 0 을 못 벗어남), 합침 {shp('Passive', 'pooled').peak_1_8s:+.2f}; "
      f"새 − 이전 band < 0 at {shp('Passive', 'new_minus_prev').band_below_0}.",
      f"- Active 음의 lobe: 이전 {shp('Active', 'prev').min_5_23s:+.2f} at {shp('Active', 'prev').min_5_23s_at_s:.1f} s, 새 없음 "
      f"({shp('Active', 'new').min_5_23s:+.2f}), 합침 {shp('Active', 'pooled').min_5_23s:+.2f}; 새 − 이전 band > 0 at {shp('Active', 'new_minus_prev').band_above_0} "
      "→ **합친 filter 모양은 이전 코호트가 끔** (lick 이 더 많고, 새 코호트에는 그 모양이 없음).",
      f"- held-out (쥐 단위): 손잡이 잃음 Active 합침 {dt('Active', gl, 'pooled').n_a_gt_b}/10 (p {C.fp(dt('Active', gl, 'pooled').p_signrank_exact)}; 이전 6/6, 새 "
      f"{dt('Active', gl, 'new').n_a_gt_b}/4), Passive {dt('Passive', gl, 'pooled').n_a_gt_b}/12 (p {C.fp(dt('Passive', gl, 'pooled').p_signrank_exact)}; 새 "
      f"{dt('Passive', gl, 'new').n_a_gt_b}/4); filter > reward rate (morphine 날) Active {dt('Active', fv, 'pooled').n_a_gt_b}/10 (p "
      f"{C.fp(dt('Active', fv, 'pooled').p_signrank_exact)}), Passive {dt('Passive', fv, 'pooled').n_a_gt_b}/12 (p {C.fp(dt('Passive', fv, 'pooled').p_signrank_exact)}; "
      f"새 {dt('Passive', fv, 'new').n_a_gt_b}/4); 코호트별 filter 를 따로 두어도 held-out 이득 없음 (Active {dt('Active', cs, 'pooled').n_a_gt_b}/10, "
      f"Passive {dt('Passive', cs, 'pooled').n_a_gt_b}/12).", ""]

# ---------------------------------------------------------------- transitions
L += ["## 전환일 결과 요약 (agent K XA2 / XA5, agent L E8d / NC2-06; 다시 계산 안 함) → `XA2_E8d_NC2-06_summary\\`",
      "- 두 코호트가 각자 보이는 것: 13→14 / 16→17 의 bout 시작 변화가 그룹마다 반대 (합친 p 0.0002; 새 0.029, 이전 0.0012).",
      "- 합쳐서만 나오는 것: NC2-06 마우스별 중간점 32.4 vs 9.8 (p 0.031, 보정 없음; Dec 0.11, Nov 0.21); 사전 등록 S1 pooled lag +0.16 (Holm 0.038; Dec 이 끔).",
      "- 코호트마다 다른 것: within-bout rate 회복 그룹 (이전 Active / 새 Passive 그룹), mRPE 의 Active 학습률 비대칭 (cohort 항 ΔBIC −14.1), meta-RPE 는 recovery 0 %.",
      "",
      "## 폴더",
      "| ID | 폴더 | 내용 |", "|---|---|---|",
      "| P07 / C01 | `P07\\` | 합친 쥐 x 날 표, 열 설명, protocol, 자료 대조, 그림 |",
      "| NEW2 (NC7-02, NC7-04) | `NEW2\\` | LMM A / B / S / H / C + 쥐 단위 층화 검정, 이질성, 성별, 그림 2개 |",
      "| NC2-01 / NC10-08 | `NC2-01_NC10-08\\` | Hedges g / AUC / MD 코호트별 + RE 메타분석 (Q, I², tau², HKSJ), Straub, forest |",
      "| C02 (MV, HO 반대 방향) | `C02_multivariate\\` | 합친 LOMO decoder + 순열, EFA 합침 + LOMO + split-half, N12r / N13r / FX03r |",
      "| C02 (drug filter) | `C02_drugfilter\\` | 합친 + cohort 항, 코호트별, bootstrap band, held-out |",
      "| XA2 / E8d / NC2-06 | `XA2_E8d_NC2-06_summary\\` | K / L 의 합친 결과 요약 |"]
(O / "README.md").write_text("# COMBINED — 두 코호트 합친 분석 (22마리)\n\n" + "\n".join(L) + "\n", encoding="utf-8")
C.runs_line(10, "COMBINED_index", "m09_index.py", "all COMBINED IDs", 0.01, "ok", r"COMBINED\README.md",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m09_index.py")
print("index ok")
