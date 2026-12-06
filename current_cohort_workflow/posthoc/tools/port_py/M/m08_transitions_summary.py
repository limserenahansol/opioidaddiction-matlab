# PORT 2026-12-02 (agent M): NEW script (not a copy). Reads only; no new statistics.
r"""m08_transitions_summary.py - short pooled summary of the switch-day / transition results that agents K (XA2, XA5)
and L (E8d, NC2-06) already pooled, plus the user's pre-registered S1 (pooled lag) - referenced, not redone.
Output: COMBINED\XA2_E8d_NC2-06_summary\ (pooled_transition_rows.csv, README.md)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

OUTD = C.OUT / "XA2_E8d_NC2-06_summary"
OUTD.mkdir(parents=True, exist_ok=True)
K = C.POSTHOC / "BEHAV_items"
LM = C.POSTHOC / "MRPE"
XA2 = pd.read_csv(K / "XA2" / "XA2_pooled_two_cohorts.csv")
SUM = pd.read_csv(K / "XA2" / "XA2_summary_pair_group.csv")
E8D = json.loads((LM / "E8d" / "e8d_cohort_term.json").read_text(encoding="utf-8"))
NC6 = json.loads((LM / "NC2-06" / "nc2_06_midpoints.json").read_text(encoding="utf-8"))

rows = []
for pair in ("12->13", "15->16", "5->6", "10->11", "13->14", "16->17"):
    z = XA2[XA2.pair == pair]
    for meas in ("bout_starts_min", "within_bout_hz", "licks_0_2s_per_drop", "drop_to_next_bout_s"):
        zz = z[z.measure == meas]
        if zz.empty:
            continue
        top = zz[zz.group.isna()]
        rec = dict(pair=pair, kind="placebo (should not change)" if pair in ("12->13", "15->16") else "switch", measure=meas,
                   pooled_p_A_vs_P_change=float(top.p_pooled_A_vs_P.iloc[0]) if len(top) else np.nan,
                   n=int(top.n.iloc[0]) if len(top) else np.nan)
        for g in ("Active", "Passive"):
            r = zz[zz.group == g]
            if len(r):
                rec[f"{g}_n"] = int(r.n.iloc[0])
                rec[f"{g}_median_change"] = float(r.median_delta.iloc[0])
                rec[f"{g}_n_down"] = int(r.n_down.iloc[0])
                rec[f"{g}_p_signrank_pooled"] = float(r.p_signrank_pooled.iloc[0])
        rows.append(rec)
TR = pd.DataFrame(rows)
TR.to_csv(OUTD / "pooled_transition_rows.csv", index=False)


def row(pair, meas):
    z = TR[(TR.pair == pair) & (TR.measure == meas)]
    return z.iloc[0] if len(z) else None


L = ["agent M, 2026-12-02. **요약만** (새 계산 없음). 출처: agent K `BEHAV_items\\XA2\\`, `XA5\\` (frame-sampled lick, 처음 780 s, "
     "코호트 안 z, 라벨을 코호트 안에서 바꾼 순열), agent L `MRPE\\E8d\\`, `MRPE\\NC2-06\\` (사용자 mRPE 패키지, 6099_white 제외 = 이전 6 + 7), "
     "`P1_S1-S4\\RESULTS_20261202.md` (사용자의 사전 등록 S1). 표: `pooled_transition_rows.csv` (K 의 합친 표에서 뽑음). 모두 탐색 분석 (S1 만 사전 등록).",
     "",
     "## 1. 전환일 lick 미세구조 (XA2, agent K) — 합친 22마리 (13→14 / 16→17 은 6099_white 없이 21)", "",
     "| 쌍 | 종류 | 측정 | A 변화 중앙값 (내려간 수 / n, p) | P 변화 중앙값 (내려간 수 / n, p) | A vs P 변화 (합친 p) |", "|---|---|---|---|---|---|"]
for r in TR.itertuples():
    L.append(f"| {r.pair} | {r.kind} | {r.measure} | {C.fnum(getattr(r, 'Active_median_change', np.nan))} ({getattr(r, 'Active_n_down', '')}/"
             f"{getattr(r, 'Active_n', '')}, {C.fp(getattr(r, 'Active_p_signrank_pooled', np.nan))}) | "
             f"{C.fnum(getattr(r, 'Passive_median_change', np.nan))} ({getattr(r, 'Passive_n_down', '')}/{getattr(r, 'Passive_n', '')}, "
             f"{C.fp(getattr(r, 'Passive_p_signrank_pooled', np.nan))}) | {C.fp(r.pooled_p_A_vs_P_change)} |")
b14, b17 = row("13->14", "bout_starts_min"), row("16->17", "bout_starts_min")
L += ["",
      f"- **두 코호트 모두 같은 방향** (K): 13→14 와 16→17 에서 바뀌는 것은 '얼마나 자주 다시 오나' (bout 시작 / 분). 13→14: Active 감소, Passive 그룹 증가 "
      f"(A vs P 변화 합친 p {C.fp(b14.pooled_p_A_vs_P_change)}); 16→17: Active 증가, Passive 그룹 감소 (합친 p {C.fp(b17.pooled_p_A_vs_P_change)}). "
      "코호트별: 새 p 0.029 (바닥), 이전 p 0.0012 (두 쌍 모두) → 두 코호트가 각자 끄는 결과.",
      "- **코호트마다 다른 것**: within-bout rate 의 13→14 회복은 morphine 날 느려졌던 그룹에서만 — 이전 코호트는 Active (6/6), 새 코호트는 Passive 그룹 (4/4). "
      "합친 표의 Active 13→14 within-bout rate 2/10 감소 (p 0.020) 는 이전 코호트 6마리가 끔. 같은 그룹이 아니므로 합친 하나의 결론으로 쓰지 않음.",
      "- placebo (12→13, 15→16): 합친 A vs P 변화 p 0.12-0.98 (움직이지 않음); 단 Passive 그룹 12→13 bout 시작은 합쳐서 10/12 감소 (p 0.042; 이전 7/8, "
      "Equal Access 중 흐름) → 13→14 의 Passive 증가는 이 흐름과 반대 방향이라 흐름으로 설명되지 않음.",
      "- 10→11 (Passive 그룹: 5일 대비 첫 자기 morphine PR; Active: 10 대비): 합쳐서 A vs P 변화 bout 시작 p 0.015, within-bout rate 0.047, "
      "drop 뒤 0-2 s lick 0.041 — 그러나 코호트마다 다른 측정이 끔 (K: 새 Passive 그룹은 (a) drop 뒤 lick 과 (b) within-bout rate 가 4/4 감소 = '맛', "
      "이전은 (c) bout 시작 7/8 감소 = 'seeking') → 합친 p 하나로 해석하지 않음.",
      "- XA5 (W1 동공, K): 14 − 13일 동공 반응 증가는 합쳐서 Active 8/9 - 9/9 (p 0.004-0.020) 이지만 Passive 도 같은 방향 (A vs P p 0.28-0.70) → "
      "'Active 가 먼저 감지' 는 지지되지 않음.",
      "",
      "## 2. mRPE 합친 피팅 (E8d) 과 마우스별 중간점 (NC2-06), agent L", ""]
try:
    act = E8D.get("cohort_term", E8D)
    L.append("- E8d 숫자는 `MRPE\\E8d\\README.md` / `e8d_cohort_term.json` 그대로:")
except Exception:  # noqa: BLE001
    pass
L += ["  - recovery (합친 n 10 / 11): meta-RPE → meta-RPE 0 % (Active, Passive 그룹) → **meta-RPE 주장 불가** (계획 §8 기준 50 % 미달; Dec 단독 16 %, Nov 단독 0 %).",
      "  - cohort 항: Active 의 RPE 2α 는 코호트별 학습률이 더 나음 (ΔBIC −14.1, LR 29.6; LOMO 에서 자기 코호트 학습률이 Dec 5/6, Nov 2/4 마리 더 잘 예측). "
      "비대칭이 반대: Dec α− 0.010 < α+ 0.119, Nov α− 0.145 > α+ 0.046. Passive 그룹은 cohort 항 불필요 (ΔBIC +7.5 ~ +23.4).",
      "  - 합친 shared fit: Active 최선 RPE t-1; RPE 2α +13.0 (두 학습률 비슷 0.060 / 0.084).",
      "  - 사용자 판단 필요 (L, 열림): 합친 14일 변화 시작 (group curve trial 16.3) 이 4 모델 모두보다 늦음 (noise-matched p 0.004-0.029; Dec 단독 ≥ 0.068) — "
      "docs/07 rule 14 와 충돌, 처음 2분 천장 때문에 모델 기각으로 쓰지 않음.",
      f"- NC2-06 (마우스별 sigmoid 중간점, Active): 합친 n 10 에서 32.4 vs 9.8 trial, paired t p 0.031 (Wilcoxon 0.055), 7/10 늦음; 같은 60-trial 창 "
      "29.0 vs 9.8, p 0.020. 코호트별: Dec 38.6 vs 12.4 (p 0.11, n 6), Nov 23.0 vs 5.9 (p 0.21, n 4) → **어느 코호트도 혼자는 아님**; 합친 p 는 보정 안 함.",
      "",
      "## 3. 사전 등록 S1 (사용자 계획, 두 코호트 합친 lag; 2026-12-02 한 번 실행)",
      "- S1: Active lag p(W1) − mean p(W2, W3), 두 코호트 OLS (cohort sum-coded): +0.16 (95 % CI +0.04 to +0.27), n 10, p 0.013, **Holm 0.038 (유의)**; "
      "cohort 항 +0.10 (p 0.09). P1 (새 코호트만) +0.06, p 0.40 (재현 안 됨, n 4); Dec 단독 +0.25 (p 0.014). → 합친 S1 은 주로 Dec 6마리가 끔 "
      "(새 4마리의 lag 은 작음: 새 Active 는 W1 에서 이미 p(lick) 을 낮춤, S2 −0.30).",
      "",
      "## 한 줄", "- 두 코호트가 **각자** 보이는 전환일 결과 = bout 시작의 반대 방향 변화 (13→14, 16→17). 합쳐서만 나오는 것 = NC2-06 마우스별 중간점 "
      "(p 0.031, 보정 없음), S1 pooled lag (Dec 쪽이 끔). 코호트마다 다른 것 = within-bout rate 의 그룹, mRPE 학습률 비대칭 (cohort 항 필요)."]
C.write_readme(OUTD, "XA2 / E8d / NC2-06 — 이미 합친 전환일 결과 요약 (agent K, L; 다시 계산 안 함)", L)
C.runs_line(9, "XA2_E8d_NC2-06_summary", "m08_transitions_summary.py", "agent K XA2 / XA5, agent L E8d / NC2-06, P1_S1-S4", 0.01,
            "ok (summary only, no new statistics)", r"COMBINED\XA2_E8d_NC2-06_summary\ (README, pooled_transition_rows.csv)",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m08_transitions_summary.py")
print(TR.round(4).to_string())
