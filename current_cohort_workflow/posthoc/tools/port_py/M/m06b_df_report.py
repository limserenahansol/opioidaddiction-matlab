# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m06b_df_report.py - README of COMBINED\C02_drugfilter from the outputs of m06_drugfilter.py (no new computation)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

D = C.OUT / "C02_drugfilter"
CN = pd.read_csv(D / "DF_counts.csv")
SH = pd.read_csv(D / "DF_drug_filter_shape.csv")
TT = pd.read_csv(D / "DF_heldout_tests.csv")
CI = pd.read_csv(D / "DF_cohort_intercepts.csv")
RJ = json.loads((D / "DF_results.json").read_text(encoding="utf-8"))
A = pd.read_csv(D / "DF_lomo_auc_per_mouse.csv")

L = ["agent M, 2026-12-02. **탐색 분석.** 코드 `tools\\posthoc\\port_py\\M\\m06_df_lib.py` (agent G 의 port `G\\dfx_core.py` / `story_model.py` "
     "함수 사본) + `m06_drugfilter.py`, 보고서 `m06b_df_report.py`. Python `tools\\.venv_pkg313`.",
     "",
     "## 무엇",
     "- 원래 pause GLM (pause ≥ 30 s; 보상 / lick 이력 filter = raised-cosine 8개, 2-600 s, 창 900 s; ridge lambda 10; drug-free 4-5 + 14-16일, "
     "morphine 11-13 + 17-18일; Passive 6-10일 제외; PR 세션, lick ≥ 20, 보상 ≥ 2).",
     "- 두 코호트의 frame-sampled onset (이전 = 발표 입력 run009_events.pkl, 새 = agent E 의 final B0 cache) 을 **처음 780 s 로 자름** "
     f"(J 의 make_events_780 규칙; 4-18일 session 1 에서 lick onset 이전 {RJ['cut_counts']['prev'][0]} / 새 {RJ['cut_counts']['new'][0]} 개, "
     f"보상 {RJ['cut_counts']['prev'][1]} / {RJ['cut_counts']['new'][1]} 개 빠짐).",
     "- fit: (a) 코호트 하나씩, (b) 합침 + cohort 절편, (c) 합침, cohort 항 없음. band = bootstrap "
     f"{RJ['n_boot']} 번 (코호트 x 그룹 안에서 쥐를 복원 추출, 두 날 유형에 같은 쥐; G 의 paired bootstrap 을 코호트로 층화). "
     "held-out = 그룹 안 leave-one-mouse-out (Active 10, Passive 12), 쥐마다 자기 lick 의 AUC.",
     f"- 재현 확인: 이전 코호트 780 s drug filter = agent J 의 window780 결과와 같음 (최대 차 "
     + ", ".join(f"{k.split(':')[0]} {v:.1e}" for k, v in RJ["check_vs_J_window780"].items()) + ").",
     "",
     "## 개수 (lick / pause / 쥐)", "",
     "| 그룹 | 날 | 이전 | 새 | 합침 |", "|---|---|---|---|---|"]
for (g, dn), z in CN.groupby(["group", "days"], sort=False):
    z = z.set_index("cohort")
    L.append(f"| {g} | {dn} | {int(z.loc['prev', 'licks'])} / {int(z.loc['prev', 'pauses'])} / {int(z.loc['prev', 'mice'])} | "
             f"{int(z.loc['new', 'licks'])} / {int(z.loc['new', 'pauses'])} / {int(z.loc['new', 'mice'])} | "
             f"{int(z.loc['pooled', 'licks'])} / {int(z.loc['pooled', 'pauses'])} / {int(z.loc['pooled', 'mice'])} |")
L += ["", "- 합친 fit 에서 lick 은 이전 코호트가 더 많음 (예: Passive morphine 이전 5,986 vs 새 2,796) → 합친 filter 모양은 이전 쪽으로 기움.", "",
      "## drug filter 모양 (morphine-day − drug-free reward filter; 95 % bootstrap band 가 0 을 벗어나는 lag)", "",
      "| 그룹 | fit | 1-8 s 최대 (s) | 5-23 s 최소 (s) | band > 0 | band < 0 |", "|---|---|---|---|---|---|"]
for r in SH.itertuples():
    L.append(f"| {r.group} | {r.fit} | {r.peak_1_8s:+.2f} ({r.peak_1_8s_at_s:.1f}) | {r.min_5_23s:+.2f} ({r.min_5_23s_at_s:.1f}) | "
             f"{r.band_above_0} | {r.band_below_0} |")
L += ["", "- 발표 (이전, 세션 전체): Passive +0.96 at 2.6 s, Active −0.39 at 9.2 s. new_minus_prev = 새 − 이전 (band 가 0 을 벗어나면 모양이 코호트마다 다름).",
      "", "## cohort 절편 (합친 fit, log-odds: 새 코호트의 pause 경향)", ""]
for r in CI.itertuples():
    L.append(f"- {r.group} {r.days}: {r.cohort_new_coef_logodds:+.3f}")
L += ["", "## held-out (쥐 단위, exact signed-rank; 이전 / 새 / 합침)", "",
      "| 그룹 | 비교 | 범위 | n | 평균 a | 평균 b | a > b | p |", "|---|---|---|---|---|---|---|---|"]
for r in TT.itertuples():
    L.append(f"| {r.group} | {r.comparison} | {r.scope} | {r.n_mice} | {r.mean_a:.3f} | {r.mean_b:.3f} | {r.n_a_gt_b} | {C.fp(r.p_signrank_exact)} |")
L += ["", "## 파일",
      "- `DF_drug_filters_with_bands.csv` (tau x 그룹 x fit: drug filter + 95 % band), `DF_drug_filter_shape.csv`, `DF_bootstrap.npz`",
      "- `DF_lomo_auc_per_mouse.csv`, `DF_heldout_tests.csv`, `DF_cohort_intercepts.csv`, `DF_counts.csv`, `DF_results.json`",
      "- `DF_drug_filters.png` (왼쪽 두 칸: 그룹별 drug filter, 이전 / 새 / 합침 + band; 오른쪽: 새 − 이전)"]
C.write_readme(D, "C02 drug filter — 두 코호트 합침 + cohort 항 (처음 780 s)", L)
print("ok")
