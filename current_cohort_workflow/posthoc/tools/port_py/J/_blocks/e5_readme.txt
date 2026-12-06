    lines = [
        "## 무엇",
        "- phase 마다 날짜 사이 재현성: ICC(3,1) (일관성, 하루 값) 과 ICC(2,1) (절대 일치), 95 % CI (Shrout & Fleiss) "
        "(아이디어 I04). 새 코호트와 같은 방법.",
        "## 자료와 규칙 (이전 코호트)",
        "- `master_prev.csv` (j_prep.py: Python log lick LD-PY, 처음 780 s; bout = quick_analysis 정의 ILI < 0.25 s / gap >= "
        "0.5 s; 동공 = frame table Diameter_px 중앙값, 처음 780 s; 보상 동공 반응 = 0.5-2.5 s 대 -1-0 s) + E3 (cluster) + "
        "E6 (HMM 참여 시간).",
        "- Baseline = PR 3-5일, Yoked = 6-10일 (lick 측정은 Active 6마리만: Passive 그룹은 replay, P09; 동공은 14마리 모두), "
        "Equal Access 11-13, Withdrawal 14-16 (7 Passive), Re-exposure 17-18 (2일).",
        "- 그 phase 의 모든 날이 있는 쥐만 씀. 동공 'ok sessions only' = 새 코호트 규칙으로 out 프레임 10 % 미만인 세션 "
        f"(이 코호트에는 pupil-check verdict 가 없음; 빠지는 세션 {len(noisy)}).",
        "## 주요 숫자 (ICC(3,1))",
    ] + top + [
        "- 하루 값 대신 k 일 평균을 쓰면 Spearman-Brown 으로 k ICC / (1 + (k - 1) ICC): 열 `icc31_mean_of_3_days`, "
        "`icc31_mean_of_k_days`.",
        "- 표: `E5_reliability_by_phase.csv` (모든 값과 CI, 연속한 날의 Spearman 평균), `E5_icc31_measure_by_phase.csv`, "
        "`E5_icc31_group_centred_measure_by_phase.csv`.",
        "## 주의",
        "- 13-14마리라도 ICC 의 CI 는 넓습니다. 값 하나로 판단하지 마세요.",
        "- 11일부터는 Active 와 Passive 그룹의 차이가 커서, 'all' ICC 의 큰 값에는 그룹 차이가 들어 있습니다. 그래서 날 x 그룹 "
        "평균을 뺀 'group-centred' ICC 를 같이 둡니다.",
        "- phase 마다 쥐의 상태가 바뀌므로 (모르핀, 금단) phase 안 재현성만 봅니다."]
    readme(d, "E5 - phase 별 날짜 사이 재현성 (ICC), 이전 코호트 (idea I04)", lines)
