    cg = res["E1"]["censored_by_phase_group"]
    qg = res["E1"]["quit_min_median_by_phase_group"]
    # PORT J: the Nov-deck note N03 ('Active quit before the end in ~3 % of morphine-day sessions, Passive ~58 %')
    mo = E1[E1.reward_type == "morphine"]
    n03 = {g: dict(quit=int(z.quit.sum()), n=len(z), pct=round(100 * float(z.quit.mean()), 1))
           for g, z in mo.groupby("group")}
    n03_780 = {g: dict(quit=int(z.quit_first780.sum()), n=len(z), pct=round(100 * float(z.quit_first780.mean()), 1))
               for g, z in mo.groupby("group")}
    res["E1"]["N03_quit_share_morphine_days_whole"] = n03
    res["E1"]["N03_quit_share_morphine_days_first780"] = n03_780
    res["E1"]["session_end_s_range"] = [float(E1.window_end_s.min()), float(E1.window_end_s.max())]
    lines = [
        "## 무엇",
        "- PR 은 요구가 1, 2, 3 ... 으로 늘어서 보상 n 개 = counted lick n(n+1)/2 개로 정해집니다 (아이디어 I03). 이전 코호트도 "
        "같은 PR (1부터 +1, lock-out 0.2 s).",
        "- 세션 끝까지 핥고 있던 세션 (마지막 30 s 이상 쉼이 없음) 은 PR 이 잘린 값 (censored) 입니다.",
        "- 그만둔 시각 `quit_min` = 마지막 30 s 이상 쉼 앞의 마지막 lick.",
        "## 자료 (이전 코호트)",
        "- frozen event build (`I13_preregistered\\data`, cohort previous) 의 Python log lick (LD-PY; `counted` = log 의 valid 표시), "
        "보상 명령 (reward_cmd), trial 시작. PR = 그 세션의 RequirementLast (= 이전 표와 179/179 같음).",
        "- PR task 세션만 (3-18일). 6-10일 Passive 그룹은 PASSIVE task (yoked replay, lick 선 잠김) 라서 넣지 않음 (P09).",
        "## 규칙",
        f"- 'whole' = 세션 전체 (손으로 멈춤: {res['E1']['session_end_s_range'][0]:.0f}-{res['E1']['session_end_s_range'][1]:.0f} s); "
        "`*_first780` 열 = 처음 780 s (새 코호트의 910 s 대신; 모든 세션이 795 s 이상).",
        "- PR = RequirementLast = 보상 + 1.",
        "- Passive 그룹은 1-5일, 11-18일에 자기 PR (own PR) 입니다.",
        "## 주요 숫자",
        f"- 규칙이 맞는 세션: {res['E1']['rule_holds']}/{res['E1']['n_sessions']} (안 맞는 세션: " + ("; ".join(
            f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards']}, counted {r['counted_licks']} → {r['rewards_from_counted']}"
            for r in res["E1"]["rule_fails"]) or "없음") + "). lick 과 보상의 Spearman "
        f"{fnum(res['E1']['rho_licks_rewards'], 3)} (counted lick {fnum(res['E1']['rho_counted_rewards'], 3)}).",
        f"- PR = 보상 + 1 인 세션: {res['E1']['RL_equals_rewards_plus_1']}/{res['E1']['n_sessions']}" + (
            " (아닌 세션: " + "; ".join(f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards']}, RL {r['PR_RL']:.0f}"
                                     for r in res["E1"]["RL_mismatch"]) + ")" if res["E1"]["RL_mismatch"] else "") + ".",
        f"- 끝까지 핥던 (censored) 세션: 전체 {res['E1']['censored']}/{len(E1)} (처음 780 s 로 자르면 "
        f"{res['E1']['censored_first780']}).",
        "- phase x group 별 censored (세션 수): " + "; ".join(f"{k} {v}" for k, v in cg.items()) + ".",
        "- 그만둔 세션의 그만둔 시각 중앙값 (분): " + "; ".join(
            f"{k} {v if v is not None else '없음 (모두 끝까지 핥음)'}" for k, v in qg.items()) + ".",
        "- Nov deck N03 ('모르핀 날 세션 중 끝 전에 그만둔 비율: Active 약 3 %, Passive 약 58 %', 정의 CHECK) 와 비교, 같은 "
        "규칙 (30 s 쉼): 세션 전체 " + "; ".join(f"{g} {v['quit']}/{v['n']} = {v['pct']} %" for g, v in n03.items()) +
        "; 처음 780 s " + "; ".join(f"{g} {v['quit']}/{v['n']} = {v['pct']} %" for g, v in n03_780.items()) + ".",
        "- log 표 (master_prev, 처음 780 s) 와 다른 세션 (보상, counted lick): " + (
            "; ".join(f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards_first780']} vs {r['master_rewards_first780']}, counted "
                      f"{r['counted_licks_first780']} vs {r['master_licks_valid_first780']}"
                      for r in res["E1"]["master_mismatch"]) or "없음") +
        " (창 경계: 여기는 t <= 780 s, master_prev 는 t < 780 s).",
        "- 표: `E1_pr_licks.csv`, `E1_summary_phase_group.csv` (쥐별 phase 평균 → 그룹 중앙값, 정확 Mann-Whitney; 보상 수를 "
        "옆에 둠), `E1_censoring_phase_group.csv`.",
        "## 주의",
        "- censored 세션의 PR 은 하한값입니다. 세션을 손으로 멈췄으므로 '끝까지 핥음' 은 멈춘 시각에도 달려 있습니다.",
        "- 6 대 8 정확 Mann-Whitney 의 가장 작은 p = 0.0007 (6 대 7 = 0.0012).",
        "- 11일부터는 쥐마다 스스로 얻은 양이 다릅니다: 보상 수를 함께 보세요."]
    readme(d, "E1 - PR 은 lick 수의 함수, 끝까지 핥던 세션, 그만둔 시각, 이전 코호트 (idea I03)", lines)
