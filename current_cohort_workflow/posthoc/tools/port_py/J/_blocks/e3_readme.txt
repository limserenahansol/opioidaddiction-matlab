    mvt = MVS[MVS.reference == "all natural-reward PR days (3-5 + 14-16)"]
    lines = [
        "## 무엇",
        "- lick cluster (ILI < 0.5 s; Dwyer 2012) 의 '개수' (시작 = 찾기 / 동기) 와 '크기' (cluster 당 lick = 좋아함) 를 "
        "날마다 나눕니다 (아이디어 L04). 1 s bout 도 같이. 새 코호트와 같은 방법.",
        "## 자료와 규칙 (이전 코호트)",
        f"- lick = {LICK_DEF_TEXT[LICK_DEF]}, 처음 780 s (새 코호트 910 s 대신).",
        "- 자기 lick 이 있는 세션만 (FR1, FR3, PR task). 6-10일 Passive 그룹은 replay (PASSIVE task): lick 선이 잠겨 lick 이 "
        "아님 → 뺌 (P09). Passive 그룹의 1-5일, 11-18일은 자기 PR 이고 lick 이 진짜입니다.",
        "- 0911 cage 2일 (FR3) 4세션은 log 에만 있고 이전 분석에 없던 세션 (frozen build 가 'not in previous analysis' 로 표시): "
        "Baseline FR 에 들어감.",
        "- 모르핀 날 = 6-13, 17-18일 (Passive 그룹은 자기 PR 인 11-13, 17-18일만); natural reward 날 = 3-5, 14-16일.",
        "## 주요 숫자",
        f"- 모든 PR 세션 (n {len(pr)}): 보상 vs cluster 개수 rho {fnum(rn[0])} (p {fp(rn[1])}), vs 크기 rho "
        f"{fnum(rs[0])} (p {fp(rs[1])}).",
        "- phase 별 (세션, 쥐 안 편차): " + "; ".join(
            f"{r['phase']}: 개수 {fnum(r['rho_rewards_number'])} / 크기 {fnum(r['rho_rewards_size'])} (쥐 안 "
            f"{fnum(r['rho_within_mouse_number'])} / {fnum(r['rho_within_mouse_size'])})" for r in res["E3"]["per_phase"]) + ".",
        "- 모르핀 vs natural reward (자기 PR 날, 쥐별 log 변화 중앙값): " + "; ".join(
            f"{r.group}: lick {fnum(r.median_dlog_licks)}, 개수 {fnum(r.median_dlog_clusters)} (p {fp(r.p_clusters)}, "
            f"{r.n_clusters_up}/{r.n} 증가), 크기 {fnum(r.median_dlog_size)} (p {fp(r.p_size)}, {r.n_size_up}/{r.n} 증가)"
            for r in mvt.itertuples()) + ".",
        "- phase 사이 분해 (쥐별 세션당 lick 의 log 변화 = 개수 + 크기, 그룹 중앙값): " + "; ".join(
            f"{r.step} {r.group}: {fnum(r.dlog_licks)} = 개수 {fnum(r.dlog_clusters)} + 크기 {fnum(r.dlog_size)}"
            for r in decs.itertuples()) + " (중앙값끼리는 정확히 더해지지 않음; 쥐별 값은 "
        "`E3_phase_decomposition_per_mouse.csv`).",
        "- 모르핀 vs Baseline PR 3-5일만: " + "; ".join(
            f"{r.group}: 개수 {fnum(r.median_dlog_clusters)} ({r.n_clusters_up}/{r.n} 증가, p {fp(r.p_clusters)}), 크기 "
            f"{fnum(r.median_dlog_size)} ({r.n_size_up}/{r.n} 증가, p {fp(r.p_size)})"
            for r in MVS[MVS.reference == "Baseline PR days 3-5"].itertuples()) + ".",
        "- 표: `E3_lick_clusters.csv` (세션), `E3_summary_part_group.csv` (Baseline FR / PR 나눔), "
        "`E3_rewards_vs_number_size_by_phase.csv`, `E3_morphine_vs_natural_per_mouse.csv`, `..._summary.csv`.",
        "## 주의",
        "- 세션을 모은 rho 는 쥐 사이 차이와 날짜 효과가 섞입니다 (쥐 안 편차 열을 같이 봄).",
        "- natural reward 날에는 모르핀 뒤의 Withdrawal 14-16일이 들어 있어서, 기준선 3-5일만 쓴 비교도 같이 둡니다.",
        "- 11일부터 섭취량이 쥐마다 다릅니다 (보상 수를 옆에 둠). 그룹 안 signed-rank: Active n 6 → 가장 작은 p 0.031, "
        "Passive n 8 → 0.008 (7 → 0.016)."]
    readme(d, "E3 - lick cluster: 개수 vs 크기, 이전 코호트 (idea L04)", lines)
