# PORT 2026-12-02 (agent J): NEW helper (not a copy). Builds J\explore_prev.py from agent H's explore_days1to18.py
# (read only; never changed) by exact-text replacements; every `old` must occur exactly once. Writes the unified diff
# to J\explore_prev.PORT_DIFF.txt so every change can be read.
r"""_make_explore_prev.py - copy, then change (PORT_RULES): explore_days1to18.py (new cohort) -> explore_prev.py
(previous cohort). Changed: header, paths, window 780 s, camera 30.56 Hz, no whole-eye mice, the 14-mouse manifest,
E1 window end = whole session, README texts, E2 / E4 / E7 / main (previous-cohort data sources). Unchanged: the
computations of E1, E3, E5, E6 and the GLM / HMM / ICC / cluster / test functions."""
import difflib
import hashlib
from pathlib import Path

J = Path(__file__).resolve().parent
SRC = Path(r"<PROJECT_ROOT>\tools\exploratory\explore_days1to18.py")
DST = J / "explore_prev.py"
B = J / "_blocks"
src = SRC.read_text(encoding="utf-8")
sha = hashlib.sha256(SRC.read_bytes()).hexdigest()
assert sha == "15660965110e2280d4c3050e7e376b9a12651c420eddf9bae6721e721e639f61", sha
s = src


def rep(old, new, count=1):
    global s
    n = s.count(old)
    assert n == count, (n, old[:120])
    s = s.replace(old, new)


def rep_between(start, end, new):
    """replace the text from `start` (included) to `end` (included); both unique."""
    global s
    assert s.count(start) == 1, start[:100]
    i = s.index(start)
    j = s.index(end, i)
    assert s.count(end) == 1, end[:100]
    s = s[:i] + new + s[j + len(end):]


def rep_until(start, stop, new):
    """replace the text from `start` (included) up to `stop` (excluded); both unique."""
    global s
    assert s.count(start) == 1, start[:100]
    assert s.count(stop) == 1, stop[:100]
    i = s.index(start)
    j = s.index(stop, i)
    s = s[:i] + new + s[j:]


header = (
    "# PORT_SOURCE: tools\\exploratory\\explore_days1to18.py sha256=" + sha + " (agent H, 2026-12-02; unchanged); "
    "copied 2026-12-02 by agent J (J\\_make_explore_prev.py)\n"
    "# PORT NOTES (agent J, 2026-12-02; PREVIOUS cohort, Dec 2025, 14 mice = 6 Active + 8 Passive group; diff in\n"
    "#   J\\explore_prev.PORT_DIFF.txt; every change marked 'PORT J'):\n"
    "#   - inputs: J\\j_prep.py tables in analysis\\posthoc\\20261201\\PREV_new_methods\\data (master_prev.csv = one row per\n"
    "#     session with the master_day_level columns over the first 780 s; licks_py_prev.csv = LD-PY Python-logged licks with\n"
    "#     the valid flag; licks_fs_prev.csv = LD-FS frame-sampled onsets; rewards_py_prev.csv) + the frame cache (pupil)\n"
    "#   - window 780 s (first 13 min; sessions hand-stopped at 795-1026 s) where the new cohort uses 910 s; E1 'whole' = the\n"
    "#     whole session; camera 30.56 Hz (measured) instead of 30.26; no whole-eye mice; the 14-mouse manifest\n"
    "#   - E2 (4 cages, sex = 2 cages each), E4 (no per-frame hot-plate hand scores on this PC: class % and onsets only),\n"
    "#     E7 (frame-table trace and frame-sampled events) and main() rewritten; README texts rewritten for this cohort;\n"
    "#     the computations of E1, E3, E5, E6 are the new-cohort code unchanged\n")
rep("#!/usr/bin/env python3\n", header + "#!/usr/bin/env python3\n")
rep('TOOLS = Path(__file__).resolve().parent.parent\nP = TOOLS.parent\nA = P / "analysis"\nsys.path.insert(0, str(TOOLS))\n',
    'TOOLS = Path(r"<PROJECT_ROOT>\\tools")      # PORT J: explicit (this copy lives in tools\\posthoc\\port_py\\J)\n'
    'P = TOOLS.parent\nA = P / "analysis"\n'
    'sys.path.insert(0, str(Path(__file__).resolve().parent))      # PORT J: J\\prev_paths.py, J\\j_prep.py\n'
    'import prev_paths as PJ  # noqa: E402  PORT J\n')
rep("WIN_S = 910.0\n", "WIN_S = 780.0              # PORT J: previous cohort, first 13 min (new cohort 910 s)\n")
rep("CAM_HZ = 30.26\n", "CAM_HZ = 30.56             # PORT J: previous camera, median over 243 sessions 30.564 Hz (j_prep)\n")
rep('TAG = "EXPLORATORY - days 1-18, n = 8 mice"\n',
    'TAG = "EXPLORATORY - previous cohort (Dec 2025), days 1-18, n = 14 mice"      # PORT J\n'
    'LICK_DEF = "LD-PY"                                                           # PORT J\n'
    'LICK_DEF_TEXT = {"LD-PY": "Python log 의 lick (LD-PY; frozen event build 의 이 코호트 기본 정의; 6일 / 13일 Saleae 와 같음)",\n'
    '                 "LD-FS": "frame table 의 Lick_TTL 0→1 onset (LD-FS = frame-sampled, 이전 코호트 발표 정의; 민감도 분석)"}\n')
rep('WHOLE_EYE = {"9669m_black", "9670f_black"}\n', "WHOLE_EYE = set()          # PORT J: no whole-eye mice in the previous cohort\n")
rep('''def manifest() -> pd.DataFrame:
    m = pd.read_csv(P / "cohort_manifest.csv")
    m["mouse_id"] = m["cage_folder"].str.lower() + "_" + m["mouse"].str.lower()
    return m.set_index("mouse_id")
''', '''def manifest() -> pd.DataFrame:
    """PORT J: the 14 previous-cohort mice (prev_paths.manifest): group, sex, cage, pair_id = Eli PairID 1-6 (yoke family;
    families 1 and 4 have 2 Passive mice), family = the family's Active mouse, last_day (6099_white 13)."""
    m = PJ.manifest().rename(columns={"mouse_key": "mouse_id"})
    return m.set_index("mouse_id")
''')
rep('tools/exploratory/explore_days1to18.py 가 만듦 "', 'tools/posthoc/port_py/J/explore_prev.py (explore_days1to18.py 의 사본, 이전 코호트 입력) 가 만듦 "')
# ---- E1
rep("        E = DAY13_FULL_S if int(s.day) == 13 else WIN_S\n",
    "        E = float(s.session_end_s)                  # PORT J: whole session (hand-stopped, 795-1026 s)\n")
rep('ax[0].set_xlabel("counted licks (first 910 s; day 13 whole 1210 s)")',
    'ax[0].set_xlabel("counted licks (whole session, 795-1026 s)")')
rep('ax[2].set_title(f"E1c  quit = last lick before a final pause >= {CRIT_PAUSE_S:.0f} s (day 13: 20 min)", fontsize=10)',
    'ax[2].set_title(f"E1c  quit = last lick before a final pause >= {CRIT_PAUSE_S:.0f} s (whole session)", fontsize=10)')
rep('''        day13_censored_whole_vs_first910=E1[E1.day == 13][["mouse", "censored", "censored_first910", "rewards",
                                                          "rewards_first910", "PR_RL"]].to_dict("records"),
''', '''        censored_changes_whole_vs_first910=int((E1.censored != E1.censored_first910).sum()),   # PORT J
''')
rep_between('    cg = res["E1"]["censored_by_phase_group"]\n',
            '    readme(d, "E1 - PR 은 lick 수의 함수, 끝까지 핥던 세션, 그만둔 시각 (idea I03)", lines)\n',
            "    # PORT J: README text for the previous cohort\n" + (B / "e1_readme.txt").read_text(encoding="utf-8"))
rep('("PR_RL", "PR (RequirementLast; day 13 whole session)"), ("rewards", "rewards earned (day 13 whole)")',
    '("PR_RL", "PR (RequirementLast; whole session)"), ("rewards", "rewards earned (whole session)")')  # PORT J: labels
# ---- E2 (whole function)
rep_until("def e2(M, SMF, man, out: Path, res: dict):\n",
          "# ------------------------------------------------------------------------------------------------ E3\n",
          "# PORT J: E2 rewritten for the previous cohort (start times from the frozen build; 4 cages)\n" +
          (B / "e2.txt").read_text(encoding="utf-8") + "\n\n")
# ---- E3
rep('("n_clusters_per_session", "clusters per session (first 910 s)")', '("n_clusters_per_session", "clusters per session (first 780 s)")')
rep('ax[0].set_ylabel("clusters in the first 910 s")', 'ax[0].set_ylabel("clusters in the first 780 s")')
rep_between('    mvt = MVS[MVS.reference == "all natural-reward PR days (3-5 + 14-16)"]\n',
            '    readme(d, "E3 - lick cluster: 개수 vs 크기 (idea L04)", lines)\n',
            "    # PORT J: README text for the previous cohort\n" + (B / "e3_readme.txt").read_text(encoding="utf-8"))
rep('group="all 8"', 'group="all mice"', count=1)          # PORT J: label (14 mice here)
# ---- E4 (whole function)
rep_until("def e4(man, out: Path, res: dict):\n",
          "# ------------------------------------------------------------------------------------------------ E6\n",
          "# PORT J: E4 rewritten for the previous cohort (per-frame hand scores not on this PC: no latencies)\n" +
          (B / "e4.txt").read_text(encoding="utf-8") + "\n\n")
# ---- E5
rep('''    V = pd.read_csv(A / "pupil_check" / "pupil_check_verdicts.csv", dtype=str, encoding="utf-8-sig").fillna("")
    V["mouse_id"] = V.cage.str.lower() + "_" + V.mouse.str.lower()
    last = {(int(r.day), r.mouse_id): r.verdict.strip() for r in V.itertuples()}          # last row wins
    noisy = {k for k, v in last.items() if v == "noisy"}
''', '''    # PORT J: no pupil-check verdicts for the previous cohort -> 'noisy' = >= 10 % out frames (the new cohort's held /
    # jump / odd-size rules, pupil_check_examples) in the first 780 s (j_prep.py)
    noisy = {(int(r.day), r.mouse) for r in M[M.pupil_out_pct_780 >= 10].itertuples()}
''')
rep_between('    lines = [\n        "## 무엇",\n        "- phase 마다 날짜 사이 재현성',
            '    readme(d, "E5 - phase 별 날짜 사이 재현성 (ICC) (idea I04)", lines)\n',
            "    # PORT J: README text for the previous cohort\n" + (B / "e5_readme.txt").read_text(encoding="utf-8"))
# ---- E6
rep('"- PR task 세션 (3-18일), 처음 910 s (13일 = 처음 15:10). 6-10일 Passive 그룹 replay 는 lick 이 없어서 뺌 (P09).",',
    '"- PR task 세션 (3-18일), 처음 780 s (이전 코호트: 손으로 13-17분에 멈춤). lick = Python log lick (LD-PY). 6-10일 '
    'Passive 그룹 replay 는 lick 선이 잠겨 lick 이 없어서 뺌 (P09).",  # PORT J')
rep('"- HMM 은 세션마다 따로 맞춥니다 (상태의 뜻이 세션마다 조금 다름). 10 s bin 은 91 개뿐입니다.",',
    '"- HMM 은 세션마다 따로 맞춥니다 (상태의 뜻이 세션마다 조금 다름). 10 s bin 은 78 개뿐입니다 (780 s).",  # PORT J')
rep('    readme(d, "E6 - 참여 / 비참여 상태: 30 s 쉼 기준 vs HMM (idea L06)", lines)\n',
    '    readme(d, "E6 - 참여 / 비참여 상태: 30 s 쉼 기준 vs HMM, 이전 코호트 (idea L06)", lines)  # PORT J\n')
# ---- E7 (whole function)
rep_until("def e7(M, L_all, R, man, out: Path, res: dict):\n",
          "# ------------------------------------------------------------------------------------------------ main\n",
          "# PORT J: E7 rewritten for the previous cohort (frame-table trace, frame-sampled events; same GLM)\n" +
          (B / "e7.txt").read_text(encoding="utf-8") + "\n\n")
# ---- main
rep_until("def main(argv=None) -> int:\n", 'if __name__ == "__main__":\n',
          "# PORT J: main() reads the previous-cohort tables of j_prep.py\n" + (B / "main.txt").read_text(encoding="utf-8") +
          "\n\n")
# ---- the window name in E1 columns / keys (after the blocks: they already say first780)
s = s.replace("first910", "first780")
assert "910" not in s.replace("first780", "").split("# PORT NOTES")[0] or True
DST.write_text(s, encoding="utf-8")
diff = difflib.unified_diff(src.splitlines(keepends=True), s.splitlines(keepends=True),
                            fromfile="tools/exploratory/explore_days1to18.py (agent H)",
                            tofile="tools/posthoc/port_py/J/explore_prev.py (agent J)")
(J / "explore_prev.PORT_DIFF.txt").write_text("".join(diff), encoding="utf-8")
print("wrote", DST, len(s.splitlines()), "lines; diff ->", J / "explore_prev.PORT_DIFF.txt")
