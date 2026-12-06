# tools\posthoc — post-hoc guard (2026-11-18)

18일차 뒤 post-hoc 분석 (`analysis\posthoc_plan\POSTHOC_ANALYSIS_PLAN.md`) 의 단계를 돌리기 전에 **매번** 이 guard 를 먼저 돌린다.
이전 pipeline 에서 결과가 조용히 틀릴 수 있는 곳 (P17, P19) 을 막는다. 사용자 요청 (2026-11-18): "correct it".

원래 코드 (repo `tools\opioidaddiction-matlab`, archive A, portable PP, BT) 는 **읽기만** 하고, 고치거나 옮기거나 지우지 않는다.
guard 가 쓰는 곳은 세 군데뿐이다:
- 기록: `analysis\posthoc_plan\guard_log.csv`
- 지정한 새 코호트 출력 폴더
- `port-copy` 로 만드는 port 복사본

```
python = tools\.venv_pkg313\Scripts\python.exe -X utf8 tools\posthoc\posthoc_guard.py
```

경로 규칙 (사용자 2026-11-18: "please use local drive not one drive"):
- guard 는 자기 파일 위치에서 project root 를 찾으므로 (두 단계 위), project 를 옮겨도 그대로 작동한다. 절대 경로는 코드에 없다.
- project 밖에 있는 이전 코호트 폴더 (A, PP, BT) 의 위치는 `external_roots.csv` 에 있다:
  - 먼저 project 바로 옆 (`..\이름`) 에서 찾는다.
  - 없으면 `%OneDriveCommercial%\Documents\이름` 에서 찾는다 (예전 자리, 읽기만).
  - 둘 다 없으면 `pins` 가 STOP 하고 시도한 경로를 보여 준다. 그때는 이 파일만 고치면 된다.

| 명령 | 막는 함정 | 하는 일 |
|---|---|---|
| `pins` | 옛 스크립트 판 | `script_pins.csv` 에 고정한 사본 12개의 sha256 을 확인하고, `port\` 안의 port 복사본도 확인 |
| `pins --check FILE` | 옛 스크립트 판 | GitHub 의 옛 `analyze_advanced_pipeline.m` (4,849줄) 와 옛 lick MEGA (`run_lick_mega_pipeline.m`) 는 **거부**. A 판 (5,167줄) 과 `run_lick_mega_pipeline_new.m` 은 통과 |
| `port-copy SCRIPT DEST` | 옛 판으로 만든 port | 고정한 맞는 판만 복사하고, 첫 줄에 출처 stamp (`% PORT_SOURCE ... sha256=...`) 를 남김. 원래 코드 폴더 안에는 쓰지 않고, 덮어쓰지 않음 |
| `run --run run_0NN` | 날짜순 "최신 run" | run 이름을 꼭 받음 (`latest` 는 거부). 그 run 의 쥐가 `cohort_manifest.csv` 8마리와 같은지 확인 |
| `pr-tables --run run_0NN --step10 FILE` | `make_pr_tables.py` 가 이전 코호트 표를 씀 | 새 코호트 Step 10 표를 경로로 꼭 받음. 이전 코호트 `reference_step10_...csv` 로 넘어가지 않고, PP `data\derived` 에 쓰지 않음. 출력의 쥐 = manifest 8마리인지, group 이 manifest 와 같은지 확인. 실험 중이면 (`claude_jobs_guard.ps1 -Mode quiet`) 돌지 않음 |
| `step08-cache [--run] [--outdir] [--site]` | Step 08 의 `SKIP_ENRICH_IF_CACHED = true`, `OVERRIDE_RUN` | 캐시된 Step 08 출력의 쥐 id 를 읽어서, 다른 코호트이거나 알 수 없으면 STOP (파일은 지우지 않음). 출력 폴더는 run 마다 새 빈 폴더. 같은 run 의 S04 `per_trial_features.csv` 가 있어야 함 |

종료 코드: 0 = OK, 2 = STOP (STOP 줄을 읽을 것), 1 = 명령을 잘못 씀.

2026-11-18 시험 결과는 이 대화에 있음. 기록은 `guard_log.csv` 에 `note = test` 로 남아 있음.
- 옛 판 2개는 거부됨.
- Step 10 표가 없으면 STOP (이전 코호트 표로 넘어가지 않음).
- 가짜 새 코호트 Step 10 표로 끝까지 돌려 봄 (scratch 폴더에만 씀). 8마리 OK, PP `data\derived` 는 그대로.
- A/BT 의 이전 코호트 캐시 (14마리) 를 목록으로 보여 줌.
