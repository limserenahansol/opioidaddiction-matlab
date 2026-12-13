# Post-hoc analysis tools (Nov-2026 cohort, with the Dec-2025 cohort)

A record of the code used for the post-hoc analysis after day 18 (started 2026-12-01). Results and data are not in the repo.

## What is here

### `tools/`
A copy of the project's `tools\posthoc\`:
- `posthoc_guard.py`
  - pins every original pipeline script by sha256 (`script_pins.csv`);
  - makes port copies only from a pinned original (`port-copy`, which stamps a `PORT_SOURCE` line);
  - stops the known silent failure modes (old copies, foreign cached Step 08 outputs, the previous cohort's fallback tables).
- `port/`: MATLAB port copies of the original step scripts for the new cohort. Every change is marked `PORT 2026-12-01`. The originals in the step folders of this repo are unchanged.
- `port_lib/`: helpers that run the ports on the new cohort (`newcohort_cfg.m`, `run_port.py`, the run manifests in `runs/`) and the port rules.
- `port_py/`: Python ports and analyses written by the post-hoc agents (folders `BC`, `D`, `G`, `J`, `M`).
- `external_roots.csv`: where the external archives are, relative to the project or through a `%VARIABLE%`.

### `analysis_scripts/`
- **`N_nov/`**: the November-deck items N01, N02, N05 and N16 on the new cohort.
  - `n16_straub_all_time.py`: one Straub rule for every day (Straub frames / all frames of the first 5 min; user 2026-12-03).
  - `N05_v2_day13_first15m10s/`: day 13 in the first 15:10.
- **`COMBINED/NEW2_baseline_windows_20261206/`**: Baseline-window sensitivity.
  - PR: change from the own Baseline, days 3-5 vs days 4-5.
  - Pupil: % of the own days 3-5 mean vs the own days 1-5 mean.
  - Its days 3-5 values reproduce COMBINED / NEW2 (120 / 120).
- **`exploratory/E1_pr_licks_v2_day13_first15m10s/`**: the E1 summary tables with day 13 in the first 15:10 (user 2026-12-06). PR stays the whole 20-min session.

### `deck/` (added 2026-12-13)
The PI deck code: the figure rule, the v3 / v4 deck builders with their checks, and the easy talk deck. See
`deck/README.md`. Slide words with hard-coded results stay in the local project.

## Paths
Following this repo's rules (no absolute paths, no personal details), the copies here write local places as placeholders:

| Placeholder | Means |
|---|---|
| `<PROJECT_ROOT>` | the local project folder |
| `<USER_HOME>` | a user home folder |
| `<DRIVE_X>:` | a drive letter |
| `<USER>` | a user name |

The scripts ran from the local project. To run one, set these places in a local copy.

## Rules the code follows
- Original scripts are never edited. Ports are made only through `posthoc_guard.py port-copy`.
- Mouse = the statistical unit, with exact tests.
- Day 13 (20-min session): PR = the whole session. Every other measure is the first 15:10.
- Passive-group contact lines on the yoked days 6-10 are not licks.
- Days 1-2 (FR) are not analysed.
