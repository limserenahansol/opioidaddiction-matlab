# Post-hoc port rules (new cohort 9669m / 9670f) — 2026-12-01

Goal: run the previous cohort's MATLAB analysis scripts on the NEW cohort with the analysis logic unchanged. Only the
hard-coded cohort / environment parts change. Worked example (read it first): 
`tools\posthoc\port\step07_advanced\analyze_passive_active_dashboard_dec2.m` (port notes at the top, every change marked
`PORT 2026-12-01`), patched by `<USER_HOME>\AppData\Local\Temp\claude\594b7fa095477553\2672420a-6e25-4aab-95c3-d06c951675fb\scratchpad\posthoc\p_dec2.py`
with `tools\posthoc\port_lib\patch_port.py`; it ran OK in 6 min (log `analysis\posthoc\20261201\logs\S07_dec2.log`).

Project root: `<PROJECT_ROOT>`. Python: `tools\.venv\Scripts\python.exe` (pandas, numpy, scipy; no sklearn),
`tools\.venv_pkg313\Scripts\python.exe` (+ sklearn). MATLAB R2026b with Statistics, Optimization, Bioinformatics,
Signal, Image toolboxes.

## Never

1. Never edit, move or write inside the original code: R = `tools\opioidaddiction-matlab`, A =
   `<DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100\06_analysis_code\opioidaddiction-matlab`, PP =
   `<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\opioid_posthoc_portable`, BT = `<DRIVE_C>:\Data\prev_cohort_reference\behavior_task_zip\behavior_task`.
2. Never write to `step02_base`, `analysis\days`, `pupil_tst_teach`, `assays`, `video`, `salae`, `python` or any OneDrive path.
   Never run or change the daily routine. Never delete anything.
3. Never write Python with backslashes through a bash heredoc (`\\` collapses to `\`): write scripts with the Write tool.

## How

1. Port copy ONLY with the guard (the script is already pinned):
   `tools\.venv_pkg313\Scripts\python.exe -X utf8 tools\posthoc\posthoc_guard.py port-copy <script.m> tools\posthoc\port\<stepfolder>\`
   Line 1 of the copy is the `% PORT_SOURCE:` stamp — never remove it. The copy keeps the function name.
2. Patch with `tools\posthoc\port_lib\patch_port.py` (`patch(file, [(old, new), ...], notes=[...])`: exact text, each
   `old` must occur once; writes a PORT NOTES block after the stamp). Change ONLY:
   a. data root + newest run (`rootTry = '<DRIVE_K>:\...'`, `dir(...run_*)` + `max([d.datenum])`, `OVERRIDE_RUN`, hard-coded
      `run_009`, upward folder searches) → `cfg = newcohort_cfg(); runDir = cfg.runDir; csvPath = cfg.csvPath;`
      (`tools\posthoc\port_lib\newcohort_cfg.m`; it reads env `POSTHOC_RUNDIR`).
   b. the hard-coded 14-mouse previous-cohort table (any form: `buildNewCohortMap`, `buildNewCohortTable` with `add(...)`,
      `build_cohort_map_local` + `setPair`, `build_new_cohort_map`, ...) → build the SAME output format the script uses,
      from `newcohort_cohort_map()` (table Cage "9669"/"9670", Color "black"/"green1"/"green2"/"white", Sex "F"/"M",
      GroupType "Active"/"Passive", PairID). If the script codes groups as 'A'/'P' or pairs as numbers, derive them.
   c. colour lists black/red/orange/white → add "green1","green2" (`cfg.colors`); a colour regex such as `([a-z]+)` that
      would cut "green1" to "green" → `([a-z]+\d*)` or equivalent. green1 and green2 MUST stay two mice.
   d. old exclusions (6872 black, 8606 forange, 7597 black pupil-only, 6099 white death rule, 5942/2705/8053/8055) →
      none for the new cohort, EXCEPT pupil-only: exclude `cfg.wholeEyeMice` (9669_black, 9670_black: eye damage, their
      Diameter_px is the whole eye, not the pupil) from every pupil analysis.
   e. output folders inside a CODE folder (Steps 08 / 09 / 10 write `output_full\`, `out_step9_auto\`, `out_step10\`
      next to their code) → `analysis\posthoc\20261201\<ID>\`; `SKIP_ENRICH_IF_CACHED` → false.
   f. only if a run fails for an environment reason (path, missing function from an old variant): the smallest fix.
   Keep everything else: day sets, transition days, bout gaps, statistics, Passive masking (Passive group lick values
   on days 6-10 = NaN; Passive RequirementLast days 6-10 = NaN), PR = RequirementLast, phases Pre 3-5, During 6-10,
   Post 11-13, Withdrawal 14-16, Re-exposure 17-18.
3. Run: `tools\.venv\Scripts\python.exe tools\posthoc\port_lib\run_port.py <ID> <function> <stepfolder> --run
   analysis\posthoc\20261201\work_run_031 [--extra-path <folder of a helper port>]` → log
   `analysis\posthoc\20261201\logs\<ID>.log`. work_run_031 = a COPY of the routine's Step 02 run_031 (days 1-18; 9670f
   green2 day 18 is missing there — the final run adds it; do not try to fix that). Outputs land under
   `work_run_031\figs\...` (each script in its own subfolder) or `analysis\posthoc\20261201\<ID>\`.
4. Check every output: exactly the 8 mice of `cohort_manifest.csv` — 9669_black, 9669_green1, 9669_green2, 9669_white,
   9670_black, 9670_green1, 9670_green2, 9670_white; Active = 9669_black, 9669_green2, 9670_green2, 9670_white;
   Passive = the other 4; no previous-cohort ids (0910 / 0911 / 6099 / 6100 / 6872 / 7597 / 8606 / ...); look at 1-2
   figures. Report numbers that disagree between sources; never silently pick one.
5. Write one line per script you ran (the final re-run on the day-18 Step 02 run will use it) to
   `tools\posthoc\port_lib\runs\<your agent id>.csv` with header `order,id,function,subfolder,extra_path,depends_on,minutes,status,outputs`.

## P09 — BINDING user rule, added 2026-12-01 (overrides "as in the original" above)

Passive group, days 6-10 (Yoked) = replay of the partner's deliveries through an INTRAORAL spout: the Lick_TTL signal of
those sessions is NOT licking (user 2026-11-18 "we do not count passive lick during 'during'", 2026-11-19 "no way
licking possible", 2026-11-27). So in EVERY port, every lick-derived value of a Passive mouse on days 6-10 is NaN /
left out — lick counts, rates, durations, IEI / ILI, bouts, lick-onset- or lick-locked pupil, lick microstructure,
survival / pause measures, trial lick trajectories, lick features of EFA / decoders — EVEN WHERE THE ORIGINAL SCRIPT KEPT
THEM (the previous cohort's dashboard_dec2 and Step 08 kept them; modules_5_to_11 missed lick_freq_per_10s,
bout_freq_per_10s, bout_freq_per_min, bout_totalDur_s). Rewards / deliveries of those sessions stay (they are yoked).
PR (RequirementLast) of Passive days 6-10 = NaN (as before). Mark each place `PORT 2026-12-01: P09 mask`.
The dashboard_dec2 port now masks every lick_* / bout_* column of D (and S) for Passive days 6-10 BEFORE S_D_cache.mat
is saved, so scripts that read S_D_cache.mat get masked values; scripts that compute lick measures from the raw
Lick_TTL themselves must mask (or leave out those 20 sessions) themselves.

## The new cohort (facts)

- 8 mice, 2 cages: 9669m (males), 9670f (females). Pairs: 9669m black (Active) – white (Passive); 9669m green2
  (Active) – green1 (Passive); 9670f white (Active) – black (Passive); 9670f green2 (Active) – green1 (Passive).
- Days 1-2 FR training; 3-5 PR natural reward (Baseline); 6-10 Yoked: Active self-administers morphine, the Passive
  partner receives a replay of the Active mouse's deliveries through an INTRAORAL spout, so Passive "licks" on days
  6-10 are not licks (NaN, as before); 11-13 Equal Access (both self-administer morphine; day 13 = 20 min); 14-16
  Withdrawal (natural reward); 17-18 Re-exposure (morphine). 'Passive' after day 10 is only the group name.
- 2 whole-eye mice (9669_black, 9670_black): pupil columns are the eye opening → never in pupil analyses.
