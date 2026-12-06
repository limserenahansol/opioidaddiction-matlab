# Post-hoc Python port rules (new cohort 9669m / 9670f) — 2026-12-01

Same goal and the same "Never" list as `tools\posthoc\port_lib\PORT_RULES.md` (read its "Never" and "The new cohort"
sections). This file is for the PREVIOUS cohort's Python analyses in the portable package
PP = `<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\opioid_posthoc_portable` (runner `run_python_posthoc.py`, blocks A-D).

## How

1. Copy (never edit) the scripts a block needs into `<PROJECT_ROOT>\tools\posthoc\port_py\<block>\`,
   keeping the relative layout the imports need (e.g. `drug_filter_model\story_model.py`, `feedback_20261111\...`).
   Each copied .py gets a stamp line at the top (after any shebang / encoding line):
   `# PORT_SOURCE: <path relative to PP> sha256=<sha256 of the original bytes> (copied 2026-12-01; the original is unchanged)`.
   Mark every change `# PORT 2026-12-01: <what / why>`.
2. Change ONLY: data paths (`<DRIVE_K>:\...`, `run009` / `run_009` names, `DATA_PATH`, the shipped `data_extract\run009_events.pkl`),
   output folders (→ `<PROJECT_ROOT>\analysis\posthoc\20261201\<ID>\`), the previous cohort's mouse lists
   (14-mouse group dicts, example mice such as `0910_black`, 6099_white rules), grouping by `isPassive` / "ever passive"
   (→ the group from `<PROJECT_ROOT>\cohort_manifest.csv`, column `group`; keys like `9669_green1`),
   split-half / fold logic that assumes 14 mice (7 + 7 → 4 + 4 balanced by group where the script splits by group),
   and anything that would merge green1 / green2. Keep every model choice: 30-s pause rule (PAUSE_S=30), reward rate
   tau 60 s, 8 log raised-cosine bumps 1 s - 15 min, ridge lambda 10 for anything shown, leave-one-mouse-out, the day
   types (water / natural reward days 4-5 + 14-16; morphine days 11-13 + 17-18; Passive Yoked days 6-10 out), the
   statistics.
3. Input data: the post-hoc work copy of the Step 02 run,
   `<PROJECT_ROOT>\analysis\posthoc\20261201\work_run_031\ALL_mice_longitudinal.csv` (2.3 GB; the same
   frame-sampled table type as the old run_009: Lick_TTL / Injector_TTL, CamTime_rel_s, RequirementLast, isPassive,
   day_index, mouse_key, session_idx). Read it once (usecols) and cache what the scripts need under
   `analysis\posthoc\20261201\<ID>\data\`. Note: in this cohort `isPassive` marks the Passive group's replay sessions;
   use the manifest for the group.
4. Python: `<PROJECT_ROOT>\tools\.venv_pkg313\Scripts\python.exe -X utf8` (numpy, pandas, scipy, sklearn,
   matplotlib). Logs: `analysis\posthoc\20261201\logs\<ID>.log`.
5. Check outputs: the 8 new mice with the right groups (Active = 9669_black, 9669_green2, 9670_green2, 9670_white),
   no previous-cohort ids. Report numbers next to the previous cohort's (README key results) where the script prints them.
   Report disagreements; never silently pick one.
6. Write one line per script you ran to `<PROJECT_ROOT>\tools\posthoc\port_lib\runs\<agent id>.csv`
   (header `order,id,function,subfolder,extra_path,depends_on,minutes,status,outputs`; `function` = the script).
