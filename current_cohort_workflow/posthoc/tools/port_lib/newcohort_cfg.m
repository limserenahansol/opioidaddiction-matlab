function cfg = newcohort_cfg()
%NEWCOHORT_CFG  New-cohort settings for the post-hoc PORT copies of the previous MATLAB pipeline (2026-12-01, Claude).
%
%  The port copies (made only with tools\posthoc\posthoc_guard.py port-copy, first line = PORT_SOURCE stamp) call this
%  instead of their hard-coded parts: the <DRIVE_K>:\addiction_concate_Dec_2025 root + "newest run_* by date", the
%  14-mouse 0910/0911/6099/6100 table, the colour list black/red/orange/white and the old pupil-only exclusion.
%  Nothing in the original code (repo R, archive A, PP, BT) is changed.
%
%  Run folder: environment variable POSTHOC_RUNDIR, set by the post-hoc runner. It is the post-hoc WORK folder of the
%  day-18 routine's Step 02 run (a hard link of its ALL_mice_longitudinal.csv), so every figure / table the old
%  scripts write under runDir lands in analysis\posthoc\..., never in step02_base.
%
%  cfg fields
%    project       project root (two folders above this file)
%    runDir        POSTHOC_RUNDIR
%    csvPath       runDir\ALL_mice_longitudinal.csv
%    cohort        table Cage, Color, Sex, GroupType, PairID (from cohort_manifest.csv; same columns as the old
%                  buildNewCohortMap)
%    colors        colour tokens the old parsers look for (+ green1, green2)
%    wholeEyeMice  mice whose Diameter_px is the whole eye (eye damage), never the pupil -> left out of pupil analyses
%                  (user 2026-11-17/18; pupil_tst_teach\wholeeye_mice.csv)
here = fileparts(mfilename('fullpath'));            % <project>\tools\posthoc\port_lib
proj = fileparts(fileparts(fileparts(here)));       % <project>
cfg.project = proj;
rd = getenv('POSTHOC_RUNDIR');
assert(~isempty(rd) && isfolder(rd), 'newcohort_cfg: POSTHOC_RUNDIR is not set or not a folder: "%s"', rd);
cfg.runDir = rd;
cfg.csvPath = fullfile(rd, 'ALL_mice_longitudinal.csv');
assert(isfile(cfg.csvPath), 'newcohort_cfg: missing %s', cfg.csvPath);
cfg.colors = ["black","red","orange","white","green1","green2"];
cfg.wholeEyeMice = ["9669_black","9670_black"];
cfg.cohort = newcohort_cohort_map(fullfile(proj, 'cohort_manifest.csv'));
end
