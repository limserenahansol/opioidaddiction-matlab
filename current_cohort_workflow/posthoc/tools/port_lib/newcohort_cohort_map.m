function cohort = newcohort_cohort_map(manifestPath)
%NEWCOHORT_COHORT_MAP  The new cohort's mouse table in the layout of the old buildNewCohortMap() (2026-12-01, Claude):
%  Cage (string, e.g. "9669"), Color (string, e.g. "green1"), Sex ("F"/"M"), GroupType ("Active"/"Passive"),
%  PairID (string). Source: <project>\cohort_manifest.csv (groups from the user 2026-11-18, pairs 2026-11-16, the
%  9669m pairs changed on day 6, 2026-11-19).
if nargin < 1
    here = fileparts(mfilename('fullpath'));
    manifestPath = fullfile(fileparts(fileparts(fileparts(here))), 'cohort_manifest.csv');
end
opts = detectImportOptions(manifestPath, 'TextType', 'string', 'Delimiter', ',');
opts = setvartype(opts, 'string');
M = readtable(manifestPath, opts);
key = strtrim(M.mouse_key);
cage = extractBefore(key, "_");
color = lower(strtrim(M.mouse));
sex = upper(strtrim(M.sex));
grp = strtrim(M.group);
assert(all(ismember(grp, ["Active","Passive"])), 'newcohort_cohort_map: group must be Active/Passive');
cohort = table(cage, color, sex, grp, strtrim(M.pair_id), ...
    'VariableNames', {'Cage','Color','Sex','GroupType','PairID'});
end
