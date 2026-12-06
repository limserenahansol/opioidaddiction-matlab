function [S, D] = newcohort_mask_SD(S, D)
%NEWCOHORT_MASK_SD  The user's binding masks on the session (S) and day (D) tables of the old pipeline (2026-12-01).
%   P09 (user 2026-11-18 / 11-19 / 11-27): the Passive group's days 6-10 are replays through an intraoral spout, so
%       their Lick_TTL is not licking -> every lick_* / bout_* column (and licks / n_licks) = NaN for those rows.
%       Rewards / deliveries and the other columns stay; RequirementLast of those rows is set NaN by the scripts.
%   Whole eye (user 2026-11-17/18): 9669_black and 9670_black have eye damage; their pupil columns are the eye
%       opening, so every pupil_* column = NaN for them.
%   Group = cohort_manifest.csv (newcohort_cohort_map), never 'ever passive'.
cfg = newcohort_cfg();
coh = cfg.cohort;
ckey = lower(coh.Cage + "_" + coh.Color);
pkeys = ckey(coh.GroupType == "Passive");
we = lower(cfg.wholeEyeMice);
for k = 1:2
    if k == 1, X = S; else, X = D; end
    v = X.Properties.VariableNames;
    if ~all(ismember({'mouse_key', 'day_index'}, v)), continue; end
    key = lower(regexprep(strtrim(string(X.mouse_key)), '[\s\-]+', '_'));
    d = double(X.day_index);
    m = ismember(key, pkeys) & d >= 6 & d <= 10;
    lc = v(startsWith(v, {'lick_', 'bout_'}) | ismember(v, {'licks', 'n_licks', 'nLicks'}));
    for c = lc
        if isnumeric(X.(c{1})) || islogical(X.(c{1})), X.(c{1}) = double(X.(c{1})); X.(c{1})(m) = NaN; end
    end
    pc = v(startsWith(v, 'pupil_'));
    w = ismember(key, we);
    for c = pc
        if isnumeric(X.(c{1})), X.(c{1})(w) = NaN; end
    end
    lbl = ["S", "D"];
    fprintf('newcohort_mask_SD (%s): P09 lick mask %d rows x %d cols; whole-eye pupil mask %d rows x %d cols\n', ...
        lbl(k), nnz(m), numel(lc), nnz(w), numel(pc));
    if k == 1, S = X; else, D = X; end
end
end
