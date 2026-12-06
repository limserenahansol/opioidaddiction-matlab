% PORT_SOURCE: run_lick_mega_pipeline_new.m sha256=cc987b825c004a58720eba78896e7cca1d07bea9ec8684a819654c705264b776 from R:step04_lick\run_lick_mega_pipeline_new.m (copied 2026-12-01 by tools\posthoc\posthoc_guard.py; the original is unchanged)
% PORT NOTES (2026-12-01, Claude; the original is unchanged - every change is marked 'PORT 2026-12-01'):
%   - data: cfg = newcohort_cfg() (tools\posthoc\port_lib) -> runDir = POSTHOC_RUNDIR, csvPath = its ALL_mice_longitudinal.csv; outputs stay runDir\figs\lick_MEGA (= the post-hoc work copy)
%   - cohort table: newcohort_cohort_map() from cohort_manifest.csv in this script's format (CanonKey '#### color', Sex f/m, Group Active/Passive, PairID 1-4 = the manifest pair_id in order of first appearance)
%   - colour parser (canonical_mouse_key): + green1, green2
%   - kept as in the original: 6872 black / 8606 forange exclusion (matches no new mouse); requirement / reward columns picked by the same candidate names (none exists in the new CSV, as for the previous cohort -> requirement NaN, time_to_reward = last lick of the trial); Period bins 3-5 / 6-10 / 11-13 / 14-16 / 17-18; unreliableDays [4 6 11 14 17]; all statistics
%   - known, NOT fixed (code bug, not environment): do_rhythm_block calls attach_mouselevel_metadata_to_keys with 4 inputs -> 'Too many input arguments' after per_session/per_trial CSVs, A_core, B_micro and spectra; the previous cohort's run_009 figs\lick_MEGA has exactly these outputs (no C-F / U / REQ / GLM files)
%   - P09 mask (binding user rule, PORT_RULES.md P09; the original kept these values): Passive group days 6-10 = intraoral replay, their Lick_TTL is not licking -> per-session lick columns NaN (session rows kept), per-trial rows left out (a trial row exists only because of a lick signal), no lick spectrum for those sessions, bout-raster examples skip the NaN sessions; Active rows unchanged
function run_lick_mega_pipeline_new()
% LICKING MEGA-PIPELINE (all-in-one; toolbox-free fallbacks)
% -------------------------------------------------------------------------
% Updated for NEW COHORT + NEW TIMELINE BINS (Pre/During/Post/Withdrawal/Reexp)
%
% New cohort convention:
%   mouse_key contains cage (4 digits) + color (mouse ID), e.g. "6100 red"
%   Group: a=Active, p=Passive; Sex: f/m; PairID defined below.
%
% Timeline:
%   D1-2   habituation (ignored by bins; still allowed in raw table)
%   Pre        D3-5     (water PR)
%   During     D6-10    (passive training morphine; active has PR, passive may not)
%   Post       D11-13   (all mice morphine PR)
%   Withdrawal D14-16   (water PR)
%   Reexposure D17-18   (morphine PR)
%
% Optional exclusion of "less reliable switch days":
%   default unreliableDays = [4 6 11 14 17]
%   (edit below if you want different)
%
% All outputs -> ...\run_XXX\figs\lick_MEGA\*
% -------------------------------------------------------------------------

%% --------------------------- switches -----------------------------------
opts.A_core            = true;
opts.B_micro           = true;
opts.C_rhythm          = true;
opts.D_psth            = true;
opts.E_learning        = true;
opts.F_predict         = true;
opts.UNSUP_engineer    = true;
opts.UNSUP_reduce      = true;
opts.UNSUP_cluster     = true;
opts.UNSUP_consensus   = true;
opts.SEQ_models        = true;   % (placeholder; not expanded here)
opts.REQ_align         = true;   % 4A–B
opts.MIXED_models      = true;   % GLM approximations

% thresholds & params
PLOT_MAX_MOUSE_EXAMPLES = 12;
BIN_50MS = 0.05;
BOUT_WITHIN_IEI = 0.25;
BOUT_GAP_IEI    = 0.5;
RHYTHM_BAND     = [3 12];
PEAK_SEARCH     = [6 10];
PHASE_BAND      = [5 9];
HAZARD_BINS     = 40;
DTW_MAXLEN      = 200;
CONSENSUS_BOOT  = 100;
K_CLUSTERS      = 3:6;
RANDSEED        = 1;

% Timeline bin settings
unreliableDays = [4 6 11 14 17];   % EDIT HERE if you don't want e.g. day17 excluded
USE_CLEAN_BINS_FOR_PLOTS = false;  % set true if you want all plots to use PeriodClean

%% --------------------- cohort definition (NEW) --------------------------
% Canonical key: "#### color" where color in {red, orange, black, white}
% Pair mapping per your description:
%   Pair1: 6100 black (A) vs 6100 orange, red (P)
%   Pair2: 0911 red (A) vs 0911 orange (P)
%   Pair3: 0911 white (A) vs 0911 black (P)
%   Pair4: 0910 black (A) vs 0910 orange, red (P)
%   Pair5: 6099 orange (A) vs 6099 red (P)
%   Pair6: 6099 black (A) vs 6099 white (P)  (white died after D13; handled automatically)

cohort = build_new_cohort_table();  % table with CanonKey, Cage, Color, Sex, Group, PairID
cohortMap = containers.Map(string(cohort.CanonKey), num2cell(1:height(cohort)));

%% --------------------- locate latest run + read -------------------------
cfg = newcohort_cfg();     % PORT 2026-12-01: run folder = POSTHOC_RUNDIR (post-hoc work copy), not <DRIVE_K>:\ + upward search + newest run_* by date
runDir   = cfg.runDir;
csvPath  = cfg.csvPath;
fprintf('PORT 2026-12-01: running %s\n', mfilename('fullpath'));
assert(exist(csvPath,'file')>0,'Missing %s',csvPath);
fprintf('Reading: %s\n', csvPath);

T = readtable(csvPath,'VariableNamingRule','preserve');

%% --------------------- exclusions & basics ------------------------------
% hard exclusions (kept; harmless if not present)
T = ensureString(T,'mouse_key');
mk = string(T.mouse_key);
mk_norm = lower(regexprep(strtrim(mk),'[_\-]+',' '));
drop = (contains(mk_norm,"6872") & contains(mk_norm,"black")) | ...
       (contains(mk_norm,"8606") & contains(mk_norm,"forange"));
if any(drop)
    fprintf('Excluding %d rows (hard mice list)\n', nnz(drop));
    T(drop,:) = [];
end

% required columns
reqCols = {'day_index','session_idx','Lick_TTL'};
for c = 1:numel(reqCols)
    assert(ismember(reqCols{c},T.Properties.VariableNames), 'Missing %s', reqCols{c});
end
if ~isnumeric(T.day_index),   T.day_index   = double(T.day_index);   end
if ~isnumeric(T.session_idx), T.session_idx = double(T.session_idx); end
T.Lick_TTL(isnan(T.Lick_TTL)) = 0; 
T.Lick_TTL = T.Lick_TTL>0.5;

% timebase
tb = pickTimebase(T);
assert(any(isfinite(tb)),'No usable timebase column found.');

% output dir
outDir = fullfile(runDir,'figs','lick_MEGA'); 
if ~exist(outDir,'dir'), mkdir(outDir); end

% requirement & reward columns if exist
reqCol    = pickRequirement(T);
rewardCol = pickRewardTTL(T);

%% --------------------- attach cohort metadata (NEW) ---------------------
% Adds per-row: CanonKey, Cage, Color, Sex, Group, PairID
[T, cohortAssignSummary] = attach_cohort_metadata(T, cohort, cohortMap);
writetable(cohortAssignSummary, fullfile(outDir,'cohort_assignment_summary.csv'));

%% ---------------- per-session & per-trial base tables -------------------
sessKeys = unique(T(:,{'mouse_key','day_index','session_idx'}),'rows','stable');

% per-session microstructure/rhythm/bout
Sess = sessKeys;
[Sess.lick_count,Sess.session_min,Sess.licks_per_min, ...
 Sess.iei_median,Sess.iei_mean,Sess.iei_cv,Sess.iei_lv, ...
 Sess.cv2_median, Sess.iei_q10, Sess.iei_q90, Sess.iei_entropy, ...
 Sess.rhythm_index,Sess.burst_fraction,Sess.bout_count,Sess.bouts_per_min, ...
 Sess.mean_licks_per_bout,Sess.within_bout_iei,Sess.between_bout_gap, ...
 Sess.duty_cycle, Sess.fano_5s, Sess.allan_slope] = deal(nan(height(Sess),1));

rng(RANDSEED);
for i=1:height(Sess)
    r = (string(T.mouse_key)==string(Sess.mouse_key(i))) & ...
        (T.day_index==Sess.day_index(i)) & (T.session_idx==Sess.session_idx(i));
    if ~any(r), continue; end
    t = double(tb(r)); l = logical(T.Lick_TTL(r));
    F = compute_session_features_full(t, l, BOUT_WITHIN_IEI, BOUT_GAP_IEI);
    Sess.lick_count(i)           = F.lick_count;
    Sess.session_min(i)          = F.session_min;
    Sess.licks_per_min(i)        = F.licks_per_min;
    Sess.iei_median(i)           = F.iei_median;
    Sess.iei_mean(i)             = F.iei_mean;
    Sess.iei_cv(i)               = F.iei_cv;
    Sess.iei_lv(i)               = F.iei_lv;
    Sess.cv2_median(i)           = F.cv2_median;
    Sess.iei_q10(i)              = F.iei_q10;
    Sess.iei_q90(i)              = F.iei_q90;
    Sess.iei_entropy(i)          = F.iei_entropy;
    Sess.rhythm_index(i)         = F.rhythm_index;
    Sess.burst_fraction(i)       = F.burst_fraction;
    Sess.bout_count(i)           = F.bout_count;
    Sess.bouts_per_min(i)        = F.bouts_per_min;
    Sess.mean_licks_per_bout(i)  = F.mean_licks_per_bout;
    Sess.within_bout_iei(i)      = F.within_bout_iei;
    Sess.between_bout_gap(i)     = F.between_bout_gap;
    Sess.duty_cycle(i)           = F.duty_cycle;
    Sess.fano_5s(i)              = F.fano_5s;
    Sess.allan_slope(i)          = F.allan_slope;
end

% attach cohort group/pair/sex to Sess using mouse_key parsing
Sess = attach_mouselevel_metadata_to_keys(Sess, cohort, cohortMap);

% timeline labels
Sess.Period      = categorical(period_label_vec(Sess.day_index, false, unreliableDays), ...
                               ["Pre","During","Post","Withdrawal","Reexposure","<undef>"]);
Sess.PeriodClean = categorical(period_label_vec(Sess.day_index, true,  unreliableDays), ...
                               ["Pre","During","Post","Withdrawal","Reexposure","<excluded>","<undef>"]);

% PORT 2026-12-01: P09 mask - Passive group days 6-10 = intraoral replay (Lick_TTL is not licking): every lick-derived
% session feature = NaN (the session rows, keys and session_min stay)
p09 = (string(Sess.Group)=="Passive") & Sess.day_index>=6 & Sess.day_index<=10;
p09cols = {'lick_count','licks_per_min','iei_median','iei_mean','iei_cv','iei_lv','cv2_median','iei_q10','iei_q90', ...
    'iei_entropy','rhythm_index','burst_fraction','bout_count','bouts_per_min','mean_licks_per_bout','within_bout_iei', ...
    'between_bout_gap','duty_cycle','fano_5s','allan_slope'};
for c = p09cols, Sess.(c{1})(p09) = NaN; end
fprintf('PORT 2026-12-01: P09 mask - %d Passive day 6-10 session(s): %d lick columns set NaN\n', nnz(p09), numel(p09cols));
writetable(Sess, fullfile(outDir,'per_session_features.csv'));

% per-trial table (needs Trial)
TT = table();
if ismember('Trial', T.Properties.VariableNames)
    TT = per_trial_feature_table(T, tb, reqCol, rewardCol, BOUT_WITHIN_IEI, BOUT_GAP_IEI);
    TT = attach_mouselevel_metadata_to_keys(TT, cohort, cohortMap);
    % PORT 2026-12-01: P09 mask - Passive group days 6-10 (intraoral replay): a trial row exists only because of a lick
    % signal and every column is lick-derived -> these rows are left out of the per-trial table and of everything after it
    p09t = (string(TT.Group)=="Passive") & TT.day_index>=6 & TT.day_index<=10;
    fprintf('PORT 2026-12-01: P09 mask - %d Passive day 6-10 trial row(s) left out of the per-trial table\n', nnz(p09t));
    TT(p09t,:) = [];
    TT.Period      = categorical(period_label_vec(TT.day_index, false, unreliableDays), ...
                                 ["Pre","During","Post","Withdrawal","Reexposure","<undef>"]);
    TT.PeriodClean = categorical(period_label_vec(TT.day_index, true,  unreliableDays), ...
                                 ["Pre","During","Post","Withdrawal","Reexposure","<excluded>","<undef>"]);
    writetable(TT, fullfile(outDir,'per_trial_features.csv'));
end

%% choose which bin column to use for plots
if USE_CLEAN_BINS_FOR_PLOTS
    binColSess = 'PeriodClean';
    binColTT   = 'PeriodClean';
else
    binColSess = 'Period';
    binColTT   = 'Period';
end

%% ==================== 2) SUPERVISED SUMMARIES ==========================
if opts.A_core
    do_core_rates_and_survival(TT, Sess, outDir, RHYTHM_BAND, PLOT_MAX_MOUSE_EXAMPLES, binColSess, binColTT);
end
if opts.B_micro
    do_microstructure_block(Sess, TT, outDir, BOUT_WITHIN_IEI, BOUT_GAP_IEI, PLOT_MAX_MOUSE_EXAMPLES, binColSess);
end
if opts.C_rhythm
    do_rhythm_block(T, tb, Sess, TT, outDir, BIN_50MS, RHYTHM_BAND, PEAK_SEARCH, PHASE_BAND, rewardCol, binColSess);
end
if opts.D_psth
    do_psth_block(T, tb, TT, outDir, BIN_50MS, rewardCol, HAZARD_BINS);
end
if opts.E_learning
    do_learning_block(TT, outDir);
end
if opts.F_predict
    do_prediction_block(Sess, TT, outDir, RANDSEED);
end

%% ==================== 3) UNSUPERVISED DISCOVERY ========================
if opts.UNSUP_engineer || opts.UNSUP_reduce || opts.UNSUP_cluster || opts.UNSUP_consensus
    U = engineer_unsup_features(Sess, TT, outDir, binColSess);
end
if opts.UNSUP_reduce
    Ured = reduce_unsup(U, outDir, RANDSEED);
end
if opts.UNSUP_cluster
    C = cluster_unsup(Ured, outDir, K_CLUSTERS, RANDSEED);
end
if opts.UNSUP_consensus
    consensus_clustering(Ured, outDir, min(K_CLUSTERS), max(K_CLUSTERS), CONSENSUS_BOOT, RANDSEED);
end

%% ==================== 4) TRIAL-STRUCTURE AWARE =========================
if opts.REQ_align
    req_align_and_hazard(TT, outDir);
end

%% ==================== 5) MULTILEVEL STATS (GLMM-ish) ===================
if opts.MIXED_models
    do_mixed_models_approx(TT, Sess, outDir);
end

fprintf('\nMEGA pipeline complete. Outputs in:\n  %s\n', outDir);
end

%% ========================= NEW COHORT HELPERS ===========================
function cohort = build_new_cohort_table()
    % CanonKey must be lowercase "#### color"
    rows = {
        "6100 red",    "6100","red",    "f","Passive", 1
        "6100 orange", "6100","orange", "f","Passive", 1
        "6100 black",  "6100","black",  "f","Active",  1

        "0911 red",    "0911","red",    "f","Active",  2
        "0911 orange", "0911","orange", "f","Passive", 2

        "0911 black",  "0911","black",  "f","Passive", 3
        "0911 white",  "0911","white",  "f","Active",  3

        "0910 red",    "0910","red",    "m","Passive", 4
        "0910 orange", "0910","orange", "m","Passive", 4
        "0910 black",  "0910","black",  "m","Active",  4

        "6099 red",    "6099","red",    "m","Passive", 5
        "6099 orange", "6099","orange", "m","Active",  5

        "6099 black",  "6099","black",  "m","Active",  6
        "6099 white",  "6099","white",  "m","Passive", 6
    };
    cohort = cell2table(rows, 'VariableNames', {'CanonKey','Cage','Color','Sex','Group','PairID'}); %#ok<NASGU> previous cohort, not used
    % PORT 2026-12-01: the new cohort's 8 mice from cohort_manifest.csv (newcohort_cohort_map) in this script's format:
    %   CanonKey "#### color", Sex f/m, Group Active/Passive, PairID = number of the manifest pair_id in order of first
    %   appearance (1 = 9669m_black-white, 2 = 9669m_green1-green2, 3 = 9670f_black-white, 4 = 9670f_green1-green2)
    M = newcohort_cohort_map();
    [pairNames, ~, pairNum] = unique(string(M.PairID), 'stable');
    cohort = table(string(M.Cage) + " " + string(M.Color), string(M.Cage), string(M.Color), string(M.Sex), ...
        string(M.GroupType), double(pairNum), 'VariableNames', {'CanonKey','Cage','Color','Sex','Group','PairID'});
    for iPort = 1:height(cohort)
        fprintf('PORT cohort: %-12s %-8s %s  PairID %d = %s\n', cohort.CanonKey(iPort), cohort.Group(iPort), ...
            lower(cohort.Sex(iPort)), cohort.PairID(iPort), pairNames(cohort.PairID(iPort)));
    end
    cohort.CanonKey = lower(string(cohort.CanonKey));
    cohort.Cage     = string(cohort.Cage);
    cohort.Color    = lower(string(cohort.Color));
    cohort.Sex      = lower(string(cohort.Sex));
    cohort.Group    = string(cohort.Group);
    cohort.PairID   = double(cohort.PairID);
end

function [T, summary] = attach_cohort_metadata(T, cohort, cohortMap)
    n = height(T);
    CanonKey = strings(n,1);
    Cage     = strings(n,1);
    Color    = strings(n,1);
    Sex      = strings(n,1);
    Group    = strings(n,1);
    PairID   = nan(n,1);

    for i=1:n
        mk = string(T.mouse_key(i));
        ck = canonical_mouse_key(mk);
        CanonKey(i) = ck;
        if ck~="" && isKey(cohortMap, ck)
            row = cohortMap(ck);
            Cage(i)  = cohort.Cage(row);
            Color(i) = cohort.Color(row);
            Sex(i)   = cohort.Sex(row);
            Group(i) = cohort.Group(row);
            PairID(i)= cohort.PairID(row);
        else
            Cage(i)  = "";
            Color(i) = "";
            Sex(i)   = "";
            Group(i) = "";
            PairID(i)= NaN;
        end
    end

    T.CanonKey = CanonKey;
    T.Cage     = Cage;
    T.Color    = Color;
    T.Sex      = Sex;
    % Group categorical with known levels; unknown -> "<unknown>"
    g = Group; g(g=="") = "<unknown>";
    T.Group    = categorical(g, ["Active","Passive","<unknown>"]);
    T.PairID   = PairID;

    % summary table
    mice = unique(T(:,{'mouse_key','CanonKey','Group','Sex','PairID'}),'rows','stable');
    assigned = mice.CanonKey ~= "";
    summary = table();
    summary.n_unique_mouse_key = height(mice);
    summary.n_assigned         = nnz(assigned);
    summary.n_unassigned       = nnz(~assigned);
    summary.unassigned_list    = join(string(mice.mouse_key(~assigned)), "; ");
end

function K = canonical_mouse_key(mouse_key)
    % Robustly parse "#### color" from mouse_key strings like:
    %   "6100_red_f_s", "6100 red", "0910 orange m_p", etc.
    s = lower(string(mouse_key));
    s = regexprep(s, '[_\-]+', ' ');
    s = regexprep(s, '\s+', ' ');
    s = strtrim(s);

    cage = regexp(s, '\d{4}', 'match', 'once');
    if isempty(cage), K=""; return; end

    colors = ["red","orange","black","white","green1","green2"];   % PORT 2026-12-01: + green1, green2 (the word-boundary match keeps them two mice)
    col = "";
    for c = colors
        if ~isempty(regexp(s, ['\<' char(c) '\>'], 'once'))
            col = c; break;
        end
    end
    if col==""
        % sometimes color glued (rare); fall back to contains
        for c = colors
            if contains(s, c)
                col = c; break;
            end
        end
    end
    if col==""
        K = "";
    else
        K = lower(string(cage) + " " + string(col));
    end
end

function Tkeys = attach_mouselevel_metadata_to_keys(Tkeys, cohort, cohortMap)
    % Adds: CanonKey, Cage, Color, Sex, Group, PairID to any table with mouse_key
    Tkeys = ensureString(Tkeys,'mouse_key');
    n = height(Tkeys);
    CanonKey = strings(n,1);
    Cage     = strings(n,1);
    Color    = strings(n,1);
    Sex      = strings(n,1);
    Group    = strings(n,1);
    PairID   = nan(n,1);

    for i=1:n
        ck = canonical_mouse_key(Tkeys.mouse_key(i));
        CanonKey(i) = ck;
        if ck~="" && isKey(cohortMap, ck)
            row = cohortMap(ck);
            Cage(i)  = cohort.Cage(row);
            Color(i) = cohort.Color(row);
            Sex(i)   = cohort.Sex(row);
            Group(i) = cohort.Group(row);
            PairID(i)= cohort.PairID(row);
        else
            Cage(i)  = "";
            Color(i) = "";
            Sex(i)   = "";
            Group(i) = "<unknown>";
            PairID(i)= NaN;
        end
    end

    Tkeys.CanonKey = CanonKey;
    Tkeys.Cage     = Cage;
    Tkeys.Color    = Color;
    Tkeys.Sex      = Sex;
    Tkeys.Group    = categorical(Group, ["Active","Passive","<unknown>"]);
    Tkeys.PairID   = PairID;
end

function labs = period_label_vec(d, useClean, unreliableDays)
    % Map day -> phase label. If useClean, mark unreliableDays as "<excluded>".
    labs = repmat("<undef>", numel(d), 1);

    labs(d>=3  & d<=5 ) = "Pre";
    labs(d>=6  & d<=10) = "During";
    labs(d>=11 & d<=13) = "Post";
    labs(d>=14 & d<=16) = "Withdrawal";
    labs(d>=17 & d<=18) = "Reexposure";

    if useClean
        bad = ismember(d, unreliableDays);
        labs(bad & labs~="<undef>") = "<excluded>";
    end
end

%% ========================= CORE HELPERS =================================
function T2 = ensureString(T2,nm)
    if ~ismember(nm,T2.Properties.VariableNames)
        T2.(nm) = repmat("",height(T2),1);
        return;
    end
    if ~isstring(T2.(nm)), T2.(nm) = string(T2.(nm)); end
end

function tb = pickTimebase(T)
    cands = {'CamTime_rel_s','PupilTimestamp_s','CamTime_s','PlotTime_s_30fps','Frame'};
    tb = nan(height(T),1);
    for i=1:numel(cands)
        if ismember(cands{i}, T.Properties.VariableNames)
            v = double(T.(cands{i}));
            if any(isfinite(v))
                tb = v;
                if strcmpi(cands{i},'Frame'), tb = v/30; end
                return
            end
        end
    end
end

function col = pickRequirement(T)
    cands = {'Requirement','req','FR','ReqLicks','n_required','required_licks'};
    col = '';
    for i=1:numel(cands)
        if ismember(cands{i},T.Properties.VariableNames), col=cands{i}; return; end
    end
end

function col = pickRewardTTL(T)
    cands = {'Reward_TTL','Water_TTL','Reward','reward','water','Water'};
    col = '';
    for i=1:numel(cands)
        if ismember(cands{i},T.Properties.VariableNames), col=cands{i}; return; end
    end
end

function [on,off] = ttl_edges(t,ttl)
    d = diff([false; ttl(:); false]);
    on  = t(d(1:end-1)==1);
    off = t(d(2:end)==-1);
end

%% =================== SESSION FEATURE ENGINE ============================
function F = compute_session_features_full(t, l, thrWithin, thrGap)
    t=t(:); l=l(:)>0; good = isfinite(t) & ~isnan(l); t=t(good); l=l(good);
    F = emptyF(); if numel(t)<2, return; end
    [on,~] = ttl_edges(t,l); if isempty(on), return; end
    F.lick_count = numel(on);
    dur = (max(t)-min(t)); F.session_min = dur/60; F.licks_per_min = F.lick_count/max(F.session_min,eps);

    if numel(on)>=2
        iei = diff(on);
        F.iei_median = median(iei); F.iei_mean = mean(iei);
        F.iei_cv = std(iei)/max(mean(iei),eps);
        if numel(iei)>=2
            F.iei_lv = mean( (3*(iei(1:end-1)-iei(2:end)).^2) ./ (iei(1:end-1)+iei(2:end)).^2 );
            cv2 = 2*abs(diff(iei))./(iei(1:end-1)+iei(2:end)); F.cv2_median = median(cv2);
        else
            F.iei_lv = NaN; F.cv2_median = NaN;
        end
        F.iei_q10 = quantile(iei,0.10); F.iei_q90 = quantile(iei,0.90);
        edges = 0:0.02:max(0.6,max(iei)+0.04);
        h = histcounts(iei,edges,'Normalization','probability'); p=h(h>0); F.iei_entropy = -sum(p.*log2(p));
        F.rhythm_index = nnz(iei>=0.11 & iei<=0.18)/max(numel(iei),1);

        isShort = iei < thrWithin;
        gap = [inf; iei(:)];
        inBout=false; bc=0; lick_in_bout=0; wbIEI=[]; bbGap=[];
        k=2; c=0;
        while k<=numel(gap)
            if ~inBout && gap(k)<thrWithin
                inBout=true; bc=bc+1; c=1; wbIEI=[wbIEI; gap(k)];
            elseif inBout
                if gap(k)<thrWithin
                    c=c+1; wbIEI=[wbIEI; gap(k)];
                elseif gap(k)>=thrGap
                    inBout=false; bbGap=[bbGap; gap(k)];
                end
            end
            if ~inBout && c>0
                lick_in_bout=lick_in_bout+(c+1); c=0;
            end
            k=k+1;
        end
        F.bout_count = bc; F.bouts_per_min = bc/max(F.session_min,eps);
        F.burst_fraction = nnz(isShort)/max(numel(iei),1);
        F.mean_licks_per_bout = lick_in_bout/max(bc,1);
        F.within_bout_iei = median(wbIEI,'omitnan');
        F.between_bout_gap = median(bbGap,'omitnan');
        durBout = sum(wbIEI,'omitnan'); F.duty_cycle = durBout/max(dur,eps);

        bin = 5;
        edges = min(t):bin:max(t)+bin;
        cts = histcounts(on,edges);
        F.fano_5s = var(cts)/max(mean(cts),eps);

        wins = logspace(log10(0.5),log10(10),8);
        AF = nan(size(wins));
        for i=1:numel(wins)
            edges = min(t):wins(i):max(t)+wins(i);
            cts = histcounts(on,edges);
            m = mean(cts); AF(i) = mean((cts(1:end-1)-cts(2:end)).^2)/(2*max(m,eps));
        end
        pfit = polyfit(log10(wins(~isnan(AF))), log10(AF(~isnan(AF))), 1);
        F.allan_slope = pfit(1);
    end
end

function F = emptyF()
    F = struct('lick_count',0,'session_min',NaN,'licks_per_min',0,'iei_median',NaN,'iei_mean',NaN,'iei_cv',NaN, ...
               'iei_lv',NaN,'cv2_median',NaN,'iei_q10',NaN,'iei_q90',NaN,'iei_entropy',NaN, ...
               'rhythm_index',NaN,'burst_fraction',NaN,'bout_count',0,'bouts_per_min',0, ...
               'mean_licks_per_bout',NaN,'within_bout_iei',NaN,'between_bout_gap',NaN, ...
               'duty_cycle',NaN,'fano_5s',NaN,'allan_slope',NaN);
end

%% =================== TRIAL FEATURE TABLE ===============================
function TT = per_trial_feature_table(T, tb, reqCol, rewardCol, thrWithin, thrGap)
    g = unique(T(:,{'mouse_key','day_index','session_idx'}),'rows','stable');
    rows = {};
    for i=1:height(g)
        mk=string(g.mouse_key(i)); di=double(g.day_index(i)); ss=double(g.session_idx(i));
        r = (string(T.mouse_key)==mk) & (T.day_index==di) & (T.session_idx==ss);
        if ~any(r) || ~ismember('Trial',T.Properties.VariableNames), continue; end
        tr = double(T.Trial(r)); t = double(tb(r)); L = logical(T.Lick_TTL(r));
        req = []; if ~isempty(reqCol), req = double(T.(reqCol)(r)); end
        rew = []; if ~isempty(rewardCol), rew = double(T.(rewardCol)(r))>0; end
        trials = sort(unique(tr(isfinite(tr))));
        for k=1:numel(trials)
            m = tr==trials(k); tt = t(m); ll = L(m);
            if isempty(tt), continue; end
            [on,~] = ttl_edges(tt, ll);
            if isempty(on), continue; end
            triStart = min(tt);
            reqK = NaN; if ~isempty(req), reqK = median(req(m),'omitnan'); end
            if ~isempty(rew)
                rr = rew(m); [ron,~] = ttl_edges(tt, rr);
                if ~isempty(ron), rewardTime = ron(1); else, rewardTime = NaN; end
            else
                if isfinite(reqK) && reqK>=1 && numel(on)>=reqK
                    rewardTime = on(floor(reqK));
                else
                    rewardTime = on(end);
                end
            end
            time_to_reward = rewardTime - triStart;
            licks_before_reward = sum(on<=rewardTime);
            overshoot = licks_before_reward - max(reqK,0);
            iei = diff(on); medI = median(iei,'omitnan');
            [boutCount, inBoutFrac] = quick_bouts(iei, thrWithin, thrGap);
            rows(end+1,:) = {mk, di, ss, double(trials(k)), double(time_to_reward), ...
                double(licks_before_reward), double(overshoot), double(reqK), ...
                double(numel(on)), double(medI), double(boutCount), double(inBoutFrac)}; %#ok<AGROW>
        end
    end
    if isempty(rows), TT=table(); return; end
    TT = cell2table(rows,'VariableNames',{'mouse_key','day_index','session_idx','Trial', ...
        'time_to_reward','licks_before_reward','overshoot','requirement','lick_count','iei_median','bout_count','inBout_fraction'});
    TT.lick_rate = TT.lick_count ./ max(TT.time_to_reward, eps);
    TT.efficiency = TT.licks_before_reward ./ max(TT.requirement,1);
end

function [bc, frac] = quick_bouts(iei, thrWithin, thrGap)
    if isempty(iei), bc=0; frac=0; return; end
    isShort = iei < thrWithin;
    gap = [inf; iei(:)];
    inBout=false; bc=0; shortN = nnz(isShort);
    for k=2:numel(gap)
        if ~inBout && gap(k)<thrWithin, inBout=true; bc=bc+1;
        elseif inBout && gap(k)>=thrGap, inBout=false; end
    end
    frac = shortN/max(numel(iei),1);
end

%% ===================== 2A CORE: rates & survival =======================
function do_core_rates_and_survival(TT, Sess, outDir, rband, MAXEX, binColSess, binColTT)
    plot_group_bin_violin(Sess, 'licks_per_min', 'Licks / min', outDir, 'A_core_violin_licks_per_min.png', binColSess);

    if ~isempty(TT)
        TT.licks_per_reward = TT.licks_before_reward ./ max(1,TT.requirement);
        TT.wasted_fraction  = max(TT.licks_before_reward - TT.requirement, 0) ./ max(TT.licks_before_reward,1);
        writetable(TT(:,{'mouse_key','day_index','session_idx','Trial','licks_per_reward','wasted_fraction','Group','PairID'}), ...
            fullfile(outDir,'A_core_licks_per_reward_and_wasted.csv'));

        plot_group_bin_violin(TT, 'licks_per_reward', 'Licks / reward', outDir, 'A_core_violin_licks_per_reward.png', binColTT);
        plot_group_bin_violin(TT, 'wasted_fraction',  'Wasted lick fraction', outDir, 'A_core_violin_wasted_fraction.png', binColTT);

        km_by_requirement(TT, outDir);
        plot_efficiency_vs_requirement(TT, outDir);
        spaghetti_per_mouse(Sess, 'licks_per_min', outDir, MAXEX, 'A_core_spaghetti_licks_per_min.png');
    end
end

function plot_group_bin_violin(Tin, col, ylab, outDir, fname, binCol)
    if ~ismember(binCol,Tin.Properties.VariableNames) || ~ismember('Group',Tin.Properties.VariableNames), return; end
    if ~ismember(col, Tin.Properties.VariableNames), return; end

    bins = categories(Tin.(binCol));
    bins(endsWith(bins,"<undef>")) = [];
    bins(endsWith(bins,"<excluded>")) = []; % don’t plot excluded as a bin by default
    G = {"Active","Passive"};

    fig = figure('Color','w','Position',[90 90 1040 420]); 
    tl=tiledlayout(1,numel(bins),'TileSpacing','compact','Padding','compact');

    for b=1:numel(bins)
        nexttile; hold on
        for g=1:numel(G)
            y = Tin.(col)(Tin.(binCol)==bins{b} & Tin.Group==categorical(G{g},["Active","Passive","<unknown>"]));
            y = y(isfinite(y));
            if isempty(y), continue; end
            [kde_x,kde_y] = kde1(y, 200);
            kde_y = kde_y / max(kde_y) * 0.35;
            if g==1
                patch([kde_x, fliplr(kde_x)],[kde_y, -fliplr(kde_y)],[0.8 0.85 1],'EdgeColor','none','FaceAlpha',0.6);
            else
                patch([kde_x, fliplr(kde_x)],[kde_y, -fliplr(kde_y)],[1 0.85 0.8],'EdgeColor','none','FaceAlpha',0.6);
            end
            plot(median(y), 0, 'kx', 'MarkerSize',8,'LineWidth',1.6);
        end
        ylabel(ylab); title(bins{b}); box on; grid on
    end
    title(tl, sprintf('%s by Group × Period', ylab));
    savepng_local(fig, fullfile(outDir,fname)); close(fig);
end

function km_by_requirement(TT, outDir)
    if ~ismember('time_to_reward',TT.Properties.VariableNames), return; end
    reqLevels = unique(TT.requirement(isfinite(TT.requirement))); reqLevels = reqLevels(:)';

    for r = reqLevels
        sub = TT(TT.requirement==r,:);
        if height(sub)<5, continue; end

        groups = {"Active","Passive"};
        fig = figure('Color','w','Position',[100 100 560 460]); hold on
        leg = {};
        for g=1:numel(groups)
            x = double(sub.time_to_reward(sub.Group==categorical(groups{g},["Active","Passive","<unknown>"])));
            x = x(isfinite(x) & x>0);
            if numel(x)<3, continue; end
            [t,S] = km_estimator(x); stairs(t,S,'LineWidth',1.8);
            leg{end+1} = sprintf('%s (n=%d)', groups{g}, numel(x)); %#ok<AGROW>
        end
        xlabel('Time to reward (s)'); ylabel('Survival S(t)'); title(sprintf('KM: Requirement = %g', r));
        legend(leg,'Location','southwest'); grid on; box on
        savepng_local(fig, fullfile(outDir, sprintf('A_core_KM_req_%g.png', r))); close(fig);

        A = double(sub.time_to_reward(sub.Group=="Active"));  A=A(isfinite(A)&A>0);
        P = double(sub.time_to_reward(sub.Group=="Passive")); P=P(isfinite(P)&P>0);
        if numel(A)>=3 && numel(P)>=3
            pLR = logrank_p(A,P);
            writetable(table(r, numel(A), numel(P), pLR, 'VariableNames',{'requirement','nActive','nPassive','p_logrank'}), ...
                fullfile(outDir, sprintf('A_core_logrank_req_%g.csv', r)));
        end
    end
end

function plot_efficiency_vs_requirement(TT, outDir)
    sub = TT(isfinite(TT.requirement) & isfinite(TT.licks_before_reward),:);
    if isempty(sub), return; end
    fig = figure('Color','w','Position',[100 100 600 460]); hold on
    gP = (sub.Group=="Passive");
    scatter(sub.requirement(~gP), sub.licks_before_reward(~gP), 12, 'filled','MarkerFaceAlpha',0.5);
    scatter(sub.requirement(gP),  sub.licks_before_reward(gP),  12, 'filled','MarkerFaceAlpha',0.5);
    plot([min(sub.requirement) max(sub.requirement)], [min(sub.requirement) max(sub.requirement)], 'k--');
    xlabel('Licks required'); ylabel('Licks produced before reward');
    title('Efficiency vs requirement'); grid on; box on; legend({'Active','Passive','perfect'},'Location','best');
    savepng_local(fig, fullfile(outDir,'A_core_efficiency_vs_requirement.png')); close(fig);
end

function spaghetti_per_mouse(Sess, metric, outDir, MAXEX, fname)
    ms = unique(Sess.mouse_key,'stable');
    ms = ms(1:min(MAXEX,numel(ms)));
    fig = figure('Color','w','Position',[80 80 900 420]); hold on
    for i=1:numel(ms)
        r = (string(Sess.mouse_key)==string(ms(i)));
        x = double(Sess.day_index(r)); y = double(Sess.(metric)(r));
        [x,ord] = sort(x); y=y(ord);
        plot(x,y,'-o','LineWidth',1.0,'MarkerSize',3);
    end
    xlabel('Day'); ylabel(strrep(metric,'_','\_')); title(['Spaghetti (per mouse): ', strrep(metric,'_','\_')]); grid on; box on
    savepng_local(fig, fullfile(outDir,fname)); close(fig);
end

function [t,S] = km_estimator(times)
    times = sort(times(:)); n = numel(times);
    uniq = unique(times);
    S = ones(size(uniq)); atRisk = n;
    for i=1:numel(uniq)
        d = sum(times==uniq(i));
        if i==1
            S(i) = (1 - d/atRisk);
        else
            S(i) = S(i-1) * (1 - d/atRisk);
        end
        atRisk = atRisk - d;
    end
    t = uniq;
end

function p = logrank_p(A,B)
    t = sort(unique([A(:); B(:)]));
    O1=0; E1=0; V=0;
    for i=1:numel(t)
        t0=t(i);
        d1 = sum(A==t0); d2 = sum(B==t0); d = d1+d2;
        r1 = sum(A>=t0); r2 = sum(B>=t0); r = r1+r2;
        if r>1
            O1=O1+d1; E1=E1+d*(r1/r);
            V = V + (r1*r2*d*(r-d))/(r^2*(r-1)+eps);
        end
    end
    z = (O1 - E1)/sqrt(max(V,eps));
    p = 2*(1-normcdf(abs(z),0,1));
end

%% ===================== 2B MICROSTRUCTURE BLOCK =========================
function do_microstructure_block(Sess, TT, outDir, thrWithin, thrGap, MAXEX, binColSess)
    for v = ["iei_median","iei_cv","iei_lv","cv2_median","iei_entropy","bouts_per_min","duty_cycle","mean_licks_per_bout","within_bout_iei","between_bout_gap","fano_5s","allan_slope"]
        plot_group_bin_violin(Sess, char(v), strrep(char(v),'_','\_'), outDir, ['B_micro_violin_' char(v) '.png'], binColSess);
    end
    bout_rasters_examples(Sess, outDir, MAXEX, thrWithin, thrGap);
    if ~isempty(TT)
        per_trial_iei_cdf(TT, outDir);
    end
end

function bout_rasters_examples(Sess, outDir, MAXEX, thrWithin, thrGap)
    [~,ord] = sort(Sess.lick_count,'descend','MissingPlacement','last');   % PORT 2026-12-01: P09 mask - the NaN (masked) sessions are not top-lick examples
    ord = ord(1:min(MAXEX,numel(ord)));
    fig = figure('Color','w','Position',[80 80 950 700]); 
    tl=tiledlayout(ceil(numel(ord)/3),3,'TileSpacing','compact','Padding','compact');
    for i=1:numel(ord)
        nexttile; hold on
        title(sprintf('%s d%d s%d', string(Sess.mouse_key(ord(i))), Sess.day_index(ord(i)), Sess.session_idx(ord(i))));
        % cannot reconstruct full IEI without saving lick times; leave placeholder
        yline(thrWithin,'r--'); yline(thrGap,'k:');
        ylabel('IEI (s)'); xlabel('consecutive IEI idx'); grid on; box on
    end
    title(tl,'Bout raster thresholds (placeholder; lick-times not stored at session level)');
    savepng_local(fig, fullfile(outDir,'B_micro_bout_rasters_examples.png')); close(fig);
end

function per_trial_iei_cdf(TT, outDir)
    fig = figure('Color','w','Position',[100 100 600 460]); hold on
    for g = ["Active","Passive"]
        y = double(TT.iei_median(TT.Group==categorical(g,["Active","Passive","<unknown>"])));
        y=y(isfinite(y));
        if isempty(y), continue; end
        [f,x] = ecdf(y);
        plot(x,f,'LineWidth',1.8,'DisplayName',char(g));
    end
    xlabel('Trial IEI median (s)'); ylabel('CDF'); title('Per-trial IEI median CDF'); grid on; box on; legend('Location','best');
    savepng_local(fig, fullfile(outDir,'B_micro_trial_IEI_CDF.png')); close(fig);
end

%% ===================== 2C RHYTHM BLOCK =================================
function do_rhythm_block(T, tb, Sess, TT, outDir, BIN, band, peakRange, phaseBand, rewardCol, binColSess)
    [specTbl, specDir] = spectra_per_session(T, tb, Sess, outDir, BIN);
    S = summarize_spectra(specTbl, band, peakRange);
    S = attach_mouselevel_metadata_to_keys(S, unique(Sess(:,{'CanonKey','Cage','Color','Sex','Group','PairID'}),'rows','stable'), containers.Map(), true); %#ok<NASGU>
    writetable(S, fullfile(outDir,'C_rhythm_spectral_metrics.csv'));
    % Note: spec summary doesn’t include Period; skip group×period violins here unless you join back on session keys.
end

function [specTbl, specDir] = spectra_per_session(T, tb, Sess, outDir, BIN)
    specDir = fullfile(outDir,'spectra'); if ~exist(specDir,'dir'), mkdir(specDir); end
    rows = {};
    for i=1:height(Sess)
        r = (string(T.mouse_key)==string(Sess.mouse_key(i))) & (T.day_index==Sess.day_index(i)) & (T.session_idx==Sess.session_idx(i));
        t = double(tb(r)); l = logical(T.Lick_TTL(r));
        if Sess.Group(i)=="Passive" && Sess.day_index(i)>=6 && Sess.day_index(i)<=10, continue; end   % PORT 2026-12-01: P09 mask - no lick spectrum for Passive day 6-10 (intraoral replay)
        [on,~]=ttl_edges(t,l); if numel(on)<5, continue; end
        edges = min(t):BIN:(max(t)+BIN);
        cts = histcounts(on, edges); Fs = 1/BIN;
        Y = fft(cts - mean(cts));
        P2 = abs(Y/numel(cts)).^2; P1 = P2(1:floor(numel(cts)/2)+1);
        f = Fs*(0:(numel(P1)-1))/numel(cts)*2;

        fig = figure('Color','w','Position',[80 80 520 380]); plot(f, P1,'LineWidth',1.2); xlim([0 20]);
        xlabel('Hz'); ylabel('Power'); title(sprintf('Spectrum: %s d%d s%d', string(Sess.mouse_key(i)), Sess.day_index(i), Sess.session_idx(i)));
        grid on; box on; savepng_local(fig, fullfile(specDir, sprintf('spec_%03d.png', i))); close(fig);

        rows(end+1,:) = {Sess.mouse_key(i), Sess.day_index(i), Sess.session_idx(i), f(:), P1(:)}; %#ok<AGROW>
    end
    if isempty(rows), specTbl = table(); return; end
    specTbl = cell2table(rows, 'VariableNames',{'mouse_key','day_index','session_idx','f','P'});
end

function S = summarize_spectra(specTbl, band, peakRange)
    rows = {};
    for i=1:height(specTbl)
        f = specTbl.f{i}; P = specTbl.P{i};
        if isempty(f), continue; end
        bandMask = f>=band(1) & f<=band(2); bandPow = trapz(f(bandMask), P(bandMask));
        pr = f>=peakRange(1) & f<=peakRange(2);
        [pk,ix] = max(P(pr)); ff = f(pr);
        if isempty(ix), pk=NaN; pkHz=NaN; FWHM=NaN;
        else
            pkHz = ff(ix);
            half = pk/2; left = find(P(pr)>=half,1,'first'); right=find(P(pr)>=half,1,'last');
            if isempty(left)||isempty(right) || left==right, FWHM=NaN; else, FWHM = ff(right)-ff(left); end
        end
        Q = pk / max(FWHM,eps);
        pp = P(bandMask); pp = pp/sum(pp+eps); specEnt = -sum(pp.*log2(pp+eps));
        rows(end+1,:) = {specTbl.mouse_key(i), specTbl.day_index(i), specTbl.session_idx(i), pkHz, pk, bandPow, Q, specEnt}; %#ok<AGROW>
    end
    S = cell2table(rows, 'VariableNames',{'mouse_key','day_index','session_idx','peak_hz','peak_power','band_power_3_12','Q_factor','spectral_entropy'});
end

%% ===================== 2D PSTH BLOCK ===================================
function do_psth_block(T, tb, TT, outDir, BIN, rewardCol, HAZ)
    if isempty(TT), return; end
    psth_dir = fullfile(outDir,'D_psth'); if ~exist(psth_dir,'dir'), mkdir(psth_dir); end
    [Pstart, Prew] = psth_group(T, tb, TT, BIN, rewardCol);
    writetable(Pstart, fullfile(psth_dir,'psth_start_group.csv'));
    writetable(Prew,   fullfile(psth_dir,'psth_reward_group.csv'));
    D = ramp_pause_metrics(Prew);
    writetable(D, fullfile(psth_dir,'reward_ramp_pause.csv'));
    hazard_curves(TT, HAZ, outDir);
end

function [Pstart, Prew] = psth_group(T, tb, TT, BIN, rewardCol)
    W  = 5;
    WR = 2.5;
    groups = ["Active","Passive"];

    rowsS = {};
    rowsR = {};

    for g = 1:2
        sub = TT(TT.Group==categorical(groups(g),["Active","Passive","<unknown>"]),:);
        if isempty(sub), continue; end

        Cstart = [];
        Crew   = [];

        for i = 1:height(sub)
            r = (string(T.mouse_key)==string(sub.mouse_key(i))) & (T.day_index==sub.day_index(i)) & ...
                (T.session_idx==sub.session_idx(i)) & (T.Trial==sub.Trial(i));
            if ~any(r), continue; end

            t = double(tb(r));
            l = logical(T.Lick_TTL(r));
            [on,~] = ttl_edges(t,l);
            if isempty(on), continue; end

            t0 = min(t);
            edgesS = t0:BIN:(t0+W);
            Cstart(end+1,:) = histcounts(on,edgesS)/(BIN); %#ok<AGROW>

            if ~isempty(rewardCol)
                rw = logical(T.(rewardCol)(r));
                [ron,~] = ttl_edges(t,rw);
                if ~isempty(ron)
                    tr = ron(1);
                    edgesR = (tr-WR):BIN:(tr+WR);
                    Crew(end+1,:) = histcounts(on,edgesR)/(BIN); %#ok<AGROW>
                end
            end
        end

        if ~isempty(Cstart)
            tS   = (0:BIN:(W-BIN));
            muS  = mean(Cstart,1,'omitnan')';
            semS = (std(Cstart,0,1,'omitnan')' ./ sqrt(size(Cstart,1)));
            rowsS(end+1,:) = {groups(g), tS(:), muS, semS}; %#ok<AGROW>
        end

        if ~isempty(Crew)
            tR   = (-WR:BIN:(WR-BIN));
            muR  = mean(Crew,1,'omitnan')';
            semR = (std(Crew,0,1,'omitnan')' ./ sqrt(size(Crew,1)));
            rowsR(end+1,:) = {groups(g), tR(:), muR, semR}; %#ok<AGROW>
        end
    end

    if isempty(rowsS), Pstart = table();
    else, Pstart = cell2table(rowsS, 'VariableNames',{'Group','t','mean_rate','sem_rate'});
    end

    if isempty(rowsR), Prew = table();
    else, Prew = cell2table(rowsR, 'VariableNames',{'Group','t','mean_rate','sem_rate'});
    end
end

function D = ramp_pause_metrics(Prew)
    if isempty(Prew) || ~ismember('Group',Prew.Properties.VariableNames), D=table(); return; end
    if ~iscategorical(Prew.Group), Prew.Group = categorical(string(Prew.Group)); end

    rows={};
    for g = categories(Prew.Group)'
        sub = Prew(Prew.Group==g,:); if isempty(sub), continue; end
        t = double(sub.t{1}); y = double(sub.mean_rate{1});
        mask = t>=-1.5 & t<=0; 
        if nnz(mask)>=2
            p = polyfit(t(mask),y(mask),1);
            slope = p(1);
        else
            slope = NaN;
        end
        m2 = t>0 & t<=0.8; y2 = y(m2); depth = max(0, (max(y(mask)) - min(y2)));
        thr = 0.25*max(y); m3 = t>0 & t<=1.0; dur = sum(y(m3)<thr)* (t(2)-t(1));
        rows(end+1,:) = {g{1}, slope, depth, dur}; %#ok<AGROW>
    end
    if isempty(rows), D=table();
    else, D = cell2table(rows,'VariableNames',{'Group','ramp_slope','pause_depth','pause_duration'});
    end
end

function hazard_curves(TT, HAZ, outDir)
    if ~ismember('time_to_reward',TT.Properties.VariableNames), return; end
    T2 = TT(isfinite(TT.time_to_reward) & TT.time_to_reward>0,:);
    if isempty(T2), return; end
    reqLevels = unique(T2.requirement(isfinite(T2.requirement))); reqLevels = reqLevels(:)';

    fig = figure('Color','w','Position',[100 100 700 460]); hold on
    for r = reqLevels
        sub = T2(T2.requirement==r,:);
        if height(sub)<5, continue; end
        edges = linspace(0, max(sub.time_to_reward), HAZ+1);
        n = zeros(1,HAZ); d = zeros(1,HAZ);
        for k=1:HAZ
            n(k) = sum(sub.time_to_reward>edges(k));
            d(k) = sum(sub.time_to_reward>edges(k) & sub.time_to_reward<=edges(k+1));
        end
        h = d./max(n,1);
        plot(edges(1:end-1), h, '-o', 'DisplayName', sprintf('req=%g', r));
    end
    xlabel('Time (s)'); ylabel('Hazard'); grid on; box on; legend('Location','best');
    savepng_local(fig, fullfile(outDir,'D_psth_hazard_vs_time_by_requirement.png')); close(fig);
end

%% ===================== 2E LEARNING / ADAPTATION ========================
function do_learning_block(TT, outDir)
    if isempty(TT), return; end
    G = groupsummary(TT, {'mouse_key','day_index','session_idx','requirement'}, {'median','mean'}, 'time_to_reward');
    writetable(G, fullfile(outDir,'E_learning_time_to_criterion_by_req.csv'));

    O = groupsummary(TT, {'mouse_key','day_index','session_idx'}, {'median'}, 'overshoot');
    writetable(O, fullfile(outDir,'E_learning_overshoot_median_by_session.csv'));
end

%% ===================== 2F PREDICTION / CLASSIF =========================
function do_prediction_block(Sess, TT, outDir, SEED)
    rng(SEED);
    F = Sess(:,{'mouse_key','day_index','session_idx','Group','PairID',...
        'licks_per_min','iei_cv','iei_lv','cv2_median','iei_entropy','bouts_per_min','duty_cycle','fano_5s','allan_slope'});

    y = double(F.Group=="Passive");
    X = zscore_tbl(F(:,6:end));

    try
        [beta,lambda,auc] = elastic_net_logistic(X, y, 5, 0.5);
        writetable(table(lambda(:), beta, 'VariableNames',{'lambda','beta'}), fullfile(outDir,'F_predict_elasticnet_coefs.csv'));
        fid = fopen(fullfile(outDir,'F_predict_elasticnet_auc.txt'),'w'); fprintf(fid,'CV AUC ~ %.3f\n',auc); fclose(fid);
    catch ME
        warning('Elastic-net skipped: %s', ME.message);
    end

    try
        Mdl = TreeBagger(200, table2array(X), y, 'Method','classification','OOBPrediction','on');
        [~,s] = oobPredict(Mdl); score = s(:,2);
        A = auc_roc(score,y); fid=fopen(fullfile(outDir,'F_predict_randomforest_auc.txt'),'w'); fprintf(fid,'OOB AUC ~ %.3f\n',A); fclose(fid);
    catch
        imp = permutation_importance(X,y,@(Xtr,ytr,Xte) predict_logit(Xtr,ytr,Xte));
        writetable(table(X.Properties.VariableNames(:), imp(:), 'VariableNames',{'feature','importance'}), ...
            fullfile(outDir,'F_predict_perm_importance.csv'));
    end
end

function Xz = zscore_tbl(X)
    Xz = X;
    for i=1:width(X)
        xi = double(X{:,i}); mu=mean(xi,'omitnan'); sg=std(xi,'omitnan');
        Xz{:,i} = (xi-mu)/max(sg,eps);
    end
end

function [beta,lambda,auc] = elastic_net_logistic(Xtbl, y, K, alpha)
    X = [ones(height(Xtbl),1) table2array(Xtbl)];
    idx = crossvalind('Kfold', y, K);
    lambda = logspace(-3,1,30);
    aucs = zeros(size(lambda));
    for j=1:numel(lambda)
        beta = glmnet_cd(X, y, lambda(j), alpha);
        score = 1./(1+exp(-X*beta));
        aucs(j)=auc_roc(score,y);
    end
    [~,ix] = max(aucs); lambda = lambda(ix);
    beta = glmnet_cd(X, y, lambda, alpha);
    score = 1./(1+exp(-X*beta));
    auc = auc_roc(score,y);
end

function beta = glmnet_cd(X, y, lam, alpha)
    p=size(X,2); beta=zeros(p,1);
    for it=1:200
        eta = X*beta; p1 = 1./(1+exp(-eta));
        w = p1.*(1-p1); z = eta + (y - p1)./max(w,1e-6);
        for j=2:p
            r = z - (X*(beta)) + X(:,j)*beta(j);
            rho = sum(X(:,j).*r.*w);
            vj  = sum(X(:,j).^2 .* w);
            beta(j) = soft(rho/vj, lam*alpha/vj) / (1 + lam*(1-alpha)/vj);
        end
        beta(1) = sum((z - X(:,2:end)*beta(2:end)).*w)/sum(w);
        if max(abs(beta))<1e-9, break; end
    end
end

function s = soft(x,th), s = sign(x).*max(abs(x)-th,0); end

function A = auc_roc(score,y)
    [~,ix] = sort(score); yy = y(ix);
    P = sum(yy==1); N = sum(yy==0);
    tp = cumsum(yy==1); fp = cumsum(yy==0);
    TPR = tp/max(P,1); FPR = fp/max(N,1);
    A = trapz(FPR,TPR);
end

function imp = permutation_importance(X,y,predictor)
    base = predictor(X,y,X);
    baseAUC = auc_roc(base,y); imp = zeros(1,width(X));
    for j=1:width(X)
        Xp=X; Xp{:,j}=Xp{randperm(height(X)),j};
        sc = predictor(X,y,Xp);
        imp(j) = baseAUC - auc_roc(sc,y);
    end
end

function sc = predict_logit(Xtr,ytr,Xte)
    Xtr = [ones(height(Xtr),1) table2array(Xtr)];
    Xte = [ones(height(Xte),1) table2array(Xte)];
    b = glmnet_cd(Xtr,ytr,0.01,0.0);
    sc = 1./(1+exp(-Xte*b));
end

%% ===================== 3) UNSUPERVISED: features/reduce/cluster =========
function U = engineer_unsup_features(Sess, TT, outDir, binColSess)
    D1 = Sess(:,{'mouse_key','day_index','session_idx','Group','PairID',binColSess,...
        'licks_per_min','iei_cv','iei_lv','iei_entropy','bouts_per_min','duty_cycle','fano_5s','allan_slope'});
    writetable(D1, fullfile(outDir,'U_engineered_session_features.csv'));
    U = D1;
end

function Ured = reduce_unsup(U, outDir, SEED)
    rng(SEED);
    Feats = U(:,7:end);
    X = zscore_tbl(Feats);
    try
        [Coeff,Score,~,~,Expl] = pca(table2array(X),'NumComponents',min(8,width(X)));
    catch
        X0 = table2array(X); X0=X0 - mean(X0,1,'omitnan');
        [U0,S,V0] = svd(X0,'econ'); Coeff=V0; Score=U0*S; s2=diag(S).^2; Expl=100*s2/sum(s2);
    end
    T = U(:,1:6);
    T.PC1 = Score(:,1); T.PC2=Score(:,2);
    writetable(T, fullfile(outDir,'U_reduce_pca_scores.csv'));
    Ured = T;
end

function C = cluster_unsup(Ured, outDir, Kset, SEED)
    rng(SEED); X = [double(Ured.PC1), double(Ured.PC2)];
    rows={};
    for K=Kset
        idx = kmeans_local(zscore_mat(X), K, 10, 500);
        sil = silhouettes(zscore_mat(X), idx);
        rows(end+1,:) = {K, mean(sil,'omitnan')}; %#ok<AGROW>
        save_cluster_plot(Ured, idx, outDir, K);
    end
    C = cell2table(rows,'VariableNames',{'K','mean_silhouette'});
    writetable(C, fullfile(outDir,'U_cluster_silhouette_summary.csv'));
end

function consensus_clustering(Ured, outDir, Kmin, Kmax, B, SEED)
    rng(SEED); X = zscore_mat([double(Ured.PC1), double(Ured.PC2)]);
    for K=Kmin:Kmax
        M = zeros(size(X,1));
        for b=1:B
            samp = randsample(size(X,1), round(0.8*size(X,1)), true);
            idx = kmeans_local(X(samp,:), K, 5, 300);
            for i=1:numel(samp)
                for j=i+1:numel(samp)
                    if idx(i)==idx(j)
                        M(samp(i),samp(j)) = M(samp(i),samp(j))+1; 
                        M(samp(j),samp(i)) = M(samp(i),samp(j));
                    end
                end
            end
        end
        M = M/max(B,1);
        fig = figure('Color','w','Position',[80 80 520 460]); imagesc(M); axis image; colorbar; title(sprintf('Consensus K=%d',K));
        savepng_local(fig, fullfile(outDir, sprintf('U_consensus_K%d.png',K))); close(fig);
    end
end

%% ===================== 4) REQUIREMENT-AWARE / HAZARD ====================
function req_align_and_hazard(TT, outDir)
    if isempty(TT) || ~ismember('requirement',TT.Properties.VariableNames), return; end
    if ~ismember('efficiency',TT.Properties.VariableNames)
        TT.efficiency = TT.licks_before_reward ./ max(TT.requirement,1);
    end

    G = unique(TT(:,{'mouse_key','day_index','session_idx'}),'rows','stable');
    rows = {};
    for i = 1:height(G)
        r = (string(TT.mouse_key)==string(G.mouse_key(i))) & (TT.day_index==G.day_index(i)) & (TT.session_idx==G.session_idx(i));
        req = double(TT.requirement(r));
        eff = double(TT.efficiency(r));
        good = isfinite(req) & isfinite(eff);
        if nnz(good) >= 2
            p = polyfit(req(good), eff(good), 1);
            slope = p(1);
        else
            slope = NaN;
        end
        rows(end+1,:) = {G.mouse_key(i), G.day_index(i), G.session_idx(i), slope}; %#ok<AGROW>
    end

    S = cell2table(rows, 'VariableNames',{'mouse_key','day_index','session_idx','efficiency_slope'});
    writetable(S, fullfile(outDir,'REQ_efficiency_slope_by_session.csv'));
end

%% ===================== 5) MIXED MODELS (approx) ========================
function do_mixed_models_approx(TT, Sess, outDir)
    if ~isempty(TT)
        y = double(TT.licks_before_reward);
        req = double(TT.requirement);
        grp = double(TT.Group=="Passive");
        M = isfinite(y) & isfinite(req);
        y=y(M); req=req(M); grp=grp(M);
        X = [ones(numel(y),1), zscore_vec(req), grp, zscore_vec(req).*grp];
        b = glm_poisson_IRLS(X,y);
        writetable(table(b,'VariableNames',{'coef'}), fullfile(outDir,'GLM_poisson_counts_coefs.csv'));
    end
    if ~isempty(TT)
        y = double(TT.time_to_reward); M=isfinite(y) & y>0;
        y = y(M); req = double(TT.requirement(M)); grp = double(TT.Group(M)=="Passive");
        X = [ones(numel(y),1), zscore_vec(req), grp, zscore_vec(req).*grp];
        b = glm_gamma_IRLS(X,y);
        writetable(table(b,'VariableNames',{'coef'}), fullfile(outDir,'GLM_gamma_time_coefs.csv'));
    end
end

function x = zscore_vec(x), x=(x-mean(x,'omitnan'))./max(std(x,'omitnan'),eps); end

function b = glm_poisson_IRLS(X,y)
    b=zeros(size(X,2),1);
    for it=1:100
        eta=X*b; mu=exp(eta);
        W=diag(mu+eps); z=eta + (y-mu)./max(mu,1e-6);
        b_new = (X'*W*X)\(X'*W*z);
        if max(abs(b_new-b))<1e-6, b=b_new; return; end
        b=b_new;
    end
end

function b = glm_gamma_IRLS(X,y)
    b=zeros(size(X,2),1);
    for it=1:100
        eta=X*b; mu=exp(eta);
        W=diag(mu.^2); z=eta + (y-mu)./max(mu,1e-6);
        b_new = (X'*W*X)\(X'*W*z);
        if max(abs(b_new-b))<1e-6, b=b_new; return; end
        b=b_new;
    end
end

%% ===================== UTILITIES (kmeans, kde, save) ====================
function idx = kmeans_local(X, K, reps, maxit)
    [n,~]=size(X); best=inf; idx=ones(n,1);
    for r=1:reps
        mu = X(randperm(n,K),:);
        for it=1:maxit
            D = sqdist(X,mu); [~,ix]=min(D,[],2);
            mu2 = zeros(size(mu));
            for k=1:K
                if any(ix==k), mu2(k,:)=mean(X(ix==k,:),1); else, mu2(k,:)=mu(k,:); end
            end
            if max(abs(mu2-mu),[],'all')<1e-6, break; end
            mu=mu2;
        end
        sse = sum(min(sqdist(X,mu),[],2));
        if sse<best, best=sse; idx=ix; end
    end
end

function D = sqdist(X, MU)
    N = size(X,1); K = size(MU,1);
    D = zeros(N,K);
    for k=1:K
        diff = X - MU(k,:);
        D(:,k) = sum(diff.^2,2);
    end
end

function Xz = zscore_mat(X)
    mu = mean(X,1,'omitnan'); sg = std(X,0,1,'omitnan'); Xz = (X - mu)./max(sg,eps);
    Xz(~isfinite(Xz))=0;
end

function s = silhouettes(X, idx)
    n=size(X,1); s=nan(n,1);
    for i=1:n
        same = idx==idx(i); other = idx~=idx(i);
        a = mean(sqrt(sum((X(i,:)-X(same,:)).^2,2)),'omitnan'); if ~isfinite(a), a=0; end
        b = inf;
        for k=unique(idx(other))'
            b = min(b, mean(sqrt(sum((X(i,:)-X(idx==k,:)).^2,2)),'omitnan'));
        end
        s(i) = (b - a)/max(a,b);
    end
end

function save_cluster_plot(Ured, idx, outDir, K)
    fig = figure('Color','w','Position',[90 90 700 560]); hold on
    gscatter(Ured.PC1,Ured.PC2,idx);
    xlabel('PC1'); ylabel('PC2'); title(sprintf('k-means K=%d',K)); grid on; box on
    savepng_local(fig, fullfile(outDir, sprintf('U_cluster_k%d.png',K))); close(fig);
end

function [x,y] = kde1(v, n)
    v=v(isfinite(v)); 
    if numel(v)<3
        x=linspace(min(v)-eps,max(v)+eps,20); y=ones(size(x)); return; 
    end
    s = std(v); h = 1.06*s* numel(v)^(-1/5);
    x = linspace(min(v)-3*h, max(v)+3*h, n); y=zeros(size(x));
    for i=1:numel(v), y = y + exp(-0.5*((x-v(i))/h).^2); end
    y = y/(numel(v)*h*sqrt(2*pi));
end

function savepng_local(fh, fn)
    set(fh,'PaperPositionMode','auto'); 
    try
        exportgraphics(fh, fn, 'Resolution',180);
    catch
        print(fh, fn, '-dpng','-r180');
    end
end
