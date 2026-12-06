function m02_lmm_batch(jobsCsv, dataCsv, outDir)
% m02_lmm_batch - NEW2 combined-cohort linear mixed models (agent M, 2026-12-02; NEW file, structure after agent G's
% fx_lmm_batch.m, which is unchanged). 22 mice = previous cohort (Dec-2025, 14) + new cohort (Nov-2026, 8).
% Models (column 'models' of the jobs file, ';'-separated):
%   A  y ~ 1 + phase*group + cohort + (1|mouse) + (1|pair)            the asked model (pair = yoke family)
%   B  A + (1|mousephase)                                             day pseudo-replication check
%   S  A + sex                                                        sex covariate (sex = cage = time block)
%   H  y ~ 1 + phase*group*cohort + (1|mouse) + (1|pair)              cohort-specific group x phase (heterogeneity)
%   C  y ~ 1 + phase*group + cohort + (1|mouse)                       without the pair term (reference / fallback)
% REML; Satterthwaite DF for anova and every contrast (coefTest). Reference levels: phase = first present (Pre),
% group = Active, cohort = prev, sex = F. Contrasts: A-P per phase (A/B/S/C: common; H: per cohort, cohort
% difference new - prev, and the equal-weight average of the two cohorts), phase - Pre per group, (A-P) change from Pre.
% Reads the two CSVs; writes only outDir\lmm_anova.csv, lmm_contrasts.csv, lmm_randeff.csv, lmm_fitinfo.csv.
J = readtable(jobsCsv, 'TextType', 'string', 'Delimiter', ',');
D = readtable(dataCsv, 'TextType', 'string', 'Delimiter', ',');
phOrder = ["Pre","During","Post","Withdrawal","Re-exposure"];
forms = containers.Map();
forms('A') = 'y ~ 1 + phase*group + cohort + (1|mouse) + (1|pair)';
forms('B') = 'y ~ 1 + phase*group + cohort + (1|mouse) + (1|pair) + (1|mousephase)';
forms('S') = 'y ~ 1 + phase*group + cohort + sex + (1|mouse) + (1|pair)';
forms('H') = 'y ~ 1 + phase*group*cohort + (1|mouse) + (1|pair)';
forms('C') = 'y ~ 1 + phase*group + cohort + (1|mouse)';
AN = {}; CO = {}; RE = {}; FI = {};
for j = 1:height(J)
    jid = J.job_id(j);
    T = D(D.job_id == jid, :);
    T = T(isfinite(T.y), :);
    if height(T) < 10, continue; end
    phs = phOrder(ismember(phOrder, unique(T.phase)));
    T.phase = categorical(T.phase, phs);
    T.group = categorical(T.group, ["Active","Passive"]);
    T.cohort = categorical(T.cohort, ["prev","new"]);
    T.sex = categorical(T.sex, ["F","M"]);
    T.mouse = categorical(T.mouse);
    T.pair = categorical(T.pair);
    T.mousephase = categorical(string(T.mouse) + "|" + string(T.phase));
    perCell = height(T) / numel(categories(removecats(T.mousephase)));
    mlist = split(J.models(j), ";");
    for mi = 1:numel(mlist)
        mname = char(mlist(mi));
        if strcmp(mname, 'B') && perCell <= 1.05, continue; end
        form = forms(mname);
        lastwarn('');
        try
            lme = fitlme(T, form, 'FitMethod', 'REML');
        catch ME
            FI(end+1, :) = {jid, string(mname), string(form), height(T), numel(categories(removecats(T.mouse))), NaN, NaN, perCell, string(ME.message)}; %#ok<AGROW>
            continue
        end
        [wmsg, ~] = lastwarn;
        FI(end+1, :) = {jid, string(mname), string(form), height(T), numel(categories(removecats(T.mouse))), lme.LogLikelihood, ...
                        lme.ModelCriterion.AIC, perCell, string(wmsg)}; %#ok<AGROW>
        A = anova(lme, 'DFMethod', 'satterthwaite');
        for r = 1:numel(A.Term)
            AN(end+1, :) = {jid, string(mname), string(A.Term{r}), A.FStat(r), A.DF1(r), A.DF2(r), A.pValue(r)}; %#ok<AGROW>
        end
        [psi, mse] = covarianceParameters(lme);
        gnames = lme.Formula.GroupingVariableNames;
        for g = 1:numel(psi)
            RE(end+1, :) = {jid, string(mname), string(strjoin(gnames{g}, ':')), sqrt(psi{g}(1, 1))}; %#ok<AGROW>
        end
        RE(end+1, :) = {jid, string(mname), "Residual", sqrt(mse)}; %#ok<AGROW>
        names = string(lme.CoefficientNames);
        beta = fixedEffects(lme);
        CB = lme.CoefficientCovariance;
        L = @(p, g, c) cellRow(names, p, g, c, "F", phs(1));
        if strcmp(mname, 'H')
            for c = ["prev", "new"]
                for p = phs
                    H = L(p, "Active", c) - L(p, "Passive", c);
                    CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "Active-Passive", p, "", c); %#ok<AGROW>
                end
                for p = phs(2:end)
                    H = (L(p, "Active", c) - L(phs(1), "Active", c)) - (L(p, "Passive", c) - L(phs(1), "Passive", c));
                    CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "(A-P) change from " + phs(1), p, "", c); %#ok<AGROW>
                end
            end
            for p = phs
                Hn = L(p, "Active", "new") - L(p, "Passive", "new");
                Hp = L(p, "Active", "prev") - L(p, "Passive", "prev");
                CO(end+1, :) = contrastRow(lme, beta, CB, Hn - Hp, jid, mname, "(A-P) new - prev", p, "", "new-prev"); %#ok<AGROW>
                CO(end+1, :) = contrastRow(lme, beta, CB, 0.5 * (Hn + Hp), jid, mname, "Active-Passive", p, "", "mean of cohorts"); %#ok<AGROW>
            end
        else
            for p = phs
                H = L(p, "Active", "prev") - L(p, "Passive", "prev");
                CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "Active-Passive", p, "", "common"); %#ok<AGROW>
            end
            for g = ["Active", "Passive"]
                for p = phs(2:end)
                    H = L(p, g, "prev") - L(phs(1), g, "prev");
                    CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "phase-" + phs(1), p, g, "common"); %#ok<AGROW>
                end
            end
            for p = phs(2:end)
                H = (L(p, "Active", "prev") - L(phs(1), "Active", "prev")) - (L(p, "Passive", "prev") - L(phs(1), "Passive", "prev"));
                CO(end+1, :) = contrastRow(lme, beta, CB, H, jid, mname, "(A-P) change from " + phs(1), p, "", "common"); %#ok<AGROW>
            end
        end
    end
end
if ~exist(outDir, 'dir'), mkdir(outDir); end
writetable(cell2table(AN, 'VariableNames', {'job_id','model','term','F','DF1','DF2','p'}), fullfile(outDir, 'lmm_anova.csv'));
writetable(cell2table(CO, 'VariableNames', {'job_id','model','contrast','phase','group','cohort','estimate','SE','F','DF1','DF2','p'}), ...
           fullfile(outDir, 'lmm_contrasts.csv'));
writetable(cell2table(RE, 'VariableNames', {'job_id','model','grouping','SD'}), fullfile(outDir, 'lmm_randeff.csv'));
writetable(cell2table(FI, 'VariableNames', {'job_id','model','formula','n_obs','n_mice','logLik','AIC','obs_per_mouse_phase','warning'}), ...
           fullfile(outDir, 'lmm_fitinfo.csv'));
fprintf('m02_lmm_batch: %d jobs, %d anova rows, %d contrasts -> %s\n', height(J), size(AN, 1), size(CO, 1), outDir);
end

function v = cellRow(names, p, g, c, s, refPhase)
% fixed-effects design row of the cell (phase p, group g, cohort c, sex s) under dummy coding
% (reference: phase refPhase, group Active, cohort prev, sex F); a coefficient is 1 when every part of its name matches.
v = zeros(1, numel(names));
for k = 1:numel(names)
    nm = names(k);
    if nm == "(Intercept)", v(k) = 1; continue; end
    parts = split(nm, ":");
    ok = true;
    for q = parts'
        if startsWith(q, "phase_")
            ok = ok && (p ~= refPhase) && (extractAfter(q, "phase_") == p);
        elseif startsWith(q, "group_")
            ok = ok && (g ~= "Active") && (extractAfter(q, "group_") == g);
        elseif startsWith(q, "cohort_")
            ok = ok && (c ~= "prev") && (extractAfter(q, "cohort_") == c);
        elseif startsWith(q, "sex_")
            ok = ok && (s ~= "F") && (extractAfter(q, "sex_") == s);
        else
            ok = false;
        end
    end
    v(k) = double(ok);
end
end

function row = contrastRow(lme, beta, CB, H, jid, mname, cname, p, g, c)
est = H * beta; se = sqrt(H * CB * H');
try
    [pv, F, d1, d2] = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
catch
    pv = NaN; F = NaN; d1 = NaN; d2 = NaN;
end
row = {jid, string(mname), string(cname), string(p), string(g), string(c), est, se, F, d1, d2, pv};
end
